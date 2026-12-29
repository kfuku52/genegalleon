"""Real neighborhood search thresholds and grouping within the requested CPU budget."""
import gzip
import json
import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest


def run_synteny_evalue(tmp_path, mode, *, evalue="auto", cutoffs="4:100,7:0.5,inf:0.01", code="1"):
    """Exercise the core's selection, resolution and cleanup with the real SeqKit."""
    core = (Path(__file__).resolve().parents[1] / "core/gg_gene_evolution_core.sh").read_text()
    helpers = core[core.index("resolve_query_blast_evalue() {"):core.index("binarize_species_trait() {")]
    start = core.index('      synteny_evalue="${query_blast_evalue}"')
    stage = core[start:core.index('      python "${gg_support_dir}/synteny_neighbors.py"', start)]
    script = r'''set -euo pipefail
seqkit() {
  printf 'called: %s\n' "$*" >&2
  command seqkit "$@"
}
''' + helpers + stage + 'echo "resolved=${synteny_evalue}"\n'
    work = tmp_path / "scratch space"
    work.mkdir()
    unrelated = tmp_path / "unrelated"
    unrelated.write_bytes(b"keep")
    old_path = work / "OG.synteny.evalue.aa.tmp.fasta"
    old_path.symlink_to(unrelated)
    env = dict(os.environ, dir_tmp=str(work), og_id="OG", GG_TASK_CPUS="1", genetic_code=code,
               input_sequence_mode=mode, query_blast_evalue=evalue, query_blast_auto_evalue_maxlen_cutoffs=cutoffs,
               file_og_query_aa_fasta=str(tmp_path / "query aa.fa.gz"),
               file_og_primary_fasta=str(tmp_path / "primary input.fa.gz"))
    result = subprocess.run(["bash", "-c", script], cwd=work, env=env, capture_output=True, text=True, timeout=30)
    assert list(work.iterdir()) == [old_path]
    assert old_path.is_symlink() and old_path.read_bytes() == unrelated.read_bytes() == b"keep"
    calls = [line.removeprefix("called: ") for line in result.stderr.splitlines() if line.startswith("called: ")]
    return result, calls


@pytest.mark.parametrize("mode,use_query", [("cds", True), ("protein", True), ("protein", False)])
def test_synteny_auto_evalue_reads_existing_aa_directly(tmp_path, mode, use_query):
    primary = tmp_path / "primary input.fa.gz"
    source = tmp_path / "query aa.fa.gz" if use_query else primary
    if use_query:
        primary.write_bytes(gzip.compress(b">other\nATGGCT\n"))
    original = gzip.compress(b">short\nMPEP\n>long\nMPEPTID\n")
    target = tmp_path / "original.fa.gz"
    target.write_bytes(original)
    source.symlink_to(target)
    result, calls = run_synteny_evalue(tmp_path, mode, evalue="Auto")
    assert result.returncode == 0, result.stdout + result.stderr
    assert calls == [f"stats --tabular {source}"]
    assert "query_count=2 min_aa_len=4 avg_aa_len=5.5 max_aa_len=7" in result.stdout
    assert "resolved=0.5" in result.stdout
    assert source.is_symlink() and source.read_bytes() == target.read_bytes() == original


@pytest.mark.parametrize("defect", ["crc", "truncated", "junk", "empty", "manual"])
def test_synteny_evalue_invalid_query_is_only_bypassed_for_manual_values(tmp_path, defect):
    query = tmp_path / "query aa.fa.gz"
    valid = gzip.compress(b">q\nMPEPTIDE\n")
    data = {"crc": valid[:-8] + bytes([valid[-8] ^ 1]) + valid[-7:], "truncated": valid[:-4],
            "junk": b"not gzip", "empty": gzip.compress(b""), "manual": b"not gzip"}[defect]
    query.write_bytes(data)
    (tmp_path / "primary input.fa.gz").write_bytes(valid)
    result, calls = run_synteny_evalue(tmp_path, "protein", evalue="1e-12" if defect == "manual" else "auto")
    assert query.read_bytes() == data
    if defect == "manual":
        assert result.returncode == 0 and "resolved=1e-12" in result.stdout and not calls
    else:
        assert result.returncode != 0 and "query_blast_evalue=auto" in result.stdout
        assert calls == [f"stats --tabular {query}"]


@pytest.mark.parametrize("case", ["success", "bad_translation", "bad_cutoffs"])
def test_synteny_auto_evalue_translates_only_cds_and_cleans_scratch(tmp_path, case):
    primary = tmp_path / "primary input.fa.gz"
    original = gzip.compress(b">gene\nATGGCTGGTTTT\n")
    primary.write_bytes(original)
    result, calls = run_synteny_evalue(tmp_path, "cds", code="9999" if case == "bad_translation" else "1",
                                      cutoffs="invalid" if case == "bad_cutoffs" else "4:100,inf:0.01")
    assert primary.read_bytes() == original
    assert calls[0].startswith("translate ") and str(primary) in calls[0]
    translated = Path(calls[0].split(" --out-file ")[1])
    assert translated.parent == tmp_path / "scratch space" and not translated.exists()
    if case == "bad_translation":
        assert len(calls) == 1 and result.returncode != 0 and "Failed to prepare" in result.stdout
    else:
        assert calls[1:] == [f"stats --tabular {translated}"]
        if case == "bad_cutoffs":
            assert result.returncode != 0 and "Invalid query_blast_auto_evalue_maxlen_cutoffs" in result.stdout
        else:
            assert result.returncode == 0, result.stdout + result.stderr
            assert "max_aa_len=4" in result.stdout and "resolved=100" in result.stdout


@pytest.mark.parametrize("mode", ["cds", "protein"])
def test_native_diamond_keeps_identical_neighbor_groups_at_one_and_four_threads(tmp_path, mode):
    from workflow.support import synteny_neighbors as helper

    for tool in ("diamond", "seqkit"):
        assert shutil.which(tool), f"{tool} is required; run in the GeneGalleon container"
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    codons = dict(zip(amino_acids, [
        "GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
        "ATG", "AAT", "CCT", "CAA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT",
    ], strict=True))
    rng = random.Random(314)
    shared = "M" + "".join(rng.choices(amino_acids, k=160))
    distinct = "M" + "".join(rng.choices(amino_acids, k=160))
    peptides = {"Species_a_g1": shared, "Species_b_g1": shared, "Species_c_g1": distinct}
    source = tmp_path / "input.fa"
    source.write_text("".join(
        f">{gene}\n{peptide if mode == 'protein' else ''.join(codons[aa] for aa in peptide)}\n"
        for gene, peptide in peptides.items()
    ))
    expected = ({"Species_a_g1": "SG000001", "Species_b_g1": "SG000001", "Species_c_g1": "SG000002"},
                {"SG000001": 2, "SG000002": 1})
    for threads in (1, 4):
        output = tmp_path / f"threads{threads}"
        output.mkdir()
        assert helper.cluster_neighbors_by_similarity(str(source), mode, 0.01, 1, threads, str(output)) == expected


@pytest.mark.parametrize("invalid_cds", [False, True])
def test_neighborhood_coordinates_report_utr_conflicts_and_reject_overlapping_cds(tmp_path, invalid_cds):
    import pandas

    from workflow.support import synteny_neighbors as helper

    gff = tmp_path / "Species_a.gff"
    rows = ["chr1\ts\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=g1.t1;gene_id=g1",
            "chr1\ts\tfive_prime_UTR\t2\t4\t.\t+\t.\tParent=g1.t1;gene_id=g1"]
    if invalid_cds:
        rows.append("chr1\ts\tCDS\t5\t12\t.\t+\t0\tID=cds2;Parent=g1.t1;gene_id=g1")
    gff.write_text("\n".join(rows) + "\n")
    fasta = tmp_path / "Species_a.fa"
    fasta.write_text(">Species_a_g1\nATGGCTGCT\n")
    args = dict(species_name="Species_a", species_cds_path=str(fasta), dir_sp_gff=str(tmp_path),
                cache_dir=str(tmp_path / "cache"), lock_dir=str(tmp_path / "locks"),
                gff2genestat_script=str(Path(helper.__file__).with_name("gff2genestat.py")), threads=1)
    if invalid_cds:
        with pytest.raises(RuntimeError, match="Overlapping GFF feature blocks"):
            helper.ensure_species_gene_cache(**args)
        assert not (tmp_path / "cache/Species_a.gff_info.tsv.provenance.json").exists()
        return
    path = helper.ensure_species_gene_cache(**args)
    table = pandas.read_csv(path, sep="\t", keep_default_na=False)
    assert len(table) == 1
    row = table.iloc[0]
    assert (row.start, row.end, row.strand, row.feature_size, row.feature_blocks) == (1, 9, "+", 9, "1-9")
    assert row.utr_blocks == "" and row.utr_status.startswith("conflicting:")
    manifest = json.loads(Path(path + ".provenance.json").read_text())
    assert manifest["parameters"]["structure_policy"] == "report"
    # An earlier strict-UTR cache must not be reused under the new policy.
    old = json.loads(json.dumps(manifest))
    old["parameters"].pop("structure_policy")
    Path(path + ".provenance.json").write_text(json.dumps(old))
    assert not helper.species_gene_cache_is_current(path, path + ".provenance.json",
                                                    helper.species_gene_cache_contract("Species_a", str(fasta), str(gff)))


@pytest.mark.parametrize("evalue,damage", [("auto", ""), ("1e-4", "query"), ("auto", "database")])
def test_diamond_stage_uses_validated_gzip_proteins_without_plain_copies(tmp_path, evalue, damage):
    core = (Path(__file__).resolve().parents[1] / "core/gg_gene_evolution_core.sh").read_text()
    helpers = core[core.index("resolve_query_blast_evalue() {"):core.index("prepare_synteny_evalue_fasta() {")]
    start = core.index('            diamond_tmp=""')
    build = core[start:core.index('          fi\n        ) &', start)]
    start = core.index('  if [[ "${query_blast_method}" == diamond ]]', core.index('  echo "db_files:'))
    search = core[start:core.index('  python "${gg_support_dir}/annotate_blast_coverage.py"', start)]
    script = r'''set -euo pipefail
query_reference_kind=protein
query_blast_method=diamond
query_blast_auto_evalue_maxlen_cutoffs=inf:0.001
query_diamond_sensitivity_args=()
db_threads_per_job=1
GG_TASK_CPUS=1
og_id=OG
sp_cds="db protein.fa.gz"
sp_cds_blastdb=reference
db_files=(reference)
db_signature_file=signature
db_source_signature=test
file_og_query_aa_fasta="search protein.fa.gz"
wait_until_jobn_le() { :; }
gg_background_register() { pid=$1; }
wait_for_background_jobs() { wait "$pid"; }
diamond() {
  printf '%s\n' "$@" >> calls
  command diamond "$@"
}
''' + helpers + build + search
    rng = random.Random(1212)
    records = [f">id{i}\n{''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=150))}\n".encode() for i in range(2)]
    data = b"".join(gzip.compress(record) for record in records)
    inputs = {"db protein.fa.gz": data[:-5] if damage == "database" else data,
              "search protein.fa.gz": data[:-5] if damage == "query" else data}
    for name, content in inputs.items():
        (tmp_path / name).write_bytes(content)
    result = subprocess.run(["bash", "-c", script], cwd=tmp_path, env=dict(os.environ, query_blast_evalue=evalue),
                            capture_output=True, text=True, timeout=30)
    assert all((tmp_path / name).read_bytes() == content for name, content in inputs.items())
    calls = tmp_path / "calls"
    if damage:
        assert result.returncode != 0 and "gzip" in result.stderr
        assert not (tmp_path / "blast_out.tsv").exists()
        if damage == "database":
            assert not calls.exists()
        else:
            assert "blastp" not in calls.read_text()
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert inputs.keys() <= set(calls.read_text().splitlines())
        hits = (tmp_path / "blast_out.tsv").read_text().splitlines()
        assert {line.split("\t")[0] for line in hits} == {"id0", "id1"}
