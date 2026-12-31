"""Exercise actual override/export functions and backend dispatch without starting a runtime."""

import gzip
import hashlib
import json
import os
import shlex
import signal
import subprocess
from pathlib import Path
from zipfile import ZipFile

import pytest

from workflow.support.entrypoint_config_schema import parse_entrypoint

WORKFLOW = Path(__file__).resolve().parents[1]
CORE = (WORKFLOW / "core/gg_gene_evolution_core.sh").read_text()
AIOI_GUARD = CORE[CORE.index("require_aioi_producer() {"):CORE.index("validate_reconciliation_backend() {")]
DISPATCH = CORE[CORE.index('task="GeneRax"'):CORE.index('task="NWKIT reconciliation"')]


@pytest.mark.parametrize(("stage", "settings"), [
    ("gene_evolution", {"reconciliation_backend": "aioi", "aioi_support_draws": "0",
                        "aioi_support_seed": "4", "aioi_rooting": "all", "aioi_gzip": "0"}),
    ("transcriptome_generation", {"assembly_method": "mintx", "mintx_mode": "postprocess",
                                   "mintx_vdb_library": "/lib path/vdb.so", "mintx_download": "1",
                                   "mintx_db_dir": "/local", "mintx_lineage": "plants",
                                   "mintx_swissprot_fasta": "/db/sprot.fa.gz", "mintx_mapping": "/db/terms",
                                   "mintx_source": "UniProt"}),
])
def test_registered_forwarding(stage, settings, tmp_path):
    name = f"gg_{stage}_entrypoint.sh"
    params = {p.name: p for p in parse_entrypoint(name)}
    environment = {params[k].environment: v for k, v in settings.items()}
    script = """
set -eu
source "$1/gg_util.sh"
gg_apply_registered_env_overrides "$2"
forward_config_vars_to_container_env "$2"
shift 2
for key in "$@"; do
  singularity=SINGULARITYENV_$key
  apptainer=APPTAINERENV_$key
  [[ "${!singularity}" == "${!apptainer}" ]]
  printf '%s\n' "${!singularity}"
done
"""
    result = subprocess.run(["bash", "-c", script, "_", str(WORKFLOW / "support"), name, *settings],
                            env={**os.environ, **environment}, cwd=tmp_path, capture_output=True, text=True, check=True)
    assert result.stdout.splitlines() == list(settings.values())


@pytest.mark.parametrize(("setting", "ok"), [
    ("tree_rooting_method=mad", True), ("tree_rooting_method=reconciliation", True),
    ("aioi_rooting=all", True), ("aioi_rooting=mad", False), ("aioi_rooting=fixed", True), ("run_generax=1", False), ("gene_evolution_profile=hgt", False),
    ("treevis_event_method=GENERAX", False), ("gg_skip_disabled_artifact_checks=1", False),
    ("treevis_event_method=generax", False), ("treevis_support_value=support_generax_ufboot", False),
    ("treevis_support_value=support_unrooted", False), ("rsc_event_source=nhx", False), ("radte_initial_model=generax", False),
    ("gene_evolution_statistics_only=1", False), ("gene_evolution_plot_only=1", False),
    ("run_tree_dating=1", False), ("aioi_support_draws=-1", False), ("aioi_rooting=other", False),
    ("reconciliation_backend=unknown", False), ("artifact_stale_policy=reuse", False),
])
def test_reconciliation_guards(setting, ok):
    script = CORE[CORE.index("validate_reconciliation_backend() {"):CORE.index("# One scratch file per active alignment")]
    script += """
reconciliation_backend=aioi
gene_evolution_profile=default
run_generax=0
generax_rec_model=UndatedDL
treevis_event_method=species_overlap
treevis_support_value=auto
rsc_event_source=auto
tree_rooting_method=mad
run_tree_dating=0
run_reconciliation=0
""" + setting + "\nvalidate_reconciliation_backend\necho \"$aioi_rooting\""
    result = subprocess.run(["bash", "-eu", "-c", script], capture_output=True, text=True)
    if ok:
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == ("fixed" if "reconciliation" in setting or setting.endswith("=fixed") else "all")
    else:
        assert result.returncode and result.stderr


def test_legacy_iqtree_and_reconciliation_stage_boundaries_still_parse():
    for start, end in [('task="IQ-TREE"', 'task="Gene tree rooting"'),
                       ('task="GeneRax"', 'task="NWKIT reconciliation"')]:
        subprocess.run(["bash", "-n"], input=CORE[CORE.index(start):CORE.index(end)], text=True, check=True)


def test_generax_statistics_reuses_both_legacy_tree_slots(tmp_path):
    setters = CORE[CORE.index("set_analysis_file() {"):CORE.index("set_default_analysis_files() {")]
    script = r"""
source "$1/gg_util.sh"
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD og_id=OG1
reconciliation_backend=generax gene_nwkit_identity=test tree_rooting_method=mad
input_sequence_mode=cds genetic_code=1 GG_TASK_CPUS=1 gene_tree_model=GTR+R4 generax_rec_model=UndatedDL
run_generax=0 statistics_reuse_generax=1 gg_skip_disabled_artifact_checks=1
file_og_generax_nwk=gene.nwk file_og_generax_xml=gene.xml file_og_generax_nhx=gene.nhx
file_og_iqtree_generax_ufboot=bootstrap.nwk species_tree_pruned=S.nwk
file_og_rooted_tree_analysis=initial.nwk file_og_unrooted_tree_analysis=ml.nwk file_og_trimmed_aln_analysis=aln.fa
""" + setters + DISPATCH + r"""
[[ $lca_input_rooted_tree == gene.nhx && $file_og_unrooted_tree_analysis == bootstrap.nwk ]]
"""
    (tmp_path / "bootstrap.nwk").write_text("((A,B)99,C);")
    command = ["bash", "-eu", "-c", script, "_", WORKFLOW / "support"]
    missing = subprocess.run(command, cwd=tmp_path, text=True, capture_output=True)
    assert missing.returncode == 1 and "Statistics-only resume" in missing.stderr, missing.stderr
    (tmp_path / "gene.nhx").write_text("((A,B)[&&NHX:D=N],C);")
    subprocess.run(command, cwd=tmp_path, check=True, capture_output=True)


@pytest.mark.parametrize("name,flag,boundary", [
    ("reconciliation", "run_reconciliation", 'if [[ ${reconciliation_needs_update}'),
    ("tree_dating", "run_tree_dating", 'if [[ ${tree_dating_needs_update}'),
    ("codeml_two_ratio", "run_codeml_two_ratio", 'if [[ ${codeml_two_ratio_needs_update}'),
    ("summary", "run_summary", 'if [[ ${summary_needs_update}'),
])
def test_disabled_stage_cannot_supply_unverified_aioi_inputs(tmp_path, name, flag, boundary):
    start = CORE.index("summary_legacy_policy=" if name == "summary" else f"gg_artifact_prepare_stage {name}_needs_update")
    check = CORE[start:CORE.index(boundary, start)]
    script = AIOI_GUARD + f"""
source "$1/gg_util.sh"
gg_support_dir=$1
reconciliation_backend=aioi artifact_stale_policy=stop artifact_legacy_policy=rebuild
file_og_rooted_tree_analysis=$PWD/tree.nwk
{flag}=0
{name}_provenance_args=(--logical-root "$PWD" --workspace-root "$PWD" --step {name} --family-id OG1
  --manifest "$PWD/OG1.json" --output "table=$PWD/old")
""" + check
    (tmp_path / "tree.nwk").write_text("(A:1,B:2);")
    for present in (False, True):
        if present:
            (tmp_path / "old").write_text("unverified")
        result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support"],
                                cwd=tmp_path, text=True, capture_output=True)
        assert result.returncode == (1 if present else 0), result.stdout + result.stderr
        if present:
            assert "aioi" in result.stderr and (tmp_path / "old").read_text() == "unverified"
            assert not (tmp_path / "OG1.json").exists()


@pytest.mark.parametrize("stage,flag", [
    ("query_fasta", "run_extract_query_fasta"), ("query_blast", "run_query_blast"),
    ("primary_fasta", "run_extract_primary_fasta"), ("mafft", "run_mafft"),
    ("alignment_stats_original", "run_alignment_stats_original"),
    ("alignment_stats_cleaned", "run_alignment_stats_cleaned"),
    ("expression", "run_generate_expression_matrix"), ("gff_info", "run_collect_gff_info"),
    ("rpsblast", "run_rps_blast"), ("uniprot_annotation", "run_uniprot_annotation"),
    ("cdskit_localize", "run_cdskit_localize"), ("promoter_fasta", "run_extract_promoter_fasta"),
    ("fimo", "run_fimo"),
])
def test_disabled_gene_inputs_stop_before_the_next_producer(tmp_path, stage, flag):
    # Exercise the actual legacy-policy decision and the next producer boundary.
    start = CORE.index(f"gg_artifact_prepare_stage {stage}_needs_update")
    check = CORE[start:CORE.index("  gg_step_start", start)]
    if stage == "query_blast":
        check = 'if [[ "$mode_gene_evolution" == query2family ]]; then\n' + check
    path = tmp_path / "old"
    old = ">A_a_x\nATGGGG\n>B_b_x\nATGTAC\n>C_c_x\nATGAAA\n"
    if stage.startswith("alignment_stats_"):
        old = "No_of_taxa\tAlignment_length\n99\t123\n"
    path.write_text(old)
    script = AIOI_GUARD + f"""
source "$1/gg_util.sh"
gg_support_dir=$1 mode_gene_evolution=query2family
reconciliation_backend=$2 artifact_legacy_policy=rebuild artifact_stale_policy=stop
{flag}=0
{stage}_provenance_args=(--logical-root "$PWD" --workspace-root "$PWD" --step {stage} --family-id OG1
    --manifest "$PWD/OG1.json" --output "data=$PWD/old")
""" + check + """
  exit 91
fi
cp old consumed
"""
    for backend in ("aioi", "generax"):
        result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", backend],
                                cwd=tmp_path, text=True, capture_output=True)
        if backend == "aioi":
            assert result.returncode == 1 and flag in result.stderr, result.stdout + result.stderr
            assert not (tmp_path / "consumed").exists()
        else:
            assert result.returncode == 0 and (tmp_path / "consumed").read_text() == old
        assert not (tmp_path / "OG1.json").exists() and path.read_text() == old


ENTRY = (WORKFLOW / "gg_gene_evolution_entrypoint.sh").read_text()
FAMILY_SETUP = AIOI_GUARD + ENTRY[ENTRY.index("### Start: Modify"):ENTRY.index("### End: Modify")] + r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD/output og_id=OG1
source "$gg_support_dir/gg_util/06_workspace_validation.sh"
source "$gg_support_dir/gg_util/07_execution_runtime.sh"
reconciliation_backend=aioi artifact_legacy_policy=rebuild artifact_stale_policy=stop
species_label_parser=taxonomic species_label_regex= species_label_map_tsv=
csubst_max_arity=2 genetic_code=1
""" + CORE[CORE.index("file_og_cds_fasta="):CORE.index("# Include declared destinations")]


@pytest.mark.parametrize("stage", ["asr", "regression"])
def test_untracked_trait_bundles_cannot_enter_aioi_statistics(tmp_path, stage):
    if stage == "asr":
        start = CORE.index('task="Ancestral reconstruction of intron')
        end = CORE.index('task="NWKIT OU shift detection"')
        prepare = "gg_artifact_prepare_stage asr_intron_needs_update"
        contract, flag = "asr_intron_provenance_args", "run_asr_intron"
    else:
        start = CORE.index('task="Expression-trait phylogenetic regression"')
        end = CORE.index('task="IQ-TREE ancestral codon')
        prepare = "gg_artifact_prepare_stage rsc_needs_update"
        contract, flag = "rsc_check_args", "run_expression_trait_pgls"
    boundary = CORE.index(prepare, start)
    summary = CORE[CORE.index('task="summary statistics"'):CORE.index('task="Synteny neighborhood grouping"')]
    script = FAMILY_SETUP + r"""
run_asr_intron=0 run_expression_trait_pgls=0 run_native_ou=0
file_og_dated_tree_analysis=$PWD/G.nwk file_og_rooted_tree_analysis=$PWD/G.nwk
file_og_unrooted_tree_analysis=$PWD/G.nwk file_og_untrimmed_aln_analysis= file_og_trimmed_aln_analysis=
intron_gain_rate=$3 retrotransposition_rate=0.1 rsc_event_source=lca pgls_run_rsc=1
species_tree_pruned=$PWD/S.nwk file_sp_trait=$PWD/trait.tsv
nwkit() { [[ $1 == --version ]] && echo fixture; }
""" + CORE[start:boundary] + r"""
if [[ $2 == seed ]]; then
  previous=
  for arg in "${""" + contract + r"""[@]}"; do
    if [[ $previous == --output ]]; then
      path=${arg#*=}
      mkdir -p "${path%/*}"
      case "${arg%%=*}" in
        asr_summary)
          printf 'branch_id\tparent\tnode_class\tname\tnum_intron\tis_imputed\tp_intron_present\tp_intron_absent\n' > "$path"
          printf '0\t-1\troot\t\tNA\tfalse\t0.99\t0.01\n1\t0\tleaf\tA\t1\tfalse\t1\t0\n2\t0\tleaf\tB\t0\tfalse\t0\t1\n' >> "$path" ;;
        asr_model) printf 'intron_gain_rate\n%s\n' "$intron_gain_rate" > "$path" ;;
        regression|comparison)
          printf 'analysis_method\taggregation\tanalysis_id\tresponse\tpredictor_type\tterm\tcoefficient\tp_value\tinference_status\toptimizer_converged\n' > "$path"
          printf 'species_nwkit\tsum\told\texpression\tcontinuous\tsalt\t99\t0.001\tok\tyes\n' >> "$path" ;;
        *) printf 'status\nold\n' > "$path" ;;
      esac
    fi
    previous=$arg
  done
  exit 0
fi
""" + CORE[boundary:end] + summary + 'printf "%s\\n" "${summary_input_files[@]}" > consumed'
    for name in ("G.nwk", "S.nwk"):
        (tmp_path / name).write_text("(A:1,B:1);")
    (tmp_path / "trait.tsv").write_text("species\tsalt\nA\t0\nB\t1\n")
    family_path(tmp_path, "character_gff_info/OG1_gff.tsv").write_text("gene\tintron\nA\t1\nB\t0\n")
    family_path(tmp_path, "character_expression/OG1_expression.tsv").write_text("gene\tleaf\nA\t1\nB\t2\n")

    def run(mode, rate):
        return subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support", mode, rate],
                              cwd=tmp_path, text=True, capture_output=True)

    seeded = run("seed", "0.1")
    assert seeded.returncode == 0, seeded.stdout + seeded.stderr
    sentinel = {p: p.read_bytes() for p in (tmp_path / "output").rglob("*") if p.is_file()}
    assert len(sentinel) >= 4 and any(b"99" in data for data in sentinel.values())
    stopped = run("summary", "0.3")
    assert stopped.returncode == 1 and flag in stopped.stderr, stopped.stdout + stopped.stderr
    assert not (tmp_path / "consumed").exists()
    assert all(p.read_bytes() == data for p, data in sentinel.items())


@pytest.mark.parametrize("problem", [
    "archive", "missing_archive", "table", "empty_search", "empty_ancestral", "empty_scan", "untracked_scan", "current",
])
def test_aioi_csubst_requires_current_archive_and_new_results(tmp_path, problem):
    extract = CORE[CORE.index("gg_extract_expected_zip_prefix() {"):CORE.index("delete_preexisting_tmp_dir=")]
    block = CORE[CORE.index('task="IQ-TREE ancestral codon'):CORE.index("if [[ ${gene_evolution_plot_only} -eq 1 ]]; then\n  # Run flags")]
    script = FAMILY_SETUP + r"""
file_og_rooted_tree_analysis=$PWD/G.nwk file_og_trimmed_aln_analysis=$PWD/aln.fa file_sp_trait=
csubst_max_arity=2 csubst_nonsyn_recode=no codon_model=GY genetic_code=1 GG_TASK_CPUS=1
run_iqtree_anc=0 run_csubst=0 run_csubst_scan=0 run_summary=1
case "$2" in
  empty_search|missing_archive) run_csubst=1 ;;
  empty_ancestral) run_iqtree_anc=1 ;;
  empty_scan) run_csubst_scan=1 file_sp_trait=$PWD/traits.tsv ;;
  untracked_scan) file_sp_trait=$PWD/traits.tsv ;;
esac
nwkit() { cat G.nwk; }
build_iqtree_mem_args() { IQTREE_MEM_ARGS=(); }
iqtree() { echo iqtree >> calls; }
csubst() { if [[ "$2" != -h ]]; then echo "$1" >> calls; fi; }
write_csubst_foreground_table() { cp "$1" "$2"; }
""" + extract + block + 'echo summary >> calls'
    (tmp_path / "G.nwk").write_text("((A:1,B:1):1,C:2);")
    (tmp_path / "aln.fa").write_text(">A\nATG\n>B\nATA\n>C\nATC\n")
    (tmp_path / "traits.tsv").write_text("species\tsalt\nA\t1\nB\t0\nC\t0\n")
    archive = family_path(tmp_path, "iqtree_anc/OG1_iqtree.anc.zip")
    with ZipFile(archive, "w") as bundle:
        old = problem in ("archive", "empty_ancestral")
        bundle.writestr("OG1.iqtree.anc/csubst.nwk", "((A:5,B:5):5,C:10);" if old else (tmp_path / "G.nwk").read_text())
    table = family_path(tmp_path, "csubst_b/OG1_csubst_b.tsv")
    table.write_text("branch_id\tomega\n0\t99\n")
    family_path(tmp_path, "csubst_cb_stats/OG1_csubst_cb_stats.tsv").write_text("arity\n2\n")
    if problem == "missing_archive":
        for path in (archive, table, tmp_path / "output/csubst_cb_stats/OG1_csubst_cb_stats.tsv"):
            path.unlink()
    if problem == "untracked_scan":
        family_path(tmp_path, "csubst_scan/OG1_csubst_scan.tsv").write_text("branch_id\tsite\n0\t99\n")
        family_path(tmp_path, "csubst_scan_units/OG1_csubst_scan_units.tsv").write_text("unit\n1\n")
        with ZipFile(family_path(tmp_path, "csubst_scan_audit/OG1_csubst_scan_audit.zip"), "w") as audit:
            audit.writestr("OG1.csubst_scan_audit/csubst.log", "old result")
    before = {p: p.read_bytes() for p in (tmp_path / "output").rglob("*") if p.is_file()}
    # Seed the exact CSUBST contract against the old archive, or a current
    # archive alone. No inference process is needed to record these fixtures.
    anc = block.index("gg_artifact_prepare_stage iqtree_anc_needs_update")
    search = block.index('task="CSUBST"')
    check = block.index("gg_artifact_prepare_stage csubst_needs_update")
    seed = script[:script.index(block)] + block[:anc]
    if problem not in ("archive", "missing_archive", "empty_ancestral"):
        seed += 'gg_artifact_record "${iqtree_anc_provenance_args[@]}"\n'
    if problem in ("archive", "empty_ancestral", "empty_scan", "untracked_scan", "current"):
        seed += block[search:check] + 'gg_artifact_record "${csubst_provenance_args[@]}"'
    command = ["/bin/bash", "-eo", "pipefail", "-c"]
    args = ["_", WORKFLOW / "support", problem]
    recorded = subprocess.run([*command, seed, *args], cwd=tmp_path, text=True, capture_output=True)
    assert recorded.returncode == 0, recorded.stdout + recorded.stderr
    result = subprocess.run([*command, script, *args], cwd=tmp_path, text=True, capture_output=True)
    calls = tmp_path / "calls"
    if problem == "current":
        assert result.returncode == 0, result.stdout + result.stderr
    else:
        assert result.returncode == 1 and "CSUBST" in result.stderr, result.stdout + result.stderr
    expected = {"empty_search": "search\n", "empty_ancestral": "iqtree\n", "empty_scan": "scan\n", "current": "summary\n"}
    assert (calls.read_text() if calls.exists() else "") == expected.get(problem, "")
    assert all(p.read_bytes() == data for p, data in before.items())
    if problem == "missing_archive":
        assert not archive.exists() and not table.exists()


def family_path(tmp_path, name):
    path = tmp_path / "output" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


@pytest.mark.parametrize("mode", ["orthogroup", "query2family"])
def test_disabled_extraction_cannot_replace_aioi_family(tmp_path, mode):
    subset = ">A_a_x\nATG\n>B_b_x\nATC\n>C_c_x\nATT\n"
    full = subset + ">D_d_x\nATA\n"
    (tmp_path / "full.fa").write_text(full)
    (tmp_path / "iq.nwk").write_text("((A_a_x,B_b_x),C_c_x,D_d_x);")
    (tmp_path / "root.nwk").write_text("((A_a_x,B_b_x),(C_c_x,D_d_x));")
    (tmp_path / "query.fa").write_text(">A_a_x\nATG\n")
    old = {
        "nwk/OG1_orthogroup_extraction.nwk": b"(A_a_x,B_b_x,C_c_x);",
        "rooted_nwk/OG1_orthogroup_extraction.rooted.nwk": b"((A_a_x,B_b_x),C_c_x);",
        "fasta/OG1_orthogroup_extraction.fa.gz": gzip.compress(subset.encode()),
    }
    for name, data in old.items():
        family_path(tmp_path, "orthogroup_extraction_" + name).write_bytes(data)
    setters = CORE[CORE.index("set_analysis_file() {"):CORE.index("set_default_analysis_files() {")]
    script = FAMILY_SETUP + setters + r"""
source "$gg_support_dir/gg_util.sh"
mode_gene_evolution=$2 artifact_stale_policy=rebuild run_orthogroup_extraction=0 GG_TASK_CPUS=1
file_og_trimmed_aln_analysis=$PWD/full.fa file_og_iqtree_tree=$PWD/iq.nwk file_og_rooted_tree=$PWD/root.nwk
file_og_unrooted_tree_analysis=$file_og_iqtree_tree file_og_rooted_tree_analysis=$file_og_rooted_tree
file_query_gene= file_og_query_blast=
if [[ $2 == query2family ]]; then file_query_gene=$PWD/query.fa; fi
gg_step_start() { [[ "$1" == 'aioi DTLX' ]] || exit 91; }
run_aioi_family() {
  printf '%s\n' "$file_og_trimmed_aln_analysis" "$file_og_unrooted_tree_analysis" "$file_og_rooted_tree_analysis"
  exit 0
}
""" + CORE[CORE.index('task="Orthogroup extraction with NWKIT"'):CORE.index('task="NWKIT reconciliation"')]
    result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", mode],
                            cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.splitlines()[-3:] == [str(tmp_path / name) for name in ("full.fa", "iq.nwk", "root.nwk")]
    for name, data in old.items():
        assert family_path(tmp_path, "orthogroup_extraction_" + name).read_bytes() == data


@pytest.mark.parametrize("method", ["mad", "reconciliation"])
def test_aioi_all_roots_still_needs_verified_query_clade(tmp_path, method):
    # Stop at the extraction boundary, before NWKIT reads the seed clade.
    paths = CORE[CORE.index("file_og_orthogroup_extraction_nwk="):CORE.index("file_og_dated_tree=")]
    block = CORE[CORE.index('task="Gene tree rooting"'):CORE.index("  comma_separated_genes=$(")]
    script = r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD/output og_id=OG1
source "$gg_support_dir/gg_util.sh"
reconciliation_backend=aioi aioi_rooting=all artifact_legacy_policy=rebuild artifact_stale_policy=stop
mode_gene_evolution=query2family input_sequence_mode=cds genetic_code=1
tree_rooting_method=$2 run_tree_root=$3 run_orthogroup_extraction=1
gene_nwkit_identity=test species_label_parser=taxonomic species_label_regex= species_label_map_tsv=
species_tree_pruned=$PWD/S.nwk reconciliation_duplication_cost=1 reconciliation_loss_cost=1
file_og_iqtree_tree=$PWD/iq.nwk file_og_unrooted_tree_analysis=$PWD/iq.nwk
aioi_ml_sha256=$(gg_runtime_file_sha256 "$file_og_iqtree_tree")
file_og_trimmed_aln_analysis=$PWD/aln.fa file_query_gene=$PWD/query.fa file_og_query_blast=
nwkit() {
  [[ $1 == root ]]
  printf '((A_a_x,B_b_x),C_c_x);\n' > OG1.root.tmp.nwk
  if [[ "$2 $3" == "--method reconciliation" ]]; then cp OG1.root.tmp.nwk OG1.root_candidates.nwk; fi
  echo root >> calls
}
""" + paths + block + '  cp "$subtree_input" selected.nwk\nfi'
    (tmp_path / "S.nwk").write_text("((A_a,B_b),C_c);")
    (tmp_path / "iq.nwk").write_text("(A_a_x,B_b_x,C_c_x);")
    seeds = ">A_a_x\nAAA\n>B_b_x\nCCC\n"
    (tmp_path / "query.fa").write_text(seeds)
    (tmp_path / "aln.fa").write_text(seeds + ">C_c_x\nGGG\n")
    old = "((A_a_x,C_c_x),B_b_x);"
    root = family_path(tmp_path, "aioi_initial_tree/OG1_root.nwk")
    root.write_text(old)
    family_path(tmp_path, "rooted_tree_log/OG1_root.txt").write_text(f"tree_rooting_method={method}\n")
    if method == "reconciliation":
        family_path(tmp_path, "root_candidates/OG1_roots.nwk").write_text(old)

    def run(enabled):
        return subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", method, enabled],
                              cwd=tmp_path, text=True, capture_output=True)

    stopped = run("0")
    assert stopped.returncode == 1 and "run_tree_root" in stopped.stderr, stopped.stdout + stopped.stderr
    assert root.read_text() == old and not (tmp_path / "selected.nwk").exists()
    for enabled in ("1", "0"):
        result = run(enabled)
        assert result.returncode == 0, result.stdout + result.stderr
        assert (tmp_path / "selected.nwk").read_text().strip() == "((A_a_x,B_b_x),C_c_x);"
        (tmp_path / "selected.nwk").unlink()
    assert (tmp_path / "calls").read_text() == "root\n"


def test_aioi_mapdnds_requires_both_current_fit_and_branch_estimates(tmp_path):
    extract = CORE[CORE.index("gg_extract_expected_zip_prefix() {"):CORE.index("delete_preexisting_tmp_dir=")]
    paths = CORE[CORE.index("file_og_mapdnds_table="):CORE.index("file_og_codeml_two_ratio=")]
    stages = CORE[CORE.index('task="Parameter estimation for mapdNdS"'):CORE.index('task="CodeML two-ratio model"')]
    script = AIOI_GUARD + r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD/output dir_tmp=$PWD og_id=OG1
source "$gg_support_dir/gg_util.sh"
reconciliation_backend=aioi artifact_legacy_policy=rebuild artifact_stale_policy=$4
file_og_rooted_tree_analysis=$PWD/G.nwk file_og_trimmed_aln_analysis=$PWD/aln.fa
file_species_genetic_code= genetic_code=1 gene_nwkit_identity=test GG_TASK_CPUS=1
run_mapdnds_parameter_estimation=$2 run_mapdnds=$3
nwkit() {
  [[ $1 == mapdnds ]]
  local model
  printf -v model '{"tree":"%s"}' "$(<"$file_og_rooted_tree_analysis")"
  if [[ "$*" == *--model-out* ]]; then
    printf '%s\n' "$model" > OG1.mapdnds_parameter/model.json
  else
    [[ $(<OG1.mapdnds_parameter/model.json) == "$model" ]]
  fi
  if [[ "$*" == *--outfile* ]]; then
    cp "$file_og_rooted_tree_analysis" dn.nwk
    cp dn.nwk ds.nwk
    cp "$gg_workspace_dir/current.tsv" branches.tsv
  fi
  echo mapdnds >> "$gg_workspace_dir/calls"
}
""" + extract + paths + stages
    tree = tmp_path / "G.nwk"
    tree.write_text("(A:1,B:2);")
    (tmp_path / "aln.fa").write_text(">A\nATG\n>B\nATT\n")
    old_tree = "(A:5,B:6);"
    with ZipFile(family_path(tmp_path, "mapdnds_parameter/OG1_parameter.zip"), "w") as archive:
        archive.writestr("OG1.mapdnds_parameter/model.json", '{"tree":"' + old_tree + '"}')
    dn = family_path(tmp_path, "mapdnds_dn_tree/OG1_mapdNdS.dN.nwk")
    dn.write_text(old_tree)
    family_path(tmp_path, "mapdnds_ds_tree/OG1_mapdNdS.dS.nwk").write_text(old_tree)
    table = family_path(tmp_path, "mapdnds_branch/OG1_mapdNdS.tsv")
    old = "branch_id\tnode_name\tds\tdn\tomega\n0\tA\t1\t99\t99\n1\tB\t1\t99\t99\n"
    table.write_text(old)
    (tmp_path / "current.tsv").write_text(old.replace("99", "1"))

    def run(fit, mapping, expected=0, policy="stop"):
        result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", fit, mapping, policy],
                                cwd=tmp_path, text=True, capture_output=True)
        assert result.returncode == expected, result.stdout + result.stderr
        return result.stderr

    assert "run_mapdnds_parameter_estimation" in run("0", "0", 1)
    assert "run_mapdnds_parameter_estimation" in run("0", "1", 1)
    assert "run_mapdnds" in run("1", "0", 1)
    assert table.read_text() == old and not (tmp_path / "output/artifact_provenance/OG1.mapdnds.json").exists()
    run("0", "1")
    run("0", "0")
    assert "99" not in table.read_text() and (tmp_path / "calls").read_text().splitlines() == ["mapdnds"] * 2
    tree.write_text("(A:3,B:4);")
    run("0", "0", 3)
    run("0", "0", policy="rebuild")
    assert dn.read_bytes() == tree.read_bytes()


def test_aioi_codeml_rebuild_requires_a_new_table(tmp_path):
    block = CORE[CORE.index('task="CodeML two-ratio model"'):CORE.index('task="Ancestral reconstruction of intron')]
    script = AIOI_GUARD + r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD/output og_id=OG1 genetic_code=1
source "$gg_support_dir/gg_util.sh"
reconciliation_backend=aioi artifact_stale_policy=stop artifact_legacy_policy=rebuild
file_og_rooted_tree_analysis=$PWD/G.nwk file_og_trimmed_aln_analysis=$PWD/aln.fa file_sp_trait=$PWD/trait.tsv
file_og_codeml_two_ratio=$dir_output_active/codeml_two_ratio/OG1_codeml.two_ratio.tsv
run_codeml_two_ratio=$2
binarize_species_trait() { cp "$1" "$2"; }
write_species_trait_foreground_regex_table() { printf 'species\n' > "$2"; }
""" + block
    (tmp_path / "G.nwk").write_text("(A:1,B:2);\n")
    (tmp_path / "aln.fa").write_text(">A\nATG\n>B\nATT\n")
    (tmp_path / "trait.tsv").write_text("species\nA\nB\n")
    table = tmp_path / "output/codeml_two_ratio/OG1_codeml.two_ratio.tsv"
    table.parent.mkdir(parents=True)
    old = "foreground_omega_other_tree\n99\n"
    table.write_text(old)
    for enabled in ("0", "1"):
        result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", enabled],
                                cwd=tmp_path, text=True, capture_output=True)
        assert result.returncode == 1 and "CodeML" in result.stderr, result.stdout + result.stderr
        assert table.read_text() == old
        assert not (tmp_path / "output/artifact_provenance/OG1.codeml_two_ratio.json").exists()


@pytest.mark.parametrize("backend", ["generax", "aioi"])
def test_summary_uses_selected_tree_without_misattributing_initial_root(tmp_path, backend):
    setup = CORE[CORE.index('task="summary statistics"'):CORE.index('task="Synteny neighborhood grouping"')]
    calls = CORE[CORE.index('if [[ ${summary_needs_update}'):CORE.index("  #--csubst_cb_stats")]
    script = """
reconciliation_backend=$1
file_og_rooted_log=initial.log
file_og_synteny=synteny.tsv treevis_synteny=0 treevis_synteny_similarity=0
run_native_ou=0 file_og_native_ou_prefix=ou file_og_expression=expression.tsv
run_expression_trait_pgls=0 file_og_gene_pgls=pgls_gene_tree/OG1_gene_tree_PGLS.tsv
file_og_rooted_tree_analysis=G.nwk file_og_unrooted_tree_analysis=G.nwk
species_tree_pruned=S.nwk lca_input_rooted_tree=G.nwk
run_tree_pruning=0 run_summary=1 summary_needs_update=1
run_generax=0 statistics_reuse_generax=0
gg_step_start() { :; }
python() { printf '%s\\n' "$@" > "${1##*/}.args"; }
""" + setup + 'printf "%s\\n" "${summary_input_files[@]}" > summary.inputs\n' + calls + "\nfi"
    legacy = tmp_path / "pgls_gene_tree/OG1_gene_tree_PGLS.tsv"
    legacy.parent.mkdir()
    legacy.write_text("trait\tvariable\tcoef\nsalt\tomega\t99\n")
    (tmp_path / "G.nwk").write_text("(A:1,B:1);")
    (tmp_path / "expression.tsv").write_text("gene\tleaf\nA\t2\nB\t9\n")
    (tmp_path / "ou.model.json").write_text('{"shifts":[99],"tree":"(A:1,B:1);"}')
    (tmp_path / "initial.log").write_text("tree_rooting_method=mad\n")
    (tmp_path / "S.nwk").write_text("(A,B);")
    subprocess.run(["bash", "-e", "-c", script, "_", backend], cwd=tmp_path, check=True)
    (tmp_path / "synteny.tsv").write_text("node_name\tgroup_id\toffset\nA\t99\t2\n")
    stopped = subprocess.run(["bash", "-e", "-c", script, "_", backend], cwd=tmp_path, text=True, capture_output=True)
    if backend == "aioi":
        assert stopped.returncode == 1 and "treevis_synteny" in stopped.stderr
    else:
        assert stopped.returncode == 0
    summary = (tmp_path / "orthogroup_statistics.py.args").read_text().splitlines()
    branches = (tmp_path / "species_branch_statistics.py.args").read_text().splitlines()
    assert branches[branches.index("--gene-tree") + 1] == "G.nwk"
    assert ("--generax-tree" in branches) == (backend == "generax")
    for flag in ("--rooted_tree", "--unrooted_tree"):
        assert summary[summary.index(flag) + 1] == "G.nwk"
    assert summary[summary.index("--rooting_log") + 1] == ("initial.log" if backend == "generax" else "")
    inputs = (tmp_path / "summary.inputs").read_text().splitlines()
    assert ("ou.model.json" in inputs) == (backend == "generax")
    assert summary[summary.index("--native_ou_model") + 1] == ("ou.model.json" if backend == "generax" else "")
    path = str(legacy.relative_to(tmp_path))
    assert (path in (tmp_path / "summary.inputs").read_text().splitlines()) == (backend == "generax")
    assert summary[summary.index("--gene_pgls_stats") + 1] == (path if backend == "generax" else "")


def test_transcriptome_quantification_only_never_dispatches_mintx():
    core = (WORKFLOW / "core/gg_transcriptome_generation_core.sh").read_text()
    start = core.index('if [[ "${requested_assembly_method}" == mintx ]]')
    route = core[start:core.index("# Setting modes", start)]
    script = 'requested_assembly_method=mintx\nrun_mintx_species() { return 37; }\n' + route
    for quant, expected in (("0", 37), ("1", 0)):
        result = subprocess.run(["bash", "-eu", "-c", script + '[[ "$requested_assembly_method" == auto ]]'],
                                env={**os.environ, "quantification_only": quant})
        assert result.returncode == expected


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize(("datatype", "model", "rooting"), [("dna", "GTR+R4", "fixed"), ("aa", "LG+R4", "all")])
def test_active_tree_and_real_provenance(tmp_path, monkeypatch, datatype, model, rooting, storage):
    """Pass the post-extraction paths through the core to the actual artifact writer."""
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    functions = CORE[CORE.index("gene_evolution_model_is_aa() {"):CORE.index("write_species_trait_foreground_regex_table() {")]
    setters = CORE[CORE.index("set_analysis_file() {"):CORE.index("set_default_analysis_files() {")]
    paths = CORE[CORE.index("file_og_iqtree_generax_ufboot="):CORE.index("file_og_rooted_log=")]
    family = tmp_path / "output/orthogroup"

    def enable_zip():
        inventory = store.family_inventory_path(family, "OG1")
        inventory.mkdir(parents=True)
        monkeypatch.setenv("GG_FAMILY_OUTPUT_ROOT", str(family))
        monkeypatch.setenv("GG_FAMILY_OUTPUT_INVENTORY", str(inventory))

    if storage == "zip":
        enable_zip()
    for name, contents in {
        "trimmed/subset.fa": ">A_a_x\nACG\n>B_b_x\nACA\n>C_c_x\nGCA\n",
        "iq/subset.nwk": "(A_a_x,B_b_x,C_c_x);", "rooted/subset.nwk": "((A_a_x,B_b_x),C_c_x);",
        "parameters/species.nwk": "((A_a,B_b),C_c);",
    }.items():
        path = family / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(contents)
    script = r"""
set -euo pipefail
gg_support_dir=$1
source "$gg_support_dir/gg_util.sh"
gg_workspace_dir=$PWD
gg_workspace_output_dir=$PWD/output
mode_gene_evolution=orthogroup
dir_output_active=$PWD/output/orthogroup
og_id=OG1
reconciliation_backend=aioi
""" + paths + r"""
if [[ "$2" == fixed && ! -e "$file_og_rooted_tree" ]]; then
  mkdir -p "${file_og_rooted_tree%/*}"
  printf '((A:1,B:1):1,C:1);\n' > "$file_og_rooted_tree"
  _gg_record_family_output "$file_og_rooted_tree"
fi
gene_nwkit_identity=test
species_tree_pruned=$dir_output_active/parameters/species.nwk
species_label_parser=extended-taxonomic
species_label_regex=""
species_label_map_tsv=""
GG_TASK_CPUS=2
GG_MEM_TOOL_GB=3
genetic_code=1
aioi_rooting=$2
gene_tree_model=$3
input_sequence_mode=cds
aioi_support_draws=${aioi_support_draws:-0}
file_og_trimmed_aln_analysis=$dir_output_active/trimmed/subset.fa
file_og_unrooted_tree_analysis=$dir_output_active/iq/subset.nwk
file_og_rooted_tree_analysis=$dir_output_active/rooted/subset.nwk
task=aioi
""" + functions + setters + r"""
seqkit() {
  printf '%s\n' "$@" > seqkit.args
  if [[ "$1" == translate ]]; then printf '>A_a_x_frame=1\nT\n>B_b_x_frame=1\nT\n>C_c_x_frame=1\nA\n'; else cp "$4" "$6"; fi
}
""" + NATIVE_PRODUCER + r"""
run_generax=0 statistics_reuse_generax=0
unset file_og_generax_nwk file_og_iqtree_generax_ufboot
aioi_ml_sha256=$(gg_runtime_file_sha256 "$file_og_unrooted_tree_analysis")
aioi_rooted_sha256=$(gg_runtime_file_sha256 "$file_og_rooted_tree_analysis")
""" + DISPATCH + r"""
expected=observed.nwk
if [[ "${aioi_gzip:-1}" == 0 ]]; then expected=fit.gene_tree.nwk; fi
[[ "$file_og_rooted_tree_analysis" == "$PWD/output/aioi/orthogroup/OG1/fit/$expected" ]]
[[ "$file_og_unrooted_tree_analysis" == "$file_og_rooted_tree_analysis" ]]
[[ "$lca_input_rooted_tree" == "$file_og_rooted_tree_analysis" ]]
[[ "$species_tree_pruned" == "$PWD/output/aioi/orthogroup/OG1/fit/species.nwk" ]]
gene_family_run_token=fixture
python "$gg_support_dir/gene_family_output_store.py" mark-running --root "$dir_output_active" --family-id "$og_id" --run-token "$gene_family_run_token"
publish_aioi_tree
"""
    result = subprocess.run(["bash", "-c", script, "_", str(WORKFLOW / "support"), rooting, model],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    args = (tmp_path / "aioi.args").read_text().splitlines()
    assert args[args.index("--datatype") + 1] == datatype
    assert args[args.index("--source-alignment") + 1] == str(family / "trimmed/subset.fa")
    tree = "rooted" if rooting == "fixed" else "iq"
    assert args[args.index("--gene-tree") + 1] == str(family / tree / "subset.nwk")
    assert (tmp_path / "seqkit.args").read_text().splitlines()[0] == ("translate" if datatype == "aa" else "seq")
    assert (family / "artifact_provenance/OG1.aioi.json").is_file()
    manifest = family / "artifact_provenance/OG1.aioi.json"
    before = manifest.read_bytes()

    def check_published_tree(reader, archived):
        relative = Path("rooted_tree/OG1_root.nwk")
        if archived:
            store.enqueue_family_archive(family, "orthogroup", "OG1")
            owner = store.orthogroup_id_from_name
            stats = store.drain_archive_queue(family, "orthogroup", owner)
            assert stats["archived_files"] and not (family / relative).exists()
            archive = store.GeneFamilyOutputStore(family)
            destination = tmp_path / reader
            archive.materialize_families({"OG1"}, owner, destination_root=destination, subdirs={"rooted_tree"})
            assert (destination / relative).read_text() == G
            archive.materialize_family("OG1", owner)
        assert (family / relative).read_text() == G
        if rooting == "fixed":
            assert (family / "aioi_initial_tree/OG1_root.nwk").read_text() == "((A:1,B:1):1,C:1);\n"

    check_published_tree("first", storage == "zip")

    def retry(root_option=rooting, **overrides):
        return subprocess.run(["bash", "-c", script, "_", str(WORKFLOW / "support"), root_option, model],
                              env={**os.environ, "artifact_stale_policy": "stop", **overrides},
                              cwd=tmp_path, capture_output=True, text=True)

    changed_root = "all" if rooting == "fixed" else "fixed"
    for options in ({"aioi_gzip": "0"}, {"root_option": changed_root}):
        stopped = retry(**options)
        assert stopped.returncode == 3, stopped.stdout + stopped.stderr
        assert manifest.read_bytes() == before
        assert (tmp_path / "producer.calls").read_text() == "call\n"
    switch_to_zip = storage == "files" and rooting == "all"
    if switch_to_zip:
        enable_zip()
    replay = retry(aioi_support_draws="17", aioi_support_seed="29")
    assert replay.returncode == 0, replay.stdout + replay.stderr
    check_published_tree("replay", storage == "zip" or switch_to_zip)
    rebuilt = retry(root_option=changed_root, aioi_gzip="0", artifact_stale_policy="rebuild")
    assert rebuilt.returncode == 0, rebuilt.stdout + rebuilt.stderr
    assert (tmp_path / "producer.calls").read_text() == "call\n" * 3
    published = family / "rooted_tree/OG1_root.nwk"
    if storage == "files" and rooting == "fixed":
        published.write_text("changed")
        stopped = retry(root_option=changed_root, aioi_gzip="0")
        assert stopped.returncode == 3 and published.read_text() == "changed"
        repair = retry(root_option=changed_root, aioi_gzip="0", artifact_stale_policy="rebuild")
        assert repair.returncode == 0, repair.stdout + repair.stderr
        assert "--force-fit" not in (tmp_path / "aioi.args").read_text().splitlines()
        assert published.read_text() == G


@pytest.mark.parametrize("example", [None, 0, 1])
def test_registered_mintx_dispatch_selects_array_plan(tmp_path, example):
    """Run the entrypoint settings and core dispatch up to the native tool boundary."""
    plans = tmp_path / "input/mintx"
    plans.mkdir(parents=True)
    (tmp_path / "input/query_sra_id").mkdir()
    (tmp_path / "input/query_sra_id/Legacy_species.txt").write_text("ERR123456\n")
    (plans / ".draft.json").write_text("{}")
    (plans / "First_species.json").write_text("{}")
    (plans / "Second_species.json").write_text('{"species":"Other species","taxid":2,"libraries":[],"schema":1}')
    entry = (WORKFLOW / "gg_transcriptome_generation_entrypoint.sh").read_text()
    entry = entry[entry.index('gg_entrypoint_name="gg_transcriptome_generation_entrypoint.sh"'):
                  entry.index("if ! gg_entrypoint_prepare_container_runtime")]
    core = WORKFLOW / "core/gg_transcriptome_generation_core.sh"
    text = core.read_text()
    method = next(line for line in text.splitlines() if line.startswith("requested_assembly_method="))
    route = text[text.index('if [[ "${requested_assembly_method}" == mintx ]]'):text.index("# Setting modes")]
    script = """
set -euo pipefail
gg_support_dir=$1
gg_workspace_dir=$PWD
transcriptome_launch_workflow=gg_transcriptome_generation
""" + entry + """
[[ "$SINGULARITYENV_run_amalgkit_getfastq" == 0 && "$APPTAINERENV_getfastq_io_slots" == 0 ]]
assembly_method=$APPTAINERENV_assembly_method
assembly_ram_offset=$APPTAINERENV_assembly_ram_offset
assembly_cpu_offset=$APPTAINERENV_assembly_cpu_offset
GG_CORE_SOURCE_ONLY=1 source "$2"
gg_workspace_input_dir=$(workspace_input_root "$PWD")
gg_workspace_output_dir=$(workspace_output_root "$PWD")
gg_workspace_downloads_dir=$(workspace_downloads_root "$PWD")
GG_COMMON_TMP_ROOT=workspace
gg_normalize_scheduler_env
genetic_code=1
""" + method + "\n" + route + "exit 41"
    env = {k: os.environ[k] for k in ("PATH", "HOME", "TMPDIR", "PYTHONPYCACHEPREFIX") if k in os.environ}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if example is None:
        env.update(GG_TASK_CPUS="3", GG_MEM_TOTAL_GB="4", GG_MEM_TOOL_GB="3", GG_MEM_TOOL_RESERVE_GB="1",
                   GG_ARRAY_TASK_ID="2", GG_TRANSCRIPTOME_ASSEMBLY_METHOD="MinTx",
                   GG_TRANSCRIPTOME_ASSEMBLY_RAM_OFFSET="2", GG_TRANSCRIPTOME_ASSEMBLY_CPU_OFFSET="1")
        index = 2
    else:
        docs = (WORKFLOW.parent / "docs/optional-backends.md").read_text()
        blocks = (section.split("`" * 3, 1)[0] for section in docs.split("`" * 3 + "bash\n")[1:])
        mintx_blocks = [block for block in blocks if "GG_TRANSCRIPTOME_ASSEMBLY_METHOD=mintx" in block.split()]
        assert len(mintx_blocks) == 2
        command = shlex.split(mintx_blocks[example].replace("\\\n", ""))
        assert command[-2:] == ["bash", "workflow/gg_transcriptome_generation_entrypoint.sh"]
        env.update(item.split("=", 1) for item in command[:-2])
        index = 1
        (plans / "First_species.json").write_bytes((plans / "Second_species.json").read_bytes())
    result = subprocess.run(["bash", "-c", script, "_", WORKFLOW / "support", core], cwd=tmp_path,
                            env=env, capture_output=True, text=True)
    assert result.returncode == 1 and f"MinTx plan {index}/2" in result.stdout, result.stdout + result.stderr
    assert ("First_species.json" if index == 1 else "Second_species.json") in result.stderr
    assert "Invalid schema, species" in result.stderr
    assert not (tmp_path / "output").exists()


@pytest.mark.parametrize("retained", [False, True])
@pytest.mark.parametrize(("stage", "defaults", "overrides"), [
    ("gene_evolution", {"reconciliation_backend": "generax", "aioi_rooting": "auto",
                        "aioi_support_draws": "256", "aioi_support_seed": "19", "aioi_gzip": "0"},
     {"reconciliation_backend": "aioi", "aioi_support_draws": "0", "aioi_rooting": "fixed"}),
    ("transcriptome_generation", {"mintx_mode": "full", "mintx_download": "0", "mintx_source": "Swiss-Prot",
                                   "mintx_db_dir": "", "mintx_lineage": "", "mintx_vdb_library": "",
                                   "mintx_mapping": "", "mintx_swissprot_fasta": ""},
     {"assembly_method": "mintx", "mintx_mode": "postprocess", "mintx_mapping": "/workspace/input/terms.tsv",
      "mintx_swissprot_fasta": "/workspace/input/db.fa.gz"}),
])
def test_entrypoint_defaults_and_overrides(tmp_path, stage, defaults, overrides, retained):
    from workflow.support.entrypoint_config_schema import PREFIXES

    name = f"gg_{stage}_entrypoint.sh"
    entry = (WORKFLOW / name).read_text()
    entry = entry[entry.index(f'gg_entrypoint_name="{name}"'):entry.index("if ! gg_entrypoint_prepare_container_runtime")]
    if retained:
        start, end = entry.index("### Start: Modify"), entry.index("### End: Modify")
        block = "".join(line for line in entry[start:end].splitlines(True) if line.partition("=")[0] not in defaults)
        entry = entry[:start] + block + entry[end:]
    script = """
set -euo pipefail
gg_support_dir=$1
gg_workspace_dir=$PWD
transcriptome_launch_workflow=gg_transcriptome_generation
shift
""" + entry + """
for key in "$@"; do
  singularity=SINGULARITYENV_$key
  apptainer=APPTAINERENV_$key
  [[ "${!singularity}" == "${!apptainer}" ]]
  printf '%s=%s\\n' "$key" "${!singularity}"
done
"""
    env = {**os.environ, "GG_COMMON_GZIP_FINAL_OUTPUTS": "0", "APPTAINERENV_mintx_download": "1"}
    for settings in ({}, overrides):
        expected = defaults | settings
        scope = {PREFIXES[name] + key.upper(): value for key, value in settings.items()}
        result = subprocess.run(["bash", "-c", script, "_", WORKFLOW / "support", *expected], cwd=tmp_path,
                                env=env | scope, text=True, capture_output=True)
        assert result.returncode == 0, result.stderr
        assert result.stdout.splitlines() == [f"{key}={value}" for key, value in expected.items()]


@pytest.mark.parametrize("backend", ["aioi", "generax"])
def test_auto_plot_method_after_core_bootstrap(tmp_path, backend):
    entry = (WORKFLOW / "gg_gene_evolution_entrypoint.sh").read_text()
    entry = entry[entry.index('gg_entrypoint_name="gg_gene_evolution_entrypoint.sh"'):
                  entry.index("if ! gg_entrypoint_prepare_container_runtime")]
    # Use the same setting in both the recipe and command passed to treevis.
    recipe = next(line for line in CORE.splitlines() if '--parameter "event_method=' in line)
    render = CORE.split("  tree_plot_render_args=(", 1)[1].split("\n  )", 1)[0]
    script = r"""
gg_workspace_dir=$PWD gg_support_dir=$1
conda() { [[ "$*" == "activate base" ]]; }
""" + entry + r"""
[[ "$APPTAINERENV_treevis_event_method" == auto && "$APPTAINERENV_run_tree_plot" == 1 ]]
GG_CORE_SOURCE_ONLY=1 source "$2"
apply_gene_evolution_profile
validate_reconciliation_backend
resolve_gene_tree_model
[[ "$gene_tree_model" == GTR+R4 && "$tree_rooting_method" == mad ]]
if [[ "$reconciliation_backend" == aioi ]]; then
  [[ "$treevis_support_value" == no && "$rsc_event_source" == lca ]]
else
  [[ "$treevis_support_value" == auto && "$rsc_event_source" == auto ]]
fi
file_og_stat_branch=branches.tsv cb_path=cb.tsv
tree_plot_panel_args=("--panel1=tree")
recipe=(
""" + recipe + "\n)\ntree_plot_render_args=(" + render + r"""
)
printf '%s\n' "${recipe[@]}" "${tree_plot_render_args[@]}" > plot.args
"""
    env = {k: os.environ[k] for k in ("HOME", "PATH", "TMPDIR", "PYTHONPYCACHEPREFIX") if k in os.environ}
    env.update(GG_GENE_EVOLUTION_RECONCILIATION_BACKEND=backend, GG_GENE_EVOLUTION_TREEVIS_EVENT_METHOD="auto",
               GG_COMMON_TMP_ROOT="workspace")
    result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", WORKFLOW / "core/gg_gene_evolution_core.sh"],
                            cwd=tmp_path, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    plot = (tmp_path / "plot.args").read_text().splitlines()
    method = "species_overlap" if backend == "aioi" else "auto"
    assert f"event_method={method}" in plot and f"--event_method={method}" in plot


def family_plot_script(analysis):
    settings = CORE[CORE.index("validate_reconciliation_backend() {"):CORE.index("# One scratch file per active alignment")]
    state = CORE[CORE.index("cleanup_tmp_dir_on_normal_exit() {"):CORE.index("rsc_validate_choice() {")]
    start = CORE[CORE.index("gene_family_store_script="):CORE.index('dir_sp_genome="${gg_workspace_input_dir}')]
    adoption = CORE[CORE.index("set_analysis_file() {"):CORE.index("switch_alignment_analysis_source() {")]
    check = CORE.index('if [[ -d "${dir_output_active}/.gg_store"', CORE.index('echo "Checking preexisting tmp directory."'))
    preflight = CORE[check:CORE.index('cd "${dir_tmp}"', check)]
    return FAMILY_SETUP + settings + state + r"""
source "$gg_support_dir/gg_util.sh"
file_sp_trait= species_tree= species_tree_pruned=
gene_family_output_storage=$3 frozen_plot_runtime= file_og_parameters_dir=$PWD/output/parameters
mode_gene_evolution=orthogroup GG_ARRAY_TASK_ID=1 delete_tmp_dir=0 delete_preexisting_tmp_dir=1 file_orthogroup_genecount_selected=
gene_family_run_succeeded=0 gene_family_run_token= gene_family_state_finalized=1 gene_family_archive_write_args=()
treevis_clade_ortholog_prefix= file_og_trimmed_aln_analysis= file_og_untrimmed_aln_analysis=
run_tree_plot=0
case "$2" in
  render|skip|fail|swap|prune|reject|late_swap|renderer8|species_swap|lose_*|interrupt*|install_*|restore_support|input_*) run_tree_plot=1 ;;
  stale_scratch) run_tree_plot=1; printf '%%PDF-stale' > stat_branch2tree_plot.pdf ;;
  legacy_prune) reconciliation_backend=generax run_tree_plot=1 ;;
  generax) reconciliation_backend=generax ;;
  legacy_*) reconciliation_backend=generax run_tree_plot=1 ;;
esac
validate_reconciliation_backend
seqkit() { gzip -dc "$4"; }
Rscript() {
  echo render >> calls
  printf '%s\n' "$@" > rendered.args
  if [[ $action == fail ]]; then return 27; fi
  if [[ $action == renderer8 ]]; then return 8; fi
  if [[ $action == late_swap ]]; then printf '((A_a_x:1,B_b_x:1):1,C_c_x:1);' > "$lca_input_rooted_tree"; fi
  if [[ $action == lose_support ]]; then rm "$gg_workspace_output_dir/aioi/orthogroup/OG1/support/calls.support.json.gz"; fi
  if [[ $action == lose_history ]]; then rm "$gg_workspace_output_dir/aioi/orthogroup/OG1/history/history.events.tsv"; fi
  if [[ $action == skip ]]; then return 42; fi
  if [[ $action == stale_scratch ]]; then return 0; fi
  printf '%%PDF-current' > stat_branch2tree_plot.pdf
}
action=$2
""" + start + adoption + r"""
species_tree_pruned=$PWD/S.nwk
gene_family_materialization_receipt=$gene_family_task_tmp_dir/.gg_materialized.jsonl
mkdir -p "$gene_family_task_tmp_dir"
""" + preflight + analysis + r"""
gg_resource_event() { echo "update=$tree_plot_needs_update enabled=$run_tree_plot" >&2; }
""" + CORE[CORE.index('task="stat_branch2tree_plot"'):]

@pytest.mark.parametrize("action,storage", [
    ("disabled", "files"), ("skip", "files"), ("render", "files"), ("generax", "files"),
    ("stale_scratch", "files"), ("skip", "zip"), ("legacy_retry", "files"),
    ("legacy_retry", "zip"), ("legacy_archived", "zip"), ("absent", "zip"), ("absent", "files"),
])
def test_plot_through_family_completion(tmp_path, action, storage, family_run):
    """Exercise the resolved plot contract, renderer result and production completion exit together."""
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore, completed_family_ids

    if action != "generax" and not action.startswith("legacy_"):
        # Exercise plot regeneration inside a workspace already reserved for aioi.
        subprocess.run(["python", WORKFLOW / "support/gg_aioi.py", "prepare-workspace",
                        tmp_path / "output/orthogroup", "OG1"], check=True)
    pdf = family_path(tmp_path, "orthogroup/tree_plot/OG1_tree_plot.pdf")
    args = family_path(tmp_path, "orthogroup/artifact_provenance/OG1.tree_plot.args.json")
    receipt = args.with_name("OG1.tree_plot.json")
    pdf.write_bytes(b"%PDF-legacy")
    args.write_text('{"arguments":["legacy"]}')
    meme = family_path(tmp_path, "orthogroup/meme/OG1_meme.xml")
    meme.write_text('<MEME><motifs><motif name="obsolete" sites="91" e_value="1e-8"/></motifs></MEME>')
    if action == "absent":
        pdf.unlink()
        args.unlink()
    if action.startswith("legacy_"):
        family_path(tmp_path, "orthogroup/generax_tree/OG1_generax.nhx").write_text("(A,B)[&&NHX:D=Y];")
    if action == "render":
        # A prior query subset is outside the active family, even as a panel fallback.
        old = family_path(tmp_path, "orthogroup/orthogroup_extraction_fasta/OG1_orthogroup_extraction.fa.gz")
        old.write_bytes(gzip.compress(b">obsolete\nATG\n"))
    family_path(tmp_path, "orthogroup/stat_branch/OG1_stat.branch.tsv").write_text("so_event\nL\n")
    family_path(tmp_path, "orthogroup/stat_tree/OG1_stat.tree.tsv").write_text("tips\n1\n")

    def run(mode):
        return family_run(mode, storage, existing_stats=True)

    def check_completion(complete):
        root = tmp_path / "output/orthogroup"
        store = GeneFamilyOutputStore(root)
        selected = completed_family_ids(store, ["OG1"])
        status = subprocess.run(["python", WORKFLOW / "support/gene_family_output_store.py", "is-complete",
                                 "--root", root, "--family-id", "OG1"], capture_output=True, text=True)
        assert (status.returncode, selected) == ((0, {"OG1"}) if complete else (1, set())), status.stderr
        if storage == "zip" or action not in ("generax", "legacy_retry"):
            assert store.family_state("OG1") == ("complete" if complete else "failed")

    result = run(action)
    evidence = result.stdout + result.stderr + repr(pdf.read_bytes() if pdf.exists() else None)
    if action == "render":
        assert result.returncode == 8 and receipt.is_file() and pdf.read_bytes() == b"%PDF-current", evidence
        assert old.name not in args.read_text() and old.name not in receipt.read_text()
        assert all(meme.name not in path.read_text() for path in (args, receipt, tmp_path / "rendered.args"))
        meme.write_text("<MEME/>")
        reuse = run("disabled")
        assert reuse.returncode == 8 and "update=0 enabled=0" in reuse.stderr, reuse.stdout + reuse.stderr
        assert (tmp_path / "calls").read_text() == "render\n"
    elif action == "absent":
        check_completion(False)
        assert result.returncode == 1 and "run_tree_plot" in result.stderr, evidence
        assert not pdf.exists() and not receipt.exists() and not (tmp_path / "calls").exists()
        retry = run("render")
        assert retry.returncode == 8 and receipt.is_file() and pdf.read_bytes() == b"%PDF-current", retry.stderr
    elif action == "generax":
        assert result.returncode == 8 and pdf.read_bytes() == b"%PDF-legacy", evidence
    elif action.startswith("legacy_"):
        assert result.returncode == 8 and all(meme.name in path.read_text() for path in (args, receipt, tmp_path / "rendered.args")), evidence
        check_completion(True)
        before = {path: path.read_bytes() for path in (args, receipt, pdf, meme)}
        if action == "legacy_archived":
            from workflow.support.gene_family_output_store import drain_archive_queue, orthogroup_id_from_name

            stats = drain_archive_queue(tmp_path / "output/orthogroup", "orthogroup", orthogroup_id_from_name)
            assert stats["archived_files"] and not pdf.exists()
            check_completion(True)
        state_before = GeneFamilyOutputStore(tmp_path / "output/orthogroup").family_observation("OG1")
        def inventory():
            return {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in (tmp_path / "output").rglob("*") if p.is_file()}

        prior = inventory()
        rejected = run("render")
        assert rejected.returncode == 1 and "separate workspace" in rejected.stderr, rejected.stderr
        assert inventory() == prior
        check_completion(True)
        # An older preflight could leave a failed state over those same files.
        store = GeneFamilyOutputStore(tmp_path / "output/orthogroup")
        assert store.family_observation("OG1") == state_before
        if storage == "files":
            assert store.family_state("OG1") is None
            store.mark_family_state("OG1", "failed", "rejected")
            check_completion(False)
        elif action == "legacy_archived":
            assert not pdf.exists()
        else:
            assert all(path.read_bytes() == data for path, data in before.items())
        retry = run("generax")
        assert retry.returncode == 8 and "update=0" in retry.stderr, retry.stdout + retry.stderr
        assert all(path.read_bytes() == data for path, data in before.items())
        assert (tmp_path / "calls").read_text() == "render\n"
    else:
        assert result.returncode == 1 and "run_tree_plot" in result.stderr, evidence
        assert "Output files detected" not in result.stdout and not receipt.exists()
        assert pdf.read_bytes() == b"%PDF-legacy" and "legacy" in args.read_text()
        assert (tmp_path / "calls").exists() == (action == "skip")
        check_completion(False)
        if action == "stale_scratch":
            (tmp_path / "stat_branch2tree_plot.pdf").rename(tmp_path / "prior-scratch.pdf")
        retry = run("render")
        assert retry.returncode == 8 and receipt.is_file() and pdf.read_bytes() == b"%PDF-current", retry.stderr
    check_completion(True)


# Match the family after ZIP materialization, including historical path adoption.
FAMILY_RESUME = (CORE[CORE.index("gene_evolution_model_is_aa() {"):CORE.index("write_species_trait_foreground_regex_table() {")]
                 + CORE[CORE.index("set_analysis_file() {"):CORE.index("switch_alignment_analysis_source() {")]
                 + r"""
source "$gg_support_dir/gg_util.sh"
mode_gene_evolution=orthogroup GG_TASK_CPUS=1 gene_tree_model=auto
begin_gene_family_run() { :; }
species_tree_pruned=$PWD/S.nwk
validate_reconciliation_backend
apply_gene_evolution_input_sequence_mode
""" + CORE[CORE.index("\nadopt_historical_gene_family_outputs\n"):CORE.index('cd "${dir_tmp}"', CORE.index("\nadopt_historical_gene_family_outputs\n"))])


@pytest.mark.parametrize("legacy", ["mapdnds_parameter/OG1_parameter.zip", "mapdnds_branch/OG1_mapdNdS.tsv",
                                    "artifact_provenance/OG1.codeml_two_ratio.json", "csubst_cb_2/OG1_csubst_cb_2.tsv",
                                    "iqtree_anc/OG1_iqtree.anc.zip", "maxalign/OG1_cds.maxalign.fa.gz", None])
def test_aioi_protein_rebuild_cannot_enable_codon_producers(tmp_path, legacy):
    (tmp_path / "S.nwk").write_text("((A_a,B_b),C_c);")
    (tmp_path / "G.nwk").write_text("((A_a_x:1,B_b_x:1):1,C_c_x:1);")
    (tmp_path / "aln.fa").write_text(">A_a_x\nMKT\n>B_b_x\nMKK\n>C_c_x\nMKS\n")
    if legacy:
        path = family_path(tmp_path, legacy)
        if legacy.endswith(".zip"):
            with ZipFile(path, "w") as archive:
                archive.writestr("OG1.mapdnds_parameter/model.json", '{"model":"GY+F3X4+G4"}')
        else:
            path.write_text('{"family_id":"OG1","step":"codeml_two_ratio"}' if legacy.endswith(".json") else "omega\n99\n")
        before = path.read_bytes()
    stages = CORE[CORE.index('task="Parameter estimation for mapdNdS"'):CORE.index('task="Ancestral reconstruction of intron')]
    script = FAMILY_SETUP + r"""
artifact_stale_policy=rebuild input_sequence_mode=protein dir_tmp=$PWD
run_mapdnds_parameter_estimation=1 run_mapdnds=1 run_codeml_two_ratio=1
file_species_genetic_code= file_sp_trait= gene_nwkit_identity=test
nwkit() { echo "$*" >> "$gg_workspace_dir/calls"; exit 85; }
""" + FAMILY_RESUME + r"""
file_og_rooted_tree_analysis=$PWD/G.nwk file_og_trimmed_aln_analysis=$PWD/aln.fa
""" + stages + r"""
[[ $run_mapdnds_parameter_estimation$run_mapdnds$run_codeml_two_ratio$run_iqtree_anc$run_csubst$run_csubst_scan$run_maxalign == 0000000 ]]
""" + CORE[CORE.index('task="summary statistics"'):CORE.index('task="Synteny neighborhood grouping"')] + r"""
for path in "${summary_input_files[@]}"; do
  if [[ -s $path ]]; then echo "$path" >> consumed; fi
done
"""
    result = subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support"],
                            cwd=tmp_path, text=True, capture_output=True)
    assert not (tmp_path / "calls").exists(), result.stdout + result.stderr
    if legacy:
        assert result.returncode == 1 and "protein" in result.stderr, result.stdout + result.stderr
        assert not (tmp_path / "consumed").exists() and path.read_bytes() == before
    else:
        assert result.returncode == 0 and "G.nwk" in (tmp_path / "consumed").read_text(), result.stdout + result.stderr


@pytest.mark.parametrize("kind", ["adopt", "optional", "untracked_optional", "record"])
def test_aioi_resume_checks_legacy_manifest_origin(tmp_path, kind):
    (tmp_path / "S.nwk").write_text("((A_a,B_b),C_c);")
    data = family_path(tmp_path, "character_expression/OG1_expression.tsv")
    data.write_text("gene\tleaf\nA_a_x\t99\n")
    manifest = family_path(tmp_path, "artifact_provenance/OG1.expression_matrix.json")
    script = FAMILY_SETUP + r"""
source "$gg_support_dir/gg_util.sh"
recipe=(--manifest "$3" --family-id OG1 --step expression_matrix --logical-root "$dir_output_active"
        --workspace-root "$gg_workspace_dir" --input "source=$PWD/S.nwk")
if [[ "$2" == optional || "$2" == untracked_optional ]]; then
  recipe+=(--optional-output "table=$file_og_expression")
else
  recipe+=(--output "table=$file_og_expression")
fi
if [[ "$2" == untracked_optional ]]; then
  gg_artifact_record "${recipe[@]}"
  python - "$3" <<'PYTHON'
import json, sys
from pathlib import Path
path = Path(sys.argv[1])
contract = json.loads(path.read_text())
del contract["optional_outputs"]
path.write_text(json.dumps(contract))
PYTHON
elif [[ "$2" == record ]]; then
  gg_artifact_record "${recipe[@]}"
else
  artifact_legacy_policy=adopt gg_artifact_set_needs_update pending "${recipe[@]}"
  [[ $pending == 0 ]]
fi
""" + FAMILY_RESUME + r"""
gg_artifact_prepare_stage pending run_generate_expression_matrix "${recipe[@]}"
[[ $pending == 0 ]]
cp "$file_og_expression" consumed
"""
    result = subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support", kind, manifest],
                            cwd=tmp_path, text=True, capture_output=True)
    assert manifest.is_file(), result.stdout + result.stderr
    if kind == "record":
        assert result.returncode == 0 and (tmp_path / "consumed").exists(), result.stdout + result.stderr
    else:
        if kind == "untracked_optional":
            assert "optional_outputs" not in manifest.read_text(), result.stdout + result.stderr
        else:
            assert "adopted_legacy" in manifest.read_text(), result.stdout + result.stderr
        assert result.returncode == 1 and "adopt" in result.stderr, result.stdout + result.stderr
        assert not (tmp_path / "consumed").exists()
    assert "99" in data.read_text()


def test_aioi_disabled_summary_rebuild_cannot_bypass_synteny_provenance(tmp_path):
    block = CORE[CORE.index('task="summary statistics"'):CORE.index('if [[ ${summary_needs_update} -eq 1 && ${run_summary} -eq 1')]
    script = FAMILY_SETUP + r"""
run_summary=0 run_tree_plot=0 treevis_synteny=1 treevis_synteny_similarity=0
mode_gene_evolution=orthogroup gene_evolution_plot_only=0 artifact_stale_policy=rebuild
file_og_rooted_tree_analysis=$PWD/G.nwk file_og_unrooted_tree_analysis=$PWD/G.nwk
""" + block + r"""
if [[ $run_summary == 1 ]]; then cp "$file_og_synteny" consumed; fi
"""
    (tmp_path / "G.nwk").write_text("(A:1,B:2);")
    table = family_path(tmp_path, "synteny/OG1_synteny.tsv")
    table.write_text("node_name\tgroup_id\toffset\nA\t99\t2\n")
    family_path(tmp_path, "stat_branch/OG1_stat.branch.tsv").write_text("so_event\nL\n")
    family_path(tmp_path, "stat_tree/OG1_stat.tree.tsv").write_text("tips\n1\n")
    result = subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support"],
                            cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 1 and "synteny" in result.stderr, result.stdout + result.stderr
    assert not (tmp_path / "consumed").exists() and "99" in table.read_text()


@pytest.mark.parametrize("failure", ["empty_promoters", "missing_fimo", "retained_scratch"])
def test_promoters_and_motifs_need_current_outputs(tmp_path, failure):
    stages = CORE[CORE.index('task="Promoter fasta generation"'):CORE.index('task="Tree pruning"')]
    genome = tmp_path / "genome"
    genome.mkdir()
    (genome / "Other_species.fa").write_text(">chr1\nAAA\n")
    (tmp_path / "motifs").write_text("MEME version 5\n")
    gff = family_path(tmp_path, "character_gff_info/OG1_gff.tsv")
    gff.write_text("gene_id\tchromosome\tstart\tend\tstrand\nA_a_x\tchr1\t1\t3\t+\n")
    promoter = family_path(tmp_path, "promoter_fasta/OG1_promoter.fa.gz")
    promoter.write_bytes(gzip.compress(b">obsolete\nAAA\n"))
    motif = family_path(tmp_path, "fimo/OG1_fimo.tsv")
    motif.write_text("motif_id\tsequence_name\nold\tobsolete\n")
    if failure == "retained_scratch":
        (tmp_path / "fimo_out").mkdir()
        (tmp_path / "fimo_out/fimo.tsv").write_text("motif_id\tsequence_name\nold\tscratch\n")
    before = {p: p.read_bytes() for p in (promoter, motif, gff)}
    script = FAMILY_SETUP + r"""
source "$gg_support_dir/gg_util.sh"
dir_sp_genome=$PWD/genome GG_TASK_CPUS=1 run_extract_promoter_fasta=1 run_fimo=1
failure=$2
ensure_jaspar_file() { echo "$PWD/motifs"; }
python() {
  if [[ $1 == */get_promoter_fasta.py ]]; then
    [[ $9 == *promoter.tmp.fasta ]] || exit 91
    if [[ $failure == empty_promoters ]]; then
      : > "$9"
      echo "Number of sequences in output fasta: 0"
    else
      printf '>A_a_x\nTTT\n' > "$9"
    fi
  else
    command python "$@"
  fi
}
seqkit() {
  if [[ $6 == *.gz ]]; then gzip -c "$4" > "$6"; else gzip -dc "$4" > "$6"; fi
}
fimo() {
  echo scan >> calls
  mkdir -p "$2"
  if [[ $failure == success ]]; then printf 'motif_id\tsequence_name\n' > "$2/fimo.tsv"; fi
}
""" + stages + r"""
cp "$file_og_fimo" consumed
"""

    def run(case):
        return subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support", case],
                              cwd=tmp_path, text=True, capture_output=True)

    result = run(failure)
    assert result.returncode == 1 and "aioi" in result.stderr, result.stdout + result.stderr
    manifests = tmp_path / "output/artifact_provenance"
    if failure == "empty_promoters":
        assert "Number of sequences in output fasta: 0" in result.stdout
        assert promoter.read_bytes() == before[promoter] and not (manifests / "OG1.promoter_fasta.json").exists()
        assert not (tmp_path / "calls").exists()
    assert motif.read_bytes() == before[motif] and not (manifests / "OG1.fimo.json").exists()
    assert not (tmp_path / "consumed").exists() and gff.read_bytes() == before[gff]
    retry = run("success")
    assert retry.returncode == 0, retry.stdout + retry.stderr
    assert gzip.decompress(promoter.read_bytes()) == b">A_a_x\nTTT\n"
    assert (tmp_path / "consumed").read_text() == "motif_id\tsequence_name\n"
    assert (manifests / "OG1.fimo.json").is_file()
    if failure == "retained_scratch":
        assert "scratch" in (tmp_path / "fimo_out/fimo.tsv").read_text()


# Only the external engine and sequence utilities are simulated. Use the
# producer, family state, renderer exit handling and GRAMPA reader unchanged.
NATIVE_PRODUCER = r"""
gg_shared_lock_python() { type -P python; }
python() {
  if [[ $1 == */gg_aioi.py && ${2:-} == recover-tree && ${action:-} == install_rollback ]]; then
    echo interrupted > rollback
    return 71
  fi
  if [[ $1 == */gg_aioi.py && ${2:-} == publish-tree && ( ${action:-} == interrupt* || ${action:-} == install_* ) ]]; then
    INTERRUPT=$action command python - "$@" <<'PYTHON'
import os, runpy, signal, sys
from pathlib import Path
sys.argv.pop(0)
sys.path.insert(0, str(Path(sys.argv[0]).parent))
from gene_family_output_store import GeneFamilyOutputStore
replace = Path.replace
mark = GeneFamilyOutputStore.mark_family_state
def after_commit(self, family, status, token, **kwargs):
    accepted = mark(self, family, status, token, **kwargs)
    if status == "complete" and accepted:
        assert os.getsid(0) == os.getppid() == os.getpgrp()
        os.killpg(os.getpgrp(), signal.SIGKILL)
    return accepted
if os.environ["INTERRUPT"] == "interrupt_committed":
    GeneFamilyOutputStore.mark_family_state = after_commit
def interrupt(self, target):
    action = os.environ["INTERRUPT"]
    if Path(target).name != "OG1_root.nwk" or action == "interrupt_committed":
        return replace(self, target)
    root = Path(target).parent.parent
    if action.startswith("install_"):
        result = replace(self, target)
        native = root.parent / "aioi/orthogroup/OG1"
        if action in ("install_species", "install_rollback"):
            (native / "fit/species.nwk").write_text("((A_a,C_c),B_b);")
        elif action == "install_history":
            (native / "history/history.events.tsv.gz").unlink()
        elif action == "install_support":
            (native / "support/calls.support.json.gz").unlink()
        Path("installed").write_bytes(result.read_bytes())
        return result
    state = GeneFamilyOutputStore(root).family_state("OG1")
    manifest = root / "artifact_provenance/OG1.aioi_tree.json"
    Path("publication_state").write_text(f"{state} {manifest.exists()}")
    if os.environ["INTERRUPT"] != "interrupt":
        # Only kill the private test session, including the shell and heartbeat.
        assert os.getsid(0) == os.getppid() == os.getpgrp()
        if os.environ["INTERRUPT"] == "interrupt_after":
            replace(self, target)
        os.killpg(os.getpgrp(), signal.SIGKILL)
    Path("interrupted").write_bytes(replace(self, target).read_bytes())
    os.kill(os.getpid(), signal.SIGKILL)
Path.replace = interrupt
runpy.run_path(sys.argv[0], run_name="__main__")
PYTHON
    return
  fi
  if [[ $1 == */gg_aioi.py && ${2:-} == publish-tree && ${action:-} == reject ]]; then
    command python "${@/${gene_family_run_token}/stale}"
    return
  fi
  if [[ $1 != */gg_aioi.py || ${2:-} != --species-tree ]]; then command python "$@"; return; fi
  printf 'call\n' >> producer.calls
  printf '%s\n' "$@" > aioi.args
  shift
  command python - "$gg_support_dir" "$@" <<'PYTHON' || return $?
import sys, os, pytest
from pathlib import Path
sys.path[:0] = [sys.argv[1], str(Path(sys.argv[1]).parent / "tests")]
import gg_aioi as producer
import test_gg_aioi as fixture
args = producer.parse_args(sys.argv[2:])
fixture.G = fixture.G.replace("0.15", os.environ.get("LENGTH", "0.15"))
calls = []
fixture.install_native_fixture(producer, args, calls, pytest.MonkeyPatch())
producer.run(args)
with open("native.calls", "a") as stream:
    stream.writelines(command[1] + "\n" for command in calls)
PYTHON
  if [[ ${action:-} == input_early ]]; then
    mv changed.tsv labels.tsv
  elif [[ ${action:-} == restore_support ]]; then
    local native=$gg_workspace_output_dir/aioi/orthogroup/OG1
    cp "$native/support.gg.json" requested.json
    cp previous/{complete.json,support.gg.json} "$native/"
    cp previous/calls.support.json.gz "$native/support/"
  elif [[ ${action:-} == species_swap ]]; then
    printf '((A_a,C_c),B_b);' > "$gg_workspace_output_dir/aioi/orthogroup/OG1/fit/species.nwk"
  elif [[ ${action:-} == swap ]]; then
    local observed=$gg_workspace_output_dir/aioi/orthogroup/OG1/fit/observed.nwk
    if [[ $aioi_gzip == 0 ]]; then observed=${observed%/*}/fit.gene_tree.nwk; fi
    sed 's/0.15/3.75/' "$observed" > swapped
    mv swapped "$observed"
  fi
}
"""


def genome_tree(tmp_path):
    genome = (WORKFLOW / "core/gg_genome_evolution_core.sh").read_text()
    start = genome.index("  og_ids=()", genome.index('gg_artifact_prepare_stage orthogroup_grampa_needs_update'))
    read = genome[start:genome.index('  echo "Number of selected rooted trees:', start)]
    script = r"""
gg_support_dir=$1 dir_tmp=$PWD gg_workspace_output_dir=$PWD/output
exec 3>&1 1>&2
dir_og_rooted_tree=$gg_workspace_output_dir/orthogroup/rooted_tree
file_orthogroup_genecount_selected=counts.tsv min_gene_orthogroup_grampa=3 max_gene_orthogroup_grampa=10
""" + read + r"""
if [[ -f $orthogroup_grampa_indir/OG1_root.nwk ]]; then cat "$orthogroup_grampa_indir/OG1_root.nwk" >&3; fi
"""
    (tmp_path / "counts.tsv").write_text("Orthogroup\tTotal\nOG1\t3\n")
    return subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support"],
                          cwd=tmp_path, text=True, capture_output=True, check=True).stdout


@pytest.fixture
def family_run(tmp_path):
    (tmp_path / "S.nwk").write_text("((A_a,B_b),C_c);")
    (tmp_path / "initial.nwk").write_text("((A_a_x,B_b_x),C_c_x);")
    (tmp_path / "alignment.fa").write_text(">A_a_x\nACG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    functions = CORE[CORE.index("gene_evolution_model_is_aa() {"):CORE.index("write_species_trait_foreground_regex_table() {")]
    prune = CORE[CORE.index('task="Tree pruning"'):CORE.index('task="Checking whether downstream output files')]
    reconcile = CORE[CORE.index('task="NWKIT reconciliation"'):CORE.index('task="Duplication-origin evidence"')]
    summary = CORE[CORE.index('if [[ ${summary_needs_update}'):CORE.index("  #--csubst_cb_stats")]
    analysis = functions + NATIVE_PRODUCER + r"""
gg_workspace_output_dir=$PWD/output GG_TASK_CPUS=2 GG_MEM_TOOL_GB=3 gene_nwkit_identity=test
if [[ $existing_stats == 0 ]]; then artifact_stale_policy=rebuild; fi
aioi_gzip=$4 aioi_rooting=all gene_tree_model=GTR+R4 statistics_reuse_generax=0
aioi_support_draws=${DRAW_COUNT:-$aioi_support_draws} aioi_support_seed=${DRAW_SEED:-$aioi_support_seed}
file_og_trimmed_aln_analysis=$PWD/alignment.fa file_og_untrimmed_aln_analysis=$PWD/alignment.fa
file_og_unrooted_tree_analysis=$PWD/initial.nwk
aioi_ml_sha256=$(gg_runtime_file_sha256 "$file_og_unrooted_tree_analysis")
if [[ -f labels.tsv ]]; then species_label_map_tsv=$PWD/labels.tsv; fi
seqkit() {
  if [[ $1 == grep ]]; then
    awk 'NR==FNR{ids[$1]; next} /^>/{show=(substr($1,2) in ids)} show' "$5" "$6" | gzip -c > "$8"
  elif [[ $# == 6 ]]; then cp "$4" "$6"
  elif [[ $4 == *.gz ]]; then gzip -dc "$4"
  else cat "$4"; fi
}
if [[ $reconciliation_backend == aioi ]]; then
""" + DISPATCH + r"""
else
  file_og_rooted_tree_analysis=$PWD/initial.nwk lca_input_rooted_tree=$PWD/initial.nwk
fi
if [[ $action == *input_* ]]; then
  if [[ $action == *input_map ]]; then mv changed.tsv labels.tsv; fi
  if [[ $action == *input_alignment ]]; then mv changed.fa alignment.fa; fi
  run_reconciliation=1 run_summary=1 summary_needs_update=1 run_tree_pruning=0
  nwkit() {
    [[ $1 == reconcile ]] || exit 91
    while [[ $# -gt 0 ]]; do
      if [[ $1 == --species-map-tsv ]]; then cp "$2" consumed.map; fi
      if [[ $1 == --outfile ]]; then printf 'tree_id\nOG1\n' > "$2"; fi
      shift
    done
  }
""" + reconcile + r"""
  (
    file_og_dated_tree_analysis=
""" + CORE[CORE.index('task="summary statistics"'):CORE.index("summary_input_files=(")] + r"""
    python() {
      if [[ $1 == */orthogroup_statistics.py ]]; then
        while [[ $# -gt 0 ]]; do
          if [[ $1 == --trimmed_aln ]]; then cp "$2" consumed.fa; fi
          if [[ $1 == --untrimmed_aln ]]; then cp "$2" consumed.untrimmed; fi
          shift
        done
      fi
    }
""" + summary + r"""
    fi
  )
fi
if [[ $action == *prune ]]; then
  run_tree_pruning=1 run_native_ou=0 file_og_expression=$PWD/expression.tsv file_og_dated_tree_analysis=
  nwkit() {
    if [[ $(wc -l < target_genes.txt) == 2 ]]; then echo '(A_a_x,B_b_x);' > "${!#}"; else cp "$3" "${!#}"; fi
  }
  assert_strictly_bifurcating_tree() { grep -q 'C_c_x' "$1"; }
""" + prune + r"""
fi
cp "$lca_input_rooted_tree" consumed
if [[ $existing_stats == 0 ]]; then
  mkdir -p "${file_og_stat_branch%/*}" "${file_og_stat_tree%/*}"
  printf 'so_event\nL\n' > "$file_og_stat_branch"
  cp "$lca_input_rooted_tree" "$file_og_stat_tree"
fi
"""
    script = family_plot_script(analysis).replace("dir_output_active=$PWD/output og_id", "dir_output_active=$PWD/output/orthogroup og_id")
    # The complete core excerpt can exceed Linux's single-argument limit.
    family_script = tmp_path / "family.sh"
    family_script.write_text(script)

    def run(action, storage, length="0.15", compressed=1, *, existing_stats=False):
        command = ["bash", "-e", family_script, WORKFLOW / "support", action, storage, str(compressed)]
        if action.endswith("prune") or action == "renderer8":
            entry = r"""
gg_entrypoint_name=gene gg_core_dir=. gg_container_image_path=fixture
gg_prepare_entrypoint_runtime_snapshot() { echo family.sh; }
gg_require_versions_dump() { echo versions; }
gg_run_container_shell_script() { bash -e "$2" "$gg_support_dir" "$action" "$storage" 1; }
gg_support_dir=$1 action=$2 storage=$3
""" + ENTRY[ENTRY.index("set +e", ENTRY.index("gg_entrypoint_enter_workspace")):]
            command[2:3] = ["-c", entry, "_"]
        env = {**os.environ, "LENGTH": length, "existing_stats": str(int(existing_stats))}
        return subprocess.run(command, env=env, cwd=tmp_path, text=True, capture_output=True, start_new_session=True)

    return run


@pytest.mark.parametrize("action", ["input_early", "input_map", "input_alignment", "legacy_input_map", "legacy_input_alignment"])
def test_family_fit_inputs_at_downstream_callers(tmp_path, family_run, action):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    labels = "gene\tspecies\nA_a_x\tA_a\nB_b_x\tB_b\nC_c_x\tC_c\n"
    changed = labels.replace("x\tA_a", "x\tB_b")
    source = (tmp_path / "alignment.fa").read_text()
    other = source.replace("ACG", "ATG")
    (tmp_path / "labels.tsv").write_text(labels)
    (tmp_path / "changed.tsv").write_text(changed)
    (tmp_path / "changed.fa").write_text(other)
    result = family_run(action, "files")
    legacy = action.startswith("legacy_")
    assert result.returncode == (8 if legacy else 1), result.stdout + result.stderr
    if action == "input_early":
        assert not (tmp_path / "consumed.map").exists()
    else:
        assert (tmp_path / "consumed.map").read_text() == (changed if action == "legacy_input_map" else labels)
        for name in ("consumed.fa", "consumed.untrimmed"):
            assert (tmp_path / name).read_text() == (other if action == "legacy_input_alignment" else source)
    if not legacy:
        assert GeneFamilyOutputStore(tmp_path / "output/orthogroup").family_state("OG1") == "failed"
        assert not genome_tree(tmp_path)
        (tmp_path / "labels.tsv").write_text(labels)
        (tmp_path / "alignment.fa").write_text(source)
        retry = family_run("input_retry", "files")
        assert retry.returncode == 8, retry.stdout + retry.stderr
        assert (tmp_path / "native.calls").read_text().splitlines() == ["infer", "reconcile", "support"]
        assert genome_tree(tmp_path)


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("rebuilt", [False, True])
@pytest.mark.parametrize("action", ["interrupt_before", "interrupt_after"])
def test_whole_job_interruption(tmp_path, family_run, storage, rebuilt, action):
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    root = tmp_path / "output/orthogroup"
    owner = store.orthogroup_id_from_name
    if rebuilt:
        first = family_run("render", storage)
        assert first.returncode == 8, first.stdout + first.stderr
        if storage == "zip":
            assert store.drain_archive_queue(root, "orthogroup", owner)["archived_files"]
        assert genome_tree(tmp_path) == G
        (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    interrupted = family_run(action, storage, "0.35")
    assert interrupted.returncode == -signal.SIGKILL, interrupted.stdout + interrupted.stderr
    logical = release_interrupted_job(root)
    assert logical.family_state("OG1") == "running"
    assert not store.completed_family_ids(logical, {"OG1"})
    status = subprocess.run(["python", WORKFLOW / "support/gene_family_output_store.py", "is-complete",
                             "--root", root, "--family-id", "OG1"], capture_output=True, text=True)
    assert status.returncode == 1, status.stderr
    # Manual archive and offline conversion may normally include incomplete
    # runs. Neither can consume a transaction still awaiting rollback.
    assert not store.archive_completed_outputs(root, "orthogroup", ["OG1"], owner, include_incomplete=True)
    if action == "interrupt_after":
        bucket = logical._state_bucket_path("OG1")
        saved = bucket.read_bytes()
        bucket.unlink()
        missing = store.GeneFamilyOutputStore(root)
        assert not missing.mark_family_state("OG1", "complete", "lost", require_running=True)
        assert not store.completed_family_ids(missing, {"OG1"})
        assert subprocess.run(status.args, capture_output=True).returncode == 1
        assert not store.archive_completed_outputs(root, "orthogroup", ["OG1"], owner, include_incomplete=True)
        bucket.write_bytes(saved)
    if storage == "zip":
        assert store.archive_queue_status(root)["running_families"] == 1
        assert not store.drain_archive_queue(root, "orthogroup", owner)["archived_files"]
    assert genome_tree(tmp_path) == (G if rebuilt else "")
    calls = tmp_path / "native.calls"
    previous = calls.read_bytes()
    retry = family_run("render", storage, "0.35")
    assert retry.returncode == 8 and calls.read_bytes() == previous, retry.stdout + retry.stderr
    assert store.completed_family_ids(store.GeneFamilyOutputStore(root), {"OG1"}) == {"OG1"}
    if storage == "zip":
        assert store.drain_archive_queue(root, "orthogroup", owner)["archived_files"]
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


def test_replaced_support_generation(tmp_path, family_run, monkeypatch):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    root = tmp_path / "output/aioi/orthogroup/OG1"
    first = family_run("render", "files")
    assert first.returncode == 8, first.stdout + first.stderr
    previous = tmp_path / "previous"
    previous.mkdir()
    for path in (root / "complete.json", root / "support.gg.json", root / "support/calls.support.json.gz"):
        (previous / path.name).write_bytes(path.read_bytes())
    original = json.loads((previous / "support.gg.json").read_bytes())["inputs"]
    assert (original["draws"], original["seed"]) == (256, 19)
    (tmp_path / "consumed").unlink()
    monkeypatch.setenv("DRAW_COUNT", "16")
    monkeypatch.setenv("DRAW_SEED", "23")
    changed = family_run("restore_support", "files")
    requested = json.loads((tmp_path / "requested.json").read_bytes())["inputs"]
    assert requested == {**original, "draws": 16, "seed": 23}
    assert changed.returncode == 1 and not (tmp_path / "consumed").exists(), changed.stdout + changed.stderr
    assert GeneFamilyOutputStore(tmp_path / "output/orthogroup").family_state("OG1") == "failed"
    retry = family_run("render", "files")
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert json.loads((root / "support.gg.json").read_bytes())["inputs"] == requested
    assert (tmp_path / "native.calls").read_text().splitlines() == ["infer", "reconcile", "support", "support", "support"]


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("rebuilt", [False, True])
@pytest.mark.parametrize("action", ["fail", "interrupt"])
def test_genome_tree_after_renderer_failure(tmp_path, family_run, storage, rebuilt, action):
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    family = tmp_path / "output/orthogroup"
    manifest = family / "artifact_provenance/OG1.aioi_tree.json"

    def collect(*, complete):
        if storage == "zip":
            stats = store.drain_archive_queue(family, "orthogroup", store.orthogroup_id_from_name)
            if complete:
                assert stats["archived_files"] and not (family / "rooted_tree/OG1_root.nwk").exists()

    if rebuilt:
        first = family_run("render", storage)
        assert first.returncode == 8, first.stdout + first.stderr
        previous = manifest.read_bytes()
        collect(complete=True)
        assert genome_tree(tmp_path) == G
        (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    failed = family_run(action, storage, "0.35")
    assert failed.returncode == (27 if action == "fail" else 1), failed.stdout + failed.stderr
    if action == "interrupt":
        assert (tmp_path / "interrupted").read_text() == G.replace("0.15", "0.35")
        assert (tmp_path / "publication_state").read_text() == "running True"
    assert store.GeneFamilyOutputStore(family).family_state("OG1") == "failed"
    assert (tmp_path / "consumed").read_text() == G.replace("0.15", "0.35")
    assert genome_tree(tmp_path) == (G if rebuilt else "")
    if rebuilt and storage == "files":
        assert manifest.read_bytes() == previous
    if not rebuilt:
        assert not manifest.exists()
    collect(complete=False)
    assert genome_tree(tmp_path) == (G if rebuilt else "")
    calls = tmp_path / "native.calls"
    before = calls.read_bytes()
    retry = family_run("render", storage, "0.35")
    assert retry.returncode == 8 and calls.read_bytes() == before, retry.stdout + retry.stderr
    assert store.GeneFamilyOutputStore(family).family_state("OG1") == "complete"
    assert manifest.is_file()
    collect(complete=True)
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


@pytest.mark.parametrize("action,compressed", [("species_swap", 0), ("species_swap", 1), ("lose_support", 1), ("lose_history", 0)])
def test_family_requires_intact_native_results(tmp_path, family_run, action, compressed):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    family = tmp_path / "output/orthogroup"
    failed = family_run(action, "files", compressed=compressed)
    assert failed.returncode == 1, failed.stdout + failed.stderr
    assert GeneFamilyOutputStore(family).family_state("OG1") == "failed"
    assert (tmp_path / "consumed").exists() == (action != "species_swap")
    assert not genome_tree(tmp_path) and not (family / "artifact_provenance/OG1.aioi_tree.json").exists()
    retry = family_run("render", "files", compressed=compressed)
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert genome_tree(tmp_path) == (tmp_path / "consumed").read_text()
    if action == "lose_support":
        assert (tmp_path / "native.calls").read_text().splitlines() == ["infer", "reconcile", "support", "support"]


@pytest.mark.parametrize("compressed", [0, 1])
def test_observed_replacement_before_downstream(tmp_path, family_run, compressed):
    failed = family_run("swap", "files", compressed=compressed)
    assert failed.returncode == 1 and "observed" in failed.stderr, failed.stdout + failed.stderr
    assert not (tmp_path / "consumed").exists() and not genome_tree(tmp_path)
    assert not (tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi_tree.json").exists()
    retry = family_run("render", "files", compressed=compressed)
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert genome_tree(tmp_path) == (tmp_path / "consumed").read_text()


@pytest.mark.parametrize(("action", "count", "expected"), [("prune", 2, 1), ("prune", 3, 0), ("legacy_prune", 2, 0)])
def test_pruning_entrypoint_completion(tmp_path, family_run, action, count, expected):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    genes = ["A_a_x", "B_b_x", "C_c_x"][:count]
    (tmp_path / "expression.tsv").write_text("gene\tleaf\n" + "".join(f"{gene}\t1\n" for gene in genes))
    result = family_run(action, "files")
    assert f"Number of genes after pruning: {count}" in result.stdout, result.stdout + result.stderr
    assert result.returncode == expected, result.stdout + result.stderr
    assert ("versions" in result.stdout) == (expected == 0)
    assert (tmp_path / "calls").exists() == (count == 3)
    if action == "prune":
        state = GeneFamilyOutputStore(tmp_path / "output/orthogroup").family_state("OG1")
        assert state == ("complete" if count == 3 else "failed")
        assert bool(genome_tree(tmp_path)) == (count == 3)


@pytest.mark.parametrize(("action", "reason"), [("reject", "Stale family run token"), ("late_swap", "observed tree changed")])
def test_publication_failure_restores_generation(tmp_path, family_run, action, reason):
    from test_gg_aioi import G

    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    initial = family_run("render", "files")
    assert initial.returncode == 8, initial.stdout + initial.stderr
    family = tmp_path / "output/orthogroup"
    manifest = family / "artifact_provenance/OG1.aioi_tree.json"
    previous = manifest.read_bytes()
    (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    failed = family_run(action, "files", "0.35")
    assert failed.returncode == 1 and reason in failed.stderr, failed.stdout + failed.stderr
    assert GeneFamilyOutputStore(family).family_state("OG1") == "failed"
    assert manifest.read_bytes() == previous and genome_tree(tmp_path) == G
    retry = family_run("render", "files", "0.35")
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


def test_renderer_exit_cannot_signal_family_success(tmp_path, family_run):
    """The entrypoint reserves core status 8 for verified family completion."""
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    result = family_run("renderer8", "files")
    assert (tmp_path / "calls").read_text() == "render\n"
    assert GeneFamilyOutputStore(tmp_path / "output/orthogroup").family_state("OG1") == "failed"
    assert result.returncode == 1 and "versions" not in result.stdout, result.stdout + result.stderr
    assert not genome_tree(tmp_path)


def release_interrupted_job(root):
    from workflow.support import gene_family_output_store as store

    # Reconcile only the dead session's synthetic lock records. Production
    # namespace locks deliberately require explicit recovery after SIGKILL.
    from workflow.support import shared_lock, shared_namespace_lock

    logical = store.GeneFamilyOutputStore(root)
    run_lock, = (root / ".gg_run_locks").glob("family.*.lock")
    lease = json.loads(run_lock.read_text())
    for path in (store.family_lock_path(logical.archive_root, "OG1"), store.family_gate_path(logical.archive_root)):
        record, = shared_namespace_lock.inspect_lock(path)["shared"]
        assert record["pid"] == lease["pid"]
        shared_namespace_lock.release(path, record["token"], exclusive=False)
    assert shared_lock.update_owned_lock(run_lock, lease["token"], release=True)
    return logical


@pytest.mark.parametrize("storage", ["files", "zip"])
def test_unowned_tree_before_aioi_rebuild(tmp_path, family_run, storage):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    family = tmp_path / "output/orthogroup"
    tree = family_path(tmp_path, "orthogroup/rooted_tree/OG1_root.nwk")
    tree.write_text("((B_b_x,C_c_x),A_a_x);")
    logical = GeneFamilyOutputStore(family)
    logical.mark_family_state("OG1", "complete", "prior")
    previous = logical.family_observation("OG1")
    rejected = family_run("render", storage)
    assert rejected.returncode == 1 and "rooted_tree" in rejected.stderr, rejected.stdout + rejected.stderr
    assert tree.read_text() == "((B_b_x,C_c_x),A_a_x);"
    assert logical.family_observation("OG1") == previous and not (tmp_path / "native.calls").exists()


@pytest.mark.parametrize("action", ["install_species", "install_support", "install_history", "install_valid"])
def test_native_generation_at_token_acceptance(tmp_path, family_run, action):
    from test_gg_aioi import G

    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    family = tmp_path / "output/orthogroup"
    manifest = family / "artifact_provenance/OG1.aioi_tree.json"
    first = family_run("render", "files")
    assert first.returncode == 8, first.stdout + first.stderr
    previous = manifest.read_bytes()
    (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    result = family_run(action, "files", "0.35")
    assert (tmp_path / "installed").read_text() == G.replace("0.15", "0.35")
    if action != "install_valid":
        assert result.returncode == 1, result.stdout + result.stderr
        assert GeneFamilyOutputStore(family).family_state("OG1") == "failed"
        assert genome_tree(tmp_path) == G and manifest.read_bytes() == previous
        result = family_run("render", "files", "0.35")
    assert result.returncode == 8, result.stdout + result.stderr
    assert GeneFamilyOutputStore(family).family_state("OG1") == "complete"
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


@pytest.mark.parametrize("storage", ["files", "zip"])
def test_interrupted_after_token_acceptance(tmp_path, family_run, storage):
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    root = tmp_path / "output/orthogroup"
    result = family_run("interrupt_committed", storage)
    assert result.returncode == -signal.SIGKILL, result.stdout + result.stderr
    assert release_interrupted_job(root).family_state("OG1") == "complete"
    pending = root / ".aioi-OG1.pending"
    assert pending.is_dir()
    if storage == "zip":
        assert store.drain_archive_queue(root, "orthogroup", store.orthogroup_id_from_name)["archived_files"]
        assert not (root / "rooted_tree/OG1_root.nwk").exists()
        assert not (root / "artifact_provenance/OG1.aioi_tree.json").exists()
    assert genome_tree(tmp_path) == G
    retry = family_run("render", storage)
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert not pending.exists() and genome_tree(tmp_path) == G
    assert (tmp_path / "native.calls").read_text().splitlines() == ["infer", "reconcile", "support"]


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("reader", ["provenance", "artifact"])
def test_overlapping_genome_digest(tmp_path, family_run, monkeypatch, storage, reader):
    from test_gg_aioi import G

    monkeypatch.syspath_prepend(str(WORKFLOW / "support"))
    import artifact_provenance as provenance

    first = family_run("render", storage)
    assert first.returncode == 8, first.stdout + first.stderr
    root = tmp_path / "output/orthogroup"
    tree = root / "rooted_tree/OG1_root.nwk"
    logical = provenance.GeneFamilyOutputStore(root)
    assert logical.mark_family_state("OG1", "running", "overlap")

    def read():
        if reader == "provenance":
            return provenance.gene_family_subdir_digest(root, "rooted_tree")
        return logical.artifact("rooted_tree", tree.name).sha256

    previous = read()
    pending = root / ".aioi-OG1.pending"
    original = Path.open
    candidate = tmp_path / "replacement"
    candidate.write_text(G.replace("0.15", "0.35"))

    def install_before_open(path, *args, **kwargs):
        if path == tree and args == ("rb",) and not pending.exists():
            pending.mkdir()
            manifest = root / "artifact_provenance/OG1.aioi_tree.json"
            backups = {tree.name: G.encode(), manifest.name: manifest.read_bytes()}
            for name, data in backups.items():
                (pending / name).write_bytes(data)
            prior = {name: hashlib.sha256(data).hexdigest() for name, data in backups.items()}
            installed = {**prior, tree.name: hashlib.sha256(candidate.read_bytes()).hexdigest()}
            (pending / "restore.json").write_text(json.dumps({
                "run_token": "overlap", "previous": prior, "candidate": installed}))
            candidate.replace(tree)
        return original(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "open", install_before_open)
        assert read() == previous
    assert pending.exists() and read() == previous
    assert logical.mark_family_state("OG1", "complete", "overlap")
    assert read() != previous


@pytest.mark.parametrize("storage", ["files", "zip"])
def test_overlapping_genome_materialization(tmp_path, family_run, monkeypatch, storage):
    """Resolve the old tree and interrupt a rebuild immediately before the reader opens it."""
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    first = family_run("render", storage)
    assert first.returncode == 8, first.stdout + first.stderr
    root = tmp_path / "output/orthogroup"
    relative = Path("rooted_tree/OG1_root.nwk")
    (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    logical = store.GeneFamilyOutputStore(root)
    destination = tmp_path / "overlap"
    original = Path.open
    interrupted = []

    # Digest enumeration also reads the tree. Interrupt only the actual open
    # after open_binary has resolved its live artifact for materialization.
    resolved = False
    lookup = logical._artifact_unchecked

    def resolve(*args, **kwargs):
        nonlocal resolved
        artifact = lookup(*args, **kwargs)
        if args == relative.parts and kwargs.get("include_digest") is False:
            resolved = True
        return artifact

    def open_after_replacement(path, *args, **kwargs):
        if resolved and not interrupted and path == root / relative and args == ("rb",):
            interrupted.append(family_run("interrupt_after", storage, "0.35"))
            assert interrupted[0].returncode == -signal.SIGKILL, interrupted[0].stderr
            release_interrupted_job(root)
            assert path.read_text() == G.replace("0.15", "0.35")
        return original(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(logical, "_artifact_unchecked", resolve)
        patch.setattr(Path, "open", open_after_replacement)
        logical.materialize_families({"OG1"}, store.orthogroup_id_from_name,
                                     destination_root=destination, subdirs={"rooted_tree"})
    assert interrupted and (destination / relative).read_text() == G
    assert genome_tree(tmp_path) == G
    retry = family_run("render", storage, "0.35")
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("damage", ["unowned", "tree", "manifest"])
def test_tree_recovery_preserves_independent_outputs(tmp_path, family_run, storage, damage):
    from workflow.support import gene_family_output_store as store

    root = tmp_path / "output/orthogroup"
    tree = root / "rooted_tree/OG1_root.nwk"
    manifest = root / "artifact_provenance/OG1.aioi_tree.json"
    pending = root / ".aioi-OG1.pending"
    if damage == "unowned":
        tree.parent.mkdir(parents=True)
        manifest.parent.mkdir(parents=True)
        tree.write_bytes(b"legacy family tree\n")
        manifest.write_bytes(b"independent manifest\n")
        pending.mkdir()
        (pending / "restore.json").write_text(json.dumps({
            "run_token": "unowned", "previous": {tree.name: None, manifest.name: None}}))
    else:
        first = family_run("render", storage)
        assert first.returncode == 8, first.stdout + first.stderr
        (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
        interrupted = family_run("interrupt_after", storage, "0.35")
        assert interrupted.returncode == -signal.SIGKILL, interrupted.stdout + interrupted.stderr
        release_interrupted_job(root)
        target = tree if damage == "tree" else manifest
        candidate = target.read_bytes()
        target.write_bytes(b"independently restored after interruption\n")
    state = store.GeneFamilyOutputStore(root).family_observation("OG1")
    saved = {p: p.read_bytes() for p in (tree, manifest, *pending.iterdir())}
    for action in ("generax", "render"):
        rejected = family_run(action, storage)
        assert rejected.returncode == 1 and "recovery" in rejected.stderr, rejected.stdout + rejected.stderr
        assert store.GeneFamilyOutputStore(root).family_observation("OG1") == state
        assert all(p.read_bytes() == value for p, value in saved.items())
    if damage != "unowned":
        target.write_bytes(candidate)
        retry = family_run("render", storage, "0.35")
        assert retry.returncode == 8 and not pending.exists(), retry.stdout + retry.stderr
        assert "0.35" in genome_tree(tmp_path)


@pytest.mark.parametrize("damage", ["valid", "backup", "token", "null", "missing_state", "manifest"])
def test_pending_publication_readers(tmp_path, family_run, monkeypatch, damage):
    """Interrupt a real install, then read through both genome consumers before recovery."""
    from test_gg_aioi import G

    monkeypatch.syspath_prepend(str(WORKFLOW / "support"))
    import artifact_provenance as provenance
    import gene_family_output_store as store

    root = tmp_path / "output/orthogroup"
    relative = Path("rooted_tree/OG1_root.nwk")
    pending = root / ".aioi-OG1.pending"
    if damage != "null":
        first = family_run("render", "files")
        assert first.returncode == 8, first.stdout + first.stderr
        previous = provenance.gene_family_subdir_digest(root, "rooted_tree")
        (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    interrupted = family_run("interrupt_after", "files", "0.35")
    assert interrupted.returncode == -signal.SIGKILL, interrupted.stdout + interrupted.stderr
    release_interrupted_job(root)
    logical = store.GeneFamilyOutputStore(root)
    receipt = pending / "restore.json"
    if damage in ("backup", "null"):
        (pending / relative.name).write_text(G.replace("0.15", "2.00"))
    elif damage == "manifest":
        (pending / "OG1.aioi_tree.json").write_bytes(b"{}")
    elif damage == "token":
        receipt.write_text(json.dumps({**json.loads(receipt.read_text()), "run_token": "other"}))
    elif damage == "missing_state":
        (root / ".gg_store").rename(tmp_path / "lost-state")

    destination = tmp_path / "genome"

    def materialize():
        logical.materialize_families({"OG1"}, store.orthogroup_id_from_name,
                                     destination_root=destination, subdirs={"rooted_tree"})

    if damage == "valid":
        assert provenance.gene_family_subdir_digest(root, "rooted_tree") == previous
        materialize()
        assert (destination / relative).read_text() == G
        retry = family_run("render", "files", "0.35")
        assert retry.returncode == 8 and genome_tree(tmp_path) == G.replace("0.15", "0.35")
    else:
        accepted = []
        for read in (lambda: provenance.gene_family_subdir_digest(root, "rooted_tree"), materialize,
                     lambda: logical.artifact(*relative.parts)):
            try:
                read()
            except store.ArchiveStoreError:
                continue
            accepted.append(read.__name__)
        assert not accepted
        assert not (destination / relative).exists()


@pytest.mark.parametrize("rebuilt", [False, True])
def test_failed_rollback_before_collection(tmp_path, family_run, rebuilt):
    from test_gg_aioi import G

    from workflow.support import gene_family_output_store as store

    family = tmp_path / "output/orthogroup"

    def drain():
        return store.drain_archive_queue(family, "orthogroup", store.orthogroup_id_from_name)["archived_files"]

    if rebuilt:
        first = family_run("render", "zip")
        assert first.returncode == 8, first.stdout + first.stderr
        assert drain() and genome_tree(tmp_path) == G
        (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    rejected = family_run("install_rollback", "zip", "0.35")
    assert rejected.returncode == 1 and (tmp_path / "rollback").exists(), rejected.stdout + rejected.stderr
    assert (tmp_path / "installed").read_text() == G.replace("0.15", "0.35")
    pending = family / ".aioi-OG1.pending"
    assert pending.is_dir()
    collected = drain()
    visible = genome_tree(tmp_path)
    retry = family_run("render", "zip", "0.35")
    assert not collected and visible == (G if rebuilt else ""), (collected, visible, retry.stderr)
    assert retry.returncode == 8 and not pending.exists(), retry.stdout + retry.stderr
    assert drain() and genome_tree(tmp_path) == G.replace("0.15", "0.35")


@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("conflict", ["legacy", "scratch", "receipt", "other_backend", "failed_aioi"])
def test_backend_ownership_before_family_writes(tmp_path, family_run, storage, conflict):
    root = tmp_path / "output/orthogroup"
    reverse = conflict in {"other_backend", "failed_aioi"}
    if reverse:
        fail = conflict == "failed_aioi"
        result = family_run("fail" if fail else "render", storage)
        assert result.returncode == (27 if fail else 8), result.stdout + result.stderr
    if conflict == "legacy":
        family_path(tmp_path, "orthogroup/generax.tree/OG1.generax.nhx").write_text("prior GeneRax")
    if conflict == "receipt":
        family_path(tmp_path, "orthogroup/tmp/1_OG1/.gg_materialized.jsonl").write_text("other job\n")
    family_path(tmp_path, "orthogroup/tmp/1_OG1/notes").write_text("preserve")
    family_path(tmp_path, "orthogroup/parameters/undated_species_tree.pruned.nwk").write_text("(A,B);")

    def files():
        return {path: (path.stat().st_mtime_ns, path.read_bytes())
                for path in (tmp_path / "output").rglob("*") if path.is_file()}

    before = files()
    result = family_run("generax" if reverse else "render", storage)
    assert files() == before
    assert result.returncode == 1 and "separate workspace" in result.stderr, result.stdout + result.stderr
    if not reverse:
        assert not (tmp_path / "native.calls").exists() and not (root / ".gg_store").exists()


@pytest.mark.parametrize("remove", ["tree", "manifest", "neither"])
def test_committed_archive_generation(tmp_path, family_run, monkeypatch, remove):
    """A physical fallback during journal retirement must be the accepted generation."""
    from test_gg_aioi import G

    monkeypatch.syspath_prepend(str(WORKFLOW / "support"))
    import artifact_provenance as provenance
    import gene_family_output_store as store

    root = tmp_path / "output/orthogroup"
    relative = Path("rooted_tree/OG1_root.nwk")
    manifest = Path("artifact_provenance/OG1.aioi_tree.json")
    first = family_run("render", "zip")
    assert first.returncode == 8, first.stderr
    assert store.drain_archive_queue(root, "orthogroup", store.orthogroup_id_from_name)["archived_files"]
    assert genome_tree(tmp_path) == G
    (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    second = family_run("interrupt_committed", "zip", "0.35")
    assert second.returncode == -signal.SIGKILL, second.stderr
    assert release_interrupted_job(root).family_state("OG1") == "complete"
    new = {path: (root / path).read_bytes() for path in (relative, manifest)}
    assert new[relative].decode() == G.replace("0.15", "0.35")
    if remove != "neither":
        missing = relative if remove == "tree" else manifest
        (root / missing).rename(tmp_path / "removed")
        logical = store.GeneFamilyOutputStore(root)
        destination = tmp_path / "refused"

        def open_source():
            with logical.open_binary(*missing.parts) as handle:
                return handle.read()

        def materialize():
            return logical.materialize_families({"OG1"}, store.orthogroup_id_from_name,
                                                destination_root=destination, subdirs={missing.parent.name})

        accepted = []
        for read in (lambda: provenance.gene_family_subdir_digest(root, missing.parent.name),
                     lambda: logical.artifact(*missing.parts), open_source, materialize):
            try:
                read()
            except store.ArchiveStoreError:
                continue
            accepted.append(read.__name__)
        assert not accepted and not (destination / missing).exists(), accepted
        (tmp_path / "removed").rename(root / missing)
    assert store.drain_archive_queue(root, "orthogroup", store.orthogroup_id_from_name)["archived_files"]
    logical = store.GeneFamilyOutputStore(root)
    for path, data in new.items():
        assert not (root / path).exists()
        assert logical.source_artifact(*path.parts).sha256 == hashlib.sha256(data).hexdigest()
        with logical.open_binary(*path.parts) as handle:
            assert handle.read() == data
    assert genome_tree(tmp_path) == new[relative].decode()


def test_genome_copy_without_family_state(tmp_path, family_run):
    """Exercise first-run GRAMPA discovery, provenance decision and the actual copy loop."""
    from test_gg_aioi import G

    root = tmp_path / "output/orthogroup"
    first = family_run("render", "files")
    assert first.returncode == 8, first.stderr
    (tmp_path / "alignment.fa").write_text(">A_a_x\nATG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    interrupted = family_run("interrupt_after", "files", "0.35")
    assert interrupted.returncode == -signal.SIGKILL, interrupted.stderr
    release_interrupted_job(root)
    (root / ".gg_store").rename(tmp_path / "lost-state")
    genome = (WORKFLOW / "core/gg_genome_evolution_core.sh").read_text()
    check = genome.index('if [[ ${run_orthogroup_grampa} -eq 1 ]]; then', genome.index("# Genome evolution\n"))
    start = genome.index('task="Orthogroup-based Grampa')
    script = r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_tmp=$PWD gg_workspace_output_dir=$PWD/output
source "$gg_support_dir/gg_util.sh"
dir_og_rooted_tree=$gg_workspace_output_dir/orthogroup/rooted_tree
file_orthogroup_genecount_selected=$PWD/counts.tsv min_gene_orthogroup_grampa=3 max_gene_orthogroup_grampa=10
run_orthogroup_grampa=1 file_orthogroup_grampa=$PWD/grampa/summary.tsv file_dated_species_tree=$PWD/S.nwk
genome_evolution_provenance_dir=$PWD/receipts genome_nwkit_identity=test
grampa_h1=A_a species_label_parser=taxonomic species_label_regex= species_label_map_tsv=
grampa_locus_model= grampa_locus_species_tree= grampa_locus_h2= grampa_locus_bootstrap=0 grampa_locus_null_calibration=0
busco_grampa() { cp "$1/OG1_root.nwk" grampa.input; mkdir -p "$2"; echo summary > "$3"; }
""" + genome[check:genome.index('if [[ -z "${grampa_h1}"', check)] + genome[
        genome.index("grampa_locus_provenance() {"):genome.index("\n}", genome.index("grampa_locus_provenance() {"))+3
    ] + genome[start:genome.index("fi # sequence/tree producer stages", start)]
    (tmp_path / "counts.tsv").write_text("Orthogroup\tTotal\nOG1\t3\n")

    def consume():
        return subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support"],
                              cwd=tmp_path, text=True, capture_output=True)

    rejected = consume()
    assert not (tmp_path / "grampa.input").exists(), (tmp_path / "grampa.input").read_text()
    assert rejected.returncode and "token" in rejected.stderr, rejected.stdout + rejected.stderr
    (tmp_path / "lost-state").rename(root / ".gg_store")
    valid = consume()
    assert valid.returncode == 0, valid.stdout + valid.stderr
    assert (tmp_path / "grampa.input").read_text() == G
    retry = family_run("render", "files", "0.35")
    assert retry.returncode == 8, retry.stdout + retry.stderr
    assert not (root / ".gg_archives").exists()
    assert genome_tree(tmp_path) == G.replace("0.15", "0.35")


@pytest.mark.parametrize("storage", ["files", "zip"])
def test_workspace_reservation_during_legacy_startup(tmp_path, storage):
    """Reserve with aioi while the other launch computes the producer lock path."""
    start = CORE[CORE.index("gene_family_store_script="):CORE.index('gene_family_task_tmp_dir="${dir_output_active}/tmp/')]
    script = r"""
gg_support_dir=$1 dir_output_active=$PWD/orthogroup og_id=OG1
source "$gg_support_dir/gg_util.sh"
reconciliation_backend=generax gene_family_output_storage=$2 mode_gene_evolution=orthogroup
file_orthogroup_genecount_selected=counts.tsv
cleanup_tmp_dir_on_normal_exit() { gg_shared_lock_release "$gene_family_run_lock_path"; }
gg_shared_lock_start_heartbeat() { :; }
python() {
  if [[ $2 == lock-path ]]; then
    command python "$gg_support_dir/gg_aioi.py" prepare-workspace "$dir_output_active" OG2
  fi
  command python "$@"
}
""" + start + "\ntouch resumed\n"
    result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", storage],
                            cwd=tmp_path, text=True, capture_output=True)
    root = tmp_path / "orthogroup"
    assert (root / ".gg_aioi.json").is_file(), result.stderr
    assert not (tmp_path / "resumed").exists()
    assert result.returncode == 1 and "separate workspace" in result.stderr, result.stderr
    assert {path.name for path in root.iterdir()} == {".gg_aioi.json"}


@pytest.mark.parametrize("source", ["mafft", "maxalign", "trim"])
@pytest.mark.parametrize("cached", [False, True])
def test_alignment_producer_handoff(tmp_path, source, cached):
    """Substitute a same-size sequence after cleaned stats, before the first search."""
    helpers = (CORE[CORE.index("gene_evolution_model_is_aa() {"):CORE.index("write_species_trait_foreground_regex_table() {")]
               + CORE[CORE.index("set_analysis_file() {"):CORE.index("set_default_analysis_files() {")]
               + CORE[CORE.index("switch_alignment_analysis_source() {"):CORE.index("species_protein_input_has_files() {")]
               + CORE[CORE.index("build_iqtree_mem_args() {"):CORE.index("resolve_query_blast_evalue() {")])
    align = CORE[CORE.index('task="In-frame mafft alignment"'):CORE.index('task="IQ-TREE"')]
    search = CORE[CORE.index('task="IQ-TREE"'):CORE.index("gene_nwkit_identity=$(python")]
    script = FAMILY_SETUP + helpers + r"""
source "$gg_support_dir/gg_util.sh"
GG_TASK_CPUS=2 GG_MEM_TOOL_GB=3 mode_gene_evolution=orthogroup
input_sequence_mode=cds alignment_stats_data_type=codon mafft_strategy=standard
run_mafft=1 run_maxalign=0 run_cdskit_trim=0 run_alignment_stats_original=1 run_alignment_stats_cleaned=1
if [[ $2 != mafft ]]; then run_maxalign=1; fi
if [[ $2 == trim ]]; then run_cdskit_trim=1; fi
run_iqtree=1 run_tree_dating=0 run_generax=0 gene_tree_model=GTR+R4 tree_fit_model=
file_og_primary_fasta=$PWD/current.fa
switch_alignment_analysis_source "$file_og_mafft"
seqkit() { gzip -dc "$4"; }
cdskit() {
  echo "$1" >> stages
  local step=$1 out= input=
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --seq_file) input=$2 ;;
      --out_file) out=$2 ;;
      --log|--column_map) echo kept > "$2" ;;
    esac
    shift
  done
  case "$step" in
    stats) gzip -dc "$input" > "$out" ;;
    align) gzip -c "$input" > "$out" ;;
    *) cp "$input" "$out" ;;
  esac
}
iqtree() {
  echo search >> stages
  gzip -dc "$2" > received
  printf '((A_a_x,B_b_x),C_c_x);' > OG1.treefile
}
""" + align + r"""
if [[ $3 == prepare ]]; then exit 0; fi
if [[ $3 == replace ]]; then
  cp "$file_og_trimmed_aln_analysis" saved.gz
  sed 's/AAA/TTC/' current.fa | gzip -c > "$file_og_trimmed_aln_analysis"
fi
""" + search
    original = ">A_a_x\nATGAAA\n>B_b_x\nATGCCC\n>C_c_x\nATGGGG\n"
    (tmp_path / "current.fa").write_text(original)

    # Model only the external CDSKIT API. Require the exact original codon
    # records at every FASTA contract check. Exercise GG's own cache and writer.
    fixture = tmp_path / "cdskit"
    fixture.mkdir()
    (fixture / "__init__.py").touch()
    (fixture / "fasta_contract.py").write_text("""
import gzip
DNA_ALPHABET = set("ACGT")
PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")
FastaSummary = tuple
SequenceContractError = ValueError
def validate_fasta_stream(stream, expected, *, path):
    assert expected == 'codon' and stream.read() == open('current.fa').read()
def validate_fasta(path, expected):
    with gzip.open(path, 'rt') as stream:
        validate_fasta_stream(stream, expected, path=path)
""")

    def run(mode):
        return subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", source, mode],
                              env={**os.environ, "PYTHONPATH": str(tmp_path)}, cwd=tmp_path, text=True, capture_output=True)

    if cached:
        warm = run("prepare")
        assert warm.returncode == 0, warm.stdout + warm.stderr
    refused = run("replace")
    assert (tmp_path / "saved.gz").is_file(), refused.stdout + refused.stderr
    assert refused.returncode == 1 and "alignment" in refused.stderr.lower(), refused.stdout + refused.stderr
    assert not (tmp_path / "received").exists()
    assert not (tmp_path / "output/artifact_provenance/OG1.iqtree.json").exists()
    directory = {"mafft": "mafft", "maxalign": "maxalign", "trim": "clipkit"}[source]
    selected, = (tmp_path / "output" / directory).glob("*.fa.gz")
    (tmp_path / "saved.gz").replace(selected)
    retry = run("valid")
    assert retry.returncode == 0, retry.stdout + retry.stderr
    assert (tmp_path / "received").read_text() == original
    assert (tmp_path / "stages").read_text().splitlines().count("align") == 1


def test_committed_packed_manifest(tmp_path, family_run, monkeypatch):
    monkeypatch.syspath_prepend(str(WORKFLOW / "support"))
    import gene_family_output_store as store
    from metadata_store import pack

    root = tmp_path / "output/orthogroup"
    relative = Path("artifact_provenance/OG1.aioi_tree.json")
    result = family_run("interrupt_committed", "files")
    assert result.returncode == -signal.SIGKILL, result.stderr
    assert release_interrupted_job(root).family_state("OG1") == "complete"
    expected = (root / relative).read_bytes()
    pack(root / relative.parent, writers_stopped=True, delete_originals=True)
    assert not (root / relative).exists()
    logical = store.GeneFamilyOutputStore(root)
    with logical.open_binary(*relative.parts) as stream:
        assert stream.read() == expected
    with monkeypatch.context() as patch:
        patch.setattr(store, "archived_bytes", lambda *args, **kwargs: b"{}")
        with pytest.raises(store.ArchiveStoreError):
            logical.source_artifact(*relative.parts)
        with pytest.raises(store.ArchiveStoreError), logical.open_binary(*relative.parts):
            pytest.fail("Unverified metadata reached a reader")
    with logical.open_binary(*relative.parts) as stream:
        assert stream.read() == expected


@pytest.mark.parametrize("storage", ["files", "zip"])
def test_invalid_protein_model_before_reservation(tmp_path, storage):
    definitions = CORE[CORE.index("gene_evolution_model_is_aa() {"):CORE.index("write_species_trait_foreground_regex_table() {")]
    assert CORE.index("\napply_gene_evolution_input_sequence_mode\n") < CORE.index('gg_aioi.py" prepare-workspace')
    script = FAMILY_SETUP + definitions + r"""
input_sequence_mode=protein gene_tree_model=GTR+R4 mode_gene_evolution=orthogroup gene_family_output_storage=$2
apply_gene_evolution_input_sequence_mode
touch reserved
"""
    result = subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support", storage],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1 and "amino-acid" in result.stdout, result.stderr
    assert not list(tmp_path.iterdir())


def test_generax_failed_retry_preserves_prior_complete_token(tmp_path, family_run):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    root = tmp_path / "output/orthogroup"
    store = GeneFamilyOutputStore(root)
    assert store.mark_family_state("OG1", "complete", "prior")
    prior = store.family_observation("OG1")
    # Fail immediately after startup, while the ordinary EXIT handler is active.
    script = tmp_path / "family.sh"
    script.write_text(script.read_text().replace("if [[ $existing_stats == 0 ]]; then", "exit 27\nif [[ $existing_stats == 0 ]]; then", 1))
    result = family_run("generax", "files")
    assert result.returncode == 27, result.stdout + result.stderr
    assert GeneFamilyOutputStore(root).family_observation("OG1") == prior
