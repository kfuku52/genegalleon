"""Real, offline IQ-TREE to aioi and NWKIT handoff in the workflow image."""

import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.runtime
WORKFLOW = Path(__file__).resolve().parents[1]
CORE_PATH = WORKFLOW / "core/gg_gene_evolution_core.sh"
CORE = CORE_PATH.read_text()
IQTREE = CORE[CORE.index('task="IQ-TREE"'):CORE.index('task="Gene tree rooting"')]
ROOTING = CORE[CORE.index('task="Gene tree rooting"'):CORE.index('task="Orthogroup extraction with NWKIT"')]
DISPATCH = CORE[CORE.index('task="GeneRax"'):CORE.index('task="NWKIT reconciliation"')]


@pytest.mark.parametrize("stage,flag", [("primary", "run_extract_primary_fasta"), ("mafft", "run_mafft")])
def test_untracked_sequences_cannot_seed_a_fresh_search(tmp_path, stage, flag):
    source = ">A_a_x\nATGAAA\n>B_b_x\nATGCCC\n>C_c_x\nATGGGG\n"
    old = source.replace("ATGAAA", "ATGTTC")
    (tmp_path / "current.fa").write_text(source)
    (tmp_path / "old.fa").write_text(old)
    (tmp_path / "genes.tsv").write_text("OGtest\tA_a_x\tB_b_x\tC_c_x\n")
    if stage == "primary":
        (tmp_path / "cds").mkdir()
        for record in source.split(">")[1:]:
            (tmp_path / "cds" / f"{record[:3]}.fa").write_text(">" + record)
        upstream = CORE[CORE.index("ensure_species_fasta_sequence_store() {"):CORE.index('task="Species tree availability')]
        upstream += CORE[CORE.index('task="Fasta generation"'):CORE.index('task="Protein RPS-BLAST"')]
    else:
        upstream = CORE[CORE.index('task="In-frame mafft alignment"'):CORE.index('task="cdskit stats for original')]
    guard = CORE[CORE.index("require_aioi_producer() {"):CORE.index("validate_reconciliation_backend() {")]
    script = guard + r"""
gg_support_dir=$1 gg_workspace_dir=$PWD dir_output_active=$PWD/output og_id=OGtest
source "$gg_support_dir/gg_util.sh"
artifact_legacy_policy=rebuild artifact_stale_policy=stop reconciliation_backend=aioi
mode_gene_evolution=orthogroup input_sequence_mode=cds genetic_code=1 GG_TASK_CPUS=1
run_extract_primary_fasta=0 run_mafft=0 run_iqtree=1 run_generax=0
file_og=$PWD/genes.tsv query_blast_coverage=0.25 max_num_gene_blast_hit_retrieval=5000
dir_tmp=$PWD dir_sp_cds=$PWD/cds dir_fasta_sequence_store=$PWD/store
file_species_genetic_code= file_species_cds_store_manifest=$PWD/store/index.json file_species_cds_store_db=$PWD/store/index.db
file_og_primary_fasta=$PWD/current.fa file_og_mafft=$PWD/old.fa
if [[ $2 == primary ]]; then file_og_primary_fasta=$PWD/old.fa; fi
file_og_trimmed_aln_analysis=$PWD/old.fa file_og_iqtree_tree=$PWD/initial.nwk
gene_tree_model=GTR+R4 tree_fit_model= iqtree_fast_mode_gt=2000
""" + upstream + IQTREE
    result = subprocess.run(["bash", "-eu", "-c", script, "_", WORKFLOW / "support", stage],
                            cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 1 and flag in result.stderr, result.stdout + result.stderr
    assert (tmp_path / "old.fa").read_text() == old
    assert not (tmp_path / "initial.nwk").exists() and not list((tmp_path / "output/artifact_provenance").glob("*.json"))


@pytest.mark.parametrize("mode", ["cds", "protein"])
@pytest.mark.skipif(not shutil.which("aioi"), reason="requires optional aioi build")
def test_observed_tree_and_support_replay(tmp_path, mode):
    rng = random.Random(77)
    alphabet = "ACGT" if mode == "cds" else "ACDEFGHIKLMNPQRSTVWY"
    original = rng.choices(alphabet, k=360)
    taxa = ["Alpha_one", "Beta_two", "Gamma_three", "Delta_four", "Epsilon_five", "Zeta_six"]
    species = tmp_path / "species.nwk"
    species.write_text("(((Alpha_one,Beta_two),Gamma_three),((Delta_four,Epsilon_five),Zeta_six));\n")
    alignment = tmp_path / "alignment.fa"
    with alignment.open("w") as stream:
        for name in taxa:
            sequence = "".join(rng.choice(alphabet) if rng.random() < 0.12 else base for base in original)
            stream.write(f">{name}_gene\n{sequence}\n")
    model = "GTR+R4" if mode == "cds" else "LG+R4"
    family = tmp_path / "output/orthogroup"
    initial = str(family / "iqtree_tree/OGtest_iqtree.nwk")
    env = dict(os.environ, GG_CORE_SOURCE_ONLY="1", GG_TASK_CPUS="1", GG_MEM_TOTAL_GB="4", GG_MEM_TOOL_GB="2",
               GG_COMMON_TMP_ROOT="workspace", gg_workspace_dir=str(tmp_path), gg_support_dir=str(WORKFLOW / "support"),
               input_sequence_mode=mode, gene_tree_model=model, species_tree_pruned=str(species),
               file_og_trimmed_aln_analysis=str(alignment), file_og_unrooted_tree_analysis=initial,
               mode_gene_evolution="orthogroup", og_id="OGtest", aioi_rooting="auto", aioi_gzip="1",
               reconciliation_backend="aioi", run_generax="0", generax_rec_model="UndatedDL",
               gene_evolution_profile="default", tree_rooting_method="mad", treevis_event_method="species_overlap",
               treevis_support_value="auto", rsc_event_source="auto", run_tree_dating="0",
               file_og_rooted_tree_analysis=initial, file_og_iqtree_tree=initial,
               aioi_support_draws="16", run_iqtree="1", iqtree_search_threads="1", iqtree_fast_mode_gt="2000")
    script = """
source "$1"
validate_reconciliation_backend
dir_output_active="$gg_workspace_output_dir/orthogroup"
mkdir -p "$dir_output_active/artifact_provenance"
file_og_generax_nwk=$dir_output_active/generax.nwk
file_og_iqtree_generax_ufboot=$dir_output_active/generax.ufboot.nwk
statistics_reuse_generax=0
resolve_gene_tree_model
""" + IQTREE + """
if [[ "$aioi_rooting" == fixed ]]; then
  run_tree_root=1 run_orthogroup_extraction=0
  file_og_rooted_tree=$dir_output_active/aioi_initial_tree/${og_id}_root.nwk
  file_og_rooted_tree_analysis=$file_og_rooted_tree
  file_og_rooted_log=$dir_output_active/rooted_tree_log/${og_id}_root.txt
""" + ROOTING + """
fi
""" + DISPATCH + """
[[ "$file_og_unrooted_tree_analysis" == "$file_og_rooted_tree_analysis" ]]
[[ "$lca_input_rooted_tree" == "$file_og_rooted_tree_analysis" ]]
nwkit reconcile --infile "$file_og_rooted_tree_analysis" --species-tree "$species_tree_pruned" \
  --event-source lca --unmatched error --tree-id "$og_id" --species-parser "$species_label_parser" --outfile lca.tsv
gene_family_run_token=fixture
python "$gg_support_dir/gene_family_output_store.py" mark-running --root "$dir_output_active" --family-id "$og_id" --run-token "$gene_family_run_token"
publish_aioi_tree
cmp "$file_og_rooted_tree_analysis" "$dir_output_active/rooted_tree/${og_id}_root.nwk"
"""
    command = ["bash", "-eu", "-c", script, "_", CORE_PATH]
    root = tmp_path / "output/aioi/orthogroup/OGtest"
    subprocess.run(command, cwd=tmp_path, env=env, check=True)
    assert (tmp_path / "lca.tsv").stat().st_size
    assert (root / "fit/mapping.tsv").read_text().splitlines() == ["gene\tspecies", *(f"{s}_gene\t{s}" for s in taxa)]
    assert (root / "history/history.completed.json").is_file()
    with gzip.open(root / "history/history.reconciliation.json.gz") as stream:
        history = json.load(stream)
    assert history["annotations"]["branch_correspondence"]["rows"]
    fit = root / "fit/fit.run.json.gz"
    with fit.open("rb") as stream:
        packed_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    assert history["provenance"]["saved_run_path"] == str(fit)
    assert history["provenance"]["saved_run_sha256"] == packed_digest

    # Pass the published G through the real summary reader with a legacy association present.
    legacy = family / "pgls_gene_tree/OGtest_gene_tree_PGLS.tsv"
    legacy.parent.mkdir(exist_ok=True)
    legacy.write_text("trait\tvariable\tcoef\nsalt\tomega\t99\n")
    ou = family / "ou_native/OGtest_ou_native"
    ou.parent.mkdir()
    ou.with_suffix(".model.json").write_text('{"obsolete":true}')
    setup = CORE[CORE.index('task="summary statistics"'):CORE.index('task="Synteny neighborhood grouping"')]
    reader = CORE[CORE.index('  python "${gg_support_dir}/orthogroup_statistics.py"'):CORE.index("  #--csubst_cb_stats")]
    published = str(family / "rooted_tree/OGtest_root.nwk")
    subprocess.run(["bash", "-e", "-c", setup + reader], cwd=tmp_path, check=True,
                   env={**env, "run_expression_trait_pgls": "0", "file_og_gene_pgls": str(legacy),
                        "run_native_ou": "0", "file_og_native_ou_prefix": str(ou),
                        "file_og_rooted_tree_analysis": published, "file_og_unrooted_tree_analysis": published})
    header = (tmp_path / "orthogroup.tree.tsv").read_text().splitlines()[0].split("\t")
    assert "pgls_geneTree_coef_salt_omega" not in header

    unchanged = fit.stat().st_mtime_ns, fit.read_bytes()
    completion = (root / "complete.json").read_bytes()
    for change in ({"aioi_gzip": "0"}, {"aioi_rooting": "fixed"}):
        (tmp_path / "generax_input_alignment.fas").unlink()
        stopped = subprocess.run(command, cwd=tmp_path, env={**env, "artifact_stale_policy": "stop", **change},
                                 capture_output=True, text=True)
        assert stopped.returncode == 3, stopped.stdout + stopped.stderr
        assert (fit.stat().st_mtime_ns, fit.read_bytes()) == unchanged
        assert (root / "complete.json").read_bytes() == completion
    (tmp_path / "lca.tsv").unlink()
    (tmp_path / "generax_input_alignment.fas").unlink()
    subprocess.run(command, cwd=tmp_path, env={**env, "aioi_support_seed": "23"}, check=True)
    assert (fit.stat().st_mtime_ns, fit.read_bytes()) == unchanged
    assert json.loads((root / "support.gg.json").read_text())["inputs"]["seed"] == 23
    with gzip.open(root / "support/calls.support.json.gz") as stream:
        support = json.load(stream)
    assert support["searched"] is False and support["refitted"] is False
    assert support["source"]["saved_run_path"] == str(fit)
    assert support["source"]["saved_run_sha256"] == packed_digest
    assert support["outputs"]["support_sampling"]["roots"] == "mixed"
    assert support["outputs"]["support_sampling"]["seed"] == 23
    sampling = support["outputs"]["support_sampling"]
    assert sampling["draws_requested"] == 16
    expected = 0 if sampling["event_method"] == "analytical_empty" else 16
    assert sampling["event_denominator"] == support["outputs"]["observable_event_support"]["draws_completed"] == expected
    (tmp_path / "lca.tsv").unlink()
    (tmp_path / "generax_input_alignment.fas").unlink()
    compressed = mode == "cds"
    subprocess.run(command, cwd=tmp_path, env={**env, "aioi_rooting": "fixed", "aioi_gzip": str(int(compressed)),
                   "artifact_stale_policy": "rebuild"}, check=True)
    assert (root / "fit/initial.nwk").read_bytes() == (family / "aioi_initial_tree/OGtest_root.nwk").read_bytes()
    support_path = root / ("support/calls.support.json.gz" if compressed else "support/calls.support.json")
    with (gzip.open(support_path) if compressed else support_path.open()) as stream:
        assert json.load(stream)["outputs"]["support_sampling"]["roots"] == "fixed"
    assert (root / ("fit/observed.nwk" if compressed else "fit/fit.gene_tree.nwk")).stat().st_size
    assert not list((tmp_path / "output/orthogroup").glob("generax*"))


def test_aioi_refuses_adoption_baseline_but_reuses_generated_mafft(tmp_path):
    from test_gg_aioi_static import FAMILY_RESUME, FAMILY_SETUP, family_path

    source = ">A_a_x\nATGAAA\n>B_b_x\nATGCCC\n>C_c_x\nATGGGG\n"
    old = source.replace("ATGAAA", "ATGTTC")
    alignment = family_path(tmp_path, "mafft/OG1.cds.aln.fasta")
    primary = family_path(tmp_path, "cds_fasta/OG1_cds.fasta")
    primary.write_text(source)
    alignment.write_text(old)
    (tmp_path / "S.nwk").write_text("((A_a,B_b),C_c);")
    stage = CORE[CORE.index('task="In-frame mafft alignment"'):CORE.index('task="cdskit stats for original')]
    script = FAMILY_SETUP + r"""
reconciliation_backend=$2 artifact_legacy_policy=$3 run_mafft=0
""" + FAMILY_RESUME + stage + r"""
if [[ "$4" == record ]]; then gg_artifact_record "${mafft_provenance_args[@]}"; fi
cp "$file_og_trimmed_aln_analysis" consumed
"""

    def run(backend, policy, mode="check"):
        return subprocess.run(["bash", "-e", "-c", script, "_", WORKFLOW / "support", backend, policy, mode],
                              cwd=tmp_path, text=True, capture_output=True)

    adopted = run("generax", "adopt")
    assert adopted.returncode == 0, adopted.stdout + adopted.stderr
    manifest = tmp_path / "output/artifact_provenance/OG1.mafft.json"
    baseline = manifest.read_bytes()
    assert b"adopted_legacy_output_without_rebuild" in baseline
    (tmp_path / "consumed").unlink()
    stopped = run("aioi", "rebuild")
    assert stopped.returncode == 1 and "adopted" in stopped.stderr, stopped.stdout + stopped.stderr
    assert manifest.read_bytes() == baseline and alignment.read_text() == old and not (tmp_path / "consumed").exists()
    alignment.write_text(source)
    manifest.unlink()
    generated = run("generax", "rebuild", "record")
    assert generated.returncode == 0 and b"adopted" not in manifest.read_bytes(), generated.stderr
    (tmp_path / "consumed").unlink()
    current = run("aioi", "stop")
    assert current.returncode == 0 and (tmp_path / "consumed").read_text() == source, current.stdout + current.stderr
