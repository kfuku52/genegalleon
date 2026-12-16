import json
import os
import random
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Data import CodonTable

from workflow.support.wgd_count_plot import compare_count_models
from workflow.support.wgd_evidence import branch_for_ks, read_table
from workflow.support.wgd_ssd import classify, normalized_counts, replot, species_tree

ROOT = Path(__file__).resolve().parents[2]
CORE = ROOT / "workflow/core/gg_genome_evolution_core.sh"
HELPER = ROOT / "workflow/support/wgd_ssd.py"
NAMES = ("Alpha_one", "Beta_two", "Gamma_three")


def fixture(workspace, genomes=True):
    tree_dir = workspace / "output/species_tree/species_tree_summary"
    tree_dir.mkdir(parents=True)
    (tree_dir / "undated_species_tree.nwk").write_text("((Alpha_one:0.5,Beta_two:0.5):0.5,Gamma_three:1);\n")
    orthogroups = workspace / "output/orthofinder/Orthogroups"
    orthogroups.mkdir(parents=True)
    count_rows, member_rows = [], []
    for i in range(8):
        count_rows.append(f"OG{i:03d}\t{2 if i < 4 else 1}\t1\t1\t{4 if i < 4 else 3}\n")
        a = f"Alpha_one_ChrA_g{i}" + (f", Alpha_one_ChrB_g{i}" if i < 4 else "")
        member_rows.append(f"OG{i:03d}\t{a}\tBeta_two_ChrA_g{i}\tGamma_three_ChrA_g{i}\n")
    (orthogroups / "Orthogroups.GeneCount.tsv").write_text("Orthogroup\t" + "\t".join(NAMES) + "\tTotal\n" + "".join(count_rows))
    (orthogroups / "Orthogroups.tsv").write_text("Orthogroup\t" + "\t".join(NAMES) + "\n" + "".join(member_rows))
    if not genomes:
        return
    codons = {}
    for codon, aa in CodonTable.standard_dna_table.forward_table.items():
        codons.setdefault(aa, []).append(codon)
    manifest = ["species\tmode\n"]
    for species_index, name in enumerate(NAMES):
        fasta, gff = [], ["##gff-version 3"]
        for chromosome in (("ChrA", "ChrB") if species_index == 0 else ("ChrA",)):
            for i in range(4 if chromosome == "ChrB" else 8):
                rng = random.Random(2130 + i)
                protein = list("M" + "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(180)))
                if chromosome == "ChrB":
                    for j in range(12, len(protein), 12):
                        protein[j] = "A" if protein[j] != "A" else "V"
                dna = "".join(codons[aa][(j + species_index + (chromosome == "ChrB")) % len(codons[aa])]
                              for j, aa in enumerate(protein))
                identifier = f"{chromosome}_g{i}"
                fasta.append(f">{identifier}\n{dna}\n")
                start = 1000 * i + 1
                gff.append(f"{chromosome}\ttest\tmRNA\t{start}\t{start + 600}\t.\t+\t.\tID={identifier};Parent=locus_{identifier}")
        for directory in ("species_cds", "species_gff"):
            (workspace / "input" / directory).mkdir(parents=True, exist_ok=True)
        (workspace / "input/species_cds" / f"{name}.cds.fa").write_text("".join(fasta))
        (workspace / "input/species_gff" / f"{name}.gff3").write_text("\n".join(gff) + "\n")
        manifest.append(f"{name}\tcds\n")
    (workspace / "input/wgd_genomes.tsv").write_text("".join(manifest))


def run_core(workspace, **overrides):
    env = {**os.environ, "gg_workspace_dir": str(workspace), "GG_COMMON_TMP_ROOT": "workspace",
           "GG_ARRAY_TASK_ID": "1", "GG_JOB_ID": "wgd_test", "GG_TASK_CPUS": "1", "GG_MEM_PER_CPU_GB": "8",
           "genome_evolution_mode": "wgd", "wgd_count_bootstrap": "0", "wgd_ks_bootstrap": "20",
           "wgd_max_states": "128", "artifact_stale_policy": "stop", **overrides}
    return subprocess.run(["bash", str(CORE)], cwd=ROOT, env=env, capture_output=True, text=True, timeout=900)


def check_compact_tree_pdf(path, branches):
    from pypdf import PdfReader

    page, = PdfReader(path).pages
    assert float(page.mediabox.width) == pytest.approx(7.2 * 72)
    assert float(page.mediabox.height) <= 65 + 9.5 * branches
    fonts = page["/Resources"]["/Font"]
    used = {(str(fonts[args[0]]["/BaseFont"]), float(args[1]))
            for args, op in page.get_contents().operations if op == b"Tf"}
    assert used == {("/Helvetica", 8)}
    assert "Alpha one" in page.extract_text()


def replot_with_custom_style(args):
    import matplotlib

    with matplotlib.rc_context({"font.size": 9, "axes.facecolor": "lightgray"}):
        replot(args)
        assert matplotlib.rcParams["font.size"] == 9
        assert matplotlib.rcParams["axes.facecolor"] == "lightgray"


@pytest.mark.parametrize("gain, burst_minus_pulse, winner, gap", [
    ("0", "-1", "background", 1),
    ("0", "-3", "burst", 1),
    ("1.8", "0.5", "background", 0.2),
    ("10", "15", "pulse", 8),
    ("10", "1", "pulse", 1),
    ("10", "-4", "burst", 4),
    ("1.8", "-0.2", "tie", 0),
    ("2", "1", "tie", 0),
    ("10", "0", "tie", 0),
])
def test_count_scan_compares_three_aics(gain, burst_minus_pulse, winner, gap):
    row = {"likelihood_ratio_statistic": gain, "burst_minus_event_aic": burst_minus_pulse}
    assert compare_count_models(row) == (winner, gap)


@pytest.mark.parametrize("delta,winner", [("-1.5", "pulse"), ("2", "background"), ("0", "tie")])
def test_relaxed_count_chart_has_two_model_comparison(delta, winner):
    result = compare_count_models({"comparison": "relaxed-background-vs-pulse", "delta_marginal_aic": delta})
    assert result == (winner, abs(float(delta)))


def test_real_native_count_synteny_ds_and_node_classification_with_cache(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace)
    sentinel = workspace / "output/orthofinder/keep.txt"
    sentinel.write_text("keep existing orthofinder outputs")
    result = run_core(workspace)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["num_raw_anchor_rows"] >= 4
    assert summary["num_ks_contrasts"] > 0
    assert summary["ks_boundary_ci_methods"] == ["pair-median-bonferroni"]
    boundaries = read_table(root / "ks_boundaries.tsv")
    assert all(row["ci_method"] == "pair-median-bonferroni" for row in boundaries)
    # Four complete single-copy families cannot give finite simultaneous
    # 95% marginal-median bounds. Successful estimation is not supported age.
    assert all(row["interval_status"] != "ok" for row in boundaries)
    assert all(row["placement_status"] != "interval_supported" for row in read_table(root / "anchor_evidence.tsv"))
    assert {"ks_boundaries.tsv", "family_ks_contrasts.tsv", "pair_selection.tsv"}.issubset(summary["output_hashes"])
    assert summary["species_synteny"]["Beta_two"]["num_blocks"] == 0
    assert all(row["event_support"] == "unresolved" for row in read_table(root / "wgd_events.tsv"))
    assert (root / "wgd_candidates.pdf").stat().st_size > 1000
    assert (root / "wgd_species_tree.pdf").stat().st_size > 1000
    assert (root / "wgd_species_tree.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert {"wgd_species_tree.pdf", "wgd_species_tree.png"}.issubset(summary["plot_hashes"])
    assert {"wgd_count_scan.pdf", "wgd_count_scan.png"}.issubset(summary["plot_hashes"])
    assert (root / "wgd_count_scan.pdf").read_bytes().startswith(b"%PDF-")
    source_png = (root / "wgd_count_scan.png").read_bytes()
    assert source_png.startswith(b"\x89PNG\r\n\x1a\n")
    redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw",
                             count_overlay_table=None, count_overlay_model=None)
    replot_with_custom_style(redraw)
    assert (redraw.output / "wgd_count_scan.png").read_bytes() == source_png
    provenance = json.loads((redraw.output / "plot_provenance.json").read_text())
    assert str(root / "count_candidates.tsv") in provenance["input_hashes"]
    assert sentinel.read_text() == "keep existing orthofinder outputs"
    mtime = (root / "summary.json").stat().st_mtime_ns
    result = run_core(workspace)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (root / "summary.json").stat().st_mtime_ns == mtime
    tree = tmp_path / "gene.nwk"
    tree.write_text("(Alpha_one_ChrA_g0:0.1,Alpha_one_ChrA_g1:0.1)[&&NHX:D=Y:annotation=retained];\n")
    command = [sys.executable, str(HELPER), "classify", "--gene-tree", str(tree), "--species-tree",
               str(workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"),
               "--evidence", str(root), "--family-id", "OGtest", "--output", str(tmp_path / "classification"),
               "--native-tree-likelihood", "1"]
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    rows = read_table(tmp_path / "classification/duplication_origins.tsv")
    assert len(rows) == 1 and rows[0]["classification"] == "SSD-supported"
    assert rows[0]["event_source"] == "nhx"
    assert 0 <= float(rows[0]["native_conditional_wgd_probability"]) <= 1
    assert (tmp_path / "classification/native_tree_likelihood.json").is_file()
    assert (tmp_path / "classification/duplication_origins.pdf").stat().st_size > 1000
    assert "duplication_origin=SSD-supported" in (tmp_path / "classification/classified_gene_tree.nhx").read_text()
    assert "D=Y" in (tmp_path / "classification/classified_gene_tree.nhx").read_text()
    assert "annotation=retained" in (tmp_path / "classification/classified_gene_tree.nhx").read_text()
    (workspace / "input/species_cds/Alpha_one.cds.fa").write_text("changed")
    result = run_core(workspace)
    assert result.returncode != 0
    assert (root / "summary.json").stat().st_mtime_ns == mtime


def test_relaxed_wgd_stage_writes_two_model_scan(tmp_path):
    pytest.importorskip("nwkit.wgd_count_relaxed", reason="requires the relaxed count backend in NWKIT")
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    result = run_core(workspace, wgd_count_rate_model="relaxed", wgd_count_event_fractions="0.5",
                      wgd_count_family_gamma_shape="none", wgd_count_relaxed_hyper_iterations="80")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    rows = read_table(root / "count_candidates.tsv")
    assert rows and all(row["comparison"] == "relaxed-background-vs-pulse" for row in rows)
    assert all(row["burst_minus_event_aic"] == "NA" for row in rows)
    rates = read_table(root / "count_terminal_rates.tsv")
    assert [(r["leaf_name"], r["fit"]) for r in rates] == [(name, "background") for name in NAMES]
    assert (root / "wgd_count_scan.pdf").is_file()


def test_joint_wgd_stage_forwards_limit_and_replots(tmp_path):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    invalid = run_core(workspace, wgd_count_joint_refine="1")
    assert invalid.returncode and "require joint count selection" in invalid.stderr
    invalid = run_core(workspace, wgd_count_max_joint_events="2")
    assert invalid.returncode and "require relaxed count rates" in invalid.stderr
    result = run_core(workspace, wgd_count_rate_model="relaxed", wgd_count_event_fractions="0.5",
                      wgd_count_family_gamma_shape="none", wgd_count_relaxed_hyper_iterations="80",
                      wgd_count_max_joint_events="2", wgd_count_memory_gb="2",
                      wgd_count_family_batch_size="4", wgd_count_joint_search="screened",
                      wgd_count_joint_screen_branches="1", wgd_max_count_families="0",
                      wgd_count_joint_refine="1", wgd_count_joint_null_draws="1")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert "stepwise event selection" in summary["interpretation"]
    params = summary["plan"]["parameters"]
    assert params["count_memory_gb"] == 2
    assert params["count_family_batch_size"] == 4
    assert params["max_count_families"] == 0
    model = json.loads((root / "count_model.json").read_text())
    selection = model["joint_selection"]
    assert "count_terminal_rates.tsv" in summary["output_hashes"]
    rates = read_table(root / "count_terminal_rates.tsv")
    assert len(rates) == 2 * len(NAMES)
    for row in rates:
        fit = {"joint": selection["fit"], "background": model["background"]}[row["fit"]]
        index = model["species_event_ids"].index(row["species_event_id"]) - 1
        assert [float(row["duplication_rate"]), float(row["loss_rate"])] == fit["rates"][index]
        assert float(row["detection_probability"]) == 1
    assert selection["max_events"] == 2
    assert selection["local_refinement"] and selection["null_search"]["draws"] == 1
    assert "joint_evidence.tsv" in summary["output_hashes"]
    audit = read_table(root / "joint_evidence.tsv")
    assert {r["species_event_id"] for r in audit} == {e["species_event_id"] for e in selection["events"]}
    assert all(r["assessment"] == "candidate" and r["null_max_tail"] != "NA" for r in audit)
    assert selection["search"] == "screened" and selection["screen_branches"] == 1
    rows = read_table(root / "count_candidates.tsv")
    assert {int(row["branch_id"]) for row in rows if row["joint_selected"] == "True"} == {
        event["branch_id"] for event in selection["events"]
    }
    redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw", count_overlay_table=None, count_overlay_model=None)
    replot(redraw)
    assert (redraw.output / "wgd_count_scan.png").read_bytes() == (root / "wgd_count_scan.png").read_bytes()

    # Replay the archived count fit as an overlay in a separate tree-mode run.
    trees = tmp_path / "trees"
    fixture(trees, genomes=False)
    with ZipFile(trees / "rooted_tree.zip", "w") as archive:
        for i in range(8):
            a = f"Alpha_one_ChrA_g{i}"
            if i < 4:
                a = f"({a},Alpha_one_ChrB_g{i})"
            archive.writestr(f"rooted_tree/OG{i:03d}_root.nwk",
                             f"(({a},Beta_two_ChrA_g{i}),Gamma_three_ChrA_g{i});")
    result = run_core(trees, wgd_gene_trees_file="rooted_tree.zip",
                      wgd_count_overlay_table=str(root / "count_candidates.tsv"),
                      wgd_count_overlay_model=str(root / "count_model.json"))
    assert result.returncode == 0, result.stdout + result.stderr
    replay = trees / "output/genome_evolution/wgd_ssd"
    assert "joint_evidence.tsv" in json.loads((replay / "summary.json").read_text())["output_hashes"]
    columns = ("species_event_id", "branch_id", "retention", "event_fraction", "null_max_tail")
    assert [[r[k] for k in columns] for r in read_table(replay / "joint_evidence.tsv")] == [
        [r[k] for k in columns] for r in audit
    ]


@pytest.mark.parametrize("use_manifest", [False, True])
def test_self_tree_all_branches_and_replot(tmp_path, use_manifest):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=not use_manifest)
    options = {}
    if use_manifest:
        (workspace / "self.tsv").write_text("species_a\tspecies_b\tbed_a\tbed_b\tanchors\n"
                                           "Alpha_one\tAlpha_one\ta.bed\ta.bed\ta.anchors\n")
        (workspace / "a.bed").write_text("".join(
            f"{chrom}\t{i*10}\t{i*10+5}\tAlpha_one_{chrom}_g{i}\n"
            for chrom in ("ChrA", "ChrB") for i in range(8 if chrom == "ChrA" else 4)))
        (workspace / "a.anchors").write_text("".join(
            f"###\nAlpha_one_ChrA_g{i}\tAlpha_one_ChrB_g{i}\t1\n" for i in range(4)))
        options["wgd_cross_synteny_file"] = "self.tsv"
    with ZipFile(workspace / "rooted_tree.zip", "w") as archive:
        for i in range(8):
            a = f"Alpha_one_ChrA_g{i}"
            if i < 4:
                a = f"({a},Alpha_one_ChrB_g{i})"
            archive.writestr(f"OG{i:03d}_root.nwk", f"(({a},Beta_two_ChrA_g{i}),Gamma_three_ChrA_g{i});")
    result = run_core(workspace, wgd_gene_trees_file="rooted_tree.zip", **options)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["primary_branch_evidence"] == "self_tree_branches.tsv"
    assert summary["age_weighting"] == {"status": "unavailable", "reason": "Undated species tree"}
    assert summary["primary_branch_assessment"] == "assessment"
    assert not (root / "age_branches.tsv").exists()
    assert summary["self_tree_matching"] == "observed_descendants"
    assert {"self_tree_branches.tsv", "self_tree_pairs.tsv", "self_tree_copy_groups.tsv"} <= summary["output_hashes"].keys()
    assert summary["self_tree_blocks"] == "self_tree_blocks.tsv" and "self_tree_blocks.tsv" in summary["output_hashes"]
    blocks = read_table(root / "self_tree_blocks.tsv")
    assert blocks and all(r["species"] == "Alpha_one" for r in blocks)
    assert not read_table(root / "self_tree_copy_groups.tsv")
    assert {r["complete_family"] for r in read_table(root / "self_tree_pairs.tsv")} == {"1"}
    assert {"wgd_self_tree.pdf", "wgd_self_tree.png"} <= summary["plot_hashes"].keys()
    check_compact_tree_pdf(root / "wgd_self_tree.pdf", 4)
    records = {r["descendant_taxa"]: r for r in read_table(root / "self_tree_branches.tsv")}
    assert len(records) == 4
    row = records["Alpha_one"]
    assert row["self_tree_score"] == "0.5" and row["ks_unavailable_pairs"] == "4"
    assert row["strict_score"] == row["complete_case_score"] == "0.5"
    assert row["three_group_families"] == row["triangle_families"] == "0"
    assert row["assessment"] == ("supported" if use_manifest else "localized")
    assert row["block_sensitive"] == str(int(use_manifest))
    assert summary["num_self_tree_block_sensitive"] == int(use_manifest)
    assert records["Beta_two"]["block_assessment"] == records["Beta_two"]["assessment"]
    assert records["Beta_two"]["assessment"] == ("missing_genome" if use_manifest else "below_threshold")
    redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw",
                             count_overlay_table=None, count_overlay_model=None)
    replot_with_custom_style(redraw)
    assert (redraw.output / "wgd_self_tree.png").read_bytes() == (root / "wgd_self_tree.png").read_bytes()


@pytest.mark.parametrize("with_depth,hierarchy", [(False, "auto"), (True, "auto"), (False, "0")])
def test_default_age_weighting_with_self_manifest(tmp_path, with_depth, hierarchy):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    trees = workspace / "output/species_tree/species_tree_summary"
    trees.mkdir(parents=True)
    taxa = [*NAMES, "Delta_four"]
    (trees / "dated_species_tree.nwk").write_text("((Alpha_one:1,Beta_two:1):3,(Gamma_three:1,Delta_four:1):3);")
    og = workspace / "output/orthofinder/Orthogroups"
    og.mkdir(parents=True)
    genes = ["Orthogroup\t" + "\t".join(taxa)]
    counts = genes.copy()
    for i in range(120):
        genes.append(f"og{i}\t" + "\t".join(f"{s}_{i}" for s in taxa))
        counts.append(f"og{i}\t1\t1\t1\t1")
    manifest = ["species_a\tspecies_b\tbed_a\tbed_b\tanchors"]
    for sp in taxa:
        manifest.append(f"{sp}\t{sp}\t{sp}.bed\t{sp}.bed\t{sp}.anchors")
        bed = "".join(f"{i//10 if sp in taxa[:2] else i%10}\t{i}\t{i+1}\t{sp}_{i}\n" for i in range(120))
        (workspace / f"{sp}.bed").write_text(bed + f"x\t0\t1\t{sp}_x\ny\t0\t1\t{sp}_y\n")
        (workspace / f"{sp}.anchors").write_text(f"###\n{sp}_x\t{sp}_y\n")
    (workspace / "self.tsv").write_text("\n".join(manifest))
    genes.append("event\tAlpha_one_x, Alpha_one_y\tBeta_two_x, Beta_two_y\tGamma_three_x\tDelta_four_y")
    counts.append("event\t2\t2\t1\t1")
    (og / "Orthogroups.tsv").write_text("\n".join(genes))
    (og / "Orthogroups.GeneCount.tsv").write_text("\n".join(counts))
    with ZipFile(workspace / "trees.zip", "w") as f:
        f.writestr("event_root.nwk", "(((Alpha_one_x,Beta_two_x),(Alpha_one_y,Beta_two_y)),(Gamma_three_x,Delta_four_y));")
    extra = {} if hierarchy == "auto" else {"wgd_block_hierarchy": hierarchy}
    if with_depth:
        extra["wgd_depth_synteny_file"] = "depth.tsv"
        (workspace / "depth.tsv").write_text(
            manifest[0] + "\nGamma_three\tAlpha_one\tGamma_three.bed\tAlpha_one.bed\tab.anchors\n")
        (workspace / "ab.anchors").write_text("###\nGamma_three_x\tAlpha_one_x\n")
    result = run_core(workspace, wgd_gene_trees_file="trees.zip", wgd_cross_synteny_file="self.tsv", **extra)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    if with_depth:
        assert str(workspace / "ab.anchors") in summary["plan"]["input_hashes"]
        assert len(read_table(root / "depth_branches.tsv")) == 6
        assert read_table(root / "depth_pairs.tsv")[0]["repeated_depth"] == "NA"
        assert {f"depth_{name}.tsv" for name in ("branches", "tracks", "windows", "pairs")} <= set(summary["output_hashes"])
    else:
        assert "depth_pairs" not in summary["plan"]
        assert not list(root.glob("depth_*.tsv"))
    assert summary["plan"]["parameters"]["age_weighting"] == "auto"
    assert summary["age_weighting"]["status"] == "applied"
    if hierarchy == "auto":
        assert summary["primary_branch_evidence"] == "hierarchy_branches.tsv"
        assert summary["primary_branch_assessment"] == "primary_assessment"
        assert summary["block_calibration"]["draws"] == 0
        assert summary["block_hierarchy"]["quality_included"] is False
        assert not (root / "hierarchy_folds.tsv").exists() and not (root / "block_branches.tsv").exists()
        assert {"hierarchy_quality.tsv", "hierarchy_genomes.tsv", "hierarchy_fit.json",
                "hierarchy_branches.tsv"} <= summary["output_hashes"].keys()
        assert any(p.endswith("wgd_block_hierarchy.py") for p in summary["plan"]["input_hashes"])
        if with_depth:
            assert [r["assessment"] for r in read_table(root / "depth_branches.tsv")] == [
                r["primary_assessment"] for r in read_table(root / "hierarchy_branches.tsv")]
    else:
        assert summary["primary_branch_evidence"] == "age_branches.tsv"
        assert summary["primary_branch_assessment"] == "age_assessment"
        assert not list(root.glob("hierarchy_*"))
    check_compact_tree_pdf(root / "wgd_self_tree.pdf", 6)
    assert {"age_fit.json", "age_branches.tsv", "age_pairs.tsv", "age_tree_only.tsv",
            "self_tree_branches.tsv"} <= summary["output_hashes"].keys()
    data = read_table(root / "age_branches.tsv")
    assert len(data) == 6 and len(read_table(root / "age_pairs.tsv")) == 6
    primary = read_table(root / summary["primary_branch_evidence"])
    assert len(primary) == 6
    assert summary["num_primary_supported"] == sum(r[summary["primary_branch_assessment"]] == "supported"
                                                    for r in primary)
    redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw",
                             count_overlay_table=None, count_overlay_model=None)
    replot_with_custom_style(redraw)
    assert (redraw.output / "wgd_self_tree.png").read_bytes() == (root / "wgd_self_tree.png").read_bytes()
    check_compact_tree_pdf(redraw.output / "wgd_self_tree.pdf", 6)
    changed = "depth_branches.tsv" if with_depth else summary["primary_branch_evidence"]
    (root / changed).write_text("changed")
    redraw.output = tmp_path / "tampered"
    with pytest.raises(ValueError, match=changed):
        replot(redraw)


def test_wgd_count_right_censoring(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    result = run_core(workspace, wgd_count_copy_number_cap_mode="censored")
    assert result.returncode != 0 and "positive copy-number cap" in result.stderr
    result = run_core(workspace, wgd_count_copy_number_cap_mode="censored", wgd_count_copy_number_cap="2",
                      wgd_count_event_fractions="0.5", wgd_count_family_gamma_shape="none", wgd_count_scan_workers="2",
                      GG_TASK_CPUS="2")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    model = json.loads((root / "count_model.json").read_text())
    plan = json.loads((root / "summary.json").read_text())["plan"]
    assert plan["parameters"]["count_copy_number_cap_mode"] == model["copy_number_cap_mode"] == "censored"
    assert model["num_censored_cells"] == 4 and model["num_clipped_cells"] == 0
    assert (root / "wgd_count_scan.pdf").is_file()


def test_count_selection_keeps_missing_separate_from_zero(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    counts = workspace / "output/orthofinder/Orthogroups/Orthogroups.GeneCount.tsv"
    counts.write_text("Orthogroup\tAlpha_one\tBeta_two\tGamma_three\n"
                      "keep\tNA\t1\t1\nexclude\t0\t0\t1\nkeep2\t1\t0\t1\n")
    output = tmp_path / "results"
    output.mkdir()
    normalized_counts({"counts": str(counts), "species": list(NAMES), "species_tree": str(workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"),
                       "parameters": {"max_count_families": 100, "seed": 1}}, output)
    rows = read_table(output / "counts.tsv")
    assert rows[0]["Alpha_one"] == "NA"
    assert len(rows) == 2
    assert read_table(output / "count_family_selection.tsv")[1]["selection"] == "excluded_root_clade_absence"


def test_wgd_stage_forwards_observed_and_bootstrap_worker_counts(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    groups = workspace / "output/orthofinder/Orthogroups"
    counts = groups / "Orthogroups.GeneCount.tsv"
    counts.write_text(counts.read_text().replace("OG000\t2\t1\t1\t4", "OG000\t3\t1\t1\t5"))
    members = groups / "Orthogroups.tsv"
    members.write_text(members.read_text().replace("Alpha_one_ChrB_g0\t", "Alpha_one_ChrB_g0, Alpha_one_ChrC_g0\t"))
    result = run_core(workspace, GG_TASK_CPUS="2", wgd_count_scan_workers="2",
                      wgd_count_bootstrap="2", wgd_count_bootstrap_workers="2", wgd_count_copy_number_cap="2",
                      wgd_count_event_fractions="0.5", wgd_count_family_gamma_shape="none",
                      wgd_count_background_adequacy_draws="9",
                      wgd_count_fit_checkpoint="observed.json",
                      wgd_count_bootstrap_checkpoint="bootstrap.json")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["plan"]["parameters"]["count_scan_workers"] == 2
    assert summary["plan"]["parameters"]["count_bootstrap_workers"] == 2
    assert summary["plan"]["parameters"]["count_background_adequacy_draws"] == 9
    model = json.loads((root / "count_model.json").read_text())
    assert summary["plan"]["parameters"]["count_copy_number_cap"] == model["copy_number_cap"] == 2
    assert model["num_clipped_cells"] == 1
    assert read_table(root / "counts.tsv")[0]["Alpha_one"] == "3"
    checkpoint = workspace / "bootstrap.json"
    assert json.loads(checkpoint.read_text())["statistics"] == model["bootstrap_max_statistics"]
    assert summary["plan"]["count_bootstrap_checkpoint"] == str(checkpoint)
    assert "bootstrap.json" not in summary["output_hashes"]
    fit_checkpoint = workspace / "observed.json"
    observed = json.loads(fit_checkpoint.read_text())["data"]
    assert observed["complete"] and len(observed["candidates"]) == 4
    assert summary["plan"]["count_fit_checkpoint"] == str(fit_checkpoint)
    assert "observed.json" not in summary["output_hashes"]
    assert len(model["bootstrap_max_statistics"]) == 2
    assert model["background_adequacy"]["num_draws"] == 9
    assert "count_model.json" in summary["output_hashes"]
    assert len(model["candidates"]) == 4
    assert model["event_fractions"] == [0.5] and model["family_rate_scales"] == [1.0]
    assert all(row["event_fraction"] == "0.5" for row in read_table(root / "count_candidates.tsv"))


def test_wgd_stage_forwards_known_observation_probabilities_and_rate_groups(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    detection = workspace / "detection.tsv"
    detection.write_text("leaf_name\tdetection_probability\nGamma_three\t0.91\nAlpha_one\t0.97\nBeta_two\t1\n")
    rates = workspace / "regimes.tsv"
    rates.write_text("branch_id\tregime\n1\tancestral\n2\tterminal\n3\tterminal\n4\tterminal\n")
    options = {"wgd_count_detection_tsv": detection.name, "wgd_count_rate_groups_tsv": rates.name}
    result = run_core(workspace, **options)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    initial = (root / "summary.json").read_bytes()
    plan = json.loads(initial)["plan"]
    assert {str(detection), str(rates)} <= plan["input_hashes"].keys()
    model = json.loads((root / "count_model.json").read_text())
    assert dict(zip(model["tip_names"], model["detection_probabilities"], strict=True)) == dict(zip(NAMES, (.97, 1, .91), strict=True))
    assert model["branch_rate_group_names"] == ["ancestral", "terminal"]
    detection.write_text(detection.read_text().replace("0.91", "0.92"))
    result = run_core(workspace, **options)
    assert result.returncode != 0
    assert (root / "summary.json").read_bytes() == initial


@pytest.mark.parametrize("proxy,alpha_probability,focal_only", [
    ("complete", .8, False), ("complete+fragmented", .9, False), ("complete", .8, True),
])
def test_wgd_stage_derives_detection_from_final_protein_busco(tmp_path, proxy, alpha_probability, focal_only):
    from hashlib import sha256

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    manifest = workspace / "busco.tsv"
    members = read_table(workspace / "output/orthofinder/Orthogroups/Orthogroups.tsv")
    scope = "\tapply_busco" if focal_only else ""
    rows = [f"leaf_name\tprotein_fasta\tprotein_sha256\tshort_summary{scope}\n"]
    for name in reversed(NAMES):
        protein = workspace / f"{name}.faa"
        ids = [gene for row in members for gene in row[name].split(", ")]
        protein.write_text("".join(f">{gene}\nMAA\n" for gene in ids))
        short = workspace / f"{name}.busco.short.txt"
        complete = 8 if name == "Alpha_one" else 9
        fragmented = 1 if name == "Alpha_one" else 0
        short.write_text(
            "# BUSCO version is: 6.1.0\n"
            "# The lineage dataset is: embryophyta_odb12 (Creation date: 2026-05-22)\n"
            f"# Summarized benchmarking in BUSCO notation for file /container/input/{protein.name}\n"
            "# BUSCO was run in mode: proteins\n"
            f"\tC:{complete * 10}%[S:{(complete - 1) * 10}%,D:10%],F:{fragmented * 10}%,M:10%,n:10\n"
            f"\t{complete}\tComplete BUSCOs (C)\n"
            f"\t{complete - 1}\tComplete and single-copy BUSCOs (S)\n"
            "\t1\tComplete and duplicated BUSCOs (D)\n"
            f"\t{fragmented}\tFragmented BUSCOs (F)\n"
            "\t1\tMissing BUSCOs (M)\n"
            "\t10\tTotal BUSCO groups searched\n"
        )
        flag = f"\t{int(name == 'Alpha_one')}" if focal_only else ""
        rows.append(f"{name}\t{protein.name}\t{sha256(protein.read_bytes()).hexdigest()}\t{short.name}{flag}\n")
    manifest.write_text("".join(rows))
    opts = dict(wgd_count_busco_detection=proxy, wgd_count_busco_manifest=manifest.name,
                wgd_count_event_fractions="0.5", wgd_count_family_gamma_shape="none")
    result = run_core(workspace, **opts)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert str(manifest) in summary["plan"]["input_hashes"]
    assert {"count_busco_detection.tsv", "count_detection.tsv"} <= summary["output_hashes"].keys()
    assert "sensitivity proxies" in summary["interpretation"]
    model = json.loads((root / "count_model.json").read_text())
    controls = 1 if focal_only else .9
    assert dict(zip(model["tip_names"], model["detection_probabilities"], strict=True)) == {
        "Alpha_one": alpha_probability, "Beta_two": controls, "Gamma_three": controls,
    }
    audit = read_table(root / "count_busco_detection.tsv")
    assert {row["lineage"] for row in audit} == {"embryophyta_odb12"}
    assert audit[0]["complete"] == "8" and audit[0]["fragmented"] == "1"
    assert audit[0]["proxy"] == proxy
    assert audit[1]["apply_busco"] == ("0" if focal_only else "1")
    assert audit[1]["proxy_probability"] == "0.9"
    assert audit[1]["busco_input"] == "/container/input/Beta_two.faa"
    assert float(audit[1]["detection_probability"]) == controls

    result = run_core(workspace, **opts, wgd_count_detection_tsv="external.tsv")
    assert result.returncode != 0 and "without an explicit detection TSV" in result.stderr
    short.write_text(short.read_text().replace("embryophyta_odb12", "eukaryota_odb12"))
    result = run_core(workspace, **opts)
    assert result.returncode != 0 and "same lineage release" in result.stderr


def test_wgd_og_detection_and_matched_control(tmp_path):
    outputs = {}
    for mode in ("estimate", "control"):
        workspace = tmp_path / mode
        fixture(workspace, genomes=False)
        # Seed 1 holds out 1, 10, 18, 16. Family 10 lacks the entire
        # Gamma root clade and must still contribute to its detection estimate.
        tables = workspace / "output/orthofinder/Orthogroups"
        counts, members = [], []
        for i in range(20):
            a = 2 if i in (0, 2, 3, 4) else 1
            c = int(i != 10)
            counts.append(f"OG{i:03d}\t{a}\t1\t{c}\t{a + 1 + c}\n")
            genes = ", ".join(f"Alpha_one_{i}_{j}" for j in range(a))
            gamma = f"Gamma_three_{i}" if c else ""
            members.append(f"OG{i:03d}\t{genes}\tBeta_two_{i}\t{gamma}\n")
        header = "Orthogroup\t" + "\t".join(NAMES)
        (tables / "Orthogroups.GeneCount.tsv").write_text(header + "\tTotal\n" + "".join(counts))
        (tables / "Orthogroups.tsv").write_text(header + "\n" + "".join(members))
        opts = dict(wgd_count_og_detection=mode, wgd_count_og_panel_fraction="0.2", wgd_seed="1",
                    wgd_count_event_fractions="0.5", wgd_count_family_gamma_shape="none")
        result = run_core(workspace, **opts)
        assert result.returncode == 0, result.stdout + result.stderr
        root = workspace / "output/genome_evolution/wgd_ssd"
        model = json.loads((root / "count_model.json").read_text())
        applied = dict(zip(model["tip_names"], model["detection_probabilities"], strict=True))
        assert applied == {"Alpha_one": 1, "Beta_two": 1, "Gamma_three": .75 if mode == "estimate" else 1}
        assert (root / "count_detection.tsv").exists() == (mode == "estimate")
        audit = {r["leaf_name"]: r for r in read_table(root / "count_og_detection.tsv")}
        assert float(audit["Gamma_three"]["detection_probability"]) == .75
        assert audit["Gamma_three"]["panel_size"] == "4"
        held = {r["family_id"] for r in read_table(root / "count_family_selection.tsv")
                if r["selection"] == "held_out_for_detection"}
        assert held == {"OG001", "OG010", "OG016", "OG018"}
        fitted = {r["family_id"] for r in read_table(root / "counts.tsv")}
        assert not held & fitted and len(fitted) == 16
        summary = json.loads((root / "summary.json").read_text())
        assert summary["plan"]["parameters"]["count_og_detection"] == mode
        assert "count_og_detection.tsv" in summary["output_hashes"]
        outputs[mode] = (root / "counts.tsv").read_bytes()
    assert outputs["estimate"] == outputs["control"]


@pytest.mark.parametrize("options,message", [
    ({"wgd_count_detection_tsv": "explicit.tsv"}, "without BUSCO"),
    ({"wgd_count_busco_detection": "complete"}, "without BUSCO"),
    ({"wgd_count_og_panel_fraction": "1"}, "panel fraction"),
])
def test_wgd_rejects_conflicting_og_detection(tmp_path, options, message):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    result = run_core(workspace, wgd_count_og_detection="estimate", **options)
    assert result.returncode != 0 and message in result.stderr


def test_wgd_stage_forwards_fixed_background_events(tmp_path):
    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    fixed = workspace / "fixed_events.tsv"
    fixed.write_text("branch_id\tretention\tevent_fraction\tmultiplicity\n1\t0.5\t0.5\t2\n")
    result = run_core(workspace, wgd_count_fixed_events_tsv=fixed.name, wgd_count_event_fractions="0.5",
                      wgd_count_family_gamma_shape="none")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["plan"]["count_fixed_events_tsv"] == str(fixed)
    assert str(fixed) in summary["plan"]["input_hashes"]
    model = json.loads((root / "count_model.json").read_text())
    assert [event["branch_id"] for event in model["fixed_background_events"]] == [1]
    assert {int(row["branch_id"]) for row in read_table(root / "count_candidates.tsv")} == {2, 3, 4}
    gene = tmp_path / "gene.nwk"
    gene.write_text("((Alpha_one_a,Beta_two_a),Gamma_three_a);\n")
    output = tmp_path / "family"
    native = subprocess.run([sys.executable, str(HELPER), "classify", "--gene-tree", str(gene), "--species-tree",
                             summary["plan"]["species_tree"], "--evidence", str(root), "--family-id", "sample",
                             "--output", str(output), "--native-tree-likelihood", "1"],
                            capture_output=True, text=True, timeout=90)
    assert native.returncode == 0, native.stdout + native.stderr
    likelihood = json.loads((output / "native_tree_likelihood.json").read_text())
    assert likelihood["fixed_background_events"] == model["fixed_background_events"]


@pytest.mark.parametrize("holdout", [False, True])
def test_wgd_stage_can_plot_duplication_score_without_genomes(tmp_path, holdout):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    orthogroups = workspace / "output/orthofinder/Orthogroups"
    (orthogroups / "Orthogroups.GeneCount.tsv").write_text(
        "Orthogroup\t" + "\t".join(NAMES) + "\tTotal\nOG000\t2\t2\t1\t5\nOG001\t1\t1\t1\t3\n")
    (orthogroups / "Orthogroups.tsv").write_text(
        "Orthogroup\t" + "\t".join(NAMES) + "\n"
        "OG000\tAlpha_one_a, Alpha_one_b\tBeta_two_a, Beta_two_b\tGamma_three_a\n"
        "OG001\tAlpha_one_c\tBeta_two_c\tGamma_three_b\n")
    archive = workspace / "rooted_tree.zip"
    with ZipFile(archive, "w") as stream:
        stream.writestr("rooted_tree/OG000_root.nwk",
                        "(((Alpha_one_a,Beta_two_a),(Alpha_one_b,Beta_two_b)),Gamma_three_a);")
        stream.writestr("rooted_tree/OG001_root.nwk", "((Alpha_one_c,Beta_two_c),Gamma_three_b);")
    overlay = {}
    if holdout:
        table, model = workspace / "events.tsv", workspace / "counts.json"
        counts = workspace / "normalized.tsv"
        counts.write_text("family_id\t" + "\t".join(NAMES) + "\nf1\t2\t2\t1\nf2\t1\t1\t1\n")
        process = subprocess.run([sys.executable, "-m", "nwkit", "wgd-count", "--infile",
                                  str(workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"),
                                  "--counts", str(counts),
                                  "--event-fractions", "0.5", "--family-gamma-shape", "none",
                                  "--outfile", str(table), "--model-out", str(model)], capture_output=True, text=True,
                                 timeout=90)
        assert process.returncode == 0, process.stdout + process.stderr
        overlay = {"wgd_count_overlay_table": table.name, "wgd_count_overlay_model": model.name}
    result = run_core(workspace, wgd_gene_trees_file="rooted_tree.zip", wgd_min_duplication_score="0.5",
                      wgd_duplication_taxon_holdout=str(int(holdout)), wgd_duplication_coverage_audit=str(int(holdout)),
                      wgd_duplication_root_audit=str(int(holdout)), wgd_duplication_family_panels="3" if holdout else "0",
                      wgd_duplication_copy_split_audit=str(int(holdout)), **overlay)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["candidate_model"] == "rooted_gene_tree_duplication_score"
    assert summary["num_input_gene_trees"] == 2
    row, = read_table(root / "wgd_events.tsv")
    assert row["event_support"] == "duplication-only-candidate"
    assert float(row["duplication_score"]) == 0.5
    assert not (root / "count_model.json").exists()
    assert (root / "wgd_species_tree.png").stat().st_size > 1000
    holdout_path = root / "duplication_taxon_holdout.tsv"
    assert holdout_path.is_file() == holdout
    assert (holdout_path.name in summary["output_hashes"]) == holdout
    coverage = root / "duplication_coverage.tsv"
    assert coverage.is_file() == holdout
    orientation = root / "duplication_root_orientations.tsv"
    assert orientation.is_file() == holdout
    panels = root / "duplication_family_panels.tsv"
    assert panels.is_file() == holdout
    strata = root / "duplication_family_size_strata.tsv"
    assert strata.is_file() == holdout
    copy_splits = root / "duplication_copy_splits.tsv"
    assert copy_splits.is_file() == holdout
    if holdout:
        overlay_rows = read_table(root / "count_overlay.tsv")
        assert len(overlay_rows) == 4
        assert {r["count_support"] for r in overlay_rows} == {"not_calibrated"}
        assert str(table) in summary["plan"]["input_hashes"] and str(model) in summary["plan"]["input_hashes"]
        assert "count_overlay.tsv" in summary["output_hashes"]
        redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw", count_overlay_table=None,
                                 count_overlay_model=None)
        replot_with_custom_style(redraw)
        assert (redraw.output / "wgd_species_tree.png").read_bytes() == (root / "wgd_species_tree.png").read_bytes()
        assert (redraw.output / "count_overlay.tsv").read_bytes() == (root / "count_overlay.tsv").read_bytes()
        assert (redraw.output / "plot_provenance.json").is_file()
        copied, = read_table(copy_splits)
        assert copied["same_tip_and_both_splits"] == "1" and copied["same_tip_and_both_splits_score"] == "0.5"
        assert copy_splits.name in summary["output_hashes"]
        assert summary["plan"]["parameters"]["duplication_family_panels"] == 3
        assert sum(int(row["families_in_panel"]) for row in read_table(panels)) == 2
        size_rows = [row for row in read_table(strata) if row["metric"] == "tree_tips"]
        assert sum(int(row["eligible_families"]) for row in size_rows) == 2
        assert sum(int(row["supporting_families"]) for row in size_rows) == 1
        assert strata.name in summary["output_hashes"]
        audited, = read_table(coverage)
        assert audited["eligible_complete"] == "2" and audited["eligible_partial"] == "0"
        assert audited["projected_score"] == audited["complete_case_score"] == "0.5"
        assert audited["partial_case_score"] == ""
        assert coverage.name in summary["output_hashes"]
        oriented, = read_table(orientation)
        assert oriented["rooted_supporting_families"] == "1"
        assert oriented["extra_families_under_alternate_root"] == "0"
        assert oriented["any_orientation_score"] == "0.5"
        assert orientation.name in summary["output_hashes"]
        estimates = read_table(holdout_path)
        assert {r["excluded_taxon"] for r in estimates} == set(NAMES)
        assert all(r["species_event_id"] == row["species_event_id"] for r in estimates)
        assert all(r["branch_identifiable"] == "0" and r["duplication_score"] == "NA" for r in estimates)


@pytest.mark.parametrize("ds_method", ["yn00", "gy94", "gy94-regularized"])
def test_wgd_stage_uses_cross_anchors_in_candidate_plot(tmp_path, ds_method):
    from hashlib import sha256
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    manifest = ["species_a\tspecies_b\tbed_a\tbed_b\tanchors\n"]
    a, b, c = NAMES
    for name in (a, b):
        (workspace / f"{name}.bed").write_text("".join(
            f"chr{copy}\t{i * 10}\t{i * 10 + 5}\t{name}_{copy}{i}\n"
            for copy in ("a", "b") for i in range(5)))
        (workspace / f"{name}.anchors").write_text("###\n" + "".join(
            f"{name}_a{i}\t{name}_b{i}\t1\n" for i in range(5)))
        manifest.append(f"{name}\t{name}\t{name}.bed\t{name}.bed\t{name}.anchors\n")
    (workspace / "cross.anchors").write_text("".join("###\n" + "".join(
        f"{a}_{copy}{i}\t{b}_{copy}{i}\t1\n" for i in range(5)) for copy in ("a", "b")))
    manifest.append(f"{a}\t{b}\t{a}.bed\t{b}.bed\tcross.anchors\n")
    (workspace / "cross.tsv").write_text("".join(manifest))
    orthogroups = workspace / "output/orthofinder/Orthogroups"
    (orthogroups / "Orthogroups.GeneCount.tsv").write_text(
        "Orthogroup\t" + "\t".join(NAMES) + "\tTotal\n" + "".join(f"OG{i:03d}\t2\t2\t1\t5\n" for i in range(5)))
    (orthogroups / "Orthogroups.tsv").write_text("Orthogroup\t" + "\t".join(NAMES) + "\n" + "".join(
        f"OG{i:03d}\t{a}_a{i}, {a}_b{i}\t{b}_a{i}, {b}_b{i}\t{c}_a{i}\n" for i in range(5)))
    (workspace / "cross_cds.tsv").write_text(f"species\tcds\n{a}\t{a}.fa\n{b}\t{b}.fa\n{c}\t{c}.fa\n")
    for name in (a, b):
        (workspace / f"{name}.fa").write_text("".join(
            f">{name}_{copy}{i}\nATG" + ("GCT" if copy == "a" else "GCA") * 90 + "\n"
            for copy in ("a", "b") for i in range(5)))
    (workspace / f"{c}.fa").write_text("".join(f">{c}_a{i}\nATG" + "GCTGCCGCA" * 30 + "\n" for i in range(5)))
    with ZipFile(workspace / "rooted_tree.zip", "w") as stream:
        for i in range(5):
            stream.writestr(f"OG{i:03d}_root.nwk", f"((({a}_a{i},{b}_a{i}),({a}_b{i},{b}_b{i})),{c}_a{i});")
    with ZipFile(workspace / "boot.zip", "w") as stream:
        stream.writestr("OG000_generax.ufboot.nwk", f"(({a}_a0,{b}_a0)100,({a}_b0,{b}_b0)88,{c}_a0);")
    result = run_core(workspace, wgd_gene_trees_file="rooted_tree.zip", wgd_cross_synteny_file="cross.tsv",
                      wgd_min_cross_windows="1", wgd_cross_ks_cds_file="cross_cds.tsv",
                      wgd_cross_tree_support_file="boot.zip", wgd_max_ks_quartets="3", wgd_cross_orientation_audit="1",
                      wgd_cross_require_unique_phase="1", wgd_cross_require_both_orientations="1",
                      wgd_max_ks_outgroup_families="11", wgd_max_terminal_ks_families="4", wgd_ks_component_holdout="1",
                      wgd_cross_ks_method=ds_method, wgd_ks_sister_panels="1", wgd_ks_rooted_copies="1",
                      wgd_cross_two_region_holdout="1")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    self_rows = {r["descendant_taxa"]: r for r in read_table(root / "self_tree_branches.tsv")}
    assert self_rows[f"{a},{b}"]["supporting_families"] == "5"
    assert self_rows[f"{a},{b}"]["assessment"] == "localized"
    assert summary["plan"]["parameters"].get("cross_ks_method", "yn00") == ds_method
    assert summary["plan"]["parameters"]["ks_rooted_copies"] == 1
    rooted_rows = read_table(root / "cross_ks_rooted_copies.tsv")
    assert len(rooted_rows) == 3
    assert all(r["outgroup_species"] == c and r["common_codons"] == "91" for r in rooted_rows)
    assert all(len(r["pair_statuses"].split(",")) == 10 for r in rooted_rows)
    assert len(read_table(root / "cross_ks_rooted_alignments.code1.tsv")) == 30
    assert "cross_ks_rooted_copy_summary.tsv" in summary["output_hashes"]
    balance, = read_table(root / "cross_ks_rooted_rate_balance.tsv")
    assert balance["species_a"] == a and balance["species_b"] == b
    assert balance["num_families"] == "0" and balance["status"] == "no_usable_paths"
    if ds_method != "yn00":
        assert any(path.endswith("/dnds_mle.py") for path in summary["plan"]["input_hashes"])
        statuses = {row["status"] for row in read_table(root / "cross_ks_pair_ds.code1.tsv")}
        assert "identical" in statuses
    row, = read_table(root / "wgd_events.tsv")
    pair, = read_table(root / "cross_synteny_pairs.tsv")
    assert row["event_support"] == "duplication-and-synteny-candidate"
    assert row["species_event_id"] == pair["species_event_id"]
    assert pair["matched_paired_windows"] == "1" and pair["matched_families"] == "5"
    assert {"cross_synteny_pairs.tsv", "cross_synteny_windows.tsv", "cross_synteny_copy_phase.tsv"} <= summary["output_hashes"].keys()
    phase, = read_table(root / "cross_synteny_copy_phase.tsv")
    distinct_phase, = read_table(root / "cross_synteny_distinct_quartet_phase.tsv")
    assert distinct_phase["concordant_only_distinct_quartets"] == "5"
    assert distinct_phase["discordant_only_distinct_quartets"] == distinct_phase["ambiguous_distinct_quartets"] == "0"
    assert "cross_synteny_distinct_quartet_phase.tsv" in summary["output_hashes"]
    assert phase["concordant_only_quartets"] == "5" and phase["concordant_only_windows"] == "1"
    assert phase["ambiguous_quartets"] == phase["discordant_only_quartets"] == "0"
    overlap, = read_table(root / "duplication_synteny_family_overlap.tsv")
    assert overlap["matched_paired_families"] == overlap["matched_either"] == "5"
    assert overlap["score_after_exclusion"] == ""
    assert "duplication_synteny_family_overlap.tsv" in summary["output_hashes"]
    coverage, = read_table(root / "cross_synteny_archive_coverage.tsv")
    assert coverage["num_cross_anchor_pairs"] == coverage["num_archive_family_anchor_pairs"] == "10"
    assert coverage["num_observable_windows"] == coverage["num_archive_family_windows"] == "2"
    orientation, = read_table(root / "cross_synteny_orientation.tsv")
    assert orientation["status"] == "supports_in_both"
    assert orientation["a_matched_paired_windows"] == orientation["b_matched_paired_windows"] == "1"
    quartets_overlap, unique_overlap = read_table(root / "cross_synteny_orientation_quartets.tsv")
    assert quartets_overlap["status"] == "assessed_both" and quartets_overlap["shared_quartets"] == "5"
    assert quartets_overlap["shared_windows_a"] == quartets_overlap["shared_windows_b"] == "1"
    assert unique_overlap["mode"] == "unique_phase" and unique_overlap["shared_quartets"] == "5"
    assert row["synteny_block_definition"] == "uniquely_concordant_four_copy_paths_in_both_orientations"
    nonreused, = read_table(root / "cross_synteny_anchor_nonreuse.tsv")
    assert nonreused["num_nonreused_anchor_windows"] == nonreused["num_nonreused_archive_family_windows"] == "2"
    regions = read_table(root / "cross_synteny_region_summary.tsv")
    region = regions[0]
    assert region["mode"] == "paired" and region["regions"] == "1"
    assert region["num_holdouts_losing_support"] == "1"
    both = next(row for row in regions if row["mode"] == "both_orientations")
    assert both["supports_before_holdout"] == "1" and both["num_holdouts_losing_support"] == "1"
    assert "cross_synteny_regions.tsv" in summary["output_hashes"]
    two_regions = read_table(root / "cross_synteny_two_region_holdout.tsv")
    assert all(r["status"] == "fewer_than_two_regions" for r in two_regions)
    assert "cross_synteny_two_region_holdout.tsv" in summary["output_hashes"]
    contig_holdouts = read_table(root / "cross_synteny_contig_holdout.tsv")
    assert {row["num_contigs_removed"] for row in contig_holdouts} == {"1", "2"}
    assert "cross_synteny_contig_holdout.tsv" in summary["output_hashes"]
    assert read_table(root / "cross_synteny_nested_copies.tsv") == []
    support = {row["family_id"]: row for row in read_table(root / "cross_synteny_tree_support.tsv")}
    assert support["OG000"]["first_copy_support"] == "100.0"
    assert support["OG000"]["second_copy_support"] == "88.0"
    assert support["OG000"]["duplication_support"] == ""
    assert support["OG001"]["status"] == "archive_missing"
    paths = read_table(root / "cross_synteny_node_paths.tsv")
    assert len(paths) == 5 and all(path["used_in_candidate_mode"] == "1" for path in paths)
    if ds_method == "yn00":
        gene = tmp_path / "cross_node.nwk"
        gene.write_text(f"((({a}_a0,{b}_a0),({a}_b0,{b}_b0)),{c}_a0);\n")
        classification = tmp_path / "cross_node"
        classify(SimpleNamespace(evidence=root, species_tree=Path(summary["plan"]["species_tree"]), gene_tree=gene,
                                 output=classification, family_id="OG000", species_parser="extended-taxonomic",
                                 species_regex="", species_map="", proximal_distance=10, native_tree_likelihood=0))
        path, = read_table(classification / "cross_synteny_node_evidence.tsv")
        assert path["mapping_status"] == "exact_node_match"
        origin, = read_table(classification / "duplication_origins.tsv")
        assert origin["classification"] == "unresolved" and origin["gene_clade_id"] == path["gene_clade_id"]
        assert "cross_synteny_matched_paths=1" in (classification / "classified_gene_tree.nhx").read_text()
        redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw", count_overlay_table=None,
                                 count_overlay_model=None)
        replot_with_custom_style(redraw)
        for name in ("wgd_species_tree.png", "wgd_cross_ks.png"):
            assert (redraw.output / name).read_bytes() == (root / name).read_bytes()
    assert str(workspace / "boot.zip") in summary["plan"]["input_hashes"]
    assert row["cross_ks_status"] == "inconclusive"
    assert len(read_table(root / "cross_ks_paralogs.tsv")) == 10
    quartets = read_table(root / "cross_ks_quartets.tsv")
    assert len(quartets) == 3 and {r["species_event_id"] for r in quartets} == {row["species_event_id"]}
    assert "cross_ks_quartets.tsv" in summary["output_hashes"]
    assert summary["plan"]["parameters"]["max_ks_outgroup_families"] == 11
    assert {r["status"] for r in read_table(root / "cross_ks_common_outgroups.tsv")} == {"missing_trio"}
    assert {r["status"] for r in read_table(root / "cross_ks_outgroup_topology.tsv")} == {"missing_trio"}
    assert "cross_ks_outgroup_topology.tsv" in summary["output_hashes"]
    assert {r["status"] for r in read_table(root / "cross_ks_outgroup_sister_order.tsv")} == {"missing_trio"}
    assert "cross_ks_outgroup_sister_order.tsv" in summary["output_hashes"]
    assert read_table(root / "cross_ks_common_outgroup_pairs.tsv") == []
    assert {"cross_ks_common_outgroups.tsv", "cross_ks_common_outgroup_pairs.tsv"} <= summary["output_hashes"].keys()
    assert summary["plan"]["parameters"]["ks_sister_panels"] == 1
    assert read_table(root / "cross_ks_sister_panels.tsv") == []
    assert read_table(root / "cross_ks_sister_panel_pairs.tsv") == []
    assert summary["plan"]["parameters"]["max_terminal_ks_families"] == 4
    assert len(read_table(root / "terminal_ks_quartets.tsv")) == 8
    terminal = {row["species"]: row for row in read_table(root / "terminal_ks_summary.tsv")}
    assert terminal[a]["status"] == "no_complete_quartets" and terminal[a]["sampled_families"] == "4"
    assert terminal[c]["status"] == "unavailable_self_or_cds"
    assert summary["plan"]["parameters"]["ks_component_holdout"] == 1
    held = read_table(root / "cross_ks_component_holdout.tsv")
    assert len(held) == 2
    assert all(r["status"] in {"no_measured_pairs", "single_component"} for r in held)
    assert all(r["drop_component_min"] == r["drop_component_max"] == "" for r in held)
    contig_ages = read_table(root / "cross_ks_contig_holdout.tsv")
    assert len(contig_ages) == 4
    assert {r["num_contigs_removed"] for r in contig_ages} == {"1", "2"}
    assert "cross_ks_contig_holdout.tsv" in summary["output_hashes"]
    assert all(row["status"] == "missing_trio" for row in read_table(root / "cross_ks_matched_boundaries.tsv"))
    assert all(row["status"] == "insufficient_window_components" for row in read_table(root / "cross_ks_focals.tsv"))
    assert "wgd_cross_ks.png" in summary["plot_hashes"]
    assert str(workspace / "cross.anchors") in summary["plan"]["input_hashes"]
    assert (root / "wgd_species_tree.png").stat().st_size > 1000
    name = "cross_ks_aligned_pairs.code1.tsv"
    header, *aligned = (root / name).read_text().splitlines(keepends=True)
    donors = []
    for i in (0, 1):
        saved = workspace / f"prior wgd {i}"
        saved.mkdir()
        donors.append(saved)
        data = (header + "".join(aligned[i::2])).encode()
        (saved / name).write_bytes(data)
        previous = {**summary, "output_hashes": {**summary["output_hashes"], name: sha256(data).hexdigest()}}
        report = "cross_ks_pair_ds.code1.tsv"
        # The first two donors deliberately contribute only half the alignments.
        previous["output_hashes"].pop(report)
        (saved / "summary.json").write_text(json.dumps(previous))
    if ds_method == "gy94" and summary["plan"].get("cross_ks_likelihood_identity"):
        import shutil

        saved = workspace / "full report donor"
        saved.mkdir()
        for file in (name, report, "summary.json"):
            shutil.copyfile(root / file, saved / file)
        donors.append(saved)
    result = run_core(workspace, wgd_gene_trees_file="rooted_tree.zip", wgd_cross_synteny_file="cross.tsv",
                      wgd_min_cross_windows="1", wgd_cross_ks_cds_file="cross_cds.tsv",
                      wgd_cross_tree_support_file="boot.zip", wgd_max_ks_quartets="3", wgd_cross_orientation_audit="1",
                      wgd_cross_require_unique_phase="1", wgd_cross_require_both_orientations="1",
                      wgd_max_ks_outgroup_families="11", wgd_max_terminal_ks_families="4", artifact_stale_policy="rebuild",
                      wgd_ks_component_holdout="1", wgd_cross_ks_method=ds_method, wgd_ks_sister_panels="1",
                      wgd_cross_ks_reuse_summary="\n".join(f"{saved.name}/summary.json" for saved in donors))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "reusing 22/22 codon alignments" in result.stdout
    if len(donors) == 3:
        assert "reusing the verified gy94 report" in result.stdout
    reused = json.loads((root / "summary.json").read_text())
    shared_outputs = {k: v for k, v in summary["output_hashes"].items()
                      if not k.startswith("cross_ks_rooted_") and k not in
                      {"cross_synteny_two_region_holdout.tsv", "cross_synteny_contig_holdout.tsv"}}
    assert reused["output_hashes"] == shared_outputs
    assert reused["plan"]["reused_cross_ks_alignments"] == {"1": [str(saved / name) for saved in donors]}
    assert {str(saved / name) for saved in donors} <= reused["plan"]["input_hashes"].keys()


def test_boundary_uncertainty_root_and_nonmonotone_values_remain_unresolved(tmp_path):
    from nwkit.clade_index import CladeIndex

    path = tmp_path / "tree.nwk"
    path.write_text("((Alpha_one:0.5,Beta_two:0.5):0.5,Gamma_three:1);")
    tree = species_tree(path)
    index = CladeIndex(tree)
    boundary = index.clade_id_for_node(tree.children[0])
    row = {"status": "ok", "monotone_from_younger_node": "not_comparable", "interval_status": "ok", "ci_lower": "0.9", "ci_upper": "1.1"}
    bounds = {("Alpha_one", boundary): row}
    assert branch_for_ks("Alpha_one", 0.5, tree, bounds)[1] == "interval_supported"
    assert branch_for_ks("Alpha_one", 1.0, tree, bounds)[1] == "boundary_overlap"
    assert branch_for_ks("Alpha_one", 1.5, tree, bounds)[0] is None
    assert branch_for_ks("Alpha_one", 0, tree, bounds)[0] is None
    assert branch_for_ks("Alpha_one", 0.5, tree, {("Alpha_one", boundary): {**row, "monotone_from_younger_node": "no"}})[0] is None


def test_evidence_from_another_full_tree_is_rejected(tmp_path):
    tree = tmp_path / "tree.nwk"
    tree.write_text("(A:1,B:1);")
    evidence = tmp_path / "evidence"
    evidence.mkdir()
    (evidence / "summary.json").write_text(json.dumps({"plan": {"species_tree": "old.nwk", "input_hashes": {"old.nwk": "wrong"}}}))
    with pytest.raises(ValueError, match="species trees differ"):
        classify(SimpleNamespace(evidence=evidence, output=tmp_path / "results", species_tree=tree))


def test_wgd_ssd_cli_help_in_owned_runtime(tmp_path):
    result = subprocess.run([sys.executable, str(HELPER), "--help"], cwd=tmp_path,
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "usage:" in result.stdout.lower()
    assert list(tmp_path.iterdir()) == []


def test_auto_depth_single_tip_reuses_only_forward_and_computes_missing_pair(tmp_path):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    manifest = ["species_a\tspecies_b\tbed_a\tbed_b\tanchors"]
    sources = ["species\tbed\tprotein"]
    for sp in NAMES:
        bed, fasta = [], []
        for chrom in ("ChrA", "ChrB"):
            for i in range(100):
                gene = f"{sp}_{chrom}_g{i}"
                bed.append(f"{chrom}\t{i*10}\t{i*10+5}\t{gene}\t0\t+\n")
                rng = random.Random(8000*i + (chrom == "ChrB"))
                fasta.append(f">{gene}\nM{''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=130))}\n")
        (workspace / f"{sp}.bed").write_text("".join(bed))
        (workspace / f"{sp}.pep").write_text("".join(fasta))
        (workspace / f"{sp}.self").write_text("".join(
            f"###\n{sp}_ChrA_g{i}\t{sp}_ChrB_g{i}\t1\n" for i in range(4)))
        manifest.append(f"{sp}\t{sp}\t{sp}.bed\t{sp}.bed\t{sp}.self")
        sources.append(f"{sp}\t{sp}.bed\t{sp}.pep")
    (workspace / "self.tsv").write_text("\n".join(manifest))
    (workspace / "sources.tsv").write_text("\n".join(sources))
    (workspace / "depth.tsv").write_text(
        manifest[0] + "\nBeta_two\tAlpha_one\tBeta_two.bed\tAlpha_one.bed\tba.anchors\n"
        "Alpha_one\tBeta_two\tAlpha_one.bed\tBeta_two.bed\tab.anchors\n"
        "Alpha_one\tGamma_three\tAlpha_one.bed\tGamma_three.bed\tag.anchors\n")
    for name, a, b in (("ba", 1, 0), ("ab", 0, 1), ("ag", 0, 2)):
        (workspace / f"{name}.anchors").write_text(f"###\n{NAMES[a]}_ChrA_g0\t{NAMES[b]}_ChrA_g0\t1\n")
    with ZipFile(workspace / "trees.zip", "w") as archive:
        for i in range(8):
            a = f"Alpha_one_ChrA_g{i}"
            if i < 4:
                a = f"({a},Alpha_one_ChrB_g{i})"
            archive.writestr(f"OG{i:03d}_root.nwk", f"(({a},Beta_two_ChrA_g{i}),Gamma_three_ChrA_g{i});")
    result = run_core(workspace, wgd_gene_trees_file="trees.zip", wgd_cross_synteny_file="self.tsv",
                      GG_TASK_CPUS="2", wgd_depth_genomes_file="sources.tsv", wgd_depth_synteny_file="depth.tsv")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["plan"]["parameters"]["depth_reference_mode"] == "auto"
    assert str(workspace / "Gamma_three.pep") in summary["plan"]["input_hashes"]
    assert {"depth_comparisons.tsv", "depth_genomes.tsv", "depth_selection.tsv",
            "depth_weights.tsv", "depth_consensus.tsv"} <= summary["output_hashes"].keys()
    assert all(float(r["weight"]) == 0 for r in read_table(root / "depth_weights.tsv"))
    assert all(r["weighted_depth"] == "NA" for r in read_table(root / "depth_consensus.tsv"))
    comparisons = read_table(root / "depth_comparisons.tsv")
    assert [(r["reference"], r["target"], r["source"]) for r in comparisons] == [
        ("Beta_two", "Alpha_one", "supplied"), ("Gamma_three", "Alpha_one", "computed")]
    direct = (root / comparisons[1]["anchors"]).read_text()
    assert "Gamma_three_ChrA_g" in direct and "\tAlpha_one_ChrA_g" in direct
    branch, = [r for r in read_table(root / "depth_branches.tsv") if r["assessment"] == "supported"]
    assert branch["depth_status"] == "insufficient"
    assert len(read_table(root / "depth_selection.tsv")) == 3
    redraw = SimpleNamespace(evidence=root, output=tmp_path / "redraw",
                             count_overlay_table=None, count_overlay_model=None)
    replot_with_custom_style(redraw)
    assert (redraw.output / "wgd_self_tree.png").read_bytes() == (root / "wgd_self_tree.png").read_bytes()
    check_compact_tree_pdf(redraw.output / "wgd_self_tree.pdf", 4)
    (root / "depth_consensus.tsv").write_text("changed")
    redraw.output = tmp_path / "tampered"
    with pytest.raises(ValueError, match="depth_consensus.tsv"):
        replot(redraw)


@pytest.mark.parametrize("homolog", [False, True])
def test_depth_empty_comparison_is_uninformative(tmp_path, homolog):
    from workflow.support.wgd_depth_reference import compute_pair

    sources = {}
    for sp in ("A", "B"):
        bed, fasta = tmp_path / f"{sp}.bed", tmp_path / f"{sp}.pep"
        bed.write_text(f"x\t0\t1\t{sp}_gene\t0\t+\n")
        rng = random.Random(98 if homolog or sp == "A" else 318)
        fasta.write_text(f">{sp}_gene\nM{''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=150))}\n")
        sources[sp] = dict(bed=bed, protein=fasta)
    path = compute_pair(sources, "A", "B", tmp_path / "unit", 1)
    assert path.read_bytes() == b""


@pytest.mark.parametrize("mode", [None, "auto", "manual"])
def test_auto_depth_native_self_inputs_without_supported_events(tmp_path, mode):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace)
    with ZipFile(workspace / "rooted_tree.zip", "w") as archive:
        for i in range(4, 8):
            archive.writestr(f"OG{i:03d}_root.nwk",
                             f"((Alpha_one_ChrA_g{i},Beta_two_ChrA_g{i}),Gamma_three_ChrA_g{i});")
    options = {} if mode is None else {"wgd_depth_reference_mode": mode}
    result = run_core(workspace, wgd_gene_trees_file="rooted_tree.zip", **options)
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    if mode == "manual":
        assert not list(root.glob("depth_*.tsv"))
        return
    assert read_table(root / "depth_consensus.tsv")
    assert {r["species"] for r in read_table(root / "depth_genomes.tsv")} == set(NAMES)
    assert not read_table(root / "depth_selection.tsv")
    assert not read_table(root / "depth_comparisons.tsv")
    assert not (root / "depth_anchors").exists()
    assert [row["depth_status"] for row in read_table(root / "depth_branches.tsv")] == ["not_supported"] * 4
    check_compact_tree_pdf(root / "wgd_self_tree.pdf", 4)


def test_wgd_stage_block_permutations_are_opt_in(tmp_path):
    from zipfile import ZipFile

    workspace = tmp_path / "workspace"
    fixture(workspace, genomes=False)
    bad = run_core(workspace, wgd_block_permutations="99")
    assert bad.returncode and "Block permutations require" in bad.stderr
    bad = run_core(workspace, wgd_block_hierarchy="1")
    assert bad.returncode and "Block hierarchy requires" in bad.stderr
    species = ("Alpha_one", "Beta_two", "Gamma_three", "Delta_four")
    (workspace / "tree.nwk").write_text("((Alpha_one:1,Beta_two:1):3,(Gamma_three:1,Delta_four:1):3);")
    tables = workspace / "output/orthofinder/Orthogroups"
    header = "Orthogroup\t" + "\t".join(species)
    members, counts = [header], [header]
    for i in range(120):
        members.append(f"OG{i}\t" + "\t".join(f"{s}_{i}" for s in species))
        counts.append(f"OG{i}\t1\t1\t1\t1")
    members.append("event\tAlpha_one_x, Alpha_one_y\tBeta_two_x, Beta_two_y\tGamma_three_x\tDelta_four_y")
    counts.append("event\t2\t2\t1\t1")
    (tables / "Orthogroups.tsv").write_text("\n".join(members))
    (tables / "Orthogroups.GeneCount.tsv").write_text("\n".join(counts))
    manifest = ["species_a\tspecies_b\tbed_a\tbed_b\tanchors"]
    for s in species:
        ranks = sorted(range(120), key=lambda i: i if s in species[:2] else (i % 10, i))
        lines = [f"{j//10}\t{10*j}\t{10*j+4}\t{s}_{i}\n" for j, i in enumerate(ranks)]
        (workspace / f"{s}.bed").write_text("".join(lines) + f"x\t0\t5\t{s}_x\ny\t0\t5\t{s}_y\n")
        (workspace / f"{s}.self").write_text(f"###\n{s}_x\t{s}_y\n")
        manifest.append(f"{s}\t{s}\t{s}.bed\t{s}.bed\t{s}.self")
    (workspace / "self.tsv").write_text("\n".join(manifest))
    with ZipFile(workspace / "trees.zip", "w") as archive:
        archive.writestr("trees/event_root.nwk",
                         "(((Alpha_one_x,Beta_two_x),(Alpha_one_y,Beta_two_y)),(Gamma_three_x,Delta_four_y));")
    result = run_core(workspace, wgd_gene_trees_file="trees.zip", wgd_cross_synteny_file="self.tsv",
                      wgd_species_tree="tree.nwk", wgd_block_permutations="99", wgd_block_hierarchy="1")
    assert result.returncode == 0, result.stdout + result.stderr
    root = workspace / "output/genome_evolution/wgd_ssd"
    summary = json.loads((root / "summary.json").read_text())
    assert summary["plan"]["parameters"]["block_permutations"] == 99
    assert summary["block_calibration"]["draws"] == 99
    assert summary["primary_branch_evidence"] == "hierarchy_branches.tsv"
    assert any(p.endswith("wgd_block_calibration.py") for p in summary["plan"]["input_hashes"])
    assert len(read_table(root / "block_branches.tsv")) == 6
    assert len(read_table(root / "block_folds.tsv")) == 12
    assert len(read_table(root / "block_weights.tsv")) == 2
    assert "block_test_weights.tsv" in summary["output_hashes"]
    assert summary["block_calibration"]["hierarchy"]["enriched"] == 0
    assert any(k.endswith("wgd_block_hierarchy.py") for k in summary["plan"]["input_hashes"])
    assert len(read_table(root / "hierarchy_quality.tsv")) == 4
    assert len(read_table(root / "hierarchy_folds.tsv")) == 12
    assert len(read_table(root / "hierarchy_branches.tsv")) == 6
    assert "hierarchy_fit.json" in summary["output_hashes"]
