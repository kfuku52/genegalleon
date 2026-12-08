import gzip
import hashlib
import io
import json
import os
import re
import shutil
import sqlite3
import subprocess
from pathlib import Path

import pandas
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
HGT_CORE = REPO_ROOT / "workflow" / "core" / "gg_hgt_core.sh"


def _hgt_read(root, relative):
    from workflow.support.directory_output_store import open_binary
    with open_binary(root, str(relative), kind="hgt") as handle:
        return handle.read()


def _hgt_table(root, relative):
    return pandas.read_csv(io.BytesIO(_hgt_read(root, relative)), sep="\t")


def _hgt_members(root, directory):
    from workflow.support.orthofinder_output_store import archive_records
    raw = root / directory
    if raw.is_dir():
        return {path.relative_to(raw).as_posix() for path in raw.rglob("*") if path.is_file()}
    if (root / (directory + ".zip")).is_file():
        return {row["path"] for row in archive_records(root, directory)["files"]}
    return set()


def _hgt_snapshot(root, paths):
    from workflow.support.orthofinder_output_store import archive_records
    result = {}
    for path in paths:
        relative = path.relative_to(root)
        directory = relative.parts[0]
        member = relative.relative_to(directory).as_posix()
        metadata = next(row for row in archive_records(root, directory)["files"] if row["path"] == member)
        result[str(path)] = (metadata["mtime_ns"], _hgt_read(root, relative))
    return result


def _has_r_package(package: str) -> bool:
    completed = subprocess.run(
        ["Rscript", "-e", f'suppressPackageStartupMessages(library("{package}", quietly=TRUE))'],
        capture_output=True,
        text=True,
        check=False,
    )
    return completed.returncode == 0


def _write_gzip_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)


def _install_stub_ggimage(tmp_path: Path) -> Path:
    lib_dir = tmp_path / "r_stub_lib"
    src_dir = tmp_path / "ggimage_stub"
    r_dir = src_dir / "R"
    r_dir.mkdir(parents=True, exist_ok=True)
    (src_dir / "DESCRIPTION").write_text(
        "\n".join(
            [
                "Package: ggimage",
                "Type: Package",
                "Title: Stub ggimage for workflow integration tests",
                "Version: 0.0.0.9000",
                "Authors@R: person('Codex', 'Stub', email = 'stub@example.com', role = c('aut', 'cre'))",
                "Description: Minimal stub package so requireNamespace('ggimage') succeeds during integration tests.",
                "License: MIT",
                "Encoding: UTF-8",
                "LazyData: true",
            ]
        ),
        encoding="utf-8",
    )
    (src_dir / "NAMESPACE").write_text('exportPattern("^[[:alpha:]]+")\n', encoding="utf-8")
    (r_dir / "stub.R").write_text("stub_ggimage <- function() invisible(TRUE)\n", encoding="utf-8")
    lib_dir.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(
        ["R", "CMD", "INSTALL", "-l", str(lib_dir), str(src_dir)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    return lib_dir


def _install_fake_conda(tmp_path: Path) -> Path:
    bin_dir = tmp_path / "fake_conda_bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    script_path = bin_dir / "conda"
    script_path.write_text(
        "\n".join(
            [
                "#!/usr/bin/env bash",
                "if [[ \"$1\" == \"shell.bash\" && \"$2\" == \"hook\" ]]; then",
                "  cat <<'EOF'",
                "conda() {",
                "  case \"$1\" in",
                "    activate|deactivate)",
                "      return 0",
                "      ;;",
                "    *)",
                "      return 0",
                "      ;;",
                "  esac",
                "}",
                "EOF",
                "  exit 0",
                "fi",
                "exit 0",
            ]
        ),
        encoding="utf-8",
    )
    script_path.chmod(0o755)
    return bin_dir


def _write_branch_db(db_path: Path) -> None:
    branch = pandas.DataFrame(
        [
            {
                "orthogroup": "OG0001",
                "branch_id": 3,
                "node_name": "n3",
                "gene_labels": "Arabidopsis_thaliana_geneA; Arabidopsis_thaliana_geneB",
                "num_leaf": 2,
                "so_event": "S",
                "taxon": "",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "H",
                "generax_transfer": "Y@Escherichia_coli@Arabidopsis_thaliana",
                "generax_event_parent": "S",
                "clade_min_expression_pearsoncor": 0.75,
                "num_intron": pandas.NA,
                "intron_present": pandas.NA,
                "synteny_support_score": pandas.NA,
                "sprot_best": pandas.NA,
                "organism": pandas.NA,
                "taxid_y": pandas.NA,
                "expression_cond1": pandas.NA,
                "expression_cond2": pandas.NA,
            },
            {
                "orthogroup": "OG0001",
                "branch_id": 1,
                "node_name": "Arabidopsis_thaliana_geneA",
                "gene_labels": "Arabidopsis_thaliana_geneA",
                "num_leaf": 1,
                "so_event": "L",
                "taxon": "Arabidopsis thaliana",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "L",
                "generax_transfer": "",
                "generax_event_parent": "H",
                "clade_min_expression_pearsoncor": pandas.NA,
                "num_intron": 2,
                "intron_present": 1,
                "synteny_support_score": 0.8,
                "sprot_best": "P00001",
                "organism": "Escherichia coli str. K-12",
                "taxid_y": pandas.NA,
                "expression_cond1": 12.0,
                "expression_cond2": 9.0,
            },
            {
                "orthogroup": "OG0001",
                "branch_id": 2,
                "node_name": "Arabidopsis_thaliana_geneB",
                "gene_labels": "Arabidopsis_thaliana_geneB",
                "num_leaf": 1,
                "so_event": "L",
                "taxon": "Arabidopsis thaliana",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "L",
                "generax_transfer": "",
                "generax_event_parent": "H",
                "clade_min_expression_pearsoncor": pandas.NA,
                "num_intron": 1,
                "intron_present": 1,
                "synteny_support_score": 0.6,
                "sprot_best": "P00002",
                "organism": "Bacillus subtilis subsp. subtilis",
                "taxid_y": pandas.NA,
                "expression_cond1": 8.0,
                "expression_cond2": 7.0,
            },
        ]
    )
    db_path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_path) as conn:
        branch.to_sql("branch", conn, index=False)


def _write_stat_branch(path: Path) -> None:
    df = pandas.DataFrame(
        [
            {
                "orthogroup": "OG0001",
                "branch_id": 3,
                "parent": -999,
                "child1": 1,
                "child2": 2,
                "node_name": "n3",
                "gene_labels": "Arabidopsis_thaliana_geneA; Arabidopsis_thaliana_geneB",
                "num_leaf": 2,
                "so_event": "S",
                "taxon": "",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "H",
                "generax_transfer": "Y@Escherichia_coli@Arabidopsis_thaliana",
                "generax_event_parent": "S",
                "bl_rooted": 0.25,
                "support_unrooted": 100,
                "clade_min_expression_pearsoncor": 0.75,
                "expression_cond1": pandas.NA,
                "expression_cond2": pandas.NA,
                "start": pandas.NA,
                "end": pandas.NA,
                "chromosome": "",
                "tmhmm_predhel": pandas.NA,
                "num_intron": pandas.NA,
                "intron_positions": "",
                "cdskit_localize_p_noTP": pandas.NA,
                "cdskit_localize_p_SP": pandas.NA,
                "cdskit_localize_p_mTP": pandas.NA,
                "cdskit_localize_p_cTP": pandas.NA,
                "cdskit_localize_p_lTP": pandas.NA,
                "fimo_start": "",
                "fimo_end": "",
                "fimo_strand": "",
                "fimo_alt_id": "",
                "fimo_qvalue": "",
                "promoter_available": "",
                "promoter_N": "",
            },
            {
                "orthogroup": "OG0001",
                "branch_id": 1,
                "parent": 3,
                "child1": pandas.NA,
                "child2": pandas.NA,
                "node_name": "Arabidopsis_thaliana_geneA",
                "gene_labels": "Arabidopsis_thaliana_geneA",
                "num_leaf": 1,
                "so_event": "L",
                "taxon": "Arabidopsis thaliana",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "L",
                "generax_transfer": "",
                "generax_event_parent": "H",
                "bl_rooted": 0.10,
                "support_unrooted": 95,
                "clade_min_expression_pearsoncor": pandas.NA,
                "expression_cond1": 12.0,
                "expression_cond2": 9.0,
                "start": 100,
                "end": 220,
                "chromosome": "chr1",
                "tmhmm_predhel": 1,
                "num_intron": 2,
                "intron_positions": "3;9",
                "cdskit_localize_p_noTP": 0.10,
                "cdskit_localize_p_SP": 0.70,
                "cdskit_localize_p_mTP": 0.10,
                "cdskit_localize_p_cTP": 0.05,
                "cdskit_localize_p_lTP": 0.05,
                "fimo_start": "10;40",
                "fimo_end": "14;44",
                "fimo_strand": "+;+",
                "fimo_alt_id": "M1;M2",
                "fimo_qvalue": "0.001;0.003",
                "promoter_available": "Y",
                "promoter_N": "",
            },
            {
                "orthogroup": "OG0001",
                "branch_id": 2,
                "parent": 3,
                "child1": pandas.NA,
                "child2": pandas.NA,
                "node_name": "Arabidopsis_thaliana_geneB",
                "gene_labels": "Arabidopsis_thaliana_geneB",
                "num_leaf": 1,
                "so_event": "L",
                "taxon": "Arabidopsis thaliana",
                "spnode_coverage": "Arabidopsis_thaliana",
                "generax_event": "L",
                "generax_transfer": "",
                "generax_event_parent": "H",
                "bl_rooted": 0.12,
                "support_unrooted": 90,
                "clade_min_expression_pearsoncor": pandas.NA,
                "expression_cond1": 8.0,
                "expression_cond2": 7.0,
                "start": 260,
                "end": 360,
                "chromosome": "chr1",
                "tmhmm_predhel": 0,
                "num_intron": 1,
                "intron_positions": "6",
                "cdskit_localize_p_noTP": 0.75,
                "cdskit_localize_p_SP": 0.05,
                "cdskit_localize_p_mTP": 0.10,
                "cdskit_localize_p_cTP": 0.05,
                "cdskit_localize_p_lTP": 0.05,
                "fimo_start": "16",
                "fimo_end": "20",
                "fimo_strand": "-",
                "fimo_alt_id": "M1",
                "fimo_qvalue": "0.002",
                "promoter_available": "Y",
                "promoter_N": "",
            },
        ]
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def _write_workspace_fixture(workspace: Path) -> None:
    trait_dir = workspace / "input" / "species_trait"
    trait_dir.mkdir(parents=True, exist_ok=True)
    (trait_dir / "species_trait.tsv").write_text("species\ttest_trait\nArabidopsis_thaliana\t1\nEscherichia_coli\t0\n")
    output_root = workspace / "output" / "orthogroup"
    _write_branch_db(output_root / "gg_orthogroup.db")
    _write_stat_branch(output_root / "stat_branch" / "OG0001_stat.branch.tsv")
    (output_root / "parameters").mkdir(parents=True, exist_ok=True)
    (output_root / "parameters" / "undated_species_tree.nwk").write_text(
        "(Arabidopsis_thaliana:1,Escherichia_coli:1)n0;\n",
        encoding="utf-8",
    )

    synteny_df = pandas.DataFrame(
        [
            {"node_name": "Arabidopsis_thaliana_geneA", "offset": -1, "group_id": "grpL"},
            {"node_name": "Arabidopsis_thaliana_geneB", "offset": -1, "group_id": "grpL"},
            {"node_name": "Arabidopsis_thaliana_geneA", "offset": 1, "group_id": "grpR"},
            {"node_name": "Arabidopsis_thaliana_geneB", "offset": 1, "group_id": "grpR"},
        ]
    )
    (output_root / "synteny").mkdir(parents=True, exist_ok=True)
    synteny_df.to_csv(output_root / "synteny" / "OG0001_synteny.tsv", sep="\t", index=False)

    rps_df = pandas.DataFrame(
        [
            {
                "qacc": "Arabidopsis_thaliana_geneA",
                "sacc": "PF00001",
                "stitle": "PF00001,DomainA",
                "qlen": 4,
                "slen": 50,
                "qstart": 1,
                "qend": 3,
            },
            {
                "qacc": "Arabidopsis_thaliana_geneB",
                "sacc": "PF00002",
                "stitle": "PF00002,DomainB",
                "qlen": 4,
                "slen": 40,
                "qstart": 2,
                "qend": 4,
            },
        ]
    )
    (output_root / "rpsblast").mkdir(parents=True, exist_ok=True)
    rps_df.to_csv(output_root / "rpsblast" / "OG0001_rpsblast.tsv", sep="\t", index=False)

    fasta_text = (
        ">Arabidopsis_thaliana_geneA\nATGGCCATGGCC\n"
        ">Arabidopsis_thaliana_geneB\nATGAACATGAAC\n"
    )
    _write_gzip_text(output_root / "clipkit" / "OG0001_cds.clipkit.fa.gz", fasta_text)
    _write_gzip_text(output_root / "orthogroup_extraction_fasta" / "OG0001_orthogroup_extraction.fa.gz", fasta_text)
    _write_gzip_text(output_root / "maxalign" / "OG0001_cds.maxalign.fa.gz", fasta_text)
    _write_gzip_text(output_root / "mafft" / "OG0001_cds.aln.fa.gz", fasta_text)
    _write_gzip_text(output_root / "protein_fasta" / "OG0001_pep.fa.gz", fasta_text)
    _write_gzip_text(output_root / "cds_fasta" / "OG0001_cds.fa.gz", fasta_text)

    (output_root / "dated_tree").mkdir(parents=True, exist_ok=True)
    (output_root / "dated_tree" / "OG0001_dated.nwk").write_text(
        "(Arabidopsis_thaliana_geneA:0.1,Arabidopsis_thaliana_geneB:0.1);\n",
        encoding="utf-8",
    )

    (output_root / "meme").mkdir(parents=True, exist_ok=True)
    (output_root / "meme" / "OG0001_meme.xml").write_text(
        "\n".join(
            [
                "<MEME>",
                "  <motifs>",
                "    <motif id=\"motif_1\" name=\"MotifAlpha\" alt=\"TF_ALPHA\" width=\"10\" sites=\"5\" e_value=\"1e-6\"/>",
                "    <motif id=\"motif_2\" name=\"MotifBeta\" width=\"8\" sites=\"3\" e_value=\"2e-4\"/>",
                "  </motifs>",
                "</MEME>",
            ]
        ),
        encoding="utf-8",
    )


def test_hgt_core_rejects_explicit_missing_contamination_directory(tmp_path: Path):
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    env = dict(os.environ)
    env.update({
        "gg_workspace_dir": str(workspace),
        "hgt_contamination_dir": str(tmp_path / "missing-contamination"),
        "run_hgt_eval": "0",
        "run_hgt_plot": "0",
    })
    completed = subprocess.run(
        ["bash", str(HGT_CORE)], cwd=str(REPO_ROOT), env=env,
        capture_output=True, text=True, check=False,
    )
    assert completed.returncode != 0
    assert "HGT contamination directory was provided but not found" in completed.stderr


@pytest.mark.skipif(shutil.which("seqkit") is None, reason="seqkit is required for gg_hgt_core end-to-end validation")
def test_hgt_core_end_to_end_generates_tables_and_pdfs(tmp_path: Path):
    if not _has_r_package("rkftools"):
        pytest.skip("rkftools is required for ortholog panel rendering")

    workspace = tmp_path / "workspace"
    _write_workspace_fixture(workspace)
    from workflow.support.scaffold_taxonomy import RANKS
    scaffold_dir = workspace / "output" / "species_scaffold_taxonomy"
    scaffold_dir.mkdir()
    pandas.DataFrame([
        dict(species="Arabidopsis_thaliana", gene_id=gene, scaffold="chr1", locus_id=gene,
             count_unit="cds_id", rank=rank, host_taxid="3", label=label)
        for gene, label in [("Arabidopsis_thaliana_geneA", "incompatible"),
                            ("Arabidopsis_thaliana_geneB", "incompatible"),
                            ("Arabidopsis_thaliana_background", "compatible")]
        for rank in RANKS
    ]).to_csv(scaffold_dir / "Arabidopsis_thaliana_gene_taxonomy.tsv", sep="\t", index=False)
    stub_lib = _install_stub_ggimage(tmp_path)
    fake_conda_bin = _install_fake_conda(tmp_path)

    env = {
        key: value
        for key, value in os.environ.items()
        if not (key.startswith("CONDA") or key.startswith("MAMBA"))
    }
    env["gg_workspace_dir"] = str(workspace)
    env["run_hgt_eval"] = "1"
    env["run_hgt_plot"] = "1"
    env["hgt_use_taxonomy_db"] = "0"
    env["MPLCONFIGDIR"] = str(tmp_path / "mplconfig")
    env["PATH"] = f"{fake_conda_bin}{os.pathsep}{env['PATH']}"
    env["R_LIBS_USER"] = (
        f"{stub_lib}{os.pathsep}{env['R_LIBS_USER']}"
        if env.get("R_LIBS_USER")
        else str(stub_lib)
    )

    completed = subprocess.run(
        ["bash", str(HGT_CORE)],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr

    hgt_root = workspace / "output" / "hgt"
    branch_tsv = hgt_root / "hgt_branch_candidates.tsv"
    gene_tsv = hgt_root / "hgt_gene_candidates.tsv"
    orthogroup_tsv = hgt_root / "hgt_orthogroup_summary.tsv"
    event_tsv = hgt_root / "hgt_transfer_events.tsv"
    event_gene_tsv = hgt_root / "hgt_transfer_event_genes.tsv"
    readme_md = hgt_root / "README.md"
    overview_pdf = hgt_root / "plots" / "hgt_branch_overview.pdf"
    taxonomy_flow_pdf = hgt_root / "plots" / "hgt_taxonomy_flow.pdf"
    transfer_tree_pdf = hgt_root / "plots" / "hgt_transfer_tree.pdf"
    transfer_edges_tsv = hgt_root / "plots" / "hgt_transfer_edges.tsv"
    tree_plot_pdf = hgt_root / "tree_plot" / "OG0001_hgt_tree_plot.pdf"

    for path in [
        branch_tsv,
        gene_tsv,
        orthogroup_tsv,
        event_tsv,
        event_gene_tsv,
        readme_md,
        overview_pdf,
        taxonomy_flow_pdf,
        transfer_tree_pdf,
        transfer_edges_tsv,
    ]:
        assert path.exists(), f"Expected output not found: {path}"
        assert path.stat().st_size > 0, f"Output was empty: {path}"

    assert (hgt_root / "tree_plot.zip").is_file()
    assert not tree_plot_pdf.exists()
    assert _hgt_read(hgt_root, tree_plot_pdf.relative_to(hgt_root)).startswith(b"%PDF")
    tree_plot_readme = _hgt_read(hgt_root, "tree_plot/README.md").decode("utf-8")
    for label in ("Cand", "ContamOK", "Expr", "Intron", "SameSK", "Syn", "HitLCA"):
        assert f"**{label}**" in tree_plot_readme
    readme_text = readme_md.read_text(encoding="utf-8")
    assert "`hgt_branch_candidates.tsv`" in readme_text
    assert "`contamination_is_compatible_lineage`" in readme_text
    assert "`recipient_phylum`" in readme_text
    assert "`donor_phylum`" in readme_text
    assert "`recipient_species`" in readme_text
    assert "`donor_taxonomy`" in readme_text
    assert "`representative_besthit_organism`" in readme_text
    plot_readme = (hgt_root / "plots" / "README.md").read_text(encoding="utf-8")
    assert "`hgt_transfer_tree.pdf`" in plot_readme
    assert "`hgt_transfer_edges.tsv`" in plot_readme

    branch_df = pandas.read_csv(branch_tsv, sep="\t")
    gene_df = pandas.read_csv(gene_tsv, sep="\t")
    orthogroup_df = pandas.read_csv(orthogroup_tsv, sep="\t")
    events = pandas.read_csv(event_tsv, sep="\t")
    assert events.shape[0] == 1
    assert events.loc[0, "event_id"] == "OG0001:3:1"
    assert events.loc[0, "mapping_reason"] == "missing_generax_xml"
    assert pandas.isna(events.loc[0, "donor_scaffold_count"])
    assert pandas.read_csv(event_gene_tsv, sep="\t").empty
    # Focus is enabled by default but unresolved reconciliation is not certified.
    focus_root = hgt_root / "trait_focus"
    focus_index = _hgt_table(hgt_root, "trait_focus/index.tsv")
    assert set(focus_index["target"]) == {"ALL_CATEGORY1", "Arabidopsis_thaliana"}
    assert focus_index["event_count"].sum() == 0
    assert json.loads(_hgt_read(hgt_root, "trait_focus/manifest.json"))["source_event_count"] == 1
    focused = focus_root / 'traits/test_trait/all_category1'
    members = _hgt_members(hgt_root, "trait_focus")
    assert 'traits/test_trait/all_category1/transfer_tree.pdf' not in members
    for name in ['filtering_flow','orthogroup_species_distribution','donor_recipient_counts']:
        assert _hgt_read(hgt_root, (focused / 'plots' / (name+'.pdf')).relative_to(hgt_root)).startswith(b'%PDF')
    assert not any(path.startswith('traits/test_trait/all_category1/tree_plot/') and path.endswith('.pdf')
                   for path in members)  # Unresolved event cannot become a supported tree.
    recipient_result = focus_root / "traits/test_trait/tips/Arabidopsis_thaliana"
    assert "traits/test_trait/tips/Arabidopsis_thaliana/transfer_tree.pdf" not in members
    assert _hgt_read(hgt_root, (recipient_result / "transfer_edges.tsv").relative_to(hgt_root))
    assert _hgt_read(hgt_root, (recipient_result / "events.tsv").relative_to(hgt_root))

    assert branch_df.shape[0] == 1
    assert branch_df.loc[0, "orthogroup"] == "OG0001"
    assert branch_df.loc[0, "candidate_gene_count"] == 2
    assert branch_df.loc[0, "host_scaffold_count"] == 1
    assert branch_df.loc[0, "host_scaffold_phylum_total_count"] == 3
    assert branch_df.loc[0, "host_scaffold_background_phylum_total_count"] == 1
    assert branch_df.loc[0, "host_scaffold_background_phylum_compatible_fraction"] == 1
    assert {
        "recipient_phyla",
        "donor_phyla",
        "recipient_classes",
        "donor_families",
        "recipient_taxonomies",
    }.issubset(branch_df.columns)
    assert "representative_gene_id" in branch_df.columns
    assert gene_df["gene_id"].tolist() == ["Arabidopsis_thaliana_geneA", "Arabidopsis_thaliana_geneB"]
    assert {
        "recipient_phylum",
        "donor_phylum",
        "recipient_domain",
        "recipient_species",
        "donor_family",
        "donor_taxonomy",
    }.issubset(gene_df.columns)
    assert orthogroup_df.loc[0, "hgt_branch_count"] == 1
    assert {
        "recipient_phyla",
        "donor_phyla",
        "recipient_classes",
        "donor_families",
        "donor_taxonomies",
    }.issubset(orthogroup_df.columns)
    transfer_edges = pandas.read_csv(transfer_edges_tsv, sep="\t")
    assert transfer_edges.loc[0, "donor_node"] == "Escherichia_coli"
    assert transfer_edges.loc[0, "recipient_node"] == "Arabidopsis_thaliana"
    assert transfer_edges.loc[0, "hgt_event_count"] == 1
    assert transfer_edges.loc[0, "mapped_to_species_tree"] == 1


@pytest.mark.skipif(any(shutil.which(tool) is None for tool in ('R', 'Rscript', 'seqkit')),
                    reason="R and seqkit are required for HGT rendering validation")
@pytest.mark.parametrize("layout", ["raw", "zip"])
def test_hgt_parallel_family_plots_resume_without_rewriting_completed_results(tmp_path: Path, layout, monkeypatch):
    workspace = tmp_path / 'workspace'
    _write_workspace_fixture(workspace)
    family_root = workspace / 'output/orthogroup'
    for path in list(family_root.rglob('OG0001*')):
        if path.is_file():
            target = path.with_name(path.name.replace('OG0001', 'OG0002'))
            if path.suffix == '.gz':
                with gzip.open(path, 'rt') as handle:
                    _write_gzip_text(target, handle.read().replace('OG0001', 'OG0002'))
            else:
                target.write_text(path.read_text().replace('OG0001', 'OG0002'))
    with sqlite3.connect(family_root / 'gg_orthogroup.db') as connection:
        frame = pandas.read_sql_query('SELECT * FROM branch', connection)
        frame['orthogroup'] = 'OG0002'
        frame.to_sql('branch', connection, if_exists='append', index=False)
    if layout == 'zip':
        from workflow.support.gene_family_output_store import archive_completed_outputs, orthogroup_id_from_name
        archive_completed_outputs(family_root, 'orthogroup', {'OG0001', 'OG0002'}, orthogroup_id_from_name)
    stub = _install_stub_ggimage(tmp_path)
    fake_conda = _install_fake_conda(tmp_path)
    # Point panels intentionally jitter. Hold the RNG equal for the serial /
    # concurrent PDF comparison, without changing production renderer defaults.
    profile = tmp_path / 'comparison.Rprofile'
    profile.write_text('set.seed(1)\n')
    env = {key: value for key, value in os.environ.items() if not key.startswith(('CONDA', 'MAMBA'))}
    env.update(gg_workspace_dir=str(workspace), run_hgt_eval='1', run_hgt_plot='1', run_hgt_focus='0',
               hgt_use_taxonomy_db='0', GG_TASK_CPUS='2', GG_MEM_TOTAL_GB='32', GG_MEM_TOOL_GB='28',
               hgt_plot_workers='2', NSLOTS='2', MEM_PER_SLOT='16', R_PROFILE_USER=str(profile),
               GG_OBSERVABILITY='1',
               MPLCONFIGDIR=str(tmp_path / 'mpl'), R_LIBS_USER=str(stub),
               PATH=str(fake_conda) + os.pathsep + env['PATH'])
    root = workspace / 'output/hgt'
    if layout == 'zip':
        from workflow.support import scoped_summary_progress as progress
        selection = workspace / 'input/selected.txt'
        selection.write_text('OG0001\nOG0002\n')
        checkpoint = workspace / 'output/gene_summary/scoped_orthogroups' / hashlib.sha256(selection.read_bytes()).hexdigest()
        checkpoint.mkdir(parents=True)
        source = ':'.join(('root', 'a' * 64, 'b' * 64))
        monkeypatch.setenv('GG_SCOPED_SUMMARY_RUN_ID', 'a' * 32)
        progress.publish(checkpoint, 'database_ready', source, None, 0, start=True)
        root = checkpoint / 'hgt'
        env.update(hgt_output_dir=str(root), hgt_orthogroup_store_selection=str(selection),
                   hgt_summary_checkpoint_dir=str(checkpoint), hgt_summary_checkpoint_source=source,
                   GG_SCOPED_SUMMARY_RUN_ID='a' * 32)

    def run():
        return subprocess.run(['bash', str(HGT_CORE)], cwd=REPO_ROOT, env=env,
                              capture_output=True, text=True, timeout=180)
    first = run()
    assert first.returncode == 0, first.stderr
    assert 'families=2, workers=2' in first.stdout
    paths = [root / 'tree_plot' / f'{family}_hgt_tree_plot.pdf' for family in ['OG0001', 'OG0002']]
    paths += [root / 'tree_plot_input' / f'{family}_hgt_stat.branch.tsv' for family in ['OG0001', 'OG0002']]
    before = _hgt_snapshot(root, paths)
    for family in ['OG0001', 'OG0002']:
        frame = _hgt_table(root, f'tree_plot_input/{family}_hgt_stat.branch.tsv')
        assert set(frame['orthogroup']) == {family}
        manifest = json.loads(_hgt_read(root, f'artifact_provenance/{family}.hgt_tree_plot.json'))
        assert manifest['family_id'] == family
    if layout == 'zip':
        completed = progress.read_progress(checkpoint)
        assert (completed['phase'], completed['plots_done'], completed['plots_total']) == ('complete', 2, 2)
        assert set(completed['milestones_ns']) >= {'database_ready', 'tables_ready', 'rendering', 'complete'}
        token = progress.retained_context(checkpoint, source)
        monkeypatch.setenv('GG_SCOPED_SUMMARY_RUN_ID', 'b' * 32)
        progress.publish(checkpoint, 'database_ready', source, None, 0, start=True, retained=token)
        env.update(GG_SCOPED_SUMMARY_RUN_ID='b' * 32, hgt_retained_context=token)
        tables = sorted(root.glob('hgt_*.tsv'))
        assert len(tables) == 5
        saved_tables = [(table.read_bytes(), table.stat().st_mtime_ns) for table in tables]
    index = root / 'tmp/candidate-inputs.sqlite3'
    assert index.is_file()
    index.unlink()
    second = run()
    assert not index.exists(), 'A completed plot should not need the candidate index'
    assert second.returncode == 0, second.stderr
    assert 'Artifact provenance is current:' in second.stderr
    assert _hgt_snapshot(root, paths) == before
    assert not (root / 'tmp/materialized').exists()
    # A fresh serial export must be identical to the parallel export, apart
    # from the PDF producer's wall-clock metadata.
    if layout == 'zip':
        assert [(table.read_bytes(), table.stat().st_mtime_ns) for table in tables] == saved_tables
        assert progress.read_progress(checkpoint)['phase'] == 'complete'
        assert second.stdout.count('without extracting family inputs') == 2
        from workflow.support.directory_output_store import convert
        convert(root, kind='hgt', to='raw', directories=['tree_plot'])
        paths[0].write_bytes(b'damaged figure')
        env['artifact_stale_policy'] = 'rebuild'
        repaired = run()
        assert repaired.returncode == 0, repaired.stderr
        assert index.is_file()
        assert 'Reused HGT plot for OG0002 without extracting family inputs' in repaired.stdout
        assert _hgt_read(root, 'tree_plot/' + paths[0].name).startswith(b'%PDF')
        assert _hgt_snapshot(root, [paths[1]]) == {str(paths[1]): before[str(paths[1])]}
        assert [(table.read_bytes(), table.stat().st_mtime_ns) for table in tables] == saved_tables
        for key in ('hgt_summary_checkpoint_dir', 'hgt_retained_context', 'hgt_orthogroup_store_selection'):
            env.pop(key)
    serial_root = workspace / 'output/hgt_serial'
    env.update(hgt_output_dir=str(serial_root), hgt_plot_workers='1')
    serial = run()
    assert serial.returncode == 0, serial.stderr
    for family in ['OG0001', 'OG0002']:
        name = f'{family}_hgt_stat.branch.tsv'
        assert _hgt_read(serial_root, 'tree_plot_input/' + name) == _hgt_read(root, 'tree_plot_input/' + name)
        name = f'{family}_hgt_tree_plot.pdf'
        def canonical_pdf(payload):
            return re.sub(rb'/(CreationDate|ModDate)\s*\(D:[^)]*\)', rb'/\1(D:TIME)', payload)
        assert canonical_pdf(_hgt_read(serial_root, 'tree_plot/' + name)) == canonical_pdf(_hgt_read(root, 'tree_plot/' + name))


@pytest.mark.skipif(any(shutil.which(t) is None for t in ('seqkit', 'Rscript')), reason='native HGT runtime required')
def test_custom_direction_focused_scope_preserves_tables_and_skips_all_candidate_rendering(tmp_path):
    workspace = tmp_path/'workspace'
    _write_workspace_fixture(workspace)
    rules = tmp_path/'rules.json'
    rules.write_text(json.dumps(dict(schema_version=1, donor=dict(kind='tips', values=['Escherichia_coli']),
                                    recipient=dict(kind='tips', values=['Arabidopsis_thaliana']))))
    env = dict(os.environ, gg_workspace_dir=str(workspace), run_hgt_eval='1', run_hgt_plot='1',
               hgt_use_taxonomy_db='0', hgt_focus_direction_filter='custom', hgt_focus_direction_rules=str(rules),
               hgt_focus_require_shared_pfam='0', hgt_focus_require_length_ratio='0', hgt_plot_scope='focused',
               MPLCONFIGDIR=str(tmp_path/'mpl'), GG_OBSERVABILITY='1')
    result = subprocess.run(['bash',str(HGT_CORE)],cwd=REPO_ROOT,env=env,capture_output=True,text=True)
    assert result.returncode == 0, result.stderr
    output = workspace/'output/hgt'
    assert (output/'hgt_branch_candidates.tsv').is_file()
    assert _hgt_read(output, 'trait_focus/direction_event_audit.tsv')
    # Missing XML is retained as unresolved; it cannot become a passing transfer.
    selected = _hgt_table(output, 'trait_focus/direction_events.tsv')
    assert selected.empty
    assert _hgt_read(output, 'trait_focus/traits/test_trait/all_category1/plots/filtering_flow.pdf').startswith(b'%PDF')
    assert not (output/'plots/hgt_branch_overview.pdf').exists()
    assert not (output/'tmp/candidate-inputs.sqlite3').exists()
    assert not any(path.endswith('.pdf') for path in _hgt_members(output, 'tree_plot'))


@pytest.mark.skipif(any(shutil.which(t) is None for t in ('seqkit', 'Rscript')), reason='native HGT runtime required')
def test_focused_scope_fails_when_foreground_table_is_missing(tmp_path):
    workspace = tmp_path/'workspace'
    _write_workspace_fixture(workspace)
    (workspace/'input/species_trait/species_trait.tsv').unlink()
    result = subprocess.run(['bash', str(HGT_CORE)], cwd=REPO_ROOT,
                            env=dict(os.environ, gg_workspace_dir=str(workspace), run_hgt_eval='1',
                                     run_hgt_plot='0', hgt_plot_scope='focused', hgt_use_taxonomy_db='0'),
                            capture_output=True, text=True)
    assert result.returncode != 0
    assert 'Focused plot scope requires' in result.stderr
