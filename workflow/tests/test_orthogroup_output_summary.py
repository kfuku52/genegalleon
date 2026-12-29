from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace

import pandas
import pytest

from workflow.support.gene_family_output_store import archive_completed_outputs, family_context

SCRIPT_PATH = Path(__file__).resolve().parents[1] / "support" / "orthogroup_output_summary.py"


def load_module():
    spec = spec_from_file_location("orthogroup_output_summary", SCRIPT_PATH)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_alignment_stats(path: Path, no_of_taxa: int, *, reverse_columns=False):
    frame = pandas.DataFrame(
        [
            {
                "No_of_taxa": no_of_taxa,
                "Alignment_length": 10,
                "Total_matrix_cells": 20,
                "Undetermined_characters": 1,
                "Missing_percent": 5.0,
                "No_variable_sites": 3,
                "Parsimony_informative_sites": 2,
                "GC_content": 0.4,
            }
        ]
    )
    if reverse_columns:
        frame = frame.iloc[:, ::-1]
    frame.to_csv(path, sep="\t", index=False)


def test_extract_orthogroup_id_accepts_prefixed_filenames():
    mod = load_module()
    assert mod._extract_orthogroup_id("HOG0000010_cds.fa.gz") == "HOG0000010"
    assert mod._extract_orthogroup_id("OG0001234_alignment_stats.original.tsv") == "OG0001234"
    assert mod._extract_orthogroup_id("SP0000001.treefile") == "SP0000001"
    assert mod._extract_orthogroup_id("README.txt") is None


@pytest.mark.parametrize("ncpu", [1, 4])
def test_batched_statistics_match_individual_pandas_reads(tmp_path, ncpu):
    mod = load_module()
    columns = mod._alignment_stats_columns()
    expected = {}
    for i in range(280):
        family = f"OG{i:07d}"
        path = tmp_path / f"{family}_stats.tsv"
        row = [str(i + 1), "21", "42", "2", "0.09999999999999996", "6", "4", "0.4"]
        if i > 260:
            row[-1] = ["", "NA", "nan", "1e-4", '"0.5"', "NaN"][i % 6]
        order = list(range(8)) if i % 2 else list(reversed(range(8)))
        header = "\t".join(["Name", *(columns[j] for j in order)])
        record = "\t".join([family, *(row[j] for j in order)])
        if i == 279:
            record += "\nsecond\t100\t101\t102\t103\t104\t105\t106\t107"
        path.write_bytes(f"{header}\r\n{record}\r\n".encode())
        expected[family] = pandas.read_csv(path, sep="\t", usecols=columns, nrows=1,
                                           low_memory=False)[columns].iloc[0].to_list()
    frame = pandas.DataFrame({"Total": 1}, index=list(expected))
    result = mod.get_alignment_stats(frame, str(tmp_path), "original", ncpu)
    reference = pandas.DataFrame.from_dict(expected, orient="index", columns=[f"{c}_original" for c in columns])
    assert result[reference.columns].to_csv(sep="\t") == reference.to_csv(sep="\t")


def test_batched_statistics_still_reject_missing_columns(tmp_path):
    mod = load_module()
    (tmp_path / "OG1_stats.tsv").write_text("No_of_taxa\tGC_content\n2\t0.4\n")
    with pytest.raises(ValueError, match="Usecols"):
        mod.get_alignment_stats(pandas.DataFrame({"Total": [1]}, index=["OG1"]), str(tmp_path), "original", 1)


def test_extract_orthogroup_id_requires_boundary_after_numeric_id():
    mod = load_module()
    assert mod._extract_orthogroup_id("OG1abc.tsv") is None
    assert mod._extract_orthogroup_id("HOG0000010extra.tsv") is None
    assert mod._extract_orthogroup_id("SP1-extra.tsv") == "SP1"


def test_get_alignment_stats_uses_index_ids_without_creating_extra_rows(tmp_path):
    mod = load_module()
    df = pandas.DataFrame({"Total": [1, 2]}, index=["HOG0000010", "HOG0000011"])
    alignment_stats_dir = tmp_path / "alignment_stats_original"
    alignment_stats_dir.mkdir()
    _write_alignment_stats(alignment_stats_dir / "HOG0000010_alignment_stats.original.tsv", 7)
    _write_alignment_stats(alignment_stats_dir / "HOG9999999_alignment_stats.original.tsv", 9)

    out = mod.get_alignment_stats(df.copy(), str(alignment_stats_dir), "original", ncpu=1)

    assert set(out.index.tolist()) == {"HOG0000010", "HOG0000011"}
    assert out.loc["HOG0000010", "No_of_taxa_original"] == 7
    assert pandas.isna(out.loc["HOG0000011", "No_of_taxa_original"])


def test_run_handles_subdir_files_with_suffixes(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_og.mkdir()
    (dir_og / "cds_fasta").mkdir()
    (dir_og / "cds_fasta" / "HOG0000010_cds.fa.gz").write_text("", encoding="utf-8")
    (dir_og / "cds_fasta" / "HOG9999999_cds.fa.gz").write_text("", encoding="utf-8")
    (dir_og / "parameters").mkdir()
    (dir_og / "parameters" / "species_tree.nwk").write_text("(A,B);\n", encoding="utf-8")

    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [
            {"Orthogroup": "HOG0000010", "Total": 1},
            {"Orthogroup": "HOG0000011", "Total": 1},
        ]
    ).to_csv(genecount, sep="\t", index=False)

    out_tsv = tmp_path / "orthogroup_summary.tsv"
    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    out = pandas.read_csv(out_tsv, sep="\t", index_col=0)
    assert "GG_ARRAY_TASK_ID" in out.columns
    assert out.loc["HOG0000010", "cds_fasta"] == 1
    assert out.loc["HOG0000011", "cds_fasta"] == 0
    assert "parameters" not in out.columns


def test_run_keeps_augmented_genecount_outside_orthofinder_by_default(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_og.mkdir()
    orthofinder_dir = tmp_path / "orthofinder"
    orthofinder_dir.mkdir()
    genecount = orthofinder_dir / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [{"Orthogroup": "HOG0000010", "Total": 1}]
    ).to_csv(genecount, sep="\t", index=False)
    historical_output = orthofinder_dir / "Orthogroups.GeneCount.selected.alignment_stats.tsv"
    historical_output.write_text("do-not-rewrite\n", encoding="utf-8")
    out_tsv = tmp_path / "orthogroup_summary.tsv"
    updated_output = tmp_path / "orthogroup_summary.genecount.alignment_stats.tsv"

    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    assert historical_output.read_text(encoding="utf-8") == "do-not-rewrite\n"
    assert updated_output.is_file()


def test_run_realigns_existing_alignment_stats_table_to_original_index(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_og.mkdir()

    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [
            {"Orthogroup": "HOG0000010", "Total": 1},
            {"Orthogroup": "HOG0000011", "Total": 1},
        ]
    ).to_csv(genecount, sep="\t", index=False)

    existing = tmp_path / "Orthogroups.GeneCount.selected.alignment_stats.tsv"
    pandas.DataFrame(
        [
            {"Orthogroup": "HOG0000010", "Total": 1, "No_of_taxa_original": 7},
            {"Orthogroup": "HOG0000011", "Total": 1, "No_of_taxa_original": 8},
            {"Orthogroup": "HOG9999999_cds", "Total": 1, "No_of_taxa_original": 9},
        ]
    ).to_csv(existing, sep="\t", index=False)

    statistics = dir_og / "alignment_stats_original" / "HOG0000010_alignment_stats.original.tsv"
    statistics.parent.mkdir()
    _write_alignment_stats(statistics, 12)

    out_tsv = tmp_path / "orthogroup_summary.tsv"
    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            updated_genecount_out=str(existing),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    out = pandas.read_csv(out_tsv, sep="\t", index_col=0)
    assert set(out.index.tolist()) == {"HOG0000010", "HOG0000011"}
    assert out.loc["HOG0000010", "No_of_taxa_original"] == 12
    assert pandas.isna(out.loc["HOG0000011", "No_of_taxa_original"])


def test_run_ignores_hidden_dirs_and_hidden_files(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_og.mkdir()
    (dir_og / "cds_fasta").mkdir()
    (dir_og / ".hidden_stage").mkdir()
    (dir_og / "cds_fasta" / "HOG0000010_cds.fa.gz").write_text("", encoding="utf-8")
    (dir_og / "cds_fasta" / ".DS_Store").write_text("", encoding="utf-8")
    (dir_og / ".hidden_stage" / "HOG0000010.tmp").write_text("", encoding="utf-8")

    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [
            {"Orthogroup": "HOG0000010", "Total": 1},
            {"Orthogroup": "HOG0000011", "Total": 1},
        ]
    ).to_csv(genecount, sep="\t", index=False)

    out_tsv = tmp_path / "orthogroup_summary.tsv"
    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    out = pandas.read_csv(out_tsv, sep="\t", index_col=0)
    assert "cds_fasta" in out.columns
    assert ".hidden_stage" not in out.columns
    assert out.loc["HOG0000010", "cds_fasta"] == 1


def test_get_alignment_stats_ignores_non_file_entries_in_alignment_stats_dir(tmp_path):
    mod = load_module()
    df = pandas.DataFrame({"Total": [1]}, index=["HOG0000010"])
    alignment_stats_dir = tmp_path / "alignment_stats_original"
    alignment_stats_dir.mkdir()
    _write_alignment_stats(alignment_stats_dir / "HOG0000010_alignment_stats.original.tsv", 7)
    (alignment_stats_dir / "HOG0000011_placeholder").mkdir()

    out = mod.get_alignment_stats(df.copy(), str(alignment_stats_dir), "original", ncpu=1)
    assert out.loc["HOG0000010", "No_of_taxa_original"] == 7


def test_run_reads_orthogroup_artifacts_from_zip_shards(tmp_path, monkeypatch):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    family_id = "HOG0000010"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [{"Orthogroup": family_id, "Total": 1}]
    ).to_csv(genecount, sep="\t", index=False)
    for subdir, suffix in (
        ("stat_branch", "_stat.branch.tsv"),
        ("stat_tree", "_stat.tree.tsv"),
        ("tree_plot", "_tree_plot.pdf"),
        ("cds_fasta", "_cds.fa.gz"),
    ):
        path = dir_og / subdir / f"{family_id}{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"{subdir}\n", encoding="utf-8")
    alignment_stats_path = dir_og / "alignment_stats_original" / f"{family_id}_alignment_stats.original.tsv"
    alignment_stats_path.parent.mkdir(parents=True)
    _write_alignment_stats(alignment_stats_path, 13, reverse_columns=True)
    family_ids, family_from_name = family_context("orthogroup", genecount=genecount)
    archive_completed_outputs(dir_og, "orthogroup", family_ids, family_from_name)
    store = mod.GeneFamilyOutputStore(dir_og)

    def open_store(root):
        assert Path(root) == dir_og
        return store

    monkeypatch.setattr(mod, "GeneFamilyOutputStore", open_store)

    out_tsv = tmp_path / "orthogroup_summary.tsv"
    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    out = pandas.read_csv(out_tsv, sep="\t", index_col=0)
    assert out.loc[family_id, "cds_fasta"] == 1
    assert out.loc[family_id, "tree_plot"] == 1
    assert out.loc[family_id, "No_of_taxa_original"] == 13
    assert out.loc[family_id, "GC_content_original"] == 0.4
    assert set(store._subdir_archived) == {"alignment_stats_original"}


def test_run_reads_current_statistics_with_legacy_other_members_from_zip(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    family_id = "HOG0000010"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    pandas.DataFrame(
        [{"Orthogroup": family_id, "Total": 1}]
    ).to_csv(genecount, sep="\t", index=False)
    for subdir, suffix in (
        ("stat.branch", ".stat.branch.tsv"),
        ("stat.tree", ".stat.tree.tsv"),
        ("tree_plot", ".tree_plot.pdf"),
    ):
        path = dir_og / subdir / f"{family_id}{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"{subdir}\n", encoding="utf-8")
    alignment_stats_path = dir_og / "alignment_stats_original" / f"{family_id}_alignment_stats.original.tsv"
    alignment_stats_path.parent.mkdir(parents=True)
    _write_alignment_stats(alignment_stats_path, 17)
    family_ids, family_from_name = family_context(
        "orthogroup",
        genecount=genecount,
    )
    archive_completed_outputs(dir_og, "orthogroup", family_ids, family_from_name)
    out_tsv = tmp_path / "orthogroup_summary.tsv"

    mod.run(
        SimpleNamespace(
            dir_og=str(dir_og),
            genecount=str(genecount),
            out=str(out_tsv),
            ncpu=1,
        )
    )

    out = pandas.read_csv(out_tsv, sep="\t", index_col=0)
    assert out.loc[family_id, "No_of_taxa_original"] == 17
    assert out.loc[family_id, "stat_branch"] == 1
