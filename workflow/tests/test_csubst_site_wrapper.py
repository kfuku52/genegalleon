import gzip
import json
import os
import sqlite3
import subprocess
import sys
import zipfile
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import unquote

import pandas
import pytest

SCRIPT_PATH = Path(__file__).resolve().parents[1] / "support" / "csubst_site_wrapper.py"


def load_module():
    spec = spec_from_file_location("csubst_site_wrapper", SCRIPT_PATH)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_filter_max_per_og_keeps_top_scores_and_breaks_ties_by_branch_id(tmp_path, monkeypatch):
    mod = load_module()
    rows = pandas.DataFrame({
        "orthogroup": ["A", "B", "A", "C", "A", "A", "B"],
        "OCNany2spe": [12, 7, 21, 16, 25, 21, 20],
        "branch_id_1": [1, 1, 2, 1, 2, 2, 1],
        "branch_id_2": [3, 5, 9, 4, 5, 4, 4],
    }, index=[90, 60, 10, 30, 50, 20, 80])
    args = SimpleNamespace(max_per_og=0, max_per_K=2)
    pandas.testing.assert_frame_equal(mod.filter_max_per_og(rows, 2, args), rows)
    args.max_per_og = 2
    selected = mod.filter_max_per_og(rows, 2, args)
    assert selected["OCNany2spe"].tolist() == [25, 21, 20, 7, 16]
    assert selected.loc[selected["orthogroup"] == "A", "branch_id_2"].tolist() == [5, 4]
    pandas.testing.assert_frame_equal(mod.filter_max_per_og(rows.iloc[::-1], 2, args), selected)

    monkeypatch.setattr(mod, "args", args, raising=False)
    monkeypatch.setattr(mod, "dir_out", tmp_path, raising=False)
    monkeypatch.setattr(mod, "out_name", "summary", raising=False)
    representatives = mod.filter_max_per_K_1st(selected, 2, "trait")
    final = mod.filter_max_per_K_2nd(representatives, 2, "trait")
    assert list(zip(final["orthogroup"], final["OCNany2spe"], strict=True)) == [("A", 25), ("B", 20)]


def test_cli_reuses_only_the_matching_ranked_archive(tmp_path):
    og = tmp_path / "output/orthogroup"
    og.mkdir(parents=True)
    with sqlite3.connect(og / "gg_orthogroup.db") as db:
        db.execute("CREATE TABLE cb2 (orthogroup, OCNany2spe, ECNany2spe, OCSany2spe, ECSany2spe, "
                   "omegaCany2spe, OCNCoD, is_fg_T)")
        db.execute("INSERT INTO cb2 VALUES ('A', 0, 1, 1, 1, 0, 0, 'Y')")
    annotation = tmp_path / "output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.annotated.tsv"
    annotation.parent.mkdir(parents=True)
    annotation.write_text("Orthogroup\nA\n")
    trait = tmp_path / "input/species_trait/species_trait.tsv"
    trait.parent.mkdir(parents=True)
    trait.write_text("species\tT\nA_one\t1\nB_two\t0\n")
    command = [sys.executable, str(SCRIPT_PATH), "--workspace-dir", str(tmp_path), "--arity_range", "2-2",
               "--trait", "T"]
    for per_og, per_k, reused in [(0, 10, False), (1, 10, False), (2, 10, False), (2, 20, False), (2, 10, True)]:
        result = subprocess.run(command + ["--max_per_og", str(per_og), "--max_per_K", str(per_k)],
                                cwd=tmp_path, capture_output=True, text=True, check=True)
        assert ("Completed output ZIP already exists" in result.stdout) == reused
    archives = list((tmp_path / "output/csubst_site").glob("*.zip"))
    assert len(archives) == 4
    mod = load_module()
    assert all(mod.csubst_site_archive_is_complete(path, check_crc=True) for path in archives)


def test_plot_scatter_marks_the_selected_threshold_on_both_margins(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    saved = []

    def capture(figure, path, *, format):
        top, _, _, right = figure.axes
        saved.append((Path(path).suffix, format, list(top.lines[0].get_xdata()), list(right.lines[0].get_ydata())))

    monkeypatch.setattr(Figure, "savefig", capture)
    load_module().plot_scatter(pandas.DataFrame({"x": [2, 4], "y": [4, 8]}), "x", "y",
                               tmp_path / "scatter", polygon_xmin=2, polygon_ymin=4)
    assert saved == [(f".{ext}", ext, [2, 2], [4, 4]) for ext in ("svg", "pdf")]


def test_create_csubst_site_archive_marks_and_verifies_completed_zip(tmp_path, monkeypatch):
    mod = load_module()
    output = tmp_path / "csubst_site_trait_K2"
    output.mkdir()
    (output / "summary.pdf").write_bytes(b"pdf")

    checks = []
    testzip = zipfile.ZipFile.testzip

    def record_crc_check(archive):
        checks.append(archive.filename)
        return testzip(archive)

    monkeypatch.setattr(zipfile.ZipFile, "testzip", record_crc_check)
    archive_path = mod.create_csubst_site_archive(output)
    assert len(checks) == 1

    assert archive_path == Path(f"{output}.zip")
    assert mod.csubst_site_archive_is_complete(archive_path)
    assert len(checks) == 1
    with zipfile.ZipFile(archive_path) as archive:
        assert archive.comment == mod.CSUBST_SITE_ARCHIVE_COMMENT
        assert archive.read("summary.pdf") == b"pdf"
    assert not list(tmp_path.glob(".csubst_site_trait_K2.partial.*"))


def test_csubst_archive_rejects_a_symlinked_directory(tmp_path):
    source = tmp_path / "results"
    source.mkdir()
    (source / "summary.pdf").write_bytes(b"pdf")
    alias = tmp_path / "alias"
    alias.symlink_to(source, target_is_directory=True)
    with pytest.raises(RuntimeError, match="archive source"):
        load_module().create_csubst_site_archive(alias)
    assert not list(tmp_path.glob("*.zip"))


def test_unmarked_zip_is_not_treated_as_completed_csubst_site_output(tmp_path):
    mod = load_module()
    archive_path = tmp_path / "legacy.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("partial.txt", "partial\n")

    assert not mod.csubst_site_archive_is_complete(archive_path)


def test_duplicate_member_is_not_treated_as_completed_csubst_site_output(tmp_path):
    mod = load_module()
    archive_path = tmp_path / "result.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.comment = mod.CSUBST_SITE_ARCHIVE_COMMENT
        archive.writestr("summary.pdf", b"first")
        with pytest.warns(UserWarning, match="Duplicate name"):
            archive.writestr("summary.pdf", b"second")

    assert not mod.csubst_site_archive_is_complete(archive_path)


def test_interrupted_csubst_site_archive_creation_leaves_no_final_zip(
    tmp_path,
    monkeypatch,
):
    mod = load_module()
    output = tmp_path / "csubst_site_trait_K2"
    output.mkdir()
    (output / "summary.pdf").write_bytes(b"pdf")

    def interrupt_archive(base_name, archive_format, root_dir):
        Path(f"{base_name}.zip").write_bytes(b"partial")
        raise OSError("injected archive failure")

    monkeypatch.setattr(mod.shutil, "make_archive", interrupt_archive)

    with pytest.raises(OSError, match="injected archive failure"):
        mod.create_csubst_site_archive(output)

    assert not Path(f"{output}.zip").exists()
    assert not list(tmp_path.glob(".csubst_site_trait_K2.partial.*"))


def test_unverified_csubst_site_archive_is_quarantined_until_rebuild_succeeds(
    tmp_path,
):
    mod = load_module()
    archive_path = tmp_path / "result[1].zip"
    archive_path.write_bytes(b"partial")
    other = tmp_path / ".result1.zip.unverified.123"
    other.write_bytes(b"other trait")

    quarantined = mod.quarantine_unverified_csubst_site_archive(archive_path)

    assert quarantined is not None
    assert quarantined.read_bytes() == b"partial"
    assert not archive_path.exists()
    mod.cleanup_quarantined_csubst_site_archives(archive_path)
    assert not quarantined.exists()
    assert other.read_bytes() == b"other trait"


def test_generate_trait_colors_marks_every_nonbackground_lineage_id(monkeypatch, tmp_path):
    mod = load_module()
    monkeypatch.chdir(tmp_path)
    df_trait = pandas.DataFrame(
        {
            "species": ["sp0", "sp1", "sp2", "sp16", "sp_missing"],
            "trait": [0, 1, 2, 16, None],
        }
    )

    mod.generate_trait_colors(df_trait=df_trait, trait_names=["trait"])

    colors = pandas.read_csv(tmp_path / "trait_trait.color.tsv", sep="\t")
    assert colors["color"].tolist() == ["black", "firebrick", "firebrick", "firebrick", "black"]


@pytest.mark.parametrize(
    ("directory_exists", "members", "expected"),
    [
        (False, (), None),
        (True, (("README.txt", "x"), ("csubst_site.tsv", "x")), None),
        (True, (("csubst.2XYZ.fa", ">x\nAA\n"),), "2XYZ"),
        (
            True,
            ((".csubst.ZZZZ.fa", ">x\nAA\n"), ("csubst.BBBB.fa", ">x\nAA\n"), ("csubst.AAAA.fa", ">x\nAA\n")),
            "AAAA",
        ),
    ],
)
def test_extract_pdb_id_handles_missing_and_deterministic_inputs(
    tmp_path, directory_exists, members, expected
):
    extract_pdb_id = load_module().extract_pdb_id
    directory = tmp_path / "csubst"
    if directory_exists:
        directory.mkdir()
        for name, contents in members:
            (directory / name).write_text(contents, encoding="utf-8")
    assert extract_pdb_id(str(directory)) == expected


def test_resolve_site_output_dir_uses_current_csubst_namespace(tmp_path):
    mod = load_module()
    expected = (
        tmp_path
        / "OG0009394_2_66_70_79_99_116"
        / "csubst_sites"
        / "csubst.branch_id2,66,70,79,99,116"
    )

    out = mod.resolve_site_output_dir(
        str(tmp_path / "OG0009394_2_66_70_79_99_116"),
        "2,66,70,79,99,116",
    )

    assert out == str(expected)


@pytest.mark.parametrize("with_manifest", [True, False, "relocated"])
def test_resolve_site_artifacts_uses_manifest_or_current_names(tmp_path, with_manifest):
    mod = load_module()
    site_dir = tmp_path / "OG1_1_2" / "csubst_sites" / "csubst.branch_id1,2"
    site_dir.mkdir(parents=True)
    site_tsv = site_dir / "csubst.2XYZ.tsv"
    site_pdf = site_dir / "csubst.2XYZ.pdf"
    pymol_pdf = site_dir / "csubst.2XYZ.pymol.pdf"
    site_tsv.write_text("codon_site_alignment\tOCNany2spe\n1\t1\n", encoding="utf-8")
    site_pdf.write_text("pdf", encoding="utf-8")
    pymol_pdf.write_text("pdf", encoding="utf-8")
    (site_dir / "csubst.2XYZ.fa").write_text(">x\nAA\n", encoding="utf-8")
    if with_manifest:
        pandas.DataFrame(
            [
                {"output_kind": "site_table_tsv", "output_path": str(site_tsv), "file_exists": "Y"},
                {"output_kind": "site_summary_pdf", "output_path": str(site_pdf), "file_exists": "Y"},
                {"output_kind": "pymol_summary_pdf", "output_path": str(pymol_pdf), "file_exists": "Y"},
            ]
        ).to_csv(site_dir / "csubst.outputs.tsv", sep="\t", index=False)
        if with_manifest == "relocated":
            manifest = pandas.read_csv(site_dir / "csubst.outputs.tsv", sep="\t")
            manifest["output_file"] = manifest["output_path"].map(lambda path: Path(path).name)
            manifest["output_path"] = manifest["output_file"].map(lambda name: "/removed/staging/" + name)
            manifest.to_csv(site_dir / "csubst.outputs.tsv", sep="\t", index=False)

    artifacts = mod.resolve_site_artifacts(str(tmp_path / "OG1_1_2"), "1,2")

    assert artifacts["site_dir"] == str(site_dir)
    assert artifacts["site_table_tsv"] == str(site_tsv)
    assert artifacts["site_summary_pdf"] == str(site_pdf)
    assert artifacts["pymol_summary_pdf"] == str(pymol_pdf)
    assert artifacts["pdb_id"] == "2XYZ"


def test_resolve_site_artifacts_rejects_wrong_manifest_branches(tmp_path):
    mod = load_module()
    branches = ",".join(map(str, range(100, 181)))
    site_dir = Path(mod.resolve_site_output_dir(str(tmp_path), branches))
    site_dir.mkdir(parents=True)
    (site_dir / "csubst.outputs.tsv").write_text(
        "output_kind\tbranch_ids\noutput_manifest\t1,2\n", encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Branch IDs.*do not match"):
        mod.resolve_site_artifacts(str(tmp_path), branches)


def test_get_cb_required_columns_keeps_needed_columns_only():
    mod = load_module()
    cols = [
        "orthogroup",
        "OCNany2spe",
        "ECNany2spe",
        "OCSany2spe",
        "ECSany2spe",
        "omegaCany2spe",
        "omegaCany2any",
        "omegaCdif2spe",
        "OCNCoD",
        "branch_id_1",
        "branch_id_2",
        "is_fg_traitA",
        "branch_num_fg_stem_traitA",
        "unused_col",
    ]

    out = mod.get_cb_required_columns(cols, ["traitA"])

    assert out == [
        "orthogroup",
        "OCNany2spe",
        "ECNany2spe",
        "OCSany2spe",
        "ECSany2spe",
        "omegaCany2spe",
        "omegaCany2any",
        "omegaCdif2spe",
        "OCNCoD",
        "branch_id_1",
        "branch_id_2",
        "is_fg_traitA",
        "branch_num_fg_stem_traitA",
    ]


def test_get_annotation_text_includes_observed_branch_statistics():
    mod = load_module()

    text = mod.get_annotation_text(
        og="OG0001",
        arity=2,
        branch_id_str="1,2",
        trait="traitA",
        min_OCNany2spe=1.8,
        min_omegaCany2spe=3.0,
        min_OCNCoD=0.0,
        besthit_values=["a", "b", "c", "d", "e"],
        observed_values={
            "OCNany2spe": 2.4,
            "ECNany2spe": 0.8,
            "OCSany2spe": 1.0,
            "ECSany2spe": 0.5,
            "omegaCany2spe": 5.6,
            "omegaCany2any": 4.7,
            "omegaCdif2spe": 2.3,
            "OCNCoD": 1.2,
        },
    )

    assert "Threshold\n\nOCNany2spe: 1.8" in text
    assert "omegaCany2spe: 3.0" in text
    assert "OCNCoD: 0.0" in text
    assert "Observed\n\nOCNany2spe: 2.4" in text
    assert "ECNany2spe: 0.8" in text
    assert "OCSany2spe: 1.0" in text
    assert "ECSany2spe: 0.5" in text
    assert "omegaCany2spe: 5.6" in text
    assert "omegaCany2any: 4.7" in text
    assert "omegaCdif2spe: 2.3" in text
    assert "OCNCoD: 1.2" in text


def test_append_csubst_sites_command_quotes_command_in_annotation_text():
    mod = load_module()

    text = mod.append_csubst_sites_command(
        "Annotation body",
        ["csubst", "sites", "--branch_id", "1,2", "--alignment_file", "dir with spaces/csubst.fasta"],
    )

    assert "Annotation body" in text
    assert "CSUBST sites command" in text
    assert "csubst sites --branch_id 1,2 --alignment_file 'dir with spaces/csubst.fasta'" in text


def test_skip_lower_order_filters_subset_rows_per_orthogroup():
    mod = load_module()
    cb_passed = pandas.DataFrame(
        [
            {"orthogroup": "OG1", "branch_id_1": 1, "branch_id_2": 2},
            {"orthogroup": "OG1", "branch_id_1": 2, "branch_id_2": 3},
            {"orthogroup": "OG2", "branch_id_1": 5, "branch_id_2": 6},
        ]
    )
    already = {
        "traitA": {
            "OG1": [frozenset([1, 2, 9])],
            "OG2": [frozenset([7, 8])],
        }
    }

    out, updated = mod.skip_lower_order(cb_passed, 2, "traitA", already)

    assert out["orthogroup"].tolist() == ["OG1", "OG2"]
    assert out.loc[0, ["branch_id_1", "branch_id_2"]].tolist() == [2, 3]
    assert out.loc[1, ["branch_id_1", "branch_id_2"]].tolist() == [5, 6]
    assert frozenset([2, 3]) in updated["traitA"]["OG1"]
    assert frozenset([5, 6]) in updated["traitA"]["OG2"]


def test_skip_lower_order_preserves_history_for_interleaved_families_and_traits():
    mod = load_module()
    prior = [frozenset({i, i + 1, i + 2}) for i in range(20, 65, 3)]
    history = {"T": {"A": [*prior, frozenset({1, 2, 3})], "B": prior.copy()},
               "other": {"B": [frozenset({6, 7})]}}
    rows = pandas.DataFrame(
        [("A", 2, 3), ("B", 6, 7), ("A", 3, 4), ("A", 4, 3),
         ("B", 7, 6), ("A", 4, 3), ("B", 6, 6)],
        columns=["orthogroup", "branch_id_1", "branch_id_2"], index=[15, 18, 21, 22, 24, 27, 30],
    )

    result, updated = mod.skip_lower_order(rows, 2, "T", history)

    pandas.testing.assert_frame_equal(result, rows.iloc[[1, 2]].reset_index(drop=True))
    assert updated == {
        "T": {"A": [*prior, frozenset({1, 2, 3}), frozenset({3, 4})], "B": [*prior, frozenset({6, 7})]},
        "other": {"B": [frozenset({6, 7})]},
    }


@pytest.mark.parametrize("id_column", ["Orthogroup", "orthogroup"])
def test_load_annotation_besthits_reads_besthit_columns_only(tmp_path, id_column):
    mod = load_module()
    annot_dir = tmp_path / "Orthogroups_filtered"
    annot_dir.mkdir(parents=True)
    infile = annot_dir / "Orthogroups.GeneCount.annotated.tsv"
    infile.write_text(
        f"Total\tbesthit_0.5\t{id_column}\tbesthit_0.95\n"
        "4\thitA\tOG1\thitB\n",
        encoding="utf-8",
    )

    out = mod.load_annotation_besthits(str(tmp_path))

    assert out.columns.tolist() == ["orthogroup", "besthit_0.5", "besthit_0.95"]
    assert out.iloc[0].tolist() == ["OG1", "hitA", "hitB"]


def test_load_annotation_besthits_requires_filtered_directory(tmp_path):
    mod = load_module()
    legacy_dir = tmp_path / "Orthogroups"
    legacy_dir.mkdir(parents=True)
    (legacy_dir / "Orthogroups.GeneCount.annotated.tsv").write_text(
        "Orthogroup\tTotal\tbesthit_0.5\n"
        "OG1\t4\tlegacy_hit\n",
        encoding="utf-8",
    )

    with pytest.raises(FileNotFoundError) as excinfo:
        mod.load_annotation_besthits(str(tmp_path))

    expected = tmp_path / "Orthogroups_filtered" / "Orthogroups.GeneCount.annotated.tsv"
    assert Path(excinfo.value.filename) == expected


def test_gene_evolution_artifact_paths_use_current_underscore_names(tmp_path):
    mod = load_module()

    dir_og = tmp_path / "orthogroup"
    dir_out_og = tmp_path / "csubst_site" / "OG0001_1_2"

    assert mod.get_iqtree_anc_zip_path(str(dir_og), "OG0001") == str(
        dir_og / "iqtree_anc" / "OG0001_iqtree.anc.zip"
    )
    assert mod.get_iqtree_anc_dir(str(dir_out_og), "OG0001") == str(
        dir_out_og / "OG0001.iqtree.anc"
    )
    assert mod.get_stat_branch_path(str(dir_og), "OG0001") == str(
        dir_og / "stat_branch" / "OG0001_stat.branch.tsv"
    )
    assert mod.get_rpsblast_path(str(dir_og), "OG0001") == str(
        dir_og / "rpsblast" / "OG0001_rpsblast.tsv"
    )


@pytest.mark.parametrize(
    ("resolver_name", "candidates", "payload"),
    [
        (
            "get_alignment_for_tree_plot",
            ["clipkit/OG0001_cds.clipkit"],
            ">gene1\nATG\n",
        ),
        (
            "get_untrimmed_alignment_for_tree_plot",
            ["mafft/OG0001_cds.aln", "orthogroup_extraction_fasta/OG0001_orthogroup_extraction", "cds_fasta/OG0001_cds"],
            ">gene1\nATG---AAA\n",
        ),
    ],
)
def test_alignment_for_tree_plot_resolves_current_and_missing_names(
    tmp_path, resolver_name, candidates, payload
):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_out_og = tmp_path / "csubst_site" / "OG0001_1_2"
    dir_og.mkdir(parents=True)
    dir_out_og.mkdir(parents=True)
    resolve = getattr(mod, resolver_name)
    if resolver_name == "get_alignment_for_tree_plot":
        with pytest.raises(FileNotFoundError):
            resolve(str(dir_og), "OG0001", str(dir_out_og))
    else:
        assert resolve(str(dir_og), "OG0001", str(dir_out_og)) is None

    # Add candidates in reverse priority, leaving the lower-priority ones in place.
    for stem in reversed(candidates):
        for suffix in (".fa", ".fasta", ".fa.gz"):
            source = dir_og / (stem + suffix)
            source.parent.mkdir(parents=True, exist_ok=True)
            data = gzip.compress(payload.encode()) if suffix == ".fa.gz" else payload.encode()
            source.write_bytes(data)
            out = resolve(str(dir_og), "OG0001", dir_out_og=str(dir_out_og))
            assert out == str(source)
            assert source.read_bytes() == data
            with mod.open_text_maybe_gzip(out) as handle:
                assert handle.read() == payload
            assert not list(dir_out_og.iterdir())


@pytest.mark.parametrize("trimmed", [True, False])
@pytest.mark.parametrize("damage,error", [
    ("plain", gzip.BadGzipFile), ("truncated", EOFError), ("crc", gzip.BadGzipFile),
    ("encoding", UnicodeDecodeError), ("empty", ValueError),
])
def test_plot_alignment_rejects_invalid_gzip_even_with_stale_copy(tmp_path, trimmed, damage, error):
    mod = load_module()
    resolve = mod.get_alignment_for_tree_plot if trimmed else mod.get_untrimmed_alignment_for_tree_plot
    source = tmp_path / ("clipkit/OG_cds.clipkit.fa.gz" if trimmed else "mafft/OG_cds.aln.fa.gz")
    source.parent.mkdir()
    payload = b">gene\n" + b"ATG" * 400000 + b"\n"
    compressed = gzip.compress(payload)
    data = {
        "plain": payload,
        "truncated": compressed[:-3],
        "crc": compressed[:-8] + bytes([compressed[-8] ^ 1]) + compressed[-7:],
        "encoding": gzip.compress(payload + b"\xff"),
        "empty": gzip.compress(b""),
    }[damage]
    source.write_bytes(data)
    stale = tmp_path / ("OG_cds.clipkit.plot.fasta" if trimmed else "OG_cds.untrimmed.plot.fasta")
    stale.write_text("unrelated")
    with pytest.raises(error):
        resolve(str(tmp_path), "OG", str(tmp_path))
    assert source.read_bytes() == data
    assert stale.read_text() == "unrelated"


def test_build_alignment_panel_arg_includes_untrimmed_when_available():
    mod = load_module()

    assert mod.build_alignment_panel_arg("trim.fa", "untrim.fa") == "--panel11=alignment,trim.fa,untrim.fa"
    assert mod.build_alignment_panel_arg("trim.fa", None) == "--panel11=alignment,trim.fa"
    assert mod.build_alignment_panel_arg("literal%2C.fa") == "--panel11=alignment,literal%2C.fa"


@pytest.mark.parametrize("paired", [False, True])
def test_tree_plot_paths_with_commas_are_distinct_panel_fields(paired):
    mod = load_module()
    root = "/data/family,1 %2C"
    domain = root + "/rpsblast/OG_rpsblast.tsv"
    trimmed = root + "/clipkit/OG_cds.clipkit.fa.gz"
    untrimmed = root + "/mafft/OG_cds.aln.fa.gz" if paired else None
    panels = mod.build_tree_plot_panel_args(domain, "csubst.fasta", "5", trimmed, untrimmed)
    for index, name, paths in (
        (9, "domain", [domain]),
        (11, "alignment", [trimmed, untrimmed] if paired else [trimmed]),
    ):
        panel = next(arg for arg in panels if arg.startswith(f"--panel{index}="))
        kind, *fields = panel.split("=", 1)[1].split(",")
        assert kind == name + "_urlencoded"
        assert [unquote(field) for field in fields] == paths


def test_recode_codon_alignment_preserves_unknown_states_and_record_boundaries():
    mod = load_module()
    symbols = {"M": "met", "F": "", "-": "?"}

    def records():
        yield "first description", "auguuuNNN---taatga"
        symbols["M"] = "changed"
        yield "second", "ATG"

    assert mod.recode_codon_alignment_records(records(), symbols) == [
        ("first description", "met????"), ("second", "changed")]
    assert mod.recode_codon_alignment_records([("empty", "")], None) == [("empty", "")]
    with pytest.raises(ValueError, match="not a multiple of 3: invalid"):
        mod.recode_codon_alignment_records([("invalid", "AA")], None)


def test_recode_codon_alignment_keeps_custom_mapping_lookup_order():
    mod = load_module()

    class Mapping(dict):
        def get(self, key, default=None):
            self["seen"].append(key)
            return str(len(self["seen"]))

    symbols = Mapping(seen=[])
    assert mod.recode_codon_alignment_records([("g", "ATGNNNTAAATG")], symbols) == [("g", "1234")]
    assert symbols["seen"] == ["M", "-", "-", "M"]


def test_recode_codon_alignment_does_not_compare_unused_custom_keys():
    mod = load_module()

    class AminoAcid(str):
        __hash__ = str.__hash__

        def __eq__(self, other):
            raise RuntimeError("custom amino-acid lookup")

    symbols = {"M": "m", AminoAcid("F"): "f"}
    assert mod.recode_codon_alignment_records([("g", "ATG")], symbols) == [("g", "m")]
    with pytest.raises(RuntimeError, match="custom amino-acid lookup"):
        mod.recode_codon_alignment_records([("g", "TTT")], symbols)


def test_write_recoded_site_alignment_uses_csubst_state_symbols(tmp_path):
    mod = load_module()
    recoding_table = tmp_path / "csubst_nonsyn_recoding.tsv"
    rows = [
        ("1", "AGPST", "A"),
        ("1", "AGPST", "G"),
        ("1", "AGPST", "P"),
        ("1", "AGPST", "S"),
        ("1", "AGPST", "T"),
        ("2", "DENQ", "D"),
        ("2", "DENQ", "E"),
        ("2", "DENQ", "N"),
        ("2", "DENQ", "Q"),
        ("3", "HKR", "H"),
        ("3", "HKR", "K"),
        ("3", "HKR", "R"),
        ("4", "ILMV", "I"),
        ("4", "ILMV", "L"),
        ("4", "ILMV", "M"),
        ("4", "ILMV", "V"),
        ("5", "FWY", "F"),
        ("5", "FWY", "W"),
        ("5", "FWY", "Y"),
        ("6", "C", "C"),
    ]
    recoding_table.write_text(
        "state_id\tstate_label\tamino_acid\n"
        + "\n".join("\t".join(row) for row in rows)
        + "\n",
        encoding="utf-8",
    )
    codon_alignment = tmp_path / "csubst.fasta"
    codon_alignment.write_text(
        ">gene1\nGCTGATAAAATTTTTTGT\n"
        ">gene2\nTCTGAACATGTGTATTGC\n",
        encoding="utf-8",
    )
    out = tmp_path / "recoded.fasta"

    result = mod.write_recoded_site_alignment(str(codon_alignment), str(recoding_table), str(out))

    assert result == str(out)
    assert out.read_text(encoding="utf-8") == ">gene1\nABCDEF\n>gene2\nABCDEF\n"
    panel = mod.prepare_recoded_site_alignment(str(tmp_path), "OG", None, str(codon_alignment), "dayhoff6")
    assert Path(panel) == tmp_path / "OG_csubst_sites.dayhoff6.plot.fasta"
    assert Path(panel).read_bytes() == out.read_bytes()


@pytest.mark.parametrize("recoded", [True, False])
def test_build_tree_plot_panel_args_handles_recoded_panel_presence(recoded):
    mod = load_module()

    out = mod.build_tree_plot_panel_args(
        file_og_rpsblast="rps.tsv",
        file_csubst_input_fasta="csubst.fasta",
        convergent_site_str="2:5",
        file_og_alignment="trim.fa",
        file_og_untrimmed_alignment="untrim.fa" if recoded else None,
        recoded_site_alignment="dayhoff6.fa" if recoded else None,
        csubst_nonsyn_recode="dayhoff6" if recoded else "no",
    )

    assert "--panel10=amino_acid_site,1,2:5,csubst.fasta" in out
    if recoded:
        assert "--panel11=site_state,site_state_dayhoff6,2:5,dayhoff6.fa,Recoded state (dayhoff6)" in out
        assert "--panel12=alignment,trim.fa,untrim.fa" in out
        assert "--panel13=fimo,2000,0.05" in out
    else:
        assert "--panel11=alignment,trim.fa" in out
        assert "--panel12=fimo,2000,0.05" in out
        assert not any(arg.startswith("--panel11=site_state") for arg in out)


def test_csubst_nonsyn_recode_output_suffix_preserves_default_name():
    mod = load_module()

    assert mod.csubst_nonsyn_recode_output_suffix("no") == ""
    assert mod.csubst_nonsyn_recode_output_suffix("Dayhoff6") == "_nonsynRecode-dayhoff6"


def test_build_csubst_sites_command_passes_nondefault_nonsyn_recode_only():
    mod = load_module()

    default_cmd = mod.build_csubst_sites_command("OG0001.iqtree.anc", "/tmp/OG0001.iqtree.anc", "1,2", 2, "no", genetic_code=1)
    recoded_cmd = mod.build_csubst_sites_command("OG0001.iqtree.anc", "/tmp/OG0001.iqtree.anc", "1,2", 2, "dayhoff6", genetic_code=2)

    assert default_cmd[default_cmd.index("--genetic_code") + 1] == "1"
    assert recoded_cmd[recoded_cmd.index("--genetic_code") + 1] == "2"
    assert "--nonsyn_recode" not in default_cmd
    assert recoded_cmd[recoded_cmd.index("--nonsyn_recode") + 1] == "dayhoff6"
    assert default_cmd[default_cmd.index("--outdir") + 1] == "csubst_sites"
    assert default_cmd[default_cmd.index("--output_prefix") + 1] == "csubst"
    assert default_cmd[default_cmd.index("--pdb") + 1] == "besthit"


def test_build_csubst_sites_command_can_disable_pdb_search():
    mod = load_module()

    command = mod.build_csubst_sites_command(
        "OG0001.iqtree.anc",
        "/tmp/OG0001.iqtree.anc",
        "1,2",
        2,
        "no",
        genetic_code=1,
        pdb="none",
    )

    assert "--pdb" not in command


def test_run_stat_branch2tree_plot_accepts_one_explicit_site(monkeypatch, tmp_path):
    mod = load_module()
    monkeypatch.chdir(tmp_path)
    site_table = tmp_path / "csubst.tsv"
    site_table.write_text(
        "codon_site_alignment\tOCNany2spe\n2\t2.0\n5\t2.0\n",
        encoding="utf-8",
    )
    iqtree_dir = tmp_path / "OG0001.iqtree.anc"
    iqtree_dir.mkdir()
    (iqtree_dir / "csubst.fasta").write_text(">a\nATG\n", encoding="utf-8")
    monkeypatch.setattr(mod, "get_stat_branch_path", lambda **kwargs: "stat.tsv")
    monkeypatch.setattr(mod, "get_rpsblast_path", lambda **kwargs: "rps.tsv")
    trimmed = tmp_path / "clipkit/OG0001_cds.clipkit.fa.gz"
    untrimmed = tmp_path / "mafft/OG0001_cds.aln.fa.gz"
    for path, sequence in ((trimmed, b"ATG"), (untrimmed, b"ATG---")):
        path.parent.mkdir()
        target = tmp_path / path.parent.name / "data"
        target.write_bytes(gzip.compress(b">a\n" + sequence + b"\n"))
        path.symlink_to(target.name)
    monkeypatch.setattr(mod, "get_iqtree_anc_dir", lambda **kwargs: str(iqtree_dir))
    site_artifacts = {"site_table_tsv": str(site_table), "site_dir": str(tmp_path)}
    lookups = []

    def resolve_site_artifacts(**kwargs):
        lookups.append(kwargs)
        return site_artifacts

    monkeypatch.setattr(mod, "resolve_site_artifacts", resolve_site_artifacts)
    monkeypatch.setattr(mod, "prepare_recoded_site_alignment", lambda **kwargs: None)
    monkeypatch.setattr(mod, "resolve_csubst_genetic_code", lambda directory: 2)
    monkeypatch.setattr(
        mod,
        "validate_csubst_stat_branch_identity",
        lambda **kwargs: None,
    )
    commands = []

    def fake_run(command, check):
        commands.append(command)
        (tmp_path / "stat_branch2tree_plot.pdf").write_bytes(b"focused")

    monkeypatch.setattr(mod.subprocess, "run", fake_run)
    output = tmp_path / "focused.pdf"

    mod.run_stat_branch2tree_plot(
        og="OG0001",
        branch_id_str="1,2",
        file_trait_color="trait.tsv",
        dir_out_og=str(tmp_path),
        dir_og=str(tmp_path),
        convergent_sites=[5],
        file_tree_plot_out=str(output),
        site_artifacts=site_artifacts,
    )

    assert output.read_bytes() == b"focused"
    assert lookups == []
    assert "--panel10=amino_acid_site,2,5," + str(iqtree_dir / "csubst.fasta") in commands[0]
    assert f"--panel11=alignment,{trimmed},{untrimmed}" in commands[0]
    assert not list(tmp_path.glob("*_cds.*.plot.fasta"))
    assert not any("amino_acid_site,2,2:5," in token for token in commands[0])

    site_table.write_text(
        "codon_site_alignment\tOCNany2spe\n2\t0.0\n5\t0.0\n",
        encoding="utf-8",
    )
    legacy_output = tmp_path / "legacy-empty-sites.pdf"
    mod.run_stat_branch2tree_plot(
        og="OG0001",
        branch_id_str="1,2",
        file_trait_color="trait.tsv",
        dir_out_og=str(tmp_path),
        dir_og=str(tmp_path),
        file_tree_plot_out=str(legacy_output),
    )
    assert legacy_output.read_bytes() == b"focused"
    assert len(lookups) == 1

    with pytest.raises(ValueError, match="No convergent sites"):
        mod.run_stat_branch2tree_plot(
            og="OG0001",
            branch_id_str="1,2",
            file_trait_color="trait.tsv",
            dir_out_og=str(tmp_path),
            dir_og=str(tmp_path),
            convergent_sites=[],
            file_tree_plot_out=str(tmp_path / "explicit-empty-sites.pdf"),
        )


@pytest.mark.parametrize(
    ("rows", "signatures", "branch_id", "error"),
    [
        (
            [
                {
                    "branch_id": 94,
                    "node_name": "Chamberlinius_hualienensis_CHUAL_007731",
                    "gene_labels": "Chamberlinius_hualienensis_CHUAL_007731",
                }
            ],
            {94: frozenset(["Chamberlinius_hualienensis_CHUAL_007731"])},
            "94",
            None,
        ),
        (
            [
                {
                    "branch_id": 94,
                    "node_name": "Hexapleomera_sasuke_DN1845-c1-g1",
                    "gene_labels": "Hexapleomera_sasuke_DN1845-c1-g1",
                }
            ],
            {94: frozenset(["Chamberlinius_hualienensis_CHUAL_007731"])},
            "94",
            "Refusing to remap IDs",
        ),
        (
            [
                {"branch_id": 1, "node_name": "A", "gene_labels": "A"},
                {"branch_id": 2, "node_name": "B", "gene_labels": "B"},
            ],
            {1: frozenset(["A"]), 2: frozenset(["C"])},
            "1",
            r"2: CSUBST=\[C\] stat_branch=\[B\]",
        ),
    ],
)
def test_validate_csubst_stat_branch_identity_handles_selected_and_unselected_cases(
    monkeypatch, tmp_path, rows, signatures, branch_id, error
):
    mod = load_module()
    stat_branch = tmp_path / "OG1_stat.branch.tsv"
    pandas.DataFrame(rows).to_csv(stat_branch, sep="\t", index=False)
    monkeypatch.setattr(mod, "get_csubst_branch_clade_signatures", lambda _path: signatures)

    if error is None:
        assert mod.validate_csubst_stat_branch_identity(
            branch_id_str=branch_id,
            file_stat_branch=str(stat_branch),
            iqtree_anc_dir=str(tmp_path / "iqtree"),
        ) is None
    else:
        with pytest.raises(RuntimeError, match=error):
            mod.validate_csubst_stat_branch_identity(
                branch_id_str=branch_id,
                file_stat_branch=str(stat_branch),
                iqtree_anc_dir=str(tmp_path / "iqtree"),
            )


def test_stat_branch_signatures_fall_back_to_children_when_labels_are_incomplete(tmp_path):
    path = tmp_path / "branches.tsv"
    path.write_text("branch_id\tnode_name\tgene_labels\tchild1\tchild2\n"
                    "7\troot\t\t2\t5\n2\tgene_A\tgene_A\t-1\tNA\n5\tgene_B\tgene_B\tNA\t-1\n")
    assert load_module().get_stat_branch_clade_signatures(path) == {
        2: {"gene_A"}, 5: {"gene_B"}, 7: {"gene_A", "gene_B"},
    }


def test_get_csubst_branch_clade_signatures_reads_csubst_tree_context(tmp_path):
    mod = load_module()
    iqtree_dir = tmp_path / "OG1.iqtree.anc"
    iqtree_dir.mkdir()
    (iqtree_dir / "csubst.nwk").write_text(
        "(A:1,(B:1,C:1)RootedBC:1)RootedRoot;\n",
        encoding="utf-8",
    )
    (iqtree_dir / "csubst.treefile").write_text(
        "(A:2,(B:2,C:2)IqtreeBC:2)IqtreeRoot;\n",
        encoding="utf-8",
    )

    signatures = mod.get_csubst_branch_clade_signatures(str(iqtree_dir))

    assert frozenset(["A"]) in signatures.values()
    assert frozenset(["B"]) in signatures.values()
    assert frozenset(["C"]) in signatures.values()
    assert frozenset(["B", "C"]) in signatures.values()
    assert frozenset(["A", "B", "C"]) in signatures.values()


def test_get_alignment_for_tree_plot_rejects_legacy_dot_clipkit_name(tmp_path):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    dir_out_og = tmp_path / "csubst_site" / "OG0001_1_2"
    clipkit_dir = dir_og / "clipkit"
    clipkit_dir.mkdir(parents=True)
    (clipkit_dir / "OG0001.cds.clipkit.fa").write_text(">gene1\nATG\n", encoding="utf-8")

    with pytest.raises(FileNotFoundError):
        mod.get_alignment_for_tree_plot(str(dir_og), "OG0001", str(dir_out_og))


def test_materialize_csubst_site_inputs_reads_only_requested_family_from_zip(tmp_path):
    from workflow.support.gene_family_output_store import archive_completed_outputs, family_context

    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text("Orthogroup\tTotal\nOG0001\t1\nOG0002\t1\n", encoding="utf-8")
    for family_id in ("OG0001", "OG0002"):
        for subdir, suffix in (
            ("stat_branch", "_stat.branch.tsv"),
            ("stat_tree", "_stat.tree.tsv"),
            ("tree_plot", "_tree_plot.pdf"),
            ("iqtree_anc", "_iqtree.anc.zip"),
            ("rpsblast", "_rpsblast.tsv"),
            ("clipkit", "_cds.clipkit.fa.gz"),
            ("mafft", "_cds.aln.fa.gz"),
        ):
            path = dir_og / subdir / f"{family_id}{suffix}"
            path.parent.mkdir(parents=True, exist_ok=True)
            if suffix.endswith(".gz"):
                path.write_bytes(gzip.compress(f">{family_id}\nATG\n".encode()))
            else:
                path.write_bytes(f"{family_id}:{subdir}\n".encode())
    family_ids, family_from_name = family_context("orthogroup", genecount=genecount)
    archive_completed_outputs(dir_og, "orthogroup", family_ids, family_from_name)

    destination = tmp_path / "materialized"
    materialized = mod.materialize_csubst_site_inputs(
        str(dir_og),
        "OG0001",
        str(destination),
    )

    assert materialized
    assert (destination / "iqtree_anc" / "OG0001_iqtree.anc.zip").is_file()
    for resolve, name in (
        (mod.get_alignment_for_tree_plot, "clipkit/OG0001_cds.clipkit.fa.gz"),
        (mod.get_untrimmed_alignment_for_tree_plot, "mafft/OG0001_cds.aln.fa.gz"),
    ):
        path = resolve(str(destination), "OG0001", str(tmp_path))
        assert path == str(destination / name)
        assert gzip.decompress(Path(path).read_bytes()) == b">OG0001\nATG\n"
    assert not (destination / "stat_branch" / "OG0002_stat.branch.tsv").exists()


def test_process_og_batch_materializes_each_family_only_once(tmp_path, monkeypatch):
    mod = load_module()
    dir_og = tmp_path / "orthogroup"
    (dir_og / ".gg_store").mkdir(parents=True)
    materialize_calls = []
    process_calls = []

    def fake_materialize(dir_og, og, destination_root):
        materialize_calls.append((dir_og, og, destination_root))
        path = Path(destination_root) / "clipkit" / f"{og}_cds.clipkit.fa.gz"
        path.parent.mkdir()
        path.write_bytes(gzip.compress(b">gene\nATG\n"))
        return []

    def fake_process(
        og,
        branch_id_str,
        dir_out,
        effective_dir_og,
        file_trait_color,
        ncpu,
        csubst_nonsyn_recode,
        annotation_text,
        shared_anc_root,
    ):
        assert Path(effective_dir_og).is_dir()
        assert shared_anc_root == effective_dir_og
        alignment = mod.get_alignment_for_tree_plot(effective_dir_og, og, dir_out)
        assert Path(alignment).parent == Path(effective_dir_og) / "clipkit"
        assert gzip.decompress(Path(alignment).read_bytes()) == b">gene\nATG\n"
        process_calls.append((og, branch_id_str, effective_dir_og, annotation_text))
        return og, None

    monkeypatch.setattr(mod, "materialize_csubst_site_inputs", fake_materialize)
    monkeypatch.setattr(mod, "process_index", fake_process)

    results = mod.process_og_batch(
        "OG0001",
        ["1,2", "3,4"],
        str(tmp_path / "out"),
        str(dir_og),
        "trait.tsv",
        2,
        "no",
        ["first", "second"],
    )

    assert results == [("OG0001", None), ("OG0001", None)]
    assert len(materialize_calls) == 1
    assert [call[1] for call in process_calls] == ["1,2", "3,4"]
    assert process_calls[0][2] == process_calls[1][2]
    assert not Path(process_calls[0][2]).exists()
    mod.cleanup_materialization_metadata(tmp_path / "out")
    assert not (tmp_path / "out" / ".gg_materialized.lock").exists()
    assert (tmp_path / ".gg_materialized.lock").is_file()


def test_candidate_anc_shares_decompression_but_isolates_writes_and_retries(tmp_path, monkeypatch):
    mod = load_module()
    archive = tmp_path / "input.zip"
    prefix = "OG1.iqtree.anc"
    member = "full/csubst_3di_state_cache.npz"
    with zipfile.ZipFile(archive, "w") as out:
        out.writestr(f"{prefix}/{member}", b"original")
    extracted = []
    extract = mod.extract_expected_prefix

    def track(*args):
        extracted.append(args[1])
        return extract(*args)

    monkeypatch.setattr(mod, "extract_expected_prefix", track)
    shared = tmp_path / "shared"
    first, second = tmp_path / "candidates/first", tmp_path / "candidates/second"
    first.mkdir(parents=True)
    second.mkdir()
    original = mod.prepare_candidate_anc(archive, first, prefix, shared)
    (original / member).write_bytes(b"changed by an interrupted candidate")
    other = mod.prepare_candidate_anc(archive, second, prefix, shared)
    assert (other / member).read_bytes() == b"original"
    assert extracted == [shared]
    with pytest.raises(RuntimeError, match="safe top-level"):
        mod.prepare_candidate_anc(archive, first, "../shared", shared)
    restored = mod.prepare_candidate_anc(archive, first, prefix, shared)
    assert (restored / member).read_bytes() == b"original"
    assert (shared / prefix / member).read_bytes() == b"original"


def test_site_worker_budget_and_child_library_limits(monkeypatch):
    mod = load_module()
    assert mod.site_worker_budget(8, 15) == (8, 1)
    assert mod.site_worker_budget(8, 3) == (3, 2)
    assert mod.site_worker_budget(8, 1) == (1, 8)
    assert mod.site_worker_budget(1, 0) == (1, 1)
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "1")
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    monkeypatch.delenv("MKL_NUM_THREADS", raising=False)
    monkeypatch.setenv("NUMEXPR_NUM_THREADS", "8")
    mod.limit_site_worker_threads(2)
    assert [os.environ[k] for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                                    "NUMEXPR_NUM_THREADS")] == ["1", "2", "2", "2"]
    monkeypatch.setenv("OMP_NUM_THREADS", " 1, 2")
    mod.limit_site_worker_threads(4)
    assert os.environ["OMP_NUM_THREADS"] == "1"


def test_locked_materialization_directory_reclaims_stale_runs(tmp_path):
    mod = load_module()
    output = tmp_path / "out"
    stale = output / ".gg_materialized" / "stale"
    stale.mkdir(parents=True)
    (stale / ".run.lock").write_bytes(b"")
    (stale / "large-input.bin").write_bytes(b"x" * 1024)

    managed = mod.LockedMaterializationDirectory(output, "OG0001")
    try:
        assert not stale.exists()
        assert Path(managed.name).is_dir()
    finally:
        managed.cleanup()
        mod.cleanup_materialization_metadata(output)

    assert not (output / ".gg_materialized").exists()
    assert not (output / ".gg_materialized.lock").exists()
    assert (tmp_path / ".gg_materialized.lock").is_file()


def test_locked_materialization_directory_preserves_concurrent_runs(tmp_path):
    mod = load_module()
    output = tmp_path / "out"

    first = mod.LockedMaterializationDirectory(output, "OG0001")
    second = mod.LockedMaterializationDirectory(output, "OG0002")
    try:
        assert Path(first.name).is_dir()
        assert Path(second.name).is_dir()
        first.cleanup()
        assert not Path(first.name).exists()
        assert Path(second.name).is_dir()
    finally:
        first.cleanup()
        second.cleanup()

    assert not (output / ".gg_materialized").exists()
    assert (tmp_path / ".gg_materialized.lock").is_file()


def test_process_index_restores_cwd_when_summary_already_exists(tmp_path):
    mod = load_module()
    output_root = tmp_path / "out"
    output = output_root / "OG0001_1_2"
    output.mkdir(parents=True)
    (output / "summary.OG0001_branch_id1,2.pdf").write_bytes(b"pdf")
    original_cwd = os.getcwd()

    assert mod.process_index(
        "OG0001",
        "1,2",
        str(output_root),
        str(tmp_path / "orthogroup"),
        "trait.tsv",
        1,
        "no",
        "annotation",
    ) == ("OG0001", None)
    assert os.getcwd() == original_cwd


def test_raise_on_processing_failures_propagates_worker_errors():
    mod = load_module()

    with pytest.raises(RuntimeError, match="OG0002: failed site analysis"):
        mod.raise_on_processing_failures(
            [("OG0002", RuntimeError("failed site analysis"))]
        )


@pytest.mark.parametrize("code", [1, 2])
@pytest.mark.parametrize("metadata", [True, False])
def test_resolve_genetic_code_from_new_and_legacy_bundles(tmp_path, code, metadata):
    mod = load_module()
    if metadata:
        (tmp_path / "csubst.input.json").write_text(
            json.dumps({"schema": "genegalleon-csubst-input-v1", "genetic_code": code})
        )
    (tmp_path / "csubst.log").write_text(f"Converting to codon sequences with genetic code {code} ...\n")
    assert mod.resolve_csubst_genetic_code(tmp_path) == code


@pytest.mark.parametrize(
    ("metadata", "log"),
    [
        (False, ""),
        (False, "genetic code 1\ngenetic code 2\n"),
        (True, "Command: iqtree --seqtype CODON1\n"),
    ],
)
def test_resolve_genetic_code_rejects_ambiguous_bundle(tmp_path, metadata, log):
    mod = load_module()
    if metadata:
        (tmp_path / "csubst.input.json").write_text(
            json.dumps({"schema": "genegalleon-csubst-input-v1", "genetic_code": 2})
        )
    (tmp_path / "csubst.log").write_text(log)
    with pytest.raises(ValueError, match="Cannot resolve one genetic code"):
        mod.resolve_csubst_genetic_code(tmp_path)


def test_process_index_resolves_each_family_code_after_extraction(tmp_path, monkeypatch):
    mod = load_module()
    original_cwd = Path.cwd()
    observed = []

    def capture(command, check):
        observed.append(command[command.index("--genetic_code") + 1])
        raise RuntimeError("Captured sites command")

    monkeypatch.setattr(mod.subprocess, "run", capture)
    for code in (1, 2):
        og = f"OG{code}"
        archive = tmp_path / f"{og}.zip"
        with zipfile.ZipFile(archive, "w") as handle:
            handle.writestr(
                f"{og}.iqtree.anc/csubst.input.json",
                json.dumps({"schema": "genegalleon-csubst-input-v1", "genetic_code": code}),
            )
        monkeypatch.setattr(mod, "get_iqtree_anc_zip_path", lambda archive=archive, **kwargs: str(archive))
        result_og, error = mod.process_index(og, "1,2", str(tmp_path / "out"), str(tmp_path), "", 1, "no", "")
        assert result_og == og
        assert isinstance(error, RuntimeError)
        assert str(error) == "Captured sites command"
        assert Path.cwd() == original_cwd
    assert observed == ["1", "2"]
