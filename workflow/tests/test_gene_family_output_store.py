import concurrent.futures
import fcntl
import json
import os
import shutil
import struct
import threading
import time
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from workflow.support.gene_family_output_store import (
    LEGACY_OUTPUT_PATH_RULES,
    MANIFEST_MEMBER,
    MAX_REFERENCED_SHARDS_PER_SUBDIR,
    ArchiveStoreError,
    Artifact,
    GeneFamilyOutputStore,
    ProgressReporter,
    _verify_zip_crc,
    _zip_to_raw_requirements,
    archive_completed_outputs,
    build_parser,
    cleanup_materialization_receipt,
    cleanup_stale_tmp,
    compact_archives,
    completion_outputs_present,
    convert_storage_to_raw,
    convert_storage_to_zip,
    family_context,
    family_context_with_supplement,
    family_lock_path,
    finalize_archives,
    migrate_archive_layout,
    optimize_archive_metadata,
    orthogroup_id_from_name,
    purge_archives,
    query_id_extractor,
    query_id_from_name,
    query_id_matchers,
    repair_archive_index,
    run_cli,
    storage_conversion_status,
    storage_conversion_summary,
)
from workflow.support.shared_namespace_lock import acquire, release


def test_indexed_query_ownership_matches_scalar_priority_and_boundaries():
    import random
    rng = random.Random(43)
    identifiers = ['', 'A', 'A_B', 'A_B.extra', 'A.', 'β', 'β_γ']
    identifiers += [''.join(rng.choices('ab_.', k=rng.randint(1, 12))) for _ in range(200)]
    names = [identifier + suffix for identifier in identifiers
             for suffix in ('', '_stat.branch.tsv', '.tree_plot.pdf', '-unrelated.tsv')]
    names += ['unknown', 'AHA_tree_plot.pdf', 'βγ.pdf']
    orders = [identifiers, query_id_matchers(identifiers), list(reversed(identifiers))]
    for matchers in orders:
        extract = query_id_extractor(matchers)
        for name in names:
            path = '/some/output/' + name
            assert extract(path) == query_id_from_name(path, matchers)


def test_indexed_query_ownership_snapshots_mutable_catalog():
    matchers = ['A_B', 'A', 'B']
    extract = query_id_extractor(matchers)
    matchers.clear()
    assert extract('A_B_stat.branch.tsv') == 'A_B'
    assert extract('A_alignment.fa') == 'A'
    assert extract('B_tree_plot.pdf') == 'B'
    assert extract('UNKNOWN.pdf') is None


def _write_family_outputs(root: Path, family_id: str, complete: bool = True):
    paths = {
        "mafft": root / "mafft" / f"{family_id}_cds.aln.fa.gz",
        "stat_branch": root / "stat_branch" / f"{family_id}_stat.branch.tsv",
        "stat_tree": root / "stat_tree" / f"{family_id}_stat.tree.tsv",
        "tree_plot": root / "tree_plot" / f"{family_id}_tree_plot.pdf",
    }
    for subdir, path in paths.items():
        if not complete and subdir != "mafft":
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(f"{subdir}:{family_id}\n".encode("utf-8"))
    return paths


def test_archives_only_completed_families_from_partially_complete_subdirs(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    (query_dir / "B").write_text("geneB\n", encoding="utf-8")
    paths_a = _write_family_outputs(root, "A", complete=True)
    paths_b = _write_family_outputs(root, "B", complete=False)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)

    archived = archive_completed_outputs(
        root=root,
        mode="query2family",
        family_ids=family_ids,
        family_from_name=family_from_name,
        min_files=1,
    )

    assert archived
    assert not paths_a["mafft"].exists()
    assert paths_b["mafft"].exists()
    store = GeneFamilyOutputStore(root)
    assert store.logical_exists("mafft/A_cds.aln.fa.gz")
    assert store.logical_exists("mafft/B_cds.aln.fa.gz")
    assert store.logical_exists("tree_plot/A_tree_plot.pdf")
    assert not store.logical_exists("tree_plot/B_tree_plot.pdf")


def test_empty_terminal_artifact_does_not_mark_family_complete(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    paths["tree_plot"].write_bytes(b"")
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)

    archived = archive_completed_outputs(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    assert archived == []
    assert paths["stat_branch"].is_file()


def test_query_addition_creates_a_later_shard_without_rewriting_old_shards(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    old_shards = set((root / "archives").glob("*/*.zip"))

    (query_dir / "B").write_text("geneB\n", encoding="utf-8")
    _write_family_outputs(root, "B", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    new_shards = set((root / "archives").glob("*/*.zip"))

    assert old_shards
    assert old_shards < new_shards
    store = GeneFamilyOutputStore(root)
    assert store.logical_exists("stat_branch/A_stat.branch.tsv")
    assert store.logical_exists("stat_branch/B_stat.branch.tsv")


def test_finalize_creates_user_facing_single_zips_and_status(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    part_path = next((root / "archives" / "mafft").glob("*.zip"))
    assert part_path.name.startswith("mafft.part-")
    assert (root / "README_GENE_FAMILY_OUTPUTS.txt").is_file()

    finalized = finalize_archives(root, "query2family", family_ids)

    assert root / "mafft.zip" in finalized
    assert (root / "mafft.zip").is_file()
    assert not (root / "archives" / "mafft").exists()
    assert (root / ".gg_store").is_dir()
    with zipfile.ZipFile(root / "mafft.zip") as archive:
        assert "mafft/A_cds.aln.fa.gz" in archive.namelist()
        assert MANIFEST_MEMBER in archive.namelist()
    status = (root / "ARCHIVE_STATUS.tsv").read_text(encoding="utf-8")
    assert "mafft\tfinalized\t0\t1\t1\tmafft.zip" in status
    GeneFamilyOutputStore(root).verify()


def test_refresh_status_cli_updates_snapshot_after_manual_changes(tmp_path: Path):
    root = tmp_path / "query2family"
    stat_branch = root / "stat_branch"
    stat_branch.mkdir(parents=True)
    (stat_branch / "A_stat.branch.tsv").write_text("a\n", encoding="utf-8")
    args = build_parser().parse_args(
        ["refresh-status", "--root", str(root)]
    )

    assert run_cli(args) == 0
    assert "stat_branch\traw\t1\t0\t0\t" in (
        root / "ARCHIVE_STATUS.tsv"
    ).read_text(encoding="utf-8")

    (stat_branch / "B_stat.branch.tsv").write_text("b\n", encoding="utf-8")
    assert run_cli(args) == 0
    assert "stat_branch\traw\t2\t0\t0\t" in (
        root / "ARCHIVE_STATUS.tsv"
    ).read_text(encoding="utf-8")


def test_raw_to_zip_finalizes_family_parameters_while_shared_files_remain(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    family_id = "OG0000001"
    genecount.write_text(
        f"Orthogroup\tTotal\n{family_id}\t1\n",
        encoding="utf-8",
    )
    _write_family_outputs(root, family_id, complete=True)
    parameters = root / "parameters"
    parameters.mkdir(parents=True)
    family_parameter = parameters / f"{family_id}_species_genetic_code.resolved.tsv"
    family_parameter.write_text("family\n", encoding="utf-8")
    shared_parameter = parameters / "species_tree.pruned.nwk"
    shared_parameter.write_text("(A,B);\n", encoding="utf-8")
    family_ids, family_from_name = family_context(
        "orthogroup",
        genecount=genecount,
    )

    result = convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        family_from_name,
    )

    assert result["unmatched_live_files"] == 0
    assert result["shared_raw_files"] == 1
    assert shared_parameter.is_file()
    assert not family_parameter.exists()
    assert (root / "parameters.zip").is_file()
    with GeneFamilyOutputStore(root).open_binary(
        "parameters",
        family_parameter.name,
    ) as handle:
        assert handle.read() == b"family\n"
    assert "parameters\tfinalized+live\t1\t1\t1\tparameters.zip" in (
        root / "ARCHIVE_STATUS.tsv"
    ).read_text(encoding="utf-8")
    GeneFamilyOutputStore(root).verify()


def test_finalize_retry_removes_parts_left_after_index_commit(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    original_remove = output_store_module._remove_unreferenced_subdir_archives

    def fail_cleanup(*args, **kwargs):
        raise OSError("simulated cleanup interruption")

    monkeypatch.setattr(
        output_store_module,
        "_remove_unreferenced_subdir_archives",
        fail_cleanup,
    )
    with pytest.raises(OSError, match="simulated cleanup interruption"):
        finalize_archives(
            root,
            "query2family",
            family_ids,
            subdirs={"mafft"},
        )
    assert (root / "mafft.zip").is_file()
    assert list((root / "archives" / "mafft").glob("*.zip"))

    monkeypatch.setattr(
        output_store_module,
        "_remove_unreferenced_subdir_archives",
        original_remove,
    )
    assert finalize_archives(
        root,
        "query2family",
        family_ids,
        subdirs={"mafft"},
    ) == []
    assert not (root / "archives" / "mafft").exists()
    GeneFamilyOutputStore(root).verify()


def test_legacy_dot_layout_is_exposed_and_materialized_as_current_paths(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    family_id = "HOG0000010"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        f"Orthogroup\tTotal\n{family_id}\t1\n",
        encoding="utf-8",
    )
    legacy_outputs = {
        "cds.fasta": (".cds.fasta", b">a\nATG\n"),
        "stat.branch": (".stat.branch.tsv", b"branch\n"),
        "stat.tree": (".stat.tree.tsv", b"tree\n"),
        "tree_plot": (".tree_plot.pdf", b"pdf\n"),
    }
    for subdir, (suffix, contents) in legacy_outputs.items():
        path = root / subdir / f"{family_id}{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(contents)
    family_ids, family_from_name = family_context(
        "orthogroup",
        genecount=genecount,
    )
    convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        family_from_name,
    )
    store = GeneFamilyOutputStore(root)

    with store.open_binary(
        "cds_fasta",
        f"{family_id}_cds.fasta",
    ) as handle:
        assert handle.read() == b">a\nATG\n"
    assert completion_outputs_present(store, family_id)

    restored = store.materialize_family(
        family_id,
        orthogroup_id_from_name,
    )
    assert root / "cds_fasta" / f"{family_id}_cds.fasta" in restored
    assert (root / "stat_branch" / f"{family_id}_stat.branch.tsv").is_file()

    canonical_cds = f"cds_fasta/{family_id}_cds.fasta"
    store.delete(canonical_cds)
    assert not store.logical_exists(canonical_cds)
    restored_cds = store.restore(canonical_cds)
    assert restored_cds == root / canonical_cds
    assert restored_cds.read_bytes() == b">a\nATG\n"

    store.delete(canonical_cds)
    convert_storage_to_raw(root, "orthogroup")
    assert not (root / canonical_cds).exists()
    assert not (root / "cds.fasta" / f"{family_id}.cds.fasta").exists()


@pytest.mark.parametrize(
    ("legacy_path", "current_path"),
    [
        ("cds.fasta/HOG0000010.cds.fasta", "cds_fasta/HOG0000010_cds.fasta"),
        ("character.gff/HOG0000010.gff.tsv", "character_gff_info/HOG0000010_gff.tsv"),
        ("clipkit.log/HOG0000010.cds.clipkit.log", "clipkit_log/HOG0000010_cds.clipkit.log"),
        ("clipkit/HOG0000010.cds.clipkit.fasta", "clipkit/HOG0000010_cds.clipkit.fasta"),
        ("generax.nwk/HOG0000010.generax.nwk", "generax_nwk/HOG0000010_generax.nwk"),
        ("generax.tree/HOG0000010.generax.nhx", "generax_tree/HOG0000010_generax.nhx"),
        ("generax.xml/HOG0000010.generax.xml", "generax_xml/HOG0000010_generax.xml"),
        ("iqtree.model/HOG0000010.model.gz", "iqtree_model/HOG0000010_model.gz"),
        ("iqtree.tree/HOG0000010.iqtree.nwk", "iqtree_tree/HOG0000010_iqtree.nwk"),
        ("mafft/HOG0000010.cds.aln.fasta", "mafft/HOG0000010_cds.aln.fasta"),
        ("mapdNdS.dN.tree/HOG0000010.mapdNdS.dN.nwk", "mapdnds_dn_tree/HOG0000010_mapdNdS.dN.nwk"),
        ("mapdNdS.dS.tree/HOG0000010.mapdNdS.dS.nwk", "mapdnds_ds_tree/HOG0000010_mapdNdS.dS.nwk"),
        ("rpsblast/HOG0000010.rpsblast.tsv", "rpsblast/HOG0000010_rpsblast.tsv"),
        ("stat.branch/HOG0000010.stat.branch.tsv", "stat_branch/HOG0000010_stat.branch.tsv"),
        ("stat.tree/HOG0000010.stat.tree.tsv", "stat_tree/HOG0000010_stat.tree.tsv"),
        ("tree_plot/HOG0000010.tree_plot.pdf", "tree_plot/HOG0000010_tree_plot.pdf"),
    ],
)
def test_every_observed_legacy_output_path_has_a_current_logical_alias(
    tmp_path: Path,
    legacy_path: str,
    current_path: str,
):
    root = tmp_path / "orthogroup"
    source = root / legacy_path
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_bytes(b"legacy-output\n")
    current_subdir, current_name = current_path.split("/", 1)
    store = GeneFamilyOutputStore(root)

    assert current_subdir in store.logical_subdirs()
    assert current_name in store.file_names(current_subdir)
    with store.open_binary(current_subdir, current_name) as handle:
        assert handle.read() == b"legacy-output\n"


def test_zip_only_file_listing_does_not_stat_each_archived_member(
    tmp_path: Path,
    monkeypatch,
):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    family_id = "HOG0000010"
    genecount.write_text(
        f"Orthogroup\tTotal\n{family_id}\t1\n",
        encoding="utf-8",
    )
    legacy_path = root / "mafft" / f"{family_id}.cds.aln.fasta"
    legacy_path.parent.mkdir(parents=True)
    legacy_path.write_bytes(b">a\nATG\n")
    family_ids, family_from_name = family_context(
        "orthogroup",
        genecount=genecount,
    )
    convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        family_from_name,
    )
    store = GeneFamilyOutputStore(root)

    def unexpected_live_stat(*args, **kwargs):
        raise AssertionError("ZIP-only listing attempted a per-member live stat")

    monkeypatch.setattr(store, "_live_artifact", unexpected_live_stat)
    assert store.file_names("mafft") == [f"{family_id}_cds.aln.fasta"]


@pytest.fixture
def listing_cache_root(tmp_path):
    root = tmp_path / "orthogroup"
    for relative in ("stat.branch/OG1.stat.branch.tsv", "stat.branch/OG2.stat.branch.tsv",
                     "stat_branch/OG3_stat.branch.tsv", "mafft/OG1.cds.aln.fasta"):
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("archived\n")
    convert_storage_to_zip(root, "orthogroup", ["OG1", "OG2", "OG3"], orthogroup_id_from_name)
    return root


def test_listing_only_translates_names_from_legacy_sources(listing_cache_root, monkeypatch):
    from workflow.support import gene_family_output_store as module

    reports = listing_cache_root / "reports"
    reports.mkdir()
    for name in ("z.tsv", "a.tsv", ".hidden"):
        (reports / name).write_text("live\n")
    current = listing_cache_root / "stat_branch"
    current.mkdir(exist_ok=True)
    # One name overlaps a legacy path and the other overlaps a current ZIP member.
    for name in ("OG1_stat.branch.tsv", "OG3_stat.branch.tsv"):
        (current / name).write_text("live\n")
    store = GeneFamilyOutputStore(listing_cache_root)
    translated = []
    original = module.canonical_output_path

    def observed(subdir, name):
        translated.append((subdir, name))
        return original(subdir, name)

    with store.read_snapshot():
        monkeypatch.setattr(module, "canonical_output_path", observed)
        assert store.file_names_once("reports") == ["a.tsv", "z.tsv"]
        assert translated == []
        assert store.file_names_once("stat_branch") == [f"OG{i}_stat.branch.tsv" for i in (1, 2, 3)]
        assert translated == [("stat.branch", f"OG{i}.stat.branch.tsv") for i in (1, 2)]
        assert not store._subdir_archived
        translated.clear()
        assert store.file_names("mafft") == ["OG1_cds.aln.fasta"]
        assert translated == [("mafft", "OG1.cds.aln.fasta")]
        translated.clear()
        assert store.orthogroup_file_names("stat_branch", frozenset({"OG1"})) == ["OG1_stat.branch.tsv"]
        assert all(d == "stat.branch" for d, _ in translated)


def test_tombstone_lookup_skips_alias_expansion_until_first_delete(listing_cache_root, monkeypatch):
    from workflow.support import gene_family_output_store as module

    store = GeneFamilyOutputStore(listing_cache_root)
    expansions = []
    equivalent = module._equivalent_output_logical_paths

    def counted(subdir, name):
        expansions.append((subdir, name))
        return equivalent(subdir, name)

    with monkeypatch.context() as patch:
        patch.setattr(module, "_equivalent_output_logical_paths", counted)
        assert store.file_names_once("stat_branch") == [f"OG{i}_stat.branch.tsv" for i in (1, 2, 3)]
        with store.open_binary("mafft", "OG1_cds.aln.fasta") as handle:
            assert handle.read() == b"archived\n"
        assert expansions == []

    writer = GeneFamilyOutputStore(listing_cache_root)
    writer.delete("mafft/OG1_cds.aln.fasta")
    assert store.file_names("mafft") == []
    assert not store.logical_exists("mafft/OG1_cds.aln.fasta")
    writer.undelete("mafft/OG1.cds.aln.fasta")
    assert store.file_names("mafft") == ["OG1_cds.aln.fasta"]


def test_tombstone_lookup_unmapped_directory_uses_only_the_exact_path(tmp_path, monkeypatch):
    from workflow.support import gene_family_output_store as module

    store = GeneFamilyOutputStore(tmp_path)
    store._tombstones["results/OG1_stat.branch.tsv"] = (3, "delete")

    def unexpected_expansion(subdir, name):
        pytest.fail(f"Unexpected alias expansion for {subdir}/{name}")

    monkeypatch.setattr(module, "_equivalent_output_logical_paths", unexpected_expansion)
    assert store._latest_tombstone("results", "OG1_stat.branch.tsv") == (3, "delete")
    assert store._latest_tombstone("results", "OG1.stat.branch.tsv") is None


@pytest.mark.parametrize("populated", [False, True])
def test_tombstone_lookup_validates_paths(tmp_path, populated):
    class UnhashablePath(str):
        __hash__ = None

    store = GeneFamilyOutputStore(tmp_path)
    if populated:
        store._tombstones["results/OG1.tsv"] = (1, "delete")
        assert store._latest_tombstone(UnhashablePath("results"), "OG1.tsv") == (1, "delete")
        store._tombstones["stat.branch/OG1.stat.branch.tsv"] = (2, "delete")
        assert store._latest_tombstone(UnhashablePath("stat_branch"), "OG1_stat.branch.tsv") == (2, "delete")
        store._tombstones["stat_branch/OG1_stat.branch.tsv"] = (3, "undelete")
        assert store._latest_tombstone(UnhashablePath("stat.branch"), "OG1.stat.branch.tsv") == (3, "undelete")
    for unsafe in ("", ".hidden", "a/b", r"a\b", [], UnhashablePath(".hidden")):
        with pytest.raises(ArchiveStoreError, match="Unsafe logical subdirectory"):
            store._latest_tombstone(unsafe, "file")
        with pytest.raises(ArchiveStoreError, match="Unsafe logical filename"):
            store._latest_tombstone("results", unsafe)


@pytest.mark.parametrize(("old_dir", "old_suffix", "new_dir", "new_suffix"), LEGACY_OUTPUT_PATH_RULES)
def test_tombstone_lookup_tracks_alias_generations(tmp_path, old_dir, old_suffix, new_dir, new_suffix):
    store = GeneFamilyOutputStore(tmp_path)
    old = (old_dir, "A.β_1" + old_suffix)
    new = (new_dir, "A.β_1" + new_suffix)
    store._tombstones["/".join(old)] = (5, "delete")
    store._tombstones["/".join(new)] = (5, "undelete")
    assert store._latest_tombstone(*new) == (5, "delete")
    assert store._latest_tombstone(new_dir, new[1] + ".bak") is None
    assert store._latest_tombstone(new_dir, new_suffix) is None

    store._tombstones["/".join(new)] = (6, "undelete")
    assert store._latest_tombstone(*old) == (6, "undelete")
    store._tombstones.clear()
    assert store._latest_tombstone(*old) is None


def test_summary_listing_reuses_warm_indexes_and_preserves_ordinary_caching(listing_cache_root, monkeypatch):
    from workflow.support import gene_family_output_store as module

    store = GeneFamilyOutputStore(listing_cache_root)
    store.delete("stat_branch/OG2_stat.branch.tsv")
    live = store.root / "stat_branch"
    live.mkdir(exist_ok=True)
    for name in ("OG3_stat.branch.tsv", "OG4_stat.branch.tsv", ".hidden"):
        (live / name).write_text("live\n")
    (live / "link").symlink_to(live / "OG3_stat.branch.tsv")
    expected = ["OG1_stat.branch.tsv", "OG3_stat.branch.tsv", "OG4_stat.branch.tsv"]
    reads = []
    read_index = module._index_json

    def counted(path):
        payload = read_index(path)
        reads.append(payload["subdir"])
        return payload

    monkeypatch.setattr(module, "_index_json", counted)
    with store.read_snapshot():
        assert store.file_names_once("stat_branch") == expected
        assert not store._subdir_archived
        assert sorted(reads) == ["stat.branch", "stat_branch"]

        assert store.artifact("stat.branch", "OG1.stat.branch.tsv") is not None
        assert store.file_names("mafft") == ["OG1_cds.aln.fasta"]
        warm = store._subdir_archived.copy()
        reads.clear()
        assert store.file_names_once("stat_branch") == expected
        assert store.file_names_once("mafft") == ["OG1_cds.aln.fasta"]
        assert reads == ["stat_branch"]
        assert store._subdir_archived.keys() == warm.keys()
        assert all(store._subdir_archived[key] is index for key, index in warm.items())
        for _ in range(2):
            assert store.file_names("stat_branch") == expected
        assert reads == ["stat_branch", "stat_branch"]


def test_summary_listing_validates_legacy_index_records(listing_cache_root):
    store = GeneFamilyOutputStore(listing_cache_root)
    index_name = store._load_index_catalog()["subdir_indexes"]["stat.branch"]
    path = store.archive_root / "index-by-subdir" / index_name
    payload = json.loads(path.read_text())
    payload["artifacts"]["stat.branch/OG1.stat.branch.tsv"]["member_name"] = "stat.branch/OG2.stat.branch.tsv"
    path.write_text(json.dumps(payload))

    with pytest.raises(ArchiveStoreError, match="member path mismatch"):
        store.file_names_once("stat_branch")
    assert not store._subdir_archived


def test_summary_listing_releases_only_its_own_map_on_error(listing_cache_root, monkeypatch):
    store = GeneFamilyOutputStore(listing_cache_root)
    original = store._archived_artifact_is_deleted

    def fail_during_listing(artifact):
        if artifact.subdir == "mafft":
            # An unrelated read while the temporary index is in use must survive.
            assert store.file_names("stat_branch")
            raise ValueError("listing failed")
        return original(artifact)

    monkeypatch.setattr(store, "_archived_artifact_is_deleted", fail_during_listing)
    with store.read_snapshot():
        with pytest.raises(ValueError, match="listing failed"):
            store.file_names_once("mafft")
        assert set(store._subdir_archived) == {"stat.branch", "stat_branch"}


@pytest.mark.parametrize("scoped", [False, True])
def test_summary_listing_keeps_family_indexes_without_subdirectory_lookup(listing_cache_root, scoped):
    store = GeneFamilyOutputStore(listing_cache_root, family_filter="OG1" if scoped else None)
    if not scoped:
        (store.archive_root / "index-catalog.json").unlink()
    with store.read_snapshot():
        assert store.file_names("mafft") == ["OG1_cds.aln.fasta"]
        archived = store._archived.copy()
        expected = ["OG1_stat.branch.tsv"] if scoped else [f"OG{i}_stat.branch.tsv" for i in (1, 2, 3)]
        assert store.file_names_once("stat_branch") == expected
        assert set(store._subdir_archived) == (set() if scoped else {"mafft"})
        assert archived and all(store._archived[key] is value for key, value in archived.items())
        assert store.file_names("stat_branch") == expected


def test_query_addition_uses_visible_parts_until_refinalized(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    finalize_archives(root, "query2family", family_ids)
    original_base = (root / "mafft.zip").read_bytes()

    (query_dir / "B").write_text("geneB\n", encoding="utf-8")
    _write_family_outputs(root, "B", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    assert (root / "mafft.zip").read_bytes() == original_base
    parts = list((root / "archives" / "mafft").glob("mafft.part-*.zip"))
    assert len(parts) == 1
    store = GeneFamilyOutputStore(root)
    assert store.logical_exists("mafft/A_cds.aln.fa.gz")
    assert store.logical_exists("mafft/B_cds.aln.fa.gz")

    finalize_archives(root, "query2family", family_ids)
    assert not (root / "archives" / "mafft").exists()
    with zipfile.ZipFile(root / "mafft.zip") as archive:
        assert "mafft/A_cds.aln.fa.gz" in archive.namelist()
        assert "mafft/B_cds.aln.fa.gz" in archive.namelist()
    GeneFamilyOutputStore(root).verify()


def test_finalize_refuses_to_replace_an_unrelated_zip(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    with zipfile.ZipFile(root / "mafft.zip", "w") as archive:
        archive.writestr("unrelated.txt", "keep me")

    with pytest.raises(ArchiveStoreError, match="unrelated ZIP"):
        finalize_archives(root, "query2family", family_ids)

    with zipfile.ZipFile(root / "mafft.zip") as archive:
        assert archive.read("unrelated.txt") == b"keep me"


def test_archive_completed_cli_auto_finalizes_a_finished_orthogroup_run(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        "Orthogroup\tTotal\nOG0000001\t1\n",
        encoding="utf-8",
    )
    _write_family_outputs(root, "OG0000001", complete=True)
    args = build_parser().parse_args(
        [
            "archive-completed",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
        ]
    )

    assert run_cli(args) == 0
    assert (root / "mafft.zip").is_file()
    assert not (root / "archives" / "mafft").exists()
    GeneFamilyOutputStore(root).verify()


def test_migrate_layout_moves_legacy_payload_and_preserves_logical_view(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    legacy = root / ".gg_archives"
    (root / ".gg_store").rename(legacy)
    for shard_dir in sorted((root / "archives").iterdir()):
        shard_dir.rename(legacy / shard_dir.name)
    (root / "archives").rmdir()
    GeneFamilyOutputStore(root).verify()

    moved = migrate_archive_layout(root)

    assert moved
    assert not legacy.exists()
    assert (root / ".gg_store").is_dir()
    assert list((root / "archives" / "mafft").glob("mafft.part-*.zip"))
    assert GeneFamilyOutputStore(root).logical_exists("mafft/A_cds.aln.fa.gz")
    GeneFamilyOutputStore(root).verify()


def test_live_file_overrides_archive_and_delete_uses_tombstone(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    live_path = root / "stat_branch" / "A_stat.branch.tsv"
    live_path.parent.mkdir(parents=True, exist_ok=True)
    live_path.write_text("new-live-version\n", encoding="utf-8")
    store = GeneFamilyOutputStore(root)
    with store.open_binary("stat_branch", live_path.name) as handle:
        assert handle.read() == b"new-live-version\n"

    store.delete("stat_branch/A_stat.branch.tsv")
    refreshed = GeneFamilyOutputStore(root)
    assert not refreshed.logical_exists("stat_branch/A_stat.branch.tsv")

    refreshed.undelete("stat_branch/A_stat.branch.tsv")
    restored_store = GeneFamilyOutputStore(root)
    assert restored_store.logical_exists("stat_branch/A_stat.branch.tsv")


def test_tombstone_log_is_compacted_to_latest_records(tmp_path: Path, monkeypatch):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    monkeypatch.setattr(output_store_module, "TOMBSTONE_LOG_COMPACT_BYTES", 1)
    store = GeneFamilyOutputStore(root)
    logical_path = "stat_branch/OG0000001_stat.branch.tsv"
    store.delete(logical_path)
    store.undelete(logical_path)
    store.delete(logical_path)

    lines = (
        root / ".gg_store" / "tombstones.jsonl"
    ).read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    assert '"operation":"delete"' in lines[0]


def test_materialize_family_restores_only_requested_family(tmp_path: Path):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        "Orthogroup\tTotal\nHOG0000001\t1\nHOG0000002\t1\n",
        encoding="utf-8",
    )
    _write_family_outputs(root, "HOG0000001", complete=True)
    _write_family_outputs(root, "HOG0000002", complete=True)
    family_ids, family_from_name = family_context("orthogroup", genecount=genecount)
    archive_completed_outputs(root, "orthogroup", family_ids, family_from_name)

    store = GeneFamilyOutputStore(root)
    restored = store.materialize_family("HOG0000001", family_from_name)

    assert restored
    assert (root / "mafft" / "HOG0000001_cds.aln.fa.gz").is_file()
    assert not (root / "mafft" / "HOG0000002_cds.aln.fa.gz").exists()


def test_materialize_family_never_stats_unselected_live_files(tmp_path: Path, monkeypatch):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    unrelated = root / "artifact_provenance" / "OG0000002.generax_ufboot.json"
    shared_lock = root / "parameters" / "undated_species_tree.pruned.nwk.lock"
    for path in (unrelated, shared_lock):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("concurrent producer metadata\n", encoding="utf-8")
    original_stat = Path.stat

    def fail_if_unselected(path, *args, **kwargs):
        if path in (unrelated, shared_lock):
            raise FileNotFoundError("unselected metadata disappeared concurrently")
        return original_stat(path, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", fail_if_unselected)
    original_lstat = Path.lstat

    def fail_if_unselected_lstat(path, *args, **kwargs):
        if path in (unrelated, shared_lock):
            raise FileNotFoundError("unselected metadata disappeared concurrently")
        return original_lstat(path, *args, **kwargs)

    monkeypatch.setattr(Path, "lstat", fail_if_unselected_lstat)
    destination = tmp_path / "selected"
    restored = GeneFamilyOutputStore(root).materialize_family(
        "OG0000001", orthogroup_id_from_name, destination_root=destination
    )

    assert len(restored) == 4
    assert (destination / "stat_branch" / "OG0000001_stat.branch.tsv").is_file()


def test_materialize_family_does_not_hide_selected_source_errors(tmp_path: Path, monkeypatch):
    root = tmp_path / "orthogroup"
    paths = _write_family_outputs(root, "OG0000001", complete=True)
    original_lstat = Path.lstat

    def fail_selected(path, *args, **kwargs):
        if path == paths["stat_branch"]:
            raise OSError("selected artifact is unreadable")
        return original_lstat(path, *args, **kwargs)

    # Fail the source metadata read even when directory enumeration supplies
    # its file type without a separate stat call.
    monkeypatch.setattr(Path, "lstat", fail_selected)
    with pytest.raises(OSError, match="selected artifact is unreadable"):
        GeneFamilyOutputStore(root).materialize_family(
            "OG0000001", orthogroup_id_from_name, destination_root=tmp_path / "selected"
        )


def test_materialize_family_preserves_archive_record_family_identity(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(root, "orthogroup", ["OG0000001"], orthogroup_id_from_name)
    # The index is authoritative even if the caller cannot infer an archived name.
    restored = GeneFamilyOutputStore(root).materialize_family(
        "OG0000001", lambda _name: None, destination_root=tmp_path / "selected"
    )

    assert len(restored) == 4


def test_materialize_family_cli_does_not_require_full_family_catalog(tmp_path: Path):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text("Orthogroup\tTotal\nHOG0000001\t1\n", encoding="utf-8")
    _write_family_outputs(root, "HOG0000001", complete=True)
    family_ids, family_from_name = family_context("orthogroup", genecount=genecount)
    archive_completed_outputs(root, "orthogroup", family_ids, family_from_name)
    destination = tmp_path / "selected"

    assert run_cli(
        SimpleNamespace(
            command="materialize-family",
            root=root,
            mode="orthogroup",
            family_id="HOG0000001",
            destination_root=destination,
            subdirs="stat_branch",
        )
    ) == 0

    assert (destination / "stat_branch" / "HOG0000001_stat.branch.tsv").is_file()


def test_materialize_families_cli_restores_selected_subdir_in_one_pass(tmp_path: Path):
    root = tmp_path / "orthogroup"
    for family_id in ("OG0000001", "OG0000002", "OG0000003"):
        _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001", "OG0000002", "OG0000003"],
        lambda name: name.split("_", 1)[0],
    )
    family_id_file = tmp_path / "selected.txt"
    family_id_file.write_text("OG0000001\nOG0000003\n", encoding="utf-8")
    destination = tmp_path / "selected"

    assert run_cli(
        SimpleNamespace(
            command="materialize-families",
            root=root,
            mode="orthogroup",
            query_dir=None,
            family_id_file=family_id_file,
            destination_root=destination,
            subdirs="mafft",
        )
    ) == 0

    assert (destination / "mafft" / "OG0000001_cds.aln.fa.gz").is_file()
    assert not (destination / "mafft" / "OG0000002_cds.aln.fa.gz").exists()
    assert (destination / "mafft" / "OG0000003_cds.aln.fa.gz").is_file()


def test_materialize_families_opens_each_source_shard_once(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    family_ids = {"OG0000001", "OG0000002", "OG0000003"}
    for family_id in sorted(family_ids):
        _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        sorted(family_ids),
        orthogroup_id_from_name,
    )
    original_zip_file = output_store_module.zipfile.ZipFile
    opened = []

    def observed_zip_file(path, *args, **kwargs):
        opened.append(Path(path))
        return original_zip_file(path, *args, **kwargs)

    monkeypatch.setattr(output_store_module.zipfile, "ZipFile", observed_zip_file)
    destination = tmp_path / "selected"
    restored = GeneFamilyOutputStore(root).materialize_families(
        family_ids,
        orthogroup_id_from_name,
        destination_root=destination,
        subdirs={"mafft"},
    )

    assert len(restored) == 3
    assert len(opened) == 1


def test_verify_rejects_directly_modified_zip(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    zip_path = next((root / "archives").glob("*/*.zip"))

    with zipfile.ZipFile(zip_path, "a") as archive:
        archive.writestr("manually-added.txt", "unsupported")

    with pytest.raises(ArchiveStoreError, match="differs from its manifest"):
        GeneFamilyOutputStore(root).verify()


def test_quick_verify_skips_payload_while_deep_verify_detects_corruption(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    path = root / "mafft" / f"{family_id}_cds.aln.fasta"
    path.parent.mkdir(parents=True)
    path.write_bytes(b"0123456789" * 1000)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
        include_incomplete=True,
        compression="store",
    )
    zip_path = next((root / "archives").glob("*/*.zip"))
    with zipfile.ZipFile(zip_path) as archive:
        info = archive.getinfo(f"mafft/{path.name}")
    with zip_path.open("r+b") as handle:
        handle.seek(info.header_offset + 26)
        name_length, extra_length = struct.unpack("<HH", handle.read(4))
        data_offset = info.header_offset + 30 + name_length + extra_length
        handle.seek(data_offset + 10)
        original = handle.read(1)
        handle.seek(data_offset + 10)
        handle.write(bytes([original[0] ^ 0xFF]))

    assert GeneFamilyOutputStore(root).verify(deep=False) == [zip_path]
    with pytest.raises(ArchiveStoreError, match="CRC|SHA256"):
        GeneFamilyOutputStore(root).verify(deep=True)


def test_raw_to_zip_quota_preflight_leaves_raw_untouched(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    path = root / "mafft" / f"{family_id}_cds.aln.fasta"
    path.parent.mkdir(parents=True)
    path.write_text(">a\nATG\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="Insufficient temporary space"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            [family_id],
            orthogroup_id_from_name,
            available_bytes=0,
        )

    assert path.is_file()
    assert not (root / ".gg_store").exists()
    assert not list(root.glob("**/*.zip"))


def test_zip_to_raw_quota_preflight_leaves_zip_untouched(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    path = root / "mafft" / f"{family_id}_cds.aln.fasta"
    path.parent.mkdir(parents=True)
    path.write_text(">a\nATG\n", encoding="utf-8")
    convert_storage_to_zip(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
    )

    with pytest.raises(ArchiveStoreError, match="ZIP-to-raw"):
        convert_storage_to_raw(
            root,
            "orthogroup",
            available_bytes=0,
        )

    assert not (root / "mafft").exists()
    assert (root / "mafft.zip").is_file()
    assert storage_conversion_status(root)["conversion"] == "idle"
    GeneFamilyOutputStore(root).verify(deep=True)


def test_final_zip_byte_limit_also_bounds_named_part_payloads(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_ids = ["OG0000001", "OG0000002", "OG0000003"]
    for family_id in family_ids:
        path = root / "mafft" / f"{family_id}_cds.aln.fasta"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"12345678")

    result = convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        orthogroup_id_from_name,
        max_final_zip_bytes=10,
    )

    assert result["split_zip_subdirs"] == "mafft"
    assert not (root / "mafft.zip").exists()
    parts = sorted((root / "archives" / "mafft").glob("mafft.part-*.zip"))
    assert len(parts) == 3
    for part in parts:
        with zipfile.ZipFile(part) as archive:
            manifest = json.loads(archive.read(MANIFEST_MEMBER))
        assert sum(int(member["size"]) for member in manifest["members"]) <= 10


def test_zip_conversion_splits_preexisting_oversized_final_zip(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_ids = ["OG0000001", "OG0000002", "OG0000003"]
    for family_id in family_ids:
        path = root / "mafft" / f"{family_id}_cds.aln.fasta"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"12345678")

    convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        orthogroup_id_from_name,
    )
    final_zip = root / "mafft.zip"
    assert final_zip.is_file()

    result = convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        orthogroup_id_from_name,
        max_final_zip_bytes=10,
    )

    assert result["split_zip_subdirs"] == "mafft"
    assert not final_zip.exists()
    parts = sorted((root / "archives" / "mafft").glob("mafft.part-*.zip"))
    assert len(parts) == 3
    assert GeneFamilyOutputStore(root).verify(deep=True) == parts


def test_storage_status_json_output_is_machine_readable(tmp_path: Path, capsys):
    root = tmp_path / "orthogroup"
    path = root / "mafft" / "OG0000001_cds.aln.fasta"
    path.parent.mkdir(parents=True)
    path.write_text(">a\nATG\n", encoding="utf-8")
    args = build_parser().parse_args(
        [
            "storage-status",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--json",
        ]
    )

    assert run_cli(args) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["storage"] == "raw"
    assert payload["owned_live_files"] == 0


def test_repeated_member_reads_reuse_one_zip_reader_per_thread(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    for family_id in ("OG0000001", "OG0000002"):
        _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001", "OG0000002"],
        orthogroup_id_from_name,
    )
    store = GeneFamilyOutputStore(root)
    assert len(store.file_names("mafft")) == 2

    original_zip_file = output_store_module.zipfile.ZipFile
    opened = []

    def observed_zip_file(path, *args, **kwargs):
        opened.append(Path(path))
        return original_zip_file(path, *args, **kwargs)

    monkeypatch.setattr(output_store_module.zipfile, "ZipFile", observed_zip_file)
    for family_id in ("OG0000001", "OG0000002"):
        with store.open_binary(
            "mafft",
            f"{family_id}_cds.aln.fa.gz",
        ) as handle:
            assert handle.read()

    assert len(opened) == 1
    assert opened[0].parent == root / "archives" / "mafft"


def test_verify_streams_each_manifest_once_without_testzip(
    tmp_path: Path,
    monkeypatch,
):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    store = GeneFamilyOutputStore(root)
    original_read_manifest = store._read_manifest

    class SinglePassMembers(list):
        iterated = False

        def __iter__(self):
            if self.iterated:
                raise AssertionError("manifest members were iterated more than once")
            self.iterated = True
            return super().__iter__()

    def read_manifest_once(zip_path):
        manifest = original_read_manifest(zip_path)
        manifest["members"] = SinglePassMembers(manifest["members"])
        return manifest

    monkeypatch.setattr(store, "_read_manifest", read_manifest_once)
    monkeypatch.setattr(
        zipfile.ZipFile,
        "testzip",
        lambda self: (_ for _ in ()).throw(AssertionError("testzip was called")),
    )

    assert store.verify()


def test_post_write_crc_verification_rejects_corrupt_member(tmp_path: Path):
    zip_path = tmp_path / "corrupt.zip"
    member_name = "stat_tree/OG0000001_stat.tree.tsv"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_STORED) as archive:
        archive.writestr(member_name, b"original payload")

    with zipfile.ZipFile(zip_path, "r") as archive:
        info = archive.getinfo(member_name)
        data_offset = (
            info.header_offset
            + 30
            + len(info.filename.encode("utf-8"))
            + len(info.extra)
        )
    with zip_path.open("r+b") as handle:
        handle.seek(data_offset)
        original = handle.read(1)
        handle.seek(data_offset)
        handle.write(bytes([original[0] ^ 0xFF]))

    with pytest.raises(ArchiveStoreError, match="CRC verification failed"):
        _verify_zip_crc(zip_path)


def test_list_cli_reports_live_override_and_archived_members(tmp_path: Path, capsys):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    live = root / "stat_branch" / "A_stat.branch.tsv"
    live.parent.mkdir(parents=True)
    live.write_text("replacement\n", encoding="utf-8")

    assert run_cli(SimpleNamespace(command="list", root=root, subdir="stat_branch")) == 0

    fields = capsys.readouterr().out.strip().split("\t")
    assert fields[0] == "stat_branch/A_stat.branch.tsv"
    assert fields[1] == str(len("replacement\n"))
    assert fields[2] == "live"

    assert run_cli(
        SimpleNamespace(
            command="has-files",
            root=root,
            subdir="stat_branch",
            suffix="_stat.branch.tsv",
        )
    ) == 0


def test_materialize_preserves_source_mtime_for_staleness_checks(tmp_path: Path):
    root = tmp_path / "orthogroup"
    paths = _write_family_outputs(root, "OG0000001", complete=True)
    source_mtime_ns = paths["stat_branch"].stat().st_mtime_ns

    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    time.sleep(0.01)
    restored = GeneFamilyOutputStore(
        root,
        family_filter="OG0000001",
    ).materialize("stat_branch", "OG0000001_stat.branch.tsv")

    assert restored.stat().st_mtime_ns == source_mtime_ns


def test_explicit_complete_state_allows_archive_without_optional_tree_outputs(tmp_path: Path):
    root = tmp_path / "orthogroup"
    mafft = root / "mafft" / "OG0000001_cds.aln.fa.gz"
    mafft.parent.mkdir(parents=True)
    mafft.write_bytes(b"alignment")
    store = GeneFamilyOutputStore(root, family_filter="OG0000001")
    store.mark_family_state("OG0000001", "running", "run-1")

    assert archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    ) == []
    assert mafft.is_file()

    GeneFamilyOutputStore(root, family_filter="OG0000001").mark_family_state(
        "OG0000001",
        "complete",
        "run-1",
    )
    assert archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    assert not mafft.exists()


def test_stale_run_cannot_overwrite_newer_family_state(tmp_path: Path):
    root = tmp_path / "orthogroup"
    store = GeneFamilyOutputStore(root, family_filter="OG0000001")
    assert store.mark_family_state("OG0000001", "running", "older")
    assert store.mark_family_state("OG0000001", "running", "newer")
    assert not store.mark_family_state("OG0000001", "failed", "older")
    assert store.family_state("OG0000001") == "running"
    assert store.mark_family_state("OG0000001", "complete", "newer")
    assert not store.mark_family_state("OG0000001", "complete", "older")
    assert store.family_state("OG0000001") == "complete"


def test_family_filtered_store_refreshes_current_state(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    existing = GeneFamilyOutputStore(root, family_filter=family_id)
    assert existing.mark_family_state(family_id, "complete", "first")
    assert existing.family_state(family_id) == "complete"

    assert GeneFamilyOutputStore(
        root,
        family_filter=family_id,
    ).mark_family_state(family_id, "running", "second")

    assert existing.family_state(family_id) == "running"


def test_active_family_shared_lock_prevents_nonblocking_archive(tmp_path: Path):
    root = tmp_path / "orthogroup"
    paths = _write_family_outputs(root, "OG0000001", complete=True)
    archive_root = root / ".gg_store"
    lock_path = family_lock_path(archive_root, "OG0000001")
    lock_path.parent.mkdir(parents=True)
    token = acquire(lock_path, exclusive=False)
    try:
        assert archive_completed_outputs(
            root,
            "orthogroup",
            ["OG0000001"],
            lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
            nonblocking=True,
        ) == []
        assert paths["stat_branch"].is_file()
    finally:
        release(lock_path, token, exclusive=False)


def test_bucket_lock_does_not_depend_on_node_local_flock(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    monkeypatch.setattr(fcntl, "flock", lambda *_: None)
    path = tmp_path / "locks" / "00.lock"
    with output_store_module._bucket_lock(path, exclusive=False) as shared:
        assert shared
        with output_store_module._bucket_lock(path, exclusive=True, nonblocking=True) as writer:
            assert not writer


def test_active_family_does_not_block_archiving_an_unrelated_family(tmp_path: Path):
    root = tmp_path / "orthogroup"
    active_family = "OG0000001"
    completed_family = "OG0000002"
    while family_lock_path(
        root / ".gg_store",
        active_family,
    ) == family_lock_path(root / ".gg_store", completed_family):
        completed_family = f"OG{int(completed_family[2:]) + 1:07d}"
    active_paths = _write_family_outputs(root, active_family, complete=True)
    completed_paths = _write_family_outputs(root, completed_family, complete=True)
    archive_root = root / ".gg_store"
    lock_path = family_lock_path(archive_root, active_family)
    lock_path.parent.mkdir(parents=True)
    token = acquire(lock_path, exclusive=False)
    try:
        archived = archive_completed_outputs(
            root,
            "orthogroup",
            [active_family, completed_family],
            lambda name: name.split("_", 1)[0],
            nonblocking=True,
        )
    finally:
        release(lock_path, token, exclusive=False)

    assert archived
    assert active_paths["stat_branch"].is_file()
    assert not completed_paths["stat_branch"].exists()
    store = GeneFamilyOutputStore(root)
    assert store.logical_exists(
        f"stat_branch/{completed_family}_stat.branch.tsv"
    )


def test_managed_delete_waits_for_the_active_family_lock(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    live_path = root / "stat_branch" / f"{family_id}_stat.branch.tsv"
    live_path.parent.mkdir(parents=True)
    live_path.write_text("active output\n", encoding="utf-8")
    lock_path = family_lock_path(root / ".gg_store", family_id)
    lock_path.parent.mkdir(parents=True)
    token = acquire(lock_path, exclusive=False)
    started = threading.Event()
    finished = threading.Event()
    failures = []

    def delete_in_thread():
        started.set()
        try:
            GeneFamilyOutputStore(root).delete(
                f"stat_branch/{live_path.name}",
                family_id=family_id,
            )
        except Exception as exc:  # pragma: no cover - asserted below
            failures.append(exc)
        finally:
            finished.set()

    worker = threading.Thread(target=delete_in_thread)
    worker.start()
    assert started.wait(timeout=1)
    time.sleep(0.05)
    assert not finished.is_set()
    assert live_path.is_file()
    release(lock_path, token, exclusive=False)
    worker.join(timeout=2)

    assert finished.is_set()
    assert failures == []
    assert not live_path.exists()


@pytest.mark.parametrize("operation", ["delete", "undelete", "restore"])
def test_managed_query_operation_requires_unknown_family_id(
    tmp_path: Path,
    operation: str,
):
    root = tmp_path / "query2family"
    logical_path = "stat_branch/query_name_stat.branch.tsv"
    live_path = root / logical_path
    live_path.parent.mkdir(parents=True)
    live_path.write_text("manual output\n", encoding="utf-8")
    store = GeneFamilyOutputStore(root)

    with pytest.raises(ArchiveStoreError, match="supply --family-id explicitly"):
        getattr(store, operation)(logical_path)

    assert live_path.is_file()


def test_managed_query_delete_accepts_explicit_unknown_family_id(tmp_path: Path):
    root = tmp_path / "query2family"
    logical_path = "stat_branch/query_name_stat.branch.tsv"
    live_path = root / logical_path
    live_path.parent.mkdir(parents=True)
    live_path.write_text("manual output\n", encoding="utf-8")

    GeneFamilyOutputStore(root).delete(
        logical_path,
        family_id="query_name",
    )

    assert not live_path.exists()
    assert not GeneFamilyOutputStore(root).logical_exists(logical_path)


def test_managed_query_delete_rejects_explicit_id_that_does_not_match_filename(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    logical_path = "stat_branch/query_name_stat.branch.tsv"
    live_path = root / logical_path
    live_path.parent.mkdir(parents=True)
    live_path.write_text("manual output\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="does not match the logical filename"):
        GeneFamilyOutputStore(root).delete(
            logical_path,
            family_id="another_family",
        )

    assert live_path.is_file()


@pytest.mark.parametrize("operation", ["delete", "undelete", "restore"])
def test_managed_operation_rejects_family_id_different_from_archive_metadata(
    tmp_path: Path,
    operation: str,
):
    root = tmp_path / "query2family"
    family_id = "query_name"
    logical_path = f"stat_branch/{family_id}_stat.branch.tsv"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "query2family",
        [family_id],
        lambda name: family_id if name.startswith(family_id + "_") else None,
        include_incomplete=True,
    )
    store = GeneFamilyOutputStore(root)

    with pytest.raises(ArchiveStoreError, match="differs from the inferred family ID"):
        getattr(store, operation)(logical_path, family_id="another_family")

    assert GeneFamilyOutputStore(root).logical_exists(logical_path)


def test_active_store_reader_prevents_nonblocking_archive(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    next_path = root / "mafft" / "OG0000002_cds.aln.fa.gz"
    next_path.parent.mkdir(parents=True, exist_ok=True)
    next_path.write_bytes(b"next")
    GeneFamilyOutputStore(root, family_filter="OG0000002").mark_family_state(
        "OG0000002",
        "complete",
        "",
    )

    store = GeneFamilyOutputStore(root, family_filter="OG0000001")
    with store.open_binary("mafft", "OG0000001_cds.aln.fa.gz") as handle:
        assert handle.read()
        assert archive_completed_outputs(
            root,
            "orthogroup",
            ["OG0000002"],
            lambda name: "OG0000002" if name.startswith("OG0000002_") else None,
            nonblocking=True,
        ) == []
        assert next_path.is_file()

    assert archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000002"],
        lambda name: "OG0000002" if name.startswith("OG0000002_") else None,
        nonblocking=True,
    )


def test_nonblocking_archive_family_does_not_wait_to_refresh_status(
    tmp_path: Path,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    args = build_parser().parse_args(
        [
            "archive-family",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--family-id",
            family_id,
            "--nonblocking",
        ]
    )

    archive_root = root / ".gg_store"
    with output_store_module.producer_quiescence_lock(archive_root) as acquired:
        assert acquired
        started = time.monotonic()
        assert run_cli(args) == 0
        elapsed = time.monotonic() - started

    assert elapsed < 1
    assert not (root / "ARCHIVE_STATUS.tsv").exists()


def test_query_prefix_family_metadata_prevents_cross_family_materialization(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "q").write_text("short\n", encoding="utf-8")
    (query_dir / "q_long").write_text("long\n", encoding="utf-8")
    _write_family_outputs(root, "q_long", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    destination = tmp_path / "selected"
    restored = GeneFamilyOutputStore(root, family_filter="q").materialize_family(
        "q",
        lambda name: "q" if name == "q" or name.startswith(("q_", "q.")) else None,
        destination_root=destination,
    )

    assert restored == []
    assert not destination.exists()


def test_incremental_archives_are_compacted_to_bounded_shard_count(tmp_path: Path):
    root = tmp_path / "orthogroup"
    subdirs = {
        "stat_branch": "_stat.branch.tsv",
        "stat_tree": "_stat.tree.tsv",
        "tree_plot": "_tree_plot.pdf",
        "mafft": "_cds.aln.fa.gz",
    }
    for index in range(20):
        family_id = f"OG{index:07d}"
        for subdir, suffix in subdirs.items():
            path = root / subdir / f"{family_id}{suffix}"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"x")
        archive_completed_outputs(
            root,
            "orthogroup",
            [family_id],
            lambda name, family_id=family_id: (
                family_id if name.startswith(f"{family_id}_") else None
            ),
        )

    shard_count = len(list((root / "archives").glob("*/*.zip")))
    assert shard_count <= len(subdirs) * (MAX_REFERENCED_SHARDS_PER_SUBDIR - 1)
    assert sum(
        len(GeneFamilyOutputStore(root).file_names(subdir))
        for subdir in subdirs
    ) == 20 * len(subdirs)


def test_required_multi_shard_store_allows_only_bounded_fragmentation(tmp_path: Path):
    root = tmp_path / "orthogroup"
    for index in range(30):
        family_id = f"OG{index:07d}"
        path = root / "mafft" / f"{family_id}_cds.aln.fa.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(family_id.encode("utf-8"))
        store = GeneFamilyOutputStore(root, family_filter=family_id)
        store.mark_family_state(family_id, "complete", "")
        archive_completed_outputs(
            root,
            "orthogroup",
            [family_id],
            lambda name, family_id=family_id: (
                family_id if name.startswith(f"{family_id}_") else None
            ),
            max_files_per_shard=2,
        )

    shard_count = len(list((root / "archives" / "mafft").glob("*.zip")))
    minimum_shards = 15
    assert minimum_shards <= shard_count <= (
        minimum_shards + MAX_REFERENCED_SHARDS_PER_SUBDIR - 1
    )
    assert len(GeneFamilyOutputStore(root).file_names("mafft")) == 30


def test_family_scoped_parameters_are_archived(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    parameter = root / "parameters" / "OG0000001_species_genetic_code.resolved.tsv"
    parameter.parent.mkdir(parents=True)
    parameter.write_text("species\tcode\n", encoding="utf-8")

    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )

    assert not parameter.exists()
    assert GeneFamilyOutputStore(root).logical_exists(
        "parameters/OG0000001_species_genetic_code.resolved.tsv"
    )


def test_export_current_applies_live_overrides_and_tombstones(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    store = GeneFamilyOutputStore(root)
    store.delete("tree_plot/A_tree_plot.pdf")
    live = root / "stat_branch" / "A_stat.branch.tsv"
    live.parent.mkdir(parents=True, exist_ok=True)
    live.write_text("replacement\n", encoding="utf-8")

    destination = tmp_path / "export"
    store = GeneFamilyOutputStore(root)
    store.materialize_all(destination)

    assert (destination / "stat_branch" / "A_stat.branch.tsv").read_text(
        encoding="utf-8"
    ) == "replacement\n"
    assert not (destination / "tree_plot" / "A_tree_plot.pdf").exists()


def test_export_current_cli_requires_a_clean_destination(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    destination = tmp_path / "export"
    destination.mkdir()
    (destination / "stale.txt").write_text("stale", encoding="utf-8")

    with pytest.raises(ValueError, match="absent or empty"):
        run_cli(
            SimpleNamespace(
                command="export-current",
                root=root,
                destination_root=destination,
            )
        )


def test_verify_rejects_index_reference_to_missing_zip(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    zip_path = next((root / "archives").glob("*/*.zip"))
    zip_path.unlink()

    with pytest.raises(ArchiveStoreError, match="references a missing ZIP"):
        GeneFamilyOutputStore(root).verify()


def test_verify_rejects_manifest_members_missing_from_index(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    for index_path in (root / ".gg_store" / "index").glob("*.json"):
        index_path.unlink()

    with pytest.raises(ArchiveStoreError, match="absent from the archive index"):
        GeneFamilyOutputStore(root).verify()


def test_failed_restore_preserves_prior_logical_deletion(tmp_path: Path):
    root = tmp_path / "orthogroup"
    _write_family_outputs(root, "OG0000001", complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        ["OG0000001"],
        lambda name: "OG0000001" if name.startswith("OG0000001_") else None,
    )
    logical_path = "stat_branch/OG0000001_stat.branch.tsv"
    store = GeneFamilyOutputStore(root)
    store.delete(logical_path)
    zip_path = next((root / "archives").glob("stat_branch/*.zip"))
    zip_path.unlink()

    with pytest.raises(FileNotFoundError):
        GeneFamilyOutputStore(root).restore(logical_path)
    assert not GeneFamilyOutputStore(root).logical_exists(logical_path)


def test_stale_tmp_cleanup_removes_only_old_task_directories(tmp_path: Path):
    root = tmp_path / "orthogroup"
    old_dir = root / "tmp" / "1_OG0000001"
    recent_dir = root / "tmp" / "2_OG0000002"
    old_file = old_dir / "work.txt"
    recent_file = recent_dir / "work.txt"
    old_file.parent.mkdir(parents=True)
    recent_file.parent.mkdir(parents=True)
    old_file.write_text("old", encoding="utf-8")
    recent_file.write_text("recent", encoding="utf-8")
    old_ns = time.time_ns() - 10 * 86400 * 1_000_000_000
    os.utime(old_file, ns=(old_ns, old_ns))
    os.utime(old_dir, ns=(old_ns, old_ns))

    removed = cleanup_stale_tmp(root, older_than_days=7)

    assert removed == [old_dir]
    assert not old_dir.exists()
    assert recent_dir.is_dir()


def test_stale_tmp_cleanup_skips_only_the_active_family(tmp_path: Path):
    root = tmp_path / "orthogroup"
    unrelated_family = "OG0000002"
    while family_lock_path(
        root / ".gg_store",
        "OG0000001",
    ) == family_lock_path(root / ".gg_store", unrelated_family):
        unrelated_family = f"OG{int(unrelated_family[2:]) + 1:07d}"
    old_dir = root / "tmp" / "1_OG0000001"
    unrelated_dir = root / "tmp" / f"2_{unrelated_family}"
    old_dir.mkdir(parents=True)
    unrelated_dir.mkdir(parents=True)
    old_ns = time.time_ns() - 10 * 86400 * 1_000_000_000
    os.utime(old_dir, ns=(old_ns, old_ns))
    os.utime(unrelated_dir, ns=(old_ns, old_ns))
    archive_root = root / ".gg_store"
    lock_path = family_lock_path(archive_root, "OG0000001")
    lock_path.parent.mkdir(parents=True)
    token = acquire(lock_path, exclusive=False)
    try:
        removed = cleanup_stale_tmp(
            root,
            older_than_days=7,
            nonblocking=True,
        )
        assert removed == [unrelated_dir]
        assert old_dir.is_dir()
        assert not unrelated_dir.exists()
    finally:
        release(lock_path, token, exclusive=False)


def test_tmp_cleanup_caps_failed_directories_and_ignores_manual_directories(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    for index in range(5):
        candidate = root / "tmp" / f"{index + 1}_OG{index:07d}"
        candidate.mkdir(parents=True)
        mtime_ns = time.time_ns() - (10 - index) * 1_000_000_000
        os.utime(candidate, ns=(mtime_ns, mtime_ns))
    manual = root / "tmp" / "manual-notes"
    manual.mkdir()
    old_ns = time.time_ns() - 30 * 86400 * 1_000_000_000
    os.utime(manual, ns=(old_ns, old_ns))

    removed = cleanup_stale_tmp(
        root,
        older_than_days=0,
        max_directories=2,
    )

    assert {path.name for path in removed} == {
        "1_OG0000000",
        "2_OG0000001",
        "3_OG0000002",
    }
    assert (root / "tmp" / "4_OG0000003").is_dir()
    assert (root / "tmp" / "5_OG0000004").is_dir()
    assert manual.is_dir()


def test_materialization_receipt_removes_only_unchanged_archived_inputs(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    receipt = root / "tmp" / f"1_{family_id}" / ".gg_materialized.jsonl"

    restored = GeneFamilyOutputStore(root, family_filter=family_id).materialize_family(
        family_id,
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
        receipt_path=receipt,
        run_token="run-1",
    )
    modified = root / "stat_branch" / f"{family_id}_stat.branch.tsv"
    modified.write_text("new failed-run output\n", encoding="utf-8")

    removed = cleanup_materialization_receipt(receipt)

    assert modified.is_file()
    assert modified not in removed
    assert not receipt.exists()
    assert all(
        not path.exists()
        for path in restored
        if path != modified
    )


def test_materialization_receipt_cleans_all_unchanged_inputs(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    receipt = root / "tmp" / f"1_{family_id}" / ".gg_materialized.jsonl"
    restored = GeneFamilyOutputStore(root, family_filter=family_id).materialize_family(
        family_id,
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
        receipt_path=receipt,
    )

    assert cleanup_materialization_receipt(receipt) == restored
    assert not receipt.exists()
    assert all(not path.exists() for path in restored)


def test_receipt_is_durable_before_materialization_begins(
    tmp_path: Path,
    monkeypatch,
):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    receipt = root / "tmp" / f"1_{family_id}" / ".gg_materialized.jsonl"
    store = GeneFamilyOutputStore(root, family_filter=family_id)

    def fail_materialize(*args, **kwargs):
        raise OSError("simulated materialization failure")

    monkeypatch.setattr(store, "materialize", fail_materialize)
    with pytest.raises(OSError, match="simulated materialization failure"):
        store.materialize_family(
            family_id,
            lambda name: family_id if name.startswith(f"{family_id}_") else None,
            receipt_path=receipt,
        )

    assert receipt.is_file()
    assert cleanup_materialization_receipt(receipt) == []
    assert not receipt.exists()


def test_existing_store_refreshes_after_archive_replacement(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    paths = _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    store = GeneFamilyOutputStore(root, family_filter=family_id)
    with store.open_binary("stat_branch", paths["stat_branch"].name) as handle:
        assert handle.read() == f"stat_branch:{family_id}\n".encode()

    replacement = root / "stat_branch" / paths["stat_branch"].name
    replacement.parent.mkdir(parents=True, exist_ok=True)
    replacement.write_bytes(b"replacement\n")
    GeneFamilyOutputStore(root, family_filter=family_id).mark_family_state(
        family_id,
        "complete",
    )
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )

    with store.open_binary("stat_branch", replacement.name) as handle:
        assert handle.read() == b"replacement\n"


def test_verify_allows_superseded_members_in_retained_shared_shards(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    rerun_family = "OG0000001"
    retained_family = "OG0000002"
    for family_id in (rerun_family, retained_family):
        _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [rerun_family, retained_family],
        orthogroup_id_from_name,
    )

    rerun_store = GeneFamilyOutputStore(root, family_filter=rerun_family)
    rerun_store.materialize_family(rerun_family, orthogroup_id_from_name)
    replacement = root / "stat_branch" / f"{rerun_family}_stat.branch.tsv"
    replacement.write_bytes(b"replacement-after-rerun\n")
    rerun_store.mark_family_state(rerun_family, "complete")
    archive_completed_outputs(
        root,
        "orthogroup",
        [rerun_family, retained_family],
        orthogroup_id_from_name,
    )

    store = GeneFamilyOutputStore(root)
    assert store.verify()
    with store.open_binary("stat_branch", replacement.name) as handle:
        assert handle.read() == b"replacement-after-rerun\n"
    with store.open_binary(
        "stat_branch",
        f"{retained_family}_stat.branch.tsv",
    ) as handle:
        assert handle.read() == f"stat_branch:{retained_family}\n".encode()

    logical_path = f"stat_branch/{rerun_family}_stat.branch.tsv"
    manifest_occurrences = 0
    for zip_path in (root / "archives" / "stat_branch").glob("*.zip"):
        with zipfile.ZipFile(zip_path) as archive:
            manifest = json.loads(archive.read(MANIFEST_MEMBER))
        manifest_occurrences += sum(
            member["logical_path"] == logical_path
            for member in manifest["members"]
        )
    assert manifest_occurrences == 2


def test_existing_store_refreshes_after_tombstone_change(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    logical_path = f"stat_branch/{family_id}_stat.branch.tsv"
    existing = GeneFamilyOutputStore(root)
    assert existing.logical_exists(logical_path)

    GeneFamilyOutputStore(root).delete(logical_path)

    assert not existing.logical_exists(logical_path)


def test_verify_rejects_an_unreferenced_duplicate_zip(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    source = next((root / "archives" / "mafft").glob("*.zip"))
    duplicate = source.with_name(f"orphan-{source.name}")
    shutil.copy2(source, duplicate)

    with pytest.raises(ArchiveStoreError, match="Unreferenced ZIP shards"):
        GeneFamilyOutputStore(root).verify()


def test_repair_rebuilds_missing_index_and_can_remove_orphans(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    source = next((root / "archives" / "mafft").glob("*.zip"))
    duplicate = source.with_name(f"orphan-{source.name}")
    shutil.copy2(source, duplicate)
    for index_path in (root / ".gg_store" / "index").glob("*.json"):
        index_path.unlink()

    orphaned = repair_archive_index(root, remove_orphans=True)

    assert len(orphaned) == 1
    assert not orphaned[0].exists()
    assert GeneFamilyOutputStore(root).verify()
    assert GeneFamilyOutputStore(root).logical_exists(
        f"mafft/{family_id}_cds.aln.fa.gz"
    )


def test_repair_preview_verifies_shards_without_writing_or_deleting(tmp_path: Path, capsys):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root, "orthogroup", [family_id],
        lambda name: family_id if name.startswith(f"{family_id}_") else None,
    )
    source = next((root / "archives" / "mafft").glob("*.zip"))
    duplicate = source.with_name(f"orphan-{source.name}")
    shutil.copy2(source, duplicate)
    for index_path in (root / ".gg_store" / "index").glob("*.json"):
        index_path.unlink()

    def snapshot():
        return {str(path.relative_to(root)): path.read_bytes()
                for path in root.rglob("*") if path.is_file()}

    before = snapshot()
    orphaned = repair_archive_index(root, remove_orphans=True, preview=True)
    assert len(orphaned) == 1
    assert snapshot() == before
    args = build_parser().parse_args(["repair", "--root", str(root), "--dry-run", "--remove-orphans",
                                      "--progress-interval", "0"])
    assert run_cli(args) == 0
    assert "would-remove-orphan" in capsys.readouterr().out
    assert snapshot() == before

    duplicate.write_bytes(b"broken central directory")
    damaged = snapshot()
    with pytest.raises(ArchiveStoreError):
        repair_archive_index(root, preview=True)
    assert snapshot() == damaged


def test_purge_physically_applies_tombstones_live_overrides_and_family_filter(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    retained_family = "OG0000001"
    dropped_family = "OG0000002"
    for family_id in (retained_family, dropped_family):
        _write_family_outputs(root, family_id, complete=True)
        GeneFamilyOutputStore(root, family_filter=family_id).mark_family_state(
            family_id,
            "complete",
        )
    archive_completed_outputs(
        root,
        "orthogroup",
        [retained_family, dropped_family],
        lambda name: name.split("_", 1)[0],
    )
    store = GeneFamilyOutputStore(root)
    deleted_path = f"stat_branch/{retained_family}_stat.branch.tsv"
    store.delete(deleted_path)
    live_override = root / "mafft" / f"{retained_family}_cds.aln.fa.gz"
    live_override.parent.mkdir(parents=True, exist_ok=True)
    live_override.write_bytes(b"manual replacement\n")

    purge_archives(
        root,
        "orthogroup",
        valid_family_ids={retained_family},
        family_from_name=lambda name: name.split("_", 1)[0],
    )

    refreshed = GeneFamilyOutputStore(root)
    assert not refreshed.logical_exists(deleted_path)
    with refreshed.open_binary("mafft", live_override.name) as handle:
        assert handle.read() == b"manual replacement\n"
    assert not refreshed.logical_exists(
        f"tree_plot/{dropped_family}_tree_plot.pdf"
    )
    assert GeneFamilyOutputStore(
        root,
        family_filter=retained_family,
    ).family_state(retained_family) == "complete"
    assert GeneFamilyOutputStore(
        root,
        family_filter=dropped_family,
    ).family_state(dropped_family) is None
    assert not (root / ".gg_store" / "tombstones.jsonl").exists()
    refreshed.verify()


def test_scoped_purge_removes_only_selected_payloads_and_keeps_other_tombstones(tmp_path: Path):
    root, family = tmp_path / "orthogroup", "OG0000001"
    _write_family_outputs(root, family, complete=True)
    convert_storage_to_zip(root, "orthogroup", [family], orthogroup_id_from_name)
    store = GeneFamilyOutputStore(root)
    store.delete(f"stat_branch/{family}_stat.branch.tsv", family_id=family)
    store.delete(f"mafft/{family}_cds.aln.fa.gz", family_id=family)
    archives = {p: p.read_bytes() for p in root.rglob("*.zip") if p.parent.name != "stat_branch" and p.name != "stat_branch.zip"}
    purge_archives(root, "orthogroup", subdirs={"stat_branch"})
    assert all(p.read_bytes() == content for p, content in archives.items())
    refreshed = GeneFamilyOutputStore(root)
    assert not refreshed.logical_exists(f"stat_branch/{family}_stat.branch.tsv")
    assert not refreshed.logical_exists(f"mafft/{family}_cds.aln.fa.gz")
    assert refreshed.logical_exists(f"stat_tree/{family}_stat.tree.tsv")
    assert (root / ".gg_store/tombstones.jsonl").is_file()
    assert not [p for p in root.rglob("*.zip") if p.parent.name == "stat_branch" or p.name == "stat_branch.zip"]
    with pytest.raises(ValueError, match="global catalogue"):
        purge_archives(root, "orthogroup", subdirs={"stat_tree"}, valid_family_ids={family})


def test_tmp_cleanup_enforces_total_byte_and_file_limits(tmp_path: Path):
    root = tmp_path / "orthogroup"
    candidates = []
    now_ns = time.time_ns()
    for index, size in enumerate((3, 4, 5), start=1):
        candidate = root / "tmp" / f"{index}_OG{index:07d}"
        candidate.mkdir(parents=True)
        (candidate / "work.bin").write_bytes(b"x" * size)
        mtime_ns = now_ns - (4 - index) * 1_000_000_000
        os.utime(candidate / "work.bin", ns=(mtime_ns, mtime_ns))
        os.utime(candidate, ns=(mtime_ns, mtime_ns))
        candidates.append(candidate)

    removed = cleanup_stale_tmp(
        root,
        older_than_days=0,
        max_bytes=8,
    )

    assert removed == [candidates[1]]
    assert candidates[0].is_dir()
    assert candidates[2].is_dir()

    removed = cleanup_stale_tmp(
        root,
        older_than_days=0,
        max_files=1,
    )
    assert removed == [candidates[0]]
    assert candidates[2].is_dir()


def test_family_states_use_bounded_bucketed_current_state_files(tmp_path: Path):
    root = tmp_path / "orthogroup"
    for index in range(300):
        family_id = f"OG{index:07d}"
        GeneFamilyOutputStore(root, family_filter=family_id).mark_family_state(
            family_id,
            "complete",
            f"run-{index}",
        )

    state_root = root / ".gg_store" / "family-state"
    assert (state_root / ".complete").is_file()
    assert 1 <= len(list(state_root.glob("*.json"))) <= 256
    assert not (root / ".gg_store" / "family-state.jsonl").exists()
    assert GeneFamilyOutputStore(
        root,
        family_filter="OG0000299",
    ).family_state("OG0000299") == "complete"


def test_query_catalog_addition_can_rebucket_existing_logical_members(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "q").write_text("short\n", encoding="utf-8")
    _write_family_outputs(root, "q_long", complete=True)
    GeneFamilyOutputStore(root, family_filter="q").mark_family_state(
        "q",
        "complete",
    )
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    (query_dir / "q_long").write_text("long\n", encoding="utf-8")
    _write_family_outputs(root, "q_long", complete=True)
    GeneFamilyOutputStore(root, family_filter="q_long").mark_family_state(
        "q_long",
        "complete",
    )
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    GeneFamilyOutputStore(root).verify()
    assert not GeneFamilyOutputStore(
        root,
        family_filter="q",
    ).logical_exists("stat_branch/q_long_stat.branch.tsv")
    assert GeneFamilyOutputStore(
        root,
        family_filter="q_long",
    ).logical_exists("stat_branch/q_long_stat.branch.tsv")


def test_interrupted_index_update_fails_closed_and_repair_recovers(
    tmp_path: Path,
    monkeypatch,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)

    original = GeneFamilyOutputStore._write_json_index_payload
    calls = 0

    def fail_during_denormalized_index_update(self, path, payload):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise OSError("simulated index update interruption")
        return original(self, path, payload)

    monkeypatch.setattr(
        GeneFamilyOutputStore,
        "_write_json_index_payload",
        fail_during_denormalized_index_update,
    )
    with pytest.raises(OSError, match="simulated index update interruption"):
        archive_completed_outputs(
            root,
            "query2family",
            family_ids,
            family_from_name,
        )

    marker = root / ".gg_store" / "index-update.pending"
    assert marker.is_file()
    assert paths["mafft"].is_file()
    with pytest.raises(ArchiveStoreError, match="interrupted archive index update"):
        GeneFamilyOutputStore(root).logical_exists("mafft/A_cds.aln.fa.gz")

    monkeypatch.setattr(
        GeneFamilyOutputStore,
        "_write_json_index_payload",
        original,
    )
    repair_archive_index(root)
    assert not marker.exists()
    repaired = GeneFamilyOutputStore(root)
    repaired.verify()
    assert repaired.logical_exists("mafft/A_cds.aln.fa.gz")


def test_verify_compares_family_and_subdirectory_index_views(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    archive_root = root / ".gg_store"
    catalog = json.loads(
        (archive_root / "index-catalog.json").read_text(encoding="utf-8")
    )
    subdir_index = (
        archive_root
        / "index-by-subdir"
        / catalog["subdir_indexes"]["stat_branch"]
    )
    payload = json.loads(subdir_index.read_text(encoding="utf-8"))
    payload["artifacts"].clear()
    subdir_index.write_text(json.dumps(payload) + "\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="Subdirectory index count differs"):
        GeneFamilyOutputStore(root).verify()

    repair_archive_index(root)
    GeneFamilyOutputStore(root).verify()


def test_invalid_family_bucket_record_is_not_silently_ignored(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    bucket_path = next((root / ".gg_store" / "index").glob("*.json"))
    payload = json.loads(bucket_path.read_text(encoding="utf-8"))
    logical_path = next(iter(payload["artifacts"]))
    payload["artifacts"][logical_path] = "invalid"
    bucket_path.write_text(json.dumps(payload) + "\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="invalid artifact record"):
        GeneFamilyOutputStore(root).verify()


def test_long_lived_unfiltered_store_refreshes_family_state(tmp_path: Path):
    root = tmp_path / "orthogroup"
    observer = GeneFamilyOutputStore(root)
    assert observer.family_state("OG0000001") is None

    writer = GeneFamilyOutputStore(root, family_filter="OG0000001")
    writer.mark_family_state("OG0000001", "complete", "run-1")

    assert observer.family_state("OG0000001") == "complete"


def test_symlinked_archive_root_is_rejected(tmp_path: Path):
    root = tmp_path / "orthogroup"
    root.mkdir()
    external = tmp_path / "external-archive"
    external.mkdir()
    (root / ".gg_store").symlink_to(external, target_is_directory=True)

    with pytest.raises(ArchiveStoreError, match="Symlinked GeneGalleon archive roots"):
        GeneFamilyOutputStore(root)


def test_repair_prefers_newer_compaction_when_member_generations_tie(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    (query_dir / "B").write_text("geneB\n", encoding="utf-8")
    _write_family_outputs(root, "B", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    archive_root = root / "archives"
    old_shards = {
        path.relative_to(archive_root): path.read_bytes()
        for path in archive_root.glob("*/*.zip")
    }

    compact_archives(root, "query2family")
    compacted = GeneFamilyOutputStore(root).artifact(
        "stat_branch",
        "A_stat.branch.tsv",
    )
    assert compacted is not None
    assert compacted.zip_path is not None
    assert compacted.zip_path.name.startswith("stat_branch.pack-")

    # Recreate the crash state after the new index commit but before obsolete
    # shards were removed.
    for relative_path, contents in old_shards.items():
        path = archive_root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(contents)

    repair_archive_index(root, remove_orphans=True)
    repaired = GeneFamilyOutputStore(root)
    repaired_artifact = repaired.artifact("stat_branch", "A_stat.branch.tsv")
    assert repaired_artifact is not None
    assert repaired_artifact.zip_path is not None
    assert repaired_artifact.zip_path.name.startswith("stat_branch.pack-")
    repaired.verify()


def test_archive_keeps_source_changed_with_same_size_and_mtime(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    target = paths["stat_branch"]
    original_contents = target.read_bytes()
    replacement = b"X" * len(original_contents)
    original_archive_chunk = output_store_module._archive_chunk
    changed = False

    def archive_then_change_source(*args, **kwargs):
        nonlocal changed
        result = original_archive_chunk(*args, **kwargs)
        archived_paths = args[3]
        if target in archived_paths and not changed:
            original_mtime_ns = target.stat().st_mtime_ns
            target.write_bytes(replacement)
            os.utime(target, ns=(original_mtime_ns, original_mtime_ns))
            changed = True
        return result

    monkeypatch.setattr(
        output_store_module,
        "_archive_chunk",
        archive_then_change_source,
    )
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    assert changed
    assert target.read_bytes() == replacement
    with GeneFamilyOutputStore(root).open_binary("stat_branch", target.name) as handle:
        assert handle.read() == replacement


def test_manual_live_replacement_and_addition_are_archived_as_new_versions(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    replacement = root / "stat_branch" / "A_stat.branch.tsv"
    replacement.parent.mkdir(parents=True, exist_ok=True)
    replacement.write_bytes(b"manual replacement\n")
    added = root / "custom_result" / "A_manual.tsv"
    added.parent.mkdir(parents=True, exist_ok=True)
    added.write_bytes(b"manual addition\n")

    archive_completed_outputs(root, "query2family", family_ids, family_from_name)

    assert not replacement.exists()
    assert not added.exists()
    store = GeneFamilyOutputStore(root)
    with store.open_binary("stat_branch", replacement.name) as handle:
        assert handle.read() == b"manual replacement\n"
    with store.open_binary("custom_result", added.name) as handle:
        assert handle.read() == b"manual addition\n"
    store.verify()


def test_cleanup_materialized_cli_does_not_require_root(tmp_path: Path):
    receipt = tmp_path / ".gg_materialized.jsonl"
    receipt.write_text("", encoding="utf-8")
    args = build_parser().parse_args(
        ["cleanup-materialized", "--receipt", str(receipt)]
    )

    assert run_cli(args) == 0
    assert not receipt.exists()


def test_materialize_rejects_symlinked_destination_subdirectory(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        lambda name: name.split("_", 1)[0],
    )
    external = tmp_path / "external"
    external.mkdir()
    (root / "stat_branch").symlink_to(external, target_is_directory=True)

    with pytest.raises(ArchiveStoreError, match="Symlinked materialization destinations"):
        GeneFamilyOutputStore(root).materialize(
            "stat_branch",
            f"{family_id}_stat.branch.tsv",
        )

    assert not any(external.iterdir())


def test_malformed_materialization_receipt_fails_closed(tmp_path: Path):
    receipt = tmp_path / ".gg_materialized.jsonl"
    receipt.write_text("[]\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="not a JSON object"):
        cleanup_materialization_receipt(receipt)

    assert receipt.is_file()


def test_raw_to_zip_conversion_archives_partial_family_without_marking_complete(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=False)
    shared = root / "parameters" / "common.tsv"
    shared.parent.mkdir(parents=True)
    shared.write_text("shared\n", encoding="utf-8")
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )

    result = convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    assert result["storage"] == "zip"
    assert not paths["mafft"].exists()
    assert shared.is_file()
    store = GeneFamilyOutputStore(root, family_filter="A")
    assert store.logical_exists("mafft/A_cds.aln.fa.gz")
    assert store.family_state("A") is None
    assert not (root / ".gg_store" / "storage-conversion.pending").exists()


def test_partial_family_can_be_materialized_updated_and_rearchived(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=False)
    original_mtime_ns = paths["mafft"].stat().st_mtime_ns
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    restored = GeneFamilyOutputStore(root, family_filter="A").materialize_family(
        "A",
        family_from_name,
    )
    assert restored == [paths["mafft"]]
    assert paths["mafft"].stat().st_mtime_ns == original_mtime_ns
    paths["mafft"].write_bytes(b"updated partial output\n")
    GeneFamilyOutputStore(root, family_filter="A").mark_family_state(
        "A",
        "failed",
        "run-1",
    )
    archived = archive_completed_outputs(
        root,
        "query2family",
        ["A"],
        family_from_name,
        include_incomplete=True,
    )

    assert archived
    assert not paths["mafft"].exists()
    with GeneFamilyOutputStore(root, family_filter="A").open_binary(
        "mafft",
        paths["mafft"].name,
    ) as handle:
        assert handle.read() == b"updated partial output\n"
    assert GeneFamilyOutputStore(root, family_filter="A").family_state("A") == "failed"


def test_zip_to_raw_conversion_applies_tombstones_and_live_overrides(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )
    store = GeneFamilyOutputStore(root)
    store.delete("tree_plot/A_tree_plot.pdf")
    replacement = root / "stat_branch" / "A_stat.branch.tsv"
    replacement.parent.mkdir(parents=True, exist_ok=True)
    replacement.write_bytes(b"manual live override\n")

    result = convert_storage_to_raw(root, "query2family")

    assert result["storage"] == "raw"
    assert replacement.read_bytes() == b"manual live override\n"
    assert not paths["tree_plot"].exists()
    assert paths["mafft"].is_file()
    assert not list((root / "archives").glob("*/*.zip"))
    assert not list(root.glob("*.zip"))
    GeneFamilyOutputStore(root).verify()

    convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )
    assert not paths["mafft"].exists()
    assert GeneFamilyOutputStore(root).logical_exists(
        "mafft/A_cds.aln.fa.gz"
    )
    assert not GeneFamilyOutputStore(root).logical_exists(
        "tree_plot/A_tree_plot.pdf"
    )


def test_pure_raw_conversion_removes_archive_control_metadata(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    paths = _write_family_outputs(root, family_id, complete=False)
    convert_storage_to_zip(
        root,
        "orthogroup",
        [family_id],
        lambda name: name.split("_", 1)[0],
    )
    interrupted_partial = (
        root / "mafft" / ".OG0000001_cds.aln.fa.gz.materialize.dead"
    )
    interrupted_partial.parent.mkdir(parents=True, exist_ok=True)
    interrupted_partial.write_bytes(b"partial")

    result = convert_storage_to_raw(root, "orthogroup", pure_raw=True)

    assert result["pure_raw"] is True
    assert paths["mafft"].is_file()
    assert not interrupted_partial.exists()
    assert not (root / ".gg_store").exists()
    assert not (root / ".gg_store.pure-raw-retired").exists()
    assert not (root / "README_GENE_FAMILY_OUTPUTS.txt").exists()
    assert not (root / "ARCHIVE_STATUS.tsv").exists()


def test_conversion_summary_reports_mixed_store_and_unmatched_files(tmp_path: Path):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=False)
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )
    live_override = root / "mafft" / "A_cds.aln.fa.gz"
    live_override.parent.mkdir(parents=True, exist_ok=True)
    live_override.write_bytes(b"override\n")
    unmatched = root / "parameters" / "common.tsv"
    unmatched.parent.mkdir(parents=True, exist_ok=True)
    unmatched.write_bytes(b"shared\n")

    summary, unmatched_paths = storage_conversion_summary(
        root,
        set(family_ids),
        family_from_name,
    )

    assert summary["storage"] == "mixed"
    assert summary["owned_live_files"] == 1
    assert summary["shared_raw_files"] == 1
    assert summary["shared_raw_bytes"] == len(b"shared\n")
    assert unmatched_paths == []


def test_offline_conversion_writes_final_zips_once_and_parallelizes_subdirs(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    for subdir in ("csubst_extra_a", "csubst_extra_b"):
        path = root / subdir / f"{family_id}_{subdir}.tsv"
        path.parent.mkdir()
        path.write_text(f"{subdir}\n", encoding="utf-8")
    original_archive_chunk = output_store_module._archive_chunk
    original_remove_archived_sources = output_store_module._remove_archived_sources
    active = 0
    maximum_active = 0
    destinations = []
    progress_events = []
    active_lock = threading.Lock()

    def observed_archive_chunk(*args, **kwargs):
        nonlocal active, maximum_active
        destinations.append(kwargs.get("destination_path"))
        with active_lock:
            active += 1
            maximum_active = max(maximum_active, active)
        try:
            time.sleep(0.05)
            return original_archive_chunk(*args, **kwargs)
        finally:
            with active_lock:
                active -= 1

    def reject_second_compression(*args, **kwargs):
        raise AssertionError("offline conversion must not compact freshly written ZIPs")

    def slow_remove_archived_sources(*args, **kwargs):
        time.sleep(0.1)
        return original_remove_archived_sources(*args, **kwargs)

    monkeypatch.setattr(
        output_store_module,
        "_archive_chunk",
        observed_archive_chunk,
    )
    monkeypatch.setattr(
        output_store_module,
        "_compact_artifact_chunk",
        reject_second_compression,
    )
    monkeypatch.setattr(
        output_store_module,
        "_remove_archived_sources",
        slow_remove_archived_sources,
    )

    result = convert_storage_to_zip(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
        workers=2,
        progress_callback=lambda **fields: progress_events.append(fields),
    )

    assert maximum_active >= 2
    assert len(destinations) == 6
    assert all(path is not None and path.parent == root for path in destinations)
    assert result["zip_files"] == 6
    assert sorted(path.name for path in root.glob("*.zip")) == [
        "csubst_extra_a.zip",
        "csubst_extra_b.zip",
        "mafft.zip",
        "stat_branch.zip",
        "stat_tree.zip",
        "tree_plot.zip",
    ]
    active_counts = [
        0 if value == "-" else len(str(value).split(","))
        for event in progress_events
        if (value := event.get("active_subdirs")) is not None
    ]
    assert active_counts
    assert max(active_counts) <= 2
    assert any(
        event.get("phase") == "archiving-final"
        and event.get("current_subdir") == "csubst_extra_a"
        and event.get("subdir_files") == 1
        for event in progress_events
    )
    assert any(
        event.get("phase") == "verifying-final-zip"
        and event.get("verify_members_completed")
        == event.get("verify_members_total")
        and event.get("verify_bytes_completed")
        == event.get("verify_bytes_total")
        for event in progress_events
    )
    assert any(
        event.get("phase") == "verifying"
        and event.get("verify_zip_files_completed")
        == event.get("verify_zip_files_total")
        and event.get("verify_members_completed")
        == event.get("verify_members_total")
        and event.get("verify_bytes_completed")
        == event.get("verify_bytes_total")
        for event in progress_events
    )
    assert not list((root / "archives").glob("*/*.zip"))
    GeneFamilyOutputStore(root).verify()


def test_storage_metrics_separate_zip_metadata_and_shared_raw_files(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    shared = root / "parameters" / "common.tsv"
    shared.parent.mkdir(parents=True)
    shared.write_text("shared\n", encoding="utf-8")
    convert_storage_to_zip(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
    )

    summary, unmatched = storage_conversion_summary(
        root,
        {family_id},
        orthogroup_id_from_name,
    )

    assert unmatched == []
    assert summary["zip_files"] == 1
    assert summary["metadata_files"] > 0
    assert summary["shared_raw_files"] == 1
    assert summary["physical_store_files"] == (
        summary["zip_files"]
        + summary["metadata_files"]
        + summary["shared_raw_files"]
    )
    assert "zip_shards" not in summary
    assert "physical_archive_files" not in summary
    assert storage_conversion_status(root)["zip_files"] == 1


def test_raw_conversion_preflight_rejects_unrelated_final_zip_before_writes(
    tmp_path: Path,
    capsys,
):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    conflict = root / "tree_plot.zip"
    with zipfile.ZipFile(conflict, "w") as archive:
        archive.writestr("tree_plot/legacy.pdf", b"legacy")
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        f"Orthogroup\tTotal\n{family_id}\t1\n",
        encoding="utf-8",
    )
    dry_run_args = build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--to",
            "zip",
            "--genecount",
            str(genecount),
            "--dry-run",
        ]
    )

    assert run_cli(dry_run_args) == 0
    dry_run_output = capsys.readouterr().out
    assert "conflicting_final_zip_files\t1" in dry_run_output
    assert f"conflicting-final-zip\t{conflict}" in dry_run_output

    with pytest.raises(ArchiveStoreError, match="move or rename"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            [family_id],
            orthogroup_id_from_name,
            workers=4,
        )

    assert conflict.is_file()
    assert (root / "mafft" / f"{family_id}_cds.aln.fa.gz").is_file()
    assert not (root / "mafft.zip").exists()
    assert not (root / ".gg_store" / "storage-conversion.pending").exists()


def test_finalize_and_repair_report_detailed_progress(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=True)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
        include_incomplete=True,
    )
    finalize_progress = []

    finalize_archives(
        root,
        "orthogroup",
        [family_id],
        progress_callback=lambda **fields: finalize_progress.append(fields),
    )

    assert any(
        row.get("current_subdir") == "mafft"
        and row.get("current_zip") == "mafft.zip"
        and row.get("current_zip_bytes", 0) > 0
        for row in finalize_progress
    )
    assert finalize_progress[-1]["finalized_subdirs"] == 4
    assert finalize_progress[-1]["total_subdirs"] == 4
    assert any(
        row.get("phase") == "verifying-final-zip"
        and row.get("verify_members_completed")
        == row.get("verify_members_total")
        for row in finalize_progress
    )

    repair_progress = []
    repair_archive_index(
        root,
        progress_callback=lambda **fields: repair_progress.append(fields),
    )

    assert repair_progress[0]["phase"] == "repairing-index"
    assert repair_progress[-1]["repair_zip_files_completed"] == 4
    assert repair_progress[-1]["repair_zip_files_total"] == 4
    assert repair_progress[-1]["repair_members_verified"] == 4
    assert repair_progress[-1]["repair_bytes_verified"] > 0


@pytest.mark.parametrize(
    "interval",
    [
        -1.0, float("nan"), float("-inf"), float("inf"), 1e300,
        threading.TIMEOUT_MAX, threading.TIMEOUT_MAX - 0.5,
        pytest.param(10**400, id="float-overflow"),
    ],
)
def test_progress_reporter_rejects_invalid_interval(interval):
    with pytest.raises(ValueError, match="--progress-interval"):
        ProgressReporter(interval)


@pytest.mark.parametrize("interval", [0.0, 0.25, threading.TIMEOUT_MAX - 1.0])
def test_progress_reporter_accepts_safe_intervals(interval):
    reporter = ProgressReporter(interval)
    assert reporter.interval_seconds == interval
    reporter.start()
    reporter.close()


@pytest.mark.parametrize("command", ["archive-completed", "convert-storage", "finalize", "repair", "verify"])
@pytest.mark.parametrize("interval", ["nan", "inf", "1e300", str(threading.TIMEOUT_MAX)])
def test_cli_rejects_invalid_progress_interval_before_archive_work(tmp_path: Path, capsys, command, interval):
    root = tmp_path / "query2family"
    _write_family_outputs(root, "A")
    values = [command, "--root", str(root), "--progress-interval", interval]
    if command in {"archive-completed", "convert-storage", "finalize"}:
        query_dir = tmp_path / "query_gene"
        query_dir.mkdir()
        (query_dir / "A").write_text("geneA\n", encoding="utf-8")
        values.extend(["--query-dir", str(query_dir)])
    if command == "convert-storage":
        values.extend(["--to", "zip"])
    args = build_parser().parse_args(values)

    def snapshot():
        return {path: path.read_bytes() if path.is_file() else None for path in root.rglob("*")}

    before = snapshot()
    with pytest.raises(ValueError, match="--progress-interval"):
        run_cli(args)
    assert snapshot() == before
    assert capsys.readouterr() == ("", "")


def test_archive_completed_and_repair_cli_expose_long_operation_progress(
    tmp_path: Path,
    capsys,
):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        f"Orthogroup\tTotal\n{family_id}\t1\n",
        encoding="utf-8",
    )
    _write_family_outputs(root, family_id, complete=True)
    archive_args = build_parser().parse_args(
        [
            "archive-completed",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--progress-interval",
            "0",
        ]
    )

    assert run_cli(archive_args) == 0
    archive_stderr = capsys.readouterr().err
    assert "phase=finalizing" in archive_stderr
    assert "current_zip=mafft.zip" in archive_stderr
    assert (root / "mafft.zip").is_file()

    repair_args = build_parser().parse_args(
        [
            "repair",
            "--root",
            str(root),
            "--progress-interval",
            "0",
        ]
    )
    assert run_cli(repair_args) == 0
    repair_stderr = capsys.readouterr().err
    assert "phase=repairing-index" in repair_stderr
    assert "repair_zip_files_completed=4" in repair_stderr

    verify_args = build_parser().parse_args(
        [
            "verify",
            "--root",
            str(root),
            "--progress-interval",
            "0",
        ]
    )
    assert run_cli(verify_args) == 0
    verify_output = capsys.readouterr()
    assert "phase=verifying" in verify_output.err
    assert "verify_zip_files_completed=4" in verify_output.err
    assert "verified\t" in verify_output.out


def test_family_filter_rejects_multiple_family_ids(tmp_path: Path):
    with pytest.raises(TypeError, match="single family ID string"):
        GeneFamilyOutputStore(tmp_path, family_filter={"A", "B"})


def test_raw_conversion_summary_combines_size_and_symlink_inventory(tmp_path: Path):
    root = tmp_path / "orthogroup"
    owned = root / "mafft" / "OG0000001_alignment.tsv"
    owned.parent.mkdir(parents=True)
    owned.write_bytes(b"owned")
    unmatched = root / "parameters" / "common.tsv"
    unmatched.parent.mkdir(parents=True)
    unmatched.write_bytes(b"shared")
    linked = root / "mafft" / "OG0000002_alignment.tsv"
    linked.symlink_to(owned)

    summary, unmatched_paths = storage_conversion_summary(
        root,
        {"OG0000001", "OG0000002"},
        orthogroup_id_from_name,
    )

    assert summary["storage"] == "raw"
    assert summary["logical_files"] == 2
    assert summary["owned_live_files"] == 1
    assert summary["owned_live_bytes"] == len(b"owned")
    assert summary["unmatched_live_files"] == 0
    assert summary["shared_raw_files"] == 1
    assert summary["shared_raw_bytes"] == len(b"shared")
    assert summary["unsupported_symlinks"] == 1
    assert unmatched_paths == []


def test_conversion_inventory_uses_requested_parallel_workers(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    for subdir in ("mafft", "stat_branch", "tree_plot"):
        path = root / subdir / f"OG0000001_{subdir}.tsv"
        path.parent.mkdir(parents=True)
        path.write_bytes(subdir.encode("utf-8"))
    original_executor = concurrent.futures.ThreadPoolExecutor
    observed_workers = []

    class RecordingExecutor(original_executor):
        def __init__(self, max_workers=None, *args, **kwargs):
            observed_workers.append(max_workers)
            super().__init__(max_workers=max_workers, *args, **kwargs)

    monkeypatch.setattr(
        output_store_module.concurrent.futures,
        "ThreadPoolExecutor",
        RecordingExecutor,
    )

    summary, unmatched = storage_conversion_summary(
        root,
        {"OG0000001"},
        orthogroup_id_from_name,
        workers=3,
    )

    assert summary["owned_live_files"] == 3
    assert unmatched == []
    assert observed_workers == [3]


def test_zip_conversion_summary_stats_each_missing_subdirectory_once(
    tmp_path: Path,
    monkeypatch,
):
    root = tmp_path / "orthogroup"
    family_ids = [f"OG{index:07d}" for index in range(40)]
    for family_id in family_ids:
        path = root / "mafft" / f"{family_id}_alignment.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(family_id.encode("utf-8"))
    convert_storage_to_zip(
        root,
        "orthogroup",
        family_ids,
        orthogroup_id_from_name,
    )
    mafft_dir = root / "mafft"
    original_is_dir = Path.is_dir
    mafft_is_dir_calls = 0

    def observed_is_dir(path):
        nonlocal mafft_is_dir_calls
        if path == mafft_dir:
            mafft_is_dir_calls += 1
        return original_is_dir(path)

    monkeypatch.setattr(Path, "is_dir", observed_is_dir)

    summary, unmatched = storage_conversion_summary(
        root,
        set(family_ids),
        orthogroup_id_from_name,
    )

    assert summary["storage"] == "zip"
    assert summary["raw_materialize_files"] == len(family_ids)
    assert unmatched == []
    assert mafft_is_dir_calls < 10


def test_convert_storage_cli_accepts_files_as_raw_alias(tmp_path: Path):
    root = tmp_path / "orthogroup"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    convert_storage_to_zip(
        root,
        "orthogroup",
        [family_id],
        lambda name: name.split("_", 1)[0],
    )
    args = build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--to",
            "files",
        ]
    )

    assert run_cli(args) == 0
    assert (root / "mafft" / f"{family_id}_cds.aln.fa.gz").is_file()
    assert not list((root / "archives").glob("*/*.zip"))
    assert not list(root.glob("*.zip"))


def test_raw_to_zip_conversion_resumes_after_source_cleanup_interruption(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=False)
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    original_remove = output_store_module._remove_archived_sources

    def interrupt_source_cleanup(root, signatures):
        raise OSError("simulated conversion interruption")

    monkeypatch.setattr(
        output_store_module,
        "_remove_archived_sources",
        interrupt_source_cleanup,
    )
    with pytest.raises(OSError, match="simulated conversion interruption"):
        convert_storage_to_zip(
            root,
            "query2family",
            family_ids,
            family_from_name,
        )

    marker = root / ".gg_store" / "storage-conversion.pending"
    assert marker.is_file()
    assert paths["mafft"].is_file()
    monkeypatch.setattr(
        output_store_module,
        "_remove_archived_sources",
        original_remove,
    )

    result = convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    assert result["storage"] == "zip"
    assert not marker.exists()
    assert not paths["mafft"].exists()
    GeneFamilyOutputStore(root).verify()


def test_removed_query_family_can_be_added_to_conversion_catalog(tmp_path: Path):
    root = tmp_path / "query2family"
    paths = _write_family_outputs(root, "removed_query", complete=False)
    family_id_file = tmp_path / "legacy-family-ids.txt"
    family_id_file.write_text("removed_query\n", encoding="utf-8")
    family_ids, family_from_name = family_context_with_supplement(
        "query2family",
        family_id_file=family_id_file,
    )

    convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
    )

    assert not paths["mafft"].exists()
    assert GeneFamilyOutputStore(
        root,
        family_filter="removed_query",
    ).logical_exists("mafft/removed_query_cds.aln.fa.gz")


def test_strict_unmatched_conversion_fails_before_creating_marker(tmp_path: Path):
    root = tmp_path / "orthogroup"
    root.mkdir()
    unmatched = root / "misc" / "common.tsv"
    unmatched.parent.mkdir()
    unmatched.write_text("unmatched\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="Unmatched live output files"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            ["OG0000001"],
            lambda name: name.split("_", 1)[0] if "_" in name else None,
            strict_unmatched=True,
        )

    assert unmatched.is_file()
    assert not (root / ".gg_store" / "storage-conversion.pending").exists()


def test_strict_conversion_accepts_intentional_shared_raw_files(tmp_path: Path):
    root = tmp_path / "orthogroup"
    owned = root / "mafft" / "OG0000001_alignment.tsv"
    owned.parent.mkdir(parents=True)
    owned.write_text("owned\n", encoding="utf-8")
    shared = root / "parameters" / "common.tsv"
    shared.parent.mkdir()
    shared.write_text("shared\n", encoding="utf-8")

    result = convert_storage_to_zip(
        root,
        "orthogroup",
        ["OG0000001"],
        orthogroup_id_from_name,
        strict_unmatched=True,
    )

    assert result["unmatched_live_files"] == 0
    assert result["shared_raw_files"] == 1
    assert shared.is_file()
    assert (root / "mafft.zip").is_file()


def test_strict_conversion_rejects_family_owned_parameter_outside_catalog(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    unexpected = (
        root
        / "parameters"
        / "OG0000002_species_genetic_code.resolved.tsv"
    )
    unexpected.parent.mkdir(parents=True)
    unexpected.write_text("unexpected family\n", encoding="utf-8")

    with pytest.raises(ArchiveStoreError, match="Unmatched live output files"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            ["OG0000001"],
            orthogroup_id_from_name,
            strict_unmatched=True,
        )

    assert unexpected.is_file()
    assert not (root / ".gg_store" / "storage-conversion.pending").exists()


def test_archive_family_cli_archives_failed_partial_outputs(tmp_path: Path, monkeypatch):
    import workflow.support.gene_family_output_store as output_store_module
    def forbid_full_status(*args, **kwargs):
        raise AssertionError("per-family cleanup must not scan the full store")
    monkeypatch.setattr(output_store_module, "_write_archive_status", forbid_full_status)
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=False)
    GeneFamilyOutputStore(root, family_filter="A").mark_family_state(
        "A",
        "failed",
        "run-1",
    )
    args = build_parser().parse_args(
        [
            "archive-family",
            "--root",
            str(root),
            "--mode",
            "query2family",
            "--query-dir",
            str(query_dir),
            "--family-id",
            "A",
        ]
    )

    assert run_cli(args) == 0
    assert not paths["mafft"].exists()
    assert GeneFamilyOutputStore(root, family_filter="A").logical_exists(
        "mafft/A_cds.aln.fa.gz"
    )
    assert GeneFamilyOutputStore(root, family_filter="A").family_state("A") == "failed"


def test_raw_to_zip_conversion_rejects_symlinked_family_artifact(tmp_path: Path):
    root = tmp_path / "orthogroup"
    external = tmp_path / "external.tsv"
    external.write_text("external\n", encoding="utf-8")
    linked = root / "mafft" / "OG0000001_cds.aln.fa.gz"
    linked.parent.mkdir(parents=True)
    linked.symlink_to(external)

    with pytest.raises(ArchiveStoreError, match="Symlinked output paths"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            ["OG0000001"],
            lambda name: name.split("_", 1)[0],
        )

    assert linked.is_symlink()
    assert external.read_text(encoding="utf-8") == "external\n"


def test_archive_rejects_mode_different_from_existing_shards(tmp_path: Path):
    root = tmp_path / "query2family"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    def matcher(name):
        return family_id if name.startswith(family_id + "_") else None
    archive_completed_outputs(
        root,
        "query2family",
        [family_id],
        matcher,
        include_incomplete=True,
    )
    replacement = root / "rpsblast" / f"{family_id}_rpsblast.tsv"
    replacement.parent.mkdir(parents=True)
    replacement.write_text("replacement\n", encoding="utf-8")

    for maintenance in (
        lambda: archive_completed_outputs(
            root,
            "orthogroup",
            [family_id],
            matcher,
            include_incomplete=True,
        ),
        lambda: compact_archives(root, "orthogroup"),
        lambda: purge_archives(root, "orthogroup"),
    ):
        with pytest.raises(ArchiveStoreError, match="different gene-family mode"):
            maintenance()

    assert replacement.is_file()
    GeneFamilyOutputStore(root).verify()


def test_archive_mode_mismatch_is_rejected_without_archive_candidates(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    def matcher(name):
        return family_id if name.startswith(family_id + "_") else None
    archive_completed_outputs(
        root,
        "query2family",
        [family_id],
        matcher,
        include_incomplete=True,
    )

    with pytest.raises(ArchiveStoreError, match="different gene-family mode"):
        archive_completed_outputs(
            root,
            "orthogroup",
            [family_id],
            matcher,
            min_files=100,
            include_incomplete=True,
        )


def test_verify_rejects_referenced_shards_with_mixed_modes(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    family_id = "OG0000001"
    _write_family_outputs(root, family_id, complete=False)
    def matcher(name):
        return family_id if name.startswith(family_id + "_") else None
    archive_completed_outputs(
        root,
        "query2family",
        [family_id],
        matcher,
        include_incomplete=True,
    )
    second = root / "rpsblast" / f"{family_id}_rpsblast.tsv"
    second.parent.mkdir(parents=True)
    second.write_text("second mode\n", encoding="utf-8")
    monkeypatch.setattr(output_store_module, "_assert_archive_mode", lambda *_: None)
    monkeypatch.setattr(output_store_module, "_write_store_metadata", lambda *_, **__: {})
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        matcher,
        include_incomplete=True,
    )

    with pytest.raises(ArchiveStoreError, match="mixed gene-family modes"):
        repair_archive_index(root)
    with pytest.raises(ArchiveStoreError, match="mixed gene-family modes"):
        GeneFamilyOutputStore(root).verify()


def test_zip_to_raw_requirements_include_blocks_and_missing_subdirectories(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    (root / "existing").mkdir(parents=True)
    artifacts = [
        Artifact(
            logical_path="existing/OG0000001_a.tsv",
            subdir="existing",
            name="OG0000001_a.tsv",
            generation=1,
            size=1,
        ),
        Artifact(
            logical_path="missing/OG0000001_b.tsv",
            subdir="missing",
            name="OG0000001_b.tsv",
            generation=1,
            size=4097,
        ),
    ]

    required_bytes, required_inodes = _zip_to_raw_requirements(
        root,
        artifacts,
        block_size=4096,
    )

    assert required_bytes == 4 * 4096
    assert required_inodes == 4


def test_zip_to_raw_conversion_treats_zero_available_inodes_as_exhausted(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    real_stats = os.statvfs(root)
    exhausted = SimpleNamespace(
        **{
            field: (0 if field == "f_favail" else getattr(real_stats, field))
            for field in dir(real_stats)
            if field.startswith("f_")
        }
    )
    monkeypatch.setattr(output_store_module.os, "statvfs", lambda _path: exhausted)

    with pytest.raises(ArchiveStoreError, match="available=0"):
        convert_storage_to_raw(root, "query2family")

    assert not paths["mafft"].exists()
    assert GeneFamilyOutputStore(root).logical_exists("mafft/A_cds.aln.fa.gz")


def test_zip_to_raw_conversion_accepts_missing_inode_accounting(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    real_stats = os.statvfs(root)
    unavailable = SimpleNamespace(
        **{
            field: (
                0
                if field in {"f_files", "f_favail"}
                else getattr(real_stats, field)
            )
            for field in dir(real_stats)
            if field.startswith("f_")
        }
    )
    monkeypatch.setattr(output_store_module.os, "statvfs", lambda _path: unavailable)

    convert_storage_to_raw(root, "query2family")

    assert paths["mafft"].exists()
    assert paths["mafft"].read_bytes() == b"mafft:A\n"


def test_storage_status_cli_can_inspect_physical_store_without_catalog(
    tmp_path: Path,
    capsys,
):
    root = tmp_path / "orthogroup"
    root.mkdir()
    args = build_parser().parse_args(
        [
            "storage-status",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
        ]
    )

    assert run_cli(args) == 0
    assert "storage\traw" in capsys.readouterr().out


def test_convert_storage_dry_run_does_not_create_archive_metadata(
    tmp_path: Path,
    capsys,
):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text(
        "Orthogroup\tTotal\nOG0000001\t1\n",
        encoding="utf-8",
    )
    paths = _write_family_outputs(root, "OG0000001", complete=False)
    args = build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--to",
            "zip",
            "--dry-run",
        ]
    )

    assert run_cli(args) == 0
    output = capsys.readouterr().out
    assert "requested_target\tzip" in output
    assert paths["mafft"].is_file()
    assert not (root / ".gg_store").exists()


def test_archive_metadata_enables_mode_autodetection_and_tracks_catalog_additions(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    _write_family_outputs(root, "A", complete=True)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    archive_completed_outputs(root, "query2family", family_ids, family_from_name)
    metadata_path = root / ".gg_store" / "store.json"
    first_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))

    destination = tmp_path / "materialized"
    args = build_parser().parse_args(
        [
            "materialize-family",
            "--root",
            str(root),
            "--family-id",
            "A",
            "--destination",
            str(destination),
        ]
    )
    assert run_cli(args) == 0
    assert (destination / "mafft" / "A_cds.aln.fa.gz").is_file()

    (query_dir / "B").write_text("geneB\n", encoding="utf-8")
    _write_family_outputs(root, "B", complete=True)
    args = build_parser().parse_args(
        [
            "archive-completed",
            "--root",
            str(root),
            "--query-dir",
            str(query_dir),
        ]
    )
    assert run_cli(args) == 0
    second_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    assert first_metadata["mode"] == second_metadata["mode"] == "query2family"
    assert first_metadata["catalog_family_count"] == 1
    assert second_metadata["catalog_family_count"] == 2
    assert first_metadata["catalog_family_ids_sha256"] != second_metadata[
        "catalog_family_ids_sha256"
    ]


def test_archive_family_autodetection_preserves_full_catalog_metadata(
    tmp_path: Path,
):
    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    for family_id in ("A", "B"):
        (query_dir / family_id).write_text(
            f"gene{family_id}\n",
            encoding="utf-8",
        )
        _write_family_outputs(root, family_id, complete=True)
    family_ids, family_from_name = family_context(
        "query2family",
        query_dir=query_dir,
    )
    archive_completed_outputs(
        root,
        "query2family",
        family_ids,
        family_from_name,
        catalog_sources=[query_dir],
    )
    metadata_path = root / ".gg_store" / "store.json"
    before = json.loads(metadata_path.read_text(encoding="utf-8"))

    store = GeneFamilyOutputStore(root, family_filter="A")
    live_path = store.materialize(
        "stat_branch",
        "A_stat.branch.tsv",
    )
    live_path.write_bytes(b"partial-rerun\n")
    args = build_parser().parse_args(
        [
            "archive-family",
            "--root",
            str(root),
            "--family-id",
            "A",
            "--compression-level",
            "1",
        ]
    )

    assert run_cli(args) == 0
    after = json.loads(metadata_path.read_text(encoding="utf-8"))
    assert after["catalog_family_count"] == before["catalog_family_count"] == 2
    assert (
        after["catalog_family_ids_sha256"]
        == before["catalog_family_ids_sha256"]
    )
    assert after["catalog_sources"] == before["catalog_sources"]
    assert after["compression_level"] == 1
    assert GeneFamilyOutputStore(root).verify()


@pytest.mark.parametrize(
    ("compression", "text_method", "gzip_method"),
    [
        ("adaptive", zipfile.ZIP_DEFLATED, zipfile.ZIP_STORED),
        ("deflate", zipfile.ZIP_DEFLATED, zipfile.ZIP_DEFLATED),
        ("store", zipfile.ZIP_STORED, zipfile.ZIP_STORED),
    ],
)
def test_zip_compression_mode_controls_artifact_members(
    tmp_path: Path,
    compression: str,
    text_method: int,
    gzip_method: int,
):
    root = tmp_path / compression
    family_id = "OG0000001"
    text_path = root / "result" / f"{family_id}_plain.tsv"
    gzip_path = root / "result" / f"{family_id}_nested.fa.gz"
    text_path.parent.mkdir(parents=True)
    text_path.write_bytes(b"plain text\n" * 100)
    gzip_path.write_bytes(b"already compressed by convention")
    archived = archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
        include_incomplete=True,
        compression=compression,
        compression_level=1,
    )
    assert len(archived) == 1
    with zipfile.ZipFile(archived[0][0]) as archive:
        assert archive.getinfo(f"result/{text_path.name}").compress_type == text_method
        assert archive.getinfo(f"result/{gzip_path.name}").compress_type == gzip_method


def test_parallel_zip_workers_are_bounded_and_used_for_multiple_shards(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "orthogroup"
    output_dir = root / "result"
    output_dir.mkdir(parents=True)
    family_id = "OG0000001"
    for index in range(4):
        (output_dir / f"{family_id}_{index}.tsv").write_bytes(b"x" * 1024)
    original_archive_chunk = output_store_module._archive_chunk
    active = 0
    maximum_active = 0
    active_lock = threading.Lock()

    def observed_archive_chunk(*args, **kwargs):
        nonlocal active, maximum_active
        with active_lock:
            active += 1
            maximum_active = max(maximum_active, active)
        try:
            time.sleep(0.05)
            return original_archive_chunk(*args, **kwargs)
        finally:
            with active_lock:
                active -= 1

    monkeypatch.setattr(output_store_module, "_archive_chunk", observed_archive_chunk)
    archive_completed_outputs(
        root,
        "orthogroup",
        [family_id],
        orthogroup_id_from_name,
        include_incomplete=True,
        max_files_per_shard=2,
        workers=2,
    )

    assert maximum_active == 2
    GeneFamilyOutputStore(root).verify()


def test_conversion_status_and_explicit_resume_recover_interruption(
    tmp_path: Path,
    monkeypatch,
):
    import workflow.support.gene_family_output_store as output_store_module

    root = tmp_path / "query2family"
    query_dir = tmp_path / "query_gene"
    query_dir.mkdir()
    (query_dir / "A").write_text("geneA\n", encoding="utf-8")
    paths = _write_family_outputs(root, "A", complete=False)
    family_ids, family_from_name = family_context("query2family", query_dir=query_dir)
    original_remove = output_store_module._remove_archived_sources

    def interrupt_source_cleanup(root, signatures):
        raise OSError("simulated resumable interruption")

    monkeypatch.setattr(output_store_module, "_remove_archived_sources", interrupt_source_cleanup)
    with pytest.raises(OSError, match="simulated resumable interruption"):
        convert_storage_to_zip(root, "query2family", family_ids, family_from_name)
    status = storage_conversion_status(root)
    assert status["conversion"] == "in-progress"
    assert status["target"] == "zip"
    assert status["mode"] == "query2family"
    assert paths["mafft"].is_file()

    monkeypatch.setattr(output_store_module, "_remove_archived_sources", original_remove)
    result = convert_storage_to_zip(
        root,
        "query2family",
        family_ids,
        family_from_name,
        require_resume=True,
    )
    assert result["conversion_resumed"] is True
    assert storage_conversion_status(root)["conversion"] == "idle"
    assert not paths["mafft"].exists()


def test_explicit_resume_requires_pending_conversion(tmp_path: Path):
    root = tmp_path / "orthogroup"
    root.mkdir()
    with pytest.raises(ArchiveStoreError, match="no interrupted storage conversion"):
        convert_storage_to_zip(
            root,
            "orthogroup",
            ["OG0000001"],
            orthogroup_id_from_name,
            require_resume=True,
        )


def test_convert_cli_emits_flushed_progress_and_auto_detects_reverse_mode(
    tmp_path: Path,
    capsys,
):
    root = tmp_path / "orthogroup"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text("Orthogroup\tTotal\nOG0000001\t1\n", encoding="utf-8")
    _write_family_outputs(root, "OG0000001", complete=False)
    to_zip = build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--genecount",
            str(genecount),
            "--to",
            "zip",
            "--progress-interval",
            "0",
        ]
    )
    assert run_cli(to_zip) == 0
    captured = capsys.readouterr()
    assert "progress\t" in captured.err
    assert "phase=complete" in captured.err

    to_raw = build_parser().parse_args(
        [
            "convert-storage",
            "--root",
            str(root),
            "--to",
            "raw",
            "--progress-interval",
            "0",
        ]
    )
    assert run_cli(to_raw) == 0
    assert (root / "mafft" / "OG0000001_cds.aln.fa.gz").is_file()


def test_lock_striping_and_metadata_optimization_reduce_legacy_lock_files(
    tmp_path: Path,
):
    root = tmp_path / "orthogroup"
    archive_root = root / ".gg_store"
    family_locks = archive_root / "family-locks"
    state_locks = archive_root / "family-state-locks"
    family_locks.mkdir(parents=True)
    state_locks.mkdir(parents=True)
    for name in ("00.lock", "0f.lock", "10.lock", "ff.lock"):
        (family_locks / name).touch()
    for name in ("00.lock", "fe.lock"):
        (state_locks / name).touch()
    stripe_names = {
        family_lock_path(archive_root, f"OG{index:07d}").name
        for index in range(1000)
    }
    assert len(stripe_names) == 1000
    assert all(len(name.removesuffix(".lock")) == 64 for name in stripe_names)

    result = optimize_archive_metadata(root)
    assert result["removed_legacy_lock_files"] == 5
    assert not (family_locks / "00.lock").exists()
    assert not (family_locks / "0f.lock").exists()
    assert not (family_locks / "ff.lock").exists()
    assert not (state_locks / "fe.lock").exists()


@pytest.mark.parametrize("second_count", [1, 20])
def test_duplicate_genecount_families_cannot_define_archive_identity(tmp_path, second_count):
    catalog = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    catalog.write_text(f"Orthogroup\tTotal\nHOG0000004\t1\nHOG0000004\t{second_count}\n", encoding="utf-8")
    before = catalog.read_bytes()
    with pytest.raises(ValueError, match="duplicate family identity HOG0000004"):
        family_context("orthogroup", genecount=catalog)
    assert catalog.read_bytes() == before


def test_empty_genecount_family_cannot_shift_array_identity(tmp_path):
    catalog = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    catalog.write_text("Orthogroup\tTotal\n\t1\nHOG0000004\t2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="empty family identity"):
        family_context("orthogroup", genecount=catalog)


@pytest.mark.parametrize('archive_count', [12, 40])
def test_snapshot_shares_zip_indexes_across_joined_readers(tmp_path, monkeypatch, archive_count):
    paths = []
    for index in range(archive_count):
        path = tmp_path / f"payload{index}.zip"
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for member in range(4):
                archive.writestr(str(member), bytes([index, member]) * 65536)
        paths.append(path)
    original, opened, lock = zipfile.ZipFile.__init__, [], threading.Lock()
    def init(archive, path, *a, **kw):
        with lock:
            opened.append(archive)
        original(archive, path, *a, **kw)
    monkeypatch.setattr(zipfile.ZipFile, "__init__", init)
    store = GeneFamilyOutputStore(tmp_path)
    barrier = threading.Barrier(4)
    def read(member):
        barrier.wait(timeout=10)
        for _ in range(3):
            for index, path in enumerate(paths):
                with store._snapshot_zip_reader(path) as archive, archive.open(str(member)) as handle:
                    assert handle.read(17) == (bytes([index, member]) * 9)[:17]
                    handle.seek(0)
                    assert handle.read() == bytes([index, member]) * 65536
    with store.read_snapshot():
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(read, range(4)))
        assert len(opened) == len(paths)
    assert not store._snapshot_zip_readers and all(archive.fp is None for archive in opened)


@pytest.mark.parametrize("all_busy", [False, True])
@pytest.mark.parametrize('bound', ['readers', 'directory_bytes', 'members'])
def test_snapshot_zip_pool_evicts_only_idle_readers_and_remains_bounded(tmp_path, monkeypatch, all_busy, bound):
    import contextlib

    import workflow.support.gene_family_output_store as module

    if bound == 'readers':
        monkeypatch.setattr(module, "MAX_SNAPSHOT_ZIP_READERS", 2)
    elif bound == 'members':
        monkeypatch.setattr(module, 'MAX_SNAPSHOT_ZIP_MEMBERS', 2)
    paths = []
    for index in range(3):
        path = tmp_path / f"{index}.zip"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("payload", str(index))
        paths.append(path)
    if bound == 'directory_bytes':
        with zipfile.ZipFile(paths[0]) as archive:
            size = paths[0].stat().st_size - archive.start_dir
        monkeypatch.setattr(module, 'MAX_SNAPSHOT_ZIP_DIRECTORY_BYTES', 2 * size)
    store = GeneFamilyOutputStore(tmp_path)
    with store.read_snapshot(), contextlib.ExitStack() as stack:
        first = stack.enter_context(store._snapshot_zip_reader(paths[0]))
        second = store._snapshot_zip_reader(paths[1])
        if all_busy:
            second_archive = stack.enter_context(second)
        else:
            with second as second_archive:
                assert second_archive.read("payload") == b"1"
        with store._snapshot_zip_reader(paths[2]) as third:
            assert third.read("payload") == b"2" and len(store._snapshot_zip_readers) == 2
            assert first.read("payload") == b"0"
        assert (third.fp is None) == all_busy
        assert (second_archive.fp is None) != all_busy
    assert first.fp is None and not store._snapshot_zip_readers


@pytest.mark.parametrize('bound', ['directory_bytes', 'members'])
def test_oversized_snapshot_zip_index_does_not_evict_small_indexes(tmp_path, monkeypatch, bound):
    import workflow.support.gene_family_output_store as module
    small, large = tmp_path / 'small.zip', tmp_path / 'large.zip'
    with zipfile.ZipFile(small, 'w') as archive:
        archive.writestr('payload', b'small')
    with zipfile.ZipFile(large, 'w') as archive:
        for index in range(3):
            archive.writestr(str(index), b'large')
        archive.comment = b'x' * 4096
    if bound == 'directory_bytes':
        monkeypatch.setattr(module, 'MAX_SNAPSHOT_ZIP_DIRECTORY_BYTES', 1024)
    else:
        monkeypatch.setattr(module, 'MAX_SNAPSHOT_ZIP_MEMBERS', 2)
    store = GeneFamilyOutputStore(tmp_path)
    with store.read_snapshot():
        with store._snapshot_zip_reader(small) as retained:
            assert retained.read('payload') == b'small'
        with store._snapshot_zip_reader(large) as oversized:
            assert oversized.read('0') == b'large'
            assert list(store._snapshot_zip_readers) == [small]
        assert oversized.fp is None
        with store._snapshot_zip_reader(small) as again:
            assert again is retained
    assert retained.fp is None


def test_delete_many_keeps_payloads_and_family_states_outside_the_batch(tmp_path):
    root = tmp_path / 'orthogroup'
    families = ['OG0000001', 'OG0000002']
    for family in families:
        _write_family_outputs(root, family, complete=True)
    convert_storage_to_zip(root, 'orthogroup', families, orthogroup_id_from_name)
    store = GeneFamilyOutputStore(root)
    for family in families:
        store.mark_family_state(family, "complete")
    paths = [f'{subdir}/{family}_stat.{suffix}.tsv'
             for family in families for subdir, suffix in [('stat_tree', 'tree'), ('stat_branch', 'branch')]]
    identities = {name: orthogroup_id_from_name(Path(name).name) for name in paths}
    protected = {p: p.read_bytes() for p in root.rglob('*.zip') if p.name not in ['stat_tree.zip', 'stat_branch.zip']
                 and p.parent.name not in ['stat_tree', 'stat_branch']}
    # A stopped predecessor may already have deleted part of the sealed plan.
    store.delete(paths[0], family_id=families[0])
    store.delete_many(paths, family_ids=identities)
    purge_archives(root, 'orthogroup', subdirs={'stat_tree', 'stat_branch'})
    refreshed = GeneFamilyOutputStore(root)
    assert all(not refreshed.logical_exists(name) for name in paths)
    assert all(refreshed.family_state(family) == 'complete' for family in families)
    assert all(p.read_bytes() == value for p, value in protected.items())
    records = [json.loads(line) for line in (root / '.gg_store/tombstones.jsonl').read_text().splitlines()]
    latest = {name: max(v['generation'] for v in records if v['logical_path'] == name) for name in paths}
    assert len(set(latest.values())) == 1
    assert all(refreshed.logical_exists(f'mafft/{family}_cds.aln.fa.gz') for family in families)


@pytest.mark.parametrize('failure', ['family', 'duplicate', 'traversal', 'symlink'])
def test_delete_many_validates_complete_plan_before_deleting_payloads(tmp_path, failure):
    root = tmp_path / 'orthogroup'
    family = 'OG0000001'
    _write_family_outputs(root, family, complete=True)
    path = f'stat_tree/{family}_stat.tree.tsv'
    paths = [path]
    ids = {path: family}
    if failure == 'family':
        other = f'stat_branch/{family}_stat.branch.tsv'
        paths.append(other)
        ids[other] = 'OG0000002'
    elif failure == 'duplicate':
        paths.append(path)
    elif failure == 'traversal':
        paths.append('../escape')
    else:
        link = root / 'stat_branch' / f'{family}_link.tsv'
        link.symlink_to(root / path)
        paths.append('stat_branch/' + link.name)
        ids[paths[-1]] = family
    previous = (root / path).read_bytes()
    with pytest.raises((ValueError, ArchiveStoreError)):
        GeneFamilyOutputStore(root).delete_many(paths, family_ids=ids)
    assert (root / path).read_bytes() == previous
    assert not (root / '.gg_store/tombstones.jsonl').exists()


def test_delete_many_empty_batch_does_not_allocate_a_generation(tmp_path, monkeypatch):
    store = GeneFamilyOutputStore(tmp_path / 'orthogroup')
    monkeypatch.setattr(store, '_next_generation', lambda: pytest.fail('empty deletion allocated a generation'))
    store.delete_many([])
    with pytest.raises(ValueError):
        store.delete_many('stat_tree/OG0000001_stat.tree.tsv')


def test_delete_batch_cli_keeps_live_override_only_when_requested(tmp_path):
    root, family = tmp_path / 'orthogroup', 'OG0000001'
    _write_family_outputs(root, family, complete=True)
    path = f'stat_tree/{family}_stat.tree.tsv'
    manifest = tmp_path / 'delete.json'
    manifest.write_text(json.dumps([{'path': path, 'family_id': family}]))
    assert run_cli(build_parser().parse_args(['delete-batch', '--root', str(root), '--manifest', str(manifest), '--keep-live'])) == 0
    assert (root / path).is_file()
    assert run_cli(build_parser().parse_args(['delete-batch', '--root', str(root), '--manifest', str(manifest)])) == 0
    assert not GeneFamilyOutputStore(root).logical_exists(path)


def test_delete_many_excludes_same_store_producers_without_locking_other_stores(tmp_path, monkeypatch):
    from workflow.support.gene_family_output_store import family_bucket_lock
    first, second, family = tmp_path / 'first', tmp_path / 'second', 'OG0000001'
    _write_family_outputs(first, family, complete=True)
    _write_family_outputs(second, family, complete=True)
    store = GeneFamilyOutputStore(first)
    started, release = threading.Event(), threading.Event()
    original = store._append_tombstones
    errors = []

    def paused(changes):
        started.set()
        assert release.wait(10)
        original(changes)

    def worker():
        try:
            store.delete_many([f'stat_tree/{family}_stat.tree.tsv'], family_ids={f'stat_tree/{family}_stat.tree.tsv': family})
        except Exception as error:
            errors.append(error)

    monkeypatch.setattr(store, '_append_tombstones', paused)
    thread = threading.Thread(target=worker)
    thread.start()
    try:
        assert started.wait(10)
        with family_bucket_lock(first / '.gg_store', family, exclusive=True, nonblocking=True) as acquired:
            assert not acquired
        with family_bucket_lock(second / '.gg_store', family, exclusive=True, nonblocking=True) as acquired:
            assert acquired
    finally:
        release.set()
        thread.join(10)
    assert not thread.is_alive() and not errors


def test_delete_many_failed_atomic_log_publish_leaves_prior_history_and_payloads(tmp_path, monkeypatch):
    import workflow.support.gene_family_output_store as module
    root, family = tmp_path / 'orthogroup', 'OG0000001'
    _write_family_outputs(root, family, complete=True)
    store = GeneFamilyOutputStore(root)
    old_path = f'tree_plot/{family}_tree_plot.pdf'
    store.delete(old_path, family_id=family)
    log = root / '.gg_store/tombstones.jsonl'
    before = log.read_bytes()
    paths = [f'stat_tree/{family}_stat.tree.tsv', f'stat_branch/{family}_stat.branch.tsv']
    replace = module.os.replace

    def fail_publish(source, target):
        if Path(target) == log:
            raise OSError('synthetic interrupted publication')
        return replace(source, target)

    monkeypatch.setattr(module.os, 'replace', fail_publish)
    with pytest.raises(OSError, match='interrupted publication'):
        store.delete_many(paths, family_ids={name: family for name in paths})
    assert log.read_bytes() == before
    assert all((root / name).is_file() for name in paths)
    assert not list(log.parent.glob('.tombstones.jsonl.partial.*'))


def test_nonblocking_tmp_cleanup_coalesces_before_scanning(tmp_path, monkeypatch):
    import gene_family_output_store as store
    root = tmp_path / 'orthogroup'
    candidate = root / 'tmp/1_OG0000001'
    candidate.mkdir(parents=True)
    with store._bucket_lock(root / '.gg_store/tmp-cleanup.lock', exclusive=True) as cleaning:
        assert cleaning
        original = Path.iterdir
        def guarded(path):
            assert path != root / 'tmp', 'busy cleanup must not traverse the shared workspace'
            return original(path)
        monkeypatch.setattr(Path, 'iterdir', guarded)
        assert store.cleanup_stale_tmp(root, older_than_days=7, nonblocking=True) == []
    assert candidate.is_dir()


def test_tmp_cleanup_releases_unrelated_families_during_measurement(tmp_path, monkeypatch):
    import gene_family_output_store as store
    root = tmp_path / 'orthogroup'
    first = root / 'tmp/1_OG0000001'
    second = root / 'tmp/2_OG0000002'
    first.mkdir(parents=True)
    second.mkdir()
    original = store._tmp_directory_usage
    checked = []
    def inspect(path):
        if path == second:
            with store.family_bucket_lock(root / '.gg_store', 'OG0000001',
                                          exclusive=True, nonblocking=True) as available:
                assert available, 'unrelated family remained locked during another tree scan'
                checked.append(True)
        return original(path)
    monkeypatch.setattr(store, '_tmp_directory_usage', inspect)
    assert store.cleanup_stale_tmp(root, older_than_days=7) == []
    assert checked == [True]


@pytest.mark.parametrize('change', ['file', 'replacement', 'symlink'])
def test_tmp_cleanup_defers_candidate_changed_after_measurement(tmp_path, monkeypatch, change):
    import gene_family_output_store as store
    root = tmp_path / 'orthogroup'
    first = root / 'tmp/1_OG0000001'
    second = root / 'tmp/2_OG0000002'
    first.mkdir(parents=True)
    second.mkdir()
    original_file = first / 'work.txt'
    original_file.write_bytes(b'old')
    old_ns = time.time_ns() - 10 * 86400 * 1_000_000_000
    for path in [first, second, original_file]:
        os.utime(path, ns=(old_ns, old_ns))
    outside = tmp_path / 'outside'
    outside.mkdir()
    (outside / 'keep').write_bytes(b'protected')
    original = store._tmp_directory_usage
    calls = 0
    def mutate(path):
        nonlocal calls
        if path == first:
            calls += 1
            if calls == 2:
                if change == 'symlink':
                    shutil.rmtree(first)
                    first.symlink_to(outside, target_is_directory=True)
                else:
                    if change == 'replacement':
                        original_file.unlink()
                    original_file.write_bytes(b'new')
                    os.utime(original_file, ns=(old_ns, old_ns))
                    os.utime(first, ns=(old_ns, old_ns))
        return original(path)
    monkeypatch.setattr(store, '_tmp_directory_usage', mutate)
    removed = store.cleanup_stale_tmp(root, older_than_days=7, nonblocking=True)
    assert first not in removed and first.exists()
    assert (outside / 'keep').read_bytes() == b'protected'


def test_tmp_cleanup_respects_recent_descendant_inside_old_directory(tmp_path):
    root = tmp_path / 'orthogroup'
    candidate = root / 'tmp/1_OG0000001'
    candidate.mkdir(parents=True)
    (candidate / 'recent').write_bytes(b'keep')
    old_ns = time.time_ns() - 10 * 86400 * 1_000_000_000
    os.utime(candidate, ns=(old_ns, old_ns))
    assert cleanup_stale_tmp(root, older_than_days=7) == []
    assert (candidate / 'recent').read_bytes() == b'keep'


def _index_record_fixture(store, index, *, zip_path=None):
    family = f"OG{index:07d}"
    logical = f"one/{family}_data.tsv"
    return Artifact(logical_path=logical, subdir="one", name=logical.split("/", 1)[1],
                    generation=1, zip_path=zip_path or store.payload_root / "one" / f"{index // 10:08d}.zip",
                    member_name=logical, size=8, crc=42, sha256="a" * 64,
                    mtime_ns=1700000000000000000, family_id=family)


def test_index_record_batch_preserves_records_and_bounds_path_resolution(tmp_path, monkeypatch):
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    artifacts = [_index_record_fixture(store, i) for i in range(200)]
    expected = [store._index_record(a) for a in artifacts]
    original = Path.resolve
    calls = []
    tracked = {store.root, store.root / "one.zip", *(a.zip_path for a in artifacts)}

    def counted(path, *args, **kwargs):
        if path in tracked:
            calls.append(path)
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", counted)
    with store._index_record_batch() as record:
        observed = [record(a) for a in artifacts]
    assert observed == expected
    # Twenty immutable ZIPs, their one final path and the root, each checked
    # on first observation and again at the publication boundary.
    assert len(calls) <= 44


@pytest.mark.parametrize("missing", ["zip_path", "member_name"])
def test_index_record_batch_still_rejects_live_artifact_after_cache_hit(tmp_path, missing):
    from dataclasses import replace
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    artifact = _index_record_fixture(store, 0)
    with store._index_record_batch() as record:
        record(artifact)
        with pytest.raises(ArchiveStoreError, match="Cannot index a live artifact"):
            record(replace(artifact, **{missing: None}))


def test_index_record_batch_revalidates_alias_before_transaction_commit(tmp_path):
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    store.root.mkdir(parents=True)
    final = store.root / "one.zip"
    final.write_bytes(b"completed payload")
    other = tmp_path / "other.zip"
    other.write_bytes(b"other payload")
    alias = store.payload_root / "one" / "alias.zip"
    alias.parent.mkdir(parents=True)
    alias.symlink_to(final)
    artifact = _index_record_fixture(store, 0, zip_path=alias)
    expected = store._index_record(artifact)
    assert expected["zip_location"] == "final"
    with pytest.raises(ArchiveStoreError, match="path changed during publication"):
        with store._index_update():
            with store._index_record_batch() as record:
                assert record(artifact) == expected
                alias.unlink()
                alias.symlink_to(other)
                assert record(artifact) == expected
    assert (store.archive_root / "index-update.pending").is_file()
    assert final.read_bytes() == b"completed payload"


def test_index_record_batch_does_not_reuse_a_previous_batch_alias(tmp_path):
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    store.root.mkdir(parents=True)
    final = store.root / "one.zip"
    final.write_bytes(b"completed payload")
    active = store.payload_root / "one" / "active.zip"
    active.parent.mkdir(parents=True)
    active.write_bytes(b"active payload")
    alias = active.with_name("alias.zip")
    alias.symlink_to(final)
    artifact = _index_record_fixture(store, 0, zip_path=alias)
    with store._index_record_batch() as record:
        assert record(artifact)["zip_location"] == "final"
    alias.unlink()
    alias.symlink_to(active)
    with store._index_record_batch() as record:
        assert record(artifact) == store._index_record(artifact)
        assert record(artifact)["zip_location"] == "active"


@pytest.mark.parametrize(('field', 'value'), [
    ('generation', -1), ('size', -1), ('crc', -1), ('sha256', 'invalid'),
    ('member_name', 'one/other.tsv'), ('zip_location', 'unknown'),
    ('zip_path', 'one/../../outside.zip'),
])
def test_index_zip_lexical_cache_preserves_each_record_validation(tmp_path, field, value):
    store = GeneFamilyOutputStore(tmp_path / 'orthogroup')
    artifact = _index_record_fixture(store, 0)
    record = store._index_record(artifact)
    # Populate the lexical ZIP mapping before changing another record field.
    assert store._artifact_from_index_record(artifact.logical_path, record).zip_path == artifact.zip_path
    with pytest.raises(ArchiveStoreError):
        store._artifact_from_index_record(artifact.logical_path, dict(record, **{field: value}))


def test_index_zip_lexical_cache_keeps_project_roots_separate(tmp_path):
    first = GeneFamilyOutputStore(tmp_path / 'first')
    second = GeneFamilyOutputStore(tmp_path / 'second')
    artifact = _index_record_fixture(first, 0)
    record = first._index_record(artifact)
    a = first._artifact_from_index_record(artifact.logical_path, record)
    b = second._artifact_from_index_record(artifact.logical_path, record)
    assert a.zip_path == first.payload_root / record['zip_path']
    assert b.zip_path == second.payload_root / record['zip_path']
    assert a.zip_path != b.zip_path


def test_index_zip_lexical_cache_is_bounded(tmp_path):
    from workflow.support.gene_family_output_store import _indexed_zip_path
    _indexed_zip_path.cache_clear()
    try:
        for index in range(4100):
            _indexed_zip_path(tmp_path, tmp_path / 'archives', 'one', f'one/{index:08}.zip', 'active')
        assert _indexed_zip_path.cache_info().currsize == 4096
    finally:
        _indexed_zip_path.cache_clear()


def test_full_index_publication_reuses_zip_resolution(tmp_path, monkeypatch):
    from collections import Counter

    from workflow.support import gene_family_output_store as module
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    artifacts = [_index_record_fixture(store, i) for i in range(200)]
    expected = {a.logical_path: store._index_record(a) for a in artifacts}
    tracked = {a.zip_path for a in artifacts}
    calls = Counter()
    original = Path.resolve

    def counted(path, *args, **kwargs):
        if path in tracked:
            calls[path] += 1
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", counted)
    with module.producer_quiescence_lock(store.archive_root), module.archive_lock(store.archive_root):
        store._write_index({a.logical_path: a for a in artifacts})
    assert max(calls.values()) <= 2
    observed = {}
    for path in (store.archive_root / module.INDEX_DIR_NAME).glob("*.json"):
        observed.update(json.loads(path.read_text())["artifacts"])
    assert observed == expected


def test_full_index_revalidates_alias_before_commit(tmp_path, monkeypatch):
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    store.root.mkdir(parents=True)
    final = store.root / "one.zip"
    final.write_bytes(b"preserved")
    other = tmp_path / "other.zip"
    other.write_bytes(b"other")
    alias = store.payload_root / "one" / "alias.zip"
    alias.parent.mkdir(parents=True)
    alias.symlink_to(final)
    artifact = _index_record_fixture(store, 0, zip_path=alias)
    original = store._write_index_catalog

    def change_alias(artifacts):
        original(artifacts)
        alias.unlink()
        alias.symlink_to(other)

    monkeypatch.setattr(store, "_write_index_catalog", change_alias)
    with pytest.raises(ArchiveStoreError, match="path changed during publication"):
        store._write_index({artifact.logical_path: artifact})
    assert (store.archive_root / "index-update.pending").is_file()
    assert final.read_bytes() == b"preserved"


def test_referenced_zip_paths_resolve_distinct_names_fresh_each_time(tmp_path, monkeypatch):
    from workflow.support.gene_family_output_store import _referenced_zip_paths
    store = GeneFamilyOutputStore(tmp_path / "orthogroup")
    first = tmp_path / "first.zip"
    second = tmp_path / "second.zip"
    first.touch()
    second.touch()
    alias = tmp_path / "alias.zip"
    alias.symlink_to(first)
    artifacts = [_index_record_fixture(store, i, zip_path=alias) for i in range(100)]
    calls = []
    original = Path.resolve

    def counted(path, *args, **kwargs):
        if path == alias:
            calls.append(path)
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", counted)
    assert _referenced_zip_paths(artifacts) == {first}
    assert len(calls) == 1
    alias.unlink()
    alias.symlink_to(second)
    assert _referenced_zip_paths(artifacts) == {second}
    assert len(calls) == 2


def _publish_versioned_artifact(root, name, content):
    path = root / "results" / name
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(content)
    family = orthogroup_id_from_name(name)
    archive_completed_outputs(root, "orthogroup", [family], orthogroup_id_from_name, include_incomplete=True)
    return GeneFamilyOutputStore(root).source_artifact("results", name)


def test_archive_version_is_rebound_without_retaining_an_identical_zip(tmp_path):
    from workflow.support.gene_family_output_store import ArchiveVersionReferences, MemberVersion

    original = _publish_versioned_artifact(tmp_path, "OG0000001.txt", b"first")
    store = GeneFamilyOutputStore(tmp_path)
    version = MemberVersion(original.logical_path, original.generation, original.sha256)
    selection = store.reserve_archive_versions("reader-same-version", [version], max_bytes=100)
    _publish_versioned_artifact(tmp_path, "OG0000002.txt", b"other")
    compact_archives(tmp_path, "orthogroup")

    refs = ArchiveVersionReferences(store.archive_root)
    new_location = refs.member("reader-same-version", selection, version)
    assert new_location.zip_path != str(original.zip_path)
    assert not original.zip_path.exists()
    assert not refs.retained.exists()
    with store.open_archive_version("reader-same-version", selection, version) as stream:
        assert stream.read() == b"first"
    store.release_archive_versions("reader-same-version", selection)
    store.release_archive_versions("reader-same-version", selection)
    assert Path(new_location.zip_path).is_file()


@pytest.mark.parametrize("maintenance", ["compact", "repair"])
def test_archive_version_retains_only_displaced_pinned_members_until_last_reader(tmp_path, monkeypatch, maintenance):
    from workflow.support.gene_family_output_store import (
        ArchiveReferenceError,
        ArchiveVersionReferences,
        MemberVersion,
    )

    old_name, sibling = "OG0000001.txt", "OG0000002.txt"
    out = tmp_path / "results"
    out.mkdir()
    (out / old_name).write_bytes(b"old")
    (out / sibling).write_bytes(b"not pinned")
    archive_completed_outputs(
        tmp_path, "orthogroup", ["OG0000001", "OG0000002"], orthogroup_id_from_name, include_incomplete=True,
    )
    store = GeneFamilyOutputStore(tmp_path)
    original = store.source_artifact("results", old_name)
    version = MemberVersion(original.logical_path, original.generation, original.sha256)
    first = store.reserve_archive_versions("reader-version-one", [version], max_bytes=3)
    second = store.reserve_archive_versions("reader-version-two", [version], max_bytes=3)
    with pytest.raises(ArchiveReferenceError, match="capacity exceeded"):
        another = store.source_artifact("results", sibling)
        another_version = MemberVersion(another.logical_path, another.generation, another.sha256)
        store.reserve_archive_versions("reader-over-capacity", [another_version], max_bytes=3)

    _publish_versioned_artifact(tmp_path, old_name, b"new")
    if maintenance == "compact":
        compact_archives(tmp_path, "orthogroup")
    else:
        _publish_versioned_artifact(tmp_path, sibling, b"new sibling")
        repair_archive_index(tmp_path, remove_orphans=True)

    refs = ArchiveVersionReferences(store.archive_root)
    location = refs.member("reader-version-one", first, version)
    pack = Path(location.zip_path)
    assert pack.is_relative_to(refs.retained)
    assert not original.zip_path.exists()
    with zipfile.ZipFile(pack) as archive:
        assert set(archive.namelist()) == {original.logical_path, MANIFEST_MEMBER}
    with store.open_archive_version("reader-version-two", second, version) as stream:
        assert stream.read() == b"old"
    with store.open_binary("results", old_name) as stream:
        assert stream.read() == b"new"
    store.release_archive_versions("reader-version-one", first)
    assert pack.exists()
    unlink = Path.unlink

    def fail_retained_removal(path, *args, **kwargs):
        if path == pack:
            raise OSError("simulated interruption before retained ZIP removal")
        return unlink(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "unlink", fail_retained_removal)
        with pytest.raises(OSError, match="simulated interruption"):
            store.release_archive_versions("reader-version-two", second)
    assert pack.exists()
    store.release_archive_versions("reader-version-two", second)
    assert not pack.exists()
    with pytest.raises(ArchiveReferenceError, match="No held reference"):
        with store.open_archive_version("reader-version-two", second, version):
            pass


def test_archive_reference_failed_first_registration_keeps_valid_catalogue(tmp_path):
    from workflow.support.gene_family_output_store import (
        ArchiveReferenceError,
        ArchiveVersionReferences,
        MemberVersion,
    )

    artifact = _publish_versioned_artifact(tmp_path, "OG0000001.txt", b"payload")
    store = GeneFamilyOutputStore(tmp_path)
    refs = ArchiveVersionReferences(store.archive_root)
    version = MemberVersion(artifact.logical_path, artifact.generation, artifact.sha256)
    with pytest.raises(ArchiveReferenceError, match="No archive reference catalogue"):
        store.release_archive_versions("missing-reader-id", "a" * 64)
    assert not refs.path.exists()
    with pytest.raises(ArchiveReferenceError, match="capacity exceeded"):
        store.reserve_archive_versions("reader-small-quota", [version], max_bytes=1)
    assert not refs.has_references()
    selection = store.reserve_archive_versions("reader-large-quota", [version], max_bytes=7)
    assert store.reserve_archive_versions("reader-large-quota", [version], max_bytes=7) == selection
    with pytest.raises(ArchiveReferenceError, match="releasing active version references"):
        purge_archives(tmp_path, "orthogroup")
    store.release_archive_versions("reader-large-quota", selection)
    assert not refs.has_references()
