import argparse
import csv
import gc
import json
import math
import sqlite3
import subprocess
import sys
import weakref
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pandas
import pytest

from workflow.support.gene_family_output_store import archive_completed_outputs, family_context

SCRIPT_PATH = Path(__file__).resolve().parents[1] / "support" / "generate_orthogroup_database.py"


def load_module():
    spec = spec_from_file_location("generate_orthogroup_database", SCRIPT_PATH)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_changed_archive_generation_cannot_publish_database(tmp_path, monkeypatch):
    mod = load_module()
    root = tmp_path / 'families'
    root.mkdir()
    database = tmp_path / 'published.db'
    database.write_bytes(b'existing database')
    private = tmp_path / 'build.db'
    private.write_bytes(b'new database')
    def build(args, parser, store):
        store.archive_root.mkdir()
        (store.archive_root / 'index.epoch').write_text('changed')
        return private, database, 'replace', True
    monkeypatch.setattr(mod, '_populate_database', build)
    with pytest.raises(RuntimeError, match='Archive changed'):
        mod.populate_database(argparse.Namespace(dir_gene_family=str(root)), None)
    assert database.read_bytes() == b'existing database'
    assert private.read_bytes() == b'new database'


@pytest.mark.parametrize('chunksize', [1, 2, 100])
@pytest.mark.parametrize('layout', ['raw', 'zip'])
def test_archive_chunk_reader_matches_whole_file_types_without_metadata_digest(tmp_path, chunksize, monkeypatch, layout):
    mod = load_module()
    root = tmp_path / 'families'
    path = root / 'stat_branch/OG0001_stat.branch.tsv'
    path.parent.mkdir(parents=True)
    path.write_text('number\tlabel\tboolean\n1\t001\tNA\n2.5\t002\tTrue\n3\tlater-text\tFalse\n')
    expected = pandas.concat(list(mod.read_csv_chunks(str(path), ['number', 'label', 'boolean'],
                                                     chunksize, None, None, None)), ignore_index=True)
    if layout == 'zip':
        archive_completed_outputs(root, 'orthogroup', {'OG0001'}, lambda name: name.split('_')[0])
    store = mod.GeneFamilyOutputStore(root)
    def reject(*args):
        raise AssertionError('TSV reader must not request content hashes')
    monkeypatch.setattr(store, 'artifact', reject)
    chunks = list(mod.read_csv_chunks(str(path), ['number', 'label', 'boolean'], chunksize,
                                      store, 'stat_branch', path.name))
    assert all(len(chunk) <= chunksize for chunk in chunks)
    pandas.testing.assert_frame_equal(pandas.concat(chunks, ignore_index=True), expected)


def stat_tree_frame(**extra_columns):
    row = {"num_branch": 3, "num_spe": 1, "num_dup": 0, "num_sp": 2}
    row.update(extra_columns)
    return pandas.DataFrame([row])


def stat_branch_frame(**extra_columns):
    row = {"branch_id": 0, "node_name": "n0", "num_sp": 2, "so_event": "S"}
    row.update(extra_columns)
    return pandas.DataFrame([row])


def test_read_header_columns_returns_tsv_header_columns(tmp_path):
    mod = load_module()
    infile = tmp_path / "sample.tsv"
    infile.write_text("col1\tcol2\tcol3\n1\t2\t3\n", encoding="utf-8")

    assert mod.read_header_columns(str(infile)) == ["col1", "col2", "col3"]


@pytest.mark.parametrize('layout', ['files', 'store', 'zip'])
@pytest.mark.parametrize('encoding', ['quoted', 'bom', 'quoted_bom'])
def test_database_builder_accepts_encoded_headers(tmp_path, layout, encoding):
    from workflow.support.gene_family_output_store import convert_storage_to_zip

    root = tmp_path / 'families'
    tree = root / 'stat_tree'
    branch = root / 'stat_branch'
    tree.mkdir(parents=True)
    branch.mkdir()
    optional = {'metric_plain': 1.25} if encoding == 'bom' else {
        'metric\tα': 1.25, 'metric\nline': 2.5, 'quote"label': 4, ' spaced metric ': 1}
    frames = [(stat_tree_frame(**optional), tree / 'OG0001_stat.tree.tsv'),
              (stat_branch_frame(), branch / 'OG0001_stat.branch.tsv')]
    for frame, path in frames:
        frame.to_csv(path, sep='\t', index=False,
                     quoting=csv.QUOTE_ALL if 'quoted' in encoding else csv.QUOTE_MINIMAL,
                     encoding='utf-8-sig' if 'bom' in encoding else 'utf-8')
        assert pandas.read_csv(path, sep='\t').columns.tolist() == frame.columns.tolist()
    if layout == 'zip':
        convert_storage_to_zip(root, 'orthogroup', ['OG0001'], lambda name: name.split('_')[0])
    database = tmp_path / 'result.db'
    command = [sys.executable, str(SCRIPT_PATH), '--dbpath', str(database),
               '--dir_stat_tree', str(tree), '--dir_stat_branch', str(branch), '--ncpu', '1']
    if layout != 'files':
        command.extend(['--dir_gene_family', str(root)])
    proc = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    with sqlite3.connect(database) as conn:
        cursor = conn.execute('SELECT * FROM tree')
        names = [column[0] for column in cursor.description]
        row = dict(zip(names, cursor.fetchone(), strict=True))
    assert row['orthogroup'] == 'OG0001'
    for name, value in optional.items():
        assert row[name] == value


@pytest.mark.parametrize('layout', ['raw', 'zip'])
@pytest.mark.parametrize('table', ['tree', 'scan'])
@pytest.mark.parametrize('encoding', ['plain', 'quoted_bom'])
def test_wide_duplicate_headers_remain_fatal_before_database_replacement(tmp_path, layout, table, encoding):
    from workflow.support.gene_family_output_store import convert_storage_to_zip

    mod = load_module()
    root = tmp_path / 'families'
    tree = root / 'stat_tree'
    branch = root / 'stat_branch'
    scan = root / 'csubst_scan'
    for directory in (tree, branch, scan):
        directory.mkdir(parents=True)
    stat_tree_frame().to_csv(tree / 'OG0001_stat.tree.tsv', sep='\t', index=False)
    stat_branch_frame().to_csv(branch / 'OG0001_stat.branch.tsv', sep='\t', index=False)
    if table == 'tree':
        path = tree / 'OG0001_stat.tree.tsv'
        columns = sorted(mod.STAT_TABLE_REQUIRED_COLUMNS['tree'])
    else:
        path = scan / 'OG0001_csubst_scan.tsv'
        columns = sorted(mod.CSUBST_SCAN_BASELINE_COLUMNS[mod.AA_CHANGE_TABLE])
    columns += [f'optional_{i}' for i in range(2048)]
    columns += ['repeated_z', 'repeated_α', 'repeated_z', 'repeated_a', 'repeated_a', 'repeated_α']
    with path.open('w', encoding='utf-8-sig' if encoding == 'quoted_bom' else 'utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', quoting=csv.QUOTE_ALL if encoding == 'quoted_bom' else csv.QUOTE_MINIMAL)
        writer.writerow(columns)
        writer.writerow(['1'] * len(columns))
    if layout == 'zip':
        convert_storage_to_zip(root, 'orthogroup', ['OG0001'], lambda name: name.split('_')[0])
    database = tmp_path / 'published.db'
    original = b'published database must survive duplicate header rejection'
    database.write_bytes(original)
    proc = subprocess.run([sys.executable, str(SCRIPT_PATH), '--dbpath', str(database), '--overwrite', '1',
        '--dir_gene_family', str(root), '--dir_stat_tree', str(tree), '--dir_stat_branch', str(branch),
        '--dir_csubst_aa_change', str(scan)], cwd=tmp_path, capture_output=True, text=True)
    assert proc.returncode != 0
    assert 'duplicate columns: repeated_a, repeated_z, repeated_α' in proc.stderr
    assert database.read_bytes() == original
    assert not list(tmp_path.glob('.published.db.*.tmp'))


def test_process_files_uses_single_read_csv_call(tmp_path, monkeypatch):
    mod = load_module()
    infile = tmp_path / "OG0001.test.tsv"
    pandas.DataFrame({"a": [1, 2], "b": [3, 4]}).to_csv(infile, sep="\t", index=False)

    call_count = {"n": 0}
    original_read_csv = mod.pd.read_csv

    def spy_read_csv(*args, **kwargs):
        call_count["n"] += 1
        return original_read_csv(*args, **kwargs)

    monkeypatch.setattr(mod.pd, "read_csv", spy_read_csv)
    out = mod.process_files(str(infile), ["orthogroup", "a", "b"])

    assert call_count["n"] == 1
    assert out.columns.tolist() == ["orthogroup", "a", "b"]
    assert out["orthogroup"].iloc[0] == "OG0001"


def test_process_files_raises_when_required_columns_are_missing(tmp_path):
    mod = load_module()
    infile = tmp_path / "OG0002.test.tsv"
    pandas.DataFrame({"a": [1], "b": [2]}).to_csv(infile, sep="\t", index=False)

    with pytest.raises(ValueError, match="Missing required columns"):
        mod.process_files(str(infile), ["orthogroup", "a", "b", "c"])


def test_process_files_can_fill_missing_optional_columns(tmp_path):
    mod = load_module()
    infile = tmp_path / "OG0003.csubst_scan.tsv"
    pandas.DataFrame({"a": [1], "b": [2]}).to_csv(infile, sep="\t", index=False)

    out = mod.process_files(
        str(infile),
        ["orthogroup", "a", "b", "future_optional"],
        fill_missing_columns=True,
    )

    assert out.columns.tolist() == ["orthogroup", "a", "b", "future_optional"]
    assert pandas.isna(out.loc[0, "future_optional"])


@pytest.mark.parametrize("chunk_size", [1, 2, 4, 100])
def test_chunked_reader_preserves_whole_file_values_types_and_optional_columns(tmp_path, chunk_size):
    mod = load_module()
    infile = tmp_path / "OG0001_stat.branch.tsv"
    infile.write_text("number\tlabel\n1\t001\n2\t002\n3.5\tlater-text\n4\t\n")
    columns = ["orthogroup", "number", "label", "optional"]
    expected = mod.process_files(str(infile), columns, fill_missing_columns=True)
    chunks = list(mod.iter_processed_file_chunks(str(infile), columns,
                                                 fill_missing_columns=True, chunksize=chunk_size))
    assert all(len(chunk) <= chunk_size for chunk in chunks)
    pandas.testing.assert_frame_equal(pandas.concat(chunks, ignore_index=True), expected)


@pytest.mark.parametrize("chunk_size", [1, 2, 4])
@pytest.mark.parametrize("values", [
    ["NA", "NA", "True", "False"],
    ["True", "False", "NA", "True"],
    ["True", "False", "2", "3"],
    ["NA", "NA", "001", "later-text"],
])
def test_chunked_reader_keeps_null_and_boolean_sql_types(tmp_path, chunk_size, values):
    mod = load_module()
    infile = tmp_path / "OG0001_stat.branch.tsv"
    infile.write_text("id\tvalue\n" + "".join(f"{index}\t{value}\n" for index, value in enumerate(values)))
    columns = ["orthogroup", "id", "value"]
    expected = mod.process_files(str(infile), columns)
    reference = mod.sqlalchemy.create_engine("sqlite://")
    streamed = mod.sqlalchemy.create_engine("sqlite://")
    try:
        with reference.begin() as connection:
            expected.to_sql("branch", connection, index=False)
        for chunk in mod.iter_processed_file_chunks(str(infile), columns, chunksize=chunk_size):
            with streamed.begin() as connection:
                chunk.to_sql("branch", connection, index=False, if_exists="append")
        for query in ("PRAGMA table_info(branch)", "SELECT * FROM branch ORDER BY id"):
            with reference.connect() as left, streamed.connect() as right:
                assert left.exec_driver_sql(query).fetchall() == right.exec_driver_sql(query).fetchall()
    finally:
        reference.dispose()
        streamed.dispose()


def test_file_chunk_scheduler_does_not_read_every_file_ahead_of_consumer(tmp_path, monkeypatch):
    mod = load_module()
    started = set()
    closed = set()

    def reader(path, *_args, **_kwargs):
        started.add(path)
        try:
            yield pandas.DataFrame({"value": [1]})
            yield pandas.DataFrame({"value": [2]})
        finally:
            closed.add(path)

    monkeypatch.setattr(mod, "iter_processed_file_chunks", reader)
    jobs = (("branch", str(tmp_path / f"OG{n}.tsv"), ["value"]) for n in range(100))
    chunks = mod.bounded_file_chunks(jobs, max_workers=2, chunksize=1)
    first = next(chunks)
    assert first[2]["value"].tolist() == [1]
    assert 1 <= len(started) <= 4
    chunks.close()
    assert closed == started


def test_database_releases_consumed_input_frames_before_indexing(tmp_path, monkeypatch):
    mod = load_module()
    monkeypatch.chdir(tmp_path)
    tree_dir = tmp_path / "stat_tree"
    branch_dir = tmp_path / "stat_branch"
    tree_dir.mkdir()
    branch_dir.mkdir()
    for number in range(16):
        stat_tree_frame().to_csv(tree_dir / f"OG{number}_stat.tree.tsv", sep="\t", index=False)
        pandas.concat([stat_branch_frame()] * 8, ignore_index=True).to_csv(
            branch_dir / f"OG{number}_stat.branch.tsv", sep="\t", index=False)
    references = []
    original_reader = mod.read_csv_chunks
    original_indexes = mod.create_indexes

    def read(*args, **kwargs):
        for frame in original_reader(*args, **kwargs):
            references.append(weakref.ref(frame))
            yield frame

    def check_released(*args, **kwargs):
        gc.collect()
        assert references
        assert not any(reference() is not None for reference in references)
        return original_indexes(*args, **kwargs)

    monkeypatch.setattr(mod, "read_csv_chunks", read)
    monkeypatch.setattr(mod, "create_indexes", check_released)
    database = tmp_path / "result.sqlite3"
    monkeypatch.setattr(sys, "argv", [str(SCRIPT_PATH), "--overwrite", "1", "--dbpath", str(database),
                                    "--dir_stat_tree", str(tree_dir), "--dir_stat_branch", str(branch_dir),
                                    "--row_threshold", "3", "--ncpu", "2"])
    mod.main()
    with sqlite3.connect(database) as connection:
        assert connection.execute('SELECT COUNT(*) FROM "tree"').fetchone()[0] == 16
        assert connection.execute('SELECT COUNT(*) FROM "branch"').fetchone()[0] == 128


@pytest.mark.parametrize("condition", ["badtoken", ",1", "ABC,notfloat", "ABC,nan", "ABC,inf", "ABC,1|", "ABC,1,2"])
def test_parse_cutoff_stat_rejects_invalid_conditions(condition):
    with pytest.raises(ValueError, match="cutoff|Cutoff"):
        load_module().parse_cutoff_stat(condition)


def test_cutoff_explicit_empty_and_unknown_column():
    mod = load_module()
    assert mod.parse_cutoff_stat("") == []
    assert mod.parse_cutoff_stat(None) == []
    assert mod.parse_cutoff_stat("A,0.8|B,1.5") == [("A", .8), ("B", 1.5)]
    with pytest.raises(ValueError, match="Unknown cutoff column"):
        mod.apply_cutoff(pandas.DataFrame({"A": [.1, .9]}), "typo,0.8")
    frame = pandas.DataFrame({"A": [None, -1, 1]})
    assert mod.apply_cutoff(frame, "A,-2")["A"].tolist() == [-1, 1]


def test_apply_cutoff_accepts_preparsed_cutoff_list():
    mod = load_module()
    df = pandas.DataFrame(
        [
            {"A": "0.9", "B": "0.1"},
            {"A": "0.7", "B": "0.9"},
            {"A": "0.95", "B": "0.95"},
        ]
    )
    out = mod.apply_cutoff(df, [("A", 0.8), ("B", 0.5)])
    assert out.shape[0] == 1
    assert out.iloc[0]["A"] == "0.95"


def test_gene_family_id_from_path_recognizes_csubst_scan_suffixes():
    mod = load_module()

    assert mod.gene_family_id_from_path("/tmp/OG0001_csubst_scan.tsv") == "OG0001"
    assert mod.gene_family_id_from_path("/tmp/OG0001_csubst_scan_units.tsv") == "OG0001"
    assert mod.gene_family_id_from_path("/tmp/HOG0002.csubst_scan.tsv") == "HOG0002"
    assert mod.gene_family_id_from_path("/tmp/HOG0002.csubst_scan_units.tsv") == "HOG0002"


@pytest.mark.parametrize("chunk_size", [None, 1, 100])
def test_lineage_id_list_reader_preserves_numeric_looking_ids(tmp_path, chunk_size):
    mod = load_module()
    infile = tmp_path / "OG0001_csubst_scan.tsv"
    identifiers = ["001", "9007199254740993", "18446744073709551615"]
    infile.write_text("support_lineage_ids\tnumber\n" + "".join(
        f"{identifier}\t{number}\n" for identifier, number in zip(identifiers, ["1", "2.5", "3"], strict=True)
    ))
    frames = list(mod.iter_processed_file_chunks(
        str(infile), ["orthogroup", "support_lineage_ids", "number"], chunksize=chunk_size,
    ))
    assert pandas.concat(frames)["support_lineage_ids"].tolist() == identifiers
    assert pandas.concat(frames)["number"].tolist() == [1.0, 2.5, 3.0]


@pytest.mark.parametrize("missing_first", [False, True])
def test_database_preserves_lineage_id_text_with_mixed_scan_versions(tmp_path, missing_first):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    scan_dir = tmp_path / "csubst_scan"
    for directory in [stat_tree, stat_branch, scan_dir]:
        directory.mkdir()
    stat_tree_frame().to_csv(stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame().to_csv(stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False)
    identifiers = ["001", "9007199254740993", "18446744073709551615"]
    source = pandas.DataFrame({
        "trait": ["traitA"] * 3,
        "state_change": ["1K", "2K", "3K"],
        "site_rate_categorized": [1.0] * 3,
        "score_rate_enrichment": [2.0] * 3,
        "p_rate_enrichment_asymptotic": [0.01] * 3,
        "q_rate_enrichment_asymptotic_by_trait_match": [0.01] * 3,
        "scan_inference_status": ["exploratory_asymptotic"] * 3,
        "scan_rate_testable": [True] * 3,
        "support_lineage_ids": identifiers,
    })
    source.to_csv(scan_dir / "OG0001_csubst_scan.tsv", sep="\t", index=False)
    if missing_first:
        source.iloc[[0]].drop(columns="support_lineage_ids").to_csv(
            scan_dir / "OG0000_csubst_scan.tsv", sep="\t", index=False,
        )
    database = tmp_path / "scan.db"
    result = subprocess.run([
        sys.executable, str(SCRIPT_PATH), "--overwrite", "1", "--dbpath", str(database),
        "--dir_stat_tree", str(stat_tree), "--dir_stat_branch", str(stat_branch),
        "--dir_csubst_aa_change", str(scan_dir), "--ncpu", "1",
    ], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with sqlite3.connect(database) as connection:
        observed = connection.execute(
            "SELECT support_lineage_ids, typeof(support_lineage_ids) FROM aa_change "
            "WHERE orthogroup='OG0001' ORDER BY state_change"
        ).fetchall()
        assert observed == [(value, "text") for value in identifiers]
        if missing_first:
            assert connection.execute(
                "SELECT support_lineage_ids FROM aa_change WHERE orthogroup='OG0000'"
            ).fetchone() == (None,)


def test_database_builder_computes_analytical_global_bh(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    aa_change = tmp_path / "csubst_scan"
    aa_change_unit = tmp_path / "csubst_scan_units"
    for path in [stat_tree, stat_branch, aa_change, aa_change_unit]:
        path.mkdir()

    stat_tree_frame(tree_metric=1.0).to_csv(stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame(branch_id=1, branch_metric=2.0).to_csv(stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False)
    pandas.DataFrame(
        [
            {
                "trait": "traitA",
                "state_change": "10K",
                "lineage_total": 4,
                "support_lineage_count": 3,
                "support_lineage_fraction": 0.75,
                "support_lineage_ids": "7,11,13",
                "site_rate": 0.15,
                "site_rate_categorized": 2.0,
                "p_rate_enrichment_asymptotic": 1e-7,
                "p_rate_enrichment_empirical": 2e-6,
                "score_rate_enrichment": 0.03,
                "scan_inference_status": "exploratory_asymptotic",
                "scan_rate_testable": True,
                "q_rate_enrichment_asymptotic_by_trait_match": 0.04,
                "q_rate_enrichment_empirical_by_trait_match": 0.05,
            },
            {
                "trait": "traitA",
                "state_change": "12S",
                "lineage_total": 4,
                "support_lineage_count": 1,
                "support_lineage_fraction": 0.25,
                "support_lineage_ids": "11",
                "site_rate": 0.25,
                "site_rate_categorized": 3.0,
                "p_rate_enrichment_asymptotic": 0.04,
                "p_rate_enrichment_empirical": 0.50,
                "score_rate_enrichment": 0.50,
                "scan_inference_status": "exploratory_asymptotic",
                "scan_rate_testable": True,
                "q_rate_enrichment_asymptotic_by_trait_match": 0.60,
                "q_rate_enrichment_empirical_by_trait_match": 0.70,
            },
        ]
    ).to_csv(aa_change / "OG0001_csubst_scan.tsv", sep="\t", index=False)
    assert "1e-07" in (aa_change / "OG0001_csubst_scan.tsv").read_text(encoding="utf-8")
    pandas.DataFrame(
        [
            {"trait": "traitA", "unit_id": 1, "matched_leaf_names": "Species_A", "fg_clade_branch_ids": "1,2"},
            {"trait": "traitA", "unit_id": 2, "matched_leaf_names": "Species_B", "fg_clade_branch_ids": "3,4"},
        ]
    ).to_csv(aa_change_unit / "OG0001_csubst_scan_units.tsv", sep="\t", index=False)

    db_path = tmp_path / "gg_orthogroup.db"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--dir_csubst_aa_change",
            str(aa_change),
            "--dir_csubst_aa_change_unit",
            str(aa_change_unit),
            "--ncpu",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr

    with sqlite3.connect(db_path) as conn:
        tables = {row[0] for row in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        assert "aa_change" in tables
        assert "aa_change_unit" in tables
        assert {row[1] for row in conn.execute("PRAGMA table_info(aa_change)") if row[1].endswith("_global")} == {"q_rate_enrichment_asymptotic_global"}
        assert conn.execute("SELECT test_count, undefined_count FROM aa_change_fdr_metadata").fetchone() == (2, 0)
        assert [row[0] for row in conn.execute("SELECT q_rate_enrichment_asymptotic_global FROM aa_change ORDER BY state_change")] == pytest.approx([2e-7, 0.04])
        assert conn.execute(
            "SELECT lineage_total, support_lineage_count, support_lineage_fraction, "
            "support_lineage_ids FROM aa_change ORDER BY state_change"
        ).fetchall() == [(4, 3, 0.75, "7,11,13"), (4, 1, 0.25, "11")]
        aa_df = pandas.read_sql_query(
            "SELECT orthogroup, state_change, site_rate, site_rate_categorized, "
            "q_rate_enrichment_empirical_by_trait_match, p_rate_enrichment_asymptotic, "
            "p_rate_enrichment_empirical FROM aa_change ORDER BY state_change",
            conn,
        )
        unit_df = pandas.read_sql_query(
            "SELECT orthogroup, unit_id, fg_clade_branch_ids FROM aa_change_unit ORDER BY unit_id",
            conn,
        )

    assert aa_df["orthogroup"].tolist() == ["OG0001", "OG0001"]
    assert math.isclose(aa_df.loc[0, "p_rate_enrichment_asymptotic"], 1e-7)
    assert math.isclose(aa_df.loc[1, "p_rate_enrichment_asymptotic"], 0.04)
    assert math.isclose(aa_df.loc[0, "p_rate_enrichment_empirical"], 2e-6)
    assert math.isclose(aa_df.loc[1, "p_rate_enrichment_empirical"], 0.5)
    assert aa_df["site_rate"].tolist() == [0.15, 0.25]
    assert aa_df["site_rate_categorized"].tolist() == [2.0, 3.0]
    assert aa_df["q_rate_enrichment_empirical_by_trait_match"].tolist() == [0.05, 0.7]
    assert unit_df["orthogroup"].tolist() == ["OG0001", "OG0001"]
    assert unit_df["fg_clade_branch_ids"].tolist() == ["1,2", "3,4"]


@pytest.mark.parametrize("legacy_layout", [False, True])
def test_database_builder_reads_stat_tables_from_zip_shards(
    tmp_path,
    legacy_layout,
):
    root = tmp_path / "orthogroup"
    family_id = "OG0001"
    genecount = tmp_path / "Orthogroups.GeneCount.selected.tsv"
    genecount.write_text("Orthogroup\tTotal\nOG0001\t1\n", encoding="utf-8")
    stat_tree_subdir = "stat.tree" if legacy_layout else "stat_tree"
    stat_branch_subdir = "stat.branch" if legacy_layout else "stat_branch"
    for subdir, frame in (
        (stat_tree_subdir, stat_tree_frame(tree_metric=1.25)),
        (stat_branch_subdir, pandas.concat([
            stat_branch_frame(branch_id=index, branch_metric=2.5 + index) for index in range(3)
        ], ignore_index=True)),
        ("tree_plot", None),
    ):
        suffix = {
            stat_tree_subdir: (
                ".stat.tree.tsv" if legacy_layout else "_stat.tree.tsv"
            ),
            stat_branch_subdir: (
                ".stat.branch.tsv" if legacy_layout else "_stat.branch.tsv"
            ),
            "tree_plot": ".tree_plot.pdf" if legacy_layout else "_tree_plot.pdf",
        }[subdir]
        path = root / subdir / f"{family_id}{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        if frame is None:
            path.write_bytes(b"%PDF-test\n")
        else:
            frame.to_csv(path, sep="\t", index=False)
    family_ids, family_from_name = family_context("orthogroup", genecount=genecount)
    archive_completed_outputs(root, "orthogroup", family_ids, family_from_name)

    db_path = root / "gg_orthogroup.db"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_gene_family",
            str(root),
            "--dir_stat_tree",
            str(root / stat_tree_subdir),
            "--dir_stat_branch",
            str(root / stat_branch_subdir),
            "--ncpu",
            "1",
            "--row_threshold",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 0, proc.stderr
    assert not (root / stat_tree_subdir).exists()
    with sqlite3.connect(db_path) as conn:
        tree = pandas.read_sql_query("SELECT orthogroup, tree_metric FROM tree", conn)
        branch = pandas.read_sql_query("SELECT orthogroup, branch_metric FROM branch", conn)
    assert tree.to_dict("records") == [{"orthogroup": family_id, "tree_metric": 1.25}]
    assert branch.to_dict("records") == [
        {"orthogroup": family_id, "branch_metric": 2.5 + index} for index in range(3)
    ]


def test_database_builder_rejects_legacy_scan_schema_before_overwriting_database(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    aa_change = tmp_path / "csubst_scan"
    aa_change_unit = tmp_path / "csubst_scan_units"
    for path in [stat_tree, stat_branch, aa_change, aa_change_unit]:
        path.mkdir()

    stat_tree_frame(tree_metric=1.0).to_csv(stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame(branch_metric=2.0).to_csv(stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False)
    pandas.DataFrame(
        [{"trait": "traitA", "state_change": "10K", "p_rate_enrichment_asymptotic": 0.01}]
    ).to_csv(aa_change / "OG0001_csubst_scan.tsv", sep="\t", index=False)
    pandas.DataFrame(
        [{"trait": "traitA", "unit_id": 1}]
    ).to_csv(aa_change_unit / "OG0001_csubst_scan_units.tsv", sep="\t", index=False)

    db_path = tmp_path / "gg_orthogroup.db"
    original_database = b"existing database must survive schema preflight"
    db_path.write_bytes(original_database)
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--dir_csubst_aa_change",
            str(aa_change),
            "--dir_csubst_aa_change_unit",
            str(aa_change_unit),
            "--ncpu",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )

    assert proc.returncode != 0
    assert "Unsupported legacy CSUBST scan TSV schema" in proc.stderr
    assert "site_rate_categorized" in proc.stderr
    assert "fg_clade_branch_ids" in proc.stderr
    assert "Regenerate legacy CSUBST scan outputs" in proc.stderr
    assert db_path.read_bytes() == original_database


def test_scan_schema_preflight_allows_different_optional_column_sets(tmp_path):
    mod = load_module()
    aa_change = tmp_path / "csubst_scan"
    aa_change.mkdir()
    pandas.DataFrame(
        [
            {
                "trait": "traitA",
                "state_change": "A10V",
                "p_rate_enrichment_asymptotic": 0.01,
                "site_rate_categorized": 2.0,
                "score_rate_enrichment": 0.03,
                "scan_inference_status": "exploratory_asymptotic",
                "scan_rate_testable": True,
                "q_rate_enrichment_asymptotic_by_trait_match": 0.04,
                "q_rate_enrichment_empirical_by_trait_match": 0.05,
            }
        ]
    ).to_csv(aa_change / "OG0001_csubst_scan.tsv", sep="\t", index=False)
    pandas.DataFrame(
        [
            {
                "trait": "traitA",
                "state_change": "A20V",
                "p_rate_enrichment_asymptotic": 0.02,
                "site_rate_categorized": 3.0,
                "score_rate_enrichment": 0.06,
                "scan_inference_status": "exploratory_asymptotic",
                "scan_rate_testable": True,
                "q_rate_enrichment_asymptotic_by_trait_match": 0.07,
                "q_rate_enrichment_empirical_by_trait_match": 0.08,
                "future_optional_metric": 42.0,
            }
        ]
    ).to_csv(aa_change / "OG0002_csubst_scan.tsv", sep="\t", index=False)

    mod.validate_csubst_scan_schemas([(mod.AA_CHANGE_TABLE, str(aa_change))])


def test_database_builder_imports_variable_current_scan_columns(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    aa_change = tmp_path / "csubst_scan"
    aa_change_unit = tmp_path / "csubst_scan_units"
    for path in [stat_tree, stat_branch, aa_change, aa_change_unit]:
        path.mkdir()

    stat_tree_frame(tree_metric=1.0).to_csv(stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame(branch_metric=2.0).to_csv(stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False)
    baseline = {
        "trait": "traitA",
        "site_rate_categorized": 2.0,
        "p_rate_enrichment_asymptotic": 0.01,
        "score_rate_enrichment": 0.03,
        "scan_inference_status": "exploratory_asymptotic",
        "scan_rate_testable": True,
        "q_rate_enrichment_asymptotic_by_trait_match": 0.04,
        "q_rate_enrichment_empirical_by_trait_match": 0.05,
    }
    pandas.DataFrame([{**baseline, "state_change": "A10V"}]).to_csv(
        aa_change / "OG0001_csubst_scan.tsv", sep="\t", index=False
    )
    pandas.DataFrame([{**baseline, "state_change": "A20V", "future_optional_metric": 42.0}]).to_csv(
        aa_change / "OG0002_csubst_scan.tsv", sep="\t", index=False
    )

    db_path = tmp_path / "gg_orthogroup.db"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--dir_csubst_aa_change",
            str(aa_change),
            "--dir_csubst_aa_change_unit",
            str(aa_change_unit),
            "--ncpu",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr

    with sqlite3.connect(db_path) as conn:
        observed = conn.execute(
            "SELECT orthogroup, future_optional_metric FROM aa_change ORDER BY orthogroup"
        ).fetchall()
    assert observed == [("OG0001", None), ("OG0002", 42.0)]


def test_database_builder_fills_missing_optional_stat_columns_with_null(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    stat_tree.mkdir()
    stat_branch.mkdir()

    stat_tree_frame(hyphy_relax_pvalue_is_terrestrial=0.01).to_csv(
        stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False
    )
    stat_tree_frame().to_csv(
        stat_tree / "OG0002_stat.tree.tsv", sep="\t", index=False
    )
    stat_branch_frame(pfam_domain="PF00001").to_csv(
        stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False
    )
    stat_branch_frame().to_csv(
        stat_branch / "OG0002_stat.branch.tsv", sep="\t", index=False
    )

    db_path = tmp_path / "gg_orthogroup.db"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--ncpu",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 0, proc.stderr
    with sqlite3.connect(db_path) as conn:
        tree_rows = conn.execute(
            "SELECT orthogroup, hyphy_relax_pvalue_is_terrestrial "
            "FROM tree ORDER BY orthogroup"
        ).fetchall()
        branch_rows = conn.execute(
            "SELECT orthogroup, pfam_domain FROM branch ORDER BY orthogroup"
        ).fetchall()
    assert tree_rows == [("OG0001", 0.01), ("OG0002", None)]
    assert branch_rows == [("OG0001", "PF00001"), ("OG0002", None)]


def test_database_builder_rejects_missing_structural_stat_columns(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    stat_tree.mkdir()
    stat_branch.mkdir()

    malformed_tree = stat_tree_frame().drop(columns=["num_sp"])
    malformed_tree.to_csv(stat_tree / "OG0001_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame().to_csv(
        stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False
    )

    db_path = tmp_path / "gg_orthogroup.db"
    original_database = b"existing database must survive structural schema preflight"
    db_path.write_bytes(original_database)
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--ncpu",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )

    assert proc.returncode != 0
    assert "invalid structural TSV schemas" in proc.stderr
    assert "missing structural columns: num_sp" in proc.stderr
    assert db_path.read_bytes() == original_database


def test_database_builder_fails_when_any_input_file_is_empty(tmp_path):
    stat_tree = tmp_path / "stat_tree"
    stat_branch = tmp_path / "stat_branch"
    stat_tree.mkdir()
    stat_branch.mkdir()
    (stat_tree / "OG0001_stat.tree.tsv").write_text("", encoding="utf-8")
    stat_tree_frame().to_csv(
        stat_tree / "OG0002_stat.tree.tsv", sep="\t", index=False
    )
    stat_branch_frame().to_csv(
        stat_branch / "OG0001_stat.branch.tsv", sep="\t", index=False
    )

    db_path = tmp_path / "gg_orthogroup.db"
    original_database = b"existing completed database"
    db_path.write_bytes(original_database)
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--overwrite",
            "1",
            "--dbpath",
            str(db_path),
            "--dir_stat_tree",
            str(stat_tree),
            "--dir_stat_branch",
            str(stat_branch),
            "--ncpu",
            "1",
            "--row_threshold",
            "1",
        ],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )

    assert proc.returncode != 0
    assert "input file is empty" in proc.stderr
    assert db_path.read_bytes() == original_database
    assert list(tmp_path.glob(".gg_orthogroup.db.*.tmp")) == []


def test_import_has_no_logfile_side_effect(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    log_path = tmp_path / "generate_orthogroup_database.log"
    assert not log_path.exists()
    load_module()
    assert not log_path.exists()


def test_visible_entries_and_has_visible_entries_ignore_hidden_files(tmp_path):
    mod = load_module()
    directory = tmp_path / "d"
    directory.mkdir()
    (directory / ".DS_Store").write_text("", encoding="utf-8")
    (directory / "data.tsv").write_text("a\tb\n1\t2\n", encoding="utf-8")

    entries = mod.visible_entries(str(directory))
    assert entries == ["data.tsv"]
    assert mod.has_visible_entries(str(directory)) is True

    only_hidden = tmp_path / "only_hidden"
    only_hidden.mkdir()
    (only_hidden / ".keep").write_text("", encoding="utf-8")
    assert mod.visible_entries(str(only_hidden)) == []
    assert mod.has_visible_entries(str(only_hidden)) is False


def test_visible_files_returns_only_non_hidden_regular_files(tmp_path):
    mod = load_module()
    directory = tmp_path / "d"
    directory.mkdir()
    (directory / "table.tsv").write_text("a\tb\n1\t2\n", encoding="utf-8")
    (directory / ".DS_Store").write_text("", encoding="utf-8")
    (directory / "nested").mkdir()

    assert mod.visible_files(str(directory)) == ["table.tsv"]


def test_empty_csubst_cb_prefix_does_not_scan_working_directory(tmp_path, monkeypatch):
    mod = load_module()
    (tmp_path / "unrelated_directory").mkdir()
    monkeypatch.chdir(tmp_path)

    assert mod.discover_csubst_cb_dirs("") == []


def test_analytical_bh_handles_ties_missing_and_original_order():
    mod = load_module()
    observed = mod.calculate_bh_fdr([0.04, 0.01, 0.01, float("nan"), 1.0, 0.0])
    assert observed[[0, 1, 2, 4, 5]].tolist() == pytest.approx([0.05, 1/60, 1/60, 1.0, 0.0])
    assert math.isnan(observed[3])


@pytest.mark.parametrize("values", [[-0.01], [1.01], [float("inf")], ["invalid"]])
def test_analytical_bh_rejects_invalid_input(values):
    with pytest.raises(ValueError):
        load_module().calculate_bh_fdr(values)


def legacy_analytical_bh_reference(np, pvalues):
    """Freeze the original arithmetic order to detect float-bit changes."""
    values = pandas.to_numeric(pandas.Series(pvalues), errors="raise").to_numpy(dtype=float, na_value=np.nan)
    qvalues = np.full(values.shape, np.nan)
    positions = np.flatnonzero(np.isfinite(values))
    if positions.size:
        order = np.argsort(values[positions], kind="stable")
        ranked_positions = positions[order]
        adjusted = values[ranked_positions] * positions.size / np.arange(1, positions.size + 1)
        qvalues[ranked_positions] = np.minimum(1.0, np.minimum.accumulate(adjusted[::-1])[::-1])
    return qvalues


@pytest.mark.parametrize("input_kind", ["readonly", "noncontiguous", "nullable"])
@pytest.mark.parametrize("profile", ["edge_values", "ties"])
def test_analytical_bh_preserves_float_bits_and_input_storage(input_kind, profile):
    mod = load_module()
    np = mod.np
    if profile == "edge_values":
        data = np.array([
            -0.0, 0.0, np.nextafter(0.0, 1.0), 1e-300, np.nan,
            0.04, 0.01, 0.01, np.nextafter(1.0, 0.0), 1.0, -0.0,
        ])
    else:
        data = np.resize(np.array([0.04, np.nan, 0.01, -0.0, 0.01, 0.0, 1.0]), 4099)
    if input_kind == "nullable":
        supplied = pandas.Series(data, dtype="Float64", name="analytical_p", index=np.arange(len(data)) * 3)
        original = supplied.copy(deep=True)
    else:
        storage = np.full(len(data) * 2, 0.123)
        storage[::2] = data
        supplied = storage[::2] if input_kind == "noncontiguous" else data
        original = storage.copy() if input_kind == "noncontiguous" else data.copy()
        if input_kind == "readonly":
            supplied.setflags(write=False)
    expected = legacy_analytical_bh_reference(np, supplied)

    observed = mod.calculate_bh_fdr(supplied)

    assert observed.dtype == np.dtype("float64")
    np.testing.assert_array_equal(observed.view(np.uint64), expected.view(np.uint64))
    if input_kind == "nullable":
        pandas.testing.assert_series_equal(supplied, original)
    else:
        retained = storage if input_kind == "noncontiguous" else supplied
        np.testing.assert_array_equal(retained.view(np.uint64), original.view(np.uint64))
        assert not np.shares_memory(observed, supplied)


@pytest.mark.parametrize("invalid", [float("-inf"), -5e-324, 1.0000000000000002])
@pytest.mark.parametrize("nullable", [False, True])
def test_analytical_bh_rejection_preserves_input_at_probability_boundaries(invalid, nullable):
    mod = load_module()
    np = mod.np
    supplied = np.array([0.01, invalid, 0.2, np.nan])
    if nullable:
        supplied = pandas.Series(supplied, dtype="Float64")
        original = supplied.copy(deep=True)
    else:
        original = supplied.copy()
        supplied.setflags(write=False)

    with pytest.raises(ValueError, match="finite probabilities"):
        mod.calculate_bh_fdr(supplied)

    if nullable:
        pandas.testing.assert_series_equal(supplied, original)
    else:
        np.testing.assert_array_equal(supplied.view(np.uint64), original.view(np.uint64))


def test_analytical_bh_pools_orthogroups_traits_and_matches(tmp_path):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    source = pandas.DataFrame({
        "orthogroup": ["OG1", "OG2", "OG2", "OG3"],
        "trait": ["A", "B", "B", "A"], "scan_match": ["any2spe", "spe2spe", "any2spe", "spe2spe"],
        "p_rate_enrichment_asymptotic": [0.01, 0.04, 0.03, float("nan")],
    })
    source.to_sql("aa_change", engine, index=False)
    mod.add_analytical_aa_change_fdr(engine)
    observed = pandas.read_sql_table("aa_change", engine)
    assert observed["q_rate_enrichment_asymptotic_global"][:3].tolist() == pytest.approx([0.03, 0.04, 0.04])
    assert math.isnan(observed["q_rate_enrichment_asymptotic_global"][3])
    metadata = pandas.read_sql_table("aa_change_fdr_metadata", engine).iloc[0]
    assert (metadata["test_count"], metadata["undefined_count"]) == (3, 1)
    engine.dispose()


@pytest.mark.parametrize("shadow_columns", [
    (), ("rowid",), ("_rowid_",), ("oid",),
    ("rowid", "_rowid_"), ("rowid", "oid"), ("_rowid_", "oid"), ("RoWiD", "_RoWiD_"),
])
def test_analytical_bh_uses_real_row_identity_with_extra_columns(tmp_path, shadow_columns):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    rowids = [-23, 7, 101, 2 ** 53 + 1, 2 ** 63 - 2]
    probabilities = [0.04, 0.01, None, 0.01, 1.0]
    with engine.begin() as conn:
        extra = "".join(f', "{column}" TEXT' for column in shadow_columns)
        conn.exec_driver_sql(
            'CREATE TABLE aa_change (fixture_id INTEGER PRIMARY KEY, '
            'p_rate_enrichment_asymptotic REAL' + extra + ')'
        )
        values = [(rowid, pvalue, *("repeated-label" for _ in shadow_columns))
                  for rowid, pvalue in zip(rowids, probabilities, strict=True)]
        placeholders = ",".join("?" for _ in range(2 + len(shadow_columns)))
        conn.exec_driver_sql(f'INSERT INTO aa_change VALUES ({placeholders})', values)
    mod.add_analytical_aa_change_fdr(engine)
    with engine.connect() as conn:
        observed = conn.exec_driver_sql(
            'SELECT fixture_id, q_rate_enrichment_asymptotic_global FROM aa_change ORDER BY fixture_id'
        ).fetchall()
        assert [row[0] for row in observed] == rowids
        assert [observed[index][1] for index in (0, 1, 3, 4)] == pytest.approx([0.04 * 4 / 3, 0.02, 0.02, 1.0])
        assert observed[2][1] is None
        for column in shadow_columns:
            assert conn.exec_driver_sql(f'SELECT "{column}" FROM aa_change').scalars().all() == ["repeated-label"] * 5
    engine.dispose()


@pytest.mark.parametrize("probabilities", [[], [None, None]])
def test_analytical_bh_records_empty_and_undefined_tests(tmp_path, probabilities):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    pandas.DataFrame({"p_rate_enrichment_asymptotic": probabilities}).to_sql("aa_change", engine, index=False)
    mod.add_analytical_aa_change_fdr(engine)
    with engine.connect() as conn:
        assert conn.exec_driver_sql('SELECT q_rate_enrichment_asymptotic_global FROM aa_change').scalars().all() == [None] * len(probabilities)
        assert conn.exec_driver_sql(
            'SELECT candidate_count, test_count, undefined_count FROM aa_change_fdr_metadata'
        ).one() == (len(probabilities), 0, len(probabilities))
    engine.dispose()


def test_analytical_bh_updates_are_bounded_across_real_batch_boundaries(tmp_path):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    probabilities = ([0.01, None, 0.04, 1.0, 0.0] * 6554) + [0.01, 0.04, None]
    pandas.DataFrame({"p_rate_enrichment_asymptotic": probabilities}).to_sql("aa_change", engine, index=False)
    batch_sizes = []
    def record_batch(conn, cursor, statement, parameters, context, executemany):
        if statement.startswith('UPDATE "aa_change"'):
            batch_sizes.append(len(parameters) if executemany else 1)
    mod.sqlalchemy.event.listen(engine, "before_cursor_execute", record_batch)
    mod.add_analytical_aa_change_fdr(engine)
    assert len(batch_sizes) >= 3
    assert sum(batch_sizes) == len(probabilities)
    assert max(batch_sizes) <= 16384
    with engine.connect() as conn:
        observed = conn.exec_driver_sql('SELECT q_rate_enrichment_asymptotic_global FROM aa_change ORDER BY rowid').scalars().all()
        mod.np.testing.assert_array_equal(mod.np.asarray(observed, dtype=float), mod.calculate_bh_fdr(probabilities))
        assert not conn.exec_driver_sql("SELECT name FROM sqlite_master WHERE name LIKE '_tmp_aa_change_bh%'").all()
    engine.dispose()


def test_analytical_bh_rolls_back_an_earlier_batch_on_later_write_failure(tmp_path):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    count = 16387
    pandas.DataFrame({"p_rate_enrichment_asymptotic": [0.01] * count,
                      "q_rate_enrichment_asymptotic_global": [0.75] * count}).to_sql("aa_change", engine, index=False)
    with engine.begin() as conn:
        conn.exec_driver_sql(
            'CREATE TRIGGER fail_late BEFORE UPDATE OF q_rate_enrichment_asymptotic_global ON aa_change '
            f'WHEN old.rowid = {count} BEGIN SELECT RAISE(ABORT, "injected later-batch failure"); END'
        )
    with pytest.raises(mod.sqlalchemy.exc.IntegrityError, match="injected later-batch failure"):
        mod.add_analytical_aa_change_fdr(engine)
    with engine.connect() as conn:
        assert conn.exec_driver_sql('SELECT count(*) FROM aa_change WHERE q_rate_enrichment_asymptotic_global = 0.75').scalar_one() == count
        assert not mod.sqlalchemy.inspect(conn).has_table("aa_change_fdr_metadata")
    engine.dispose()


def test_analytical_bh_rejects_fully_shadowed_identity_before_writing(tmp_path):
    mod = load_module()
    path = tmp_path / "fdr.sqlite3"
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{path}")
    pandas.DataFrame({"p_rate_enrichment_asymptotic": [0.01, 0.4], "rowid": ["same", "same"],
                      "_rowid_": ["same", "same"], "oid": ["same", "same"]}).to_sql("aa_change", engine, index=False)
    before = path.read_bytes()
    with pytest.raises(ValueError, match="shadow all SQLite rowid aliases"):
        mod.add_analytical_aa_change_fdr(engine)
    engine.dispose()
    assert path.read_bytes() == before


def test_analytical_bh_empty_fully_shadowed_table_still_records_completion(tmp_path):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr.sqlite3'}")
    source = pandas.DataFrame(columns=["p_rate_enrichment_asymptotic", "rowid", "_rowid_", "oid"])
    source.to_sql("aa_change", engine, index=False)
    mod.add_analytical_aa_change_fdr(engine)
    with engine.connect() as conn:
        assert [column["name"] for column in mod.sqlalchemy.inspect(conn).get_columns("aa_change")] == [
            *source.columns, "q_rate_enrichment_asymptotic_global",
        ]
        assert conn.exec_driver_sql('SELECT count(*) FROM aa_change').scalar_one() == 0
        assert conn.exec_driver_sql(
            'SELECT candidate_count, test_count, undefined_count FROM aa_change_fdr_metadata'
        ).one() == (0, 0, 0)
    engine.dispose()


def test_shadowed_fdr_input_cannot_replace_published_database(tmp_path):
    tree, branch, candidates = (tmp_path / name for name in ("tree", "branch", "aa_change"))
    for directory in (tree, branch, candidates):
        directory.mkdir()
    stat_tree_frame().to_csv(tree / "OG1_stat.tree.tsv", sep="\t", index=False)
    stat_branch_frame().to_csv(branch / "OG1_stat.branch.tsv", sep="\t", index=False)
    source = candidates / "OG1_csubst_scan_aa_change.tsv"
    pandas.DataFrame({
        "trait": ["A"], "scan_match": ["any2spe"], "site_rate_categorized": [1],
        "score_rate_enrichment": [1.5], "p_rate_enrichment_asymptotic": [0.01],
        "q_rate_enrichment_asymptotic_by_trait_match": [0.01], "scan_inference_status": ["ok"],
        "scan_rate_testable": [True], "rowid": ["label"], "_rowid_": ["label"], "oid": ["label"],
    }).to_csv(source, sep="\t", index=False)
    database = tmp_path / "published.db"
    database.write_bytes(b"previous completed database")
    previous, original_input = database.read_bytes(), source.read_bytes()
    process = subprocess.run([sys.executable, str(SCRIPT_PATH), "--dbpath", str(database), "--overwrite", "1",
                              "--dir_stat_tree", str(tree), "--dir_stat_branch", str(branch),
                              "--dir_csubst_aa_change", str(candidates), "--ncpu", "1"],
                             cwd=tmp_path, capture_output=True, text=True)
    assert process.returncode != 0
    assert "shadow all SQLite rowid aliases" in process.stderr
    assert database.read_bytes() == previous
    assert source.read_bytes() == original_input


def test_database_write_modes_preserve_existing_and_reject_duplicate_append(tmp_path):
    tree = tmp_path / "stat_tree"
    branch = tmp_path / "stat_branch"
    tree.mkdir()
    branch.mkdir()
    db = tmp_path / "out.db"

    def write_family(family):
        stat_tree_frame().to_csv(tree / f"{family}_stat.tree.tsv", sep="\t", index=False)
        stat_branch_frame().to_csv(branch / f"{family}_stat.branch.tsv", sep="\t", index=False)

    def run(*args):
        return subprocess.run([sys.executable, str(SCRIPT_PATH), "--dbpath", str(db),
                               "--dir_stat_tree", str(tree), "--dir_stat_branch", str(branch), *args],
                              cwd=tmp_path, capture_output=True, text=True)

    write_family("OG1")
    result = run()
    assert result.returncode == 0, result.stderr
    before = db.read_bytes()
    assert run().returncode != 0
    assert db.read_bytes() == before
    result = run("--mode", "append")
    assert result.returncode != 0 and "duplicate families" in result.stderr
    assert db.read_bytes() == before
    for path in list(tree.iterdir()) + list(branch.iterdir()):
        path.unlink()
    write_family("OG2")
    result = run("--mode", "append")
    assert result.returncode == 0, result.stderr
    with sqlite3.connect(db) as connection:
        assert connection.execute("SELECT orthogroup FROM tree ORDER BY orthogroup").fetchall() == [("OG1",), ("OG2",)]
    before = db.read_bytes()
    assert run("--overwrite", "1", "--cutoff_stat", "OCNany2spe,typo").returncode != 0
    assert db.read_bytes() == before
    result = run("--overwrite", "1")
    assert result.returncode == 0, result.stderr
    with sqlite3.connect(db) as connection:
        assert connection.execute("SELECT orthogroup FROM tree").fetchall() == [("OG2",)]


def test_failed_new_database_is_not_published(tmp_path):
    tree = tmp_path / "stat_tree"
    branch = tmp_path / "stat_branch"
    tree.mkdir()
    branch.mkdir()
    stat_tree_frame().to_csv(tree / "OG1_stat.tree.tsv", sep="\t", index=False)
    (branch / "OG1_stat.branch.tsv").write_text("")
    db = tmp_path / "out.db"
    result = subprocess.run([sys.executable, str(SCRIPT_PATH), "--dbpath", str(db),
                             "--dir_stat_tree", str(tree), "--dir_stat_branch", str(branch)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0
    assert not db.exists()
    assert not list(tmp_path.glob(".out.db.*.tmp"))


def test_large_uniform_tsv_spools_exact_frames_without_second_parse(tmp_path, monkeypatch):
    mod = load_module()
    path = tmp_path / 'large.tsv'
    path.write_text('number\tlabel\n' + ''.join(f'{index}\tg{index}\n' for index in range(30000)))
    expected = pandas.read_csv(path, sep='\t')
    original = mod.pd.read_csv
    calls = []
    def read(*args, **kwargs):
        calls.append(kwargs)
        return original(*args, **kwargs)
    monkeypatch.setattr(mod.pd, 'read_csv', read)
    frames = list(mod.read_csv_chunks(path, ['number', 'label'], 4096, None, None, None))
    assert len(calls) == 1
    assert all(len(frame) <= 4096 for frame in frames)
    pandas.testing.assert_frame_equal(pandas.concat(frames, ignore_index=True), expected)


def test_promoted_tsv_preserves_original_lexemes_and_quoted_multiline(tmp_path):
    mod = load_module()
    path = tmp_path / 'promoted.tsv'
    path.write_text('label\tflag\n001\tNA\n002\tTrue\n"late\ttext\nline"\tFalse\n')
    frames = list(mod.read_csv_chunks(path, ['label', 'flag'], 1, None, None, None))
    assert frames[0]['label'].iloc[0] == '001'
    assert frames[-1]['label'].iloc[0] == 'late\ttext\nline'
    assert str(frames[0]['flag'].dtype) == 'boolean'


def test_mixed_tsv_discards_spool_before_reparsing_original_values(tmp_path, monkeypatch):
    mod = load_module()
    path = tmp_path / 'mixed.tsv'
    path.write_text('label\n001\ntext\n003\nmore\n005\n')
    cached = []
    original_pickle = mod.pd.DataFrame.to_pickle
    original_read = mod.pd.read_csv
    def save(frame, target, **kwargs):
        cached.append(Path(target))
        return original_pickle(frame, target, **kwargs)
    def read(*args, **kwargs):
        if 'dtype' in kwargs:
            assert cached and not any(target.exists() for target in cached)
        return original_read(*args, **kwargs)
    monkeypatch.setattr(mod.pd.DataFrame, 'to_pickle', save)
    monkeypatch.setattr(mod.pd, 'read_csv', read)
    frames = list(mod.read_csv_chunks(path, ['label'], 1, None, None, None))
    assert len(cached) == 1
    assert pandas.concat(frames)['label'].tolist() == ['001', 'text', '003', 'more', '005']


@pytest.mark.parametrize('layout', ['raw', 'zip', 'packed'])
@pytest.mark.parametrize('failure', ['content', 'digest_inventory', 'guard_storage', 'digest_storage', 'manifest_write'])
def test_audited_database_pipeline_publishes_only_after_source_fence(tmp_path, monkeypatch, layout, failure):
    monkeypatch.chdir(tmp_path)
    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    import gene_family_database_pipeline as pipeline
    original_memo = p.AuditDigests
    def small_memo(**kwargs):
        return original_memo(limit=2, **kwargs)
    monkeypatch.setattr(p, 'AuditDigests', small_memo)
    root = tmp_path / 'output/orthogroup'
    global_root = tmp_path / 'output/.gg_global_artifacts'
    global_root.mkdir(parents=True)
    alignment = root / 'alignment/OG0001.fa'
    branch = root / 'stat_branch/OG0001_stat.branch.tsv'
    tree = root / 'stat_tree/OG0001_stat.tree.tsv'
    for path in (alignment, branch, tree):
        path.parent.mkdir(parents=True, exist_ok=True)
    alignment.write_text('>g1\nACGT\n')
    branch.write_text('branch_id\tnode_name\tnum_sp\tso_event\n0\tg1\t1\tL\n')
    tree.write_text('num_branch\tnum_spe\tnum_dup\tnum_sp\n1\t2\t0\t1\n')
    common = ['--workspace-root',str(tmp_path), '--logical-root',str(root)]
    assert p.dispatch(['record',*common,'--family-id','OG0001','--step','summary_statistics',
        '--manifest',str(root/'artifact_provenance/OG0001.summary_statistics.json'),
        '--input','alignment='+str(alignment),'--output','branch='+str(branch),'--output','tree='+str(tree)]) == 0
    from gene_tree_plot_config import record as record_arguments
    snapshot = root / 'artifact_provenance/OG0001.tree_plot.args.json'
    record_arguments(snapshot, root, ['--panel1=tree'], 'taxonomic')
    assert p.dispatch(['record', *common, '--family-id', 'OG0001', '--step', 'tree_plot',
        '--manifest', str(snapshot.with_name('OG0001.tree_plot.json')),
        '--output', 'tree_plot_arguments=' + str(snapshot)]) == 0
    if layout == 'packed':
        import metadata_store
        metadata_store.pack(snapshot.parent, writers_stopped=True, delete_originals=True)
    if layout in ('zip', 'packed'):
        archive_completed_outputs(root, 'orthogroup', {'OG0001'}, lambda name: name.split('_')[0].split('.')[0])
    database = tmp_path/'database.db'
    report = tmp_path/'audit.tsv'
    manifest = tmp_path/'database.json'
    audit = [*common,'--output-tsv',str(report),'--mode','orthogroup','--check-csubst-branches','--progress-interval','0']
    db = ['--overwrite','1','--dbpath',str(database),'--dir_gene_family',str(root),
          '--dir_stat_tree',str(root/'stat_tree'),'--dir_stat_branch',str(root/'stat_branch')]
    record = ['--workspace-root',str(tmp_path),'--logical-root',str(global_root),'--family-id','orthogroup',
              '--step','gene_family_database','--manifest',str(manifest),
              '--input-gene-family-store','families='+str(root),'--output','database='+str(database)]
    assert pipeline.run(audit, db, record) == 0
    import json
    result = json.loads(report.with_suffix('.tsv.result.json').read_text())
    assert result['metrics']['digest_spilled_entries'] > 2
    assert result['metrics']['cache_entries'] <= 2
    saved_db, saved_manifest = database.read_bytes(), manifest.read_bytes()
    assert p.dispatch(['needs-run',*record,'--dry-run']) == 1
    original = pipeline.database._populate_database
    def mutate(*args):
        result = original(*args)
        if failure == 'content':
            alignment.parent.mkdir(exist_ok=True)
            alignment.write_text('>g1\nTGCA\n')
        elif failure == 'digest_inventory':
            p._DIGEST_OBSERVATION.get().digest_spill.database.execute('DELETE FROM guards WHERE reader=0')
        elif failure == 'manifest_write':
            import sqlite3
            with sqlite3.connect(result[0]) as connection:
                connection.execute('CREATE TABLE new_generation (value INTEGER)')
            def fail(*args, **kwargs):
                raise OSError('manifest publication failed')
            monkeypatch.setattr(p, 'write_manifest_atomic', fail)
        else:
            memo = p._DIGEST_OBSERVATION.get()
            spill = memo.guard_spill if failure == 'guard_storage' else memo.digest_spill
            # Fail during the real contract-building reads, after the pipeline
            # has taken ownership of its private database and cleanup path.
            spill.database.execute('PRAGMA query_only=ON')
        return result
    monkeypatch.setattr(pipeline.database, '_populate_database', mutate)
    error = 'publication failed' if failure == 'manifest_write' else ('spill failed' if failure.endswith('_storage') else 'changed')
    with pytest.raises((ValueError, RuntimeError, OSError), match=error):
        pipeline.run(audit, db, record)
    assert database.read_bytes() == saved_db
    assert manifest.read_bytes() == saved_manifest
    assert not list(tmp_path.glob('.database.db.*.tmp'))
    assert 'audit_error' in report.read_text()
    result = json.loads(report.with_suffix('.tsv.result.json').read_text())
    assert result['exit_code'] != 0


@pytest.mark.parametrize('previous', ['absent', 'files', 'packed'])
@pytest.mark.parametrize('when', ['before_manifest', 'after_manifest'])
def test_database_pair_publication_restores_previous_state_on_write_failure(tmp_path, monkeypatch, previous, when):
    import argparse
    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    import gene_family_database_pipeline as pipeline
    import metadata_store
    target, private = tmp_path / 'out.db', tmp_path / '.out.db.new.tmp'
    manifest = tmp_path / 'artifact_provenance/database.json'
    manifest.parent.mkdir()
    old_manifest = b'{"family_id":"orthogroup","step":"database"}\n'
    if previous != 'absent':
        target.write_bytes(b'previous database')
        manifest.write_bytes(old_manifest)
        if previous == 'packed':
            metadata_store.pack(manifest.parent, writers_stopped=True, delete_originals=True)
    private.write_bytes(b'new database')
    original = p.write_manifest_atomic
    def fail(path, payload):
        if when == 'after_manifest':
            original(path, payload)
        raise OSError('manifest write failed')
    monkeypatch.setattr(p, 'write_manifest_atomic', fail)
    with pytest.raises(OSError, match='manifest write failed'):
        pipeline.publish_database((private, target, 'create' if previous == 'absent' else 'replace', True),
                                  argparse.Namespace(manifest=manifest), {'family_id':'orthogroup', 'generation':2})
    if previous == 'absent':
        assert not target.exists() and not manifest.exists()
    else:
        assert target.read_bytes() == b'previous database'
        assert (manifest.read_bytes() if manifest.exists() else metadata_store.archived_bytes(manifest)) == old_manifest
    assert not list(tmp_path.rglob('*.publish-*'))


def test_database_pair_keeps_recovery_backups_if_rollback_fails(tmp_path, monkeypatch):
    import argparse
    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    import gene_family_database_pipeline as pipeline
    target, private, manifest = tmp_path / 'out.db', tmp_path / 'private.db', tmp_path / 'out.json'
    target.write_bytes(b'previous database')
    private.write_bytes(b'new database')
    manifest.write_bytes(b'previous manifest')
    def fail(*args):
        raise OSError('manifest write failed')
    monkeypatch.setattr(p, 'write_manifest_atomic', fail)
    replace = pipeline.os.replace
    def cannot_restore(source, destination):
        if Path(source).name == 'original' and destination == target:
            raise OSError('recovery filesystem unavailable')
        return replace(source, destination)
    monkeypatch.setattr(pipeline.os, 'replace', cannot_restore)
    with pytest.raises(RuntimeError, match='rollback needs recovery; backups retained') as error:
        pipeline.publish_database((private, target, 'replace', True), argparse.Namespace(manifest=manifest), {})
    backups = list(tmp_path.glob('.out.db.publish-*/original'))
    assert len(backups) == 1 and backups[0].read_bytes() == b'previous database'
    assert str(backups[0].parent) in str(error.value)
    assert manifest.read_bytes() == b'previous manifest'


@pytest.mark.parametrize('alias', ['database_manifest', 'database_report', 'manifest_result', 'hardlink'])
def test_database_publication_rejects_aliased_outputs_before_writing(tmp_path, alias):
    import argparse
    import os
    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import gene_family_database_pipeline as pipeline
    database, manifest, report = tmp_path / 'out.db', tmp_path / 'out.json', tmp_path / 'audit.tsv'
    database.write_bytes(b'preserved database')
    if alias == 'database_manifest':
        manifest = database
    elif alias == 'database_report':
        report = database
    elif alias == 'manifest_result':
        manifest = report.with_suffix('.tsv.result.json')
    else:
        os.link(database, manifest)
    with pytest.raises(ValueError, match='output paths must be distinct'):
        pipeline.validate_destinations(argparse.Namespace(output_tsv=report), argparse.Namespace(manifest=manifest), database)
    assert database.read_bytes() == b'preserved database'


@pytest.mark.parametrize('layout', ['raw', 'zip'])
def test_selected_catalog_scopes_audit_and_database_without_removing_old_results(tmp_path, monkeypatch, layout):
    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    import gene_family_database_pipeline as pipeline
    from gene_family_output_store import orthogroup_id_from_name
    root = tmp_path / 'output/orthogroup'
    global_root = tmp_path / 'output/.gg_global_artifacts'
    global_root.mkdir(parents=True)
    sources = {}
    for family in ('OG0001', 'HOG0000'):
        source = tmp_path / (family + '.fa')
        source.write_text('>a\nACGT\n')
        sources[family] = source
        branch = root / 'stat_branch' / (family + '_stat.branch.tsv')
        tree = root / 'stat_tree' / (family + '_stat.tree.tsv')
        branch.parent.mkdir(parents=True, exist_ok=True)
        tree.parent.mkdir(parents=True, exist_ok=True)
        branch.write_text('branch_id\tnode_name\tnum_sp\tso_event\n0\tg1\t1\tL\n')
        tree.write_text('num_branch\tnum_spe\tnum_dup\tnum_sp\n1\t2\t0\t1\n')
        assert p.dispatch(['record','--workspace-root',str(tmp_path),'--logical-root',str(root),
            '--family-id',family,'--step','summary_statistics',
            '--manifest',str(root/'artifact_provenance'/f'{family}.summary_statistics.json'),
            '--input','alignment='+str(source),'--output','branch='+str(branch),'--output','tree='+str(tree)]) == 0
    sources['HOG0000'].write_text('>old\nCHANGED\n')
    if layout == 'zip':
        archived = archive_completed_outputs(root, 'orthogroup', {'OG0001', 'HOG0000'},
                                             orthogroup_id_from_name, include_incomplete=True)
        assert archived
    preserved = {str(path): path.read_bytes() for path in root.rglob('*')
                 if path.is_file() and (path.suffix == '.zip' or 'HOG0000' in path.name)}
    catalog = tmp_path / 'selected.tsv'
    catalog.write_text('Orthogroup\tsp\nOG0001\t2\n')
    database, manifest, report = (tmp_path / name for name in ('database.db', 'database.json', 'audit.tsv'))
    audit = ['--workspace-root',str(tmp_path),'--logical-root',str(root),
             '--output-tsv',str(report),'--mode','orthogroup','--progress-interval','0']
    assert p.dispatch(['audit', *audit]) == 1  # Old material must still fail an unscoped audit.
    db = ['--overwrite','1','--dbpath',str(database),'--dir_gene_family',str(root),
          '--dir_stat_tree',str(root/'stat_tree'),'--dir_stat_branch',str(root/'stat_branch')]
    record = ['--workspace-root',str(tmp_path),'--logical-root',str(global_root),'--family-id','orthogroup',
              '--step','gene_family_database','--manifest',str(manifest),
              '--input-gene-family-store','families='+str(root),'--output','database='+str(database),
              '--input','family_catalog='+str(catalog),'--parameter','family_scope=selected_orthogroups_v1']
    assert pipeline.run(audit, db, record) == 0
    strict_report = report.read_bytes()
    strict = json.loads(report.with_suffix('.tsv.result.json').read_text())
    assert pipeline.run([*audit, '--archive-verification', 'tracked'], db, record) == 0
    tracked = json.loads(report.with_suffix('.tsv.result.json').read_text())
    assert report.read_bytes() == strict_report
    assert tracked['inventory_sha256'] == strict['inventory_sha256']
    if layout == 'zip':
        assert tracked['metrics']['digest_bytes_read'] < strict['metrics']['digest_bytes_read']
    with sqlite3.connect(database) as connection:
        for table, in connection.execute("SELECT name FROM sqlite_master WHERE type='table'"):
            columns = {row[1] for row in connection.execute(f'PRAGMA table_info("{table}")')}
            if 'orthogroup' in columns:
                assert {row[0] for row in connection.execute(f'SELECT DISTINCT orthogroup FROM "{table}"')} == {'OG0001'}
    assert 'HOG0000' not in report.read_text()
    assert all(Path(path).read_bytes() == body for path, body in preserved.items())
    saved = database.read_bytes(), manifest.read_bytes()
    original = pipeline.database._populate_database
    def mutate(*args):
        build = original(*args)
        catalog.write_text('Orthogroup\tsp\nOG0001\t3\n')
        return build
    monkeypatch.setattr(pipeline.database, '_populate_database', mutate)
    with pytest.raises(ValueError, match='changed before publication'):
        pipeline.run(audit, db, record)
    assert (database.read_bytes(), manifest.read_bytes()) == saved
    monkeypatch.setattr(pipeline.database, '_populate_database', original)
    catalog.write_text('Orthogroup\tsp\nOG0001\t2\nOG0002\t2\n')
    with pytest.raises(ValueError, match='statistics are incomplete'):
        pipeline.run(audit, db, record)
    assert (database.read_bytes(), manifest.read_bytes()) == saved
    catalog.write_text('Orthogroup\tsp\nOG0001\t2\nOG0001\t2\n')
    with pytest.raises(ValueError, match='duplicate family'):
        pipeline.run(audit, db, record)


@pytest.mark.parametrize("analysis_inputs", [False, True])
def test_completed_orthogroup_scope_fences_its_declared_inputs(tmp_path, monkeypatch, analysis_inputs):
    import hashlib

    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    import gene_family_database_pipeline as pipeline
    from gene_family_output_store import GeneFamilyOutputStore

    root = tmp_path / 'output/orthogroup'
    global_root = tmp_path / 'output/.gg_global_artifacts'
    output = tmp_path / 'output/gene_summary/scoped'
    output.mkdir(parents=True)
    source = tmp_path / 'selected.tsv'
    source.write_text('Orthogroup\tsp\nOG0001\t2\nOG0002\t3\n')
    selection = tmp_path / 'completed.txt'
    selection.write_text('OG0001\n')
    scope_hash = hashlib.sha256(selection.read_bytes()).hexdigest()
    branch = root / 'stat_branch/OG0001_stat.branch.tsv'
    tree = root / 'stat_tree/OG0001_stat.tree.tsv'
    plot = root / 'tree_plot/OG0001_tree_plot.pdf'
    for target, body in ((branch, 'branch_id\tnode_name\tnum_sp\tso_event\n0\tg1\t1\tL\n'),
                         (tree, 'num_branch\tnum_spe\tnum_dup\tnum_sp\n1\t2\t0\t1\n'),
                         (plot, '%PDF-1.7\n%%EOF\n')):
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(body)
    for step, files in (('summary_statistics', (branch, tree)), ('tree_plot', (plot,))):
        assert p.dispatch(['record', '--workspace-root', str(tmp_path), '--logical-root', str(root),
                           '--family-id', 'OG0001', '--step', step, '--manifest',
                           str(root / 'artifact_provenance' / f'OG0001.{step}.json'),
                           *(arg for file in files for arg in ('--output', f'{file.parent.name}={file}'))]) == 0
    archive = tmp_path / 'output/.gg_producer_inputs'
    archive.mkdir()
    producer = b'original producer implementation\n'
    producer_hash = hashlib.sha256(producer).hexdigest()
    (archive / producer_hash).write_bytes(producer)
    summary_manifest = root / 'artifact_provenance/OG0001.summary_statistics.json'
    original_summary = p.load_manifest(summary_manifest)
    original_summary['inputs'].append({
        'label': 'producer', 'artifact_type': 'file', 'scope': 'absolute',
        'path': '/script/support/historical-test-producer.py',
        'sha256': producer_hash, 'size_bytes': len(producer),
    })
    p.write_manifest_atomic(summary_manifest, original_summary)
    database, manifest, report = (output / name for name in ('database.db', 'database.json', 'audit.tsv'))
    audit = ['--workspace-root', str(tmp_path), '--logical-root', str(root),
             '--output-tsv', str(report), '--mode', 'orthogroup', '--progress-interval', '0']
    db = ['--overwrite', '1', '--dbpath', str(database), '--dir_gene_family', str(root),
          '--dir_stat_tree', str(tree.parent), '--dir_stat_branch', str(branch.parent)]
    record = ['--workspace-root', str(tmp_path), '--logical-root', str(global_root),
              '--family-id', 'orthogroup', '--step', 'gene_family_database', '--manifest', str(manifest),
              '--input-gene-family-store', f'families={root}', '--output', f'database={database}',
              '--input', f'family_catalog={source}', '--parameter', 'family_scope=selected_orthogroups_v1',
              '--parameter', f'orthogroup_selection_sha256={scope_hash}',
              '--orthogroup-store-selection', str(selection),
              '--input', f'producer_input_archive={archive}']
    if analysis_inputs:
        record += ['--parameter', 'database_input_profile=statistics-v1']
        db += ['--dir_csubst_cb_prefix', str(root/'csubst_cb_'),
               '--dir_csubst_aa_change', str(root/'csubst_scan'),
               '--dir_csubst_aa_change_unit', str(root/'csubst_scan_units')]
        # This drawing contract cannot pass full verification.
        plot.write_text("damaged PDF")
    assert pipeline.run(audit, db, record) == 0
    assert p.load_manifest(summary_manifest) == original_summary
    assert p.entries_by_label(p.load_manifest(manifest), 'inputs')['producer_input_archive']['scope'] == 'workspace'
    assert not (root / 'gg_orthogroup.db').exists()
    with sqlite3.connect(database) as conn:
        assert conn.execute('SELECT DISTINCT orthogroup FROM tree').fetchall() == [('OG0001',)]
    saved = p.load_manifest(manifest)
    store = GeneFamilyOutputStore(root)
    omitted = root / 'new_stage/OG0002.newick'
    omitted.parent.mkdir()
    omitted.write_text('(a,b);')
    assert p.audit_manifest(saved, store, global_root, tmp_path)[0] == 'current'
    selection.write_text('OG0002\n')
    assert p.audit_manifest(saved, store, global_root, tmp_path)[0] == 'stale_input'
    selection.write_text('OG0001\n')
    plot.unlink()

    if analysis_inputs:
        assert p.audit_manifest(saved, store, global_root, tmp_path)[0] == 'current'
        assert pipeline.run(audit, db, record) == 0
        import json
        counts = json.loads(report.with_suffix('.tsv.result.json').read_bytes())
        assert counts['status_counts'] == {'current': 2}
        assert counts['metrics']['database_build_ns'] > 0
        assert 'tree_plot' not in report.read_text()
        # An import and its manifest share an index, but final membership must
        # still be live. Preserve the previous database if a table arrives late.
        before_late = database.read_bytes(), manifest.read_bytes()
        late = tree.with_name('OG0001.late.tsv')
        populate = pipeline.database._populate_database
        def add_late_table(*args):
            built = populate(*args)
            late.write_bytes(tree.read_bytes())
            return built
        with monkeypatch.context() as patch:
            patch.setattr(pipeline.database, '_populate_database', add_late_table)
            with pytest.raises(ValueError, match='changed'):
                pipeline.run(audit, db, record)
        assert (database.read_bytes(), manifest.read_bytes()) == before_late
        late.unlink()
        # Direct producer inputs outside the table directories are still fenced.
        logical_input = root / 'mafft' / 'OG0001.fa'
        logical_input.parent.mkdir()
        logical_input.write_bytes(b'original')
        original_summary['inputs'].append(dict(scope='logical', path='mafft/OG0001.fa',
            artifact_type='file', label='alignment', size_bytes=8, sha256=hashlib.sha256(b'original').hexdigest()))
        p.write_manifest_atomic(summary_manifest, original_summary)
        assert pipeline.run(audit, db, record) == 0
        saved = p.load_manifest(manifest)
        logical_input.write_bytes(b'modified')
        assert p.audit_manifest(saved, store, global_root, tmp_path)[0] == 'changed_input'
        with pytest.raises(ValueError, match='provenance audit failed'):
            pipeline.run(audit, db, record)
        logical_input.write_bytes(b'original')
        # A table added without its producer cannot enter the published database.
        extra = root / 'csubst_cb_2' / 'OG0001.cb.tsv'
        extra.parent.mkdir()
        extra.write_text("site\n1\n")
        with pytest.raises(ValueError, match='provenance audit failed'):
            pipeline.run(audit, db, record)
        assert p.load_manifest(manifest) == saved
        extra.unlink()
        tree.write_text("invalid statistics")
        with pytest.raises(ValueError, match='provenance audit failed'):
            pipeline.run(audit, db, record)
        assert p.load_manifest(manifest) == saved
        return

    def should_not_scan(*args, **kwargs):
        pytest.fail('an incomplete terminal inventory must stop before content audit')

    monkeypatch.setattr(p, '_collect_audit_rows', should_not_scan)
    with pytest.raises(ValueError, match=r'tree_plot: 1 missing \(OG0001\)'):
        pipeline.run(audit, db, record)
    assert p.load_manifest(manifest) == saved


def test_schema_specific_indexes_accept_empty_association_table(tmp_path, caplog):
    mod = load_module()
    mod.require_sqlalchemy()
    engine = mod.sqlalchemy.create_engine("sqlite:///" + str(tmp_path / "tables.db"))
    with engine.begin() as connection:
        connection.execute(mod.sqlalchemy.text("CREATE TABLE tree (orthogroup TEXT)"))
        connection.execute(mod.sqlalchemy.text("CREATE TABLE branch (orthogroup TEXT)"))
        connection.execute(mod.sqlalchemy.text("CREATE TABLE pgls_association (tree_id TEXT)"))
    mod.create_indexes(engine, ["tree", "branch", "pgls_association"])
    with engine.connect() as connection:
        for table, column in [("tree", "orthogroup"), ("branch", "orthogroup"), ("pgls_association", "tree_id")]:
            assert connection.execute(mod.sqlalchemy.text(f"PRAGMA index_info(idx_{column}_{table})")).fetchone()[2] == column
    assert "Failed to create index" not in caplog.text
    engine.dispose()


@pytest.mark.parametrize("initial_probability", [0.01, None])
def test_analytical_bh_sql_chunk_boundary_preserves_large_identity_and_mixed_values(tmp_path, initial_probability):
    mod = load_module()
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{tmp_path / 'fdr-chunks.sqlite3'}")
    count = 65541
    rowids = [-23, *range(2 ** 53 + 1, 2 ** 53 + count - 1), 2 ** 63 - 2]
    probabilities = [initial_probability] * 65536 + ["0.04", None, 1.0, "0", 0.5]
    with engine.begin() as connection:
        # No affinity on P: the numeric strings must remain SQL TEXT values.
        connection.exec_driver_sql(
            'CREATE TABLE aa_change (fixture_id INTEGER PRIMARY KEY, '
            'p_rate_enrichment_asymptotic, "rowid" TEXT, "oid" TEXT)'
        )
        connection.exec_driver_sql(
            'INSERT INTO aa_change VALUES (?, ?, ?, ?)',
            [(rowid, probability, "same-rowid-label", "same-oid-label")
             for rowid, probability in zip(rowids, probabilities, strict=True)],
        )
    probability_queries = []

    def record_query(connection, cursor, statement, parameters, context, executemany):
        if statement.lstrip().upper().startswith("SELECT ") and 'FROM "aa_change"' in statement:
            probability_queries.append(statement)

    mod.sqlalchemy.event.listen(engine, "before_cursor_execute", record_query)
    mod.add_analytical_aa_change_fdr(engine)
    mod.sqlalchemy.event.remove(engine, "before_cursor_execute", record_query)
    # One cursor supplies identities and probabilities from the same snapshot.
    assert len(probability_queries) == 1
    with engine.connect() as connection:
        observed = connection.exec_driver_sql(
            'SELECT fixture_id, p_rate_enrichment_asymptotic, q_rate_enrichment_asymptotic_global, '
            '"rowid", "oid" FROM aa_change ORDER BY fixture_id'
        ).fetchall()
        assert [record[0] for record in observed] == rowids
        assert [record[1] for record in observed] == probabilities
        assert all(record[3:] == ("same-rowid-label", "same-oid-label") for record in observed)
        expected = mod.calculate_bh_fdr(probabilities)
        mod.np.testing.assert_array_equal(
            mod.np.asarray([record[2] for record in observed], dtype=float), expected,
        )
        finite_count = int(mod.np.isfinite(expected).sum())
        assert connection.exec_driver_sql(
            'SELECT candidate_count, test_count, undefined_count FROM aa_change_fdr_metadata'
        ).one() == (count, finite_count, count - finite_count)
    engine.dispose()


@pytest.mark.parametrize("invalid_probability", ["invalid", float("inf"), -0.01, 1.01])
def test_analytical_bh_late_sql_chunk_invalid_probability_preserves_database(tmp_path, invalid_probability):
    mod = load_module()
    path = tmp_path / "fdr-invalid-tail.sqlite3"
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{path}")
    with engine.begin() as connection:
        connection.exec_driver_sql(
            'CREATE TABLE aa_change (p_rate_enrichment_asymptotic, '
            'q_rate_enrichment_asymptotic_global REAL)'
        )
        connection.exec_driver_sql('INSERT INTO aa_change VALUES (?, ?)', [(0.01, 0.75)] * 65536)
        connection.exec_driver_sql('INSERT INTO aa_change VALUES (?, ?)', (invalid_probability, 0.75))
        connection.exec_driver_sql('CREATE TABLE aa_change_fdr_metadata (proof TEXT)')
        connection.exec_driver_sql("INSERT INTO aa_change_fdr_metadata VALUES ('previous verified metadata')")
    before = path.read_bytes()
    with pytest.raises(ValueError):
        mod.add_analytical_aa_change_fdr(engine)
    engine.dispose()
    assert path.read_bytes() == before


def test_analytical_bh_shadowed_identity_precedes_invalid_probability_validation(tmp_path):
    mod = load_module()
    path = tmp_path / "fdr-shadow-invalid.sqlite3"
    engine = mod.sqlalchemy.create_engine(f"sqlite:///{path}")
    with engine.begin() as connection:
        connection.exec_driver_sql(
            'CREATE TABLE aa_change (p_rate_enrichment_asymptotic TEXT, '
            '"rowid" TEXT, "_rowid_" TEXT, "oid" TEXT)'
        )
        connection.exec_driver_sql("INSERT INTO aa_change VALUES ('invalid', 'same', 'same', 'same')")
    before = path.read_bytes()
    with pytest.raises(ValueError, match="shadow all SQLite rowid aliases"):
        mod.add_analytical_aa_change_fdr(engine)
    engine.dispose()
    assert path.read_bytes() == before


def test_scoped_summary_retains_exact_historical_producer_input(tmp_path):
    import hashlib

    sys.path.insert(0, str(SCRIPT_PATH.parent))
    import artifact_provenance as p
    from gene_family_output_store import GeneFamilyOutputStore

    root = tmp_path / 'orthogroup'
    root.mkdir()
    archive = tmp_path / 'archive'
    archive.mkdir()
    support = tmp_path / 'runtime/support'
    support.mkdir(parents=True)
    old_code = b'original producer implementation\n'
    old_digest = hashlib.sha256(old_code).hexdigest()
    (support / 'producer.py').write_text('new consumer implementation\n')
    (support.parent / 'runtime_dependencies').mkdir()
    branch = root / 'branch.tsv'
    branch.write_bytes(b'original branch table\n')
    input_entry = {'label': 'producer', 'artifact_type': 'file',
                   'scope': 'absolute', 'path': '/script/support/producer.py',
                   'size_bytes': len(old_code), 'sha256': old_digest}
    branch_entry = {'label': 'branch', 'artifact_type': 'file',
                    'scope': 'logical', 'path': 'stat_branch/branch.tsv',
                    'sha256': hashlib.sha256(branch.read_bytes()).hexdigest(),
                    'size_bytes': branch.stat().st_size}
    (root / 'stat_branch').mkdir()
    branch.rename(root / branch_entry['path'])
    store = GeneFamilyOutputStore(root)
    manifest = {'schema_version': p.SCHEMA_VERSION, 'inputs': [input_entry], 'outputs': [branch_entry]}

    with p.runtime_support_root(support):
        assert p.audit_manifest(manifest, store, root, tmp_path) == ('changed_input', 'producer')
        with (archive / old_digest).open('xb') as stream:
            stream.write(old_code)
        assert p.audit_manifest(manifest, store, root, tmp_path, producer_archive=archive) == ('current', '')
        (archive / old_digest).write_bytes(b'mutated producer implementation\n')
        assert p.audit_manifest(manifest, store, root, tmp_path, producer_archive=archive) == ('changed_input', 'producer')
        (archive / old_digest).write_bytes(old_code)
        (root / branch_entry['path']).write_text('mutated branch output\n')
        assert p.audit_manifest(manifest, store, root, tmp_path, producer_archive=archive) == ('changed_output', 'branch')
        dangerous = {**input_entry, 'path': '/script/support/../sequences.fasta'}
        status, _ = p.audit_manifest({**manifest, 'inputs': [dangerous]}, store, root, tmp_path,
                                     producer_archive=archive)
        assert status == 'invalid_manifest'


def test_scoped_summary_retry_retains_original_audit_and_rejects_unsafe_paths(tmp_path):
    import hashlib

    selection = tmp_path / 'selection'
    selection.write_text('OG0000001\n')
    sha = hashlib.sha256(selection.read_bytes()).hexdigest()
    output = tmp_path / 'output'
    first = output / 'gene_summary' / 'scoped_orthogroups' / sha
    first.mkdir(parents=True)
    previous = first / 'orthogroup_artifact_provenance_audit.tsv'
    previous.write_bytes(b'failed audit retained\n')
    core = SCRIPT_PATH.parents[1] / 'core' / 'gg_gene_summary_core.sh'
    text = core.read_text()
    start = text.index('orthogroup_summary_selection="${orthogroup_summary_selection:-}"')
    stop = text.index('resolve_orthogroup_genecount_selected()', start)
    script = r"""
set -eu
gg_workspace_output_dir=$1
orthogroup_summary_selection=$2
orthogroup_summary_attempt=$3
orthogroup_summary_producer_inputs=$4
gene_family_source=orthogroup
run_gene_family_database_build=1
run_family_completion_summary=0
run_presence_absence_summary=0
run_species_taxonomy=0
run_gene_annotation_database=0
run_reconciliation_summary=0
run_csubst_scan_aa_change_summary=0
run_csubst_scan_candidate_sites=0
run_csubst_site_convergence_summary=0
run_hgt_trait_focus=0
""" + text[start:stop] + '\nprintf "%s\\n" "$summary_output_dir"\n'

    def setup(attempt, archive='', select=selection):
        return subprocess.run(['bash', '-c', script, '_', str(output), str(select), attempt, archive],
                              text=True, capture_output=True)

    assert setup('').stdout.strip() == str(first)
    attempt = '1' * 32
    staged = setup(attempt)
    assert staged.returncode == 0, staged.stderr
    assert staged.stdout.strip() == str(first / f'attempt-{attempt}')
    assert previous.read_bytes() == b'failed audit retained\n'
    assert setup(attempt, select='').returncode == 3
    assert setup('../other').returncode == 3
    assert setup(attempt, 'relative').returncode == 3
    redirect = first / ('attempt-' + '2' * 32)
    redirect.symlink_to(tmp_path, target_is_directory=True)
    assert setup('2' * 32).returncode == 3
