from __future__ import annotations

import hashlib
import json
import os
import zipfile
from pathlib import Path

import pytest

from workflow.support import atomic_zip_publish as PUBLISH
from workflow.support import diagnostic_archive


def _write_zip(path: Path, payload: bytes = b"payload\n", *, manifest: str | None = None) -> None:
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("result/value.txt", payload)
        if manifest is not None:
            archive.writestr("result/external_members.json", manifest)


def test_publish_zip_verifies_and_atomically_replaces_destination(tmp_path: Path):
    source = tmp_path / "source.zip"
    destination = tmp_path / "published" / "result.zip"
    _write_zip(source)
    destination.parent.mkdir()
    destination.write_bytes(b"old")

    result = PUBLISH.publish_zip(source, destination)

    assert result == destination
    assert source.is_file()
    with zipfile.ZipFile(destination) as archive:
        assert archive.read("result/value.txt") == b"payload\n"
    assert not list(destination.parent.glob(".result.zip.partial.*"))


@pytest.mark.parametrize("replace_existing", [True, False])
def test_publish_zip_remove_source_happens_after_success(tmp_path: Path, replace_existing: bool):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    _write_zip(source)
    expected = source.read_bytes()

    PUBLISH.publish_zip(source, destination, remove_source=True, replace_existing=replace_existing)

    assert destination.read_bytes() == expected
    assert not source.exists()
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_publish_zip_create_only_preserves_source_and_dangling_symlink(tmp_path: Path):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    _write_zip(source)
    target = tmp_path / "missing"
    destination.symlink_to(target)

    with pytest.raises(FileExistsError):
        PUBLISH.publish_zip(source, destination, remove_source=True, replace_existing=False)

    assert source.is_file()
    assert destination.readlink() == target
    assert not target.exists()
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_remove_source_preserves_destination_reached_through_symlinked_parent(
    tmp_path: Path,
):
    real_parent = tmp_path / "real"
    real_parent.mkdir()
    alias_parent = tmp_path / "alias"
    alias_parent.symlink_to(real_parent, target_is_directory=True)
    source = real_parent / "result.zip"
    destination = alias_parent / "result.zip"
    _write_zip(source)

    PUBLISH.publish_zip(source, destination, remove_source=True)

    assert source.is_file()
    assert destination.is_file()
    with zipfile.ZipFile(destination) as archive:
        assert archive.read("result/value.txt") == b"payload\n"


def test_corrupt_source_does_not_replace_destination(tmp_path: Path):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    _write_zip(source)
    source.write_bytes(source.read_bytes()[:-12])
    destination.write_bytes(b"old")

    with pytest.raises(PUBLISH.ZipPublishError, match="Failed to verify"):
        PUBLISH.publish_zip(source, destination, remove_source=True)

    assert destination.read_bytes() == b"old"
    assert source.is_file()
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_copy_failure_does_not_replace_destination(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    _write_zip(source)
    destination.write_bytes(b"old")

    def fail_copy(input_handle, output_handle, length=0):
        output_handle.write(input_handle.read(8))
        raise OSError("injected copy failure")

    monkeypatch.setattr(PUBLISH.shutil, "copyfileobj", fail_copy)

    with pytest.raises(OSError, match="injected copy failure"):
        PUBLISH.publish_zip(source, destination)

    assert destination.read_bytes() == b"old"
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_same_size_source_change_with_restored_mtime_is_detected(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    _write_zip(source)
    destination.write_bytes(b"old")
    original_copy = PUBLISH.shutil.copyfileobj

    def copy_then_mutate(input_handle, output_handle, length=0):
        original_copy(input_handle, output_handle, length=length)
        original_mtime_ns = source.stat().st_mtime_ns
        source.write_bytes(b"X" * source.stat().st_size)
        os.utime(source, ns=(original_mtime_ns, original_mtime_ns))

    monkeypatch.setattr(PUBLISH.shutil, "copyfileobj", copy_then_mutate)

    with pytest.raises(PUBLISH.ZipPublishError, match="changed while being published"):
        PUBLISH.publish_zip(source, destination)

    assert destination.read_bytes() == b"old"
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_expected_prefix_rejects_unexpected_members_without_publication(tmp_path: Path):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    with zipfile.ZipFile(source, "w") as archive:
        archive.writestr("../escaped.txt", b"unsafe")
    destination.write_bytes(b"old")

    with pytest.raises(PUBLISH.ZipPublishError, match="Failed to verify"):
        PUBLISH.publish_zip(source, destination, expected_prefix="result")

    assert destination.read_bytes() == b"old"


def test_expected_prefix_rejects_empty_archive_without_publication(tmp_path: Path):
    source = tmp_path / "source.zip"
    destination = tmp_path / "result.zip"
    with zipfile.ZipFile(source, "w"):
        pass
    destination.write_bytes(b"old")

    with pytest.raises(PUBLISH.ZipPublishError, match="expected prefix"):
        PUBLISH.publish_zip(source, destination, expected_prefix="result", remove_source=True)

    assert source.is_file()
    assert destination.read_bytes() == b"old"
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_diagnostic_archive_pack_checks_inventory_and_crc_once_on_final_copy(tmp_path, monkeypatch):
    stage = tmp_path / "result"
    stage.mkdir()
    (stage / "a.tsv").write_bytes(b"table")
    (stage / "notes.txt").write_bytes(b"notes")
    destination = tmp_path / "result.zip"
    checks = []
    validate = PUBLISH.validated_members
    testzip = zipfile.ZipFile.testzip

    def inventory(archive, archive_path, expected_prefix):
        checks.append(("inventory", archive))
        assert expected_prefix == stage.name
        return validate(archive, archive_path, expected_prefix)

    def crc(archive):
        checks.append(("crc", archive))
        return testzip(archive)

    monkeypatch.setattr(diagnostic_archive, "validated_members", inventory)
    monkeypatch.setattr(f"{diagnostic_archive.publish_zip.__module__}.validated_members", inventory)
    monkeypatch.setattr(zipfile.ZipFile, "testzip", crc)
    diagnostic_archive.pack(stage, destination, external=[("a.tsv", "tables/a.tsv")])

    assert [check for check, _ in checks] == ["inventory", "crc"]
    verified = checks[0][1]
    assert verified is checks[1][1]
    assert verified.mode == "r"
    assert Path(verified.filename).parent == destination.parent


@pytest.mark.parametrize("input_name,error,message", [
    ("nested/sub/notes/item", RuntimeError, "nested below a file"),
    ("nested", ValueError, "Unexpected external diagnostic member"),
])
def test_diagnostic_archive_pack_rejects_conflicting_input_with_references(tmp_path, input_name, error, message):
    stage = tmp_path / "result"
    folder = stage / "nested/sub"
    folder.mkdir(parents=True)
    (folder / "a.tsv").write_bytes(b"table")
    (folder / "notes").write_bytes(b"notes")
    destination = tmp_path / "result.zip"
    _write_zip(destination)
    previous = destination.read_bytes()

    with pytest.raises(error, match=message):
        diagnostic_archive.pack(stage, destination, external=[("nested/sub/a.tsv", "tables/a.tsv")],
                                inputs=[(input_name, folder / "notes")])

    assert destination.read_bytes() == previous
    assert not list(tmp_path.glob(".result.zip.partial.*"))


@pytest.mark.parametrize("member,logical_path,input_name", [
    ("a.tsv", ".tables/a.tsv", None),
    ("a.tsv", "tables/.a.tsv", None),
    ("a.tsv", "tables/a.tsv", "a.tsv/inside"),
    ("nested/b.tsv", "tables/b.tsv", "nested"),
    ("a.tsv", "tables/a.tsv", "a.tsv/sub/inside"),
    ("nested/sub/b.tsv", "tables/b.tsv", "nested"),
    ("external_members.json/inside", "tables/a.tsv", None),
])
def test_diagnostic_archive_pack_preserves_previous_zip_on_invalid_reference(
    tmp_path, member, logical_path, input_name,
):
    stage = tmp_path / "result"
    table = stage / member
    table.parent.mkdir(parents=True)
    table.write_bytes(b"data\n")
    inputs = []
    if input_name:
        notes = tmp_path / "notes.txt"
        notes.write_bytes(b"notes\n")
        inputs.append((input_name, notes))
    destination = tmp_path / "result.zip"
    _write_zip(destination)
    previous = destination.read_bytes()

    with pytest.raises(ValueError):
        diagnostic_archive.pack(stage, destination, external=[(member, logical_path)], inputs=inputs)

    assert destination.read_bytes() == previous
    assert not list(tmp_path.glob(".result.zip.partial.*"))


@pytest.mark.parametrize("external", [True, False])
def test_diagnostic_archive_pack_replaces_zip_and_round_trips_siblings(tmp_path, external):
    stage, logical = tmp_path / "result", tmp_path / "logical"
    (stage / "nested").mkdir(parents=True)
    table = b"column\n123\n"
    (stage / "nested/b.tsv").write_bytes(table)
    notes = tmp_path / "notes.txt"
    notes.write_bytes(b"notes\n")
    compact, full = tmp_path / "result.zip", tmp_path / "full.zip"
    _write_zip(compact)
    refs = []
    if external:
        (logical / "tables").mkdir(parents=True)
        (logical / "tables/b.tsv").write_bytes(table)
        refs.append(("nested/b.tsv", "tables/b.tsv"))

    diagnostic_archive.pack(stage, compact, external=refs, inputs=[("nested/notes.txt", notes)])
    with zipfile.ZipFile(compact) as archive:
        if external:
            assert "result/nested/b.tsv" not in archive.namelist()
            assert json.loads(archive.read("result/external_members.json")) == {
                "schema": 1,
                "members": [{"member": "result/nested/b.tsv", "logical_path": "tables/b.tsv",
                             "sha256": hashlib.sha256(table).hexdigest()}],
            }
        else:
            assert "result/external_members.json" not in archive.namelist()

    diagnostic_archive.materialize(compact, logical, full)
    with zipfile.ZipFile(full) as archive:
        assert set(archive.namelist()) == {"result/nested/b.tsv", "result/nested/notes.txt"}
        assert archive.read("result/nested/b.tsv") == table
        assert archive.read("result/nested/notes.txt") == notes.read_bytes()


@pytest.mark.parametrize("storage", ["raw", "zip"])
def test_diagnostic_archive_omits_published_payload_and_reconstitutes_exact_bytes(tmp_path, storage):
    from workflow.support.gene_family_output_store import convert_storage_to_zip, orthogroup_id_from_name

    stage, logical = tmp_path / "scan", tmp_path / "orthogroup"
    stage.mkdir()
    (logical / "csubst_scan").mkdir(parents=True)
    table = b"site\tvalue\n1\t0.125\n" * 100
    (stage / "sites.tsv").write_bytes(table)
    (stage / "inference.json").write_text('{"calibration":"none"}\n')
    alignment = tmp_path / "source.fa"
    alignment.write_text(">a\nACTG\n")
    member, name = "csubst_scan", "OG0001_csubst_scan.tsv"
    published = logical / member / name
    published.write_bytes(table)
    compact, full = tmp_path / "compact.zip", tmp_path / "full.zip"
    compact.write_bytes(b"old")
    diagnostic_archive.pack(stage, compact, external=[("sites.tsv", f"{member}/{name}")],
                            inputs=[("inputs/alignment.fa", alignment)])
    assert not (stage / "inputs").exists()
    with zipfile.ZipFile(compact) as archive:
        assert "scan/sites.tsv" not in archive.namelist()
        assert len(json.loads(archive.read("scan/external_members.json"))["members"]) == 1
    if storage == "zip":
        convert_storage_to_zip(logical, "orthogroup", ["OG0001"], orthogroup_id_from_name)
        assert not published.exists()

    diagnostic_archive.materialize(compact, logical, full)
    with zipfile.ZipFile(full) as archive:
        assert archive.read("scan/sites.tsv") == table
        assert archive.read("scan/inputs/alignment.fa") == alignment.read_bytes()
        assert archive.read("scan/inference.json") == (stage / "inference.json").read_bytes()
        assert "scan/external_members.json" not in archive.namelist()
    if storage == "raw":
        published.write_bytes(b"stale")
        with pytest.raises(ValueError, match="differs from audit"):
            diagnostic_archive.materialize(compact, logical, tmp_path / "invalid.zip")
        assert not (tmp_path / "invalid.zip").exists()


@pytest.mark.parametrize("manifest", [None, '{"schema":1,"members":[]}'], ids=["legacy", "empty"])
def test_diagnostic_archive_materializes_self_contained_zip(tmp_path, manifest):
    source, result = tmp_path / "source.zip", tmp_path / "result.zip"
    _write_zip(source, manifest=manifest)
    diagnostic_archive.materialize(source, tmp_path / "not-needed", result)
    with zipfile.ZipFile(result) as archive:
        assert archive.namelist() == ["result/value.txt"]
        assert archive.read("result/value.txt") == b"payload\n"
    assert not (tmp_path / "not-needed").exists()


_REFERENCE = {"member": "result/tables/a.tsv", "logical_path": "tables/a.tsv", "sha256": "a" * 64}


@pytest.mark.parametrize("directory", ["result/tables/", "result/tables/a.tsv/", "result/tables/a.tsv/sub/empty/"])
def test_diagnostic_archive_materialize_checks_explicit_directories(tmp_path, directory):
    logical = tmp_path / "logical"
    (logical / "tables").mkdir(parents=True)
    payload = b"table"
    (logical / "tables/a.tsv").write_bytes(payload)
    row = dict(_REFERENCE, sha256=hashlib.sha256(payload).hexdigest())
    source, result = tmp_path / "source.zip", tmp_path / "result.zip"
    with zipfile.ZipFile(source, "w") as archive:
        archive.writestr(directory, b"")
        archive.writestr("result/external_members.json", json.dumps({"schema": 1, "members": [row]}))

    if directory == "result/tables/":
        diagnostic_archive.materialize(source, logical, result)
        with zipfile.ZipFile(result) as archive:
            assert archive.read(row["member"]) == payload
    else:
        with pytest.raises(ValueError, match="Unexpected external diagnostic member"):
            diagnostic_archive.materialize(source, logical, result)
        assert not result.exists()


@pytest.mark.parametrize("manifest", [
    "null", "{}", '{"schema":true,"members":[]}', '{"schema":1.0,"members":[]}', '{"schema":2,"members":[]}',
    '{"schema":1,"members":{}}', '{"schema":1,"members":""}',
    '{"schema":1,"members":[null]}', '{"schema":1,"members":[{}]}',
    '{"schema":1,"members":[' + json.dumps(_REFERENCE) + '],"members":[]}',
])
def test_diagnostic_archive_rejects_malformed_manifest(tmp_path, manifest):
    source, result = tmp_path / "source.zip", tmp_path / "result.zip"
    _write_zip(source, manifest=manifest)
    with pytest.raises(ValueError):
        diagnostic_archive.materialize(source, tmp_path / "logical", result)
    assert not result.exists()


@pytest.mark.parametrize("field,value", [
    *[("member", name) for name in (
        "result", "other/a.tsv", "result//b.tsv", "result/b\0.tsv", "result/\ud800",
        "result/external_members.json", "result/value.txt", "result/value.txt/nested",
        "result/tables", "result/tables/a.tsv", "result/tables/a.tsv/sub/item",
    )],
    *[("logical_path", path) for path in ("b.tsv", "a/b/c", "a/../b", "a/.b", "a/\udfff")],
    *[("sha256", digest) for digest in (None, "A" * 64, "a" * 63, "g" * 64)],
])
def test_diagnostic_archive_validates_all_rows_before_copy_or_store_read(tmp_path, monkeypatch, field, value):
    from workflow.support.gene_family_output_store import GeneFamilyOutputStore

    source, result = tmp_path / "source.zip", tmp_path / "result.zip"
    bad_row = dict(_REFERENCE, member="result/b.tsv", logical_path="tables/b.tsv")
    bad_row[field] = value
    _write_zip(source, manifest=json.dumps({"schema": 1, "members": [_REFERENCE, bad_row]}))

    def unexpected_io(*args, **kwargs):
        pytest.fail("Started materializing before validating the entire manifest")

    monkeypatch.setattr(diagnostic_archive.shutil, "copyfileobj", unexpected_io)
    monkeypatch.setattr(GeneFamilyOutputStore, "read_snapshot", unexpected_io)
    with pytest.raises(ValueError):
        diagnostic_archive.materialize(source, tmp_path / "logical", result)
    assert not result.exists()


@pytest.mark.parametrize("operation", ["publish_zip", "materialize"])
def test_create_only_preserves_destination_created_during_verification(tmp_path, monkeypatch, operation):
    source, destination = tmp_path / "source.zip", tmp_path / "result.zip"
    _write_zip(source)
    original = source.read_bytes()
    original_testzip = zipfile.ZipFile.testzip

    def competing_writer(archive):
        with destination.open("xb") as writer:
            writer.write(b"other writer")
        return original_testzip(archive)

    monkeypatch.setattr(zipfile.ZipFile, "testzip", competing_writer)
    with pytest.raises(FileExistsError):
        if operation == "publish_zip":
            PUBLISH.publish_zip(source, destination, remove_source=True, replace_existing=False)
        else:
            diagnostic_archive.materialize(source, tmp_path / "not-needed", destination)

    assert source.read_bytes() == original
    assert destination.read_bytes() == b"other writer"
    assert not list(tmp_path.glob(".result.zip.partial.*"))


def test_expression_trait_workflow_packs_three_audits_as_one_without_scientific_tables(tmp_path):
    import subprocess

    repo = Path(__file__).resolve().parents[2]
    text = (repo / "workflow/core/gg_gene_evolution_core.sh").read_text()
    start = text.index('  python "${gg_support_dir}/diagnostic_archive.py" pack')
    end = text.index("  mv_out_bundle", start)
    scratch, archive_path = tmp_path / "OGTEST.rsc", tmp_path / "bundle.zip"
    scratch.mkdir()
    names = ("rsc.audit.jsonl", "pgls.method-audit.jsonl", "species_expression.audit.tsv")
    for name in (*names, "regression.tsv"):
        (scratch / name).write_text(name + "\n")
    environment = dict(os.environ, gg_support_dir=str(repo / "workflow/support"), rsc_work_dir=str(scratch),
                       expression_trait_audit_tmp=str(archive_path), rsc_combined_audit=str(scratch / names[0]),
                       pgls_method_audit_tmp=str(scratch / names[1]), species_expression_audit_tmp=str(scratch / names[2]))
    subprocess.run(["bash", "-eu", "-c", text[start:end]], env=environment, check=True)
    with zipfile.ZipFile(archive_path) as archive:
        assert set(archive.namelist()) == {scratch.name + "/" + name for name in names}
        for name in names:
            assert archive.read(scratch.name + "/" + name) == (scratch / name).read_bytes()


def test_expression_trait_workflow_checks_previous_audit_layout_before_reuse(tmp_path):
    import subprocess

    script = (Path(__file__).resolve().parents[2] / "workflow/core/gg_gene_evolution_core.sh").read_text()
    start = script.index('rsc_audit_output="diagnostic_archive=')
    stop = script.index('if [[ ${rsc_needs_update} -eq 1', start)
    previous = tmp_path / "rsc_audit/OGTEST_rsc.audit.jsonl"
    previous.parent.mkdir()
    previous.touch()
    packed = tmp_path / "packed.zip"
    environment = dict(os.environ, dir_output_active=str(tmp_path), og_id="OGTEST",
                       file_og_expression_trait_audit=str(packed))
    harness = ('rsc_provenance_args=(--output trait_origins=a --output method_status=b '
               '--output species_expression_summary=c); '
               'gg_artifact_prepare_stage() { shift 2; printf "%s\\n" "$@"; };\n')
    out = subprocess.check_output(["bash", "-eu", "-c", harness + script[start:stop]], env=environment, text=True)
    assert [row.split("=", 1)[0] for row in out.splitlines()[1::2]] == [
        "trait_origins", "audit", "method_status", "method_audit", "species_expression_summary", "species_expression_audit"]
    assert f"audit={previous}" in out.splitlines()
    packed.touch()
    out = subprocess.check_output(["bash", "-eu", "-c", harness + script[start:stop]], env=environment, text=True)
    assert out.splitlines()[-2:] == ["--output", f"diagnostic_archive={packed}"]
