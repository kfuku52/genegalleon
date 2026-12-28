"""Portable checks for the distributable dataset and the deployment entrypoint."""

import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from workflow.demo import checks, dataset, runner  # noqa: E402
from workflow.demo.__main__ import main  # noqa: E402


@pytest.fixture
def cli_error(monkeypatch, tmp_path, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "version_info", (3, 9, 6))
    monkeypatch.setattr(runner, "schema", lambda: pytest.fail("Unexpected schema lookup"))
    monkeypatch.setattr(tempfile, "mkdtemp", lambda *a, **kw: pytest.fail("Unexpected workspace creation"))

    def invoke(command):
        monkeypatch.setattr(sys, "argv", ["demo", *command.split()])
        with pytest.raises(SystemExit) as exc:
            main()
        assert exc.value.code == 2
        assert not list(tmp_path.iterdir())
        return capsys.readouterr().err.splitlines()[-1]

    return invoke


@pytest.mark.parametrize(
    "command, message",
    [
        ("--cpus 0", "--cpus must be at least 1"),
        ("wide --cases cases.json", "--cases requires full"),
        ("--resources refs", "--resources requires full"),
        ("verify --archive demo.tar.gz", "--archive requires rebuild"),
        ("rebuild", "rebuild requires --out"),
        ("rebuild --out new --data old", "rebuild does not accept --data"),
        ("verify --out new", "verify does not accept --out"),
    ],
)
def test_cli_options_checked_before_python_version(cli_error, command, message):
    assert f"error: {message}" in cli_error(command)


@pytest.mark.parametrize(
    "command",
    ["", "verify", "rebuild --out new", "wide", "run --data old", "wide --data old", "full --data old --out new"],
)
def test_cli_requires_python_310_before_creating_workspace(cli_error, command):
    error = cli_error(command)
    assert all(part in error for part in ("Python 3.10+", "3.9", "python3", "PATH"))


def test_cli_python39_allows_help_and_verify_data(monkeypatch, capsys, tiny_archive):
    monkeypatch.setattr(sys, "version_info", (3, 9, 6))
    monkeypatch.setattr(sys, "argv", ["demo", "--help"])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 0

    monkeypatch.setattr(sys, "argv", ["demo", "verify", "--data", str(tiny_archive)])
    monkeypatch.setattr(runner, "schema", lambda: {})
    monkeypatch.setattr(runner, "coverage", lambda config: [])
    monkeypatch.setattr(dataset, "verify", lambda root: {"species": ["Plant_one"]})
    monkeypatch.setattr(dataset, "table", lambda path: [])
    main()
    assert "Verified 1 species" in capsys.readouterr().out


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    root = tmp_path_factory.mktemp("demo") / "data"
    dataset.rebuild(root)
    return root


def test_archive_is_reproducible_small_and_usable_from_elsewhere(data, tmp_path):
    first = tmp_path / "first.tar.gz"
    second = tmp_path / "second.tar.gz"
    dataset.pack(data, first)
    subprocess.run(
        ["bash", str(ROOT / "dev"), "demo", "rebuild", "--out", "other", "--archive", second],
        cwd=tmp_path,
        env={**os.environ, "PYTHONHASHSEED": "77"},
        check=True,
    )
    assert first.read_bytes() == second.read_bytes()
    assert first.stat().st_size < 5_000_000
    recipe = dataset.unpack(first, tmp_path / "unpacked")
    assert len(recipe["species"]) == 7
    assert len(dataset.table(data / "truth/loci.tsv")) == 98
    assert len(checks.queries(data)) == 14
    subprocess.run(["bash", str(ROOT / "dev"), "demo", "verify", "--data", first], cwd=tmp_path, check=True)


def test_rebuild_protects_inputs_and_rejects_changed_seeds(data, tmp_path):
    with pytest.raises(ValueError, match="new destination"):
        dataset.rebuild(data)
    with pytest.raises(ValueError, match="new destination"):
        dataset.rebuild(dataset.SOURCE / "nested")
    recipe = dataset.verify(data)
    recipe["species"][recipe["read_species"]]["source"]["species_cds"] = "0" * 64
    settings = tmp_path / "wrong.json"
    settings.write_text(json.dumps(recipe))
    with pytest.raises(ValueError, match="Seed checksum"):
        dataset.rebuild(tmp_path / "wrong", settings)
    assert not (tmp_path / "wrong").exists()


def test_rebuild_rejects_conflicting_archive_before_creating_output(tmp_path):
    dest = tmp_path / "dataset"
    existing = tmp_path / "old.tar.gz"
    existing.write_bytes(b"original")
    for path in (existing, dest / "self.tar.gz", dataset.SOURCE / "bad.tar.gz"):
        with pytest.raises(ValueError, match="new destination"):
            dataset.rebuild(dest, archive=path)
        assert not dest.exists()
    assert existing.read_bytes() == b"original"


def test_run_rejects_output_inside_source_even_via_symlink(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from workflow.demo.__main__ import execute

    original = tmp_path / "source"
    original.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(original)
    monkeypatch.setattr(dataset, "SOURCE", original)
    with pytest.raises(ValueError, match="new destination"):
        execute(SimpleNamespace(out=alias / "demo", data=None, resources=None), {}, [])
    assert not list(original.iterdir())


def test_more_tissues_preserve_reference_sequences_and_read_pairs(data, tmp_path):
    recipe = dataset.verify(data)
    recipe["tissues"] += 1
    settings = tmp_path / "more.json"
    settings.write_text(json.dumps(recipe))
    other = tmp_path / "new"
    dataset.rebuild(other, settings)
    for key in ("assets", "input/species_rnaseq"):
        assert dataset.inventory(data / key) == dataset.inventory(other / key)
    assert dataset.inventory(data / "input/species_expression") != dataset.inventory(other / "input/species_expression")


@pytest.mark.parametrize("symlink", [True, False])
def test_corruption_or_symlinks_fail_verification(data, tmp_path, symlink):
    import shutil

    root = tmp_path / "fixture"
    shutil.copytree(data, root)
    path = root / "truth/species_trait.tsv"
    if symlink:
        path.unlink()
        path.symlink_to(data / "truth/species_trait.tsv")
    else:
        path.write_text("truncated")
    with pytest.raises(ValueError, match="symbolic links|checksum"):
        dataset.verify(root)


@pytest.fixture
def tiny_tree(tmp_path):
    root = tmp_path / "data"
    (root / "nested").mkdir(parents=True)
    (root / "nested/file").write_bytes(b"demo")
    return root


@pytest.mark.parametrize(
    "action, options, parent",
    [
        ("run", [], "source"),
        ("wide", ["--data", "data"], "alias/nested"),
        ("full", ["--resources", "alias"], "data/nested"),
        ("verify", [], "source"),
        ("verify", ["--data", "alias"], "data"),
        ("verify", ["--data", "data"], "source/tmp"),
    ],
)
def test_cli_rejects_temporary_parent_inside_inputs(tmp_path, tiny_tree, monkeypatch, action, options, parent):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "source/tmp").mkdir(parents=True)
    (tmp_path / "alias").symlink_to(tiny_tree, target_is_directory=True)
    parent = tmp_path / parent
    monkeypatch.setattr(sys, "argv", ["demo", action, *options])
    monkeypatch.setattr(dataset, "SOURCE", tmp_path / "source")
    monkeypatch.setattr(runner, "schema", lambda: {})
    monkeypatch.setattr(runner, "coverage", lambda config: [])
    monkeypatch.setattr(runner, "runtime", lambda: pytest.fail("Unexpected runtime lookup"))
    monkeypatch.setattr(tempfile, "tempdir", str(parent))

    def unexpected_workspace(*args, **kwargs):
        pytest.fail("Unexpected workspace creation")

    monkeypatch.setattr(tempfile, "mkdtemp", unexpected_workspace)
    monkeypatch.setattr(tempfile, "TemporaryDirectory", unexpected_workspace)

    with pytest.raises(ValueError) as error:
        main()
    message = str(error.value)
    assert str(parent.resolve()) in message and "TMPDIR" in message
    assert ("--out" in message) == (action != "verify")


@pytest.mark.parametrize("action, explicit", [("run", False), ("verify", False), ("full", True)])
def test_cli_uses_safe_destination_beside_data(tmp_path, tiny_tree, monkeypatch, action, explicit):
    from workflow.demo import __main__ as cli

    sibling = tmp_path / "data-results"
    alias = tmp_path / "alias"
    argv = ["demo", action, "--data", str(tiny_tree)]
    if explicit:
        argv.extend(["--out", str(sibling)])
        alias.symlink_to(tiny_tree, target_is_directory=True)
    else:
        sibling.mkdir()
        alias.symlink_to(sibling, target_is_directory=True)
    monkeypatch.setattr(tempfile, "tempdir", str(alias))
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.setattr(runner, "schema", lambda: {})
    monkeypatch.setattr(runner, "coverage", lambda config: [dict(entrypoint="test", run_flag="", planned_suite="demo")])
    monkeypatch.setattr(runner, "runtime", lambda: {})

    def load(data, root, recipe):
        assert root.parent.is_dir()
        assert (root.parent if explicit else root.parent.parent) == sibling.resolve()
        raise RuntimeError("reached load")

    monkeypatch.setattr(cli, "load", load)
    with pytest.raises(RuntimeError, match="reached load"):
        main()
    if action == "verify":
        assert not list(sibling.iterdir())


@pytest.fixture
def tiny_demo(tmp_path, monkeypatch):
    root = tmp_path / "demo"
    for name in ("assets", "truth", "input", "fractionation/input"):
        (root / name).mkdir(parents=True)
    files = {"README.md": b"", "recipe.json": b"{}", "truth/manifest.json": b"demo"}
    for name, content in files.items():
        (root / name).write_bytes(content)
    manifest = {name: hashlib.sha256(content).hexdigest() for name, content in files.items()}
    (root / "manifest.json").write_text(json.dumps(manifest))
    monkeypatch.setattr(dataset, "check_inputs", lambda root, recipe: None)
    return root


@pytest.mark.parametrize("member", [".", "truth", "truth/manifest.json"])
def test_demo_scan_errors_prevent_publication_and_allow_retry(tmp_path, tiny_demo, monkeypatch, member):
    dest = tmp_path / "out/demo"
    archive = dest.with_suffix(".tar.gz")
    target = tiny_demo / member
    owner, name = (Path, "lstat") if target.is_file() else (os, "scandir")
    original = getattr(owner, name)
    failure = PermissionError("denied")

    def denied(path, *args, **kwargs):
        if not isinstance(path, int) and Path(path) == target:
            raise failure
        return original(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(owner, name, denied)
        for operation in (dataset.inventory, dataset.verify):
            with pytest.raises(PermissionError) as error:
                operation(tiny_demo)
            assert error.value is failure
        with pytest.raises(PermissionError) as error:
            dataset._publish_directory(tiny_demo, dest, archive)
        assert error.value is failure
    assert not list(dest.parent.iterdir())

    dataset._publish_directory(tiny_demo, dest, archive)
    assert set(dest.parent.iterdir()) == {dest, archive}
    assert dataset.verify(dest) == {}
    with tarfile.open(archive, "r:gz") as tar:
        assert tar.getnames() == ["README.md", "manifest.json", "recipe.json", "truth/manifest.json"]
        assert tar.extractfile("truth/manifest.json").read() == b"demo"


@pytest.mark.parametrize("member", ["truth/extra", "manifest.json", "recipe.json", "truth/link", "link"])
def test_demo_rejects_special_members_before_open(tmp_path, tiny_demo, monkeypatch, member):
    target = tiny_demo / member
    target.unlink(missing_ok=True)
    if target.name == "link":
        target.symlink_to(tiny_demo / "README.md")
        message = "symbolic links"
    else:
        os.mkfifo(target)
        message = "regular file"
    original = Path.open

    def guarded_open(path, *args, **kwargs):
        if path == target:
            pytest.fail(f"Unexpected open of {member}")
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", guarded_open)
    for operation in (dataset.verify, dataset.inventory):
        with pytest.raises(ValueError, match=message):
            operation(tiny_demo)
    dest = tmp_path / "demo.tar.gz"
    with pytest.raises(ValueError, match=message):
        dataset._write_archive(tiny_demo, dest)
    assert list(tmp_path.iterdir()) == [tiny_demo]


@pytest.mark.parametrize("operation", [dataset.inventory, dataset.verify, dataset._write_archive])
def test_demo_rejects_symlink_replacing_a_later_member(tmp_path, tiny_demo, monkeypatch, operation):
    earlier = tiny_demo / "recipe.json"
    later = tiny_demo / "truth/manifest.json"
    original = Path.open

    def replace_on_open(path, *args, **kwargs):
        if path == earlier:
            later.unlink()
            later.symlink_to(earlier)
        if path == later:
            pytest.fail("Opened a member replaced by a symbolic link")
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", replace_on_open)
    with pytest.raises(ValueError, match="symbolic links"):
        if operation is dataset._write_archive:
            operation(tiny_demo, tmp_path / "demo.tar.gz")
        else:
            operation(tiny_demo)
    assert list(tmp_path.iterdir()) == [tiny_demo]


@pytest.fixture
def tiny_recipe(tmp_path, tiny_tree, monkeypatch):
    import shutil

    recipe = tmp_path / "recipe.json"
    recipe.write_text("{}")

    def verify(root):
        assert (root / "nested/file").read_bytes() == b"demo"
        return {"verified": True}

    monkeypatch.setattr(dataset, "generate", lambda root, recipe, source: shutil.copytree(tiny_tree, root))
    monkeypatch.setattr(dataset, "verify", verify)
    return recipe


@pytest.mark.parametrize("stage", ["verify", "verify_with_archive", "compress"])
@pytest.mark.parametrize("kind", ["directory", "file", "symlink"])
def test_rebuild_preserves_concurrent_destination(tmp_path, tiny_recipe, monkeypatch, stage, kind):
    dest = tmp_path / "out/data"
    archive = dest.with_suffix(".tar.gz") if stage != "verify" else None
    owner, name = (tarfile.TarFile, "addfile") if stage == "compress" else (dataset, "verify")
    original = getattr(owner, name)

    def competing_writer(*args, **kwargs):
        result = original(*args, **kwargs)
        assert not dest.exists()
        if kind == "directory":
            dest.mkdir()
        elif kind == "file":
            dest.write_bytes(b"original")
        else:
            dest.symlink_to("missing")
        return result

    monkeypatch.setattr(owner, name, competing_writer)
    monkeypatch.setattr(os, "link", lambda *args: pytest.fail("Unexpected archive publication"))
    with pytest.raises(FileExistsError):
        dataset.rebuild(dest, tiny_recipe, archive=archive)
    assert list(dest.parent.iterdir()) == [dest]
    if kind == "directory":
        assert not list(dest.iterdir())
    elif kind == "file":
        assert dest.read_bytes() == b"original"
    else:
        assert dest.readlink() == Path("missing")


def test_rebuild_archive_conflict_releases_reservation(tmp_path, tiny_recipe, monkeypatch):
    dest = tmp_path / "out/data"
    archive = dest.with_suffix(".tar.gz")
    link = os.link

    def competing_writer(staged, target):
        assert not list(dest.iterdir())
        archive.write_bytes(b"original")
        link(staged, target)

    with monkeypatch.context() as patch:
        patch.setattr(os, "link", competing_writer)
        with pytest.raises(FileExistsError):
            dataset.rebuild(dest, tiny_recipe, archive=archive)
    assert list(dest.parent.iterdir()) == [archive]
    assert archive.read_bytes() == b"original"

    retry = dest.with_suffix(".retry.tar.gz")
    assert dataset.rebuild(dest, tiny_recipe, archive=retry) == {"verified": True}
    expected = dest.with_suffix(".expected.tar.gz")
    dataset.pack(dest, expected)
    assert retry.read_bytes() == expected.read_bytes()


@pytest.mark.parametrize("replace", [False, True])
@pytest.mark.parametrize("fail_link", [False, True])
def test_rebuild_publication_failure_preserves_competing_output(tmp_path, tiny_recipe, monkeypatch, replace, fail_link):
    dest = tmp_path / "out/data"
    archive = dest.with_suffix(".tar.gz")
    link = os.link
    failure = OSError("archive link failed")

    def competing_writer(staged, target):
        if replace:
            dest.rename(tmp_path / "moved")
            dest.mkdir()
        else:
            (dest / "keep").write_bytes(b"original")
        if fail_link:
            raise failure
        link(staged, target)

    monkeypatch.setattr(os, "link", competing_writer)
    with pytest.raises(OSError) as error:
        dataset.rebuild(dest, tiny_recipe, archive=archive)
    if fail_link:
        assert error.value is failure
    assert list(dest.parent.iterdir()) == [dest]
    if replace:
        assert not list(dest.iterdir())
    else:
        assert (dest / "keep").read_bytes() == b"original"


def test_rebuild_rename_failure_preserves_replaced_archive(tmp_path, tiny_recipe, monkeypatch):
    dest = tmp_path / "out/data"
    archive = dest.with_suffix(".tar.gz")
    failure = OSError("rename failed")

    def fail_rename(data, target):
        archive.unlink()
        archive.write_bytes(b"original")
        raise failure

    monkeypatch.setattr(Path, "rename", fail_rename)
    with pytest.raises(OSError) as error:
        dataset.rebuild(dest, tiny_recipe, archive=archive)
    assert error.value is failure
    assert list(dest.parent.iterdir()) == [archive]
    assert archive.read_bytes() == b"original"


@pytest.mark.parametrize("fail_write,fail_close", [(True, False), (False, True), (True, True)])
def test_archive_failure_cleans_up_and_allows_retry(tmp_path, tiny_tree, monkeypatch, fail_write, fail_close):
    dest = tmp_path / "out/tiny.tar.gz"
    write_error = OSError("tar write failed")
    close_error = OSError("gzip close failed")
    close = gzip.GzipFile.close

    def fail_addfile(*args, **kwargs):
        raise write_error

    def fail_gzip_close(stream):
        close(stream)
        raise close_error

    with monkeypatch.context() as patch:
        if fail_write:
            patch.setattr(tarfile.TarFile, "addfile", fail_addfile)
        if fail_close:
            patch.setattr(gzip.GzipFile, "close", fail_gzip_close)
        with pytest.raises(OSError) as error:
            dataset._write_archive(tiny_tree, dest)
    assert error.value is (write_error if fail_write else close_error)
    assert not list(dest.parent.iterdir())

    dataset._write_archive(tiny_tree, dest)
    assert list(dest.parent.iterdir()) == [dest]
    assert dest.stat().st_mode == (tiny_tree / "nested/file").stat().st_mode
    with tarfile.open(dest, "r:gz") as tar:
        assert tar.getnames() == ["nested/file"]
        assert tar.extractfile("nested/file").read() == b"demo"


@pytest.mark.parametrize("during_write", [False, True])
def test_archive_preserves_destination(tmp_path, tiny_tree, monkeypatch, during_write):
    dest = tmp_path / "tiny.tar.gz"
    if during_write:
        addfile = tarfile.TarFile.addfile

        def competing_writer(*args, **kwargs):
            addfile(*args, **kwargs)
            assert not dest.exists()
            dest.write_bytes(b"original")

        monkeypatch.setattr(tarfile.TarFile, "addfile", competing_writer)
    else:
        dest.write_bytes(b"original")

    with pytest.raises(FileExistsError):
        dataset._write_archive(tiny_tree, dest)
    assert dest.read_bytes() == b"original"
    assert set(tmp_path.iterdir()) == {tiny_tree, dest}


@pytest.fixture
def tiny_archive(tmp_path):
    archive = tmp_path / "tiny.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        member = tarfile.TarInfo("nested/file")
        member.size = 4
        tar.addfile(member, io.BytesIO(b"demo"))
    return archive


@pytest.mark.parametrize(
    "damage",
    [
        pytest.param(lambda _: b"not gzip", id="bogus"),
        pytest.param(lambda _: gzip.compress(b"not tar"), id="invalid-tar"),
        pytest.param(lambda _: gzip.compress(b"")[:10] + b"\x07", id="invalid-deflate"),
        pytest.param(lambda data: data[:-1], id="truncated-gzip"),
        pytest.param(lambda data: data[:-8] + bytes(8), id="bad-gzip-trailer"),
        pytest.param(lambda data: gzip.compress(gzip.decompress(data)[: tarfile.BLOCKSIZE + 1]), id="truncated-member"),
        pytest.param(lambda data: gzip.compress(gzip.decompress(data)[: 2 * tarfile.BLOCKSIZE]), id="missing-tar-end"),
        pytest.param(
            lambda data: gzip.compress(gzip.decompress(data)[: 2 * tarfile.BLOCKSIZE] + b"x" * 2 * tarfile.BLOCKSIZE),
            id="corrupt-next-header",
        ),
    ],
)
def test_unpack_reports_invalid_archive_and_cleans_up(tmp_path, tiny_archive, damage):
    tiny_archive.write_bytes(damage(tiny_archive.read_bytes()))
    with pytest.raises(ValueError, match="archive") as error:
        dataset.unpack(tiny_archive, tmp_path / "new")
    assert str(tiny_archive) in str(error.value)
    assert list(tmp_path.iterdir()) == [tiny_archive]


def test_unpack_cleans_up_after_failed_verification(tmp_path, tiny_archive):
    with pytest.raises(ValueError, match="Expected fresh demo data"):
        dataset.unpack(tiny_archive, tmp_path / "new")
    assert list(tmp_path.iterdir()) == [tiny_archive]


def test_unpack_preserves_existing_paths(tmp_path, tiny_archive):
    existing = tmp_path / "existing"
    existing.mkdir()
    marker = existing / "keep"
    marker.write_bytes(b"original")
    link = tmp_path / "link"
    link.symlink_to(tmp_path / "missing")
    for dest in (existing, marker, link):
        with pytest.raises(FileExistsError):
            dataset.unpack(tiny_archive, dest)
    assert list(existing.iterdir()) == [marker]
    assert marker.read_bytes() == b"original"
    assert link.readlink() == tmp_path / "missing"


def test_unpack_preserves_destination_created_during_verification(tmp_path, tiny_archive, monkeypatch):
    dest = tmp_path / "new"

    def verify(root):
        assert (root / "nested/file").read_bytes() == b"demo"
        assert not dest.exists()
        dest.mkdir()
        return {}

    monkeypatch.setattr(dataset, "verify", verify)
    with pytest.raises(FileExistsError):
        dataset.unpack(tiny_archive, dest)
    assert not list(dest.iterdir())


@pytest.mark.parametrize("member", ["../escape", "nested/../../escape", "/absolute"])
def test_unpack_rejects_nonlocal_paths(tmp_path, member):
    archive = tmp_path / "bad.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.addfile(tarfile.TarInfo("safe"))
        tar.addfile(tarfile.TarInfo(member), io.BytesIO())
    with pytest.raises(ValueError, match="archive member"):
        dataset.unpack(archive, tmp_path / "new")
    assert list(tmp_path.iterdir()) == [archive]


def test_gff_phase_is_checked_independently_of_manifest(data, tmp_path):
    import shutil

    root = tmp_path / "copy"
    shutil.copytree(data, root)
    sp = dataset.verify(data)["read_species"]
    path = root / "assets" / f"{sp}.gff3"
    text = path.read_text()
    path.write_text(text.replace("\t0\tParent=", "\t1\tParent=", 1))
    with pytest.raises(ValueError, match="phase"):
        dataset.check_model(root, sp)


def test_registry_covers_current_configuration_and_rejects_drift():
    config = runner.schema()
    rows = runner.coverage(config)
    assert len(runner.SETTINGS) == 8
    enabled = [row for row in rows if row["planned_suite"] == "demo" and row["run_flag"]]
    assert len(enabled) == 36
    for stage, settings in runner.SETTINGS.items():
        assert settings.keys() <= set(config[f"gg_{stage}_entrypoint.sh"]["editable_parameters"])
    entry = config["gg_gene_evolution_entrypoint.sh"]
    entry["editable_parameters"] = [*entry["editable_parameters"], "run_example"]
    with pytest.raises(ValueError, match="run_example"):
        runner.coverage(config)


def test_merge_matrix_accepts_either_format_but_not_both(tmp_path):
    prefix = tmp_path / "A_b"
    plain = tmp_path / "A_b_est_counts.tsv"
    compressed = tmp_path / "A_b_est_counts.tsv.gz"
    payload = "target_id\tlib1\nmarker1\t3\n"

    def count():
        return checks.indexed(checks.fpath(prefix, "est_counts"), "target_id")["marker1"]["lib1"]

    plain.write_text(payload)
    assert count() == "3"
    compressed.write_bytes(gzip.compress(payload.encode()))
    with pytest.raises(ValueError, match="Ambiguous table"):
        count()
    plain.unlink()
    assert count() == "3"


def test_progress_rejects_partial_completion(tmp_path):
    (tmp_path / "query2family_summary.tsv").write_text("query\tmafft\nYABBY\t0\n")
    (tmp_path / "transcriptome_assembly_summary.tsv").write_text("species\tassembly_stat\nA_b\t1\n")
    with pytest.raises(ValueError, match="mafft"):
        checks.progress_summary(tmp_path, {"read_species": "A_b"})


def test_full_rejects_unverified_extensions(monkeypatch, tmp_path, data):
    from types import SimpleNamespace

    from workflow.demo import extended

    config = runner.schema()
    rows = runner.coverage(config)
    # Simulate a successful CPU lane. No other analytical flag may get credit.
    monkeypatch.setattr(extended, "run_case", lambda *args: {})
    monkeypatch.setattr(extended, "check_taxonomy", lambda *args: None)
    monkeypatch.setattr(extended, "check_wgd", lambda *args: None)
    import shutil

    shutil.copytree(data, tmp_path / "workspace")
    report = {}
    with pytest.raises(RuntimeError, match="flags still unverified"):
        extended.run_extended(tmp_path, config, rows, report, SimpleNamespace(cpus=1, resources=None, cases=None))
    assert report["status"] == "incomplete"
    assert {(r["entrypoint"], r["run_flag"]) for r in rows if r.get("result") == "passed"} == {
        ("genome_evolution", "run_wgd_ssd"),
        ("input_generation", "run_species_taxonomy"),
    }
    assert report["missing_references"]


def test_extended_execution_failure_is_not_reported_as_unattempted(tmp_path, monkeypatch):
    from workflow.demo import extended

    config = runner.schema()
    rows = runner.coverage(config)
    stage = "genome_evolution"
    options = {"run_wgd_ssd": 1}
    flag = next(r for r in rows if r["entrypoint"] == stage and r["run_flag"] == "run_wgd_ssd")
    flag["result"] = "missing_references"

    def fail(*args):
        raise RuntimeError("analysis failed")

    monkeypatch.setattr(runner, "run_step", fail)
    with pytest.raises(RuntimeError, match="analysis failed"):
        extended.run_case(tmp_path, stage, options, config, rows, {"extended": {}, "runtime": {}}, 1)
    assert [r["run_flag"] for r in rows if r.get("result") == "failed"] == ["run_wgd_ssd"]


@pytest.fixture
def site_plan(tmp_path, monkeypatch):
    path = tmp_path / "site/cases.json"
    (path.parent / "fixture").mkdir(parents=True)
    stage = "genome_annotation"
    flags = {"run_collect_gff_info": "demo", "run_scaffold_histogram": "extended"}
    config = {f"gg_{stage}_entrypoint.sh": {"editable_parameters": [*flags, "genome_annotation_backend"]}}
    rows = [dict(entrypoint=stage, run_flag=flag, planned_suite=suite) for flag, suite in flags.items()]
    monkeypatch.setattr(runner, "schema", lambda: config)
    monkeypatch.setattr(runner, "coverage", lambda config: rows)
    monkeypatch.setattr(runner, "runtime", lambda: pytest.fail("Unexpected runtime lookup"))
    monkeypatch.setattr(sys, "argv", ["demo", "full", "--cases", str(path)])
    return path, dict(
        entrypoint=stage,
        workspace="fixture",
        expect={"run_collect_gff_info": dict(output="counts.tsv", stage="Gene trait extraction from gff files")},
    )


@pytest.fixture
def site_cases(site_plan, monkeypatch):
    monkeypatch.setattr(tempfile, "mkdtemp", lambda **kwargs: pytest.fail("Unexpected workspace creation"))
    return site_plan


@pytest.mark.parametrize("content", [None, b"\xff", b"[{", b"{}", b"[]", b"[null]"])
def test_full_rejects_invalid_cases_file_before_temporary_workspace(site_cases, content):
    path, _ = site_cases
    if content is not None:
        path.write_bytes(content)
    with pytest.raises(ValueError) as error:
        main()
    assert str(path) in str(error.value)
    if content == b"[{":
        assert "line 1 column" in str(error.value)


@pytest.mark.parametrize(
    "field, value",
    [
        ("entrypoint", []),
        ("entrypoint", "unknown"),
        ("workspace", " "),
        ("workspace", "missing"),
        ("workspace", "cases.json"),
        ("settings", []),
        ("settings", {"unknown_setting": 1}),
        ("settings", {"run_collect_gff_info": 0}),
        ("settings", {"genome_annotation_backend": {}}),
        ("expect", {}),
        ("expect", ["run_collect_gff_info"]),
        ("expect", {"run_other": {}}),
        ("expect.run_collect_gff_info", None),
        ("expect.run_collect_gff_info", {"stage": "only"}),
        ("expect.run_collect_gff_info", {"output": "out"}),
        ("expect.run_collect_gff_info.output", ""),
        ("expect.run_collect_gff_info.output", "/absolute"),
        ("expect.run_collect_gff_info.stage", " "),
        ("expect.run_collect_gff_info.producer", 1),
        ("expect.run_collect_gff_info.producer", "../outside"),
        ("expect.run_collect_gff_info.rows", True),
        ("expect.run_collect_gff_info.rows", -1),
        ("expect.run_collect_gff_info.sha256", "z" * 64),
    ],
)
def test_full_rejects_invalid_later_case_before_output(site_cases, tmp_path, monkeypatch, field, value):
    from copy import deepcopy

    path, case = site_cases
    second = deepcopy(case)
    parent = second
    *keys, name = field.split(".")
    for key in keys:
        parent = parent[key]
    parent[name] = value
    path.write_text(json.dumps([case, second]))
    out = tmp_path / "new/results"
    sys.argv.extend(["--out", str(out)])
    monkeypatch.setattr(Path, "rglob", lambda *args: pytest.fail("Unexpected fixture scan"))
    with pytest.raises(ValueError) as error:
        main()
    message = str(error.value)
    assert str(path) in message and "case 2" in message and field in message
    assert not out.parent.exists()
    assert not list((path.parent / "fixture").iterdir())


@pytest.mark.parametrize(
    "workspace, out, temp_parent",
    [
        ("second", "second/new/result", None),
        ("second", "fixture/../second/new/result", None),
        ("second", "alias/new/result", None),
        ("alias", "second/new/result", None),
        ("second", None, "second"),
        ("second", None, "alias/tmp"),
    ],
)
def test_full_rejects_destination_inside_later_fixture(site_cases, monkeypatch, workspace, out, temp_parent):
    path, case = site_cases
    fixture = path.parent / "second"
    (fixture / "tmp").mkdir(parents=True)
    (path.parent / "alias").symlink_to(fixture, target_is_directory=True)
    path.write_text(json.dumps([case, dict(case, workspace=workspace)]))
    if out:
        sys.argv.extend(["--out", str(path.parent / out)])
    else:
        monkeypatch.setattr(tempfile, "tempdir", str(path.parent / temp_parent))
    monkeypatch.setattr(Path, "rglob", lambda *args: pytest.fail("Unexpected fixture scan"))
    with pytest.raises(ValueError) as error:
        main()
    assert str(path) in str(error.value) and "case 2.workspace" in str(error.value)
    assert list(fixture.iterdir()) == [fixture / "tmp"]
    assert not list((fixture / "tmp").iterdir())


def test_full_allows_temporary_run_beside_fixture(site_plan, monkeypatch):
    path, case = site_plan
    path.write_text(json.dumps([case]))
    monkeypatch.setattr(tempfile, "tempdir", str(path.parent))

    def runtime():
        raise RuntimeError("startup failed")

    monkeypatch.setattr(runner, "runtime", runtime)
    with pytest.raises(RuntimeError, match="startup failed"):
        main()
    (out,) = path.parent.glob("gg-demo-*")
    assert (out / "coverage.tsv").is_file()
    assert json.loads((out / "report.json").read_text())["error"] == "startup failed"
    assert not list((path.parent / "fixture").iterdir())


def test_full_reuses_validated_cases_and_checks_copied_outputs(site_cases, monkeypatch):
    from workflow.demo import __main__ as cli
    from workflow.demo import extended

    path, first = site_cases
    first["settings"] = {"genome_annotation_backend": "none"}
    first["expect"]["run_collect_gff_info"]["rows"] = 1
    digest = hashlib.sha256(b"plot").hexdigest()
    second = dict(
        entrypoint="genome_annotation",
        workspace="fixture",
        expect={"run_scaffold_histogram": dict(output="plot.pdf", producer="record.json", sha256=digest)},
    )
    path.write_text(json.dumps([first, second]))
    out = path.parent / "fixture-results"
    sys.argv.extend(["--out", str(out)])
    reads = []
    original_open = Path.open

    def track_open(file, *args, **kwargs):
        if file == path:
            assert not out.exists()
            reads.append(file)
        return original_open(file, *args, **kwargs)

    def runtime():
        path.unlink()
        return {}

    def demo(ws, config, rows, report, cpus):
        report["steps"]["genome_annotation"] = {"status": "passed"}

    def step(ws, stage, config, rows, container, result, cpus, options):
        if stage != "genome_annotation":
            return
        if ws.name == "case-000":
            assert options == dict(run_collect_gff_info=1, run_scaffold_histogram=0, genome_annotation_backend="none")
            (ws / "counts.tsv").write_text("count\n1\n")
            result["executed"] = ["Gene trait extraction from gff files"]
        else:
            assert options == dict(run_collect_gff_info=0, run_scaffold_histogram=1)
            (ws / "plot.pdf").write_bytes(b"plot")
            (ws / "record.json").write_text(json.dumps({"outputs": [{"sha256": digest}]}))

    monkeypatch.setattr(Path, "open", track_open)
    monkeypatch.setattr(runner, "runtime", runtime)
    monkeypatch.setattr(cli, "load", lambda data, ws, recipe: dataset.write(ws / "manifest.json", "[]"))
    monkeypatch.setattr(runner, "run_demo", demo)
    monkeypatch.setattr(runner, "prepare_taxonomy", lambda ws: None)
    monkeypatch.setattr(runner, "run_step", step)
    monkeypatch.setattr(extended, "prepare_counts", lambda *args: None)
    monkeypatch.setattr(extended, "check_taxonomy", lambda ws: None)
    monkeypatch.setattr(extended, "check_wgd", lambda ws: None)
    main()
    assert reads == [path]
    report = json.loads((out / "report.json").read_text())
    assert report["passed_flags"] == 2
    assert report["extended"]["case-000/genome_annotation"]["status"] == "passed"
    assert report["extended"]["case-001/genome_annotation"]["outputs"] == {"run_scaffold_histogram": digest}
    assert not list((path.parent / "fixture").iterdir())


@pytest.mark.parametrize(
    "change, message", [("link", "links"), ("counts.tsv", "new output"), ("record.json", "new provenance")]
)
def test_additional_cases_recheck_fixture_before_copy(site_cases, tmp_path, change, message):
    from types import SimpleNamespace

    from workflow.demo import extended

    path, case = site_cases
    case["expect"]["run_collect_gff_info"]["producer"] = "record.json"
    path.write_text(json.dumps([case]))
    config = runner.schema()
    rows = runner.coverage(config)
    cases = extended.load_cases(path, config, rows)
    changed = path.parent / "fixture" / change
    if change == "link":
        changed.symlink_to(path)
    else:
        changed.touch()
    out = tmp_path / "results"
    with pytest.raises(ValueError, match=message):
        extended.run_additional_cases(out, config, rows, {}, SimpleNamespace(cases=path, cpus=1), cases=cases)
    assert not out.exists()


def test_case_requires_new_outputs_and_an_executed_stage(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from workflow.demo import extended

    config = runner.schema()
    rows = runner.coverage(config)
    src = tmp_path / "fixture"
    src.mkdir()
    target = tmp_path / "results"
    cases = tmp_path / "cases.json"
    case = dict(
        entrypoint="genome_annotation",
        workspace="fixture",
        expect={"run_scaffold_histogram": dict(stage="scaffold size histogram", output="output.pdf")},
    )
    cases.write_text(json.dumps([case]))
    opts = SimpleNamespace(cases=cases, cpus=1)
    (src / "output.pdf").write_text("stale")
    with pytest.raises(ValueError, match="new output"):
        extended.run_additional_cases(target, config, rows, {}, opts)
    (src / "output.pdf").unlink()

    def write_unverified_output(ws, *args):
        (ws / "output.pdf").write_text("unexpected")
        return {"executed": []}

    monkeypatch.setattr(extended, "run_case", write_unverified_output)
    with pytest.raises(ValueError, match="Stage skipped"):
        extended.run_additional_cases(target, config, rows, {}, opts)
    assert not any(row.get("result") == "passed" for row in rows)


@pytest.mark.parametrize("cpus", [1, 2, 3, 4])
def test_demo_schedules_each_step_once_within_budget(tmp_path, monkeypatch, cpus):
    from threading import Barrier

    seen = {}
    started = Barrier(2, timeout=10)
    report = {"steps": {}, "runtime": {}}

    def step(folder, stage, config, rows, container, record, budget):
        assert stage not in seen and budget >= 1
        if stage == "gene_evolution":
            assert (tmp_path / "traits").exists()
        if stage in ("transcriptome_generation", "genome_annotation"):
            assert "input_generation" in seen
        if cpus > 1 and stage in {name for batch in runner.BATCHES if len(batch) == 2 for name in batch}:
            started.wait()
        seen[stage] = budget
        record.update(status="passed")

    monkeypatch.setattr(runner, "run_step", step)
    monkeypatch.setattr(runner, "prepare_traits", lambda folder: (folder / "traits").touch())
    runner.run_demo(tmp_path, {}, [], report, cpus)
    assert seen.keys() == runner.SETTINGS.keys() == report["steps"].keys()
    if cpus == 1:
        assert list(seen) == list(runner.SETTINGS) and set(seen.values()) == {1}
    else:
        assert all(sum(seen[s] for s in batch) == cpus for batch in runner.BATCHES)


def test_parallel_failure_stops_dependents(tmp_path, monkeypatch):
    report = {"steps": {}, "runtime": {}}

    def step(folder, stage, *args):
        if stage == "fractionation_bias":
            raise RuntimeError("failed fractionation")

    monkeypatch.setattr(runner, "run_step", step)
    with pytest.raises(RuntimeError, match="failed fractionation"):
        runner.run_demo(tmp_path, {}, [], report, 4)
    assert set(report["steps"]) == {"input_generation", "fractionation_bias"}


def test_accepted_completion_code_and_skips(tmp_path, monkeypatch, data):
    from types import SimpleNamespace

    config = runner.schema()
    rows = runner.coverage(config)
    stage = "gene_evolution"
    names = [r["required_stage"] for r in rows if r["entrypoint"] == stage and r["planned_suite"] == "demo"]
    shared = dict(
        workflow="gg_gene_evolution",
        execution_accepted=True,
        exit_code=8,
        stage_boundaries=[{"stage": s} for s in names],
        skipped_stages=[],
        peak_process_rss_gb=0.1,
    )

    def wrapper(*args, stdout, **kwargs):
        stdout.write("fixture: Ending\n")
        path = tmp_path / "output/resource_metrics"
        path.mkdir(parents=True, exist_ok=True)
        (path / f"attempt-{len(list(path.iterdir()))}.json").write_text(json.dumps(shared))
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(runner.subprocess, "run", wrapper)
    report = {}
    runner.run_step(tmp_path, stage, config, rows, {}, report, options={})
    assert report["core_exit_code"] == 8
    shared["skipped_stages"] = [names[0]]
    with pytest.raises(ValueError, match="Missing stages"):
        runner.run_step(tmp_path, stage, config, rows, {}, {}, options={})


def test_marker_contract_rejects_a_missing_species(tmp_path):
    import gzip

    from workflow.demo.extended import check_markers

    output = tmp_path / "output"
    species = ["Plant_one", "Plant_two"]
    for sp in species:
        for kind, ext in (("full", "tsv"), ("short", "txt")):
            dataset.write(output / f"species_cds_busco_{kind}/{sp}.busco.{kind}.{ext}", "fixture\n")
    tree = output / "species_tree"
    dataset.write(tree / "busco_summary_table/busco_summary.tsv", "busco_id\tPlant_one\tPlant_two\n100at1\tg1\tg2\n")
    path = tree / "single_copy_cds_fasta/100at1.cds.fa.gz"
    path.parent.mkdir()
    path.write_bytes(gzip.compress(b">Plant_one\nATG\n>Plant_two\nATG\n"))
    assert check_markers(tmp_path, species)["all_species"] == 1
    path.write_bytes(gzip.compress(b">Plant_one\nATG\n"))
    with pytest.raises(ValueError, match="Invalid marker"):
        check_markers(tmp_path, species)


@pytest.mark.parametrize("cpus", [1, 2, 3, 4, 8])
def test_wide_parallel_budgets_and_failure_propagation(cpus):
    from threading import Barrier

    from workflow.demo import wide

    start = Barrier(min(cpus, 4), timeout=5)
    seen = {}

    def job(i):
        def run(budget):
            if i < start.parties:
                start.wait()
            seen[i] = budget

        return run

    wide.batch(cpus, *((i, job(i)) for i in range(4)))
    assert set(seen) == {0, 1, 2, 3}
    assert min(seen.values()) >= 1 and sum(seen[i] for i in range(start.parties)) == cpus

    def fail(budget):
        raise ValueError("failed job")

    with pytest.raises(ValueError, match="failed job"):
        wide.batch(cpus, (0, lambda n: None), (1, fail), (0, job(5), fail))
    assert 5 not in seen


def test_wide_rejects_incomplete_or_duplicated_hits(tmp_path):
    from workflow.demo import wide

    path = tmp_path / "full.tsv"
    record = "# generated\n1at3193\tComplete\tgeneA\n2at3193\tComplete\tgeneB\n"
    path.write_text(record)
    wide.check_hits(path)
    for invalid in (record.replace("Complete", "Missing"), record.replace("2at3193", "1at3193"), record + record):
        path.write_text(invalid)
        with pytest.raises(ValueError, match="two complete"):
            wide.check_hits(path)


def test_wide_requires_matching_synteny_pairs(data, tmp_path):
    from workflow.demo import blocks

    root = tmp_path / "case"
    options = blocks.synteny(data, root)
    assert options["run_pairwise_synteny"] == 1
    path = root / "output/genome_evolution/synteny/analysis/synthetic/anchors.tsv"
    pairs = [[f"Target_species_T1_{i}", f"Query_species_Q{j}_{i}"] for i in range(1, 9) for j in (1, 2)]
    pairs[-1] = pairs[0]
    dataset.write_table(path, ["target_gene", "query_gene"], pairs)
    with pytest.raises(ValueError, match="syntenic anchors"):
        blocks.check_synteny(root, [])


def test_wide_accepts_only_observed_extensions(tmp_path, monkeypatch, data):
    from workflow.demo import wide

    folder = tmp_path / "run"
    folder.mkdir()
    dataset.pack(data, tmp_path / "demo.tar.gz")
    dataset.unpack(tmp_path / "demo.tar.gz", folder / "workspace")
    config = runner.schema()
    rows = runner.coverage(config)
    report = {"runtime": {}, "steps": {}}

    def reject(ws, species):
        raise ValueError("failed input verification")

    monkeypatch.setattr(wide, "build_references", lambda *args: None)
    monkeypatch.setattr(runner, "run_step", lambda *args: None)
    monkeypatch.setattr(checks, "input_generation", lambda *args: {})
    monkeypatch.setattr(wide, "check_inputs", reject)
    with pytest.raises(ValueError, match="failed input verification"):
        wide.run_wide(folder, config, rows, report, 1)
    by_key = {(row["entrypoint"], row["run_flag"]): row["result"] for row in rows}
    assert by_key["input_generation", "run_species_busco"] == "failed"
    assert by_key["genome_evolution", "run_species_busco"] == "not_run"
    assert by_key["input_generation", "run_species_omark"] == "not_run"
    assert not any(result == "passed" for result in by_key.values())


@pytest.mark.parametrize(
    "scenario, shared, summary",
    [
        ("first_only", "passed", "not_run"),
        ("self_comparison", "failed", "not_run"),
        ("self_summary", "failed", "failed"),
        ("success", "passed", "passed"),
    ],
)
def test_wide_fractionation_coverage(tmp_path, monkeypatch, scenario, shared, summary):
    from unittest.mock import Mock

    from workflow.demo import wide

    src = tmp_path / "workspace"
    src.mkdir()
    (src / "recipe.json").write_bytes(dataset.RECIPE.read_bytes())
    rows = dataset.table(dataset.HERE / "coverage.tsv")
    report = {"runtime": {}, "steps": {}}
    events = []

    def comparisons(cpus, *jobs):
        jobs_by_name = {job.__name__: job for _, job, *_ in jobs}
        jobs_by_name["regions"](cpus)
        if scenario != "first_only":
            jobs_by_name["additional"](cpus)

    def run_step(ws, stage, config, run_rows, runtime, record, budget, options):
        if stage == "fractionation_bias":
            flag = next(r for r in run_rows if r["run_flag"] == "run_kffractbias")
            events.append(flag["required_stage"])
            if ws == tmp_path / "self" and scenario == "self_comparison":
                raise RuntimeError("self_comparison")

    def check_self(ws, species):
        assert report["steps"]["self_comparison"]["status"] == "failed"
        if scenario == "self_summary":
            raise ValueError("self_summary")
        return {"pairs": 8}

    monkeypatch.setattr(wide, "batch", comparisons)
    monkeypatch.setattr(wide, "build_references", lambda *args: None)
    monkeypatch.setattr(runner, "run_step", run_step)
    monkeypatch.setattr(checks, "fractionation_bias", lambda *args: {})
    monkeypatch.setattr(wide.blocks, "synteny", lambda *args: {"run_pairwise_synteny": 1})
    monkeypatch.setattr(wide.blocks, "check_synteny", lambda *args: {})
    monkeypatch.setattr(wide.blocks, "self_comparison", lambda *args: None)
    monkeypatch.setattr(wide.blocks, "check_self", check_self)
    # The additional lane continues with unrelated CDS and dotplot cases.
    monkeypatch.setattr(wide, "shutil", Mock(spec=["copytree", "copyfile"]))
    monkeypatch.setattr(wide, "check_cds", lambda *args: {})
    monkeypatch.setattr(wide.blocks, "jcvi", lambda *args: None)
    monkeypatch.setattr(wide.blocks, "check_dotplot", lambda *args: {})

    if shared == "failed":
        with pytest.raises((RuntimeError, ValueError), match=scenario):
            wide.run_wide(tmp_path, {}, rows, report, 1)
    else:
        wide.run_wide(tmp_path, {}, rows, report, 1)

    steps = report["steps"]
    assert steps["fractionation_bias"]["status"] == "passed"
    expected = ["LOCUSKIT Target_species vs Query_species (1:2)"]
    if scenario == "first_only":
        assert "self_comparison" not in steps
    else:
        expected.append("LOCUSKIT self-synteny retention for Query_species (1:1)")
        assert steps["self_comparison"]["status"] == shared
    assert events == expected
    assert steps.get("self_summary", {}).get("status", "not_run") == summary
    by_key = {(r["entrypoint"], r["run_flag"]): r["result"] for r in rows}
    assert by_key["fractionation_bias", "run_kffractbias"] == shared
    assert by_key["genome_evolution", "run_self_fractionation_bias"] == summary
    assert by_key["genome_evolution", "run_wgd_ssd"] == "not_run"


def test_wide_does_not_wait_for_unrelated_lane():
    from threading import Event

    from workflow.demo import wide

    ready = Event()
    finished = []

    def slow(n):
        assert ready.wait(timeout=5)
        finished.append("other")

    def consume(n):
        assert finished == ["inputs"]
        ready.set()

    def inputs(n):
        finished.append("inputs")

    wide.batch(3, (0, inputs), (1, slow), (2, consume, inputs))
    assert finished == ["inputs", "other"]


def test_rescue_hides_one_model_in_private_panel(data, tmp_path):
    from workflow.demo import rescue

    src = tmp_path / "source"
    dataset.pack(data, tmp_path / "demo.tar.gz")
    dataset.unpack(tmp_path / "demo.tar.gz", src)
    for sub in ("uniprot_sprot", "busco_downloads"):
        (src / "downloads" / sub).mkdir(parents=True)
    ws = tmp_path / "panel"
    rescue.prepare(src, ws)
    assert {r["species_key"] for r in dataset.table(ws / "input/input_generation/local.tsv")} == rescue.PANEL
    for sp in rescue.PANEL:
        orig, test = (root / f"assets/{sp}.cds.fa" for root in (src, ws))
        expected = dataset.read_records(orig)
        if sp == rescue.HOST:
            hidden = expected.pop(rescue.HIDDEN)
            assert hidden[1] == dataset.read_records(ws / "hidden.fa")[rescue.HIDDEN][1]
            assert rescue.HIDDEN not in (ws / f"assets/{sp}.gff3").read_text()
        assert dataset.read_records(test) == expected
        genome = f"assets/{sp}.genome.fa"
        assert (ws / genome).read_bytes() == (src / genome).read_bytes()
    assert dataset.inventory(src) == dataset.inventory(data)


def test_wide_checks_recovered_fragment_counts(tmp_path):
    from workflow.demo import rescue

    dataset.write_table(
        tmp_path / "output/input_generation/gene_model_rescue.swissprot/loci.tsv",
        ["species", "gene_id", "support_accessions"],
        [[rescue.HOST, "recovered", "DEMO1"]],
    )
    dataset.write_table(tmp_path / "truth/fragments.tsv", ["library", "gene", "pairs"], [["lib", rescue.HIDDEN, 13]])
    prefix = tmp_path / f"output/transcriptome_quantification/amalgkit_merge/{rescue.HOST}/{rescue.HOST}"
    dataset.write_table(Path(str(prefix) + "_metadata.tsv"), ["run"], [["lib"]])
    for n in (13, 12):
        dataset.write_table(Path(str(prefix) + "_est_counts.tsv"), ["target_id", "lib"], [["recovered.t1", n]])
        if n == 13:
            assert rescue.check_quantification(tmp_path, [])["restored_pairs"] == {"lib": 13}
        else:
            with pytest.raises(ValueError, match="abundance"):
                rescue.check_quantification(tmp_path, [])


def test_taxonomy_control_requires_matching_filtered_fasta(tmp_path):
    from workflow.demo import quality

    path = tmp_path / "cds_contamination_removal_tsv/demo.tsv"
    dataset.write_table(
        path, ["query", "lca_taxid", "is_compatible_lineage"], [["plant", 13333, True], ["foreign", 3702, False]]
    )
    fasta = tmp_path / "cds_contamination_removal_fasta/demo.fa.gz"
    fasta.parent.mkdir()
    fasta.write_bytes(gzip.compress(b">plant\nATG\n"))
    assert quality.filtered(tmp_path, "cds", 2, "foreign") == {"kept": 1, "excluded": "foreign"}
    with pytest.raises(ValueError, match="Wrong sequence"):
        quality.filtered(tmp_path, "cds", 2, "plant")
    fasta.write_bytes(gzip.compress(b">foreign\nATG\n"))
    with pytest.raises(ValueError, match="Clean FASTA"):
        quality.filtered(tmp_path, "cds", 2, "foreign")


def test_comparative_checks_use_method_directory_and_match_target_branch(tmp_path):
    from workflow.demo import comparative

    output = tmp_path / "output"
    base = output / "genome_evolution"
    cafe = base / "cafe"
    go = cafe / "go_enrichment/cafe_branch_flags_all_go"
    group = "OG0000002"
    dataset.write_table(
        base / "omark_summary_table/omark_summary.tsv",
        ["species", "single_count", "missing_count"],
        [["Plant_one", 10, 0]],
    )
    dataset.write_table(
        output / "orthofinder/Orthogroups_filtered/Orthogroups.selected.tsv",
        ["Orthogroup", "Plant_one"],
        [[group, "Plant_one_gene_Marker00"]],
    )
    dataset.write_table(
        base / "grampa_orthogroup/grampa_summary.tsv",
        ["file_name", "dups", "losses", "total_score"],
        [[group + "_root.nwk", 1, 2, 3]],
    )
    dataset.write(cafe / "summary_plot/summary_all.pdf", "%PDF-1.5\n" + " " * 32 + "%%EOF\n")
    dataset.write_table(cafe / "cafe_output/Gamma_change.tab", ["FamilyID", "Arabidopsis_thaliana<2>"], [[group, -1]])
    dataset.write_table(
        go / "enrichment_significant_decrease_Arabidopsis_thaliana<2>_all_go.tsv",
        ["go_ids", "p_value_adjusted"],
        [["GO:0008150", 1], ["GO:0009987", 1]],
    )
    flags = go / "family_branch_flags.tsv"
    dataset.write_table(flags, ["FamilyID", "target_change"], [[group, -1]])
    assert comparative.check(tmp_path, ["Plant_one"]) == {"omark_summaries": 1, "cafe_families": 1, "go_terms": 2}
    dataset.write_table(flags, ["FamilyID", "target_change"], [[group, 1]])
    with pytest.raises(ValueError, match="CAFE target mismatch"):
        comparative.check(tmp_path, ["Plant_one"])


def test_quantification_must_observe_actual_delegated_stage(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from workflow.demo import extended

    config = runner.schema()
    rows = runner.coverage(config)
    stage = "genome_annotation"
    options = dict(extended.flags(rows, stage, 0), run_transcript_quantification=1)
    metrics = tmp_path / "output/resource_metrics"
    metrics.mkdir(parents=True)
    attempt = dict(
        workflow="gg_transcriptome_generation",
        execution_accepted=True,
        exit_code=0,
        peak_process_rss_gb=0.1,
        stage_boundaries=[{"stage": "amalgkit quant"}],
        skipped_stages=[],
    )

    def invoke(*args, stdout, **kwargs):
        stdout.write("demo: Ending\n")
        dataset.write(metrics / f"attempt-{len(list(metrics.iterdir()))}.json", json.dumps(attempt))
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(subprocess, "run", invoke)
    info = {}
    runner.run_step(tmp_path, stage, config, rows, {}, info, 2, options)
    assert info["executed"] == ["amalgkit quant"]
    attempt["skipped_stages"] = ["amalgkit quant"]
    with pytest.raises(ValueError, match="Missing stages"):
        runner.run_step(tmp_path, stage, config, rows, {}, {}, 2, options)
    attempt.update(workflow="gg_genome_annotation", skipped_stages=[])
    with pytest.raises(ValueError, match="Expected one accepted"):
        runner.run_step(tmp_path, stage, config, rows, {}, {}, 2, options)


def test_astral_plots_reuse_only_identical_trees_in_one_call(tmp_path):
    core = (ROOT / "workflow/core/gg_genome_evolution_core.sh").read_text()
    render = core[core.index("render_astral_labels() {") : core.index("transfer_deferred_astral_label_tree_roots() {")]
    script = render + """
set -eu
gg_support_dir=.
Rscript() {
    echo "$4" >> calls
    infile=${4#--infile=}
    cp "$infile" "${infile%.nwk}.pdf"
}
render_astral_labels a.nwk b.nwk c.nwk
render_astral_labels b.nwk
"""
    for name, tree in zip("abc", ["(A,B);", "(A,B);", "(B,A);"], strict=True):
        (tmp_path / f"{name}.nwk").write_text(tree)
    subprocess.run(["bash", "-c", script], cwd=tmp_path, check=True)
    assert (tmp_path / "calls").read_text().splitlines() == ["--infile=a.nwk", "--infile=c.nwk", "--infile=b.nwk"]
    for name in "abc":
        assert (tmp_path / f"{name}.pdf").read_bytes() == (tmp_path / f"{name}.nwk").read_bytes()
