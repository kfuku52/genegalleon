"""Shared OMArk reference selection with synthetic native outputs and taxonomy."""

import csv
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
import species_omark as qc
import summarize_omark


def summary(clade, hogs, missing, query, consistent=9):
    return (
        f"#The selected clade was {clade}\n#Number of conserved HOGs is: {hogs}\n"
        f"S:{hogs - missing},D:0[U:0,E:0],M:{missing}\n"
        "#On the whole proteome, there are 10 proteins\n"
        f"A:{consistent}[P:1,F:1],I:0[P:0,F:0],C:0[P:0,F:0],U:{10 - consistent}\n"
        "#Clade\tNCBI taxid\tNumber of associated proteins\tPercentage of proteome's total\n"
        f"{query}\t42\t8\t80.0%\n"
    )


@pytest.fixture
def cohort(tmp_path, monkeypatch):
    db = tmp_path / "db"
    db.write_bytes(b"tree")
    ete = tmp_path / "ete"
    ete.write_bytes(b"taxonomy")
    calls = []
    opens = []
    # Parent rows need not precede children. The ancestor includes species
    # absent from the input, and excludes the unrelated species at offset 0.
    tree = [(b"Root", -1, -1), (b"Outside", 0, 0), (b"Left", 4, -1),
            (b"Right", 4, -1), (b"Common ancestor", 0, -1), (b"A", 2, 1),
            (b"B", 3, 2), (b"C", 3, 3), (b"D", 4, 4)]

    def database(path):
        assert path == str(db)
        opens.append(path)
        table = [dict(ID=name, ParentOff=p, SpeOff=s) for name, p, s in tree]
        return SimpleNamespace(_db_Taxonomy=table, close=lambda: None)

    def run(command, check):
        assert check and command[0] == "omark", "Unexpected repeat OMAmer search"
        args = dict(zip(command[1::2], command[2::2], strict=True))
        assert set(args) <= {"-f", "-o", "-d", "-n", "-e"}
        assert args["-d"] == db and args["-e"] == ete
        hits = args["-f"]
        query, default, missing = hits.read_text().split("|")
        minimum = args.get("-n")
        calls.append((hits, minimum))
        clade, hogs = {"4": ("Common ancestor", 21), "5": ("Root", 16), None: (default, 30)}[minimum]
        (args["-o"] / (hits.stem + ".sum")).write_text(summary(clade, hogs, int(missing), query, 8))

    monkeypatch.setitem(sys.modules, "omamer.database", SimpleNamespace(Database=database))
    monkeypatch.setattr(qc, "tool_identity", lambda tool: ["fixture", tool])
    monkeypatch.setattr(qc, "subprocess", SimpleNamespace(run=run))
    cache = tmp_path / "cache"
    runner = qc.SpeciesOMArk(cache, db, tmp_path / "scratch", taxonomy=ete)

    def seed(name, clade, missing=1, hogs=30):
        query = f"{name}-{missing}"
        key = hashlib.sha256(query.encode()).hexdigest()
        # Seed the original v1 layout, independently of the cohort selector.
        contract = qc.fingerprint([1, runner.db_sha256, runner.taxonomy_sha256, runner.tools])
        result = cache / name / qc.fingerprint([contract, key])
        (result / "omark").mkdir(parents=True)
        (result / f"{name}.omamer").write_text(f"{query}|{clade}|{missing}")
        (result / "omark" / f"{name}.sum").write_text(summary(clade, hogs, missing, query))
        return key

    return SimpleNamespace(runner=runner, calls=calls, opens=opens, seed=seed, tree=tree)


def test_v1_cds_replay_and_selected_summary(tmp_path, cohort, monkeypatch, capsys):
    runner = cohort.runner
    output = tmp_path / "genome"
    output.mkdir()
    selection = output / ".omark-inputs.json"
    keys = {"one": cohort.seed("one", "Left"), "two": cohort.seed("two", "Right")}
    signature = qc.fingerprint([1, "cds", qc.tool_identity("cdskit"), qc.tool_identity("seqkit")])
    selection.write_text(json.dumps(dict(queries=keys, contract=runner.contract, cache="../cache",
                                         cds_signature=signature)))
    argv = ["species_omark.py", "--genome", str(output), "--cache", str(runner.directory),
            "--db", str(runner.db), "--taxonomy", str(runner.taxonomy), "--scratch", str(runner.scratch),
            "--input", "one", "absent", "--input", "two", "absent", "--cds-signature", "cds"]
    monkeypatch.setattr(sys, "argv", argv)
    assert qc.main() == 0
    migration = capsys.readouterr().out
    assert "OMArk common reference: Common ancestor (21 conserved HOGs)" in migration
    assert migration.count("using existing OMAmer hits") == 2 and "Skipped OMArk:" not in migration
    assert qc.main() == 0
    replay = capsys.readouterr().out
    assert "Skipped OMArk:" in replay and "Re-scoring OMArk:" not in replay
    assert len(cohort.opens) == 1
    for name, key in keys.items():
        result = runner.result(name, key)
        assert (result / f"{name}.omamer", "4") in cohort.calls
        assert (output / "omamer_search" / f"{name}.omamer").samefile(result / f"{name}.omamer")
        assert (output / "omark" / name).is_symlink()
        assert "Common ancestor" not in (result / "omark" / f"{name}.sum").read_text()
    assert len(cohort.calls) == 2
    report = tmp_path / "summary.tsv"
    monkeypatch.setattr(sys, "argv", ["summarize_omark.py", "--selection", str(selection),
                                     "--omark_outdir", str(output / "omark"), "--outfile", str(report)])
    summarize_omark.main()
    rows = list(csv.DictReader(report.read_text().splitlines(), delimiter="\t"))
    assert [row["species"] for row in rows] == ["one", "two"]
    for row in rows:
        assert (row["selected_clade"], row["conserved_hogs"]) == ("Common ancestor", "21")
        assert row["top_detected_clade"] == row["species"] + "-1"
        assert "Common ancestor" in Path(row["sum_file"]).read_text()
    previous = report.read_bytes()
    link = output / "omark" / "one"
    destination = link.readlink()
    link.unlink()
    link.symlink_to(runner.result("one", keys["one"]) / "omark")
    with pytest.raises(ValueError, match="differs from selection"):
        summarize_omark.main()
    assert report.read_bytes() == previous
    link.unlink()
    link.symlink_to(destination)
    Path(rows[1]["sum_file"]).write_text(summary("Common ancestor", 22, 1, "two-1"))
    with pytest.raises(ValueError, match="conserved HOGs"):
        summarize_omark.main()
    assert report.read_bytes() == previous


def test_missing_default_summary_reuses_v1_hits(cohort):
    runner = cohort.runner
    pair = ("one", cohort.seed("one", "Left"))
    result = runner.result(*pair)
    (result / "omark/one.sum").unlink()
    assert runner.evaluate("one", b"one-1") == pair[1]
    assert runner.profiles([pair])[pair]["selected_clade"] == "Left"
    assert cohort.calls == [(result / "one.omamer", None)]
    assert not cohort.opens and runner.searches == 0


def test_profiles_follow_cohort_and_reuse_matching_defaults(cohort):
    runner = cohort.runner
    left = ("one", cohort.seed("one", "Left"))
    sibling = ("two", cohort.seed("two", "Left"))
    shared = ("three", cohort.seed("three", "Common ancestor", hogs=21))
    outside = ("four", cohort.seed("four", "Outside"))
    assert runner.profiles([left])[left]["selected_clade"] == "Left"
    assert runner.profiles([left, sibling])[left]["conserved_hogs"] == 30
    assert not cohort.calls and not cohort.opens
    narrow = runner.profiles([left, shared])
    assert narrow[left]["selected_clade"] == "Common ancestor"
    assert len(cohort.calls) == 1
    broad = runner.profiles([outside, left])
    assert broad[left]["selected_clade"] == "Root"
    assert broad[left]["sum_file"] != narrow[left]["sum_file"]
    assert runner.profiles([shared, left]) == narrow
    assert runner.profiles([left])[left]["selected_clade"] == "Left"
    assert [minimum for _, minimum in cohort.calls] == ["4", "5", "5"]
    assert len(cohort.opens) == 2


def test_concurrent_cohorts_share_one_native_run_per_profile(cohort):
    pairs = [("one", cohort.seed("one", "Left")), ("two", cohort.seed("two", "Right"))]
    with ThreadPoolExecutor(max_workers=2) as pool:
        first, second = pool.map(cohort.runner.profiles, [pairs, pairs[::-1]])
    assert first == second
    assert len(cohort.calls) == 2 and len(cohort.opens) == 1


def test_inconsistent_defaults_and_unknown_clades_fail_closed(cohort):
    left = ("one", cohort.seed("one", "Left"))
    wrong = ("two", cohort.seed("two", "Left", hogs=31))
    unknown = ("three", cohort.seed("three", "Unknown"))
    with pytest.raises(ValueError, match="conserved HOG"):
        cohort.runner.profiles([left, wrong])
    with pytest.raises(ValueError, match="Unknown"):
        cohort.runner.profiles([left, unknown])
    assert not cohort.calls


def test_invalid_cached_reference_cannot_fall_back_to_mixed_defaults(cohort):
    pairs = [("one", cohort.seed("one", "Left")), ("two", cohort.seed("two", "Right"))]
    cohort.runner.profiles(pairs)
    plan, = (cohort.runner.directory / ".references").glob("*.json")
    plan.write_text('{"clade":null,"minimum":null}')
    with pytest.raises(ValueError, match="Invalid cached OMArk reference"):
        cohort.runner.profiles(pairs)


def test_failed_selection_write_restores_previous_links(tmp_path, cohort, monkeypatch):
    runner = cohort.runner
    keys = {"one": cohort.seed("one", "Left"), "two": cohort.seed("two", "Right")}
    monkeypatch.setattr(runner, "protein", lambda name, path: keys[name])
    args = SimpleNamespace(input=[("one", "one.fa"), ("two", "two.fa")], genome=tmp_path / "genome",
                           cds_signature=None, translated=None)
    assert qc.genome(args, runner) == 0
    selection = args.genome / ".omark-inputs.json"
    previous = selection.read_bytes()
    links = {p: p.readlink() for p in args.genome.glob("*/*") if p.is_symlink()}
    assert len(links) == 4
    args.input.pop()

    def fail(path, state):
        assert path == selection
        raise OSError("failed write")

    with monkeypatch.context() as patch:
        patch.setattr(qc, "write_json_atomic", fail)
        with pytest.raises(OSError, match="failed write"):
            qc.genome(args, runner)
    assert selection.read_bytes() == previous
    assert all(p.readlink() == target for p, target in links.items())
    assert qc.genome(args, runner) == 0
    assert not (args.genome / "omark/two").is_symlink()
    assert "Left" in (args.genome / "omark/one/one.sum").read_text()


@pytest.mark.parametrize("error", ["clade", "denominator", "truncated"])
def test_invalid_native_profile_preserves_previous_genome(tmp_path, cohort, monkeypatch, error):
    runner = cohort.runner
    keys = {"one": cohort.seed("one", "Left"), "two": cohort.seed("two", "Common ancestor", hogs=21)}
    monkeypatch.setattr(runner, "protein", lambda name, path: keys[name])
    args = SimpleNamespace(input=[("one", "one.fa")], genome=tmp_path / "genome",
                           cds_signature=None, translated=None)
    assert qc.genome(args, runner) == 0
    selection = args.genome / ".omark-inputs.json"
    previous = selection.read_bytes()
    old = (args.genome / "omark/one").resolve()

    def wrong(hits, out, minimum):
        text = {"clade": summary("Left", 21, 1, "one"), "denominator": summary("Common ancestor", 19, 1, "one"),
                "truncated": "#The selected clade was Common ancestor\n"}[error]
        (out / "one.sum").write_text(text)

    args.input.append(("two", "two.fa"))
    with monkeypatch.context() as patch:
        patch.setattr(runner, "run_omark", wrong)
        with pytest.raises(ValueError, match="OMArk|HOGs"):
            qc.genome(args, runner)
    assert selection.read_bytes() == previous
    assert (args.genome / "omark/one").resolve() == old
    assert not (args.genome / "omark/two").exists()
    assert qc.genome(args, runner) == 0
    assert (args.genome / "omark/one").resolve() != old


def test_refinement_uses_every_nonempty_phase_and_native_counts(tmp_path, cohort, monkeypatch):
    root = tmp_path / "refinement"
    effective = root / "effective"
    effective.mkdir(parents=True)
    plan = root / "plan.json"
    plan.write_text(json.dumps({"request": {}, "species": ["one", "two"]}))
    table = effective / "inputs.tsv"
    table.write_text("species\tprotein\none\tone.fa\ntwo\ttwo.fa\n")
    (effective / "receipt.json").write_text(json.dumps({
        "key": {"plan": hashlib.sha256(plan.read_bytes()).hexdigest()},
        "files": {"inputs.tsv": hashlib.sha256(table.read_bytes()).hexdigest()},
    }))
    keys = {"one": {"input": cohort.seed("one", "Left", 4), "rescued": cohort.seed("one", "Right", 2)},
            "two": {"input": qc.EMPTY_QUERY}}
    refined = {"one": keys["one"]["input"], "two": cohort.seed("two", "Left", 3)}
    monkeypatch.setattr(qc, "catalog_keys", lambda runner, root, request, augmented, name: keys[name].copy())
    monkeypatch.setattr(cohort.runner, "protein", lambda name, path: refined[name])
    args = SimpleNamespace(refinement=root, report=tmp_path / "comparison.tsv")
    for _ in range(2):
        qc.refinement(args, cohort.runner)
    rows = list(csv.DictReader(args.report.read_text().splitlines(), delimiter="\t"))
    assert [r["stage"] for r in rows] == ["input", "rescued", "refined", "input", "refined"]
    assert len(cohort.calls) == 3
    assert rows[0]["sum_file"] == rows[2]["sum_file"]
    assert [r["delta_missing_hogs_from_input"] for r in rows] == ["0", "-2", "0", "", ""]
    assert [r["hogs_comparable_to_input"] for r in rows] == ["1", "1", "1", "0", "0"]
    assert rows[3]["sum_file"] == rows[3]["selected_clade"] == rows[3]["conserved_hogs"] == ""
    for row in (rows[0], rows[1], rows[2], rows[4]):
        assert (row["selected_clade"], row["conserved_hogs"]) == ("Common ancestor", "21")
        assert row["consistent_full"] == "6" and float(row["consistent_full_pct"]) == 60.0
        assert "Common ancestor" in Path(row["sum_file"]).read_text()
    previous = args.report.read_bytes()
    Path(rows[1]["sum_file"]).write_text(summary("Wrong", 21, 2, "one"))
    with pytest.raises(ValueError, match="Expected OMArk clade"):
        qc.refinement(args, cohort.runner)
    assert args.report.read_bytes() == previous
