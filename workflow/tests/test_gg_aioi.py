import gzip
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
G = "((A_a_x:0.15,B_b_x:0.2):0.01,C_c_x:0.4);"
H = "((A_a_x,C_c_x),B_b_x);"
EVENTS = "event\tdonor\trecipient\nT2\tA_a\tB_b\n"
STATE = "a" * 64


def emit(path, data):
    if isinstance(data, dict):
        data = json.dumps(data)
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(data.encode()))
    else:
        path.write_text(data)


@pytest.fixture
def job(monkeypatch, tmp_path, request):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import gg_aioi as aioi

    root = tmp_path / "output/aioi" / getattr(request, "param", "orthogroup") / "OG1"
    alignment = tmp_path / "scratch.fas"
    alignment.write_text(">A_a_x note\nACG\n>B_b_x\nACA\n>C_c_x\nGCA\n")
    initial = tmp_path / "initial.nwk"
    initial.write_text("((A_a_x,B_b_x),C_c_x);")
    species = tmp_path / "species.nwk"
    species.write_text("((A_a,B_b),C_c);")
    args = aioi.parse_args(["--alignment", str(alignment), "--gene-tree", str(initial), "--species-tree",
                             str(species), "--datatype", "dna", "--model", "GTR+R4", "--rooting", "all",
                             "--threads", "2", "--memory-gb", "3", "--gzip", "1", "--support-draws", "20",
                             "--support-seed", "11", "--output", str(root)])
    calls = []
    install_native_fixture(aioi, args, calls, monkeypatch)
    return aioi, args, root, calls


def install_native_fixture(aioi, args, calls, monkeypatch):
    root, species = args.output, args.species_tree

    def cli(*argv):
        calls.append(argv)
        assert argv[0] == "aioi" and "--allow-partial" not in argv
        prefix = argv[argv.index("--prefix") + 1]
        suffix = ".gz" if "--gzip" in argv else ""

        def write(name, data):
            emit(Path(str(prefix) + "." + name + suffix), data)

        if argv[1] == "infer":
            for flag in ("--alignment", "--gene-tree", "--species-tree", "--mapping"):
                path = argv[argv.index(flag) + 1]
                assert path.is_absolute() and path.parent == root / "fit" and path.is_file()
            assert (root / "fit/mapping.tsv").read_text() == "gene\tspecies\nA_a_x\tA_a\nB_b_x\tB_b\nC_c_x\tC_c\n"
            assert argv[argv.index("--support-draws") + 1] == 0
            assert argv[argv.index("--memory-limit") + 1] == "3GiB" and argv[argv.index("--threads") + 1] == 2
            assert argv[argv.index("--reconciliation") + 1] == "DTLX"
            assert argv[argv.index("--seed") + 1] == 0 and "--mad-rooting" not in argv
            inputs = {}
            for name in ("alignment", "mapping", "gene_tree", "species_tree"):
                source = argv[argv.index("--" + name.replace("_", "-")) + 1]
                inputs[name] = {"path": str(source), "sha256": aioi.digest(source)}
            write("run.json", {"status": "success", "exit_code": 0, "inputs": inputs,
                               "model": {"datatype": args.datatype, "substitution": args.model, "reconciliation": "DTLX"},
                               "reconciliation_state_sha256": STATE,
                               "outputs": {"gene_tree_newick": G}, "settings": {"reconciliation": "DTLX",
                               "datatype": args.datatype, "model": args.model}})
            write("gene_tree.nwk", G)
            return
        assert argv[argv.index("--run") + 1] == root / "fit" / ("fit.run.json" + suffix)
        run_path = argv[argv.index("--run") + 1]
        run_hash = aioi.digest(run_path)
        binding = dict(saved_run_path=str(run_path), saved_run_sha256=run_hash, state_sha256=STATE)
        if argv[1] == "reconcile":
            write("events.tsv", EVENTS)
            links = [{"relation": "exact_descendants", "H_branch": i, "G_branch": i} for i in range(3)]
            links.extend([{"relation": "H_only_X1", "H_branch": 3}, {"relation": "G_only_X1", "G_branch": 3}])
            write("reconciliation.json", {"run_sha256": run_hash, "provenance": binding, "H": H, "G": G, "S": species.read_text(),
                  "annotations": {"branch_correspondence": {"rows": links}}})
            write("latent_tree.nwk", H)
            emit(prefix.with_suffix(".completed.json"), {"history_status": "available", "inference_status": "success",
                 "files": aioi.inventory(prefix.parent)})
        else:
            assert argv[1] == "support" and argv[argv.index("--event-support") + 1] == "dtx"
            assert argv[argv.index("--memory-limit") + 1] == "3GiB" and "--mad-rooting" not in argv
            roots = argv[argv.index("--support-roots") + 1]
            assert roots == ("fixed" if args.rooting == "fixed" else "mixed")
            draws = argv[argv.index("--support-draws") + 1]
            seed = argv[argv.index("--support-seed") + 1]
            write("support.json", {"run_sha256": run_hash, "status": "success", "exit_code": 0, "searched": False, "refitted": False,
                  "source": {**binding, "fit_checksum_verified": True},
                  "completion": {"is_complete": 1, "is_partial": "false"},
                  "outputs": {"support_sampling": {"histories_drawn": draws, "draws_requested": draws,
                                                   "event_denominator": draws, "roots": roots, "seed": seed},
                              "observable_event_support": {"status": "ok", "kinds": "DT2X", "draws_completed": draws,
                                                           "draws_requested": draws},
                              "observable_loss_support": {"status": "analytical_empty", "draws_completed": 0}}})

    monkeypatch.setattr(aioi, "tool_identity", lambda name: "binary")
    parser = SimpleNamespace(parse=lambda gene: SimpleNamespace(species_label=gene[:-2]))
    monkeypatch.setitem(sys.modules, "nwkit.species_parser", SimpleNamespace(get_species_parser=lambda args: parser))
    monkeypatch.setattr(aioi, "invoke", cli)


@pytest.mark.parametrize("compressed", [0, 1])
def test_replay_stable_inputs_and_independent_support(job, compressed, tmp_path):
    module, args, root, calls = job
    args.gzip = compressed
    module.run(args)
    assert "--mad-rooting" not in calls[0] and "--root-search" not in calls[0]
    observed = root / "fit" / ("observed.nwk" if compressed else "fit.gene_tree.nwk")
    assert observed.read_text() == G
    generation = module.digest(root / "complete.json")
    assert module.verify_results(observed, expected=generation, draws=20, seed=11)[0] == generation
    for draws, seed in ((0, 11), (19, 11), (20, 12)):
        with pytest.raises(ValueError, match="support"):
            module.verify_results(observed, expected=generation, draws=draws, seed=seed)
    fixed = module.inventory(root / "fit")
    args.alignment.rename(tmp_path / "different-task.fas")
    args.alignment = tmp_path / "different-task.fas"
    module.run(args)
    args.support_seed += 1
    module.run(args)
    args.support_draws += 1
    module.run(args)
    assert [v[1] for v in calls] == ["infer", "reconcile", "support", "support", "support"]
    assert module.inventory(root / "fit") == fixed
    (root / "history/history.completed.json").unlink()
    module.run(args)
    assert calls[-1][1] == "reconcile" and len(calls) == 6
    (root / "fit/mapping.tsv").write_text("bad")
    module.run(args)
    assert [v[1] for v in calls].count("infer") == 2
    assert module.inventory(root / "fit") == fixed
    args.rooting = "fixed"
    args.support_draws = 0
    args.stale_policy = "rebuild"
    module.run(args)
    assert "--root-search" in calls[-2] and "fixed" in calls[-2]
    assert module.read_json(root / "complete.json")["support"] == "unmeasured"
    module.verify_results(observed, draws=0, seed=12)
    with pytest.raises(ValueError, match="support"):
        module.verify_results(observed, draws=20, seed=12)


@pytest.mark.parametrize("failure", ["infer", "reconcile", "support"])
def test_incomplete_native_result_and_safe_retry(job, monkeypatch, failure):
    module, args, root, calls = job
    original = module.invoke

    def partial(*argv):
        original(*argv)
        if argv[1] == failure:
            broken = {"infer": "fit/fit.run.json.gz", "reconcile": "history/history.completed.json",
                      "support": "support/calls.support.json.gz"}
            emit(root / broken[failure], {"complete": False})

    monkeypatch.setattr(module, "invoke", partial)
    with pytest.raises(ValueError, match="incomplete"):
        module.run(args)
    assert not (root / "complete.json").exists()
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert [v[1] for v in calls].count("infer") == (2 if failure == "infer" else 1)
    assert (root / "complete.json").exists()


def test_failed_support_preserves_previous_generation(job, monkeypatch):
    module, args, root, calls = job
    module.run(args)
    before = module.inventory(root / "support")
    args.support_draws = 30

    def fail(*argv):
        assert argv[1] == "support"
        raise subprocess.CalledProcessError(7, "aioi")

    monkeypatch.setattr(module, "invoke", fail)
    with pytest.raises(subprocess.CalledProcessError):
        module.run(args)
    assert not (root / "complete.json").exists()
    assert module.inventory(root / "support") == before


def test_alignment_and_support_preflight(job, monkeypatch):
    module, args, _, calls = job
    species = args.species_tree.read_text()
    args.species_tree.write_text(species.replace("C_c", "D_d"))
    with pytest.raises(ValueError, match="unknown species C_c"):
        module.run(args)
    args.species_tree.write_text(species)
    for text in (">A\nAA\n>A\nAA\n", ">A\nAA\n>B\nA\n", ">A\nA\n>B\nA\n", "text\n"):
        args.alignment.write_text(text)
        with pytest.raises(ValueError):
            module.run(args)
    monkeypatch.setattr(module, "tree_tips", lambda *args, **kwargs: set(range(1025)))
    with pytest.raises(ValueError, match="2048"):
        module.run(args)
    assert not calls


def test_model_and_source_changes_refit(job):
    module, args, root, calls = job
    module.run(args)
    args.rooting, args.datatype, args.model = "all", "aa", "LG+R4"
    args.stale_policy = "rebuild"
    args.alignment.write_text(">A_a_x\nMYQ\n>B_b_x\nMLQ\n>C_c_x\nMLP\n")
    module.run(args)
    infer = calls[3]
    assert infer[1] == "infer" and "--mad-rooting" not in infer and "--root-search" not in infer
    assert infer[infer.index("--datatype") + 1] == "aa" and infer[infer.index("--model") + 1] == "LG+R4"
    args.alignment.write_text(args.alignment.read_text().replace("MLP", "MLK"))
    module.run(args)
    assert calls[6][1] == "infer"
    assert (root / "fit/alignment.fa").read_bytes() == args.alignment.read_bytes()


def test_replay_cannot_modify_fit(job, monkeypatch):
    module, args, root, _ = job
    original = module.invoke

    def changed(*argv):
        original(*argv)
        if argv[1] == "support":
            (root / "fit/initial.nwk").write_text("modified")

    monkeypatch.setattr(module, "invoke", changed)
    with pytest.raises(ValueError, match="changed"):
        module.run(args)
    assert not (root / "complete.json").exists()
    assert not (root / "support.gg.json").exists()
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert (root / "complete.json").exists()


@pytest.mark.parametrize("tree", ["species", "initial", "observed"])
@pytest.mark.parametrize(("unrooted", "rooted"), [
    ("[&U]{}", "[&R]{}"),
    ("{}[&&NHX:nwkit_rooted=no]", "{}[&&NHX:nwkit_rooted=yes]"),
])
def test_explicit_root_declarations(tmp_path, monkeypatch, tree, unrooted, rooted):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import gg_aioi as module

    path = tmp_path / ("G.nwk.gz" if tree == "observed" else "input.nwk")
    text = "((A:1,B:1):1,C:2)" if tree == "species" else G.rstrip(";")
    emit(path, unrooted.format(text) + ";")
    with pytest.raises(ValueError, match="unrooted"):
        module.tree_tips(path, lengths=tree == "observed")
    assert len(module.tree_tips(path, rooted=False)) == 3
    emit(path, rooted.format(text) + ";")
    assert len(module.tree_tips(path, lengths=tree == "observed")) == 3


@pytest.mark.parametrize("result", [
    {"support": {"complete": False, "draws": 20}},
    {"support": {"draws": 0}}, {"draws": 19}, {"draws": 20, "completed_draws": 0},
    {"unrelated": True}, {"requested_draws": 20},
    {"summary": {"status": "partial", "completed_draws": 20}},
    {"settings": {"status": "incomplete", "draws": 20}},
])
def test_support_must_match_requested_draws(job, monkeypatch, result):
    module, args, root, calls = job
    original = module.invoke

    def partial(*argv):
        original(*argv)
        if argv[1] == "support":
            emit(root / "support/calls.support.json.gz", result)

    monkeypatch.setattr(module, "invoke", partial)
    with pytest.raises(ValueError):
        module.run(args)
    assert not (root / "support.gg.json").exists() and not (root / "complete.json").exists()
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]


def test_refit_cannot_discard_extra_file(job):
    module, args, root, calls = job
    module.run(args)
    (root / "fit/notes").write_text("keep")
    original = module.inventory(root / "fit")
    args.gzip = 0
    args.stale_policy = "rebuild"
    with pytest.raises(ValueError, match="Untracked"):
        module.run(args)
    assert module.inventory(root / "fit") == original
    assert len(calls) == 3


@pytest.mark.parametrize("change", ["gzip", "rooting", "executable"])
def test_stale_fit_stops_before_invalidating_complete_family(job, monkeypatch, change):
    module, args, root, calls = job
    module.run(args)
    before = module.inventory(root)
    if change == "gzip":
        args.gzip = 0
    elif change == "rooting":
        args.rooting = "fixed"
    else:
        monkeypatch.setattr(module, "tool_identity", lambda name: "changed")
    args.support_seed += 1
    with pytest.raises(ValueError, match="artifact_stale_policy=rebuild"):
        module.run(args)
    assert module.inventory(root) == before and len(calls) == 3
    args.stale_policy = "rebuild"
    module.run(args)
    assert [call[1] for call in calls[3:]] == ["infer", "reconcile", "support"]


@pytest.mark.parametrize("damage", ["latent", "truncated", "events", "relation", "partial", "exit", "files"])
def test_incomplete_history_never_published(job, monkeypatch, damage):
    m, args, root, _ = job
    original = m.invoke

    def broken(*argv):
        original(*argv)
        if argv[1] != "reconcile":
            return
        directory = root / "history"
        receipt = directory / "history.completed.json"
        completed = m.read_json(receipt)
        if damage == "exit":
            completed["inference_status"] = "partial"
        elif damage == "files":
            completed["files"] = {"history.events.tsv.gz": "0" * 64}
        else:
            if damage in ("latent", "truncated"):
                target = directory / "history.latent_tree.nwk.gz"
                emit(target, ";" if damage == "latent" else "((H1,H2),H3)")
            elif damage == "events":
                target = directory / "history.events.tsv.gz"
                emit(target, "a\tb\n")
            else:
                target = directory / "history.reconciliation.json.gz"
                history = m.read_json(target)
                links = history["annotations"]["branch_correspondence"]
                if damage == "partial":
                    links["status"] = "incomplete"
                else:
                    links["rows"] = [{"relation": "H_only_X1"}]
                emit(target, history)
            completed.setdefault("files", {})[target.name] = m.digest(target)
        emit(receipt, completed)

    monkeypatch.setattr(m, "invoke", broken)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "history.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize(("field", "value"), [
    ("run_sha256", "0" * 64), ("status", "failed"), ("exit_code", 1), ("searched", True), ("refitted", True),
    ("summary.status", "partial"), ("settings.complete", False),
    ("summary.completed_draws", 19), ("summary.draws_completed", 0),
    ("completion.completed_draws", 19), ("outputs.completion.draws_completed", 0),
    ("completion.is_complete", 0), ("completion.is_complete", "false"),
    ("outputs.completion.is_partial", 1), ("outputs.completion.is_partial", "true"),
    ("completion.requested_draws", 21), ("support.completion.completed_draws", 0),
    ("outputs.summary.completed_draws", 21), ("support.completed_draws", 0),
    ("outputs.support_sampling.draws_completed", 19), ("outputs.observable_event_support.completed_draws", 0),
    ("replay.status", "rejected"), ("outputs.replay.status", "unsuccessful"),
    ("inputs.run.status", "failed"), ("inputs.run.sha256", "0" * 64),
    ("inputs.run.path", "/other/fit.run.json.gz"), ("replay.refitted", True),
    ("inputs.run.inference_status", "partial"), ("summary.refitted", True), ("inputs.run.searched", True),
    ("summary.allow_partial", True), ("source.fit_checksum_verified", False),
    ("replay.fit_checksum_verified", False), ("completion.history_status", "failed"),
    ("outputs.history.history_status", "incomplete"),
    ("source.saved_run_path", "/other.run"), ("source.saved_run_sha256", "0" * 64), ("source.state_sha256", "b" * 64),
    ("source.status", "failed"), ("source.complete", False), ("inputs.run.allow_partial", True),
    ("outputs.support_sampling.histories_drawn", 19), ("outputs.support_sampling.event_denominator", 21),
    ("outputs.support_sampling.seed", 12), ("outputs.support_sampling.roots", "mixed"),
    ("outputs.observable_event_support.draws_completed", 0), ("outputs.observable_event_support.draws_requested", 21),
    ("outputs.observable_event_support.status", "partial"), ("outputs.observable_event_support.kinds", "D"),
])
def test_native_replay_mismatch(job, monkeypatch, field, value):
    m, args, root, calls = job
    args.rooting = "fixed"
    original = m.invoke

    def partial(*argv):
        original(*argv)
        if argv[1] == "support":
            path = root / "support/calls.support.json.gz"
            data = section = m.read_json(path)
            *keys, key = field.split(".")
            for parent in keys:
                section = section.setdefault(parent, {})
            section[key] = value
            emit(path, data)

    monkeypatch.setattr(m, "invoke", partial)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "support.gg.json").exists() and not (root / "complete.json").exists()
    monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]
    assert m.read_json(root / "support.gg.json")["inputs"]["roots"] == "fixed"


@pytest.mark.parametrize("result", [{"status": "success", "exit_code": 1}, {"exit_code": 0}, {"complete": True}, {"status": "success", "exit_code": 0}])
def test_fit_needs_successful_inference(job, monkeypatch, result):
    m, args, root, calls = job
    original = m.invoke

    def incomplete(*argv):
        original(*argv)
        if argv[1] == "infer":
            emit(root / "fit/fit.run.json.gz", result)

    monkeypatch.setattr(m, "invoke", incomplete)
    with pytest.raises(ValueError):
        m.run(args)
    assert len(calls) == 1 and not (root / "fit.gg.json").exists()


@pytest.mark.parametrize("damage", ["incomplete", "truncated", "wrong_tips", "no_length", "unrooted"])
def test_observed_g_must_be_complete(job, monkeypatch, damage):
    m, args, root, _ = job
    original = m.invoke

    def changed(*argv):
        original(*argv)
        if argv[1] == "infer":
            content = {"incomplete": ";", "truncated": G[:-1], "wrong_tips": G.replace("A_a_x", "A_a_other"),
                       "no_length": G.replace(":0.15", ""), "unrooted": "[&U]" + G}
            emit(root / "fit/fit.gene_tree.nwk.gz", content[damage])

    monkeypatch.setattr(m, "invoke", changed)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "complete.json").exists() and not (root / "fit.gg.json").exists()


@pytest.mark.parametrize("stage", ["fit", "support", "complete"])
def test_r3_unowned_completion(job, stage):
    m, args, root, calls = job
    root.mkdir(parents=True)
    (root / "complete.json").write_bytes(b'{"other":"retain"}\n')
    if stage != "complete":
        (root / stage).mkdir()
        (root / stage / "notes").write_bytes(b"untouched")
    os.utime(root, (1000, 1000))
    timestamp = root.stat().st_mtime_ns
    before = m.inventory(root)
    with pytest.raises(ValueError):
        m.run(args)
    assert before == m.inventory(root) and not calls
    assert root.stat().st_mtime_ns == timestamp


@pytest.mark.parametrize("damage", ["unrelated", "duplicate_tip", "duplicate_branch", "bogus_id", "missing_branch",
                                    "contradiction", "header", "direction", "empty_event", "replayed", "out_of_range", "wrong_S", "wrong_G",
                                    "invalid_H", "unknown_branch", "unrelated_transfer", "swapped_tips",
                                    "incomplete_H", "unrelated_branch", "replay_digest", "replay_path", "replay_status"])
def test_r3_history_linkage(job, monkeypatch, damage):
    m, args, root, _ = job
    original = m.invoke

    def altered(*argv):
        original(*argv)
        if argv[1] != "reconcile":
            return
        directory = root / "history"
        receipt = directory / "history.completed.json"
        completed = m.read_json(receipt)
        if damage in ("unrelated", "duplicate_tip"):
            target = directory / "history.latent_tree.nwk.gz"
            emit(target, "((x,y),z);" if damage == "unrelated" else "((A_a_x,A_a_x),C_c_x);")
        elif damage in ("header", "direction", "empty_event", "unrelated_transfer"):
            target = directory / "history.events.tsv.gz"
            emit(target, {"header": "event\ta\tb\n", "direction": "event\tdonor\trecipient\nT\tA_a\t.\n",
                          "empty_event": "event\tdonor\trecipient\n\t\t\n",
                          "unrelated_transfer": EVENTS.replace("B_b", "Other_species")}[damage])
        else:
            target = directory / "history.reconciliation.json.gz"
            history = m.read_json(target)
            rows = history["annotations"]["branch_correspondence"]["rows"]
            if damage == "duplicate_branch":
                rows.append(rows[0])
            elif damage == "missing_branch":
                rows.pop()
            elif damage == "bogus_id":
                rows[0] = {"relation": "exact_descendants", "h_note": "a", "g_note": "b"}
            elif damage == "contradiction":
                rows[0]["relation"] = "H_only_X1"
            elif damage == "out_of_range":
                rows[0]["G_branch"] = 1000000
            elif damage == "unknown_branch":
                rows[0]["G_branch"] = "unknown"
            elif damage == "unrelated_branch":
                rows[0].update(H_branch="Other_gene", G_branch="Other_gene")
            elif damage == "swapped_tips":
                rows[0].update(H_branch="A_a_x", G_branch="B_b_x")
            elif damage == "invalid_H":
                history["H"] = ";"
            elif damage == "incomplete_H":
                history["H"] = {"status": "incomplete"}
            elif damage.startswith("replay_"):
                history["inputs"] = {"run": {"replay_digest": {"sha256": "0" * 64},
                                             "replay_path": {"path": "/other/fit.run.json.gz"},
                                             "replay_status": {"status": "failed"}}[damage]}
            elif damage in ("wrong_S", "wrong_G"):
                history[damage[-1]] = "((x,y),z);"
            else:
                history["run_sha256"] = "0" * 64
            emit(target, history)
        completed["files"][target.name] = m.digest(target)
        emit(receipt, completed)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "history.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("section", ["root", "summary", "settings", "support_sampling", "observable_loss_support",
                                     "result", "inference", "inputs"])
def test_r3_unsuccessful_support(job, monkeypatch, section):
    m, args, root, calls = job
    original = m.invoke

    def altered(*argv):
        original(*argv)
        if argv[1] == "support":
            path = root / "support/calls.support.json.gz"
            data = m.read_json(path)
            target = data if section == "root" else (data["outputs"][section] if section in data["outputs"] else data.setdefault(section, {}))
            target["status"] = "rejected" if section in {"result", "inference", "inputs"} else "unsuccessful"
            emit(path, data)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "support.gg.json").exists() and not (root / "complete.json").exists()
    monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]


def test_r3_unowned_transaction_preserves_completion(job):
    m, args, root, calls = job
    m.run(args)
    (root / "fit/notes").write_text("personal")
    m.write_json(root / ".fit.pending", {"path": str(root / "fit")})
    before = m.inventory(root)
    with pytest.raises(ValueError):
        m.run(args)
    assert m.inventory(root) == before and len(calls) == 3


@pytest.mark.parametrize("name", ["fit", "history", "support"])
def test_native_inputs_outside_writable_paths(job, name, tmp_path):
    m, args, root, calls = job
    m.run(args)
    alias = tmp_path / "alias"
    alias.symlink_to(root / name, target_is_directory=True)
    try:
        args.species_map_tsv = str(alias / next((root / name).iterdir()).name)
        before = m.inventory(root)
        with pytest.raises(ValueError, match="overlap"):
            m.run(args)
        assert before == m.inventory(root) and len(calls) == 3
    finally:
        alias.unlink()


@pytest.mark.parametrize(("section", "key", "value"), [
    ("inputs", "alignment", "/wrong/alignment.fa"), ("settings", "reconciliation", "DTL"),
    ("outputs", "gene_tree", "((A_a_x:1,C_c_x:1):2,B_b_x:1);"),
    ("settings", "model", "LG+R4"), ("settings", "datatype", "aa"),
])
def test_fit_bound_to_inputs_and_observed_tree(job, monkeypatch, section, key, value):
    m, args, root, calls = job
    original = m.invoke

    def altered(*argv):
        original(*argv)
        if argv[1] == "infer":
            path = root / "fit/fit.run.json.gz"
            data = m.read_json(path)
            data[section][key] = value
            emit(path, data)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert len(calls) == 1 and not (root / "complete.json").exists()


def test_support_cannot_invalidate_verified_history(job, monkeypatch):
    m, args, root, calls = job
    original = m.invoke

    def altered(*argv):
        original(*argv)
        if argv[1] == "support":
            (root / "history/history.events.tsv.gz").write_bytes(b"")

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "complete.json").exists()
    monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert (root / "complete.json").is_file()
    assert [call[1] for call in calls].count("infer") == 1


def test_nested_replay_binding(job, monkeypatch):
    m, args, root, calls = job
    original = m.invoke

    def nested(*argv):
        original(*argv)
        if argv[1] == "infer":
            return
        run = argv[argv.index("--run") + 1]
        path = root / ("support/calls.support.json.gz" if argv[1] == "support" else "history/history.reconciliation.json.gz")
        result = m.read_json(path)
        result["inputs"] = {"run": {"path": str(run), "sha256": result.pop("run_sha256")}}
        if argv[1] == "support":
            result["summary"] = {"completed_draws": args.support_draws}
        if argv[1] == "reconcile":
            rows = result["annotations"]["branch_correspondence"]["rows"]
            for i, name in enumerate(("A_a_x", "B_b_x", "C_c_x")):
                rows[i].update(H_branch=name, G_branch=name)
        emit(path, result)
        if argv[1] == "reconcile":
            receipt = path.parent / "history.completed.json"
            completed = m.read_json(receipt)
            completed["files"][path.name] = m.digest(path)
            emit(receipt, completed)

    monkeypatch.setattr(m, "invoke", nested)
    m.run(args)
    args.support_seed += 1
    m.run(args)
    assert (root / "complete.json").is_file()
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]


@pytest.mark.parametrize("damage", [None, "misplaced", "bad_digest", "other_output", "wrong_output_digest",
                                    "model", "alignment", "gene_tree", "species_tree", "mapping"])
def test_fit_file_records(job, monkeypatch, damage):
    m, args, root, calls = job
    original = m.invoke

    def infer(*argv):
        original(*argv)
        if argv[1] != "infer":
            return
        path = root / "fit/fit.run.json.gz"
        result = m.read_json(path)
        alignment = result["inputs"]["alignment"]["path"]
        tree = path.parent / "fit.gene_tree.nwk.gz"
        result["outputs"]["gene_tree"] = {"path": str(tree), "sha256": m.digest(tree)}
        if damage == "misplaced":
            result["notes"] = result["inputs"].pop("alignment")
        elif damage == "bad_digest":
            result["inputs"]["alignment"]["sha256"] = "0" * 64
        elif damage == "other_output":
            result["outputs"]["gene_tree"]["path"] = alignment
        elif damage == "wrong_output_digest":
            result["outputs"]["gene_tree"]["sha256"] = "0" * 64
        elif damage:
            section = result["model"] if damage == "model" else result["inputs"][damage]
            section["status"] = "incomplete"
        emit(path, result)

    monkeypatch.setattr(m, "invoke", infer)
    if damage:
        with pytest.raises(ValueError):
            m.run(args)
        assert len(calls) == 1 and not (root / "fit.gg.json").exists() and not (root / "complete.json").exists()
        monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert (root / "complete.json").is_file()


@pytest.mark.parametrize("compressed", [0, 1])
@pytest.mark.parametrize("change", ["child_order", "length", "inline", "unrooted", "model", "datatype", "reconciliation",
                                    "object_unrooted", "object_rooted", "failed_inference",
                                    "misfiled", "no_checksum", "no_tree", "no_state"])
def test_native_fit_contract(job, monkeypatch, compressed, change):
    m, args, root, calls = job
    args.gzip = compressed
    original = m.invoke

    def altered(*argv):
        original(*argv)
        if argv[1] != "infer":
            return
        suffix = ".gz" if compressed else ""
        path = root / "fit" / ("fit.run.json" + suffix)
        data = m.read_json(path)
        if change == "length":
            emit(root / "fit" / ("fit.gene_tree.nwk" + suffix), G.replace("0.15", "50"))
        elif change == "child_order":
            data["outputs"]["gene_tree_newick"] = "[&R](C_c_x:0.4,(B_b_x:0.2,A_a_x:0.15000000001):0.01);"
        elif change == "unrooted":
            data["outputs"]["gene_tree_newick"] = "[&U]" + G
        elif change.startswith("object_"):
            data["outputs"]["gene_tree"] = {"newick": G, "rooted": change == "object_rooted"}
        elif change == "inline":
            data["outputs"]["gene_tree_newick"] = G.replace("0.15", "50")
        elif change == "failed_inference":
            data["inference_status"] = "failed"
        elif change == "misfiled":
            data["inputs"]["notes"] = data["inputs"].pop("alignment")
        elif change == "no_checksum":
            del data["inputs"]["mapping"]["sha256"]
        elif change == "no_tree":
            del data["outputs"]["gene_tree_newick"]
        elif change == "no_state":
            del data["reconciliation_state_sha256"]
        else:
            key = "substitution" if change == "model" else change
            data["model"][key] = {"model": "JC", "datatype": "aa", "reconciliation": "DTL"}[change]
        emit(path, data)

    monkeypatch.setattr(m, "invoke", altered)
    if change in {"child_order", "object_rooted"}:
        m.run(args)
        assert (root / "complete.json").exists()
    else:
        with pytest.raises(ValueError):
            m.run(args)
        assert len(calls) == 1 and not (root / "fit.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("change", ["named", "with_root", "root_for_tip", "numeric_root", "numeric_swap",
                                    "alias", "numeric_transfer", "length", "saved_run_path", "saved_run_sha256",
                                    "counts_only", "missing_endpoints", "valid_endpoints", "ambiguous_endpoints",
                                    "conflicting_type", "conflicting_kind", "single_kind",
                                    "event_status", "event_complete", "event_ok",
                                    "object_H", "object_G", "object_S", "rooted_objects",
                                    "history_failed", "history_incomplete", "history_available", "failed_tree", "checksum_failed",
                                    "nested_failed", "nested_unavailable", "nested_available",
                                    "status_unavailable_H", "status_unavailable_G", "status_unavailable_S",
                                    "status_only_H", "status_only_G", "status_only_S", "status_available",
                                    "unavailable_H", "checksum_H", "unavailable_G", "checksum_S", "verified_S",
                                    "state_sha256", "incomplete_provenance", "unrooted_H", "unrooted_G", "unrooted_S"])
def test_native_history_contract(job, monkeypatch, change):
    m, args, root, calls = job
    original = m.invoke
    directory = root / "history"

    def altered(*argv):
        original(*argv)
        if argv[1] == "infer" and change in {"named", "with_root", "root_for_tip"}:
            emit(root / "fit/fit.gene_tree.nwk.gz", G.replace("):", ")gi:").replace(");", ")gr;"))
        if argv[1] != "reconcile":
            return
        path = directory / "history.reconciliation.json.gz"
        data = m.read_json(path)
        rows = data["annotations"]["branch_correspondence"]["rows"]
        if change in {"named", "with_root", "root_for_tip"}:
            emit(directory / "history.latent_tree.nwk.gz", H.replace("),", ")hi,").replace(");", ")hr;"))
            for row, name in zip(rows[:3], ("A_a_x", "B_b_x", "C_c_x"), strict=True):
                row.update(H_branch=name, G_branch=name)
            rows[3]["H_branch"], rows[4]["G_branch"] = "hi", "gi"
            if change != "named":
                if change == "root_for_tip":
                    rows.pop(2)
                rows.append(dict(relation="exact_descendants", H_branch="hr", G_branch="gr"))
        elif change == "numeric_root":
            rows[2].update(H_branch=4, G_branch=4)
        elif change == "numeric_swap":
            rows[0]["G_branch"], rows[1]["G_branch"] = 1, 0
        elif change in {"alias", "numeric_transfer"}:
            direction = "1\t01" if change == "alias" else "1\t2"
            emit(directory / "history.events.tsv.gz", EVENTS.replace("A_a\tB_b", direction))
        elif change.startswith("event_"):
            status = "incomplete" if change == "event_status" else "ok"
            complete = int(change != "event_complete")
            emit(directory / "history.events.tsv.gz",
                 f"event\tdonor\trecipient\tstatus\tcomplete\texit_code\nT2\tA_a\tB_b\t{status}\t{complete}\t0\n")
        elif change in {"conflicting_type", "conflicting_kind", "single_kind"}:
            header, row = {
                "conflicting_type": ("type\tevent", "D\tT2"),
                "conflicting_kind": ("event\tevent_kind", "X1\tTRANSFER"),
                "single_kind": ("event_kind", "T2"),
            }[change]
            endpoints = "A_a\tB_b" if change == "single_kind" else ".\t."
            emit(directory / "history.events.tsv.gz", f"{header}\tdonor\trecipient\n{row}\t{endpoints}\n")
        elif change == "counts_only" or change.endswith("_endpoints"):
            header, row = "event\tdonor_count\trecipient_count", "T2\t1\t2"
            if change != "counts_only":
                header += "\tdonor\trecipient"
                row += "\tA_a\tB_b" if change == "valid_endpoints" else "\t.\t."
            if change == "ambiguous_endpoints":
                header += "\tdonor_species\trecipient_species"
                row += "\tA_a\tB_b"
            emit(directory / "history.events.tsv.gz", f"{header}\n{row}\n")
        elif change.startswith("object_") or change == "rooted_objects":
            for name in ("H", "G", "S"):
                data[name] = {"newick": data[name], "rooted": change != f"object_{name}"}
        elif change == "failed_tree":
            data["H"] = {"newick": H, "history_status": "incomplete"}
        elif change.startswith("status_"):
            if change == "status_available":
                for name in "HGS":
                    data[name] = {"newick": data[name], "status": "available"}
            else:
                name = change[-1]
                record = {} if change.startswith("status_only") else {"newick": data[name]}
                data[name] = {**record, "status": "unavailable"}
        elif change.startswith(("unavailable_", "checksum_", "verified_")) and change[-1] in "HGS":
            name = change[-1]
            data[name] = {"newick": data[name], "history_status": "unavailable" if change.startswith("unavailable") else "available",
                          "fit_checksum_verified": not change.startswith("checksum")}
        elif change == "checksum_failed":
            data["provenance"]["fit_checksum_verified"] = False
        elif change.startswith("nested_"):
            data["history"] = {"history_status": change.removeprefix("nested_")}
        elif change.startswith("history_"):
            section = data["provenance"] if change == "history_incomplete" else data
            section["history_status"] = change.removeprefix("history_")
        elif change == "incomplete_provenance":
            data["provenance"]["complete"] = False
        elif change == "length":
            data["G"] = G.replace("0.15", "50")
        elif change.startswith("unrooted_"):
            name = change[-1]
            data[name] = ("[&U]" + data[name] if name != "S" else
                          {"newick": data[name].replace(";", "[&&NHX:nwkit_rooted=no];")})
        else:
            data["provenance"][change] = "/other.run" if change == "saved_run_path" else "0" * 64
        emit(path, data)
        receipt = directory / "history.completed.json"
        completed = m.read_json(receipt)
        completed["files"] = {name: m.digest(directory / name) for name in completed["files"]}
        emit(receipt, completed)

    monkeypatch.setattr(m, "invoke", altered)
    if change in {"named", "with_root", "numeric_transfer", "valid_endpoints", "single_kind", "event_ok",
                  "rooted_objects", "history_available", "nested_available", "verified_S", "status_available"}:
        m.run(args)
        assert (root / "complete.json").exists()
    else:
        with pytest.raises(ValueError):
            m.run(args)
        assert not (root / "history.gg.json").exists() and not (root / "complete.json").exists()
        monkeypatch.setattr(m, "invoke", original)
        m.run(args)
        assert [call[1] for call in calls] == ["infer", "reconcile", "reconcile", "support"]


@pytest.fixture
def core_dispatch(job, tmp_path, monkeypatch):
    """Use the core's argument lists with the real artifact checker, writer and Python cache."""
    m, args, _, calls = job
    monkeypatch.chdir(tmp_path)
    core = (SUPPORT.parent / "core/gg_gene_evolution_core.sh").read_text()
    functions = core[core.index("gene_evolution_model_is_aa() {"):core.index("write_species_trait_foreground_regex_table() {")]
    iqtree = (core[core.index("build_iqtree_mem_args() {"):core.index("resolve_query_blast_evalue() {")]
              + core[core.index('task="IQ-TREE"'):core.index("gene_nwkit_identity=$(python")])
    rooting = core[core.index('task="Gene tree rooting"'):core.index('task="Orthogroup extraction with NWKIT"')]
    extraction = (core[core.index("set_analysis_file() {"):core.index("set_default_analysis_files() {")]
                  + core[core.index("file_og_orthogroup_extraction_nwk="):core.index("file_og_generax_nhx=")]
                  + core[core.index('task="Orthogroup extraction with NWKIT"'):core.index('task="GeneRax"')])
    pruning = core[core.index("prepare_species_tree_pruned() ("):core.index("# The producer waits for its child")]
    prepare = core[core.index("# Define intermediate files for downstream analysis."):core.index('echo "Checking parameter conflicts...')]
    # Keep both producers and their cache checks. Substitute the database search
    # with a small table whose best hit depends on the actual converted query.
    query = (core[core.index('task="Query fasta generation"'):core.index('  if [[ ${query_blast_method} == "tblastn" ]]; then', core.index('task="In-frame query BLAST'))]
             + r"""
  echo blast >> query.calls
  effective_query_blast_evalue=1e-5 query_blast_query_max_aa_len=3
  best=A_a_x
  if gzip -dc "$file_og_query_aa_fasta" | grep -q MKK; then best=B_b_x; fi
  printf 'qacc\tsacc\tevalue\nexternal\t%s\t1e-12\n' "$best" > blast_out_inframe.tmp3.tsv
  if [[ $change == subset_producer_blast ]]; then printf '>external\nMKK\n' | gzip -c > "$file_og_query_aa_fasta"; fi
""" + core[core.index('  if [[ -s blast_out_inframe.tmp3.tsv ]]'):core.index('task="Fasta generation"')])
    producer = tmp_path / "gg_aioi.py"
    producer.write_bytes((SUPPORT / producer.name).read_bytes())
    script = r"""
source "$1/gg_util.sh"
gg_support_dir=$PWD
gg_artifact_provenance_script_path() { echo "$SUPPORT_DIR/artifact_provenance.py"; }
gg_workspace_dir=$PWD gg_workspace_output_dir=$PWD/output dir_output_active=$PWD/output/$8
mode_gene_evolution=$8 og_id=OG1 gene_nwkit_identity=$2 artifact_stale_policy=$3
species_tree_pruned=$PWD/species.nwk file_og_unrooted_tree_analysis=$PWD/initial.nwk
file_og_trimmed_aln_analysis=$PWD/scratch.fas species_label_parser=extended-taxonomic
species_label_regex="" species_label_map_tsv=$PWD/labels.tsv GG_TASK_CPUS=2 GG_MEM_TOOL_GB=3 genetic_code=1
file_og_rooted_tree_analysis=$PWD/initial.nwk
reconciliation_backend=aioi aioi_rooting=$5 gene_tree_model=GTR+R4 input_sequence_mode=cds aioi_support_seed=$4
""" + functions + pruning + r"""
if [[ -n $6 ]]; then
  reconciliation_backend=aioi species_tree=$PWD/source.nwk dir_sp_cds=$PWD/empty
  gg_support_dir=$1 dir_tmp=$PWD gene_family_task_tmp_dir=$PWD
  prune_change=$6
  nwkit() {
    [[ $1 == prune ]] || exit 91
    cp "$3" "${!#}"
    if [[ $prune_change == source_swap ]]; then mv replacement.nwk "$3"; fi
  }
  set_default_analysis_files() { :; }
""" + prepare + r"""
  gg_support_dir=$PWD
  if [[ $6 == replace ]]; then cp replacement.nwk "$PWD/species.nwk"; fi
fi
seqkit() {
  if [[ $1 == stats ]]; then
    printf 'header\nquery Fasta Protein\n'
  elif [[ $1 == seq && ${4:-} == "$PWD/query.fa" ]]; then
    echo convert >> query.calls
    gzip -c "$4" > "$6"
    if [[ $change == subset_producer_convert ]]; then mv next.fa "$file_query_gene"; fi
  elif [[ $1 == translate ]]; then
    if [[ $5 == *.gz ]]; then gzip -dc "$5"; else cat "$5"; fi |
      sed -e 's/^AC[GA]$/T/' -e 's/^GCA$/A/' -e 's/^ATG$/M/'
  elif [[ $# == 4 ]]; then
    cat "$4"
  else
    cp "$4" "$6"
  fi
}
if [[ -z $7 ]]; then
  # Fixture boundary for tests that start with a verified initial tree.
  aioi_ml_sha256=$(gg_runtime_file_sha256 "$file_og_unrooted_tree_analysis")
  aioi_rooted_sha256=$aioi_ml_sha256
else
  gg_support_dir=$1
  run_generax=0 gene_tree_model=LG+R4 tree_fit_model= run_iqtree=1 iqtree_fast_mode_gt=2000
  file_og_iqtree_tree=$dir_output_active/iqtree_tree/OG1_iqtree.nwk
  file_og_unrooted_tree_analysis=$file_og_iqtree_tree
  change=$7
  if [[ $change == subset_producer* ]]; then
    run_extract_query_fasta=1 run_query_blast=1 query_blast_method=tblastn query_blast_evalue=1e-5
    query_blast_auto_evalue_maxlen_cutoffs=auto file_query_gene=$PWD/query.fa
    file_og_query_aa_fasta=$dir_output_active/query_aa_fasta/OG1_query.aa.fa.gz file_og_query_blast=$PWD/blast.tsv
    dir_sp_cds=$PWD file_species_cds_store_manifest=$PWD/index.json
    ensure_species_fasta_sequence_store() { :; }
""" + query + r"""
  fi
  if [[ $change == publish ]]; then
    cp_out() {
      _gg_atomic_copy_one "$1" "$2" || return $?
      mv variant.fa "$file_og_trimmed_aln_analysis"
    }
  fi
  iqtree() {
    echo search >> iqtree.calls
    [[ $1 == -s && $2 == generax_input_alignment.fas ]]
    cp "$2" iqtree.received
    cp initial.nwk OG1.treefile
    if [[ $change == search ]]; then mv variant.fa "$file_og_trimmed_aln_analysis"; fi
    if [[ $change == subset_producer_iq ]]; then mv next.fa "$file_query_gene"; fi
    if [[ $change == subset_producer_translated ]]; then printf '>external\nMKK\n' | gzip -c > "$file_og_query_aa_fasta"; fi
    if [[ $change == subset_producer_hits ]]; then sed 's/A_a_x/B_b_x/' blast.tsv > changed && mv changed blast.tsv; fi
  }
""" + iqtree + r"""
  if [[ $aioi_rooting == fixed || $change == subset* ]]; then
    run_tree_root=1 tree_rooting_method=mad run_orthogroup_extraction=0
    file_og_rooted_tree=$dir_output_active/aioi_initial_tree/OG1_root.nwk
    file_og_rooted_tree_analysis=$file_og_rooted_tree file_og_rooted_log=$dir_output_active/rooted_tree_log/OG1_root.txt
    if [[ $change == subset_candidates* || $change == map_* ]]; then
      artifact_legacy_policy=stop
      tree_rooting_method=reconciliation reconciliation_duplication_cost=1 reconciliation_loss_cost=1
      file_og_root_candidates=$dir_output_active/root_candidates/OG1_roots.nwk
    fi
    nwkit() {
      cp initial.nwk OG1.root.tmp.nwk
      if [[ $tree_rooting_method == reconciliation ]]; then cp initial.nwk OG1.root_candidates.nwk; fi
      echo root >> root.calls
      if [[ $change == map_swap ]]; then mv replacement.tsv "$species_label_map_tsv"; fi
    }
""" + rooting + r"""
  fi
  if [[ $change == subset* ]]; then
    run_orthogroup_extraction=1 file_query_gene=$PWD/query.fa file_og_query_blast=$PWD/blast.tsv
    if [[ $change == subset_candidates_swap ]]; then printf '((A_a_x,C_c_x),B_b_x);' > "$file_og_root_candidates"; fi
    gg_shared_lock_python() { type -P python; }
    gg_step_skip() {
      case "$change" in
        subset_cache_query) mv next.fa "$file_query_gene" ;;
        subset_cache_blast|subset_cache_appear) mv next.tsv "$file_og_query_blast" ;;
        subset_cache_disappear) mv "$file_og_query_blast" previous.tsv ;;
      esac
    }
    python() {
      if [[ $1 == - && $2 == "$file_query_gene" ]]; then
        # Substitute only the NWKIT parser. Run the core's seed selection and BLAST ranking.
        shift
        command python -c '
import sys, types
from pathlib import Path
from Bio import Phylo
from io import StringIO
sys.modules["nwkit.util"] = types.SimpleNamespace(
    read_tree_strings=lambda path: [Path(path).read_text()],
    read_tree=lambda text, *a, **k: types.SimpleNamespace(leaves=Phylo.read(StringIO(text), "newick").get_terminals))
exec(sys.stdin.read())
' "$@"
      else command python "$@"; fi
    }
    nwkit() {
      [[ $1 == subtree ]] || exit 91
      if [[ $change == subset_candidates_during ]]; then printf '((A_a_x,C_c_x),B_b_x);' > "$3"; fi
      if [[ $tree_rooting_method == reconciliation ]]; then cp "$3" selected.nwk; fi
      echo "$7" >> seeds
      case "$change" in
        subset_seed_query) mv next.fa "$file_query_gene" ;;
        subset_seed_blast|subset_seed_appear) mv next.tsv "$file_og_query_blast" ;;
        subset_seed_disappear) mv "$file_og_query_blast" previous.tsv ;;
      esac
      echo subset >> extraction.calls
      printf '((B_b_x,C_c_x),A_a_x);' > OG1.orthogroup_extraction.tmp.nwk
      printf '((A_a_x,C_c_x),B_b_x);' > OG1.orthogroup_extraction.rooted.tmp.nwk
      sed 's/^ACG$/ATG/' scratch.fas > OG1.orthogroup_extraction.intersected.tmp.fasta
    }
    cdskit() { gzip -c "$7" > "$9"; }
""" + extraction + r"""
    unset -f python
  fi
  gg_support_dir=$PWD
  if [[ $7 == source || $7 == cached ]]; then mv variant.fa "$file_og_trimmed_aln_analysis"; fi
  if [[ $7 == scratch ]]; then sed 's/^T$/M/' iqtree.received > "$iqtree_alignment"; fi
fi
python() {
  if [[ "$1" != */gg_aioi.py ]]; then command python "$@"; return; fi
  shift
  printf '%s\n' "$@" > producer.args
  return 75
}
run_aioi_family
"""

    (tmp_path / "labels.tsv").write_text("gene\tspecies\nA_a_x\tA_a\nB_b_x\tB_b\nC_c_x\tC_c\n")

    def dispatch(identity, policy, seed, status=75, *, terminate=False, tree="", translated=""):
        result = subprocess.run(["bash", "-eu", "-c", script, "_", SUPPORT, identity, policy, str(seed), args.rooting, tree, translated,
                                 args.output.parent.name],
                                env={**os.environ, "SUPPORT_DIR": str(SUPPORT)}, capture_output=True, text=True)
        assert result.returncode == status, result.stdout + result.stderr
        if translated in {"subset_candidates_swap", "subset_candidates_during"}:
            assert "root_candidates" in result.stderr, result.stderr
        if translated == "publish":
            assert "trimmed_alignment changed" in result.stderr
        if translated == "search":
            assert "changed during IQ-TREE" in result.stderr
        if terminate:
            worker = """
import os, sys, pytest
from pathlib import Path
sys.path[:0] = sys.argv[1:]
import gg_aioi as m
from test_gg_aioi import install_native_fixture
args = m.parse_args(Path("producer.args").read_text().splitlines())
calls = []
install_native_fixture(m, args, calls, pytest.MonkeyPatch())
native = m.invoke
def interrupt(*argv):
    if argv[1] == "support":
        assert [call[1] for call in calls] == ["infer", "reconcile"]
        os._exit(77)
    native(*argv)
m.invoke = interrupt
m.run(args)
"""
            child = subprocess.run([sys.executable, "-c", worker, SUPPORT, SUPPORT.parent / "tests"],
                                   capture_output=True, text=True)
            assert child.returncode == 77, child.stdout + child.stderr
        elif status == 75:
            if translated == "handoff":
                Path("variant.fa").replace(args.alignment)
            parsed = m.parse_args(Path("producer.args").read_text().splitlines())
            if translated == "swap_tree":
                parsed.gene_tree.write_text("((A_a_x,C_c_x),B_b_x);")
            elif translated == "subset_swap":
                parsed.gene_tree.write_bytes(args.gene_tree.read_bytes())
            elif translated == "map_handoff":
                Path("replacement.tsv").replace(parsed.species_map_tsv)
            elif translated == "subset_query_handoff":
                Path("next.fa").replace("query.fa")
            elif translated == "subset_blast_handoff":
                Path("next.tsv").replace("blast.tsv")
            m.run(parsed)

    return dispatch


@pytest.mark.parametrize("change", ["source", "scratch", "handoff", "unchanged", "search", "cached"])
def test_translated_alignment_handoff(job, core_dispatch, tmp_path, change):
    m, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    original = args.alignment.read_text()
    (tmp_path / "variant.fa").write_text(original.replace("ACG", "ATG"))
    manifest = tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi.json"
    iqtree = manifest.with_name("OG1.iqtree.json")
    if change == "search":
        core_dispatch("first", "stop", 10, status=1, translated=change)
        assert not iqtree.exists() and not manifest.exists() and not calls
    elif change != "unchanged":
        if change == "cached":
            core_dispatch("first", "stop", 10, translated="unchanged")
            before = m.inventory(root)
            calls.clear()
        with pytest.raises(ValueError, match="alignment"):
            core_dispatch("first", "rebuild" if change == "cached" else "stop", 10, translated=change)
        assert not calls
        if change == "cached":
            assert before == m.inventory(root)
        else:
            assert not manifest.exists() and not (root / "complete.json").exists()
        assert (tmp_path / "iqtree.received").read_text().splitlines()[1] == "T"
    core_dispatch("first", "rebuild", 10, translated="unchanged")
    staged = root / "fit/alignment.fa"
    assert staged.read_bytes() == (tmp_path / "iqtree.received").read_bytes()
    assert (root / "fit/source.fa").read_bytes() == args.alignment.read_bytes()
    assert (root / "fit/species_map.tsv").read_bytes() == (tmp_path / "labels.tsv").read_bytes()
    assert staged.read_text().splitlines()[1] == ("T" if change in ("unchanged", "scratch") else "M")
    assert m.read_json(iqtree)["inputs"][0]["sha256"] == m.digest(args.alignment)
    assert {row["label"]: row["sha256"] for row in m.read_json(manifest)["inputs"]}["alignment"] == m.digest(args.alignment)
    assert (root / "complete.json").is_file()


def test_translated_alignment_publication_retry(job, core_dispatch, tmp_path):
    m, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    (tmp_path / "variant.fa").write_text(args.alignment.read_text().replace("ACG", "ATG"))
    iq = tmp_path / "output/orthogroup/artifact_provenance/OG1.iqtree.json"
    core_dispatch("first", "rebuild", 10, status=1, translated="publish")
    assert not iq.exists() and not calls and not (root / "complete.json").exists()
    core_dispatch("first", "rebuild", 10, translated="unchanged")
    assert (tmp_path / "iqtree.calls").read_text().splitlines() == ["search", "search"]
    assert m.read_json(iq)["inputs"][0]["sha256"] == m.digest(args.alignment)
    assert (root / "fit/alignment.fa").read_bytes() == (tmp_path / "iqtree.received").read_bytes()
    assert [call[1] for call in calls] == ["infer", "reconcile", "support"]


@pytest.mark.parametrize("rooting", ["all", "fixed"])
@pytest.mark.parametrize("cached", [False, True])
def test_initial_tree_handoff(job, core_dispatch, tmp_path, rooting, cached):
    m, args, root, calls = job
    args.datatype, args.model, args.rooting = "aa", "LG+R4", rooting
    if cached:
        core_dispatch("first", "stop", 10, translated="unchanged")
        before = m.inventory(root)
        calls.clear()
    with pytest.raises(ValueError, match="initial tree"):
        core_dispatch("first", "rebuild", 11, translated="swap_tree")
    assert not calls
    if cached:
        assert m.inventory(root) == before
    else:
        assert not (root / "complete.json").exists()
    core_dispatch("first", "rebuild", 11, translated="unchanged")
    assert (root / "fit/initial.nwk").read_bytes() == args.gene_tree.read_bytes()
    assert (tmp_path / "iqtree.calls").read_text().count("search") == (2 if rooting == "all" else 1)
    if rooting == "fixed":
        assert (tmp_path / "root.calls").read_text().count("root") == 2
    assert [call[1] for call in calls] == (["support"] if cached else ["infer", "reconcile", "support"])


@pytest.mark.parametrize("job", ["query2family"], indirect=True)
@pytest.mark.parametrize("rooting", ["all", "fixed"])
def test_extraction_handoff(job, core_dispatch, tmp_path, rooting):
    _, args, root, calls = job
    args.datatype, args.model, args.rooting = "aa", "LG+R4", rooting
    (tmp_path / "query.fa").write_text(">A_a_x\nACG\n")
    with pytest.raises(ValueError, match="initial tree"):
        core_dispatch("first", "rebuild", 10, translated="subset_swap")
    assert not calls and not (root / "complete.json").exists()
    core_dispatch("first", "rebuild", 10, translated="subset")
    core_dispatch("first", "stop", 11, translated="subset")
    expected = "((B_b_x,C_c_x),A_a_x);" if rooting == "all" else "((A_a_x,C_c_x),B_b_x);"
    assert (root / "fit/initial.nwk").read_text() == expected
    assert (root / "fit/alignment.fa").read_text().splitlines()[1] == "M"
    with gzip.open(root / "fit/source.fa.gz", "rt") as source:
        assert source.read().splitlines()[1] == "ATG"
    assert (tmp_path / "iqtree.calls").read_text() == "search\n"
    assert (tmp_path / "extraction.calls").read_text() == "subset\nsubset\n"
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]


@pytest.mark.parametrize("changed", ["implementation", "nwkit"])
def test_core_producer_rebuild(job, core_dispatch, tmp_path, changed):
    _, _, _, calls = job
    dispatch = core_dispatch
    dispatch("first", "stop", 10)
    dispatch("first", "rebuild", 11)
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support"]
    if changed == "implementation":
        producer = tmp_path / "gg_aioi.py"
        producer.write_bytes(producer.read_bytes() + b"\n")
    identity = "second" if changed == "nwkit" else "first"
    dispatch(identity, "stop", 11, 3)
    dispatch(identity, "rebuild", 11)
    assert [call[1] for call in calls[4:]] == ["infer", "reconcile", "support"]


@pytest.mark.parametrize("policy", ["stop", "rebuild"])
@pytest.mark.parametrize("terminate", [False, True])
def test_core_retry_after_support_failure(job, core_dispatch, monkeypatch, policy, terminate):
    m, args, root, calls = job
    core_dispatch("first", "stop", 10)
    args.rooting = "fixed"
    original = m.invoke

    def fail(*argv):
        original(*argv)
        if argv[1] == "support":
            raise subprocess.CalledProcessError(7, "aioi")

    monkeypatch.setattr(m, "invoke", fail)
    if terminate:
        core_dispatch("first", "rebuild", 11, terminate=True)
        assert (root / ".support.pending").is_file()
    else:
        with pytest.raises(subprocess.CalledProcessError):
            core_dispatch("first", "rebuild", 11)
        assert [call[1] for call in calls[3:]] == ["infer", "reconcile", "support"]
    assert not (root / "complete.json").exists()
    calls.clear()

    def snapshots():
        return [(file.stat().st_mtime_ns, m.digest(file))
                for name in ("fit", "history") for file in sorted((root / name).iterdir())]

    before = snapshots()
    monkeypatch.setattr(m, "invoke", original)
    core_dispatch("first", policy, 12)
    assert [call[1] for call in calls] == ["support"]
    assert snapshots() == before and m.read_json(root / "support.gg.json")["inputs"]["seed"] == 12
    assert (root / "complete.json").exists()


@pytest.mark.parametrize("timing", ["before_record", "after_record", "restore_after_record"])
def test_core_source_changed_at_publication(job, core_dispatch, monkeypatch, tmp_path, timing):
    import artifact_provenance

    _, args, root, _ = job
    core_dispatch("first", "stop", 10)
    manifest = tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi.json"
    before = manifest.read_bytes()
    args.rooting = "fixed"
    path = args.species_tree
    saved = path.read_bytes()
    build = artifact_provenance.build_contract

    def replace():
        replacement = tmp_path / "next.nwk"
        replacement.write_text("((A_a,C_c),B_b);")
        replacement.replace(path)

    def intercept(*argv, **kwargs):
        if timing != "after_record":
            replace()
        result = build(*argv, **kwargs)
        if timing == "after_record":
            replace()
        if timing == "restore_after_record":
            path.write_bytes(saved)
        return result

    monkeypatch.setattr(artifact_provenance, "build_contract", intercept)
    with pytest.raises(ValueError, match="changed"):
        core_dispatch("first", "rebuild", 11)
    assert manifest.read_bytes() == before and not (root / "complete.json").exists()
    path.write_bytes(saved)
    monkeypatch.setattr(artifact_provenance, "build_contract", build)
    core_dispatch("first", "rebuild", 12)
    assert (root / "complete.json").is_file()


def test_core_replacement_after_contract_validation(job, core_dispatch, monkeypatch, tmp_path):
    import artifact_provenance

    m, args, root, calls = job
    publish = artifact_provenance.write_manifest_atomic

    def replace_and_publish(path, payload):
        args.species_tree.write_text("((A_a,C_c),B_b);")
        publish(path, payload)

    monkeypatch.setattr(artifact_provenance, "write_manifest_atomic", replace_and_publish)
    with pytest.raises(ValueError, match="changed"):
        core_dispatch("first", "stop", 10)
    manifest = m.read_json(tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi.json")
    staged = root / "fit/species.nwk"
    inputs = {item["label"]: item["sha256"] for item in manifest["inputs"]}
    assert inputs["species_tree"] == m.digest(staged) != m.digest(args.species_tree)
    assert not (root / "complete.json").exists()
    args.species_tree.write_bytes(staged.read_bytes())
    monkeypatch.setattr(artifact_provenance, "write_manifest_atomic", publish)
    core_dispatch("first", "stop", 11)
    assert [call[1] for call in calls].count("infer") == 1 and (root / "complete.json").exists()


@pytest.mark.parametrize("source", ["species.nwk", "initial.nwk", "scratch.fas", "labels.tsv"])
def test_core_live_source_replacement(job, core_dispatch, monkeypatch, tmp_path, source):
    m, _, root, calls = job
    core_dispatch("first", "stop", 10)
    manifest = tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi.json"
    before = manifest.read_bytes()
    path = tmp_path / source
    saved = path.read_bytes()
    original = m.invoke

    def replace(*argv):
        original(*argv)
        assert argv[1] == "support"
        path.write_bytes(b"((A_a,C_c),B_b);" if source == "species.nwk" else saved + b"\n")

    monkeypatch.setattr(m, "invoke", replace)
    with pytest.raises(ValueError, match="changed"):
        core_dispatch("first", "rebuild", 11)
    assert manifest.read_bytes() == before and not (root / "complete.json").exists()
    path.write_bytes(saved)
    monkeypatch.setattr(m, "invoke", original)
    core_dispatch("first", "stop", 12)
    assert [call[1] for call in calls] == ["infer", "reconcile", "support", "support", "support"]
    assert (root / "complete.json").exists()


@pytest.mark.parametrize("cached", [False, True])
def test_species_selection_survives_shared_tree_replacement(job, core_dispatch, tmp_path, cached):
    m, args, root, calls = job
    four = "(((A_a,B_b),C_c),D_d);"
    (tmp_path / "source.nwk").write_text(four)
    (tmp_path / "replacement.nwk").write_bytes(args.species_tree.read_bytes())
    args.species_tree.unlink()
    if cached:
        core_dispatch("test", "rebuild", 11, tree="prepare")
        assert (root / "fit/species.nwk").read_text() == four
        calls.clear()
    completion = root / "complete.json"
    previous = completion.read_bytes() if cached else None
    with pytest.raises(ValueError, match="species tree"):
        core_dispatch("test", "rebuild", 12, tree="replace")
    assert not calls
    assert (completion.read_bytes() if completion.exists() else None) == previous
    core_dispatch("test", "rebuild", 12, tree="prepare")
    assert (root / "fit/species.nwk").read_text() == four
    assert [cmd[1] for cmd in calls] == (["support"] if cached else ["infer", "reconcile", "support"])
    assert m.read_json(root / "complete.json")["support"] == m.digest(root / "support.gg.json")


def test_pruning_source_handoff(job, core_dispatch, tmp_path):
    _, args, root, calls = job
    source = args.species_tree.rename(tmp_path / "source.nwk")
    changed = "((A_a,C_c),B_b);"
    (tmp_path / "replacement.nwk").write_text(changed)
    (tmp_path / "empty").mkdir()
    for name in ("A_a", "B_b", "C_c"):
        (tmp_path / f"empty/{name}.fa").write_text(f">{name}_x\nACG\n")
    core_dispatch("test", "rebuild", 11, tree="source_swap", status=1)
    assert source.read_text() == changed and not calls
    assert not (tmp_path / "species.nwk.provenance.json").exists()
    core_dispatch("test", "stop", 11, tree="prepare")
    assert (root / "fit/species.nwk").read_text() == changed


def test_root_map_handoff(job, core_dispatch, tmp_path):
    _, args, root, calls = job
    args.datatype, args.model, args.rooting = "aa", "LG+R4", "fixed"
    labels = tmp_path / "labels.tsv"
    approved = labels.read_bytes()
    replacement = "gene\tspecies\nA_a_x\tB_b\nB_b_x\tA_a\nC_c_x\tC_c\n"
    (tmp_path / "replacement.tsv").write_text(replacement)
    core_dispatch("test", "rebuild", 11, translated="map_swap", status=1)
    assert labels.read_bytes() != approved and not calls
    assert not (tmp_path / "output/orthogroup/artifact_provenance/OG1.tree_root.json").exists()
    labels.write_bytes(approved)
    core_dispatch("test", "stop", 11, translated="map_retry")
    previous = (root / "complete.json").read_bytes()
    calls.clear()
    (tmp_path / "replacement.tsv").write_text(replacement)
    with pytest.raises(ValueError, match="Species map changed"):
        core_dispatch("test", "rebuild", 12, translated="map_handoff")
    assert not calls and (root / "complete.json").read_bytes() == previous
    labels.write_bytes(approved)
    core_dispatch("test", "stop", 12, translated="map_retry")
    assert [call[1] for call in calls] == ["support"]
    assert (tmp_path / "root.calls").read_text() == "root\nroot\n"
    assert (root / "complete.json").is_file()


@pytest.mark.parametrize("record", ["settings", "alignment", "receipt", "history", "provenance", "G", "row", "event"])
def test_pending_native_record_blocks_rebuild_and_retries(job, monkeypatch, record):
    m, args, root, calls = job
    m.run(args)
    before = m.inventory(root / "history")
    calls.clear()
    native = m.invoke
    args.force_fit = True
    status = "pending"

    def declare(*argv):
        native(*argv)
        if argv[1] == "infer" and record in {"settings", "alignment"}:
            path = root / "fit/fit.run.json.gz"
            fit = m.read_json(path)
            target = fit["settings"] if record == "settings" else fit["inputs"]["alignment"]
            target["status"] = status
            emit(path, fit)
        elif argv[1] == "reconcile":
            directory = root / "history"
            receipt = directory / "history.completed.json"
            completed = m.read_json(receipt)
            path = directory / "history.reconciliation.json.gz"
            history = m.read_json(path)
            if record == "event":
                emit(directory / "history.events.tsv.gz", f"event\tdonor\trecipient\tstatus\nT2\tA_a\tB_b\t{status}\n")
            elif record == "G":
                history["G"] = {"newick": G, "status": status}
            elif record == "row":
                history["annotations"]["branch_correspondence"]["rows"][0]["status"] = status
            elif record in {"history", "provenance", "receipt"}:
                {"history": history, "provenance": history["provenance"], "receipt": completed}[record]["status"] = status
            emit(path, history)
            completed["files"] = {name: m.digest(directory / name) for name in completed["files"]}
            emit(receipt, completed)

    monkeypatch.setattr(m, "invoke", declare)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "complete.json").exists() and all(command[1] != "support" for command in calls)
    assert m.inventory(root / "history") == before
    status = "available" if record == "G" else "ok"
    m.run(args)
    assert (root / "complete.json").is_file() and calls[-1][1] == "support"


@pytest.mark.parametrize("job", ["query2family"], indirect=True)
@pytest.mark.parametrize("cached", [False, True])
@pytest.mark.parametrize("timing", ["swap", "during"])
def test_reconciliation_candidates_handoff(job, core_dispatch, tmp_path, cached, timing):
    _, args, root, calls = job
    args.datatype, args.model, args.rooting = "aa", "LG+R4", "all"
    query = tmp_path / "query.fa"
    query.write_text(">A_a_x\nACG\n>B_b_x\nACA\n")
    receipt = tmp_path / "output/query2family/artifact_provenance/OG1.orthogroup_extraction.json"
    if cached:
        core_dispatch("first", "stop", 10, translated="subset_candidates")
        before = receipt.read_bytes()
        calls.clear()
        query.write_text(query.read_text() + "\n")
    core_dispatch("first", "rebuild", 11, status=1, translated="subset_candidates_" + timing)
    assert not calls and (receipt.read_bytes() == before if cached else not receipt.exists())
    assert (tmp_path / "iqtree.calls").read_text() == "search\n"
    assert (tmp_path / "root.calls").read_text() == "root\n"
    core_dispatch("first", "rebuild", 11, translated="subset_candidates")
    assert (tmp_path / "selected.nwk").read_bytes() == args.gene_tree.read_bytes()
    assert (root / "complete.json").is_file()


@pytest.mark.parametrize("job", ["query2family"], indirect=True)
@pytest.mark.parametrize("cached", [False, True])
@pytest.mark.parametrize("change", ["query", "blast", "appear", "disappear", "stable"])
def test_extraction_seed_transaction(job, core_dispatch, tmp_path, change, cached):
    _, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    query, blast = tmp_path / "query.fa", tmp_path / "blast.tsv"
    query.write_text(">external\nACG\n" if change in {"blast", "stable"} else ">A_a_x\nACG\n")
    (tmp_path / "next.fa").write_text(">B_b_x\nACA\n")
    hits = "qacc\tsacc\tevalue\nexternal\tB_b_x\t1e-8\nexternal\tA_a_x\t1e-12\n"
    if change != "appear":
        blast.write_text(hits)
    (tmp_path / "next.tsv").write_text(hits.replace("1e-8", "1e-20"))
    receipt = tmp_path / "output/query2family/artifact_provenance/OG1.orthogroup_extraction.json"
    if cached:
        core_dispatch("first", "rebuild", 10, translated="subset")
        previous = receipt.read_bytes()
        (tmp_path / "producer.args").unlink()
        calls.clear()
    timing = "cache" if cached else "seed"
    core_dispatch("first", "rebuild", 10, status=75 if change == "stable" else 1, translated=f"subset_{timing}_{change}")
    assert (tmp_path / "seeds").read_text() == "A_a_x\n"
    if change != "stable":
        assert receipt.read_bytes() == previous if cached else not receipt.exists()
        assert not calls and not (tmp_path / "producer.args").exists()
        core_dispatch("first", "rebuild", 10, translated="subset")
        assert (tmp_path / "seeds").read_text().splitlines()[-1] == ("B_b_x" if change in {"query", "blast"} else "A_a_x")
    assert receipt.exists() and (root / "complete.json").exists()
    assert [call[1] for call in calls] == ([] if cached and change == "stable" else ["infer", "reconcile", "support"])


@pytest.mark.parametrize("job", ["query2family"], indirect=True)
@pytest.mark.parametrize("change", ["query", "blast", "appear"])
def test_seed_inputs_after_cached_extraction(job, core_dispatch, tmp_path, change):
    m, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    query = tmp_path / "query.fa"
    query.write_text(">A_a_x\nACG\n")
    (tmp_path / "next.fa").write_text(">B_b_x\nACA\n")
    blast = tmp_path / "blast.tsv"
    if change != "appear":
        blast.write_text("qacc\tsacc\tevalue\nexternal\tA_a_x\t1e-12\n")
    (tmp_path / "next.tsv").write_text("qacc\tsacc\tevalue\nexternal\tB_b_x\t1e-12\n")
    core_dispatch("first", "rebuild", 10, translated="subset")
    marker = root / "complete.json"
    before = marker.read_bytes()
    calls.clear()
    target = query if change == "query" else blast
    saved = target.read_bytes() if target.exists() else None
    with pytest.raises(ValueError, match="seed selection|BLAST"):
        core_dispatch("first", "stop", 11, translated=f"subset_{'query' if change == 'query' else 'blast'}_handoff")
    assert not calls and marker.read_bytes() == before
    with pytest.raises(ValueError, match="Live input|BLAST"):
        m.verify_results(root / "fit/observed.nwk", expected=m.digest(marker))
    if saved is None:
        target.unlink()
    else:
        target.write_bytes(saved)
    core_dispatch("first", "stop", 11, translated="subset")
    assert [command[1] for command in calls] == ["support"]
    assert (tmp_path / "extraction.calls").read_text() == "subset\n"


@pytest.mark.parametrize("compressed", [0, 1])
def test_verify_previously_certified_support_draws(job, compressed):
    m, args, root, _ = job
    args.gzip = compressed
    m.run(args)
    observed = root / "fit" / ("observed.nwk" if compressed else "fit.gene_tree.nwk")
    receipt = root / "support.gg.json"
    marker = root / "complete.json"
    # The previous writer could record a perfectly matching inventory for
    # a native file that actually reports a different number of draws.
    record = m.read_json(receipt)
    record["inputs"]["draws"] += 1
    m.write_json(receipt, record)
    m.write_json(marker, {**m.read_json(marker), "support": m.digest(receipt)})
    with pytest.raises(ValueError, match="support"):
        m.verify_results(observed, expected=m.digest(marker), draws=args.support_draws + 1, seed=args.support_seed)
    m.run(args)
    m.verify_results(observed, draws=args.support_draws, seed=args.support_seed)


@pytest.mark.parametrize("compressed", [0, 1])
@pytest.mark.parametrize("cached", [False, True])
def test_support_changed_during_validation(job, monkeypatch, compressed, cached):
    m, args, root, calls = job
    args.gzip = compressed
    m.run(args)
    path = root / "support" / ("calls.support.json.gz" if compressed else "calls.support.json")
    older = path.read_bytes()
    args.support_draws += 1
    if cached:
        m.run(args)
    receipt = root / "support.gg.json"
    previous = receipt.read_bytes()
    validate = m.check_support

    def replace_after_sampling(*argv):
        validate(*argv)
        path.write_bytes(older)

    with monkeypatch.context() as patch:
        patch.setattr(m, "check_support", replace_after_sampling)
        with pytest.raises(ValueError, match="changed"):
            m.run(args)
    assert not (root / "complete.json").exists()
    assert receipt.read_bytes() == previous
    if not cached:
        assert path.read_bytes() == older
    m.run(args)
    assert m.read_json(path, support=True)["outputs"]["support_sampling"]["histories_drawn"] == args.support_draws
    assert [command[1] for command in calls] == ["infer", "reconcile", "support", "support", "support"]


@pytest.mark.parametrize("name", ["species_map.tsv", "source.fa"])
def test_staged_source_during_fit(job, core_dispatch, tmp_path, monkeypatch, name):
    m, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    original = m.invoke
    path = root / "fit" / name
    source = tmp_path / "labels.tsv" if name.endswith("tsv") else args.alignment
    saved = source.read_bytes()

    def corrupt(*argv):
        original(*argv)
        if argv[1] == "infer":
            path.write_bytes(saved.replace(b"x\tA_a", b"x\tB_b").replace(b"ACG", b"ATG"))

    monkeypatch.setattr(m, "invoke", corrupt)
    manifest = tmp_path / "output/orthogroup/artifact_provenance/OG1.aioi.json"
    with pytest.raises(ValueError, match=name):
        core_dispatch("first", "stop", 10, translated="unchanged")
    assert source.read_bytes() == saved and not manifest.exists()
    assert not (root / "fit.gg.json").exists() and not (root / "complete.json").exists()
    assert [command[1] for command in calls] == ["infer"]
    monkeypatch.setattr(m, "invoke", original)
    core_dispatch("first", "stop", 10, translated="unchanged")
    assert path.read_bytes() == saved and manifest.exists() and (root / "complete.json").exists()


@pytest.mark.parametrize("name", ["source.fa.gz", "species_map.tsv.gz"])
def test_cached_staged_source_cannot_contradict_inputs(job, tmp_path, name):
    m, args, root, calls = job
    args.source_alignment = tmp_path / "cds.fa.gz"
    args.species_map_tsv = str(tmp_path / "species.tsv.gz")
    emit(args.source_alignment, args.alignment.read_text())
    emit(Path(args.species_map_tsv), "gene\tspecies\nA_a_x\tA_a\nB_b_x\tB_b\nC_c_x\tC_c\n")
    m.run(args)
    calls.clear()
    args.support_seed += 1
    path = root / "fit" / name
    saved = path.read_bytes()
    emit(path, "changed after staging\n")
    # Simulate a previous producer that had inventoried the replacement.
    receipt = root / "fit.gg.json"
    fit = m.read_json(receipt)
    fit["files"][name] = m.digest(path)
    m.write_json(receipt, fit)
    (root / "complete.json").unlink()
    with pytest.raises(ValueError, match=name):
        m.run(args)
    assert not calls and not (root / "complete.json").exists()
    path.write_bytes(saved)
    m.run(args)
    assert (root / "complete.json").exists() and path.read_bytes() == saved


@pytest.mark.parametrize("job", ["query2family"], indirect=True)
@pytest.mark.parametrize("timing", ["convert", "blast", "iq", "hits", "translated", "stable"])
def test_query_producer_chain(job, core_dispatch, tmp_path, timing):
    _, args, root, calls = job
    args.datatype, args.model = "aa", "LG+R4"
    Path("index.json").write_text('{"sources":[]}')
    Path("query.fa").write_text(">external\nMKT\n")
    Path("next.fa").write_text(">external\nMKK\n")
    receipts = tmp_path / "output/query2family/artifact_provenance"
    if timing != "stable":
        core_dispatch("first", "rebuild", 10, status=1, translated=f"subset_producer_{timing}")
        assert not calls and not (tmp_path / "producer.args").exists()
        assert not (receipts / "OG1.orthogroup_extraction.json").exists()
        if timing in ("convert", "blast"):
            assert not (receipts / f"OG1.query_{'fasta' if timing == 'convert' else 'blast'}.json").exists()
        assert not (root / "complete.json").exists()
    core_dispatch("first", "rebuild", 10, translated="subset_producer")
    expected = "B_b_x" if timing in ("convert", "iq") else "A_a_x"
    assert Path("seeds").read_text().splitlines()[-1] == expected
    assert Path("query.calls").read_text().splitlines() == {
        "stable": ["convert", "blast"], "convert": ["convert", "convert", "blast"],
        "hits": ["convert", "blast", "blast"],
        "translated": ["convert", "blast", "convert"],
    }.get(timing, ["convert", "blast", "convert", "blast"])
    assert [call[1] for call in calls] == ["infer", "reconcile", "support"]
    assert (root / "complete.json").exists()


def test_support_receipt_swapped_during_final_verification(job, monkeypatch):
    m, args, root, _ = job
    args.gzip = 1
    m.run(args)
    observed = root / "fit/observed.nwk"
    receipt = root / "support.gg.json"
    calls = root / "support/calls.support.json.gz"
    old = receipt.read_bytes(), calls.read_bytes()
    args.support_seed += 1
    m.run(args)
    marker = root / "complete.json"
    generation = m.digest(marker)
    snapshot = m.receipt_snapshot

    def replace(path, *args):
        record = snapshot(path, *args)
        if path == receipt:
            receipt.write_bytes(old[0])
            calls.write_bytes(old[1])
        return record

    monkeypatch.setattr(m, "receipt_snapshot", replace)
    with pytest.raises(ValueError, match="seed|support|receipt"):
        m.verify_results(observed, expected=generation, draws=args.support_draws, seed=args.support_seed)
    assert m.digest(marker) == generation
