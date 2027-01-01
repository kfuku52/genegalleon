"""Private gene-model work is retired only after the last checked publication."""
import gzip
import json
import os
import subprocess
import sys
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
cleanup = import_module("gene_model_output_cleanup")
rescue = import_module("rescue_gene_models")
locks = import_module("shared_namespace_lock")


def publish(root, stage, names, **key):
    def build(directory):
        for name, source in names.items():
            path = directory / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if source:
                os.link(source, path)
            else:
                path.write_text(name)
    return rescue.stage(root, Path(stage), {"plan": cleanup.digest(root / "plan.json"), **key}, build)


@pytest.fixture
def outputs(tmp_path, monkeypatch):
    roots = {kind: tmp_path / kind for kind in cleanup.KINDS}
    tokens = {}
    for kind, root in roots.items():
        root.mkdir()
        monkeypatch.setenv("GG_PRUNE_" + kind.upper(), str(root))
        tokens[kind] = locks.acquire(root / ".array-phase.lock", exclusive=True, owner_pid=os.getppid())
    a, b = roots.values()
    for kind, root in roots.items():
        cleanup.atomic_json(root / "plan.json", {"request": {"rescue_output": str(a)}})
        cleanup.begin(root, kind)
    first = publish(a, "miniprot_predictions/A", {"genome.unique.gff": None})
    worker = publish(a, "rescued/A", {"genome.unique.gff": first / "genome.unique.gff",
                                      "model_store/items": None, "diagnostics.json": None, "rrna.tsv": None})
    inputs = publish(a, "augmented", {"inputs.tsv": None, "A.gff3.gz": None},
                     rescue_receipts={"A": cleanup.digest(worker / "receipt.json")})
    publish(a, "qc_report", {"before_after.tsv": None}, augmented=cleanup.digest(inputs / "receipt.json"),
            inputs=cleanup.digest(inputs / "inputs.tsv"))
    publish(b, "catalog/A", {"catalog.json": None, "short_cds.tsv": None})
    publish(b, "catalog_index", {"loci.sqlite3": None})
    publish(b, "predictions/A", {"intervals.zip": None})
    publish(b, "effective", {"inputs.tsv": None, "A.fa.gz": None, "summary.json": None})
    return a, b, tokens


def test_linked_checkpoints_and_model_store_retired_without_deleting_other_files(outputs, tmp_path):
    a, b, tokens = outputs
    first = a / "miniprot_predictions/A/genome.unique.gff"
    second = a / "rescued/A/genome.unique.gff"
    assert first.samefile(second)
    another = tmp_path / "external"
    os.link(first, another)
    user = b / "catalog/A/user.txt"
    user.write_text("keep")
    unrelated = b / "catalog/unregistered"
    unrelated.mkdir()
    (unrelated / "catalog.json").write_text("keep")
    keep = {p: cleanup.digest(p) for p in [user, another, unrelated / "catalog.json",
            a / "rescued/A/diagnostics.json", a / "rescued/A/rrna.tsv", a / "augmented/A.gff3.gz",
            a / "qc_report/before_after.tsv", b / "effective/A.fa.gz", b / "catalog/A/short_cds.tsv"]}
    cleanup.finish(tokens, set())
    cleanup.finish(tokens, set())
    for p in [first, second, a / "rescued/A/model_store/items", b / "catalog/A/catalog.json",
              b / "catalog_index/loci.sqlite3", b / "predictions/A/intervals.zip"]:
        assert not p.exists()
    for p, sha in keep.items():
        assert cleanup.digest(p) == sha
    for root in (a, b):
        assert not (root / cleanup.WORK).exists()
        with gzip.open(root / cleanup.PRODUCTS) as stream:
            assert json.load(stream)["stages"]
        with pytest.raises(ValueError, match="retired"):
            publish(root, "catalog/A", {"catalog.json": None})


@pytest.mark.parametrize("problem", ["final", "qc", "plan", "receipt", "file", "link", "parent", "token",
                                     "protected", "traversal", "pid", "hostname", "restored_time", "new_receipt"])
def test_preflight_is_all_or_nothing(outputs, tmp_path, monkeypatch, problem):
    a, b, tokens = outputs
    protected = set()
    candidate = b / "catalog/A/catalog.json"
    if problem in {"final", "qc", "plan", "receipt", "file"}:
        path = {"final": b / "effective/A.fa.gz", "qc": a / "qc_report/before_after.tsv",
                "plan": b / "plan.json", "receipt": a / "rescued/A/receipt.json", "file": candidate}[problem]
        path.write_text("changed")
    elif problem == "restored_time":
        stat = candidate.stat()
        candidate.write_bytes(b"x" * stat.st_size)
        os.utime(candidate, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    elif problem == "new_receipt":
        path = b / "effective/receipt.json"
        receipt = cleanup.read(path)
        del receipt["files"]["A.fa.gz"]
        cleanup.atomic_json(path, receipt)
    elif problem in {"link", "parent"}:
        path = candidate if problem == "link" else candidate.parent
        path.rename(tmp_path / "outside")
        path.symlink_to(tmp_path / "outside")
    elif problem == "protected":
        protected.add(candidate.parent)
    elif problem == "token":
        tokens["refinement"] = "wrong"
    elif problem == "pid":
        monkeypatch.setattr(os, "getppid", lambda: -1)
    elif problem == "hostname":
        monkeypatch.setattr(locks.socket, "gethostname", lambda: "wrong")
    else:
        path = cleanup.record_path(b, "catalog/A")
        obj = cleanup.read(path)
        obj["files"]["../../effective/A.fa.gz"] = cleanup.regular(b / "effective/A.fa.gz")
        cleanup.atomic_json(path, obj)
    with pytest.raises(ValueError):
        cleanup.finish(tokens, protected)
    assert (a / "rescued/A/model_store/items").is_file() and candidate.exists()
    assert not (a / cleanup.PRODUCTS).exists()


def test_no_adoption_of_legacy_or_partial_runs(outputs, monkeypatch):
    a, b, tokens = outputs
    (b / cleanup.WORK / "owner.json").unlink()
    cleanup.finish(tokens, set())
    assert (a / "rescued/A/model_store/items").is_file()
    monkeypatch.delenv("GG_PRUNE_REFINEMENT")
    with pytest.raises(ValueError, match="changed"):
        cleanup.finish(tokens, set())
    assert (a / "rescued/A/model_store/items").is_file()
    monkeypatch.delenv("GG_PRUNE_RESCUE")
    cleanup.finish(tokens, set())
    assert (b / "catalog/A/catalog.json").is_file()


@pytest.mark.parametrize("kind,stage", [("rescue", "augmented"), ("rescue", "effective/A"),
                                        ("refinement", "effective"), ("rescue", "rescued/A"),
                                        ("rescue", "prepared/A/nested"), ("refinement", "catalog")])
def test_protected_roles(kind, stage):
    assert not cleanup.disposable(kind, stage, "sequence/A.fa.gz")


def test_transcriptome_only_needs_sequence_manifest(tmp_path, monkeypatch):
    monkeypatch.delenv("GG_PRUNE_RESCUE", raising=False)
    monkeypatch.setenv("GG_PRUNE_REFINEMENT", str(tmp_path))
    token = locks.acquire(tmp_path / ".array-phase.lock", exclusive=True, owner_pid=os.getppid())
    plan = {"species": ["donor", "A"], "request": {"target_species": ["A"], "transcriptome_sources": {"A": {}}}}
    cleanup.atomic_json(tmp_path / "plan.json", plan)
    cleanup.begin(tmp_path, "refinement")
    publish(tmp_path, "catalog/A", {"loci.jsonl": None})
    publish(tmp_path, "effective", {"summary.json": None, "sequence/inputs.tsv": None})
    cleanup.finish({"refinement": token}, set())
    assert (tmp_path / "effective/sequence/inputs.tsv").is_file()
    assert not (tmp_path / "catalog/A/loci.jsonl").exists()


def test_screened_plan_only_accepts_own_launcher_lock(tmp_path, monkeypatch):
    root = tmp_path / "screened"
    root.mkdir()
    args = SimpleNamespace(rrna_reference=tmp_path / "rrna.fa")
    lock = root / ".array-phase.lock"
    rrna = rescue.rescue_rrna
    monkeypatch.setattr(rrna.rna, "reference", lambda path: {"file": str(path)})
    token = locks.acquire(lock, exclusive=True, owner_pid=os.getpid())
    with pytest.raises(ValueError, match="empty output"):
        rrna.configure(root, args)
    locks.release(lock, token, exclusive=True)
    token = locks.acquire(lock, exclusive=True, owner_pid=os.getppid())
    assert rrna.configure(root, args)["file"] == str(args.rrna_reference)
    (root / "user.txt").touch()
    with pytest.raises(ValueError, match="empty output"):
        rrna.configure(root, args)
    locks.release(lock, token, exclusive=True)


def test_rescue_only_does_not_touch_unregistered_cache(tmp_path, monkeypatch):
    monkeypatch.delenv("GG_PRUNE_REFINEMENT", raising=False)
    monkeypatch.setenv("GG_PRUNE_RESCUE", str(tmp_path))
    token = locks.acquire(tmp_path / ".array-phase.lock", exclusive=True, owner_pid=os.getppid())
    cleanup.atomic_json(tmp_path / "plan.json", {"species": ["A"]})
    cleanup.begin(tmp_path, "rescue")
    worker = publish(tmp_path, "rescued/A", {"intervals.zip": None})
    export = publish(tmp_path, "augmented", {"inputs.tsv": None},
                     rescue_receipts={"A": cleanup.digest(worker / "receipt.json")})
    publish(tmp_path, "qc_report", {"before_after.tsv": None}, augmented=cleanup.digest(export / "receipt.json"),
            inputs=cleanup.digest(export / "inputs.tsv"))
    rescue.stage(tmp_path, Path("prepared/shared"), {}, lambda d: (d / "genes.pep").write_text("x"),
                 shared_cache=True)
    cleanup.finish({"rescue": token}, set())
    assert not (worker / "intervals.zip").exists()
    assert (tmp_path / "prepared/shared/genes.pep").read_text() == "x"


@pytest.mark.parametrize("mode,rescue_on,refine_on,keep,retain,summary,expected", [
    ("single", 1, 1, 0, 0, 0, True),
    ("single", 1, 1, 1, 0, 0, False),
    ("single", 1, 1, 0, 1, 0, False),
    ("rescue_models", 1, 0, 0, 0, 0, False),
    ("array_finalize", 1, 0, 0, 0, 0, False),
    ("rescue_finalize", 1, 0, 0, 0, 0, True),
    ("rescue_finalize", 1, 1, 0, 0, 0, False),
    ("refinement_finalize", 1, 1, 0, 0, 0, True),
    ("refinement_finalize", 0, 1, 0, 0, 0, True),
    ("refinement_finalize", 1, 1, 0, 0, 1, False),
])
def test_last_successful_consumer(mode, rescue_on, refine_on, keep, retain, summary, expected):
    core = (Path(__file__).resolve().parents[1] / "core/gg_input_generation_core.sh").read_text()
    locks = core[core.index("array_lock_paths=()"):core.index("prepare_input_generation_tmp_dirs()")]
    config = core[core.index("unset GG_PRUNE_RESCUE"):core.index('ensure_dir "${input_generation_root}"\nexport GG_PERFORMANCE_DIR')]
    end = core[core.rindex('if [[ -n "${GG_PRUNE_REFINEMENT:-}" ]]'):core.rindex('echo "$(date): Exiting Singularity')]
    script = f"""
set -euo pipefail
{locks}
write_gg_input_generation_summary_on_exit() {{ return {summary}; }}
cleanup_gene_model_outputs() {{ echo cleanup; }}
dry_run=0 download_only=0 input_generation_mode={mode}
gene_model_rescue_dir=/rescue gene_model_refinement_dir=/refinement
gene_model_keep_intermediates={keep} gene_model_rescue_retain_search_inputs={retain}
run_gene_model_rescue={rescue_on} run_gene_model_refinement={refine_on}
{config}
{end}
exit 0
"""
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert result.returncode == summary, result.stderr
    assert result.stdout == ("cleanup\n" if expected else "")
