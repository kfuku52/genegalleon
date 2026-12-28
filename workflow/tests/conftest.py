import hashlib
import json
import os
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

INTEGRATION_DOWNLOAD_FILES = {
    "test_csubst_3di_runtime.py",
    "test_format_species_inputs_download.py",
    "test_format_species_inputs_download_runtime.py",
    "test_format_species_inputs_provider_pages.py",
    "test_generate_species_trait.py",
}
INTEGRATION_WORKFLOW_FILES = {
    "test_task_tmp_integration.py",
    "test_busco_hmmsearch_wrapper.py",
    "test_genome_evolution_protein_mode.py",
    "test_gg_input_generation_end_to_end.py",
    "test_hgt_end_to_end.py",
}
VALIDATION_MANIFEST = json.loads(Path(__file__).with_name("validation_manifest.json").read_text())
RUNTIME_FILES = set(VALIDATION_MANIFEST["runtime_python_files"])
RUNTIME_EXTRA_TARGETS = VALIDATION_MANIFEST["runtime_extra_python"]
RUNTIME_EXTRA_FILES = {Path(target.partition("::")[0]).name for target in RUNTIME_EXTRA_TARGETS}
SMOKE_NODE_IDS = {
    "workflow/tests/test_busco_hmmsearch_wrapper.py::test_busco_output_exists_uses_canonical_path_without_directory_rescan",
    "workflow/tests/test_busco_hmmsearch_wrapper.py::test_hmmsearch_wrapper_creates_modified_fas_symlink_when_missing",
    "workflow/tests/test_busco_hmmsearch_wrapper.py::test_gg_run_busco_with_metaeuk_modified_fas_compat_wraps_busco_env",
    "workflow/tests/test_busco_hmmsearch_wrapper.py::test_gg_busco_stderr_matches_known_metaeuk_modified_fas_bug",
    "workflow/tests/test_gg_input_generation_end_to_end.py::test_gg_input_generation_single_mode_end_to_end",
    "workflow/tests/test_input_generation_refinement_finisher.py::test_finisher_wires_review_and_bounds_busco_resources",
    "workflow/tests/test_input_generation_refinement_finisher.py::test_finisher_reuses_swissprot_annotation_and_forwards_verified_audit",
    "workflow/tests/test_input_generation_refinement_finisher.py::test_finisher_runs_omark_after_qc_and_propagates_failure",
}
SMOKE_FILES = {node_id.split("::", 1)[0].rsplit("/", 1)[-1] for node_id in SMOKE_NODE_IDS}


def _test_lane(filename: str) -> str:
    if filename in RUNTIME_FILES:
        return "runtime"
    if filename in INTEGRATION_DOWNLOAD_FILES:
        return "integration-download"
    if filename in INTEGRATION_WORKFLOW_FILES:
        return "integration-workflow"
    stem = Path(filename).stem
    if "_static" in stem or stem.startswith("test_static") or filename == "test_ci_static.py":
        return "static"
    return "fast"


def pytest_addoption(parser):
    parser.addoption("--gg-shard", metavar="INDEX/COUNT",
                     help="Run one deterministic, non-overlapping partition of the selected tests (1-based).")
    parser.addoption("--gg-strict-runtime", action="store_true",
                     help="Enable required integrations and fail on undeclared runtime skips")
    parser.addoption(
        "--gg-suite",
        action="store",
        choices=(
            "fast",
            "integration-download",
            "integration-workflow",
            "runtime",
            "runtime-extra",
            "runtime-filtered",
            "smoke",
            "static",
        ),
        help="Collect one non-overlapping GeneGalleon test suite.",
    )


class RuntimeSkipGuard:
    def __init__(self, config):
        self.config = config
        self.unexpected = set()

    def pytest_runtest_logreport(self, report):
        if report.failed and not hasattr(self.config, "workerinput"):
            terminal = self.config.pluginmanager.get_plugin("terminalreporter")
            if terminal is not None:
                terminal.write_line(f"\n[validation] test failed ({report.when}) {report.nodeid}")
                terminal.flush()
        if report.skipped:
            allowed_reason = VALIDATION_MANIFEST["allowed_skips"].get(report.nodeid)
            if not allowed_reason or allowed_reason not in str(report.longrepr):
                self.unexpected.add(report.nodeid)

    def pytest_collectreport(self, report):
        if report.skipped:
            self.unexpected.add(report.nodeid)

    def pytest_sessionfinish(self, session):
        if self.unexpected and not hasattr(self.config, "workerinput"):
            terminal = self.config.pluginmanager.get_plugin("terminalreporter")
            if terminal:
                terminal.write_sep("!", "Required runtime checks were skipped: " + ", ".join(sorted(self.unexpected)))
            session.exitstatus = 1


def pytest_configure(config):
    shard = config.getoption("--gg-shard")
    config.gg_shard = None
    if shard is not None:
        try:
            index, count = map(int, shard.split("/"))
            if not 1 <= index <= count:
                raise ValueError
        except ValueError as error:
            raise pytest.UsageError("--gg-shard must be INDEX/COUNT with 1 <= INDEX <= COUNT") from error
        config.gg_shard = (index - 1, count)
    if config.getoption("--gg-strict-runtime") or config.getoption("--gg-suite") in {
        "runtime", "runtime-extra", "runtime-filtered"
    }:
        os.environ.update(VALIDATION_MANIFEST["environment"])
        # Docker validation runs as the host UID, whose default HOME may not be
        # writable. Share model downloads across workers and repeated checks.
        cache_root = REPO_ROOT / "workspace/downloads/validation"
        os.environ.setdefault("CSUBST_CACHE_DIR", str(cache_root / "csubst"))
        os.environ.setdefault("HF_HOME", str(cache_root / "huggingface"))
        config.pluginmanager.register(RuntimeSkipGuard(config), "gg-runtime-skip-guard")


def pytest_ignore_collect(collection_path: Path, config):
    suite = config.getoption("--gg-suite")
    filename = collection_path.name
    if suite is None or not filename.startswith("test_") or collection_path.suffix != ".py":
        return None
    if suite == "smoke":
        excluded = filename not in SMOKE_FILES
    elif suite == "runtime-extra":
        excluded = filename not in RUNTIME_EXTRA_FILES
    elif suite == "runtime-filtered":
        excluded = filename not in RUNTIME_FILES and filename not in RUNTIME_EXTRA_FILES
    else:
        excluded = _test_lane(filename) != suite
    # False would stop this first-result hook before pytest applies --ignore.
    return True if excluded else None


def _is_runtime_extra(item):
    path = os.path.relpath(item.path, REPO_ROOT)
    name = item.nodeid.partition("::")[2].split("[", 1)[0]
    node = f"{path}::{name}"
    return any(node == target or node.startswith(target + "::") for target in RUNTIME_EXTRA_TARGETS)


def pytest_collection_modifyitems(config, items):
    suite = config.getoption("--gg-suite")
    selected = []
    deselected = []
    for item in items:
        lane = _test_lane(item.path.name)
        # Explicit files and node IDs can bypass pytest_ignore_collect.
        if suite == "runtime-extra":
            included = _is_runtime_extra(item)
        elif suite == "runtime-filtered":
            included = lane == "runtime" or _is_runtime_extra(item)
        else:
            included = suite in {None, "smoke", lane}
        if not included:
            deselected.append(item)
            continue
        if lane.startswith("integration-"):
            item.add_marker(pytest.mark.integration)
            item.add_marker(pytest.mark.slow)
        else:
            item.add_marker(getattr(pytest.mark, lane))
            if lane == "runtime":
                item.add_marker(pytest.mark.slow)
        is_smoke = item.nodeid.split("[", 1)[0] in SMOKE_NODE_IDS
        if is_smoke:
            item.add_marker(pytest.mark.smoke)

        duplicate_smoke = is_smoke and suite in {"fast", "integration-download", "integration-workflow"}
        missing_smoke = suite == "smoke" and not is_smoke
        shard = config.gg_shard
        other_shard = shard is not None and int.from_bytes(
            hashlib.sha256(item.nodeid.encode()).digest()[:8], "big"
        ) % shard[1] != shard[0]
        if duplicate_smoke or missing_smoke or other_shard:
            deselected.append(item)
        else:
            selected.append(item)

    if deselected:
        items[:] = selected
        config.hook.pytest_deselected(items=deselected)


@pytest.fixture(autouse=True)
def isolate_test_runtime(monkeypatch, tmp_path):
    monkeypatch.setenv("GG_TEST_ALLOW_ONLY_LOOPBACK_HTTP", "1")
    monkeypatch.setenv(
        "GG_INPUT_GENERATION_OUTPUT_ROOT",
        str(tmp_path / "input_generation_output"),
    )
