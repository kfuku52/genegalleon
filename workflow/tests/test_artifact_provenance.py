import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "support" / "artifact_provenance.py"
STORE_SCRIPT = Path(__file__).resolve().parents[1] / "support" / "gene_family_output_store.py"
GG_UTIL = Path(__file__).resolve().parents[1] / "support" / "gg_util.sh"
SUMMARY_PATHS = Path(__file__).resolve().parents[1] / "support" / "summary_analysis_paths.py"


def bash_major_version():
    bash = shutil.which("bash")
    if bash is None:
        return 0
    completed = subprocess.run(
        [bash, "-c", 'printf "%s" "${BASH_VERSINFO[0]}"'],
        text=True,
        capture_output=True,
        check=False,
    )
    return int(completed.stdout or 0)


def run_cli(*args):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        text=True,
        capture_output=True,
        check=False,
    )


def test_new_manifest_publication_is_collected_with_family_outputs(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    import artifact_provenance as provenance
    import gene_family_output_store as storage

    root = tmp_path / "orthogroup"
    family = "OG0000001"
    old_manifest = root / "artifact_provenance" / f"{family}.generax.json"
    old_manifest.parent.mkdir(parents=True)
    old_manifest.write_text('{"historical":true}\n')
    storage.convert_storage_to_zip(root, "orthogroup", [family], storage.orthogroup_id_from_name)
    inventory = storage.family_inventory_path(root, family)
    inventory.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("GG_FAMILY_OUTPUT_INVENTORY", str(inventory))
    statistic = root / "stat_tree" / f"{family}_stat.tree.tsv"
    statistic.parent.mkdir()
    statistic.write_bytes(b"synthetic\t1\n")
    (inventory / "worker.paths").write_bytes(os.fsencode(statistic.relative_to(root)) + b"\0")
    manifest = root / "artifact_provenance" / f"{family}.reconciliation.json"
    payload = {"family_id": family, "step": "reconciliation", "outputs": []}
    provenance.write_manifest_atomic(manifest, payload)
    expected = manifest.read_bytes()
    store = storage.GeneFamilyOutputStore(root)
    store.mark_family_state(family, "complete", "test-run")
    storage.enqueue_family_archive(root, "orthogroup", family, "test-run")
    storage.drain_archive_queue(root, "orthogroup", storage.orthogroup_id_from_name)
    # Finalization must keep its strict refusal of uncollected live overrides.
    storage.finalize_archives(root, "orthogroup", [family])
    assert not manifest.exists()
    store = storage.GeneFamilyOutputStore(root)
    with store.open_binary("artifact_provenance", manifest.name) as handle:
        assert handle.read() == expected
    with store.open_binary("artifact_provenance", old_manifest.name) as handle:
        assert handle.read() == b'{"historical":true}\n'


def test_manifest_inventory_failure_preserves_previous_publication(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    import artifact_provenance as provenance

    manifest = tmp_path / "orthogroup" / "artifact_provenance" / "OG0000001.reconciliation.json"
    manifest.parent.mkdir(parents=True)
    manifest.write_bytes(b'{"previous":true}\n')

    def fail_inventory(*args):
        raise OSError("inventory unavailable")

    monkeypatch.setattr(provenance, "record_family_output_inventory", fail_inventory)
    with pytest.raises(OSError, match="inventory unavailable"):
        provenance.write_manifest_atomic(manifest, {"family_id": "OG0000001"})
    assert manifest.read_bytes() == b'{"previous":true}\n'
    assert not list(manifest.parent.glob(".*.tmp-*"))


@pytest.mark.parametrize("scope", ["disabled", "other-family", "other-root"])
def test_manifest_publication_does_not_write_an_unrelated_inventory(tmp_path, monkeypatch, scope):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    import artifact_provenance as provenance
    import gene_family_output_store as storage

    root = tmp_path / "orthogroup"
    manifest = root / "artifact_provenance" / "OG0000001.reconciliation.json"
    inventory = storage.family_inventory_path(
        root if scope != "other-root" else tmp_path / "other", "OG0000002" if scope == "other-family" else "OG0000001"
    )
    inventory.mkdir(parents=True)
    monkeypatch.delenv("GG_FAMILY_OUTPUT_INVENTORY", raising=False)
    if scope != "disabled":
        monkeypatch.setenv("GG_FAMILY_OUTPUT_INVENTORY", str(inventory))
    provenance.write_manifest_atomic(manifest, {"family_id": "OG0000001"})
    assert json.loads(manifest.read_text()) == {"family_id": "OG0000001"}
    assert not list(inventory.iterdir())


@pytest.mark.parametrize('option,label,collection', [
    ('--input-gene-family-store', 'rooted_tree', 'input'),
    ('--input-logical-directory', 'rooted_tree', 'input'),
    ('--output-logical-directory', 'stat_branch', 'output'),
    ('--optional-output', 'stat_branch', 'output'),
])
def test_cross_kind_duplicate_labels_fail_before_missing_path_reads(tmp_path, option, label, collection):
    manifest = tmp_path / 'manifest.json'
    args = contract_args(tmp_path, manifest, tmp_path / 'missing-input', tmp_path / 'missing-output')
    completed = run_cli('record', *args, option, f'{label}={tmp_path / "another-missing-path"}')
    assert completed.returncode != 0
    assert f'Duplicate {collection} key(s): {label}' in completed.stderr
    assert not manifest.exists()


def test_parameter_duplicates_keep_sorted_normalized_key_diagnostics(tmp_path):
    args = contract_args(tmp_path, tmp_path / 'manifest.json', tmp_path / 'missing-input', tmp_path / 'missing-output')
    completed = run_cli('record', *args, '--parameter', 'z=1', '--parameter', ' a =1',
                        '--parameter', 'z=2', '--parameter', 'a=2')
    assert completed.returncode != 0
    assert 'Duplicate --parameter key(s): a, z' in completed.stderr


def test_server_isolates_malformed_requests_and_continues():
    completed = subprocess.run(
        [sys.executable, str(SCRIPT), "serve"],
        input=b"not-a-command\0\0also-invalid\0\0",
        capture_output=True,
        check=False,
    )

    assert completed.returncode == 0
    assert completed.stdout.splitlines() == [b"2", b"2"]
    assert completed.stderr.count(b"argument parsing") == 2


def test_server_rejects_non_utf8_token_without_exiting_before_next_request():
    completed = subprocess.run(
        [sys.executable, str(SCRIPT), "serve"],
        input=b"needs-run\0\xff\0ignored-token\0\0still-invalid\0\0",
        capture_output=True,
        check=False,
    )

    assert completed.returncode == 0
    assert completed.stdout.splitlines() == [b"2", b"2"]
    assert b"non-UTF-8 request token" in completed.stderr
    assert b"argument parsing" in completed.stderr


def contract_args(
    workspace,
    manifest,
    input_path,
    output_path,
    parameter="mode=a",
    optional_output=None,
):
    logical_root = workspace / "output" / "orthogroup"
    args = [
        "--manifest",
        manifest,
        "--step",
        "summary_statistics",
        "--family-id",
        "OG0001",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--input",
        f"rooted_tree={input_path}",
        "--output",
        f"stat_branch={output_path}",
        "--parameter",
        parameter,
    ]
    if optional_output is not None:
        args.extend(["--optional-output", f"optional={optional_output}"])
    return args


def test_manifest_detects_content_and_parameter_changes_but_ignores_versions(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\tnode_name\n0\tA\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path)

    adopted = run_cli("needs-run", *args)
    assert adopted.returncode == 1, adopted.stderr
    adopted_payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert adopted_payload["diagnostics"]["provenance_state"] == "adopted_legacy_output_without_rebuild"
    changed_after_adoption = contract_args(workspace, manifest, input_path, output_path, parameter="mode=b")
    assert run_cli("needs-run", *changed_after_adoption).returncode == 3
    recorded = run_cli("record", *args, "--diagnostic", "tool_version=1.0")
    assert recorded.returncode == 0, recorded.stderr
    assert run_cli("needs-run", *args).returncode == 1

    payload = json.loads(manifest.read_text(encoding="utf-8"))
    payload["diagnostics"]["tool_version"] = "9.9"
    payload["diagnostics"]["container_version"] = "new"
    manifest.write_text(json.dumps(payload), encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 1

    changed_parameter_args = contract_args(workspace, manifest, input_path, output_path, parameter="mode=b")
    assert run_cli("needs-run", *changed_parameter_args).returncode == 3

    input_path.write_text("((A,B),C);\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 3

    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("changed\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 3


@pytest.mark.parametrize("optional", [False, True])
@pytest.mark.parametrize("policy,status", [("rebuild", 0), ("stop", 3)])
def test_explicit_legacy_policy_does_not_adopt_or_modify_old_outputs(tmp_path, optional, policy, status):
    workspace = tmp_path / "workspace"
    input_path = workspace / "input.txt"
    output_path = workspace / "old.tsv"
    manifest = workspace / "provenance.json"
    workspace.mkdir()
    input_path.write_text("new input")
    output_path.write_text("old results")
    args = contract_args(workspace, manifest, input_path, output_path)
    if optional:
        args[args.index("--output")] = "--optional-output"
    before = output_path.stat()
    result = run_cli("needs-run", *args, "--legacy-policy", policy)
    assert result.returncode == status, result.stderr
    assert not manifest.exists()
    assert output_path.read_text() == "old results"
    assert output_path.stat().st_mtime_ns == before.st_mtime_ns
    output_path.unlink()
    assert run_cli("needs-run", *args, "--legacy-policy", policy).returncode == 0


def test_legacy_rebuild_does_not_force_current_tracked_artifacts(tmp_path):
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    input_path, output_path, manifest = (workspace / name for name in ("input", "output", "manifest.json"))
    input_path.write_text("input")
    output_path.write_text("output")
    args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *args).returncode == 0
    assert run_cli("needs-run", *args, "--legacy-policy", "rebuild").returncode == 1


def test_shell_forwards_and_validates_legacy_policy(tmp_path):
    script = f'''
source "{GG_UTIL}"
gg_artifact_provenance_script_path() {{ printf /unused; }}
gg_artifact_server_request() {{ printf '%s\\n' "$@"; }}
artifact_legacy_policy=rebuild
gg_artifact_needs_run --manifest example
artifact_legacy_policy=invalid
gg_artifact_needs_run --manifest example
'''
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=False)
    assert result.returncode == 2
    assert "--legacy-policy\nrebuild\n" in result.stdout
    assert result.stdout.count("needs-run") == 1
    assert "Invalid artifact_legacy_policy" in result.stderr


def test_legacy_fasta_output_must_match_declared_sequence_type_before_adoption(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "cds_fasta" / "OG0001.fa"
    output_path = logical_root / "mafft" / "OG0001.aln.fa"
    manifest = logical_root / "artifact_provenance" / "OG0001.mafft.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text(">a\nATGAAATTT\n>b\nATGCCCTTT\n", encoding="utf-8")
    output_path.write_text(">a\nMPEPTIDE\n>b\nMPEPTIDQ\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path) + [
        "--output-fasta-type",
        "stat_branch=codon",
    ]

    stopped = run_cli("needs-run", *args)
    assert stopped.returncode == 3
    assert "violates its codon FASTA contract" in stopped.stderr
    assert not manifest.exists()

    rebuilt = run_cli("needs-run", *args, "--stale-policy", "rebuild")
    assert rebuilt.returncode == 0
    assert not manifest.exists()

    output_path.write_text(">a\nATG---TTT\n>b\nATGCCCTTT\n", encoding="utf-8")
    adopted = run_cli("needs-run", *args)
    assert adopted.returncode == 1
    assert manifest.exists()

    output_path.write_text(">a\nMPEPTIDE\n>b\nMPEPTIDQ\n", encoding="utf-8")
    recorded = run_cli("record", *args)
    assert recorded.returncode == 2
    assert "violates its codon FASTA contract" in recorded.stderr


def test_stale_policy_stop_reuse_and_rebuild(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\tnode_name\n0\tA\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *args).returncode == 0
    original_manifest = manifest.read_bytes()
    changed_args = contract_args(workspace, manifest, input_path, output_path, parameter="mode=b")

    stopped = run_cli("needs-run", *changed_args)
    assert stopped.returncode == 3
    assert "No artifact files were modified" in stopped.stderr
    assert manifest.read_bytes() == original_manifest

    reused = run_cli("needs-run", *changed_args, "--stale-policy", "reuse")
    assert reused.returncode == 1
    assert "reuse stale output" in reused.stderr
    assert manifest.read_bytes() == original_manifest

    rebuilt = run_cli("needs-run", *changed_args, "--stale-policy", "rebuild")
    assert rebuilt.returncode == 0
    assert "regenerate without confirmation" in rebuilt.stderr
    assert manifest.read_bytes() == original_manifest


@pytest.mark.skipif(bash_major_version() < 4, reason="gg_util.sh requires Bash 4+")
@pytest.mark.parametrize(
    ("policy", "expected_status", "expected_needs_update", "expected_run"),
    [
        ("stop", 3, 0, 0),
        ("reuse", 0, 0, 0),
        ("rebuild", 0, 1, 1),
    ],
)
def test_shell_stage_policy_can_stop_reuse_or_enable_disabled_stage(
    tmp_path, policy, expected_status, expected_needs_update, expected_run
):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\n0\n", encoding="utf-8")
    original_args = contract_args(workspace, manifest, input_path, output_path, parameter="mode=a")
    assert run_cli("record", *original_args).returncode == 0

    script = f'''
gg_support_dir="{GG_UTIL.parent}"
gg_workspace_dir="{workspace}"
gg_workspace_output_dir="{workspace / 'output'}"
artifact_stale_policy="{policy}"
source "{GG_UTIL}"
run_demo=0
needs_update=0
args=(
  --manifest "{manifest}"
  --step summary_statistics
  --family-id OG0001
  --logical-root "{logical_root}"
  --workspace-root "{workspace}"
  --input "rooted_tree={input_path}"
  --output "stat_branch={output_path}"
  --parameter mode=b
)
if gg_artifact_prepare_stage needs_update run_demo "${{args[@]}}"; then
  stage_status=0
else
  stage_status=$?
fi
printf 'status=%s needs=%s run=%s\n' "${{stage_status}}" "${{needs_update}}" "${{run_demo}}"
'''
    completed = subprocess.run(
        [shutil.which("bash"), "-c", script],
        text=True,
        capture_output=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert (
        f"status={expected_status} needs={expected_needs_update} run={expected_run}"
        in completed.stdout
    )


def test_plot_only_mounts_historical_support_after_runtime_reset(tmp_path):
    producer = tmp_path / "retained"
    (producer / "support").mkdir(parents=True)
    entrypoint = GG_UTIL.parent.parent / "gg_gene_evolution_entrypoint.sh"
    code = entrypoint.read_text()
    first = code.index("if ! gg_entrypoint_prepare_container_runtime 1;")
    last = code.index("gg_entrypoint_activate_container_runtime", first)
    shell = r"""
gg_entrypoint_prepare_container_runtime() { unset GG_CONTAINER_BIND_MOUNTS; }
gg_resolve_physical_path() { printf '%s\n' "$1"; }
gg_add_container_bind_mount() { GG_CONTAINER_BIND_MOUNTS=$1; }
gg_export_var_to_container_env_if_set() { printf '%s\n' "${!1}"; }
gene_evolution_plot_only=$2
gene_evolution_plot_frozen_summary=1
gene_evolution_plot_producer_support=$1
GG_CONTAINER_BIND_MOUNTS=stale
""" + code[first:last] + '\nprintf "%s\\n" "$GG_CONTAINER_BIND_MOUNTS"\n'
    valid = subprocess.run(["bash", "-c", shell, "_", str(producer / "support"), "1"],
                           text=True, capture_output=True, check=True)
    assert valid.stdout.splitlines() == ["/gg_historical_producer/support", f"{producer}:/gg_historical_producer:ro"]
    invalid = subprocess.run(["bash", "-c", shell, "_", str(producer / "support"), "0"],
                             text=True, capture_output=True, check=False)
    assert invalid.returncode == 3
    assert not invalid.stdout


@pytest.mark.skipif(bash_major_version() < 4, reason="gg_util.sh requires Bash 4+")
def test_plot_only_skips_frozen_stages_but_audits_summary_and_plot(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    source = logical_root / "rooted_tree" / "OG0001_root.nwk"
    summary = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    plot = logical_root / "tree_plot" / "OG0001_tree_plot.pdf"
    frozen_manifest = logical_root / "artifact_provenance" / "OG0001.tree_root.json"
    summary_manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    plot_manifest = logical_root / "artifact_provenance" / "OG0001.tree_plot.json"
    source.parent.mkdir(parents=True)
    summary.parent.mkdir(parents=True)
    source.write_text("(A,B);\n", encoding="utf-8")
    summary.write_text("branch_id\n0\n", encoding="utf-8")
    frozen_args = contract_args(workspace, frozen_manifest, source, summary)
    summary_args = contract_args(workspace, summary_manifest, source, summary)
    assert run_cli("record", *frozen_args).returncode == 0
    assert run_cli("record", *summary_args).returncode == 0

    def stage_script(summary_parameter):
        return f'''
gg_support_dir="{GG_UTIL.parent}"
gg_workspace_dir="{workspace}"
gg_workspace_output_dir="{workspace / 'output'}"
artifact_stale_policy=stop
source "{GG_UTIL}"
gg_skip_disabled_artifact_checks=1
run_tree_root=0
gg_artifact_prepare_stage root_needs_update run_tree_root \
  --manifest "{frozen_manifest}" --step tree_root --family-id OG0001 \
  --logical-root "{logical_root}" --workspace-root "{workspace}" \
  --input "rooted_tree={source}" --output "stat_branch={summary}" --parameter mode=changed
printf 'root=%s\\n' "$root_needs_update"
gg_skip_disabled_artifact_checks=0
run_summary=0
if gg_artifact_prepare_stage summary_needs_update run_summary \
  --manifest "{summary_manifest}" --step summary_statistics --family-id OG0001 \
  --logical-root "{logical_root}" --workspace-root "{workspace}" \
  --input "rooted_tree={source}" --output "stat_branch={summary}" --parameter mode={summary_parameter}; then
  summary_status=0
else
  summary_status=$?
fi
printf 'summary_status=%s summary_needs=%s\\n' "$summary_status" "$summary_needs_update"
if [[ $summary_status -eq 0 ]]; then
  run_tree_plot=1
  gg_artifact_prepare_stage plot_needs_update run_tree_plot \
    --manifest "{plot_manifest}" --step tree_plot --family-id OG0001 \
    --logical-root "{logical_root}" --workspace-root "{workspace}" \
    --input "stat_branch={summary}" --output "tree_plot={plot}"
  printf 'plot=%s\\n' "$plot_needs_update"
fi
'''

    valid = subprocess.run([shutil.which("bash"), "-c", stage_script("a")], text=True, capture_output=True)
    assert valid.returncode == 0, valid.stderr
    assert "root=0" in valid.stdout
    assert "summary_status=0 summary_needs=0" in valid.stdout
    assert "plot=1" in valid.stdout
    stale = subprocess.run([shutil.which("bash"), "-c", stage_script("changed")], text=True, capture_output=True)
    assert stale.returncode == 0, stale.stderr
    assert "root=0" in stale.stdout
    assert "summary_status=3" in stale.stdout
    assert "plot=" not in stale.stdout
    assert not plot.exists()


def test_plot_only_recovers_recorded_analysis_paths_without_escaping_root(tmp_path):
    root = tmp_path / "orthogroup"
    mafft = root / "mafft" / "OG0001.fa.gz"
    clipkit = root / "clipkit" / "OG0001.fa.gz"
    for path in (mafft, clipkit):
        path.parent.mkdir(parents=True)
        path.write_bytes(b"alignment")
    manifest = root / "artifact_provenance" / "OG0001.summary_statistics.json"
    manifest.parent.mkdir()
    payload = {
        "step": "summary_statistics",
        "inputs": [
            {"label": "input_2", "artifact_type": "file", "scope": "logical", "path": "mafft/OG0001.fa.gz"},
            {"label": "input_3", "artifact_type": "file", "scope": "logical", "path": "clipkit/OG0001.fa.gz"},
        ],
    }

    def recover():
        manifest.write_text(json.dumps(payload), encoding="utf-8")
        return subprocess.run(
            [sys.executable, str(SUMMARY_PATHS), "--manifest", str(manifest), "--logical-root", str(root)],
            text=True, capture_output=True, check=False,
        )

    valid = recover()
    assert valid.returncode == 0, valid.stderr
    assert f"untrimmed_aln\t{mafft}\n" in valid.stdout
    assert f"trimmed_aln\t{clipkit}\n" in valid.stdout
    payload["inputs"][1]["path"] = "../outside.fa.gz"
    unsafe = recover()
    assert unsafe.returncode == 1
    assert "unsafe recorded analysis path" in unsafe.stderr

def test_gene_family_store_input_is_content_based_and_storage_layout_independent(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    stat_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    database = workspace / "output" / "gene_summary" / "orthogroup.db"
    manifest = workspace / "output" / "gene_summary" / "database.json"
    stat_path.parent.mkdir(parents=True)
    database.parent.mkdir(parents=True)
    stat_path.write_text("branch_id\n1\n", encoding="utf-8")
    database.write_text("database\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "gene_family_database",
        "--family-id",
        "orthogroup",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input-gene-family-store",
        f"gene_family_outputs={logical_root}",
        "--output",
        f"database={database}",
    ]
    assert run_cli("record", *args).returncode == 0
    assert run_cli("needs-run", *args).returncode == 1

    # Store bookkeeping and family provenance are not logical analysis inputs.
    (logical_root / ".gg_store").mkdir()
    (logical_root / ".gg_store" / "archive.lock").write_text("lock\n", encoding="utf-8")
    family_manifest = logical_root / "artifact_provenance" / "OG0001.test.json"
    family_manifest.parent.mkdir()
    family_manifest.write_text("{}\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 1

    genecount = workspace / "output" / "orthofinder" / "Orthogroups.GeneCount.selected.tsv"
    genecount.parent.mkdir(parents=True)
    genecount.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n", encoding="utf-8")
    archived = subprocess.run(
        [
            sys.executable,
            str(STORE_SCRIPT),
            "archive-family",
            "--root",
            str(logical_root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--family-id",
            "OG0001",
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert archived.returncode == 0, archived.stderr
    assert not stat_path.exists()
    assert run_cli("needs-run", *args).returncode == 1


def test_gene_family_store_input_detects_same_size_same_mtime_content_change(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    stat_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    database = workspace / "output" / "gene_summary" / "orthogroup.db"
    manifest = workspace / "output" / "gene_summary" / "database.json"
    stat_path.parent.mkdir(parents=True)
    database.parent.mkdir(parents=True)
    stat_path.write_text("AAAA\n", encoding="utf-8")
    original_stat = stat_path.stat()
    database.write_text("database\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "gene_family_database",
        "--family-id",
        "orthogroup",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input-gene-family-store",
        f"gene_family_outputs={logical_root}",
        "--output",
        f"database={database}",
    ]
    assert run_cli("record", *args).returncode == 0
    stat_path.write_text("BBBB\n", encoding="utf-8")
    os.utime(stat_path, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    assert stat_path.stat().st_size == original_stat.st_size
    assert stat_path.stat().st_mtime_ns == original_stat.st_mtime_ns
    assert run_cli("needs-run", *args).returncode == 3


def test_gene_family_subdir_input_ignores_other_subdirs_and_raw_zip_layout(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    rooted_tree = logical_root / "rooted_tree" / "OG0001_root.nwk"
    stat_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    output_path = workspace / "output" / "genome_evolution" / "grampa.tsv"
    manifest = workspace / "output" / "artifact_provenance" / "grampa.json"
    rooted_tree.parent.mkdir(parents=True)
    stat_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    rooted_tree.write_text("(A,B);\n", encoding="utf-8")
    stat_path.write_text("branch_id\n1\n", encoding="utf-8")
    output_path.write_text("model\nH0\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "orthogroup_grampa",
        "--family-id",
        "selected_orthogroups",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input-gene-family-subdir",
        f"rooted_trees={logical_root}::rooted_tree",
        "--output",
        f"summary={output_path}",
    ]
    assert run_cli("record", *args).returncode == 0

    stat_path.write_text("branch_id\n2\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 1

    genecount = workspace / "output" / "orthofinder" / "Orthogroups.GeneCount.selected.tsv"
    genecount.parent.mkdir(parents=True)
    genecount.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n", encoding="utf-8")
    archived = subprocess.run(
        [
            sys.executable,
            str(STORE_SCRIPT),
            "archive-family",
            "--root",
            str(logical_root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--family-id",
            "OG0001",
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert archived.returncode == 0, archived.stderr
    assert not rooted_tree.exists()
    assert run_cli("needs-run", *args).returncode == 1


def test_gene_family_artifact_input_is_precise_and_raw_zip_layout_independent(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    selected = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    unrelated = logical_root / "stat_branch" / "OG0002_stat.branch.tsv"
    output_path = workspace / "output" / "hgt" / "tree_plot" / "OG0001.pdf"
    manifest = workspace / "output" / "hgt" / "artifact_provenance" / "OG0001.json"
    selected.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    selected.write_text("branch_id\n1\n", encoding="utf-8")
    unrelated.write_text("branch_id\n2\n", encoding="utf-8")
    output_path.write_text("pdf\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "hgt_tree_plot",
        "--family-id",
        "OG0001",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input-gene-family-artifact",
        f"stat_branch={logical_root}::stat_branch::{selected.name}",
        "--output",
        f"plot={output_path}",
    ]
    assert run_cli("record", *args).returncode == 0

    unrelated.write_text("branch_id\n3\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 1

    genecount = workspace / "output" / "orthofinder" / "Orthogroups.GeneCount.selected.tsv"
    genecount.parent.mkdir(parents=True)
    genecount.write_text(
        "Orthogroup\tsp1\tTotal\nOG0001\t1\t1\nOG0002\t1\t1\n",
        encoding="utf-8",
    )
    archived = subprocess.run(
        [
            sys.executable,
            str(STORE_SCRIPT),
            "archive-family",
            "--root",
            str(logical_root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--family-id",
            "OG0001",
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert archived.returncode == 0, archived.stderr
    assert not selected.exists()
    assert run_cli("needs-run", *args).returncode == 1

    materialized = subprocess.run(
        [
            sys.executable,
            str(STORE_SCRIPT),
            "materialize-family",
            "--root",
            str(logical_root),
            "--mode",
            "orthogroup",
            "--family-id",
            "OG0001",
            "--destination-root",
            str(workspace / "materialized"),
            "--subdirs",
            "stat_branch",
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert materialized.returncode == 0, materialized.stderr
    selected_copy = workspace / "materialized" / "stat_branch" / selected.name
    selected_copy.write_text("branch_id\n9\n", encoding="utf-8")
    # Changing a temporary materialization cannot affect the logical input.
    assert run_cli("needs-run", *args).returncode == 1


def test_logical_directory_input_is_raw_zip_layout_independent(tmp_path):
    workspace = tmp_path / "workspace"
    managed = workspace / "output" / "species_tree" / "single_copy_alignment"
    member = managed / "OG0001.fa"
    output_path = workspace / "output" / "species_tree" / "concat.fa"
    manifest = workspace / "output" / "artifact_provenance" / "concat.json"
    managed.mkdir(parents=True)
    member.write_text(">A\nAA\n", encoding="utf-8")
    output_path.write_text(">A\nAA\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "concat",
        "--family-id",
        "all_buscos",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input-logical-directory",
        f"alignments={managed}",
        "--output",
        f"concat={output_path}",
    ]
    assert run_cli("record", *args).returncode == 0
    archive_path = managed.with_name(f"{managed.name}.zip")
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.write(member, f"{managed.name}/{member.name}")
    member.unlink()
    managed.rmdir()
    assert run_cli("needs-run", *args).returncode == 1

    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr(f"{managed.name}/{member.name}", ">A\nBB\n")
    assert run_cli("needs-run", *args).returncode == 3


def test_optional_output_records_present_and_absent_states(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "iqtree_anc" / "OG0001.zip"
    output_path = logical_root / "csubst_b" / "OG0001.tsv"
    optional_path = logical_root / "csubst_cb_2" / "OG0001.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.csubst.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("input\n", encoding="utf-8")
    output_path.write_text("branch\n", encoding="utf-8")
    args = contract_args(
        workspace,
        manifest,
        input_path,
        output_path,
        optional_output=optional_path,
    )

    assert run_cli("record", *args).returncode == 0
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["optional_outputs"][0]["state"] == "absent"
    assert run_cli("needs-run", *args).returncode == 1

    optional_path.parent.mkdir(parents=True)
    optional_path.write_text("combination\n", encoding="utf-8")
    assert run_cli("needs-run", *args).returncode == 3
    assert run_cli("needs-run", *args, "--stale-policy", "reuse").returncode == 1
    assert run_cli("needs-run", *args, "--stale-policy", "rebuild").returncode == 0


def test_optional_only_absence_is_a_completed_recorded_result(tmp_path):
    workspace = tmp_path / "workspace"
    input_path = workspace / "input.tsv"
    optional_path = workspace / "significant.tsv"
    manifest = workspace / "artifact_provenance" / "optional.json"
    workspace.mkdir()
    input_path.write_text("value\n0\n", encoding="utf-8")
    args = [
        "--manifest",
        manifest,
        "--step",
        "significance_filter",
        "--family-id",
        "all",
        "--logical-root",
        workspace / "output" / ".gg_global_artifacts",
        "--workspace-root",
        workspace,
        "--input",
        f"table={input_path}",
        "--optional-output",
        f"significant={optional_path}",
    ]
    assert run_cli("needs-run", *args).returncode == 0
    assert run_cli("record", *args).returncode == 0
    assert run_cli("needs-run", *args).returncode == 1
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["optional_outputs"] == [
        {
            "label": "significant",
            "path": "significant.tsv",
            "scope": "workspace",
            "state": "absent",
        }
    ]


def test_existing_manifest_adopts_new_optional_output_contract_once(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "iqtree_anc" / "OG0001.zip"
    output_path = logical_root / "csubst_b" / "OG0001.tsv"
    optional_path = logical_root / "csubst_cb_2" / "OG0001.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.csubst.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    optional_path.parent.mkdir(parents=True)
    input_path.write_text("input\n", encoding="utf-8")
    output_path.write_text("branch\n", encoding="utf-8")
    optional_path.write_text("combination\n", encoding="utf-8")
    legacy_args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *legacy_args).returncode == 0
    legacy_payload = json.loads(manifest.read_text(encoding="utf-8"))
    legacy_payload.pop("optional_outputs")
    manifest.write_text(json.dumps(legacy_payload), encoding="utf-8")

    args = contract_args(
        workspace,
        manifest,
        input_path,
        output_path,
        optional_output=optional_path,
    )
    adopted = run_cli("needs-run", *args)
    assert adopted.returncode == 1, adopted.stderr
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["optional_outputs"][0]["state"] == "present"
    assert payload["diagnostics"]["optional_output_provenance_state"] == "adopted_legacy_optional_outputs"


def test_missing_manifest_still_requests_run_when_declared_output_is_missing(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")

    requested = run_cli("needs-run", *contract_args(workspace, manifest, input_path, output_path))
    assert requested.returncode == 0
    assert not manifest.exists()


@pytest.mark.parametrize('detail', ['full', 'exceptions'])
def test_audit_reports_legacy_untracked_output_without_failing(tmp_path, detail):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\tnode_name\n0\tA\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *args, "--diagnostic", "tool_version=1").returncode == 0

    unverified = logical_root / "csubst_scan" / "OG0002_csubst_scan.tsv"
    unverified.parent.mkdir(parents=True)
    unverified.write_text("site\n1\n", encoding="utf-8")
    report = workspace / "output" / "audit.tsv"
    audited = run_cli(
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "orthogroup",
        "--report-detail",
        detail,
    )
    assert audited.returncode == 0, audited.stderr
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    legacy = frame.loc[frame["status"] == "legacy_untracked", :]
    assert legacy[["family_id", "step"]].to_dict(orient="records") == [{"family_id": "OG0002", "step": "csubst_scan"}]
    current = frame.loc[frame["status"] == "current", :]
    assert len(current) == 1
    assert current.iloc[0]["family_id"] == ("OG0001" if detail == "full" else "-")
    if detail == "exceptions":
        assert current.iloc[0]["reason"] == "count=1"


def test_audit_infers_raw_query2family_ids_from_query_directory(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "query2family"
    query_dir = workspace / "input" / "query_gene"
    query_dir.mkdir(parents=True)
    (query_dir / "gene.with.dot").write_text("query\n", encoding="utf-8")
    output = logical_root / "csubst_scan" / "gene.with.dot_csubst_scan.tsv"
    output.parent.mkdir(parents=True)
    output.write_text("site\n1\n", encoding="utf-8")
    report = workspace / "output" / "audit.tsv"

    audited = run_cli(
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "query2family",
        "--query-dir",
        query_dir,
    )
    assert audited.returncode == 0, audited.stderr
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    row = frame.loc[frame["status"] == "legacy_untracked", :].iloc[0]
    assert row["family_id"] == "gene.with.dot"
    assert row["step"] == "csubst_scan"


@pytest.mark.parametrize("workers", [1, 4])
@pytest.mark.parametrize("changed", [False, True])
def test_parallel_audit_preserves_fixed_runtime_source_mapping(tmp_path, monkeypatch, workers, changed):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    import artifact_provenance as provenance

    workspace = tmp_path / "workspace"
    root = workspace / "output" / "orthogroup"
    runtime = tmp_path / "fixed-source" / "support"
    runtime.mkdir(parents=True)
    script = runtime / "context_mapping_fixture.py"
    script.write_bytes(b"recorded source\n")
    output = root / "stat_branch" / "OG0001_stat.branch.tsv"
    output.parent.mkdir(parents=True)
    output.write_bytes(b"synthetic output\n")
    manifest = root / "artifact_provenance" / "OG0001.summary_statistics.json"
    recorded = run_cli("record", *contract_args(workspace, manifest, script, output))
    assert recorded.returncode == 0, recorded.stderr
    payload = json.loads(manifest.read_bytes())
    payload["inputs"][0]["path"] = "/script/support/context_mapping_fixture.py"
    manifest.write_text(json.dumps(payload))
    original_manifest = manifest.read_bytes()
    if changed:
        script.write_bytes(b"changed source\n")

    report = tmp_path / "audit.tsv"
    with provenance.runtime_support_root(runtime):
        result = provenance.dispatch([
            "audit", "--logical-root", str(root), "--workspace-root", str(workspace),
            "--output-tsv", str(report), "--mode", "orthogroup", "--workers", str(workers),
        ])
    assert result == int(changed)
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    assert frame["status"].tolist() == ["changed_input" if changed else "current"]
    assert frame["reason"].tolist() == ["rooted_tree" if changed else ""]
    assert manifest.read_bytes() == original_manifest


def test_audit_detects_changed_input_from_recorded_contract(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\tnode_name\n0\tA\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *args).returncode == 0
    input_path.write_text("((A,B),C);\n", encoding="utf-8")

    report = workspace / "output" / "audit.tsv"
    audited = run_cli(
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "orthogroup",
    )
    assert audited.returncode == 1
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    row = frame.loc[frame["step"] == "summary_statistics", :].iloc[0]
    assert row["status"] == "changed_input"
    assert row["reason"] == "rooted_tree"

    reused = run_cli(
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "orthogroup",
        "--stale-policy",
        "reuse",
    )
    assert reused.returncode == 0, reused.stderr


def test_audit_reads_manifest_inputs_and_outputs_from_zip_store(tmp_path):
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    input_path = logical_root / "rooted_tree" / "OG0001_root.nwk"
    output_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    manifest = logical_root / "artifact_provenance" / "OG0001.summary_statistics.json"
    input_path.parent.mkdir(parents=True)
    output_path.parent.mkdir(parents=True)
    input_path.write_text("(A,B);\n", encoding="utf-8")
    output_path.write_text("branch_id\tnode_name\n0\tA\n", encoding="utf-8")
    args = contract_args(workspace, manifest, input_path, output_path)
    assert run_cli("record", *args).returncode == 0

    genecount = workspace / "output" / "orthofinder" / "Orthogroups.GeneCount.selected.tsv"
    genecount.parent.mkdir(parents=True)
    genecount.write_text("Orthogroup\tsp1\tTotal\nOG0001\t1\t1\n", encoding="utf-8")
    archived = subprocess.run(
        [
            sys.executable,
            str(STORE_SCRIPT),
            "archive-family",
            "--root",
            str(logical_root),
            "--mode",
            "orthogroup",
            "--genecount",
            str(genecount),
            "--family-id",
            "OG0001",
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert archived.returncode == 0, archived.stderr
    assert not manifest.exists()
    assert not input_path.exists()
    assert not output_path.exists()

    report = workspace / "output" / "audit.tsv"
    audited = run_cli(
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "orthogroup",
    )
    assert audited.returncode == 0, audited.stderr
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    assert frame[["family_id", "step", "status"]].to_dict(orient="records") == [
        {
            "family_id": "OG0001",
            "step": "summary_statistics",
            "status": "current",
        }
    ]


def test_audit_checks_all_csubst_and_stat_branch_clades(tmp_path):
    pytest.importorskip("csubst")
    workspace = tmp_path / "workspace"
    logical_root = workspace / "output" / "orthogroup"
    iqtree_path = logical_root / "iqtree_anc" / "OG0001_iqtree.anc.zip"
    stat_path = logical_root / "stat_branch" / "OG0001_stat.branch.tsv"
    iqtree_path.parent.mkdir(parents=True)
    stat_path.parent.mkdir(parents=True)
    with zipfile.ZipFile(iqtree_path, "w") as archive:
        archive.writestr(
            "OG0001.iqtree.anc/csubst.nwk",
            "(sp1:0.1,(sp2:0.1,sp3:0.1)RootedBC:0.1)RootedRoot;\n",
        )
        archive.writestr(
            "OG0001.iqtree.anc/csubst.treefile",
            "(sp1:0.1,(sp2:0.1,sp3:0.1)IqtreeBC:0.1)IqtreeRoot;\n",
        )
    stat_path.write_text(
        "branch_id\tnode_name\tgene_labels\n"
        "0\tsp1\tsp1\n"
        "1\tsp2\tsp2\n"
        "2\tsp3\tsp3\n"
        "3\tN1\tsp2; sp3\n"
        "4\tRoot\tsp1; sp2; sp3\n",
        encoding="utf-8",
    )
    report = workspace / "output" / "audit.tsv"
    command = [
        "audit",
        "--logical-root",
        logical_root,
        "--workspace-root",
        workspace,
        "--output-tsv",
        report,
        "--mode",
        "orthogroup",
        "--require-step-for-subdir",
        "unused=unused",
        "--check-csubst-branches",
    ]

    consistent = run_cli(*command)
    assert consistent.returncode == 0, consistent.stderr
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    assert frame.loc[0, "status"] == "current"

    stat_path.write_text(
        "branch_id\tnode_name\tgene_labels\n"
        "0\tsp1\tsp2\n"
        "1\tsp2\tsp1\n"
        "2\tsp3\tsp3\n"
        "3\tN1\tsp2; sp3\n"
        "4\tRoot\tsp1; sp2; sp3\n",
        encoding="utf-8",
    )
    mismatched = run_cli(*command)
    assert mismatched.returncode == 1
    frame = pd.read_csv(report, sep="\t", keep_default_na=False)
    assert frame.loc[0, "status"] == "semantic_mismatch"
    assert "inconsistent rooted trees" in frame.loc[0, "reason"]


@pytest.mark.parametrize("tracked", [False, True])
def test_recovery_restores_only_missing_derived_output_and_is_idempotent(tmp_path, tracked):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    candidate = tmp_path / "candidate.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    candidate.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    if tracked:
        assert run_cli("record", *args).returncode == 0
    output.unlink()
    args += ["--recover-output", f"stat_branch={candidate}"]
    dry = run_cli("needs-run", *args, "--dry-run")
    assert dry.returncode == 0, dry.stderr
    assert "Would restore" in dry.stdout
    assert not output.exists()
    recovered = run_cli("needs-run", *args)
    assert recovered.returncode == 1, recovered.stderr
    assert output.read_bytes() == candidate.read_bytes()
    baseline = (output.stat().st_mtime_ns, manifest.read_bytes())
    assert run_cli("needs-run", *args).returncode == 1
    assert (output.stat().st_mtime_ns, manifest.read_bytes()) == baseline


@pytest.mark.parametrize("change", ["input", "candidate", "parameter"])
def test_recovery_refuses_changes_to_recorded_contract(tmp_path, change):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    candidate = tmp_path / "candidate.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    candidate.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args).returncode == 0
    original_manifest = manifest.read_bytes()
    output.unlink()
    if change == "parameter":
        args[-1] = "mode=b"
    else:
        {"input": source, "candidate": candidate}[change].write_text("changed\n")
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={candidate}")
    assert result.returncode == 3
    assert "Recovery refused" in result.stderr
    assert not output.exists()
    assert manifest.read_bytes() == original_manifest
    rebuild = run_cli("needs-run", *args, "--recover-output", f"stat_branch={candidate}", "--stale-policy", "rebuild")
    assert rebuild.returncode == 0, rebuild.stderr
    assert not output.exists()


def test_recovery_migrates_added_output_without_rewriting_history(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    derived = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args, "--diagnostic", "producer=historical").returncode == 0
    original = json.loads(manifest.read_text())
    args += ["--output", f"derived={derived}", "--recover-output", f"derived={output}"]
    result = run_cli("needs-run", *args)
    assert result.returncode == 1, result.stderr
    updated = json.loads(manifest.read_text())
    assert updated["created_utc"] == original["created_utc"]
    assert updated["parameters"] == original["parameters"]
    assert updated["diagnostics"]["producer"] == "historical"
    assert derived.read_bytes() == output.read_bytes()


def test_dry_run_does_not_adopt_legacy_or_create_digest_cache(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("needs-run", *args, "--dry-run").returncode == 1
    assert not manifest.exists()
    assert not (tmp_path / ".gg_cache").exists()


def test_recovery_never_overwrites_existing_output(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    candidate = tmp_path / "candidate.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("original\n")
    candidate.write_text("different\n")
    args = contract_args(tmp_path, manifest, source, output)
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={candidate}")
    assert result.returncode == 1, result.stderr
    assert output.read_text() == "original\n"


def test_recovery_resumes_after_output_publication_before_manifest_update(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    derived = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args).returncode == 0
    derived.write_bytes(output.read_bytes())
    args += ["--output", f"derived={derived}", "--recover-output", f"derived={output}"]
    result = run_cli("needs-run", *args)
    assert result.returncode == 1, result.stderr
    assert len(json.loads(manifest.read_text())["outputs"]) == 2


def test_recovery_does_not_bypass_other_missing_required_outputs(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    other = tmp_path / "other.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("input\n")
    output.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    args += ["--output", f"other={other}"]
    result = run_cli("needs-run", *args, "--stale-policy", "reuse")
    assert result.returncode == 3
    assert not manifest.exists()


@pytest.mark.parametrize("dry_run", [False, True])
def test_recovery_preflights_entire_legacy_output_set(tmp_path, dry_run):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    other = tmp_path / "unrecoverable.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output)
    args += ["--output", f"other={other}", "--recover-output", f"stat_branch={source}"]
    result = run_cli("needs-run", *args, *(["--dry-run"] if dry_run else []))
    assert result.returncode == 3, result.stderr
    assert not output.exists()
    assert not manifest.exists()


def test_recovery_allows_explicit_rebuild_when_another_tracked_output_is_missing(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    other = tmp_path / "unrecoverable.txt"
    manifest = tmp_path / "provenance.json"
    for path in (source, output, other):
        path.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output) + ["--output", f"other={other}"]
    assert run_cli("record", *args).returncode == 0
    output.unlink()
    other.unlink()
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={source}", "--stale-policy", "rebuild")
    assert result.returncode == 0, result.stderr
    assert not output.exists()


def test_recovery_preserves_shared_file_permissions(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    source.chmod(0o640)
    args = contract_args(tmp_path, manifest, source, output)
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={source}")
    assert result.returncode == 1, result.stderr
    assert output.stat().st_mode & 0o777 == 0o640


def test_recovery_preflights_malformed_parameters_without_publishing(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output, parameter="not-key-value")
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={source}")
    assert result.returncode == 2, result.stderr
    assert not output.exists()
    assert not manifest.exists()


def test_recovery_uses_target_reference_for_a_temporary_candidate(tmp_path):
    root = tmp_path / "output" / "orthogroup"
    source = tmp_path / "input.txt"
    output = root / "stat_branch" / "OG0001.tsv"
    candidate = root / "tmp" / "recovery" / "candidate.tsv"
    manifest = root / "artifact_provenance" / "OG0001.json"
    source.write_text("source\n")
    output.parent.mkdir(parents=True)
    candidate.parent.mkdir(parents=True)
    output.write_text("result\n")
    candidate.write_bytes(output.read_bytes())
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args).returncode == 0
    output.unlink()
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={candidate}")
    assert result.returncode == 1, result.stderr


def test_parallel_recovery_serializes_manifest_writers(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output)
    args += ["--recover-output", f"stat_branch={source}"]
    worker = """
import sys, time
sys.path.insert(0, sys.argv.pop(1))
import artifact_provenance as p
original = p.snapshot_recovery_candidate
def delayed(*args):
    time.sleep(0.05)
    return original(*args)
p.snapshot_recovery_candidate = delayed
sys.exit(p.dispatch(sys.argv[1:]))
"""
    processes = [subprocess.Popen(
        [sys.executable, "-c", worker, str(SCRIPT.parent), "needs-run", *map(str, args)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    ) for _ in range(3)]
    for process in processes:
        stdout, stderr = process.communicate(timeout=30)
        assert process.returncode == 1, stdout + stderr
    assert output.read_bytes() == source.read_bytes()
    assert run_cli("needs-run", *args).returncode == 1


def test_recovery_validates_snapshot_not_a_mutable_candidate(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.fa"
    manifest = tmp_path / "provenance.json"
    candidate = tmp_path / "candidate.fa"
    source.write_text("source\n")
    candidate.write_text(">gene\nATG\n")
    args = contract_args(tmp_path, manifest, source, output)
    args += ["--recover-output", f"stat_branch={candidate}", "--output-fasta-type", "stat_branch=dna"]
    worker = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv.pop(1))
source = Path(sys.argv.pop(1))
import artifact_provenance as p
original = p.output_fasta_contract_failure
def mutate_after_validation(args):
    result = original(args)
    source.write_text('invalid fasta\\n')
    return result
p.output_fasta_contract_failure = mutate_after_validation
sys.exit(p.dispatch(sys.argv[1:]))
"""
    result = subprocess.run([sys.executable, "-c", worker, str(SCRIPT.parent), str(candidate),
                             "needs-run", *map(str, args)], capture_output=True, text=True)
    assert result.returncode == 1, result.stdout + result.stderr
    assert output.read_text() == ">gene\nATG\n"


@pytest.mark.parametrize("kind", ["symlink", "malformed_diagnostics", "missing_input"])
def test_recovery_rejects_unverifiable_tracked_state_without_publishing(tmp_path, kind):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    candidate = tmp_path / "candidate.txt"
    manifest = tmp_path / "provenance.json"
    for path in (source, output, candidate):
        path.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args).returncode == 0
    output.unlink()
    if kind == "symlink":
        moved = manifest.with_suffix(".original")
        manifest.rename(moved)
        manifest.symlink_to(moved)
    elif kind == "malformed_diagnostics":
        payload = json.loads(manifest.read_text())
        payload["diagnostics"] = "corrupt"
        manifest.write_text(json.dumps(payload))
    else:
        source.unlink()
    before = manifest.read_bytes()
    result = run_cli("needs-run", *args, "--recover-output", f"stat_branch={candidate}")
    assert result.returncode == 2, result.stdout + result.stderr
    assert not output.exists()
    assert manifest.read_bytes() == before


@pytest.mark.parametrize("collision", ["label", "path"])
def test_recovery_rejects_ambiguous_output_contract_before_publication(tmp_path, collision):
    source = tmp_path / "input.txt"
    output = tmp_path / "derived.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    args = contract_args(tmp_path, manifest, source, output)
    args += ["--recover-output", f"stat_branch={source}"]
    if collision == "label":
        args += ["--optional-output", f"stat_branch={source}"]
    else:
        args += ["--output", f"same_path={output}", "--recover-output", f"same_path={source}"]
    result = run_cli("needs-run", *args)
    assert result.returncode == 2, result.stdout + result.stderr
    assert not output.exists()


def test_recovery_resumes_actual_partial_publication(tmp_path):
    source = tmp_path / "input.txt"
    output = tmp_path / "result.txt"
    manifest = tmp_path / "provenance.json"
    source.write_text("source\n")
    output.write_text("result\n")
    args = contract_args(tmp_path, manifest, source, output)
    assert run_cli("record", *args).returncode == 0
    before = manifest.read_bytes()
    first, second = tmp_path / "a.txt", tmp_path / "b.txt"
    args += ["--output", f"a={first}", "--output", f"b={second}",
             "--recover-output", f"a={output}", "--recover-output", f"b={output}"]
    worker = """
from pathlib import Path
import sys
sys.path.insert(0, sys.argv.pop(1))
second = Path(sys.argv.pop(1))
import artifact_provenance as p
original = p.os.link
def interrupt(source, target, **kwargs):
    if Path(target) == second:
        raise OSError('simulated publication interruption')
    return original(source, target, **kwargs)
p.os.link = interrupt
sys.exit(p.dispatch(sys.argv[1:]))
"""
    result = subprocess.run(
        [sys.executable, "-c", worker, str(SCRIPT.parent), str(second), "needs-run", *map(str, args)],
        capture_output=True, text=True,
    )
    assert result.returncode == 2, result.stdout + result.stderr
    assert first.read_bytes() == output.read_bytes()
    assert not second.exists()
    assert manifest.read_bytes() == before
    result = run_cli("needs-run", *args)
    assert result.returncode == 1, result.stdout + result.stderr
    assert second.read_bytes() == output.read_bytes()
    assert len(json.loads(manifest.read_text())["outputs"]) == 3


def test_legacy_missing_input_diagnostic_identifies_the_actual_path(tmp_path):
    source = tmp_path / "missing-input.txt"
    output = tmp_path / "result.txt"
    manifest = tmp_path / "provenance.json"
    output.write_text("result\n")
    result = run_cli("needs-run", *contract_args(tmp_path, manifest, source, output))
    assert result.returncode == 1, result.stderr
    assert str(source) in result.stdout
    assert "missing: None" not in result.stdout
    assert not manifest.exists()


@pytest.mark.parametrize("strict", ["0", "1"])
@pytest.mark.parametrize("change", [None, "input", "output", "copy_policy", "strict"])
def test_legacy_busco_copy_policy_keeps_only_the_identical_single_copy_contract(tmp_path, strict, change):
    source = tmp_path / "busco_summary.tsv"
    target = tmp_path / "fasta.fa"
    manifest = tmp_path / "species_tree.extract_fasta.json"
    source.write_text("BUSCO\tspecies\nBUSCO1\tgene1\n")
    target.write_text(">gene1\nATGAAA\n")
    args = contract_args(tmp_path, manifest, source, target, f"strictly_single_copy_only={strict}")
    args[args.index("--step") + 1] = "species_tree_extract_fasta"
    args[args.index("--family-id") + 1] = "all_buscos"
    assert run_cli("record", *args).returncode == 0
    before = manifest.read_bytes(), manifest.stat().st_mtime_ns
    current = [*args, "--parameter", "copy_policy=single-copy"]
    if change == "input":
        source.write_text("changed BUSCO selection\n")
    elif change == "output":
        target.write_text(">changed\nATGCCC\n")
    elif change == "copy_policy":
        current[-1] = "copy_policy=best-score"
    elif change == "strict":
        current[current.index(f"strictly_single_copy_only={strict}")] = f"strictly_single_copy_only={1-int(strict)}"
    output_before = target.read_bytes(), target.stat().st_mtime_ns
    checked = run_cli("needs-run", *current, "--stale-policy", "stop", "--legacy-policy", "stop")
    assert checked.returncode == (3 if change else 1), checked.stdout + checked.stderr
    assert (manifest.read_bytes(), manifest.stat().st_mtime_ns) == before
    assert (target.read_bytes(), target.stat().st_mtime_ns) == output_before


@pytest.mark.parametrize("step,family", [("another_step", "all_buscos"),
                                        ("species_tree_extract_fasta", "another_family")])
def test_busco_copy_policy_default_does_not_apply_to_other_contracts(tmp_path, step, family):
    source, target, manifest = (tmp_path / name for name in ("source", "target", "manifest.json"))
    source.write_text("input\n")
    target.write_text("output\n")
    args = contract_args(tmp_path, manifest, source, target)
    args[args.index("--step") + 1] = step
    args[args.index("--family-id") + 1] = family
    assert run_cli("record", *args).returncode == 0
    checked = run_cli("needs-run", *args, "--parameter", "copy_policy=single-copy")
    assert checked.returncode == 3


@pytest.mark.parametrize("step", ["species_tree_busco_plot", "species_tree_dated_plot"])
@pytest.mark.parametrize("change", ["recipe_only", "input", "output", "missing_output", "path",
                                    "missing_manifest", "parameter", "identity", "schema"])
def test_frozen_species_tree_plots_preserve_recipe_but_verify_data_and_outputs(tmp_path, step, change):
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    tree = workspace / "tree.nwk"
    tree.write_text("(A:1,B:1);\n")
    buscos = workspace / "buscos"
    buscos.mkdir()
    (buscos / "A.busco.full.tsv").write_text("complete\n")
    plot = workspace / "plot.pdf"
    plot.write_bytes(b"historical PDF")
    renderer = workspace / "old-renderer.py"
    renderer.write_text("old renderer")
    manifest = workspace / "plot.json"
    args = ["--manifest", manifest, "--logical-root", workspace / "output", "--workspace-root", workspace,
            "--step", step, "--family-id", "all_buscos", "--output", f"plot={plot}"]
    if step == "species_tree_busco_plot":
        args += ["--input", f"undated_tree={tree}", "--input", f"busco_directory={buscos}",
                 "--parameter", "min_og_species=auto"]
    else:
        args += ["--input", f"dated_tree={tree}", "--input", f"adapter={renderer}",
                 "--parameter", "engine=nwkit_draw", "--parameter", "nwkit_identity=old",
                 "--parameter", "branch_length_unit=Ma"]
    assert run_cli("record", *args).returncode == 0
    original = manifest.read_bytes(), manifest.stat().st_mtime_ns
    renderer.unlink()  # Historic runtime need not remain mounted for an unrequested plot.
    if step == "species_tree_busco_plot":
        args += ["--input", f"adapter={renderer}", "--input", f"busco_plot_metadata={renderer}"]
    else:
        args[args.index("engine=nwkit_draw")] = "engine=new-presentation"
        args += ["--input", f"presentation={renderer}", "--input", f"geological_periods={renderer}",
                 "--parameter", "geological_background=period"]
    # Normal rendering still requires the current complete implementation contract.
    assert run_cli("needs-run", *args, "--legacy-policy", "stop").returncode != 1
    if change == "input":
        (buscos / "A.busco.full.tsv" if step == "species_tree_busco_plot" else tree).write_text("changed")
    elif change == "output":
        plot.write_bytes(b"changed PDF")
    elif change == "missing_output":
        plot.unlink()
    elif change == "path":
        other = workspace / "other.pdf"
        other.write_bytes(plot.read_bytes())
        args[args.index(f"plot={plot}")] = f"plot={other}"
    elif change == "missing_manifest":
        manifest.unlink()
    elif change == "parameter":
        key = "min_og_species=auto" if step == "species_tree_busco_plot" else "branch_length_unit=Ma"
        args[args.index(key)] = key.split("=")[0] + "=changed"
    elif change in {"identity", "schema"}:
        payload = json.loads(manifest.read_text())
        payload["family_id" if change == "identity" else "schema_version"] = "wrong" if change == "identity" else 2
        manifest.write_text(json.dumps(payload))
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in workspace.rglob("*") if p.is_file()}
    result = run_cli("needs-run", *args, "--frozen-plot", "--legacy-policy", "stop", "--dry-run")
    assert result.returncode == (1 if change == "recipe_only" else 3), result.stdout + result.stderr
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before} == before
    if change == "recipe_only":
        assert (manifest.read_bytes(), manifest.stat().st_mtime_ns) == original
    if change == "missing_manifest":
        assert not manifest.exists()


@pytest.mark.parametrize("option", ["scientific_stage", "rebuild", "reuse", "adopt", "recovery", "fasta_type"])
def test_frozen_plot_cannot_disable_scientific_or_strict_contracts(tmp_path, option):
    args = contract_args(tmp_path, tmp_path / "missing.json", tmp_path / "in", tmp_path / "out")
    if option != "scientific_stage":
        args[args.index("summary_statistics")] = "species_tree_dated_plot"
        args[args.index("OG0001")] = "all_buscos"
    args += ["--legacy-policy", "adopt" if option == "adopt" else "stop"]
    if option in {"rebuild", "reuse"}:
        args += ["--stale-policy", option]
    if option == "recovery":
        args += ["--recover-output", f"stat_branch={tmp_path / 'candidate'}"]
    if option == "fasta_type":
        args += ["--output-fasta-type", "stat_branch=protein"]
    result = run_cli("needs-run", *args, "--frozen-plot", "--dry-run")
    assert result.returncode == 2
    assert "Frozen plots require" in result.stderr


@pytest.mark.parametrize("kind", ["pep", "dna"])
@pytest.mark.parametrize("change", [None, "input", "output", "input_path", "output_path",
                                    "model", "seed", "bootstrap", "constraint", "identity", "schema",
                                    "missing_manifest", "missing_output", "recorded_policy", "current_policy",
                                    "explicit_treefile"])
def test_frozen_concat_tree_keeps_historical_selection_without_weakening_other_checks(tmp_path, kind, change):
    alignment, output, manifest = (tmp_path / name for name in ("alignment.fa", "tree.nwk", "tree.json"))
    alignment.write_text(">A\nAAAA\n>B\nAAAT\n>C\nAATT\n>D\nATTT\n")
    output.write_text("(A:1,B:1,C:1,D:1);\n")  # Historical consensus; not today's ML result.
    label = "concat_peptide" if kind == "pep" else "concat_cds"
    args = ["--manifest", manifest, "--workspace-root", tmp_path, "--logical-root", tmp_path / "output",
            "--step", "species_tree_concat_iqtree_" + kind, "--family-id", "all_buscos",
            "--input", f"{label}={alignment}", "--output", f"tree={output}",
            "--parameter", "sequence_type=" + ("AA" if kind == "pep" else "DNA"),
            "--parameter", "model=LG+R4" if kind == "pep" else "model=GTR+R4",
            "--parameter", "seed=12345", "--parameter", "bootstrap=ufboot1000,bnni_if_ntaxa_ge4"]
    assert run_cli("record", *args).returncode == 0
    original_manifest = manifest.read_bytes(), manifest.stat().st_mtime_ns
    current = [*args, "--parameter", "tree_output=treefile"]
    # Missing tree_output is not reinterpreted as the current ML producer.
    assert run_cli("needs-run", *current, "--legacy-policy", "stop").returncode == 3
    if change in {"input", "output"}:
        (alignment if change == "input" else output).write_text("changed data\n")
    elif change in {"input_path", "output_path"}:
        old = alignment if change == "input_path" else output
        other = tmp_path / ("another-" + old.name)
        other.write_bytes(old.read_bytes())
        key = f"{label}={old}" if change == "input_path" else f"tree={old}"
        current[current.index(key)] = key.split("=")[0] + "=" + str(other)
    elif change in {"model", "seed", "bootstrap"}:
        key = next(str(value) for value in current if str(value).startswith(change + "="))
        current[current.index(key)] = change + "=changed"
    elif change == "constraint":
        constraint = tmp_path / "constraint.nwk"
        constraint.write_text("((A,B),C,D);\n")
        current += ["--input", f"topology_constraint={constraint}"]
    elif change in {"identity", "schema"}:
        payload = json.loads(manifest.read_text())
        payload["family_id" if change == "identity" else "schema_version"] = "other" if change == "identity" else 2
        manifest.write_text(json.dumps(payload))
    elif change in {"missing_manifest", "missing_output"}:
        (manifest if change == "missing_manifest" else output).unlink()
    elif change in {"recorded_policy", "explicit_treefile"}:
        payload = json.loads(manifest.read_text())
        payload["parameters"]["tree_output"] = "unknown" if change == "recorded_policy" else "treefile"
        manifest.write_text(json.dumps(payload))
    elif change == "current_policy":
        current[-1] = "tree_output=unknown"
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in tmp_path.rglob("*") if p.is_file()}
    result = run_cli("needs-run", *current, "--legacy-policy", "stop", "--frozen-tree-output", "--dry-run")
    expected = 2 if change in {"recorded_policy", "current_policy"} else 1 if change in {None, "explicit_treefile"} else 3
    assert result.returncode == expected, result.stdout + result.stderr
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before} == before
    if not change:
        assert (manifest.read_bytes(), manifest.stat().st_mtime_ns) == original_manifest
        assert "historical producer selection retained" in result.stdout
        assert run_cli("needs-run", *current, "--legacy-policy", "stop").returncode == 3


@pytest.mark.parametrize("option", ["other_stage", "other_family", "rebuild", "reuse", "adopt",
                                     "recovery", "fasta_type", "frozen_plot"])
def test_frozen_concat_tree_requires_its_closed_strict_consumer_scope(tmp_path, option):
    args = contract_args(tmp_path, tmp_path / "missing.json", tmp_path / "in", tmp_path / "out")
    args[args.index("summary_statistics")] = "species_tree_concat_iqtree_pep"
    args[args.index("OG0001")] = "all_buscos"
    if option in {"other_stage", "other_family"}:
        args[args.index("species_tree_concat_iqtree_pep" if option == "other_stage" else "all_buscos")] = "other"
    args += ["--legacy-policy", "adopt" if option == "adopt" else "stop"]
    if option in {"rebuild", "reuse"}:
        args += ["--stale-policy", option]
    if option == "recovery":
        args += ["--recover-output", f"stat_branch={tmp_path / 'candidate'}"]
    if option == "fasta_type":
        args += ["--output-fasta-type", "stat_branch=protein"]
    if option == "frozen_plot":
        args += ["--frozen-plot"]
    result = run_cli("needs-run", *args, "--frozen-tree-output", "--dry-run")
    assert result.returncode == 2
    assert "Frozen tree output requires" in result.stderr


@pytest.mark.skipif(bash_major_version() < 4, reason="gg_util.sh requires Bash 4+")
@pytest.mark.parametrize("mode", ["all", "orthogroups", "orthogroup_selection"])
@pytest.mark.parametrize("kind", ["pep", "dna"])
def test_ordered_concat_stage_preserves_legacy_tree_only_in_orthogroup_modes(tmp_path, mode, kind):
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    output_root = workspace / "output"
    provenance = output_root / "artifact_provenance"
    provenance.mkdir(parents=True)
    alignment, tree = workspace / "alignment.fa", workspace / "tree.nwk"
    alignment.write_text(">A\nAAAA\n>B\nAAAT\n>C\nAATT\n>D\nATTT\n")
    tree.write_text("(A:1,B:1,C:1,D:1);\n")
    manifest = provenance / ("species_tree.concat_iqtree_" + kind + ".json")
    label = "concat_peptide" if kind == "pep" else "concat_cds"
    args = ["--manifest", manifest, "--workspace-root", workspace,
            "--logical-root", output_root / ".gg_global_artifacts",
            "--step", "species_tree_concat_iqtree_" + kind, "--family-id", "all_buscos",
            "--input", f"{label}={alignment}", "--output", f"tree={tree}",
            "--parameter", "sequence_type=" + ("AA" if kind == "pep" else "DNA"),
            "--parameter", "model=LG+R4" if kind == "pep" else "model=GTR+R4",
            "--parameter", "seed=12345", "--parameter", "bootstrap=ufboot1000,bnni_if_ntaxa_ge4"]
    assert run_cli("record", *args).returncode == 0
    core = (SCRIPT.parents[1] / "core/gg_genome_evolution_core.sh").read_text()
    policy = core.split('orthogroup_requested_stale_policy=', 1)[1].split('# Synteny-only execution', 1)[0]
    policy = 'orthogroup_requested_stale_policy=' + policy
    name = "Protein" if kind == "pep" else "DNA"
    start = core.index('task="IQ-TREE of the concatenated alignment with a ' + name)
    end = core.index('task="Rooting of IQ-TREE', start)
    body = core[start:end]
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in (alignment, tree, manifest)}
    prelude = f'''set -euo pipefail
gg_support_dir={str(SCRIPT.parent)!r}
gg_workspace_dir={str(workspace)!r}
gg_workspace_output_dir={str(output_root)!r}
genome_evolution_provenance_dir={str(provenance)!r}
source {str(GG_UTIL)!r}
genome_evolution_mode={mode}
artifact_stale_policy={'stop' if mode == 'all' else 'rebuild'}
artifact_legacy_policy=stop
run_concat_iqtree_protein=0; run_concat_iqtree_dna=0
frozen_species_tree_plot_args=(); frozen_species_tree_iqtree_args=()
gg_print_entrypoint_config_vars() {{ printf '%s\\n' run_concat_iqtree_protein run_concat_iqtree_dna; }}
gg_step_skip() {{ :; }}
species_tree_topology_constraint=''; species_tree_iqtree_taxa=''
protein_model=LG+R4; nucleotide_model=GTR+R4
file_concat_pep={str(alignment)!r}; file_concat_cds={str(alignment)!r}
file_concat_iqtree_{kind}={str(tree)!r}
'''
    result = subprocess.run([shutil.which("bash"), "-c", prelude + policy + body],
                            capture_output=True, text=True)
    assert result.returncode == (3 if mode == "all" else 0), result.stdout + result.stderr
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before} == before
    if mode != "all":
        assert "historical producer selection retained" in result.stdout + result.stderr


@pytest.fixture
def isolated_provenance(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    monkeypatch.setenv("GG_CONTENT_DIGEST_CACHE", str(tmp_path / "digests.sqlite3"))
    import artifact_provenance as provenance
    import content_digest_cache

    monkeypatch.setattr(content_digest_cache, "_CACHE", None)
    try:
        yield provenance
    finally:
        provenance.configure_digest_cache(None)


def test_server_reuses_parser_without_carrying_request_state(isolated_provenance, tmp_path, monkeypatch, capsys):
    import io
    from types import SimpleNamespace

    provenance = isolated_provenance
    manifest = tmp_path / "manifest.json"
    src, out = tmp_path / "src", tmp_path / "out"
    src.write_bytes(b"input")
    out.write_bytes(b"output")
    args = list(map(str, contract_args(tmp_path, manifest, src, out)))
    requests = [
        ["needs-run", *args, "--dry-run", "--output", f"absent={tmp_path / 'missing'}"],
        ["needs-run", "--unknown-option"],
        ["record", *args],
        ["needs-run", *args, "--dry-run", "--parameter", "extra=value"],
        ["needs-run", *args],
    ]
    data = b"".join(("\0".join(row) + "\0\0").encode() for row in requests)
    monkeypatch.setattr(sys, "stdin", SimpleNamespace(buffer=io.BytesIO(data)))
    original = provenance.build_parser
    built = []

    def build():
        built.append(True)
        return original()

    monkeypatch.setattr(provenance, "build_parser", build)
    assert provenance.serve() == 0
    assert capsys.readouterr().out.splitlines() == ["3", "2", "0", "3", "1"]
    assert len(built) == 1
    assert len(json.loads(manifest.read_text())["outputs"]) == 1


@pytest.mark.parametrize("layout", ["raw", "zip", "mixed"])
@pytest.mark.parametrize("dry_run", [False, True])
def test_legacy_adoption_reads_required_outputs_once(isolated_provenance, tmp_path, monkeypatch, layout, dry_run):
    provenance = isolated_provenance
    src = tmp_path / "input"
    manifest = tmp_path / "manifest.json"
    src.write_bytes(b"data")
    path = tmp_path / "results"
    if layout != "zip":
        path.mkdir()
        (path / "item").write_bytes(b"output")
    if layout != "raw":
        with zipfile.ZipFile(path.with_suffix(".zip"), "w") as archive:
            archive.writestr("results/item", b"output")
    args = list(map(str, contract_args(tmp_path, manifest, src, path)))
    if layout != "raw":
        args[args.index("--output")] = "--output-logical-directory"
    if dry_run:
        args.append("--dry-run")
    name = "_directory_digest" if layout == "raw" else "raw_or_zip_directory_digest"
    original = getattr(provenance, name)
    reads = []

    def counted(target):
        reads.append(target)
        return original(target)

    monkeypatch.setattr(provenance, name, counted)
    assert provenance.dispatch(["needs-run", *args]) == provenance.CURRENT
    assert reads == [path]
    assert manifest.exists() == (not dry_run)
    if not dry_run:
        assert json.loads(manifest.read_text())["outputs"][0]["size_bytes"] == 6


@pytest.mark.parametrize("failure", ["corrupt", "divergent", "symlink"])
@pytest.mark.parametrize("missing_input", [False, True])
def test_legacy_adoption_never_ignores_invalid_outputs(tmp_path, failure, missing_input):
    src = tmp_path / "input"
    if not missing_input:
        src.write_bytes(b"data")
    manifest = tmp_path / "manifest.json"
    output = tmp_path / "results"
    args = contract_args(tmp_path, manifest, src, output)
    if failure == "symlink":
        other = tmp_path / "other"
        other.write_bytes(b"output")
        output.symlink_to(other)
    else:
        args[args.index("--output")] = "--output-logical-directory"
        archive = output.with_suffix(".zip")
        if failure == "corrupt":
            archive.write_bytes(b"damaged")
        else:
            output.mkdir()
            (output / "item").write_bytes(b"modified")
            with zipfile.ZipFile(archive, "w") as handle:
                handle.writestr("results/item", b"output")
    result = run_cli("needs-run", *args)
    assert result.returncode == 2, result.stdout + result.stderr
    assert not manifest.exists()


def test_legacy_output_lost_during_input_check_cannot_be_adopted(isolated_provenance, tmp_path, monkeypatch, capsys):
    provenance = isolated_provenance
    manifest = tmp_path / "manifest.json"
    src, first, second = tmp_path / "input", tmp_path / "first", tmp_path / "second"
    for path in (src, first, second):
        path.write_text("payload")
    args = list(map(str, contract_args(tmp_path, manifest, src, first)))
    args.extend(["--output", f"second={second}"])
    original = provenance.sha256_path

    def remove_on_read(path):
        if path == src:
            second.unlink()
        return original(path)

    monkeypatch.setattr(provenance, "sha256_path", remove_on_read)
    assert provenance.dispatch(["needs-run", *args]) == 3
    assert "missing required output(s): second" in capsys.readouterr().err
    assert not manifest.exists()


@pytest.mark.parametrize("enabled", [0, 1])
def test_shell_preflight_still_checks_later_required_outputs(tmp_path, enabled):
    src, first, second = tmp_path / "source", tmp_path / "one", tmp_path / "two"
    for path in (src, first, second):
        path.write_text("content")
    manifest = tmp_path / "manifest.json"
    args = contract_args(tmp_path, manifest, src, first)
    args.extend(["--output", f"second={second}"])
    assert run_cli("record", *args).returncode == 0
    second.write_text("changed")
    code = '''set -euo pipefail
source "$1"
gg_support_dir=$2
run=$3
shift 3
artifact_stale_policy=rebuild
gg_artifact_prepare_stage update run "$@"
echo "update=$update run=$run"
'''
    result = subprocess.run(["bash", "-c", code, "stage", GG_UTIL, SCRIPT.parent, str(enabled), *args],
                            text=True, capture_output=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "update=1 run=1" in result.stdout
