"""Run the real in-place dating stage and downstream artifact contracts."""

import json
import os
import shlex
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]


def _fixture(tmp_path, model, route, bad_codon=False, use_defaults=False, engine="native", iqtree_model="", iqtree_interface="auto", bootstrap_probe=False, overrides=None):

    from nwkit.radte_codon import CODONS, TRANSLATION, codon_matrix

    tree = "((A_1:0.12[&&NHX:S=A:D=N],A_2:0.15[&&NHX:S=A:D=N])nA:0.17[&&NHX:S=A:D=Y],(B_1:0.13[&&NHX:S=B:D=N],B_2:0.11[&&NHX:S=B:D=N])nB:0.18[&&NHX:S=B:D=Y])Root:0[&&NHX:S=0:D=N];"
    (tmp_path / "gene.nhx").write_text(tree)
    (tmp_path / "species.nwk").write_text("(A:10,B:10)Root;")
    (tmp_path / "generax.nwk").write_text("(B:0.1,A:0.2)0;")
    (tmp_path / "species_intervals.tsv").write_text(
        "node\tlower\tupper\tlevel\tkind\tsource\nRoot\t8\t12\t0.95\tconfidence\texternal-study\n"
    )
    (tmp_path / "species_map.tsv").write_text("leaf_name\tspecies_label\nA_1\tA\nA_2\tA\nB_1\tB\nB_2\tB\n")
    from nwkit.reconcile import build_reconciliation_table
    from nwkit.util import read_tree
    gene = read_tree(str(tmp_path / "gene.nhx"), "auto", True)
    species = read_tree(str(tmp_path / "species.nwk"), "auto", True)
    build_reconciliation_table(gene, species, {name: name.split("_")[0] for name in gene.leaf_names()},
                               tree_id="OG0000001").to_csv(tmp_path / "reconciliation.tsv", sep="\t", index=False)
    q, pi = codon_matrix(model, np.ones((4, 1), dtype=np.uint64), np.ones(1), 2, 0.5, "fq")
    rng = np.random.default_rng(91)
    root = rng.choice(61, 150, p=pi)

    def descend(parent, length):
        p = np.maximum(expm(q * length), 0)
        p /= p.sum(axis=1, keepdims=True)
        return np.array([rng.choice(61, p=p[i]) for i in parent])

    left, right = descend(root, 0.17), descend(root, 0.18)
    sequences = {
        name: "".join(CODONS[i] for i in descend(parent, length))
        for name, parent, length in [
            ("A_1", left, 0.12),
            ("A_2", left, 0.15),
            ("B_1", right, 0.13),
            ("B_2", right, 0.11),
        ]
    }
    if (overrides or {}).get("input_sequence_mode") == "protein":
        sequences = {name: "".join(TRANSLATION[seq[i:i+3]] for i in range(0, len(seq), 3))
                     for name, seq in sequences.items()}
    if bad_codon:
        sequences["A_1"] = "TAA" + sequences["A_1"][3:]
    (tmp_path / "alignment.fa").write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    defaults = dict(
        radte_sequence_engine=engine,
        radte_iqtree_model=iqtree_model,
        radte_iqtree_interface=iqtree_interface,
        radte_substitution_model=model,
        radte_codon_frequencies="fq",
        radte_kappa="2" if model == "gy94" else "",
        radte_omega="0.5" if model == "gy94" else "",
        radte_gamma_shape="1",
        radte_gamma_categories="1",
        radte_inference="auto",
        radte_likelihood="auto",
        radte_uncertainty="profile",
        radte_interval_level="0.95",
        radte_rate_sd="0.3",
        radte_maxiter="500",
        radte_seed="1",
        radte_species_intervals_tsv=str(tmp_path / "species_intervals.tsv"),
        radte_max_age="30",
        genetic_code="1",
        input_sequence_mode="cds",
        run_tree_dating="1",
        run_generax="1" if route == "generax" else "0",
        dir_species_tree=str(tmp_path),
        species_tree_basename="dated_species_tree",
        species_tree_pruned=str(tmp_path / "species.nwk"),
        species_tree_generax=str(tmp_path / "generax.nwk"),
        file_og_generax_nhx=str(tmp_path / "gene.nhx"),
        file_og_reconciliation=str(tmp_path / "reconciliation.tsv"),
        file_og_rooted_tree_analysis=str(tmp_path / "gene.nhx"),
        file_og_unrooted_tree_analysis=str(tmp_path / "gene.nhx"),
        file_og_trimmed_aln_analysis=str(tmp_path / "alignment.fa"),
        file_og_dated_tree=str(tmp_path / "out/dated_tree/OG0000001_dated.nwk"),
        file_og_dated_tree_log=str(tmp_path / "out/dated_tree_log/OG0000001_dated.log.txt"),
        file_og_radte_prefix=str(tmp_path / "out/dated_tree_native/OG0000001_radte"),
        species_label_parser="legacy",
        species_label_regex="",
        species_label_map_tsv=str(tmp_path / "species_map.tsv"),
        file_species_genetic_code=str(tmp_path / "absent.tsv"),
        dir_output_active=str(tmp_path / "out"),
        gg_workspace_dir=str(tmp_path),
        gg_support_dir=str(ROOT / "workflow/support"),
        og_id="OG0000001",
        GG_TASK_CPUS="1",
    )
    if use_defaults:
        defaults.update(
            radte_substitution_model="",
            radte_codon_frequencies="",
            radte_kappa="",
            radte_omega="",
            radte_gamma_shape="",
            radte_gamma_categories="",
            radte_rate_sd="",
        )
    if iqtree_model:
        defaults.update(radte_codon_frequencies="", radte_kappa="", radte_omega="", radte_gamma_shape="")
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
    if bootstrap_probe:
        defaults.update(GG_TASK_CPUS="5", radte_bootstrap_workers="2", radte_uncertainty="bootstrap")
        # Stop at the RADTE boundary after the real stage builds the command.
        executable = shutil.which("nwkit")
        assert executable
        probe = tmp_path / "nwkit"
        probe.write_text(
            '#!/usr/bin/env bash\n'
            'if [[ "$1" == radte ]]; then\n'
            '  printf "%s\\n" "$@" "BLAS=$OPENBLAS_NUM_THREADS" "OMP=$OMP_NUM_THREADS"\n'
            '  exit 27\n'
            'fi\n'
            f'exec {shlex.quote(executable)} "$@"\n'
        )
        probe.chmod(0o755)
        env.update(PATH=f"{tmp_path}:{env['PATH']}", OPENBLAS_NUM_THREADS="5", OMP_NUM_THREADS="5")
    defaults.update(overrides or {})
    core = (ROOT / "workflow/core/gg_gene_evolution_core.sh").read_text()
    start = core.index('task="Species-tree-guided divergence time estimation"')
    end = core.index('task="Expression matrix preparation"', start)
    # Only scheduler/reporting are stubbed. NWKIT, seqkit and bundle publication run.
    script = "set -euo pipefail\nsource " + shlex.quote(str(ROOT / "workflow/support/gg_util.sh")) + "\n"
    script += "\n".join(k + "=" + shlex.quote(v) for k, v in defaults.items()) + "\n"
    script += """
disable_if_no_input_file() { :; }
gg_step_start() { :; }
gg_step_skip() { :; }
gg_extract_expected_zip_prefix() { :; }
gg_artifact_prepare_stage() { printf -v "$1" 1; }
gg_artifact_record() {
  if [[ "$2" == *.intervals.tsv.provenance.json ]]; then
    python "${gg_support_dir}/artifact_provenance.py" record "$@"
  else
    printf '%s\\n' "$@" > recorded-provenance.txt
  fi
}
"""
    script += core[core.index("resolve_gene_tree_model() {"):core.index("apply_gene_evolution_input_sequence_mode() {")]
    script += "resolve_gene_tree_model\n"
    script += core[start:end]
    started = time.monotonic()
    result = subprocess.run(
        ["bash", "-c", script],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env=env,
        timeout=300,
    )
    (tmp_path / "stage_wall_seconds.txt").write_text(str(time.monotonic() - started))
    return result


def test_iqtree_bootstrap_divides_the_task_cpu_budget(tmp_path):
    result = _fixture(
        tmp_path, "gy94", "generax", engine="iqtree", iqtree_interface="cli", bootstrap_probe=True
    )
    assert result.returncode == 27, result.stdout + result.stderr
    assert {"--bootstrap-workers=2", "--iqtree-threads=2", "BLAS=1", "OMP=1"}.issubset(
        result.stdout.splitlines()
    )


@pytest.mark.parametrize("model,route", [("gy94", "generax"), ("ecmk07", "generax"), ("ecmrest", "lca")])
def test_native_dating_stage_publishes_complete_codon_bundle(tmp_path, model, route):
    result = _fixture(tmp_path, model, route)
    assert result.returncode == 0, result.stdout + result.stderr
    prefix = tmp_path / "out/dated_tree_native/OG0000001_radte"
    manifest = json.loads(Path(str(prefix) + ".manifest.json").read_text())
    assert "Deprecation warning: use radte_model" in result.stderr
    assert manifest["sequence_model"]["model"] == model
    assert manifest["options"]["backend"] == "native"
    assert manifest["uncertainty"].startswith("conditional-profile")
    assert manifest["method"] in {"sequence-marginal-quadratic", "sequence-empirical-bayes-map"}
    assert (tmp_path / "out/dated_tree/OG0000001_dated.nwk").read_bytes() == Path(
        str(prefix) + ".dated.nwk"
    ).read_bytes()
    assert json.loads((tmp_path / "out/dated_tree_log/OG0000001_dated.log.txt").read_text()) == manifest
    assert Path(str(prefix) + ".pdf").read_bytes().startswith(b"%PDF")
    assert "engine=nwkit-native-sequence-v1" in (tmp_path / "recorded-provenance.txt").read_text()
    import pandas as pd

    species = pd.read_csv(str(prefix) + ".species.tsv", sep="\t")
    root = species[species.node == "Root"].iloc[0]
    assert root.age == root.age_min == root.age_max == 10


def _interval_tree(tmp_path):
    path = tmp_path / "mcmctree_main/mcmctree_95CI.nhx"
    path.parent.mkdir()
    # Extra species above and below the surviving split, and reversed child order.
    path.write_text("((B:10,(X:5,A:5):5[&&NHX:age_ci_low=4:age_ci_high=6:age_ci_kind=HPD:age_ci_level=0.95])"
                    ":10[&&NHX:age_ci_low=7:age_ci_high=13:age_ci_kind=HPD:age_ci_level=0.95],"
                    "C:20)[&&NHX:age_ci_low=18:age_ci_high=22:age_ci_kind=HPD:age_ci_level=0.95];")
    return path


def test_auto_species_intervals_follow_retained_split_and_reuse_projection(tmp_path):
    import pandas as pd

    source = _interval_tree(tmp_path)
    options = {"radte_species_intervals_tsv": "auto"}
    result = _fixture(tmp_path, "gy94", "lca", use_defaults=True, overrides=options)
    assert result.returncode == 0, result.stdout + result.stderr
    output = tmp_path / "out/dated_tree_native/OG0000001_radte.species.tsv"
    species = pd.read_csv(output, sep="\t")
    root = species.loc[species.node == "Root"].iloc[0]
    assert root.age == root.age_min == root.age_max == 10
    assert root.input_interval_lower == 7 and root.input_interval_upper == 13
    assert root.input_interval_level == 0.95 and root.input_interval_kind == "hpd"
    assert root.input_interval_source == "MCMCtree"
    cache = tmp_path / "species.intervals.tsv"
    assert f"species_intervals={cache}" in (tmp_path / "recorded-provenance.txt").read_text()
    original = cache.read_bytes()
    modified = cache.stat().st_mtime_ns

    def probe():
        return _fixture(tmp_path, "gy94", "generax", bootstrap_probe=True, overrides=options)

    result = probe()
    assert result.returncode == 27, result.stdout + result.stderr
    assert f"--species-node-intervals-tsv={cache}" in result.stdout.splitlines()
    assert cache.stat().st_mtime_ns == modified
    source.write_text("(A:11,B:11);")
    result = probe()
    assert result.returncode != 27 and "ages disagree" in result.stderr
    assert cache.read_bytes() == original
    (tmp_path / "mcmctree_95CI.nhx").write_text("(A:10,B:10)[&&NHX:age_ci_low=9:age_ci_high=11:age_ci_kind=equal-tail:age_ci_level=0.9];")
    result = probe()
    assert result.returncode == 27, result.stdout + result.stderr
    assert "\t9\t11\t0.9\tcredible\tMCMCtree" in cache.read_text()


@pytest.mark.parametrize("setting", ["auto", "none", "explicit"])
def test_species_interval_overrides_and_no_evidence(tmp_path, setting):
    if setting != "auto":
        _interval_tree(tmp_path).write_text("invalid tree")
    explicit = tmp_path / "species_intervals.tsv"
    options = {"radte_species_intervals_tsv": str(explicit) if setting == "explicit" else setting}
    result = _fixture(tmp_path, "gy94", "lca", bootstrap_probe=True, overrides=options)
    assert result.returncode == 27, result.stdout + result.stderr
    flags = [v for v in result.stdout.splitlines() if v.startswith("--species-node-intervals-tsv=")]
    assert flags == ([f"--species-node-intervals-tsv={explicit}"] if setting == "explicit" else [])
    assert not (tmp_path / "species.intervals.tsv").exists()


@pytest.mark.parametrize("tree, error", [
    ("((C:5,A:5):5,B:10);", "splits disagree"),
    ("(A:10,B:10);", "missing retained species"),
    ("((A:5,B:5):5,C:10)[&&NHX:age_ci_high=11];", "require low"),
])
def test_species_interval_projection_rejects_unmatched_evidence(tmp_path, tree, error):
    from nwkit.util import read_tree

    from workflow.support.radte_species_intervals import project_intervals

    source, target = tmp_path / "mcmc.nhx", tmp_path / "pruned.nwk"
    source.write_text(tree)
    target.write_text("((A:5,B:5)AB:5,C:10)R;")
    with pytest.raises(ValueError, match=error):
        list(project_intervals(read_tree(str(source), "auto", True), read_tree(str(target), "auto", True)))


def test_failed_codon_dating_keeps_previous_results(tmp_path):
    old = tmp_path / "out/dated_tree/OG0000001_dated.nwk"
    old.parent.mkdir(parents=True)
    old.write_text("previous validated tree")
    result = _fixture(tmp_path, "gy94", "generax", bad_codon=True)
    assert result.returncode != 0
    assert "Stop codon" in result.stdout + result.stderr
    assert old.read_text() == "previous validated tree"
    assert not (tmp_path / "recorded-provenance.txt").exists()


def _assert_profile_output_contract(prefix, manifest):
    import pandas as pd

    nodes = pd.read_csv(str(prefix) + ".nodes.tsv", sep="\t")
    if manifest["log_rate_sd"] == 0:
        # A boundary optimum cannot be reported as a regular profile interval.
        assert manifest["uncertainty"] == "unavailable-strict-clock-limit"
        assert "estimated_rate_variance_at_zero_boundary" in manifest["diagnostics"]
        assert nodes[["interval_lower", "interval_upper"]].isna().all().all()
    else:
        assert manifest["uncertainty"].startswith("conditional-profile")


def test_default_cds_model_estimates_nuisance_parameters(tmp_path):
    result = _fixture(tmp_path, "gy94", "generax", use_defaults=True)
    assert result.returncode == 0, result.stdout + result.stderr
    manifest = json.loads((tmp_path / "out/dated_tree_native/OG0000001_radte.manifest.json").read_text())
    assert "deprecat" not in result.stderr.lower()
    assert manifest["options"]["model"] == "GTR+R4"
    assert manifest["options"]["genetic_code"] is None
    model = manifest["sequence_model"]
    assert model["model"] == "gtr"
    assert model["prefit"]["status"] == "estimated-unclocked-conditional-model"
    assert model["free_rate_estimated"] and model["rate_categories"] == 4
    assert len(model["exchangeabilities"]) == 6
    assert "substitution_model=GTR+R4" in (tmp_path / "recorded-provenance.txt").read_text()
    assert manifest["options"]["uncertainty"] == "profile"
    assert manifest["options"]["interval_level"] == 0.95
    _assert_profile_output_contract(tmp_path / "out/dated_tree_native/OG0000001_radte", manifest)


def test_explicit_previous_cds_model_estimates_codon_parameters(tmp_path):
    result = _fixture(tmp_path, "gy94", "generax", use_defaults=True, overrides=dict(radte_model="GY+F3X4+G4"))
    assert result.returncode == 0, result.stdout + result.stderr
    manifest = json.loads((tmp_path / "out/dated_tree_native/OG0000001_radte.manifest.json").read_text())
    assert "deprecat" not in result.stderr.lower()
    assert manifest["options"]["model"] == "GY+F3X4+G4"
    model = manifest["sequence_model"]
    assert model["model"] == "gy94"
    assert model["codon_frequencies"] == "f3x4"
    assert model["prefit"]["status"] == "estimated-unclocked-conditional-model"
    assert model["kappa"] > 0 and model["omega"] > 0 and model["gamma_shape"] > 0
    assert model["alignment_codon_sites"] == 150
    assert manifest["options"]["uncertainty"] == "profile"
    assert manifest["options"]["interval_level"] == 0.95
    _assert_profile_output_contract(tmp_path / "out/dated_tree_native/OG0000001_radte", manifest)
    if manifest["log_rate_sd"] > 0:
        assert "profile_quadratic_failed_validation_refitted_exact" in manifest["diagnostics"]


@pytest.mark.parametrize("iqtree_model", ["", "GY+F3X4+R4"])
def test_iqtree_stage_retains_profile_and_species_age_contract(tmp_path, iqtree_model):
    result = _fixture(tmp_path, "gy94", "generax", engine="iqtree", iqtree_model=iqtree_model, use_defaults=not iqtree_model, iqtree_interface="cli")
    assert result.returncode == 0, result.stdout + result.stderr
    prefix = tmp_path / "out/dated_tree_native/OG0000001_radte"
    manifest = json.loads(Path(str(prefix) + ".manifest.json").read_text())
    assert manifest["sequence_model"]["engine"] == "iqtree"
    assert manifest["sequence_model"]["iqtree_interface"] == "standard-cli-iq2mc"
    frozen = manifest["sequence_model"]["frozen_model"]
    assert frozen.startswith("GY{" if iqtree_model else "GTR{")
    assert "+R4{" in frozen
    _assert_profile_output_contract(tmp_path / "out/dated_tree_native/OG0000001_radte", manifest)
    assert manifest["options"]["backend"] == "native"
    assert manifest["options"]["sequence_engine"] == "iqtree"
    assert Path(str(prefix) + ".pdf").read_bytes().startswith(b"%PDF")
    assert "engine=nwkit-iqtree-sequence-v1" in (tmp_path / "recorded-provenance.txt").read_text()
    import pandas as pd

    species = pd.read_csv(str(prefix) + ".species.tsv", sep="\t")
    root = species[species.node == "Root"].iloc[0]
    assert root.age == root.age_min == root.age_max == 10


@pytest.mark.parametrize("iqtree_model", ["", "GY+F3X4+R4"])
def test_external_iqtree_library_stage_preserves_outputs_and_provenance(tmp_path, iqtree_model):
    from nwkit.iqtree_library import find_worker

    if find_worker() is None:
        pytest.skip("External IQ-TREE library worker is not installed")
    result = _fixture(tmp_path, "gy94", "generax", engine="iqtree", iqtree_model=iqtree_model, use_defaults=not iqtree_model, iqtree_interface="library")
    assert result.returncode == 0, result.stdout + result.stderr
    prefix = tmp_path / "out/dated_tree_native/OG0000001_radte"
    manifest = json.loads(Path(str(prefix) + ".manifest.json").read_text())
    assert manifest["sequence_model"]["iqtree_interface"] == "library-worker-v1"
    assert manifest["sequence_model"]["model"] == (iqtree_model or "GTR+R4")
    library = manifest["sequence_model"]["iqtree_library"]
    assert len(library["library_sha256"]) == len(library["worker_sha256"]) == 64
    _assert_profile_output_contract(tmp_path / "out/dated_tree_native/OG0000001_radte", manifest)
    assert Path(str(prefix) + ".pdf").read_bytes().startswith(b"%PDF")
    provenance = (tmp_path / "recorded-provenance.txt").read_text()
    assert "iqtree_interface=library" in provenance
    assert library["library_sha256"] in provenance
    import pandas as pd

    species = pd.read_csv(str(prefix) + ".species.tsv", sep="\t")
    root = species[species.node == "Root"].iloc[0]
    assert root.age == root.age_min == root.age_max == 10


@pytest.mark.parametrize("setting", ["radte_kappa", "radte_omega", "radte_gamma_shape"])
def test_auto_with_fixed_native_codon_or_gamma_parameter_keeps_previous_model(tmp_path, setting):
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True, bootstrap_probe=True, overrides={setting: "0.5"},
    )
    assert result.returncode == 27, result.stdout + result.stderr
    flag = setting.removeprefix("radte_").replace("_", "-")
    assert {"--model=GY+F3X4+G4", "--genetic-code=1", f"--{flag}=0.5"}.issubset(result.stdout.splitlines())


def test_deprecated_auto_selects_original_cds_defaults(tmp_path):
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True, bootstrap_probe=True,
        overrides=dict(radte_substitution_model="auto"),
    )
    assert result.returncode == 27, result.stdout + result.stderr
    assert "Deprecation warning: use radte_model" in result.stderr
    assert {"--substitution-model=gy94", "--gamma-categories=4"}.issubset(result.stdout.splitlines())


@pytest.mark.parametrize("model", ["GY+F3X4+R4", "GTR+R4"])
def test_complete_model_native_free_rate(tmp_path, model):
    result = _fixture(
        tmp_path, "gy94", "lca", use_defaults=True,
        overrides=dict(radte_model=model, radte_uncertainty="none", radte_likelihood="exact",
                       GG_TASK_CPUS="2", radte_sequence_threads="8", radte_rate_sd="0.3"),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "deprecat" not in result.stderr.lower()
    manifest = json.loads((tmp_path / "out/dated_tree_native/OG0000001_radte.manifest.json").read_text())
    assert manifest["options"]["model"] == model
    assert manifest["options"]["sequence_threads"] == 2
    assert manifest["options"]["genetic_code"] == (1 if model.startswith("GY") else None)
    sequence = manifest["sequence_model"]
    assert sequence["model"] == ("gy94" if model.startswith("GY") else "gtr")
    assert sequence["free_rate_estimated"] and sequence["rate_categories"] == 4
    assert f"substitution_model={model}" in (tmp_path / "recorded-provenance.txt").read_text()


@pytest.mark.parametrize("engine,model,mode,expected", [
    ("native", "auto", "protein", "LG+R4"),
    ("iqtree", "auto", "protein", "LG+R4"),
    ("native", "LG+G4", "protein", "LG+G4"),
    ("native", "GY+R4", "cds", "GY+R4"),
    ("iqtree", "GY+F3X4+R4", "cds", "GY+F3X4+R4"),
    ("native", "GTR", "cds", "GTR"),
])
def test_complete_model_budget_and_forwarding(tmp_path, engine, model, mode, expected):
    result = _fixture(
        tmp_path, "gy94", "generax", engine=engine, iqtree_interface="cli",
        use_defaults=True, bootstrap_probe=True,
        overrides=dict(radte_model=model, input_sequence_mode=mode),
    )
    assert result.returncode == 27, result.stdout + result.stderr
    flags = result.stdout.splitlines()
    threads = "--iqtree-threads=2" if engine == "iqtree" else "--sequence-threads=2"
    assert {f"--model={expected}", "--bootstrap-workers=2", threads, "BLAS=1", "OMP=1"}.issubset(flags)
    assert not any(f.startswith(("--substitution-model", "--iqtree-model", "--gamma-categories", "--codon-frequencies")) for f in flags)
    assert ("--genetic-code=1" in flags) == expected.startswith("GY")


@pytest.mark.parametrize("settings,message", [
    (dict(radte_gamma_categories="4"), "Do not combine radte_model"),
    (dict(radte_sequence_threads="0"), "radte_sequence_threads must be"),
    (dict(genetic_code="2"), "genetic code 1"),
])
def test_invalid_complete_model_settings_stop_before_dating(tmp_path, settings, message):
    result = _fixture(
        tmp_path, "gy94", "lca", use_defaults=True, bootstrap_probe=True,
        overrides=dict(radte_model="GY+F3X4+R4", **settings),
    )
    assert result.returncode not in (0, 27)
    assert message in result.stderr
    assert not (tmp_path / "recorded-provenance.txt").exists()


@pytest.mark.parametrize("source", ["auto", "iqtree", "generax", "none"])
@pytest.mark.parametrize("mode", ["cds", "protein"])
def test_native_model_initialization(tmp_path, source, mode):
    iq_start = "GTR{1,2,1,1,3}+F+R4{0.2,0.1,0.3,0.6,0.3,1,0.2,2.5}"
    gene_start = "GTR{2,4,2,2,4,2}+F+R4{0.25,0.2,0.25,0.6,0.25,1,0.25,2.2}"
    if mode == "protein":
        iq_start = "LG+" + iq_start.split("+F+")[1]
        gene_start = "LG+" + gene_start.split("+F+")[1]
    path = tmp_path / "gene.nhx.model"
    path.write_text(gene_start + "\n")
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True,
        overrides=dict(input_sequence_mode=mode, radte_initial_model=source, iqtree_start_model=iq_start,
                       generax_model_file=str(path), radte_uncertainty="none",
                       radte_likelihood="exact", radte_maxiter="1000"),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    prefix = tmp_path / "out/dated_tree_native/OG0000001_radte"
    manifest = json.loads(Path(str(prefix) + ".manifest.json").read_text())
    expected = dict(none=None, iqtree=iq_start, auto=iq_start, generax=gene_start)[source]
    assert manifest["options"]["model"] == ("LG+R4" if mode == "protein" else "GTR+R4")
    assert manifest["options"]["initial_model"] == expected
    assert manifest["sequence_model"]["free_rate_estimated"]
    assert manifest["sequence_model"]["prefit"]["starts"] == 2
    provenance = (tmp_path / "recorded-provenance.txt").read_text().splitlines()
    if expected is None:
        assert not any(line.startswith("initial_model") for line in provenance)
    else:
        resolved = "iqtree" if source == "auto" else source
        assert f"initial_model_source={resolved}" in provenance
        assert f"initial_model={expected}" in provenance


@pytest.mark.parametrize("options", [
    dict(radte_initial_model="iqtree"),
    dict(radte_initial_model="generax"),
    dict(radte_initial_model="iqtree", iqtree_start_model="unusable", radte_model="GTR+G4"),
    dict(radte_initial_model="unknown"),
])
def test_required_initial_model_rejects_missing_or_incompatible_estimates(tmp_path, options):
    result = _fixture(tmp_path, "gy94", "lca", use_defaults=True, overrides=options)
    assert result.returncode != 0 and "radte_initial_model" in result.stderr
    assert not (tmp_path / "recorded-provenance.txt").exists()

def test_protein_fixed_gamma_keeps_gamma_and_skips_freerate_start(tmp_path):
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True, bootstrap_probe=True,
        overrides=dict(input_sequence_mode="protein", radte_gamma_shape="0.5",
                       iqtree_start_model="LG+R4{0.1,0.5,0.2,0.9,0.3,1,0.4,1.5}"),
    )
    assert result.returncode == 27, result.stdout + result.stderr
    assert {"--model=LG+G4", "--gamma-shape=0.5"}.issubset(result.stdout.splitlines())
    assert "--initial-model" not in result.stdout


@pytest.mark.parametrize("mode,model,source,start", [
    ("cds", "GTR+R5", "auto", "GTR{1,2,1,1,3}+F+R5{1,0.2,1,0.5,1,1,1,1.3,1,2}"),
    ("protein", "LG+R6", "generax", "LG+R6{1,0.2,1,0.5,1,0.8,1,1,1,1.5,1,2}"),
    ("cds", "GTR+G4", "generax", "GTR{2,4,2,2,4,2}+F+G4{0.25}"),
    ("protein", "LG+G5", "auto", "LG+G5{0.25}"),
])
def test_shared_model_reaches_native_dating(tmp_path, mode, model, source, start):
    path = tmp_path / "gene.nhx.model"
    path.write_text(start + "\n")
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True,
        overrides=dict(input_sequence_mode=mode, gene_tree_model=model,
                       radte_initial_model=source, iqtree_start_model=start if source == "auto" else "",
                       generax_model_file=str(path), radte_uncertainty="none",
                       radte_likelihood="exact", radte_maxiter="1000"),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    prefix = tmp_path / "out/dated_tree_native/OG0000001_radte"
    manifest = json.loads(Path(str(prefix) + ".manifest.json").read_text())
    assert manifest["options"]["model"] == model
    assert manifest["options"]["initial_model"] == start
    fit = manifest["sequence_model"]
    assert fit["rate_categories"] == int(model[-1])
    if "+G" in model:
        assert fit["gamma_shape"] != pytest.approx(0.25)
        assert fit["prefit"]["starts"] == 1
    else:
        assert fit["free_rate_estimated"] and fit["prefit"]["starts"] == 2


@pytest.mark.parametrize("tree,dating,alpha,expected", [
    ("GTR+R6", "GTR+R5", "", "GTR+R5"),
    ("GTR+G4", "GTR+R4", "", "GTR+R4"),
    ("GTR+G5", "auto", "0.4", "GTR+G5"),
    ("GTR+I+R5", "auto", "", "GTR+I+R5"),
    ("LG+R6", "auto", "", "GTR+R4"),  # translated CDS tree
])
def test_auto_skips_incompatible_start(tmp_path, tree, dating, alpha, expected):
    result = _fixture(
        tmp_path, "gy94", "generax", use_defaults=True, bootstrap_probe=True,
        overrides=dict(gene_tree_model=tree, radte_model=dating, radte_gamma_shape=alpha,
                       iqtree_start_model="incompatible"),
    )
    assert result.returncode == 27, result.stdout + result.stderr
    assert f"--model={expected}" in result.stdout.splitlines()
    assert "--initial-model" not in result.stdout
