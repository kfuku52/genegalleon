"""Run the opt-in search on prepared matrices and complete foreground traits."""

import csv
import hashlib
import json
import subprocess
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from workflow.demo import dataset
from workflow.support import orthogroup_copy_number_convergence as cli
from workflow.support.species_trait_schema import schema_path, schema_payload

pytestmark = [pytest.mark.runtime, pytest.mark.integration]
SCRIPT = Path(cli.__file__)
MATRIX = "orthogroup_copy_number.tsv"


def arguments(root, *options):
    return [
        "--tree",
        str(root / "tree.nwk"),
        "--copy-number",
        str(root / MATRIX),
        "--traits",
        str(root / "traits.tsv"),
        "--trait",
        "status",
        "--outdir",
        str(root / "out"),
        *options,
    ]


def invoke(root, *options):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), *arguments(root, *options)], cwd=root, capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
    return {path.stem: dataset.table(path) for path in (root / "out").glob("*.tsv")}


def snapshot(root):
    return {p.name: p.read_bytes() for p in (root / "out").iterdir()}


def source_audit(path, genomes, transcriptomes, positive_genomes, positive_transcriptomes):
    return dict(
        null_model="conditional_binary_ctmc_by_source",
        quality_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        genome_tips=str(genomes),
        transcriptome_tips=str(transcriptomes),
        positive_genome_tips=str(positive_genomes),
        positive_transcriptome_tips=str(positive_transcriptomes),
    )


def test_prepared_matrix_five_six_and_replay(tmp_path):
    root = tmp_path / "panel"
    dataset.convergence_panel(root)
    trait = root / "traits.tsv"
    schema_path(trait).write_bytes(schema_payload(trait.read_bytes(), {"status": "binary"}))
    flags = ("--support-sizes", "5,6", "--replicates", "9999", "--seed", "17")
    tables = invoke(root, *flags)
    assert set(tables) == {"foreground", "stem_changes", "components", "randomization", "results"}
    rows = tables["results"]
    assert [r["Orthogroup"] for r in rows] == ["001", "1", "full", "mixed", "NA", "NULL", "nan", "neutral"]
    results = {r["Orthogroup"]: r for r in rows}
    assert len(tables["components"]) == 4 * len(rows)
    assert len(tables["stem_changes"]) == 10 * len(rows)
    assert [json.loads(r["descendant_tips"]) for r in tables["foreground"]] == [[f"F{i:02d}"] for i in range(1, 11)]
    (settings,) = tables["randomization"]
    assert settings["positive_tips"] == settings["foreground_clades"] == "10"
    assert settings["support_rule"] == "wagner"
    assert settings["seed"] == "17" and settings["replicates"] == "9999" and settings["support_sizes"] == "5,6"
    assert settings["schema_sha256"] == hashlib.sha256(schema_path(trait).read_bytes()).hexdigest()
    assert 1 < int(settings["distinct_null_patterns"]) <= 9999
    assert float(settings["p_floor"]) == (1 + int(settings["null_matches_observed"])) / 10000
    for row in rows:
        winners = json.loads(row["winners"])
        assert len(winners) == int(row["n_best"])
        assert winners == [
            {
                "direction": c["direction"],
                "k": int(c["k"]),
                "supported_ids": list(map(int, c["supported_ids"].split(","))),
            }
            for c in tables["components"]
            if c["Orthogroup"] == row["Orthogroup"] and c["is_best"] == "1"
        ]
    for name, direction, k, members, copies in (
        ("001", "increase", "5", "1,3,6,7,10", 15),
        ("1", "decrease", "6", "2,3,4,6,8,9", 0),
    ):
        row = results[name]
        assert row["direction"] == direction and k in row["best_k"].split(",")
        assert 0 < float(row["min_p"]) <= float(row["p"]) <= float(row["bh"]) < 0.05
        (hit,) = [
            r for r in tables["components"] if r["Orthogroup"] == name and r["direction"] == direction and r["k"] == k
        ]
        assert hit["supported_ids"] == members and hit["n_supported"] == k and hit["is_best"] == "1"
        assert float(hit["p_component"]) == int(hit["tail_count"]) / 10000
        assert 0 <= float(hit["null_mean"]) < float(hit["statistic"]) <= 1
        support = [
            r for r in tables["stem_changes"] if r["Orthogroup"] == name and r["lineage_id"] in members.split(",")
        ]
        assert len(support) == int(k)
        sign = 1 if direction == "increase" else -1
        assert all(
            json.loads(r["descendant_counts"]) == [copies] and sign * float(r["delta_log1p"]) > 0 for r in support
        )
        assert all(int(r["parsimony_gap"]) == copies - 3 and r["raw_score"] == r["score"] for r in support)
        assert min(sign * float(r["score"]) for r in support) == float(hit["statistic"])
    assert results["mixed"]["n_increase"] == results["mixed"]["n_decrease"] == "5"
    assert all(float(r["statistic"]) == 0 for r in tables["components"] if r["Orthogroup"] == "mixed" and r["k"] == "6")
    assert results["NA"]["direction"] == "none" and results["NA"]["best_k"] == ""
    assert results["NA"]["status"] == "no_support" and float(results["NA"]["p"]) == 1
    assert results["NULL"]["n_increase"] == "1"
    assert results["NULL"]["n_decrease"] == "0"
    assert all(float(results[og]["p"]) > 0.05 for og in ("NULL", "nan", "neutral"))
    # Independent step-up adjustment over all OGs, including the constant.
    ordered = sorted(rows, key=lambda r: float(r["p"]))
    n = len(ordered)
    bh = np.minimum.accumulate([float(r["p"]) * n / i for i, r in enumerate(ordered, 1)][::-1])[::-1]
    np.testing.assert_allclose([float(r["bh"]) for r in ordered], np.minimum(1, bh))
    np.testing.assert_allclose(
        [float(r["by"]) for r in ordered], np.minimum(1, bh * sum(1 / i for i in range(1, n + 1)))
    )
    saved = snapshot(root)
    invoke(root, *flags)
    assert snapshot(root) == saved
    quality = root / "quality.tsv"
    matched = invoke(root, *flags, "--quality", str(quality))
    assert matched.keys() == tables.keys()
    assert matched["foreground"] == tables["foreground"] and matched["stem_changes"] == tables["stem_changes"]
    assert all(matched[key][0].keys() == tables[key][0].keys() for key in tables if key != "randomization")
    (audit,) = matched["randomization"]
    fields = source_audit(quality, 34, 6, 4, 6)
    assert audit.keys() == settings.keys() | fields.keys()
    assert fields.items() <= audit.items()
    assert int(audit["distinct_null_patterns"]) > 1
    losses = matched["results"][1]
    assert losses["Orthogroup"] == "1" and losses["status"] == "uninformative"
    assert float(losses["p"]) == float(losses["bh"]) == float(losses["by"]) == 1
    assert losses["direction"] == "none" and losses["n_decrease"] == "6"
    saved = snapshot(root)
    invoke(root, *flags, "--quality", str(quality))
    assert snapshot(root) == saved
    broader = invoke(root, "--min-support", "5", "--replicates", "9999", "--seed", "17")
    assert broader["randomization"][0]["support_sizes"] == "5,6,7,8,9,10"
    (full,) = [
        r
        for r in broader["components"]
        if r["Orthogroup"] == "full" and r["direction"] == "increase" and r["k"] == "10"
    ]
    assert full["is_best"] == "1" and full["n_supported"] == "10"
    assert broader["results"][2]["direction"] == "increase" and float(broader["results"][2]["p"]) < 0.01


@pytest.mark.parametrize("by_source", [False, True])
@pytest.mark.parametrize(
    "options,minimum,adjustment,alpha",
    [((), 2, "bh", 0.05), (("--min-support", "5", "--support-rule", "brownian"), 5, "by", 0.1)],
)
def test_auto_panel_matches_same_manual_scan_and_selects_largest_size(
    tmp_path, options, minimum, adjustment, alpha, by_source
):
    root = tmp_path / "panel"
    dataset.convergence_panel(root)
    quality = ("--quality", str(root / "quality.tsv")) if by_source else ()
    flags = (*options, *quality, "--replicates", "9999", "--seed", "17")
    manual = invoke(root, *flags)
    controls = () if not options else ("--auto-alpha", str(alpha), "--auto-adjustment", adjustment)
    auto = invoke(root, *flags, "--support-sizes", "auto", *controls)
    assert set(auto) == set(manual)
    assert auto["foreground"] == manual["foreground"] and auto["stem_changes"] == manual["stem_changes"]
    (settings,) = auto["randomization"]
    assert settings["support_sizes"] == ",".join(map(str, range(minimum, 11)))
    assert settings["support_mode"] == "auto" and settings["auto_adjustment"] == adjustment
    assert float(settings["auto_alpha"]) == alpha
    extra = {"support_mode", "auto_adjustment", "auto_alpha", "auto_cutoff"}
    assert settings.keys() - manual["randomization"][0].keys() == extra
    assert {k: v for k, v in settings.items() if k not in extra} == manual["randomization"][0]

    ordered = sorted(float(r["p"]) for r in manual["results"])
    m = len(ordered)
    correction = 1 if adjustment == "bh" else sum(1 / i for i in range(1, m + 1))
    thresholds = [alpha * i / (m * correction) for i in range(1, m + 1)]
    cutoff = max((t for p, t in zip(ordered, thresholds, strict=True) if p <= t), default=0)
    assert float(settings["auto_cutoff"]) == pytest.approx(cutoff)
    assert len(auto["components"]) == m * 2 * (11 - minimum)
    for old, new in zip(manual["components"], auto["components"], strict=True):
        assert new.keys() - old.keys() == {"p_component_calibrated"}
        assert all(new[key] == value for key, value in old.items() if key != "is_best")
        assert float(new["p_component"]) <= float(new["p_component_calibrated"]) <= 1

    for old, new in zip(manual["results"], auto["results"], strict=True):
        assert new.keys() - old.keys() == {"selected_p"}
        assert all(new[k] == v for k, v in old.items() if k not in {"direction", "best_k", "winners", "n_best"})
        parts = [c for c in auto["components"] if c["Orthogroup"] == new["Orthogroup"]]
        assert min(float(c["p_component_calibrated"]) for c in parts) == float(new["p"])
        passing = [c for c in parts if float(c["p_component_calibrated"]) <= cutoff]
        k = max((int(c["k"]) for c in passing), default=None)
        selected = [c for c in passing if int(c["k"]) == k]
        assert [c for c in parts if c["is_best"] == "1"] == selected
        assert new["best_k"] == (str(k) if k else "")
        assert new["n_best"] == str(len(selected))
        assert json.loads(new["winners"]) == [
            {"direction": c["direction"], "k": k, "supported_ids": list(map(int, c["supported_ids"].split(",")))}
            for c in selected
        ]
        if selected:
            assert float(new["selected_p"]) == min(float(c["p_component_calibrated"]) for c in selected)
            assert new["direction"] == ("both" if len(selected) == 2 else selected[0]["direction"])
        else:
            assert new["direction"] == "none" and new["selected_p"] == ""

    if by_source:
        assert settings["null_model"] == "conditional_binary_ctmc_by_source"
        assert auto["results"][1]["status"] == "uninformative" and auto["results"][1]["selected_p"] == ""
        assert auto["results"][2]["direction"] == "increase" and auto["results"][2]["best_k"] == "10"
    elif minimum == 2:
        rows = {r["Orthogroup"]: (r["direction"], r["best_k"]) for r in auto["results"]}
        assert rows == {
            "001": ("increase", "5"),
            "1": ("decrease", "6"),
            "full": ("increase", "10"),
            "mixed": ("both", "5"),
            **dict.fromkeys(("NA", "NULL", "nan", "neutral"), ("none", "")),
        }


def test_auto_reports_ten_even_when_smaller_subsets_have_stronger_evidence(tmp_path, monkeypatch):
    root = tmp_path / "panel"
    dataset.convergence_panel(root)
    # Each quartet has a strong and a weak gain on different sister pairs.
    # Mirror their positions between the two identical halves of the tree
    # so all ten weak gains together match the observed weakest score.
    species = [f"{letter}{i:02d}" for i in range(1, 11) for letter in "FBCD"]
    counts = [v for i in range(10) for v in ((31, 3, 15, 3) if i < 5 else (15, 3, 31, 3))]
    dataset.write_table(root / MATRIX, ["Orthogroup", *species], [["mirror", *counts]])

    def fixed_draws(tree, target, replicates, seed):
        assert target == (10, 10) and replicates == 99
        weak = [tree.names.index(f"C{i:02d}" if i <= 5 else f"F{i:02d}") for i in range(1, 11)]
        background = [tree.names.index(f"B{i:02d}") for i in range(1, 11)]
        return np.array([weak] * 3 + [background] * 96)

    monkeypatch.setattr(cli, "simulate_stems", fixed_draws)
    cli.main(arguments(root, "--support-sizes", "auto", "--replicates", "99"))
    (result,) = dataset.table(root / "out/results.tsv")
    assert float(result["min_p"]) == float(result["p"]) == float(result["bh"]) == 0.01
    assert result["best_k"] == "10" and float(result["selected_p"]) == 0.04
    assert json.loads(result["winners"]) == [{"direction": "increase", "k": 10, "supported_ids": list(range(1, 11))}]
    parts = dataset.table(root / "out/components.tsv")
    (selected,) = [c for c in parts if c["is_best"] == "1"]
    assert selected["k"] == "10" and float(selected["p_component_calibrated"]) == 0.04
    assert any(int(c["k"]) < 10 and float(c["p_component_calibrated"]) == 0.01 for c in parts)


def test_background_gains_cannot_supply_foreground_decreases(tmp_path):
    # Balanced 64-tip tree with unit lengths. None of the six outliers
    # belongs to a positive pair, but smoothing affects all ten pair stems.
    tips = [f"S{i:02d}" for i in range(64)]
    nodes = tips
    while len(nodes) > 1:
        nodes = [f"({nodes[i]}:1,{nodes[i + 1]}:1)" for i in range(0, len(nodes), 2)]
    dataset.write(tmp_path / "tree.nwk", nodes[0] + ";\n")
    starts = (0, 8, 12, 20, 24, 32, 40, 44, 52, 60)
    positive = {j for i in starts for j in (i, i + 1)}
    dataset.write_table(
        tmp_path / "traits.tsv", ["species", "status"], [[tip, int(i in positive)] for i, tip in enumerate(tips)]
    )
    gains = {
        "background": {2, 10, 14, 26, 34, 62},
        "single": {2},
        "paired": {j for i in starts[::2] for j in (i, i + 1)},
    }
    dataset.write_table(
        tmp_path / MATRIX,
        ["Orthogroup", *tips],
        [[og, *(16 if i in changed else 4 for i in range(64))] for og, changed in gains.items()],
    )
    flags = ("--support-sizes", "5,6", "--replicates", "19999", "--seed", "271828")
    screened = invoke(tmp_path, *flags)
    sensitivity = invoke(tmp_path, *flags, "--support-rule", "brownian")
    assert screened["randomization"][0]["support_rule"] == "wagner"
    assert sensitivity["randomization"][0]["support_rule"] == "brownian"
    assert [json.loads(r["descendant_tips"]) for r in screened["foreground"]] == [tips[i : i + 2] for i in starts]
    for row in screened["results"][:2]:
        assert row["status"] == "no_support" and row["direction"] == "none"
        assert row["n_increase"] == row["n_decrease"] == "0" and row["winners"] == "[]"
        assert float(row["p"]) == float(row["min_p"]) == 1
    for stem, other in zip(screened["stem_changes"], sensitivity["stem_changes"], strict=True):
        assert stem["raw_score"] == other["raw_score"] == other["score"]
        assert stem["parsimony_gap"] == other["parsimony_gap"]
        if stem["Orthogroup"] != "paired":
            assert json.loads(stem["descendant_counts"]) == [4, 4]
            assert float(stem["raw_score"]) < 0 and int(stem["parsimony_gap"]) == float(stem["score"]) == 0
    # This includes simulated stems outside the observed foreground.
    assert all(float(c["null_mean"]) == 0 for c in screened["components"] if c["direction"] == "decrease")
    assert any(float(c["null_mean"]) > 0 for c in sensitivity["components"] if c["direction"] == "decrease")
    control = sensitivity["results"][0]
    assert control["n_decrease"] == "10" and control["direction"] == "decrease" and float(control["p"]) < 0.01
    paired = screened["results"][2]
    assert float(paired["p"]) < 0.01 and paired["n_increase"] == "5"
    assert json.loads(paired["winners"]) == [{"direction": "increase", "k": 5, "supported_ids": [1, 3, 5, 7, 9]}]


@pytest.fixture
def small(tmp_path):
    (tmp_path / "tree.nwk").write_text("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);\n")
    (tmp_path / MATRIX).write_text(
        "Orthogroup\ta\tb\tc\td\te\tf\tg\th\n001\t9\t2\t9\t2\t9\t2\t9\t2\n1\t1\t1\t1\t1\t1\t1\t1\t1\n"
    )
    (tmp_path / "traits.tsv").write_text("species\tstatus\na\t1\nb\t0\nc\t1\nd\t0\ne\t1\nf\t0\ng\t1\nh\t0\n")
    return tmp_path


def write_quality(root, transcriptomes):
    path = root / "quality.tsv"
    dataset.write_table(
        path,
        ["taxon", "source_type"],
        [[name, "transcriptome" if name in transcriptomes else "genome"] for name in "abcdefgh"],
    )
    return path


@pytest.mark.parametrize("transcriptomes", ["", "abcdefgh"])
def test_single_source_keeps_seeded_outputs_and_extends_only_the_audit(small, transcriptomes):
    quality = write_quality(small, transcriptomes)
    flags = ("--support-sizes", "auto", "--min-support", "3", "--replicates", "999", "--seed", "88")
    cli.main(arguments(small, *flags))
    original = snapshot(small)
    audit = small / "out/randomization.tsv"
    (baseline,) = dataset.table(audit)
    assert baseline["null_model"] == "conditional_binary_ctmc"
    cli.main(arguments(small, *flags, "--quality", str(quality)))
    matched = snapshot(small)
    assert matched.pop(audit.name) != original.pop(audit.name)
    assert matched == original
    counts = (0, 8, 0, 4) if transcriptomes else (8, 0, 4, 0)
    assert dataset.table(audit) == [baseline | source_audit(quality, *counts)]


def test_quality_mixed_clade_alignment_and_replay(small):
    # To include b and c with three positives in two clades, the remaining
    # genome must be a_one or d. Each pattern has one mixed-source clade.
    tree = small / "tree.nwk"
    tree.write_text(tree.read_text().replace("a:1", "a_one:1"))
    matrix = small / MATRIX
    matrix.write_text(matrix.read_text().replace("\ta\t", "\ta_one\t"))
    (small / "traits.tsv").write_text("species\tstatus\na_one\t1\nb\t1\nc\t1\nd\t0\ne\t0\nf\t0\ng\t0\nh\t0\n")
    quality = write_quality(small, "bc")
    quality.write_text(quality.read_text().replace("\na\t", "\na one\t"))
    flags = ("--quality", str(quality), "--replicates", "999", "--seed", "88")
    cli.main(arguments(small, *flags))
    out = small / "out"
    (audit,) = dataset.table(out / "randomization.tsv")
    assert audit["positive_tips"] == "3" and audit["foreground_clades"] == "2"
    assert audit["distinct_null_patterns"] == "2" and 0 < int(audit["null_matches_observed"]) < 999
    assert source_audit(quality, 6, 2, 1, 2).items() <= audit.items()
    assert [json.loads(r["descendant_tips"]) for r in dataset.table(out / "foreground.tsv")] == [["a_one", "b"], ["c"]]
    saved = snapshot(small)

    # The hash includes the BOM, line endings, unused columns and extra species.
    tree.write_text("(((h:1,g:1):1,(f:1,e:1):1):1,((d:1,c:1):1,(b:1,a_one:1):1):1);\n")
    rows = dataset.table(quality)[::-1]
    text = "leaf_name\tbusco_complete_pct\tsource_type\r\nextra\t\ttranscriptome\r\n"
    text += "".join(f"{row['taxon']}\tinvalid\t{row['source_type']}\r\n" for row in rows)
    quality.write_bytes(text.encode("utf-8-sig"))
    cli.main(arguments(small, *flags, "--support-sizes", "2"))
    replay = snapshot(small)
    assert replay.pop("randomization.tsv") != saved.pop("randomization.tsv")
    assert replay == saved
    assert dataset.table(out / "randomization.tsv") == [audit | source_audit(quality, 6, 2, 1, 2)]


def test_source_condition_can_force_observed_placement(small):
    quality = write_quality(small, "aceg")
    cli.main(arguments(small, "--quality", str(quality), "--support-sizes", "auto", "--replicates", "99"))
    out = small / "out"
    (audit,) = dataset.table(out / "randomization.tsv")
    assert audit["distinct_null_patterns"] == "1" and audit["null_matches_observed"] == "99"
    assert float(audit["p_floor"]) == 1 and float(audit["auto_cutoff"]) == 0
    result, constant = dataset.table(out / "results.tsv")
    assert result["status"] == "uninformative" and constant["status"] == "no_support"
    assert float(result["p"]) == 1 and result["selected_p"] == result["best_k"] == ""
    assert all(int(c["tail_count"]) == 100 and c["is_best"] == "0" for c in dataset.table(out / "components.tsv"))


@pytest.mark.parametrize("rule", ["wagner", "brownian"])
def test_manual_ranges_keep_legacy_headers_and_identical_bytes(small, rule):
    flags = ("--replicates", "99", "--seed", "88", "--support-rule", rule)
    cli.main(arguments(small, *flags))
    saved = snapshot(small)
    headers = {
        "results.tsv": "Orthogroup status foreground_clades n_increase n_decrease direction best_k n_best winners min_p p bh by",
        "components.tsv": "Orthogroup direction k statistic null_mean tail_count p_component n_supported supported_ids boundary_ids is_best",
        "foreground.tsv": "lineage_id descendant_tips n_tips branch_length",
        "stem_changes.tsv": "Orthogroup lineage_id descendant_counts delta_log1p score raw_score parsimony_gap",
        "randomization.tsv": (
            "trait species positive_tips foreground_clades orthogroups support_sizes replicates seed null_matches_observed "
            "distinct_null_patterns p_floor mean_tree_height score_model support_rule null_model calibration rates "
            "frequencies score_decimals table_sha256 schema_sha256 metadata_sha256"
        ),
    }
    assert set(saved) == set(headers)
    for name, header in headers.items():
        assert saved[name].startswith(header.replace(" ", "\t").encode() + b"\n")
    for options in (("--min-support", "2"), ("--support-sizes", "4,2,3")):
        cli.main(arguments(small, *flags, *options))
        assert snapshot(small) == saved
    cli.main(arguments(small, *flags, "--min-support", "3"))
    restricted = snapshot(small)
    cli.main(arguments(small, *flags, "--support-sizes", "4,3"))
    assert snapshot(small) == restricted


def test_auto_exact_pair_null_equality_adjustment_and_one_scan_per_og(small, monkeypatch):
    # With four singleton clades the only possibilities choose one tip per
    # sister pair. Exactly one pattern has all gains and one has all losses.
    observed = (0, 2, 4, 6)
    others = [p for p in product((0, 1), (2, 3), (4, 5), (6, 7)) if p != observed]
    calls = []
    original_scan = cli.scan

    def exact_draws(tree, target, replicates, seed):
        assert target == (4, 4) and replicates == len(others)
        calls.append("draws")
        return np.array(others)

    def counted_scan(*args, **kwargs):
        calls.append("scan")
        return original_scan(*args, **kwargs)

    monkeypatch.setattr(cli, "simulate_stems", exact_draws)
    monkeypatch.setattr(cli, "scan", counted_scan)
    for options, cutoff in [
        ((), 0),
        (("--auto-alpha", "0.25"), 2 / 16),
        (("--auto-alpha", "0.25", "--min-support", "4"), 2 / 16),
        (("--auto-alpha", "0.25", "--auto-adjustment", "by"), 0),
    ]:
        calls.clear()
        cli.main(arguments(small, "--replicates", "15", "--support-sizes", "auto", *options))
        assert calls == ["draws", "scan", "scan"]
        out = small / "out"
        (audit,) = dataset.table(out / "randomization.tsv")
        assert float(audit["auto_cutoff"]) == cutoff
        assert audit["support_sizes"] == ("4" if "--min-support" in options else "2,3,4")
        result, constant = dataset.table(out / "results.tsv")
        assert result["status"] == "tested" and constant["status"] == "no_support"
        assert float(result["min_p"]) == 1 / 16 and float(result["p"]) == 2 / 16
        assert float(result["bh"]) == 0.25 and float(result["by"]) == 0.375
        parts = dataset.table(out / "components.tsv")
        (full,) = [c for c in parts if c["Orthogroup"] == "001" and c["direction"] == "increase" and c["k"] == "4"]
        assert full["boundary_ids"] == full["supported_ids"] == "1,2,3,4"
        assert float(full["p_component"]) == 1 / 16 and float(full["p_component_calibrated"]) == 2 / 16
        assert [c for c in parts if c["is_best"] == "1"] == ([full] if cutoff else [])
        if cutoff:
            assert result["best_k"] == "4" and result["direction"] == "increase"
            assert float(result["selected_p"]) == cutoff
        for row in [constant] if cutoff else [result, constant]:
            assert row["best_k"] == row["selected_p"] == ""
            assert row["direction"] == "none" and row["n_best"] == "0" and row["winners"] == "[]"


def test_symmetric_pairs_ties_and_canonical_order(small):
    flags = ("--replicates", "999", "--seed", "88")
    tables = invoke(small, *flags)
    (settings,) = tables["randomization"]
    assert settings["support_sizes"] == "2,3,4"
    assert int(settings["distinct_null_patterns"]) == 16
    parts = [r for r in tables["components"] if r["Orthogroup"] == "001" and r["direction"] == "increase"]
    assert [r["k"] for r in parts] == ["2", "3", "4"]
    for row in parts:
        assert row["supported_ids"] == row["boundary_ids"] == "1,2,3,4"
        assert row["n_supported"] == "4"
    # Achieving the four-way positive cutoff requires exactly the original labels.
    assert int(parts[-1]["tail_count"]) == int(settings["null_matches_observed"]) + 1
    assert tables["results"][0]["best_k"] == "4"
    saved = snapshot(small)
    (small / "tree.nwk").write_text("(((h:1,g:1):1,(f:1,e:1):1):1,((d:1,c:1):1,(b:1,a:1):1):1);\n")
    path = small / MATRIX
    rows = list(csv.reader(path.read_text().splitlines(), delimiter="\t"))
    dataset.write_table(path, rows[0][::-1], [row[::-1] for row in rows[1:]])
    invoke(small, *flags, "--support-rule", "wagner")
    assert snapshot(small) == saved


def test_exact_decimal_and_exponent_forms_match_integer_inputs(small):
    header = ["Orthogroup", *"abcdefgh"]
    matrix = small / MATRIX
    dataset.write_table(matrix, header, [["001"] + [4, 2] * 4, ["1", 2**53] + [0] * 7])
    flags = ("--replicates", "99", "--seed", "88")
    expected = invoke(small, *flags)
    assert any(json.loads(row["descendant_counts"]) == [2**53] for row in expected["stem_changes"])

    dataset.write_table(matrix, header, [["001"] + ["4.0", "2e0"] * 4, ["1", "9.007199254740992e15"] + ["0.0"] * 7])
    traits = small / "traits.tsv"
    labels = ["1.0", "0.0", "10e-1", "0e0", "1e0", "-0.0", "1.0000000000000000", "0.00"]
    dataset.write_table(traits, ["species", "status"], zip("abcdefgh", labels, strict=True))
    # Only the fingerprint of the rewritten trait file should change.
    expected["randomization"][0]["table_sha256"] = hashlib.sha256(traits.read_bytes()).hexdigest()
    assert invoke(small, *flags) == expected


def test_catalog_crosses_fit_batch_without_pooling_identical_ogs(small):
    profiles = [[9, 2] * 4, [1, 1] * 4, [2, 9] * 4]
    ids = [f"{i:04d}" for i in range(261)]
    dataset.write_table(
        small / MATRIX, ["Orthogroup", *"abcdefgh"], [[key, *profiles[i % 3]] for i, key in enumerate(ids)]
    )
    tables = invoke(small, "--support-sizes", "4", "--replicates", "499", "--seed", "3")
    assert [r["Orthogroup"] for r in tables["results"]] == ids
    assert len(tables["components"]) == 2 * len(ids)
    assert len(tables["stem_changes"]) == 4 * len(ids)
    for i, row in enumerate(tables["results"]):
        assert row["direction"] == ["increase", "none", "decrease"][i % 3]
        assert row["p"] == tables["results"][i % 3]["p"]
        for stem in tables["stem_changes"][4 * i : 4 * i + 4]:
            assert stem["Orthogroup"] == ids[i]
            assert json.loads(stem["descendant_counts"]) == [profiles[i % 3][0]]
    flags = ("--support-sizes", "auto", "--min-support", "4", "--auto-alpha", "0.5")
    auto = invoke(small, *flags, "--replicates", "499", "--seed", "3")
    assert [r["Orthogroup"] for r in auto["results"]] == ids
    assert [c["Orthogroup"] for c in auto["components"]] == [og for og in ids for _ in range(2)]
    for old, new in zip(tables["results"], auto["results"], strict=True):
        assert all(new[key] == value for key, value in old.items())


def test_one_expanded_multitip_clade_cannot_supply_four_stems(small):
    (small / "traits.tsv").write_text("species\tstatus\na\t1\nb\t1\nc\t1\nd\t1\ne\t1\nf\t0\ng\t1\nh\t0\n")
    (small / MATRIX).write_text("Orthogroup\ta\tb\tc\td\te\tf\tg\th\nOG\t9\t9\t9\t9\t2\t2\t2\t2\n")
    tables = invoke(small, "--replicates", "199")
    (settings,) = tables["randomization"]
    assert settings["positive_tips"] == "6" and settings["foreground_clades"] == "3"
    assert [json.loads(r["descendant_tips"]) for r in tables["foreground"]] == [list("abcd"), ["e"], ["g"]]
    assert json.loads(tables["stem_changes"][0]["descendant_counts"]) == [9] * 4
    assert float(tables["stem_changes"][0]["delta_log1p"]) > 0
    assert tables["results"][0]["n_increase"] == "1"
    for component in tables["components"]:
        if component["direction"] == "increase":
            assert float(component["p_component"]) == 1 and component["n_supported"] == "0"
    saved = snapshot(small)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), *arguments(small, "--support-sizes", "4")], capture_output=True, text=True
    )
    assert result.returncode != 0 and "3 foreground clades" in result.stderr
    assert snapshot(small) == saved
    auto = invoke(small, "--support-sizes", "auto", "--replicates", "199")
    assert auto["randomization"][0]["support_sizes"] == "2,3"
    assert auto["results"][0]["best_k"] == "" and len(auto["components"]) == 4


def reject(root, capsys, message, *args):
    out = root / "out"
    out.mkdir(exist_ok=True)
    if not (out / "results.tsv").exists():
        (out / "results.tsv").write_text("prior result\n")
    saved = snapshot(root)
    with pytest.raises(SystemExit) as exc:
        cli.main(arguments(root, *args))
    assert exc.value.code == 2
    assert message.lower() in capsys.readouterr().err.lower()
    assert snapshot(root) == saved


@pytest.mark.parametrize(
    "old,new,reason",
    [
        ("taxon\tsource_type", "taxon\tsource", "source_type"),
        ("taxon\tsource_type", "source_type\ttaxon", "source_type"),
        ("taxon\tsource_type", "taxon\tsource_type\tsource_type", "headers"),
        ("a\ttranscriptome", "a", "fields"),
        ("a\ttranscriptome", "z\ttranscriptome", "cover every tree species"),
        ("a\ttranscriptome", "b\ttranscriptome", "unique"),
        ("a\ttranscriptome", "a\ttranscriptome\nx y\tgenome\nx_y\tgenome", "unique"),
        ("a\ttranscriptome", "\ttranscriptome", "non-empty"),
        ("a\ttranscriptome", "  \ttranscriptome", "non-empty"),
        *(("a\ttranscriptome", "a\t" + label, "source_type") for label in ("", "NA", "unknown", "Genome", "genome ")),
    ],
)
def test_invalid_quality_preserves_previous_bundle(small, capsys, old, new, reason):
    quality = write_quality(small, "acfh")
    flags = ("--quality", str(quality), "--replicates", "19")
    cli.main(arguments(small, *flags))
    original = quality.read_text()
    assert old in original
    quality.write_text(original.replace(old, new, 1))
    reject(small, capsys, reason, *flags)


def test_quality_must_be_a_readable_input_distinct_from_outputs(small, capsys):
    path = small / "quality.tsv"
    reject(small, capsys, "quality.tsv", "--quality", str(path))
    path.write_text("taxon\tsource_type\n")
    reject(small, capsys, "non-empty", "--quality", str(path))
    target = small / "out/randomization.tsv"
    target.write_bytes(write_quality(small, "acfh").read_bytes())
    reject(small, capsys, "input", "--quality", str(target))


@pytest.mark.parametrize(
    "filename,old,new,reason",
    [
        *(
            (MATRIX, "001\t9", "001\t" + token, "nonnegative integer")
            for token in (
                "0.00000000000000001",
                "1.0000000000000001",
                "1e-400",
                "9007199254740993",
                "9007199254740992.0000000000000001",
                "1e100000000",
                "1_.0",
            )
        ),
        ("traits.tsv", "b\t0", "b\t1e-400", "complete binary"),
        ("traits.tsv", "a\t1", "a\t1.0000000000000001", "complete binary"),
    ],
)
def test_reject_inexact_tokens_preserves_previous_bundle(small, capsys, filename, old, new, reason):
    flags = ("--replicates", "19")
    cli.main(arguments(small, *flags))
    path = small / filename
    source = path.read_text()
    assert old in source
    path.write_text(source.replace(old, new, 1))
    reject(small, capsys, reason, *flags)


@pytest.mark.parametrize(
    "filename,old,new,reason",
    [
        (MATRIX, "001\t", "1\t", "Orthogroup IDs"),
        (MATRIX, "001\t", "  \t", "Orthogroup IDs"),
        (MATRIX, "Orthogroup", "family", "Orthogroup IDs"),
        (MATRIX, "\ta\tb", "\ta\ta", "headers"),
        (MATRIX, "\ta\tb", "\ta b\ta_b", "tree tips"),
        (MATRIX, "\ta\tb", "\tz\tb", "tree tips"),
        (MATRIX, "001\t9", "001", "fields"),
        *((MATRIX, "001\t9", "001\t" + bad, "nonnegative integer") for bad in ("", "-1", "1.25", "nan", "Inf", "bad")),
        ("traits.tsv", "b\t0", "a\t0", "unique"),
        ("traits.tsv", "a\t1", "z\t1", "cover every tree species"),
        ("traits.tsv", "a\t1", "a\tNA", "complete binary"),
        ("traits.tsv", "a\t1", "a\t2", "complete binary"),
        ("traits.tsv", "a\t1", "a\t0.5", "complete binary"),
        ("traits.tsv", "a\t1", "a\tInf", "non-finite"),
        ("traits.tsv", "a\t1", "a\tbad", "invalid numeric"),
        ("traits.tsv", "a\t1", "a\t1\t1", "fields"),
        ("tree.nwk", "b:1", "a:1", "unique"),
        ("tree.nwk", "a:1", "a:0", "positive branch length"),
        ("tree.nwk", "a:1", "a:-1", "positive branch length"),
        ("tree.nwk", "a:1", "a", "positive branch length"),
        ("tree.nwk", "(a:1,b:1):1", "a:1,b:1", "bifurcating"),
        ("tree.nwk", "(((", "[&U](((", "rooted"),
    ],
)
def test_invalid_data_never_published(small, capsys, filename, old, new, reason):
    path = small / filename
    source = path.read_text()
    assert old in source
    path.write_text(source.replace(old, new, 1))
    reject(small, capsys, reason, "--replicates", "19")


@pytest.mark.parametrize(
    "values,reason",
    [
        ("00000000", "complete binary"),
        ("11111111", "complete binary"),
        ("11110000", "two maximal foreground clades"),
    ],
)
def test_require_background_and_multiple_clades(small, capsys, values, reason):
    dataset.write_table(small / "traits.tsv", ["species", "status"], zip("abcdefgh", values, strict=True))
    reject(small, capsys, reason)


@pytest.mark.parametrize(
    "args,reason",
    [
        (["--support-sizes", "1"], "support sizes"),
        (["--support-sizes", "2,2"], "support sizes"),
        (["--support-sizes", "2,"], "support sizes"),
        (["--support-sizes", "2,3.5"], "support sizes"),
        (["--support-sizes", "5"], "support sizes"),
        (["--min-support", "0"], "minimum support"),
        (["--min-support", "5"], "minimum support"),
        (["--support-sizes", "3", "--min-support", "2"], "not allowed"),
        (["--min-support", "2", "--support-sizes", "2,3"], "not allowed"),
        (["--support-sizes", "auto,3"], "integer support sizes"),
        (["--support-sizes", "auto", "--min-support", "1"], "minimum support"),
        (["--support-sizes", "auto", "--min-support", "5"], "minimum support"),
        (["--auto-alpha", "0.05"], "require --support-sizes auto"),
        (["--min-support", "2", "--auto-alpha", "0.1"], "require --support-sizes auto"),
        (["--support-sizes", "2,4", "--auto-alpha", "0.05"], "require --support-sizes auto"),
        (["--support-sizes", "2,4", "--auto-adjustment", "by"], "require --support-sizes auto"),
        (["--support-sizes", "auto", "--auto-adjustment", "other"], "invalid choice"),
        (["--support-sizes", "auto", "--auto-alpha", "bad"], "invalid float"),
        *(
            (["--support-sizes", "auto", "--auto-alpha", v], "strictly between 0 and 1")
            for v in ("0", "-0.1", "1", "1.1", "nan", "inf")
        ),
        (["--support-rule", "unknown"], "invalid choice"),
        (["--replicates", "1"], "two replicates"),
        (["--seed", "-1"], "nonnegative seed"),
        (["--trait", "all"], "one binary trait"),
        (["--trait", "unknown"], "not found"),
    ],
)
def test_invalid_search_options(small, capsys, args, reason):
    reject(small, capsys, reason, *args)


def test_schema_and_observation_contracts(small, capsys):
    path = small / "traits.tsv"
    schema_path(path).write_bytes(schema_payload(path.read_bytes(), {"status": "categorical"}))
    reject(small, capsys, "declared categorical")
    schema_path(path).write_bytes(schema_payload(path.read_bytes() + b"\n", {"status": "binary"}))
    reject(small, capsys, "schema does not match")
    schema_path(path).write_bytes(schema_payload(path.read_bytes(), {"status": "binary"}))
    metadata = cli.metadata_path(path)
    metadata.write_text(json.dumps({"schema_version": 1, "table_sha256": "stale", "traits": {}}))
    reject(small, capsys, "differs from its metadata")
    metadata.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "table_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "traits": {
                    "status": {"role": "observation", "source": "gbif", "source_column": "gbif_observed_country_count"}
                },
                "gbif": {
                    "quality": [
                        {"species": s, "status": "complete_search", "analysis_eligible": True} for s in "abcdefgh"
                    ]
                },
            }
        )
    )
    reject(small, capsys, "GBIF observations")


@pytest.mark.parametrize(
    "filename", [MATRIX, "tree.nwk", "traits.tsv", "traits.tsv.schema.json", "traits.tsv.metadata.json", "quality.tsv"]
)
def test_protect_inputs_and_sidecars(small, capsys, filename):
    source = small / filename
    flags = ("--quality", str(write_quality(small, "acfh"))) if filename == "quality.tsv" else ()
    if not source.exists():
        source.write_text("{}")
    (small / "out").mkdir()
    (small / "out/components.tsv").symlink_to(source)
    saved = source.read_bytes()
    reject(small, capsys, "input", *flags)
    assert source.read_bytes() == saved


def test_failed_late_fit_leaves_previous_bundle_intact(small, monkeypatch, capsys):
    flags = ("--replicates", "19")
    cli.main(arguments(small, *flags))
    saved = snapshot(small)
    scan = cli.scan
    calls = []

    def fail_after_first(*args):
        calls.append(True)
        if len(calls) == 2:
            raise ValueError("late fit failure")
        return scan(*args)

    monkeypatch.setattr(cli, "scan", fail_after_first)
    with pytest.raises(SystemExit):
        cli.main(arguments(small, *flags))
    assert len(calls) == 2 and "late fit failure" in capsys.readouterr().err
    assert snapshot(small) == saved


@pytest.mark.parametrize("by_source", [False, True])
def test_failed_auto_replay_preserves_entire_previous_bundle(small, monkeypatch, capsys, by_source):
    cli.main(arguments(small, "--replicates", "19"))
    select = cli.select_auto
    calls = []

    def fail_after_first(components, cutoff):
        calls.append(True)
        if len(calls) == 2:
            raise OSError("late selection failure")
        return select(components, cutoff)

    monkeypatch.setattr(cli, "select_auto", fail_after_first)
    flags = ("--quality", str(write_quality(small, "acfh"))) if by_source else ()
    reject(small, capsys, "late selection failure", "--support-sizes", "auto", "--replicates", "99", *flags)
    assert len(calls) == 2
