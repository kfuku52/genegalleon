"""Synthetic panels and independent checks of matching, deletions and KL inversion."""

import math
import subprocess
import sys
from decimal import Decimal, localcontext
from pathlib import Path
from random import Random
from unittest.mock import patch
from zipfile import BadZipFile, ZipFile

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
try:
    from workflow.support import wgd_interval_matching as match
    from workflow.support import wgd_shared_quartets as shared
    from workflow.support import wgd_timing_intervals as tool
    from workflow.tests import benchmark_wgd_timing_intervals as bench
    from workflow.tests.test_wgd_shared_quartets import BIG, OLD, RECENT, Q, panel, table
finally:
    sys.path.pop(0)


def inputs(root):
    return root, root / "anchors", root / "trees.zip"


def score(root, **options):
    target = root / "out"
    tool.run(*inputs(root), target, **options)
    branches, obs, draws, intervals = [
        table(target / f"{name}.tsv") for name in ("branches", "observations", "draws", "intervals")
    ]
    ids = [r["branch_id"] for r in branches]
    assert ids == sorted(set(ids))
    assert [int(r["row_id"]) for r in obs] == list(range(1, len(obs) + 1))
    assert [(r["branch_id"], r["indicator"]) for r in intervals] == [
        (i, label) for i in ids for label in ("focal", "inherited", "resolved")
    ]
    for row in intervals:
        if row["eligible"] == "0":
            assert row["available"] == "0"
            assert float(row["mass"]) == float(row["successes"]) == 0
            assert all(row[k] == "NA" for k in ("estimate", "lower", "upper", "envelope_lower", "envelope_upper"))
    return (
        {r["branch_id"]: r for r in branches},
        obs,
        draws,
        {(r["branch_id"], r["indicator"]): r for r in intervals},
    )


def test_four_isolating_edges_for_each_orientation(tmp_path):
    trees, expected = {}, {}
    arms = ("A1,B2", "A2,B1", "S1,S2", "O1,O2")
    for i, edge in enumerate(("XY|SO", "XS|YO", "XO|YS"), 1):
        j, k = sorted({1, 2, 3} - {i})
        for fail in range(-1, 4):
            # Flatten just one arm while retaining the central split.
            p = [s if h == fail else f"({s})" for h, s in enumerate(arms)]
            og = f"g{i}_{fail}"
            trees[og] = f"(({p[0]},{p[i]}),({p[j]},{p[k]}));"
            expected[og] = edge, ("local", "alt1", "alt2")[i - 1], fail
    panel(tmp_path, trees)
    branches, obs, _, intervals = score(tmp_path)
    assert len(obs) == 15
    for r in obs:
        edge, result, fail = expected[r["og_id"]]
        assert r["b_with_a1"].startswith("B2.")
        assert r["central_edge"] == edge and r["cross_eligible"] == "1"
        for j, key in enumerate(("pair1_split", "pair2_split", "sister_split", "outside_split")):
            assert int(r[key]) == (j != fail)
        assert r["reason"] == ("" if fail < 0 else "not_isolated")
        assert r["result"] == (result if fail < 0 else "withheld")
    assert branches[Q]["not_isolated"] == "12"
    assert branches[Q]["exact_resolved_eligible"] == intervals[Q, "resolved"]["eligible"] == "3"
    assert intervals[Q, "focal"]["positives"] == "3"


def test_all_six_tip_shapes_by_explicit_edge_sides(tmp_path):
    def graft(node, tip):
        yield node, tip
        if isinstance(node, tuple):
            yield (*node, tip)
            for i, child in enumerate(node):
                for changed in graft(child, tip):
                    yield node[:i] + (changed,) + node[i + 1 :]

    def render(node, sides):
        if isinstance(node, str):
            return node, {node}
        names, groups = zip(*(render(child, sides) for child in node), strict=True)
        side = set.union(*groups)
        sides.extend((side, tips - side))
        return "(" + ",".join(names) + ")", side

    # Fix the serialization root on the O1 edge and allow multifurcations.
    tips = set("A1 A2 B1 B2 S1 O1".split())
    shapes = ["A1"]
    for tip in ("A2", "B1", "B2", "S1"):
        shapes = [new for shape in shapes for new in graft(shape, tip)]
    trees, expected = {}, {}
    for i, shape in enumerate(shapes):
        sides = []
        trees[str(i)] = render((shape, "O1"), sides)[0] + ";"
        expected[str(i)] = "withheld"
        for bx, by in (("B1", "B2"), ("B2", "B1")):
            x, y = {"A1", bx}, {"A2", by}
            if x in sides and y in sides:
                for result, other in (("local", y), ("alt1", {"S1"}), ("alt2", {"O1"})):
                    if x | other in sides:
                        expected[str(i)] = result
    assert len(trees) == 236
    panel(tmp_path, trees)
    assert {r["og_id"]: r["result"] for r in score(tmp_path, draws=5)[1]} == expected


def test_external_genes_raw_contract_and_single_parse(tmp_path):
    cases = {
        "ok": "(((A1,A3),B1),(A2,B2),((S1,S2,T1),(O1,O2,U1)));",
        "s": "(((A1,B1),S1,T1),((A2,B2),S2),O1);",
        "o": "(((A1,B1),O1,U1),((A2,B2),O2),S1);",
        "t": "(((A1,B1),(S1,S2)),((A2,B2),T1),O1);",
        "u": "(((A1,B1),(O1,O2)),((A2,B2),U1),S1);",
        "lost": None,
        "partial": "(A1,A2,B2,S1,O1);",
    }
    groups = {Q: "AB", "par": "ABST", "side": "ST", "outer": "OU", "root": "ABSTOU"}
    panel(tmp_path, cases, "ABSTOU", groups, "ABSTOU", "A")
    with patch.object(tool, "FamilyTree", wraps=tool.FamilyTree) as parse:
        branches, obs, _, estimates = score(tmp_path, draws=11)
    assert parse.call_count == len(cases) - 1
    assert len(branches) == 10 and "root" not in branches
    assert {r["tests"] for r in branches.values()} == {"4"}
    shared.run(*inputs(tmp_path), tmp_path / "raw")
    for r, raw in zip(obs, table(tmp_path / "raw/pairs.tsv"), strict=True):
        assert {k: r[k] for k in raw} == raw
    rows = {r["og_id"]: r for r in obs if r["branch_id"] == Q}
    assert rows["ok"]["sister_copies"] == rows["ok"]["outside_copies"] == "3"
    assert rows["ok"]["result"] == "local" and rows["ok"]["exact_2x2"] == "0"
    assert rows["s"]["state"] == "inherited" and rows["s"]["witness_anchored"] == "1"
    for key in "sotu":
        assert rows[key]["reason"] == "not_isolated"
        assert rows[key]["sister_split" if key in "st" else "outside_split"] == "0"
    assert estimates[Q, "resolved"]["eligible"] == "1"
    assert estimates[Q, "inherited"]["eligible"] == "5"


def test_exclusions_and_sequence_witness(tmp_path):
    cases = {
        "missing_tree": None,
        "missing_copy": "(A1,A2,B2,S1,O1);",
        "missing_sister": "((A1,B1),(A2,B2),O1);",
        "no_outgroup": "(((A1,B1),S1),((A2,B2),S2));",
        "same_species": "((A1,A2),(B1,B2),S1,O1);",
        "unresolved": "(A1,B1,A2,B2,S1,O1);",
        "unresolved_central": "((A1,B1),(A2,B2),S1,O1);",
        "witness": OLD,
    }
    panel(tmp_path, cases, linked="ABS")
    (tmp_path / "anchors/S.anchors").write_bytes(b"")
    b, obs, draws, estimates = score(tmp_path)
    for r in obs:
        og = r["og_id"]
        assert r["cross_reason"] == ("" if og in {"witness", "unresolved_central"} else og)
        assert r["reason"] == ("not_isolated" if og == "witness" else og)
        if og in {"witness", "no_outgroup"}:
            assert r["state"] == "inherited" and r["witness_anchored"] == "0"
    assert b[Q]["missing_beds"] == b[Q]["missing_anchors"] == "O"
    assert b[Q]["empty_anchors"] == "S"
    assert b[Q]["inherited"] == b[Q]["cross_eligible"] == "2"
    assert b[Q]["cross_inherited"] == b[Q]["excluded_no_outgroup"] == "1"
    assert estimates[Q, "inherited"]["positives"] == "1"
    assert estimates[Q, "resolved"]["available"] == "0"
    assert len(draws) == 128 and {r["cohort"] for r in draws} == {"cross"}
    for label in ("focal", "inherited"):
        row = estimates[Q, label]
        assert float(row["envelope_lower"]) == 0 and float(row["envelope_upper"]) == 1


@pytest.mark.parametrize("groups,minimum", [({}, 1), ({Q: "AB"}, 1), ({Q: "AB", "multi": "ABSO"}, 2)])
def test_unavailable_branches(tmp_path, groups, minimum):
    panel(tmp_path, {"g": RECENT}, "ABSOT", groups)
    branches, obs, draws, estimates = score(tmp_path)
    assert not draws and all(r["available"] == "0" for r in estimates.values())
    assert {r["tests"] for r in branches.values()} == {str(minimum)}
    if groups:
        assert obs[0]["cross_reason"] == "unresolved_parent"
    if "multi" in groups:
        assert branches["multi"]["status"] == "unresolved_daughters"


def physical(r):
    return {(r[f"species_{s}"], r[f"{s}{i}_chrom"]) for s in "ab" for i in (1, 2)}


def test_fixed_draw_oracle_and_every_deletion(tmp_path):
    x, y = "(A1,C1,B1,D1)", "(A2,C2,B2,D2)"
    shapes = (
        f"({x},{y},(S1,O1));",
        f"(({x},S1),{y},O1);",
        f"(({x},O1),{y},S1);",
        f"(({x},S1),({y},S2),O1);",
        f"({x},{y},S1,O1);",
    )
    panel(tmp_path, {str(i): shapes[i % 5] for i in reversed(range(20))}, "DCABSO", BIG, "DCAB")
    for sp in "ABCD":
        path = tmp_path / f"bed/{sp}.bed"
        lines = []
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            _, rest = line.split("\t", 1)
            gene = rest.split("\t")[2]
            i = int(gene.split(".")[1])
            group = i % 6 if sp in "AC" else i // 4
            chrom = gene if sp in "BD" and gene[1] == "2" else f"block{group}"
            lines.append(f"{chrom}\t{rest}\n")
        path.write_text("".join(lines))
    d = 23
    _, obs, draws, intervals = score(tmp_path, seed=-7, draws=d, tests=11)
    for cohort, indicators in (("cross", ("focal", "inherited")), ("resolved", ("resolved",))):
        rows = [r for r in obs if r["branch_id"] == Q and r[cohort + "_eligible"] == "1"]
        plan = [r for r in draws if r["branch_id"] == Q and r["cohort"] == cohort]
        assert len(rows) == (80 if cohort == "cross" else 48)
        rng = Random(f"-7:{Q}")
        all_draws = []
        for number, draw in enumerate(plan, 1):
            order = sorted(rows, key=lambda r: (r["og_id"], r["species_a"], r["species_b"]))
            rng.shuffle(order)
            accepted = []
            for r in order:
                if all(w["og_id"] != r["og_id"] and not physical(w) & physical(r) for w in accepted):
                    accepted.append(r)
            assert int(draw["draw"]) == number and int(draw["n"]) == len(accepted)
            assert draw["row_ids"].split(",") == [r["row_id"] for r in accepted]
            all_draws.append(accepted)
        assert len(plan) == d and len(set(map(len, all_draws))) > 1
        stacked = sum(all_draws, [])
        for label in indicators:
            result = intervals[Q, label]
            field, target = ("state", label) if cohort == "cross" else ("result", "local")
            assert int(result["positives"]) == sum(r[field] == target for r in rows)
            assert int(result["n_matched_ogs"]) == len({r["og_id"] for r in stacked})
            assert int(result["n_matched_chromosomes"]) == len(set.union(*(physical(r) for r in stacked)))
            hits = sum(r[field] == target for r in stacked)
            assert float(result["successes"]) == hits / d and float(result["mass"]) == len(stacked) / d
            assert float(result["estimate"]) == hits / len(stacked)
            bounds = []
            for key in [None, *set.union(*(physical(r) for r in rows))]:
                kept = [r for r in stacked if key not in physical(r)]
                bounds.append(match.interval(sum(r[field] == target for r in kept) / d, len(kept) / d, 11))
            assert (float(result["lower"]), float(result["upper"])) == pytest.approx(bounds[0], abs=1e-14)
            expected = min(left for left, _ in bounds), max(right for _, right in bounds)
            assert (float(result["envelope_lower"]), float(result["envelope_upper"])) == pytest.approx(
                expected, abs=1e-14
            )


def test_opaque_ids_rerooting_and_blinding(tmp_path):
    cases = {"01": RECENT, "1": "(((A1,B1),S1),(A2,B2),O1);", "NA": RECENT}
    rerooted = {
        "NA": "[&R](O1,(S1,((B2,A2),(B1,A1))));",
        "1": "(O1,((B2,A2),(S1,(B1,A1))));",
        "01": "((O1,S1),((B1,A1),(B2,A2)));",
    }
    groups = {"00:node@é": "BA", "up": "SAB"}
    outputs = []
    for i, trees in enumerate((cases, rerooted, dict.fromkeys(cases, RECENT))):
        root = tmp_path / str(i)
        root.mkdir()
        panel(root, trees, "OSBA" if i else "ABSO", groups)
        _, obs, draws, _ = score(root, seed=0, draws=7)
        assert [r["og_id"] for r in obs] == ["01", "1", "NA"]
        assert {r["branch_id"] for r in draws} == {"00:node@é"}
        outputs.append((obs, [(r["cohort"], r["row_ids"]) for r in draws]))
    assert outputs[0] == outputs[1]
    assert outputs[0][0] != outputs[2][0] and outputs[0][1] == outputs[2][1]


def divergence(x, p):
    return x * (x / p).ln() + (1 - x) * ((1 - x) / (1 - p)).ln()


def test_kl_outward_rounding_and_extremes():
    assert match.interval(0, 0, 1) == (0, 1)
    for m in (0.001, 0.5, 1, 1e6, 1e25, 1e300):
        radius = math.log(120 * 17) / m
        lo, one = match.interval(m, m, 17)
        zero, hi = match.interval(0, m, 17)
        assert zero == 0 and one == 1
        assert 0 <= lo <= math.exp(-radius) and 1 >= hi >= -math.expm1(-radius)
        assert math.isclose(lo, math.exp(-radius), rel_tol=1e-13)
        assert math.isclose(hi, -math.expm1(-radius), rel_tol=1e-13)
    with localcontext() as ctx:
        ctx.prec = 75
        for s, m in ((0.01, 1), (0.5, 1.25), (13, 41), (1, 10**10), (10**9 - 1, 10**9), (10**21, 2 * 10**21)):
            x = Decimal(s) / Decimal(m)
            threshold = Decimal(120 * 17).ln() / Decimal(m)
            low, high = map(Decimal, match.interval(s, m, 17))
            assert 0 <= low < x < high <= 1
            for p in (low, high):
                if 0 < p < 1:
                    assert divergence(x, p) >= threshold
                near = min(x, p + Decimal("1e-14")) if p < x else max(x, p - Decimal("1e-14"))
                assert divergence(x, near) < threshold
    for bad in ((-1, 1, 2), (2, 1, 1), (0, -1, 2), (math.nan, 3, 1), (1, math.inf, 1), (1, 1, 0), (0, 1, 2.5)):
        with pytest.raises(ValueError):
            match.interval(*bad)


def test_bad_inputs_and_late_failure(tmp_path):
    panel(tmp_path, {"a": RECENT, "z": RECENT})
    for name, data in (
        ("MCL_Orthogroups.tsv", b"Orthogroup\tA\tB\ng\tx\tx\n"),
        ("hierarchy_branches.tsv", b"branch_id\tdescendant_taxa\nb\tA,Z\n"),
        ("bed/A.bed", b"1\t0\t1\tB1.a\n"),
        ("anchors/A.anchors", b"###\nA1.a A2.a\n"),
        ("trees.zip", b"bad"),
    ):
        path = tmp_path / name
        original = path.read_bytes()
        path.write_bytes(data)
        with pytest.raises((ValueError, BadZipFile)):
            score(tmp_path)
        assert not (tmp_path / "out").exists()
        path.write_bytes(original)
    with ZipFile(tmp_path / "trees.zip", "w") as archive:
        archive.writestr("a_root.nwk", "((A1.a,B1.a),(A2.a,B2.a),(S1.a,O1.a));")
        archive.writestr("z_root.nwk", "(A1.z,foreign);")
    with pytest.raises(ValueError, match="foreign"):
        score(tmp_path)
    out = tmp_path / "out"
    assert not out.exists()
    out.symlink_to(tmp_path / "absent")
    with pytest.raises(FileExistsError):
        score(tmp_path)
    assert out.is_symlink()


def cli(root, module, args, bad):
    out = root / "result"
    cmd = [sys.executable, "-IB", module.__file__, "--out", out, *args]
    invalid = subprocess.run([*cmd, *bad], cwd=root, capture_output=True)
    assert invalid.returncode == 2 and not out.exists()
    subprocess.run(cmd, cwd=root, check=True)
    files = {p.name: p.read_bytes() for p in out.iterdir()}
    rejected = subprocess.run(cmd, cwd=root, capture_output=True)
    assert rejected.returncode == 2 and b"already exists" in rejected.stderr
    assert {p.name: p.read_bytes() for p in out.iterdir()} == files
    repeat = root / "repeat"
    subprocess.run([sys.executable, "-B", "-m", module.__name__, "--out", repeat, *args], cwd=ROOT, check=True)
    assert {p.name: p.read_bytes() for p in repeat.iterdir()} == files
    return out


def test_cli_and_unique_links(tmp_path):
    panel(tmp_path, {"a": RECENT, "b": RECENT, "c": RECENT}, extra="A")
    path = tmp_path / "anchors/A.anchors"
    path.write_text("###\nA2.a A1.a 1\n###\nA1.a A2.a 3\n###\nA1.b A2.b 1\n###\nA1.b A3.b 2\n")
    args = ["--panel", tmp_path, "--anchors", path.parent, "--gene-trees", tmp_path / "trees.zip"]
    out = cli(tmp_path, tool, args, ["--tests", "1"])
    assert [r["og_id"] for r in table(out / "observations.tsv")] == ["a"]
    assert len(table(out / "draws.tsv")) == 256
    assert {(r["seed"], r["tests"], r["draws"]) for r in table(out / "intervals.tsv")} == {("17", "2", "128")}
    with pytest.raises(ValueError, match="draws"):
        score(tmp_path, draws=0)


def test_benchmark(tmp_path):
    args = ["--seed", "-31", "--replicates", "5", "--tests", "9", "--draws", "11"]
    out = cli(tmp_path, bench, args, ["--replicates", "0"])
    trials = table(out / "replicates.tsv")
    summary = {r["scenario"]: r for r in table(out / "summary.tsv")}
    assert len(trials) == 5 * len(summary) and len(summary) >= 6
    for name, row in summary.items():
        group = [r for r in trials if r["scenario"] == name]
        assert [r["replicate"] for r in group] == list("12345")
        cases = list(bench.cases(name))
        population = {c.row.row_id: c for c in cases}
        sets = list(match.matchings([c.row for c in cases], -31, name, 11))
        if name != "common_shock":
            for draw in sets:
                assert len({population[r.row_id].unit for r in draw}) == len(draw)
        probs = [population[r.row_id].probability for draw in sets for r in draw]
        truth = math.fsum(probs) / len(probs)
        assert float(row["true_mean"]) == pytest.approx(truth)
        for prefix in ("", "naive_", "envelope_"):
            hits = 0
            for r in group:
                assert int(r[prefix + "covered"]) == (float(r[prefix + "lower"]) <= truth <= float(r[prefix + "upper"]))
                hits += int(r[prefix + "covered"])
            assert hits == int(row[prefix + "covered"])
            assert hits / len(group) == float(row[prefix + "coverage"])
    assert summary["concentrated"]["mass"] == "1.0"
    shock = summary["common_shock"]
    assert int(shock["n_min"]) >= 64 and float(shock["true_mean"]) == 0.5
    assert shock["covered"] == shock["envelope_covered"] == "0"
