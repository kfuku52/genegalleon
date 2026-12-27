"""Independent subset enumeration and end-to-end synthetic panel checks."""

import json
import math
import random
import subprocess
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import pytest
from test_wgd_shared_quartets import OLD, RECENT, Q, panel, save, table

SCRIPT = Path(__file__).resolve().parents[1] / "support" / "wgd_external_loss.py"
sys.path.insert(0, str(SCRIPT.parent))
try:
    import wgd_external_loss as loss
    from wgd_quartet_inputs import Branch, Link
finally:
    sys.path.pop(0)

X, Y = ("A1", "B1"), ("A2", "B2")
FOUR = set(X + Y)
BRANCH = Branch(Q, set("AB"), "p", {"A"}, {"B"}, set("ST"), set("OZ"))
A, B = (Link((s + "1", s + "2"), ("1", "2"), 2) for s in "AB")
GRID = (0.0, 1e-120, 1e-18, 0.017, 0.5, 0.91, math.nextafter(1.0, 0.0), 1.0)


def descendants(node, sides):
    if isinstance(node, str):
        return {node}
    group = set()
    for child in node:
        side = descendants(child, sides)
        sides.append(side)
        group.update(side)
    return group


def prune(node, keep):
    if isinstance(node, str):
        return node if node in keep else ""
    children = [s for child in node if (s := prune(child, keep))]
    if len(children) <= 1:
        return "".join(children)
    return "(" + ",".join(children) + ")"


def score(node, keep):
    tree = loss.FamilyTree(prune(node, keep) + ";", "g", {g: ("g", g[0]) for g in keep})
    projection = loss.Projection(tree, BRANCH, {})
    return projection, projection.score(A, B)


def oracle(sides, keep):
    """Use ordinary sets on both sides of each edge. No paths or component logic."""
    splits = [s & keep for s in sides]
    splits += [keep - s for s in splits]
    sister = {g for g in keep if g[0] in "ST"}
    outside = {g for g in keep if g[0] in "OZ"}
    for b in ("B1", "B2"):
        x = {"A1", b}
        central = [s for s in splits if s & FOUR == x]
        if not central:
            continue
        witnesses = set()
        for side in central:
            witnesses.update({g[0] for g in sister & side} & {g[0] for g in sister - side})
        if witnesses:
            state = "inherited"
        elif not sister:
            state = "missing_sister"
        elif not outside:
            state = "no_outgroup"
        elif x in splits and FOUR - x in splits and FOUR in splits:
            state = "focal"
        else:
            state = "ambiguous"
        return state, b, len(witnesses)
    same = any(s & FOUR == {"A1", "A2"} for s in splits)
    return ("same_species" if same else "unresolved"), "", 0


def enumerate_masks(node, sides, external, unit, evidence):
    units = sorted(external if unit == "gene" else {g[0] for g in external})
    n = len(units)
    outcomes = Counter()
    minimum = None
    for k in range(n + 1):
        for survivors in combinations(units, k):
            kept = {g for g in external if (g if unit == "gene" else g[0]) in survivors}
            keep = FOUR | kept
            state, partner, _ = oracle(sides, keep)
            # Independently prune the tree and run the actual scorer for EVERY mask.
            _, obs = score(node, keep)
            assert (obs.state, obs.b_with_a1) == (state, partner)
            if state == "focal":
                minimum = n - k
            species = {g[0] for g in kept}
            if species & set("ST") and species & set("OZ"):
                outcomes["coverage", k] += 1
            outcomes[state, k] += 1
    assert evidence.minimum(unit) == minimum
    for p in GRID:
        expected = [
            math.fsum(outcomes[event, k] * p**k * (1 - p) ** (n - k) for k in range(n + 1))
            for event in ("focal", "inherited", "coverage")
        ]
        assert evidence.probabilities(unit, p) == pytest.approx(expected, rel=2e-13, abs=0)


def check_tree(node):
    sides = []
    tips = descendants(node, sides)
    external = {g for g in tips if g[0] in "STOZ"}
    state, partner, count = oracle(sides, FOUR | external)
    projection, obs = score(node, tips)
    assert (obs.state, obs.b_with_a1) == (state, partner)
    evidence = loss.profile(projection, A, B, obs)
    # Move the serialization root across each adjacent internal edge.
    for i, child in enumerate(node):
        if isinstance(child, tuple):
            rerooted = (*child, node[i + 1 :] + node[:i])
            other, result = score(rerooted, tips)
            assert result == obs
            assert loss.profile(other, A, B, result) == evidence
    if not partner:
        assert evidence is None
        return
    assert len(evidence.positions) == count
    for unit in ("gene", "species"):
        enumerate_masks(node, sides, external, unit, evidence)


@pytest.mark.parametrize(
    "node",
    [
        (X, Y),
        (X, Y, "O1"),
        (X, Y, "S1"),
        ((X, "S1"), (Y, "S2")),
        (X, Y, "S1", "O1"),
        (X, Y, ("S1", "O1"), ("S2", "O2")),
        (X, Y, ("S1", "O1"), ("T1", "Z1"), "O2"),
        (("A1", "B1", ("S1", "O1")), Y, ("S2", "Z1")),
        ((("A1", "O1"), "B1"), Y, ("S1", "O2")),
        (((X, ("S1", "S2", "O1")), ("S3", "T1")), Y, ("T2", "Z1")),
        (("S1", "S2"), ("O1", ("S3", (X, Y)))),
        (("A1", "B2", "A3"), ("A2", "B1"), (("S1", "B3"), "O1")),
        ((X, ("S1", "O1")), (Y, ("S2", "O2")), ("S3", "Z1")),
        (("A1", "B1", "S1"), ("A2", "B2", "S2"), "S3", "O1"),
    ],
)
def test_deliberate_masks(node):
    check_tree(node)


def test_random_masks():
    rng = random.Random(91721)
    for i in range(96):
        nodes = [X, Y] if i % 3 == 0 else list(X + Y)
        nodes.extend(["A3", "S1", "S2", "T1", "O1"])
        nodes.extend(rng.sample(["S3", "T2", "Z1", "O2"], i % 5))
        while len(nodes) > 1:
            rng.shuffle(nodes)
            size = min(len(nodes), rng.choice([2, 2, 2, 3, 4]))
            nodes.append(tuple(nodes.pop() for _ in range(size)))
        check_tree(nodes[0])


def run(root, ps="1,0.9,0.75,0.5", name="out"):
    out = root / name
    loss.run(root, root / "anchors", root / "trees.zip", ps, out)
    assert sorted(p.name for p in out.iterdir()) == ["branches.tsv", "pairs.tsv"]
    return table(out / "pairs.tsv"), table(out / "branches.tsv")


def expectations(row):
    return tuple(
        row[k]
        for k in (
            "expected_focal_retained",
            "expected_new_focal_from_inherited",
            "expected_new_focal_from_other",
            "expected_inherited_remaining",
            "expected_so_coverage",
        )
    )


def test_shared_parity_one_pass_and_zero_branches(tmp_path):
    cases = {
        "recent": "(((A1,C1,A3),(B1,D1)),((A2,C2),(B2,D2)),(S1,O1));",
        "reversed": "(((A1,B2),S2,T1),((A2,B1),S1,T2),O1);",
        "sequence": "(((A1,B1),T1),((A2,B2),T2),O1);",
        "star": "(A1,A2,B1,B2,S1,O1);",
        "single": "((A1,A2,S1),B1,B2,O1);",
        "multiple": RECENT,
        "copy": "((A1,B1),B2,S1,O1);",
        "tree": None,
    }
    groups = {Q: "ABCD", "left": "AC", "right": "BD", "p": "ABCDST", "s": "ST", "root": "ABCDSTO"}
    panel(tmp_path, cases, "OTSDCBA", groups, "ABCDST", "A")
    raw = tmp_path / "anchors"
    (raw / "T.anchors").write_bytes(b"")
    a = raw / "A.anchors"
    with a.open("a", encoding="utf-8") as stream:
        stream.write("###\nA1.recent A2.recent 1\n###\nA1.multiple A3.multiple 1\n")
    baseline = tmp_path / "baseline"
    loss.shared.run(tmp_path, raw, tmp_path / "trees.zip", baseline)
    with patch.object(loss, "FamilyTree", wraps=loss.FamilyTree) as parse:
        pairs, branches = run(tmp_path)
    assert Counter(call.args[1] for call in parse.call_args_list) == Counter(k for k, v in cases.items() if v)
    original = table(baseline / "pairs.tsv")
    assert len(pairs) == len(original) > 4 * len(cases)
    for row, old in zip(pairs, original, strict=True):
        for key in row.keys() & old.keys():
            assert row[key] == old[key]
        if old["topology"] != "cross":
            assert (row["components"], row["witness_species_count"], row["min_gene_removals"]) == ("NA",) * 3
    ab = {r["og_id"]: r for r in pairs if r["species_a"] == "A" and r["species_b"] == "B"}
    assert "multiple" not in ab
    assert ab["single"]["state"] == "same_species"
    assert ab["reversed"]["witness_anchored"] == "1"
    assert ab["reversed"]["witness_gene1"] == "S2.reversed"
    assert ab["reversed"]["witness_species_count"] == "2"
    assert ab["sequence"]["witness_anchored"] == "0"
    assert ab["sequence"]["witness_species"] == "T"
    assert ab["recent"]["state"] == "focal"
    assert ab["copy"]["missing_genes"] == "A2.copy"
    assert ab["tree"]["state"] == "missing_tree"
    old_rows = table(baseline / "branches.tsv")
    assert len(old_rows) == 7 + len(groups) - 1
    assert len(branches) == 8 * len(old_rows)
    for row, (old, unit, p) in zip(branches, product(old_rows, ("gene", "species"), (1, 0.9, 0.75, 0.5)), strict=True):
        assert (row["unit"], float(row["p"])) == (unit, p)
        for key in row.keys() & old.keys():
            assert row[key] == old[key]
        assert (row["missing_beds"], row["missing_anchors"], row["empty_anchors"]) == ("O", "O", "T")
        if not int(row["eligible"]):
            assert expectations(row) == ("NA",) * 5
        elif p == 1:
            assert tuple(map(float, expectations(row))) == (
                int(row["focal"]),
                0,
                0,
                int(row["inherited"]),
                int(row["both_present"]),
            )


def test_published_counts_minima_and_transitions(tmp_path):
    cases = {
        "retained": RECENT,
        "inherited": "(((A1,B1),(S1,O1)),(A2,B2,S2));",
        "ambiguous": "((A1,B1),(A2,B2),(S1,O1),S2);",
        "noO": "(((A1,B1),S1),(A2,B2,S2));",
        "noS": "((A1,B1),(A2,B2),O1);",
        "bare": "((A1,B1),(A2,B2));",
        "same": "((A1,A2),B1,B2,S1,O1);",
    }
    panel(tmp_path, cases)
    pairs, rows = run(tmp_path, "0,0.5,1,1e-100")
    assert len(pairs) == len(cases)
    by_og = {r["og_id"]: r for r in pairs}
    inherited, ambiguous = by_og["inherited"], by_og["ambiguous"]
    for r in (inherited, ambiguous):
        assert tuple(int(r[f"n_{k}"]) for k in loss.Counts._fields) == (2, 1, 1, 1)
        assert json.loads(r["components"]) == [[1, 1, 0, 1]]
        assert (r["min_gene_removals"], r["min_species_removals"]) == ("1", "NA")
    assert inherited["position_groups"] == "[[1,1]]"
    assert ambiguous["position_groups"] == "[]"
    assert by_og["retained"]["min_species_removals"] == "0"
    assert by_og["noO"]["state"] == "inherited"
    assert by_og["noS"]["n_sister_genes"] == by_og["bare"]["n_outside_genes"] == "0"
    assert by_og["same"]["n_sister_genes"] == "NA"
    for row in rows:
        if row["branch_id"] != Q:
            assert row["quartets"] == "0"
            assert expectations(row) == ("NA",) * 5
            continue
        assert [int(row[k]) for k in ("eligible", "sister_present", "outside_present", "both_present")] == [6, 4, 4, 3]
        p = float(row["p"])
        if row["unit"] == "gene":
            assert row["focal_possible"] == "3"
            expected = p * p, p * p * (1 - p), p * p * (1 - p), 2 * p * p, p * p + 2 * p * p * (2 - p)
        else:
            assert row["focal_possible"] == "1"
            expected = p * p, 0, 0, 2 * p, 3 * p * p
        assert tuple(map(float, expectations(row))) == pytest.approx(expected, abs=0, rel=1e-13)


def test_unresolved_and_absent_anchors(tmp_path):
    panel(tmp_path, {"g": OLD}, groups={Q: "AB"})
    pairs, rows = run(tmp_path, [0.2])
    assert len(pairs) == 1
    assert pairs[0]["state"] == "unresolved_parent"
    assert pairs[0]["position_groups"] == "NA"
    assert all(expectations(r) == ("NA",) * 5 for r in rows)
    (tmp_path / "anchors/A.anchors").write_bytes(b"")
    pairs, rows = run(tmp_path, [0.2], "zero")
    assert not pairs
    assert len(rows) == 10
    assert all(r["empty_anchors"] == "A" and r["quartets"] == "0" for r in rows)


def test_unresolved_daughters_do_not_request_a_tree(tmp_path):
    panel(tmp_path, {"g": "(BAD);"}, groups={Q: "ABS"})
    pairs, rows = run(tmp_path, [1])
    assert not pairs
    focal = [r for r in rows if r["branch_id"] == Q]
    assert len(focal) == 2
    assert all(r["status"] == "unresolved_daughters" and r["quartets"] == "0" for r in focal)


def test_components_with_straddling_species_and_an_extra_witness(tmp_path):
    # S3 and S2 still witness inheritance if the preferred anchor S1,S2
    # loses S1. All three copies must be considered.
    tree = "(((A1,B1),(S1,S3,T1,O1)),((A2,B2),(S2,Z1)));"
    groups = {Q: "AB", "p": "ABST", "s": "ST", "outgroup": "OZ"}
    panel(tmp_path, {"g": tree}, "ABSTOZ", groups, "ABS", "S")
    pairs, rows = run(tmp_path, [0.5])
    (row,) = (r for r in pairs if r["branch_id"] == Q)
    assert row["witness_anchored"] == "1"
    assert row["position_groups"] == "[[1,2]]"
    assert row["components"] == "[[1,1,0,1],[3,1,1,1]]"
    assert row["min_gene_removals"] == row["min_species_removals"] == "2"
    gene, species = (r for r in rows if r["branch_id"] == Q)
    # Each offshoot contributes a disjoint gene event. Only one can work
    # with whole species, after removing both S and Z.
    assert float(gene["expected_new_focal_from_inherited"]) == (1 + 7) / 64
    assert float(species["expected_new_focal_from_inherited"]) == 1 / 16
    assert float(gene["expected_inherited_remaining"]) == 0.375
    assert float(species["expected_inherited_remaining"]) == 0.5


def test_full_retention_cross_check_without_one_in_grid(tmp_path):
    panel(tmp_path, {"g": RECENT})
    score_original = loss.Projection.score

    def inconsistent(self, a, b):
        return score_original(self, a, b)._replace(state="ambiguous")

    with patch.object(loss.Projection, "score", inconsistent), pytest.raises(ValueError, match="full gene retention"):
        run(tmp_path, [0.5])
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize(
    "bad",
    [
        "",
        " ",
        [],
        "1,",
        ",0",
        "0,,1",
        "1,1.0",
        "0,-0",
        "-.01",
        "1.01",
        "nan",
        "Inf",
        "-inf",
        "1e999",
        "x",
        "-1e-500",
        "1.00000000000000001",
    ],
)
def test_invalid_retentions(tmp_path, bad):
    with pytest.raises(ValueError):
        run(tmp_path, bad)
    assert not list(tmp_path.iterdir())


def test_isolated_cli_determinism_and_refusal(tmp_path):
    panel(tmp_path, {"g": RECENT, "z": OLD})
    args = [
        sys.executable,
        "-I",
        "-B",
        SCRIPT,
        "--panel",
        tmp_path,
        "--anchors",
        tmp_path / "anchors",
        "--gene-trees",
        tmp_path / "trees.zip",
        "--out",
    ]
    out = tmp_path / "first"
    repeated = tmp_path / "new/repeat"
    for path in (out, repeated):
        subprocess.run([*args, path, "--retentions", "1,0.9,0.75,0.5"], check=True)
    for path, ps in ((out, "0.6"), (tmp_path / "invalid", "1,1")):
        result = subprocess.run([*args, path, "--retentions", ps], capture_output=True)
        assert result.returncode == 2
        assert b"error:" in result.stderr and b"Traceback" not in result.stderr
    assert not (tmp_path / "invalid").exists()
    for name in ("pairs.tsv", "branches.tsv"):
        assert (out / name).read_bytes() == (repeated / name).read_bytes()
    run(tmp_path, [0.1])
    assert (tmp_path / "out/pairs.tsv").read_bytes() == (out / "pairs.tsv").read_bytes()


def test_late_failure_and_exclusive_output(tmp_path):
    panel(tmp_path, {"a": RECENT, "z": "((A1,B1),BAD);"})
    original = set(tmp_path.iterdir())
    with pytest.raises(ValueError, match="mismatched leaf"):
        run(tmp_path)
    assert set(tmp_path.iterdir()) == original
    with ZipFile(tmp_path / "trees.zip", "a") as archive:
        archive.writestr("../z_root.nwk", "(A1.z);")
    with pytest.raises(ValueError, match="invalid tree path"):
        run(tmp_path)
    save(tmp_path / "anchors/A.anchors", "###\n")
    with pytest.raises(ValueError, match="empty anchors"):
        run(tmp_path)
    assert set(tmp_path.iterdir()) == original


def test_output_race_and_dangling_symlink(tmp_path):
    panel(tmp_path, {"g": OLD})
    out = tmp_path / "out"
    out.symlink_to(tmp_path / "dangling")
    with pytest.raises(FileExistsError):
        run(tmp_path)
    assert out.is_symlink() and not out.exists()
    concurrent = tmp_path / "concurrent"
    parse = loss.FamilyTree

    def race(*args):
        concurrent.mkdir()
        (concurrent / "other").write_bytes(b"preserve")
        return parse(*args)

    with patch.object(loss, "FamilyTree", race), pytest.raises(FileExistsError):
        run(tmp_path, name="concurrent")
    assert {p.name: p.read_bytes() for p in concurrent.iterdir()} == {"other": b"preserve"}
