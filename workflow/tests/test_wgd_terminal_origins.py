"""Whole-report checks on synthetic memberships, self links and unrooted trees."""

import random
import sys
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import pytest

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_terminal_origins.py"
sys.path[:0] = [str(HERE), str(SCRIPT.parent)]
try:
    import test_wgd_family_edges as family
    import wgd_terminal_origins as audit
finally:
    del sys.path[:2]


CLADES = {"P": "AB", "Q": "ABC", "R": "ABCD", "F": "ABCDS", "U": "ABCDST"}
CHERRY = "((A1,A2),B1,O1)"
OLD = "(((A1,B1),(A2,B2)),C1,O1)"


def has_metric(pair, name):
    if name in pair:
        return pair[name] == "1"
    if name in audit.REASONS:
        return pair["reason"] == name
    for prefix in ("eligible", "assigned", "all_focal"):
        if name.startswith(prefix + "_"):
            return pair[prefix] == "1" and has_metric(pair, name[len(prefix) + 1 :])
    raise KeyError(name)


def counts(row, pairs, route=False):
    for prefix, suffix in (("", "pairs"), ("unique_", "ogs"), ("exact_", "ogs")):
        group = [p for p in pairs if not prefix or p[prefix[:-1]] == "1"]
        assert int(row[prefix + suffix]) == len(group)
        totals = {}
        for field, value in row.items():
            if field == prefix + suffix or not field.startswith(prefix) or not field.endswith("_" + suffix):
                continue
            name = field[len(prefix) : -len(suffix) - 1]
            totals[name] = int(value)
            assert totals[name] == sum(has_metric(p, name) for p in group), field
        if not route:
            assert totals["eligible"] + sum(totals[k] for k in audit.REASONS) == len(group)
            assert totals["eligible"] == (
                totals["terminal"]
                + totals["eligible_witnessed"]
                + totals["eligible_assigned"]
                - totals["eligible_assigned_witnessed"]
                + totals["unresolved"]
            )


def run(root, name="out"):
    out = root / name
    audit.run(root, root / "self", root / "zip", out)
    assert {p.name for p in out.iterdir()} == {"tips.tsv", "pairs.tsv", "routes.tsv"}
    pairs, tips, routes = (family.read(out / f"{key}.tsv") for key in ("pairs", "tips", "routes"))
    assert len(tips) == len(family.SPECIES)
    assert [r["branch_id"] for r in tips] == sorted({r["branch_id"] for r in tips})
    for row in tips:
        subset = [p for p in pairs if p["species"] == row["species"]]
        assert all(p["branch_id"] == row["branch_id"] for p in subset)
        assert int(row["candidate_ogs"]) == len({p["og_id"] for p in subset})
        assert int(row["multiple_ogs"]) + int(row["unique_ogs"]) == int(row["candidate_ogs"])
        counts(row, subset)
    keys = [(r["branch_id"], r["ancestor_id"]) for r in routes]
    assert keys == sorted({(p["branch_id"], p["ancestor_id"]) for p in pairs if p["assigned"] == "1"})
    for row in routes:
        subset = [p for p in pairs if (p["species"], p["ancestor_id"]) == (row["species"], row["ancestor_id"])]
        counts(row, subset, route=True)
    for p in pairs:
        assert p["exact"] == str(int(p["copies"] == "2"))
        assert p["unique"] == str(int(p["candidate_pairs"] == "1"))
        assert p["eligible"] == str(int(not p["reason"]))
        assert p["assigned"] == str(int(p["ancestor_hits"] == "1"))
        assert p["anchored"] <= p["witnessed"] <= p["witness_testable"]
        if p["terminal"] == "1":
            assert p["eligible"] == "1" and p["witnessed"] == p["ancestor_hits"] == "0"
    return pairs, {r["species"]: r for r in tips}, routes


def compare_family(root, pairs):
    out = root / "internal"
    audit.edges.run(root, root / "self", root / "zip", out)
    events = {(e["branch_id"], e["og_id"], e["event_id"]): e for e in family.read(out / "events.tsv")}
    placed = {(r["x"], r["y"]): r for r in family.read(out / "pairs.tsv") if r["state"] == "placed"}
    for p in pairs:
        r = placed.pop((p["x"], p["y"]), None)
        if r is None:
            assert not p["ancestor_id"] and not p["event_id"]
            continue
        key = p["ancestor_id"], p["og_id"], p["event_id"]
        assert key == (r["branch_id"], r["og_id"], r["event_id"])
        for k in ("all_focal", "both_anchors"):
            assert events[key][k] == p[k]
        for k in ("species", "candidate_pairs", "copies", "chrom_x", "chrom_y"):
            assert r[k] == p[k]
    assert not placed


def test_same_physical_seeds_and_events(tmp_path):
    cases = {
        "terminal": (CHERRY, "A12 A21 A12"),
        "outside": ("(((A1,A2),A3),B1,O1)", "A12"),
        "inside": ("(((A1,A3),A2),B1,O1)", "A12"),
        "gap": (CHERRY, "A12", "A3"),
        "old": (OLD, "A12 B12"),
        "nested": ("(((((A1,B1),(A2,B2)),B3),(A3,B4)),C1,O1)", "A12 B14"),
        "wider": ("(((A1,C1),(A2,C2)),D1,O1)", "A12"),
        "many": (OLD, "A12 A21 A13", "A3"),
        "two": ("((((A1,A3),B1),(A2,B2)),C1,O1)", "A12 A13"),
        "star": ("(A1,A2,B1,B2,C1,O1)", "A12"),
        "none": (OLD, ""),
    }
    family.panel(tmp_path, cases, CLADES)
    with (
        patch.object(audit, "FamilyTree", wraps=audit.FamilyTree) as parse,
        patch.object(audit.inputs, "membership", wraps=audit.inputs.membership) as membership,
    ):
        pairs, tips, routes = run(tmp_path)
    assert parse.call_count == len(cases) - 1
    membership.assert_called_once()
    compare_family(tmp_path, pairs)
    a = [r for r in pairs if r["species"] == "A"]
    assert len(a) == 12
    assert [p["og_id"] for p in a if p["terminal"] == "1"] == ["gap", "outside", "terminal", "two"]
    assert [p["og_id"] for p in a if p["unresolved"] == "1"] == ["inside", "star"]
    assert [(p["y"], p["reason"], p["unique"]) for p in a if p["og_id"] == "many"] == [
        ("many@A2", "", "0"),
        ("many@A3", "missing_copy", "0"),
    ]
    row = tips["A"]
    assert [
        row[k] for k in ("candidate_ogs", "unique_ogs", "exact_ogs", "unique_terminal_ogs", "exact_terminal_ogs")
    ] == ["10", "8", "4", "3", "1"]
    nested = [p for p in pairs if p["og_id"] == "nested"]
    assert [p["all_focal"] for p in nested] == ["0", "1"]
    assert all(p["both_anchors"] == "0" for p in nested)
    assert next(p for p in a if p["og_id"] == "wider")["reason"] == "missing_sister"
    p, q = [r for r in routes if r["species"] == "A"]
    assert [p[k] for k in ("ancestor_id", "pairs", "unique_ogs", "exact_ogs", "unique_all_focal_ogs")] == [
        "P",
        "4",
        "2",
        "1",
        "1",
    ]
    assert q["ancestor_id"] == "Q" and q["eligible_pairs"] == "0"


def test_sister_witness_is_per_species_and_searches_all_links(tmp_path):
    tree = "(((A1,B1,B2),(A2,B3)),C1,O1)"
    family.panel(
        tmp_path,
        {
            "linked": (tree, "A12 B12 B23"),
            "same": (tree, "A12 B12"),
            "sequence": (OLD, "A12"),
            "missing": (OLD, "A12 B13", "B3"),
            "bare": ("((A1,B1),(A2,B2))", "A12 B12"),
            "root": ("((O1,A1),(O2,A2))", "O12 A12"),
        },
        CLADES,
    )
    pairs, tips, routes = run(tmp_path)
    a = {r["og_id"]: r for r in pairs if r["species"] == "A"}
    linked = a["linked"]
    assert [linked[k] for k in ("witness_gene1", "witness_gene2", "anchored_gene1", "anchored_gene2")] == [
        "linked@B1",
        "linked@B3",
        "linked@B2",
        "linked@B3",
    ]
    assert a["same"]["anchor_testable"] == "1"
    assert a["missing"]["anchor_testable"] == "0"
    for og in ("sequence", "same", "missing"):
        assert a[og]["witnessed"] == "1" and a[og]["anchored"] == "0"
    for r in (a["bare"], next(p for p in pairs if p["species"] == "O")):
        assert r["reason"] == "no_outgroup"
        assert r["witness_no_outgroup"] == r["anchored"] == "1"
    assert not tips["O"]["outside_taxa"]
    assert next(r for r in routes if r["species"] == "A")["exact_anchored_ogs"] == "1"

    root = tmp_path / "complement"
    cases = {
        "g": ("(((A1,B1),(A2,C1)),D1,O1)", "A12"),
        "second": ("(((A1,B1,C1),(A2,B2,C2)),D1,O1)", "A12 C12"),
    }
    family.panel(root, cases, {**CLADES, "P": "BC"})
    pairs, _, routes = run(root)
    p, second = [r for r in pairs if r["species"] == "A"]
    assert p["assigned"] == "1" and p["witness_testable"] == p["witnessed"] == "0"
    assert (second["witness_species"], second["anchored_species"]) == ("B", "C")
    route = next(r for r in routes if r["species"] == "A")
    assert route["exact_ogs"] == "2" and route["exact_witness_testable_ogs"] == "1"


def test_missing_and_unresolved(tmp_path):
    cases = {
        "absent": (None, "A12", "A1 A2"),
        "copy": ("(A1,A3,B1,B2,O1)", "A12", "A2"),
        "noS": ("((A1,A2),O1,D1)", "A12", "B1"),
        "noO": ("((A1,A2),B1,B2)", "A12"),
        "both": ("(A1,A2)", "A12"),
    }
    family.panel(tmp_path, cases, CLADES)
    pairs, tips, _ = run(tmp_path)
    assert {r["og_id"]: r["reason"] for r in pairs} == {
        "absent": "missing_tree",
        "copy": "missing_copy",
        "noS": "missing_sister",
        "noO": "no_outgroup",
        "both": "missing_sister",
    }
    assert tips["A"]["eligible_pairs"] == tips["A"]["unresolved_pairs"] == "0"
    assert all(p["witnessed"] == p["terminal"] == "0" for p in pairs)
    assert pairs[0]["missing_genes"] == "absent@A1,absent@A2"
    assert next(p for p in pairs if p["og_id"] == "copy")["missing_genes"] == "copy@A2"

    root = tmp_path / "poly"
    groups = {k: v for k, v in CLADES.items() if k != "P"}
    family.panel(root, {"g": ("(((A1,D1,B1),(A2,D2,B2)),S1,O1)", "A12 B12")}, groups)
    pairs, _, _ = run(root)
    compare_family(root, pairs)
    for p in pairs:
        assert p["reason"] == "unresolved_parent" and p["ancestor_id"] == "R"
        assert p["witness_testable"] == p["witnessed"] == "0"

    root = tmp_path / "above"
    groups = {k: v for k, v in CLADES.items() if k != "Q"}
    family.panel(root, {"g": (OLD, "A12")}, groups)
    with patch.object(audit.edges, "observe", wraps=audit.edges.observe) as observe:
        (p,), _, _ = run(root)
    assert any(c.args[0].status == "unresolved_parent" for c in observe.call_args_list)
    assert p["witnessed"] == "1" and p["tested_ancestors"] == "0"


def test_multiple_provisional_hits_are_withheld(tmp_path):
    family.panel(tmp_path, {"g": (OLD.replace("O1", "D1,O1"), "A12")}, CLADES)
    with patch.object(audit.edges, "split", return_value=(("g@A1", "g@B1"), ("g@A2", "g@B2"))):
        (p,), _, routes = run(tmp_path)
    assert p["ancestor_hits"] == "2" and p["ambiguous"] == "1"
    assert p["assigned"] == p["all_focal"] == "0"
    assert not (p["ancestor_id"] or p["event_id"] or routes)


def test_reroot_and_explicit_edge_sides(tmp_path):
    rng = random.Random(103)
    first, second, edges = {}, {}, {}
    for i in range(75):
        og = f"g{i}"
        sides, tree, rerooted = family.random_tree(rng, i % 3)
        edges[og] = sides
        first[og] = tree, "A12 A13 A23 B12"
        second[og] = rerooted, "B21 A32 A31 A21"
    family.panel(tmp_path, first, CLADES)
    family.panel(tmp_path / "re", dict(reversed(second.items())), dict(reversed(CLADES.items())))
    pairs, _, _ = run(tmp_path)
    run(tmp_path / "re")
    assert family.snapshot(tmp_path / "out") == family.snapshot(tmp_path / "re/out")
    compare_family(tmp_path, pairs)
    assert len(pairs) == 300
    for p in pairs:
        og = p["og_id"]
        sides = edges[og]
        x, y = (p[k].split("@")[1] for k in ("x", "y"))
        sister = ["B1", "B2"] if p["species"] == "A" else ["A1", "A2", "A3"]
        assert p["eligible"] == "1"
        assert int(p["terminal"]) == (frozenset((x, y)) in sides)
        # Small independent oracle using both sides of each undirected edge.
        cross = {
            (og + "@" + s, og + "@" + t)
            for s in sister
            for t in sister
            if any({x, s} <= side and not {y, t} & side for side in sides)
        }
        assert int(p["witnessed"]) == int(p["anchored"]) == bool(cross)
        if cross:
            for k in ("witness", "anchored"):
                assert (p[k + "_gene1"], p[k + "_gene2"]) in cross


def test_loss_can_mimic_a_terminal_origin(tmp_path):
    # An A/B duplication left B1,B2 plus an older B paralog B3.
    retained = "((((A1,B1),(A2,B2)),B3),C1,O1)"
    lost = "(((A1,A2),B3),C1,O1)"
    for name, tree in (("retained", retained), ("loss", lost), ("recent", "((B3,(A2,A1)),O1,C1)")):
        root = tmp_path / name
        family.panel(root, {f"g{i}": (tree, "A12") for i in range(8)}, CLADES)
        _, tips, _ = run(root)
        key = "assigned_witnessed" if name == "retained" else "terminal"
        assert tips["A"][f"exact_{key}_ogs"] == "8"
    assert family.snapshot(tmp_path / "loss/out") == family.snapshot(tmp_path / "recent/out")


def test_inventories_no_candidates_and_invalid_arms(tmp_path):
    family.panel(tmp_path, {"g": (OLD, "A12 B12")}, CLADES)
    (tmp_path / "bed/B.bed").unlink()
    (p,), tips, _ = run(tmp_path)
    assert p["witnessed"] == tips["B"]["missing_bed"] == "1"
    assert p["anchored"] == tips["B"]["missing_anchor"] == "0"
    a, b = (tmp_path / f"self/{sp}.anchors" for sp in "AB")
    b.write_bytes(b"")
    a.write_bytes(b"###\ng@A1 g@A2 1\ng@A2 g@A1 1\n")
    pairs, tips, routes = run(tmp_path, "overlap")
    assert tips["A"]["invalid_arms"] == "1" and not (pairs or routes)
    a.write_bytes(b"")
    for mode in ("empty", "absent"):
        with (
            patch.object(audit.inputs, "membership", wraps=audit.inputs.membership) as membership,
            patch.object(audit, "FamilyTree", side_effect=AssertionError),
        ):
            pairs, tips, routes = run(tmp_path, mode)
        membership.assert_called_once()
        assert not (pairs or routes)
        assert tips["A"]["empty_anchor"] == str(int(mode == "empty"))
        assert tips["B"]["missing_anchor"] == str(int(mode == "absent"))
        if mode == "empty":
            a.unlink()
            b.unlink()
    (tmp_path / "bed/A.bed").write_bytes(b"")
    with pytest.raises(ValueError, match="empty BED"):
        run(tmp_path, "bad")
    assert not (tmp_path / "bad").exists()


def test_cli_opaque_ids_and_no_clobber(tmp_path):
    og, sp, chrom = "Ω:'[];|", "café|=:A", "01:'-α"
    family.panel(tmp_path, {og: (OLD, "A12 B12")}, CLADES, {"A": sp}, {(og, "A2"): chrom})
    out = tmp_path / "new"
    args = (SCRIPT, "--panel", tmp_path, "--anchors", tmp_path / "self", "--gene-trees", tmp_path / "zip", "--out", out)
    result = family.cli(*args)
    assert result.returncode == 0 and not (result.stdout or result.stderr)
    p = next(r for r in family.read(out / "pairs.tsv") if r["species"] == sp)
    assert (p["chrom_x"], p["x"], p["anchored_gene1"]) == (chrom, og + "@A2", og + "@B2")
    original = family.snapshot(out)
    again = family.cli(*args)
    assert again.returncode == 2 and "already exists" in again.stderr and not again.stdout
    assert family.snapshot(out) == original


def test_invalid_inputs_no_partial_output(tmp_path):
    family.panel(tmp_path, {"g": (OLD, "A12"), "z": (OLD, "A12")}, CLADES)
    out = tmp_path / "new"

    def reject(message):
        result = family.cli(
            SCRIPT,
            "--panel",
            tmp_path,
            "--anchors",
            tmp_path / "self",
            "--gene-trees",
            tmp_path / "zip",
            "--out",
            out,
        )
        assert result.returncode == 2 and message in result.stderr and not result.stdout
        assert not out.exists()

    a = tmp_path / "self/A.anchors"
    raw = a.read_bytes()
    a.write_bytes(b"###\n")
    reject("empty anchors")
    a.write_bytes(b"###\ng@A1 alien 1\n")
    reject("absent from BED")
    a.write_bytes(raw)
    with ZipFile(tmp_path / "zip", "w") as archive:
        archive.writestr("g_root.nwk", "(g@A1,g@A2);")
        archive.writestr("z_root.nwk", "(z@A1,z@A1);")
    reject("duplicate or mismatched")
    a.write_bytes(b"")
    with ZipFile(tmp_path / "zip", "a") as archive:
        archive.writestr("other/z_root.nwk", "(z@A1,z@A2);")
    reject("duplicate or unknown")
