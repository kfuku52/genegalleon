"""Generated panels and an independent, explicit bipartition oracle."""

import json
import random
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import pytest

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parent / "support" / "wgd_family_edges.py"
BENCH = HERE / "benchmark_wgd_family_edges.py"
sys.path.insert(0, str(SCRIPT.parent))
try:
    import wgd_family_edges as tool
finally:
    sys.path.pop(0)

SPECIES = "ABCDSTO"
F = "f@1"
GROUPS = {"L": "AC", "R": "BD", F: "ABCD", "parent": "ABCDS", "up": "ABCDST"}
GOOD = "(((A1,B1),(A2,B2)),S1,(T1,O1))"
OLD = "(((A1,B1,S1),(A2,B2,S2)),T1,O1)"
UNION = "((((A1,B1),(A2,D1)),((C1,B2),(A3,B3))),S1,(T1,O1))"


def save(path, data):
    path.write_text(data, encoding="utf-8-sig")


def panel(root, cases, groups=GROUPS, names=None, chroms=None):
    """Each case supplies a tree, links like A12, and optional unobserved members."""
    bed, raw = root / "bed", root / "self"
    bed.mkdir(parents=True)
    raw.mkdir()
    species = {s: (names or {}).get(s, s) for s in SPECIES}
    clades = {**groups, **{f"tip:{v}": k for k, v in species.items()}}
    save(
        root / "hierarchy_branches.tsv",
        "descendant_taxa\tbranch_id\n"
        + "".join(f"{','.join(species[s] for s in taxa)}\t{k}\n" for k, taxa in clades.items()),
    )
    members = ["Orthogroup\t" + "\t".join(species.values())]
    beds, links = defaultdict(list), defaultdict(list)
    with ZipFile(root / "zip", "w") as archive:
        for i, (og, (tree, pairs, *gaps)) in enumerate(cases.items()):
            tokens = set(re.findall(r"[A-Z]\d+", " ".join([tree or "", *gaps])))
            ids = {g: f"{og}@{g}" for g in tokens}
            row = [og]
            for s, sp in species.items():
                copies = sorted(g for g in tokens if g[0] == s)
                row.append(", ".join(ids[g] for g in copies))
                for j, g in enumerate(copies):
                    start = i * 10000 + 4 * j
                    chrom = (chroms or {}).get((og, g), "chr1")
                    beds[sp].append(f"{chrom}\t{start}\t{start + 2}\t{ids[g]}\n")
            members.append("\t".join(row))
            for s, a, b in pairs.split():
                links[species[s]].append(f"###\n{ids[s + a]} {ids[s + b]} 1\n")
            if tree:
                quoted = {g: "'" + value.replace("'", "''") + "'" for g, value in ids.items()}
                text = re.sub(r"[A-Z]\d+", lambda m, q=quoted: q[m.group()], tree)
                archive.writestr(f"dir/{og}_root.nwk", (text + ";").encode("utf-8-sig"))
    save(root / "MCL_Orthogroups.tsv", "\n".join(members) + "\n")
    for sp, rows in beds.items():
        save(bed / f"{sp}.bed", "".join(rows))
    for sp, rows in links.items():
        save(raw / f"{sp}.anchors", "".join(rows))


def read(path):
    header, *rows = [s.split("\t") for s in path.read_text(encoding="utf-8").splitlines()]
    assert len(set(header)) == len(header)
    return [dict(zip(header, r, strict=True)) for r in rows]


def score(root, name="out"):
    out = root / name
    tool.run(root, root / "self", root / "zip", out)
    assert {p.name for p in out.iterdir()} == {"branches.tsv", "families.tsv", "pairs.tsv", "events.tsv"}
    branches, families, pairs, events = (read(out / f"{k}.tsv") for k in ("branches", "families", "pairs", "events"))
    placed = [(p["og_id"], p["x"], p["y"]) for p in pairs if p["state"] == "placed"]
    assert len(placed) == len(set(placed))
    b = {r["branch_id"]: r for r in branches}
    assert len(b) == len(branches)
    f = {r["og_id"]: r for r in families if r["branch_id"] == F}
    p = [r for r in pairs if r["branch_id"] == F]
    e = [r for r in events if r["branch_id"] == F]
    assert [int(b[F][k]) for k in ("families", "pairs", "events")] == [len(f), len(p), len(e)]
    assert int(b[F]["placed_ogs"]) == len({r["og_id"] for r in e})
    return b, f, p, e


def test_all_tips_constrain_but_extras_can_be_outside(tmp_path):
    cases = {
        "good": (GOOD, "A12"),
        "extra": ("((((A1,B1),(A2,B2)),A3),S1,(T1,O1))", "A12"),
        "inside": (GOOD.replace("A1", "(A1,A3)"), "A12"),
        "third": ("(((A1,B1),(A2,B2),A3),S1,(T1,O1))", "A12"),
        "middle": ("((A1,B1),(A2,B2),S1,(T1,O1))", "A12"),
        "old": (OLD, "A12"),
        "out": (GOOD.replace("B1", "(B1,O2)"), "A12"),
        "sister": (GOOD.replace("B2", "(S2,B2)"), "A12"),
        "one": ("(((A1,B1),A2),S1,O1)", "A12"),
        "young": ("((((A1,C1),(A2,C2)),B1),S1,O1)", "A12"),
        "noS": ("(((A1,B1),(A2,B2)),O1)", "A12", "S1"),
        "noO": ("(((A1,B1),(A2,B2)),S1)", "A12", "O1"),
        "noX": (GOOD.replace("A1", "A3"), "A12", "A1"),
        "absent": (None, "A12", "A1 A2"),
    }
    panel(tmp_path, cases)
    with patch.object(tool, "FamilyTree", wraps=tool.FamilyTree) as parse:
        b, families, pairs, events = score(tmp_path)
    assert parse.call_count == len(cases) - 1
    results = {p["og_id"]: p["state"] for p in pairs}
    assert [results[k] for k in cases] == [
        "placed",
        "placed",
        "placed",
        "unresolved_split",
        "unresolved_split",
        "external_gene",
        "external_gene",
        "external_gene",
        "insufficient_daughters",
        "insufficient_daughters",
        "missing_sister",
        "no_outgroup",
        "missing_copy",
        "missing_tree",
    ]
    assert b[F]["all_focal_ogs"] == "2"
    assert b["L"]["placed_ogs"] == b["parent"]["placed_ogs"] == "1"
    assert b["up"]["placed_ogs"] == "0"
    assert families["noS"]["sister_species"] == families["noO"]["outside_species"] == ""
    assert families["out"]["n_outside_genes"] == "3"
    assert next(p for p in pairs if p["og_id"] == "noX")["missing_genes"] == "noX@A1"
    assert {e["og_id"]: e["extra_focal_genes"] for e in events} == {"extra": "1", "inside": "0", "good": "0"}


def test_same_split_flags_and_omissions(tmp_path):
    parallel = "((((A1,B1),(A2,B2)),((A3,B3),(A4,B4))),S1,(T1,O1))"
    panel(
        tmp_path,
        {
            "both": (GOOD, "A12 A12 A21 B21"),
            "a": (GOOD, "A12"),
            "a2": (GOOD, "A12"),
            "b": (GOOD, "B12"),
            "double": (parallel, "A12 A34"),
            "union": (UNION, "A12 B23"),
        },
        chroms={("double", g): "chr2" for g in ("A3", "A4")},
    )
    b, f, p, e = score(tmp_path)
    row = b[F]
    assert [row[k] for k in ("families", "pairs", "events", "multiple_ogs", "both_anchors_ogs")] == [
        "6",
        "9",
        "8",
        "2",
        "1",
    ]
    assert f["union"]["both_species_events"] == f["union"]["both_anchors_events"] == "0"
    assert f["union"]["complementary_events"] == "2"
    assert row["both_species_ogs"] == "5"
    assert row["all_focal_ogs"] == "4"
    assert row["min_placed_ogs_after_chromosome"] == "4"
    assert row["min_placed_ogs_after_species"] == "3"
    assert sum(int(r["pairs"]) for r in e) == len(p)
    assert len({r["event_id"] for r in e if r["og_id"] == "double"}) == 2


def test_candidate_pairs_and_membership_include_missing_copies(tmp_path):
    panel(
        tmp_path,
        {
            "many": ("(((A1,B1,C1,D1),(A2,B2,C2,D2)),S1,O1)", "A12 A12 A21 B21 C12 D12"),
            "gap": (GOOD, "A12", "A3"),
            "mixed": (GOOD, "A12 B12", "A3"),
            "missing": (GOOD, "A12 A13 A31", "A3"),
            "elsewhere": (GOOD.replace("A1", "((A1,C1),(A3,C2))"), "A12 A13 B12"),
            "absent": (None, "A12 A23", "A1 A2 A3"),
        },
    )
    # Both arms of this block overlap, so A13 is not a candidate in gap.
    with (tmp_path / "self/A.anchors").open("a", encoding="utf-8") as anchors:
        anchors.write("###\ngap@A1 gap@A3 1\ngap@A3 gap@A1 1\n")
    branches, families, pairs, events = score(tmp_path)
    many = [(p["species"], p["candidate_pairs"]) for p in pairs if p["og_id"] == "many"]
    assert many == [(sp, "1") for sp in "ABCD"]
    # A13 in elsewhere places on L and A12 on F. Neither is unique.
    assert (branches["L"]["placed_ogs"], branches["L"]["unique_ogs"]) == ("1", "0")
    for og, states in (
        ("missing", ["placed", "missing_copy"]),
        ("elsewhere", ["placed", "insufficient_daughters"]),
        ("absent", ["missing_tree", "missing_tree"]),
    ):
        rows = [p for p in pairs if p["og_id"] == og and p["species"] == "A"]
        assert [p["state"] for p in rows] == states
        assert [p["candidate_pairs"] for p in rows] == ["2", "2"]
    assert families["missing"]["single_pair_events"] == "1"
    assert families["absent"]["unique_events"] == families["absent"]["exact_events"] == "0"

    # All observed focal genes are covered, even when membership includes A3.
    expected = {
        "many": (1, 1, 1, 1),
        "gap": (1, 0, 0, 0),
        "mixed": (1, 1, 1, 0),
        "missing": (0, 0, 0, 0),
        "elsewhere": (1, 0, 1, 0),
    }
    assert sorted(e["og_id"] for e in events) == sorted(expected)
    for e in events:
        og = e["og_id"]
        assert e["all_focal"] == e["both_species_all_focal"] == "1"
        assert int(e["both_all_focal"]) == (og in {"many", "mixed", "elsewhere"})
        for suffix in ("", "_all_focal"):
            assert tuple(int(e[k + suffix]) for k in ("unique", "unique_both", "exact", "exact_both")) == expected[og]


def test_daughters_and_coverage_must_coincide_on_one_event(tmp_path):
    separate = "((((A1,B1),(A2,B2)),((C1,D1),(C2,D2))),S1,O1)"
    nested = "((((A1,B1,C1),(A2,B2)),(C2,C3,D1)),S1,O1)"
    panel(
        tmp_path,
        {
            "apart": (separate, "A12 D12"),
            "twice": (separate, "A12 B12 C12 D12"),
            "repeat": ("((((A1,B1),(A2,B2)),((A3,D1),(A4,D2))),S1,O1)", "A12 A34"),
            "nested": (nested, "A12 B12 C12 C13"),
            "full": (GOOD, "A12 B12"),
        },
    )
    branches, families, _, events = score(tmp_path)
    row = branches[F]
    for flag in ("unique", "exact"):
        assert families["repeat"][f"{flag}_events"] == "0"
        assert families["apart"][f"{flag}_events"] == "2"
        assert families["apart"][f"{flag}_both_events"] == "0"
        assert families["twice"][f"{flag}_both_events"] == "2"
        assert (row[f"{flag}_events"], row[f"{flag}_ogs"]) == ("6", "4")
        assert (row[f"{flag}_both_events"], row[f"{flag}_both_ogs"]) == ("4", "3")

    # Only the outer split covers F. Only the inner one has unique suppliers.
    assert families["nested"]["all_focal_events"] == families["nested"]["exact_both_events"] == "1"
    for support in ("both", "unique", "unique_both", "exact", "exact_both", "both_species"):
        flag = f"{support}_all_focal"
        assert [e["og_id"] for e in events if e[flag] == "1"] == ["full"]
        assert families["nested"][f"{flag}_events"] == "0"
        assert row[f"{flag}_events"] == row[f"{flag}_ogs"] == "1"


def test_deep_arm_and_reused_node(tmp_path):
    # More levels than Python's usual recursion limit. All four physical
    # pairs meet at one node even though three links share genes.
    ladder = "(" * 1200 + "A1" + "".join(f",A{i})" for i in range(5, 1205))
    tree = GOOD.replace("A1", f"({ladder},A3)").replace("A2,", "(A2,A4),")
    panel(tmp_path, {"deep": (tree, "A12 A32 A14 B12")})
    with patch.object(tool, "split", wraps=tool.split) as inspect:
        _, _, pairs, events = score(tmp_path)
    assert sum(call.args[3].branch_id == F for call in inspect.call_args_list) == 1
    (e,) = events
    assert len(pairs) == len(json.loads(e["spanning_pairs"])) == 4
    assert (e["arm1_genes"], e["arm2_genes"]) == ("1203", "3")
    assert (e["arm1_species_a"], e["arm1_species_b"], e["n_anchor_species"]) == ("1", "1", "2")


def test_sequence_only_and_gaps(tmp_path):
    panel(
        tmp_path,
        {
            "full": (GOOD, "A12 B12"),
            "gap": (GOOD, "A12 B12", "A3"),
            "complement": (GOOD.replace("B2", "D1"), "A12"),
            "zero": (GOOD.replace("A", "C"), "C12"),
        },
    )
    (tmp_path / "bed/B.bed").unlink()
    (tmp_path / "self/C.anchors").write_bytes(b"")
    b, f, _, events = score(tmp_path)
    assert all(
        (r["missing_beds"], r["empty_anchors"], r["missing_anchors"]) == ("B", "C", "D,O,S,T") for r in b.values()
    )
    assert "zero" not in f
    assert f["gap"]["missing_gene_count"] == "1"
    assert [
        b[F][k] for k in ("all_focal_ogs", "complete_ogs", "incomplete_ogs", "both_species_ogs", "both_anchors_ogs")
    ] == [
        "3",
        "2",
        "1",
        "2",
        "0",
    ]
    assert sum(int(e["complementary_singletons"]) for e in events) == 1
    assert all(e["one_side"] == "1" and e["pairs_a"] == "1" for e in events)


def random_tree(rng, mode):
    """An undirected graph with known edge sides, serialized at two different roots."""
    graph = defaultdict(list)

    def join(nodes):
        parent = len(graph)
        for u in nodes:
            graph[parent].append(u)
            graph[u].append(parent)
        return parent

    def grow(nodes):
        while len(nodes) > 1:
            rng.shuffle(nodes)
            n = min(len(nodes), rng.choice([2, 2, 3, 4]))
            nodes = [join(nodes[:n])] + nodes[n:]
        return nodes[0]

    x, y = ["A1", "B2", "D1"], ["A2", "B1", "C1"]
    rest = ["S1", "S2", "O1", "O2", "T1"]
    if mode:
        rng.choice([x, y, rest]).append("A3")
        if mode == 2:
            x.append(rest.pop())
        top = join([grow(x), grow(y), grow(rest)])
    else:
        top = grow(x + y + rest + ["A3"])

    def visit(u, parent, text):
        if isinstance(u, str):
            return u if text else frozenset([u])
        nodes = [visit(v, u, text) for v in graph[u] if v != parent]
        if text:
            rng.shuffle(nodes)
            return "(" + ",".join(nodes) + ")90:1e-3"
        return frozenset().union(*nodes)

    sides = {visit(u, v, False) for u in graph for v in graph[u]}
    leaf = rng.choice(["A1", "B2", "S2", "T1"])
    other = visit(graph[leaf][0], leaf, True)
    return sides, visit(top, None, True), f"[&R]({leaf}:0,{other})"


def oracle(sides, x, y):
    valid = []
    for arm in sides:
        species = {g[0] for g in arm}
        if species <= set("ABCD") and species.intersection("AC") and species.intersection("BD"):
            valid.append(arm)
    matches = {frozenset([u, v]) for u in valid for v in valid if x in u and y in v and not u & v and u | v in sides}
    assert len(matches) <= 1
    return next(iter(matches), None)


def snapshot(folder):
    return {path.name: path.read_bytes() for path in folder.iterdir()}


def test_explicit_splits_reroot_and_child_order(tmp_path):
    rng = random.Random(317)
    first, second, expected = {}, {}, {}
    for i in range(150):
        og = f"g{i}"
        sides, tree, rerooted = random_tree(rng, i % 3)
        first[og] = tree, "A12 A13 A23 B12"
        second[og] = rerooted, "B21 A32 A31 A21"
        for sp, x, y in first[og][1].split():
            expected[og, sp + x, sp + y] = oracle(sides, sp + x, sp + y)
    panel(tmp_path, first)
    _, _, pairs, events = score(tmp_path)
    panel(tmp_path / "re", dict(reversed(second.items())))
    score(tmp_path / "re")
    assert snapshot(tmp_path / "out") == snapshot(tmp_path / "re/out")
    observed = {}
    for e in events:
        arms = []
        for name in ("arm1", "arm2"):
            mapping = json.loads(e[name])
            arms.append(frozenset(g for genes in mapping.values() for g in genes))
        spans = json.loads(e["spanning_pairs"])
        assert len(spans) == int(e["pairs"])
        assert all(x in arms[0] and y in arms[1] for sp, x, y, cx, cy in spans)
        observed[e["og_id"], e["event_id"]] = arms
    assert len(observed) == len(events) >= 50
    assert len(pairs) == len(expected)
    for p in pairs:
        og, x, y = p["og_id"], p["x"], p["y"]
        target = expected.pop((og, x.split("@")[1], y.split("@")[1]))
        if target is None:
            assert p["state"] != "placed" and not p["event_id"]
        else:
            arms = observed[og, p["event_id"]]
            assert x in arms[int(p["x_arm"]) - 1] and y in arms[2 - int(p["x_arm"])]
            assert frozenset(frozenset(g.split("@")[1] for g in a) for a in arms) == target
    assert not expected


def test_clades_and_fail_closed(tmp_path):
    groups = {k: v for k, v in GROUPS.items() if k != "parent"}
    panel(tmp_path, {"g": (GOOD, "A12")}, {**groups, "root": SPECIES})
    b, _, p, _ = score(tmp_path)
    assert "root" not in b
    assert b["tip:A"]["status"] == "tip"
    assert p[0]["state"] == b[F]["status"] == "unresolved_parent"
    del groups["L"]
    panel(tmp_path / "multi", {"g": (GOOD, "A12")}, groups)
    b, f, p, e = score(tmp_path / "multi")
    assert b[F]["status"] == "unresolved_daughters" and not (f or p or e)
    panel(tmp_path / "amb", {"g": (GOOD, "A12")})
    # A valid nested hierarchy cannot place a link twice. Inject a second
    # provisional hit to check that neither one reaches a report or minimum.
    with patch.object(tool, "split", return_value=(("g@A1", "g@B1"), ("g@A2", "g@B2"))):
        b, _, p, e = score(tmp_path / "amb")
    assert p[0]["state"] == "ambiguous" and not e
    assert all(row["placed_ogs"] == "0" for row in b.values())


def cli(*args):
    return subprocess.run([sys.executable, "-IB", *args], capture_output=True, text=True)


def test_opaque_ids_cli_and_no_clobber(tmp_path):
    og, sp, chrom = "Ω:'[];|", "café|=:A", "01:'-α"
    groups = {**GROUPS, "root": SPECIES}
    panel(tmp_path, {og: (GOOD, "A12")}, groups, {"A": sp}, {(og, "A2"): chrom})
    out = tmp_path / "new"
    args = (SCRIPT, "--panel", tmp_path, "--anchors", tmp_path / "self", "--gene-trees", tmp_path / "zip", "--out", out)
    result = cli(*args)
    assert result.returncode == 0, result.stderr
    (event,) = read(out / "events.tsv")
    assert json.loads(event["arm1"])[sp] == [og + "@A1"]
    assert json.loads(event["spanning_pairs"]) == [[sp, og + "@A1", og + "@A2", "chr1", chrom]]
    pair = next(r for r in read(out / "pairs.tsv") if r["branch_id"] == F)
    assert [pair[k] for k in ("species", "chrom_x", "x", "x_arm")] == [sp, chrom, og + "@A2", "2"]
    original = snapshot(out)
    again = cli(*args)
    assert again.returncode == 2 and "already exists" in again.stderr
    assert snapshot(out) == original


def test_inventory_arms_and_late_refusals(tmp_path):
    panel(tmp_path, {"g": (GOOD, "A12"), "z": (GOOD, "A12")})
    path = tmp_path / "self/A.anchors"
    path.write_text("###\ng@A1 g@A2 1\ng@A2 g@A1 1\n", encoding="utf-8")
    branches, f, p, e = score(tmp_path)
    assert branches[F]["invalid_arms"] == "1" and not (f or p or e)

    def reject(message):
        with pytest.raises(ValueError, match=message):
            score(tmp_path, "invalid")
        assert not (tmp_path / "invalid").exists()

    for value, reason in (
        (b"", "all self anchor files are empty"),
        (b"###\n", "empty anchors"),
        (b"###\ng@A1 absent 3", "absent from BED"),
        (b"###\ng@A1 g@B1 3", "does not belong"),
    ):
        path.write_bytes(value)
        reject(reason)
    save(path, "###\ng@A1 g@A2 1\n###\nz@A1 z@A2 1\n")
    with ZipFile(tmp_path / "zip", "a") as archive:
        archive.writestr("z_root.nwk", "(x,y);")
    reject("duplicate or unknown")
    for bad in ("(z@A1,z@A1);", "(z@A1,g@B2);", "(z@A1,alien);", "(z@A1,z@A2)"):
        with ZipFile(tmp_path / "zip", "w") as archive:
            archive.writestr("g_root.nwk", "(g@A1,g@A2);")
            archive.writestr("z_root.nwk", bad)
        reject("z:")
    path.unlink()
    reject("no self anchor files")


def test_benchmark_round_trip(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    args = (BENCH, "--seed", "91", "--replicates")
    assert cli(*args, "0", "--out", first).returncode == 2 and not first.exists()
    for folder in (first, second):
        result = cli(*args, "2", "--out", folder)
        assert result.returncode == 0, result.stderr
    assert cli(*args, "1", "--out", first).returncode == 2
    assert snapshot(first) == snapshot(second)
    trials = read(first / "replicates.tsv")
    rows = {r["scenario"]: r for r in read(first / "summary.tsv")}
    assert len(trials) == len(rows) * 2 >= 38
    for scenario, total in rows.items():
        group = [r for r in trials if r["scenario"] == scenario]
        assert [r["replicate"] for r in group] == ["1", "2"]
        assert total["replicates"] == "2" and total["seed"] == "91"
        for k in list(total)[3:]:
            assert int(total[k]) == sum(int(r[k]) for r in group)
        assert int(total["errors"]) == int(total["false_positive_ogs"]) + int(total["false_negative_ogs"])
        assert int(total["placed_ogs"]) == int(total["true_positive_ogs"]) + int(total["false_positive_ogs"])
    for scenario, key in (
        ("full_retained", "both_anchors_ogs"),
        ("missing_side_bed", "both_species_ogs"),
        ("complementary_singletons", "complementary_singletons_ogs"),
        ("single_other_copy", "false_negative_ogs"),
        ("younger_independent", "daughter_placed_ogs"),
        ("older_retained", "parent_placed_ogs"),
        ("serial", "multiple_ogs"),
        ("local_extra_copies", "placed_ogs"),
        ("outgroup_systematic_loss", "false_positive_ogs"),
        ("incomplete_trees", "incomplete_families"),
    ):
        assert rows[scenario][key] == "48"
    for scenario in ("younger_independent", "older_retained", "outgroup_control", "missing_both", "multifurcation"):
        assert rows[scenario]["placed_ogs"] == "0"
    assert rows["false_topology"]["false_positive_ogs"] == rows["false_topology"]["false_negative_ogs"] == "24"
    assert rows["serial"]["both_anchors_ogs"] == rows["local_extra_copies"]["all_focal_ogs"] == "0"
    assert rows["concentrated"]["min_placed_ogs_after_chromosome"] == "0"
    assert int(rows["dispersed"]["min_placed_ogs_after_chromosome"]) > 0
