"""Joint reports on generated panels, checked against both complete file scorers."""

import gc
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch
from weakref import WeakSet
from zipfile import ZipFile

import pytest

from workflow.support import wgd_branch_timing as timing
from workflow.support import wgd_family_edges as edges
from workflow.support import wgd_quartet_inputs as inputs
from workflow.support import wgd_quartet_origins as origins
from workflow.tests.test_wgd_family_edges import GOOD, GROUPS, OLD, SPECIES, F, panel, read, save, snapshot
from workflow.tests.test_wgd_shared_quartets import panel as wide_panel

ALL = "A12 B12 C12 D12 S12"
DEEP = "(((A1,B1,C1,D1,S1),(A2,B2,C2,D2,S2)),T1,O1)"
SERIAL = "((((A1,B1),(A2,B2)),(C1,D1),S1),((C2,D2),S2),(T1,O1))"
SEPARATE = "((((A1,B1),(A2,B2)),((C1,D1),(C2,D2))),S1,O1)"
NESTED = "((((A1,B1,C1),(A2,B2)),(C2,C3,D1)),S1,O1)"
FLAGS = "unique unique_both unique_all_focal unique_both_all_focal exact_all_focal exact_both_all_focal".split()
CATEGORIES = "local_only older_only mixed unresolved unavailable".split()
DIRECT = "placed unique unique_all_focal quartet_local local_only".split()


def sources(root):
    return root, root / "self", root / "zip"


def indexed(folder, table, *keys):
    rows = read(folder / f"{table}.tsv")
    index = {tuple(r[k] for k in keys): r for r in rows}
    assert len(index) == len(rows)
    return index


def compare(root, paths=None):
    """Use each scorer's files as an independent baseline for the join and reductions."""
    full, traced, out = root / "edges", root / "origins", root / "joint"
    for module, dest in ((edges, full), (origins, traced), (timing, out)):
        module.run(*(paths or sources(root)), dest)
    assert {p.name for p in out.iterdir()} == {"branches.tsv", "families.tsv", "reuse.tsv"}
    e, q, joint = (indexed(folder, "families", "branch_id", "og_id") for folder in (full, traced, out))
    assert q.keys() <= e.keys() == joint.keys()
    assert list(joint) == sorted(joint, key=lambda k: (k[1], k[0]))
    expected = defaultdict(Counter)
    incoming = defaultdict(set)
    for key, row in joint.items():
        branch, og = key
        a, b = e[key], q.get(key, {})
        for field in "membership_genes observed_genes missing_gene_count observed_focal_genes pairs placed_pairs events placed".split():
            assert row[field] == a[field], (key, field)
        for flag in FLAGS:
            assert int(row[flag]) == (int(a[flag + "_events"]) > 0), (key, flag)
        category = b.get("category", "unavailable")
        assert row["quartet_category"] == category
        for field in ("origin_branch_id", "resolved_origins"):
            assert row[field] == b.get(field, "")
        for field in "quartets focal inherited local older unassigned missing_tree missing_copy".split():
            assert row[field] == b.get(field, "0"), (key, field)
        inherited = int(b.get("inherited", 0)) > 0 and int(b["focal"]) == 0
        counts = expected[branch]
        counts[category + "_ogs"] += 1
        counts[f"unique_and_{category}_ogs"] += int(a["unique_events"]) > 0
        for flag in ("", "unique", "unique_all_focal"):
            name = (flag + "_and_" if flag else "") + "inherited_only"
            value = inherited and (not flag or int(a[flag + "_events"]) > 0)
            assert int(row[name]) == value
            counts[name + "_ogs"] += value
        if category == "older_only":
            incoming[b["origin_branch_id"], og].add(branch)

    reuse = indexed(out, "reuse", "origin_branch_id", "og_id")
    assert incoming.keys() == reuse.keys()
    for key, descendants in incoming.items():
        row = reuse[key]
        assert row["descendant_branch_ids"].split(",") == sorted(descendants)
        assert int(row["descendant_reports"]) == len(descendants)
        assert row["target_quartet_category"] == q[key]["category"]
        counts = expected[key[0]]
        counts["incoming_ogs"] += 1
        counts["incoming_descendant_reports"] += len(descendants)
        direct = (
            e[key]["placed"] == "1",
            int(e[key]["unique_events"]) > 0,
            int(e[key]["unique_all_focal_events"]) > 0,
            int(q[key]["local"]) > 0,
            q[key]["category"] == "local_only",
        )
        for name, value in zip(DIRECT, direct, strict=True):
            assert int(row["target_" + name]) == value
            counts[f"incoming_{name}_ogs"] += value

    eb, qb, result = (indexed(folder, "branches", "branch_id") for folder in (full, traced, out))
    assert list(result) == list(eb) == list(qb)
    for key, row in result.items():
        for field in (
            "status descendant_taxa parent_id daughter_a_taxa daughter_b_taxa sister_taxa outside_taxa "
            "missing_beds missing_anchors empty_anchors invalid_arms ambiguous_pairs"
        ).split():
            assert row[field] == qb[key][field]
        assert row["candidate_ogs"] == eb[key]["families"]
        assert row["quartet_candidate_ogs"] == qb[key]["families"]
        for flag in ["placed", *FLAGS]:
            assert row[flag + "_ogs"] == eb[key][flag + "_ogs"], (key, flag)
        for name in (
            *CATEGORIES,
            *(f"unique_and_{k}" for k in CATEGORIES),
            "inherited_only",
            "unique_and_inherited_only",
            "unique_all_focal_and_inherited_only",
            "incoming",
            *(f"incoming_{k}" for k in DIRECT),
        ):
            field = name + "_ogs"
            assert int(row[field]) == expected[key[0]][field], (key, field)
        assert int(row["incoming_descendant_reports"]) == expected[key[0]]["incoming_descendant_reports"]
    return {key: row for (key,), row in result.items()}, joint, reuse


def test_incoming_once_per_origin_and_og(tmp_path):
    panel(
        tmp_path,
        {
            "deep": (DEEP, ALL),
            "third": (DEEP.replace("S2))", "S2),A3)"), ALL),
            "near": ("((A1,B1,C1,D1),(A2,B2,C2,D2),(S1,T1,O1))", "A12 B12 C12 D12"),
        },
        {**GROUPS, "root": SPECIES},
    )
    branches, families, reuse = compare(tmp_path)
    assert "root" not in branches
    assert sum(b["status"] == "tip" for b in branches.values()) == len(SPECIES)
    assert reuse["parent", "deep"]["descendant_branch_ids"] == f"L,R,{F}"
    assert families[F, "deep"]["older"] == "4"
    assert reuse[F, "near"]["descendant_reports"] == "2"
    parent = branches["parent"]
    assert parent["incoming_ogs"] == "2" and parent["incoming_descendant_reports"] == "6"
    # A third child invalidates the complete split, while quartet projection drops it.
    assert parent["incoming_quartet_local_ogs"] == parent["local_only_ogs"] == "2"
    assert parent["incoming_unique_ogs"] == parent["placed_ogs"] == "1"
    assert reuse["parent", "third"]["target_placed"] == "0"


def test_distinct_targets_for_one_og_and_local_in_mixed(tmp_path):
    groups = {
        "L": "AC",
        "K": "DH",
        "left": "ACDH",
        "right": "BE",
        F: "ACDHBE",
        "parent": "ACDHBES",
        "up": "ACDHBEST",
    }
    tree = "(((A1,C1,B1),(A2,C2,B2)),((D1,H1,E1,S1),(D2,H2,E2,S2)),(T1,O1));"
    wide_panel(tmp_path, {"g": tree}, "ACDHBESTO", groups, "ACDHBES")
    _, _, reuse = compare(tmp_path, (tmp_path, tmp_path / "anchors", tmp_path / "trees.zip"))
    assert set(reuse) == {(F, "g"), ("parent", "g")}
    assert reuse[F, "g"]["descendant_branch_ids"] == "L"
    assert reuse["parent", "g"]["descendant_branch_ids"] == "K"
    assert reuse[F, "g"]["target_quartet_category"] == "mixed"
    assert reuse[F, "g"]["target_quartet_local"] == "1"
    assert reuse[F, "g"]["target_local_only"] == "0"


def test_target_family_placement_without_unique_supplier(tmp_path):
    tree = "(((A1,B1,C1),(A2,B2,C2),((D1,A3),(D2,A4))),S1,O1)"
    panel(tmp_path, {"g": (tree, "A12 C12 B12 D12 D13", "D3")})
    _, _, reuse = compare(tmp_path)
    assert reuse[F, "g"]["target_placed"] == "1"
    assert reuse[F, "g"]["target_unique"] == "0"


def test_origins_and_inheritance_are_distinct(tmp_path):
    panel(
        tmp_path,
        {
            "gap": ("(((A1,C1,S1),(A2,C2,S2)),T1,O1)", "A12 C12 S12"),
            "sequence": (OLD, "A12 B12"),
            "mixed": (SERIAL, ALL),
            "overlap": (SERIAL, "A12 C12 D12 S12"),
            "absent": (None, "A12 B12", "A1 A2 B1 B2"),
            "lost": (GOOD.replace("A1", "A3"), "A12 B12", "A1"),
            "star": ("(A1,A2,B1,B2,S1,O1)", "A12 B12"),
        },
    )
    branches, families, reuse = compare(tmp_path)
    assert families["L", "gap"]["quartet_category"] == "older_only"
    assert families["L", "gap"]["inherited_only"] == "0"
    assert families[F, "sequence"]["quartet_category"] == "unresolved"
    assert families[F, "sequence"]["inherited_only"] == "1"
    assert families[F, "mixed"]["quartet_category"] == "mixed"
    assert families[F, "mixed"]["inherited_only"] == "0"
    assert families[F, "absent"]["missing_tree"] == families[F, "lost"]["missing_copy"] == "1"
    assert families[F, "overlap"]["unique_and_inherited_only"] == "1"
    assert branches[F]["unique_all_focal_and_inherited_only_ogs"] == "0"
    assert set(reuse) == {("parent", "gap"), ("parent", "overlap")}


def test_multiple_events_and_distinct_physical_links(tmp_path):
    panel(
        tmp_path,
        {
            "both": (GOOD, "A12 A21 A12 B21"),
            "apart": (SEPARATE, "A12 D12"),
            "twice": (SEPARATE, "A12 B12 C12 D12"),
            "nested": (NESTED, "A12 B12 C12 C13"),
            "ambiguous": (GOOD, "A12 A13 A31 B12", "A3"),
            "unobserved": (GOOD, "A12 B12", "A3"),
            "only": (GOOD, "A12 A13", "A3"),
        },
    )
    # Invalid overlapping block cannot turn unobserved's A link ambiguous.
    with (tmp_path / "self/A.anchors").open("a", encoding="utf-8") as stream:
        stream.write("###\nunobserved@A1 unobserved@A3 1\nunobserved@A3 unobserved@A1 1\n")
    branches, rows, _ = compare(tmp_path)
    assert branches[F]["invalid_arms"] == "1"
    assert rows[F, "both"]["exact_both_all_focal"] == "1"
    assert rows[F, "apart"]["events"] == rows[F, "twice"]["events"] == "2"
    assert rows[F, "apart"]["unique_both"] == "0"
    assert rows[F, "twice"]["unique_both"] == rows[F, "nested"]["unique_both"] == "1"
    assert rows[F, "nested"]["unique_all_focal"] == "0"
    assert rows[F, "ambiguous"]["quartet_category"] == "unavailable"
    assert rows[F, "only"]["placed"] == "1" and rows[F, "only"]["unique"] == "0"
    assert rows[F, "unobserved"]["unique_both_all_focal"] == "1"
    assert rows[F, "unobserved"]["exact_both_all_focal"] == "0"


def test_partial_inventory_and_unresolved_hierarchy(tmp_path):
    groups = {k: v for k, v in GROUPS.items() if k != "L"}
    panel(tmp_path, {"family": (DEEP, ALL)}, groups)
    (tmp_path / "bed/A.bed").unlink()
    (tmp_path / "self/B.anchors").write_bytes(b"")
    (tmp_path / "self/C.anchors").unlink()
    branches, families, _ = compare(tmp_path)
    assert branches[F]["status"] == "unresolved_daughters" and (F, "family") not in families
    assert branches["R"]["status"] == "unresolved_parent"
    assert families["R", "family"]["quartet_category"] == "unavailable"
    assert branches["R"]["empty_anchors"] == "B"


def test_link_subsets_and_unassigned_quartets(tmp_path):
    # Hold the tree fixed while changing which species have physical witnesses.
    # A second series retains the D link but loses a seed gene from the tree.
    cases = {}
    for mask in range(32):
        pairs = " ".join(link for i, link in enumerate(ALL.split()) if mask & (1 << i))
        cases[f"complete-{mask}"] = DEEP, pairs
        cases[f"partial-{mask}"] = DEEP.replace(",D2", ""), pairs, "D2"
    panel(tmp_path, cases)
    _, rows, reuse = compare(tmp_path)
    partial = rows[F, "partial-31"]
    assert (partial["older"], partial["unassigned"], partial["quartet_category"]) == ("2", "2", "older_only")
    assert reuse["parent", "partial-31"]["descendant_reports"] == "2"
    assert reuse["parent", "complete-31"]["descendant_reports"] == "3"


def test_ambiguous_branch_hits_never_placed(tmp_path):
    panel(tmp_path, {"g": (GOOD, "A12")})
    with patch.object(edges, "split", return_value=(("g@A1", "g@B1"), ("g@A2", "g@B2"))):
        branches, _, _ = compare(tmp_path)
    assert all(b["placed_ogs"] == "0" for b in branches.values())


def test_one_input_pass_and_one_tree_per_requested_og(tmp_path, monkeypatch):
    panel(
        tmp_path,
        {
            "a": (DEEP, ALL),
            "b": (GOOD, "A12"),
            "no_tree": (None, "A12 B12", "A1 A2 B1 B2"),
            "no_branch": ("(O1,O2)", "O12"),
            "no_link": (DEEP, ""),
        },
    )
    files = {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()}
    opened = Counter()
    original = Path.open
    read_member, parse_tree = ZipFile.read, edges.FamilyTree.__init__
    reads, parses, live = [], [], WeakSet()

    def record_read(archive, entry):
        gc.collect()
        assert not live, "previous OG's tree still retained"
        reads.append(entry.filename)
        return read_member(archive, entry)

    def record_parse(tree, text, og, genes):
        parses.append(og)
        live.add(tree)
        parse_tree(tree, text, og, genes)

    def record(path, *args, **kwargs):
        if path in files:
            opened[path] += 1
        return original(path, *args, **kwargs)

    def forbidden(*args, **kwargs):
        pytest.fail("unexpected second panel or diagnostic report")

    for module, names in (
        (inputs, ["read_panel"]),
        (edges, ["run", "score_family", "report", "event"]),
        (origins, ["run", "summarize"]),
    ):
        for name in names:
            monkeypatch.setattr(module, name, forbidden)
    with (
        patch.object(Path, "open", record),
        patch.object(edges, "read_candidates", wraps=edges.read_candidates) as candidates,
        patch.object(ZipFile, "read", record_read),
        patch.object(edges.FamilyTree, "__init__", record_parse),
    ):
        timing.run(*sources(tmp_path), tmp_path / "result")
    candidates.assert_called_once_with(tmp_path, tmp_path / "self")
    assert opened == {p: 1 for p in files if p.suffix in {".tsv", ".bed", ".anchors"}}
    assert reads == ["dir/a_root.nwk", "dir/b_root.nwk"]
    assert parses == ["a", "b"]
    assert files == {p: p.read_bytes() for p in files}


def test_opaque_ids_deterministic_cli_and_no_clobber(tmp_path):
    og, target, species = "Ω:'[];|", "00→@'|", "café|=:A"
    groups = {target if k == "parent" else k: v for k, v in GROUPS.items()}
    cases = {og: (DEEP, ALL), "000": (GOOD, "A12 B12")}
    panel(tmp_path, cases, groups, {"A": species}, {(og, "A2"): "01:'-α"})
    _, _, reuse = compare(tmp_path)
    assert (target, og) in reuse
    second = tmp_path / "reordered"
    panel(second, dict(reversed(cases.items())), dict(reversed(groups.items())), {"A": species}, {(og, "A2"): "01:'-α"})
    dest = second / "nested" / "out"
    args = [
        sys.executable,
        "-IB",
        timing.__file__,
        "--panel",
        second,
        "--anchors",
        second / "self",
        "--gene-trees",
        second / "zip",
        "--out",
        dest,
    ]
    subprocess.run(args, check=True)
    original = snapshot(tmp_path / "joint")
    assert snapshot(dest) == original
    retry = subprocess.run(args, capture_output=True)
    assert retry.returncode == 2 and b"already exists" in retry.stderr
    assert snapshot(dest) == original
    symlink = tmp_path / "dangling"
    symlink.symlink_to(tmp_path / "absent")
    with pytest.raises(FileExistsError):
        timing.run(*sources(tmp_path), symlink)
    assert symlink.is_symlink() and not symlink.exists()


def test_validate_clades_even_without_candidates(tmp_path):
    panel(tmp_path, {"g": (GOOD, "A11")})
    branches, families, reuse = compare(tmp_path)
    assert branches and not families and not reuse
    assert all(row["candidate_ogs"] == "0" for row in branches.values())
    hierarchy = tmp_path / "hierarchy_branches.tsv"
    save(hierarchy, hierarchy.read_text(encoding="utf-8-sig") + "A,B\tcrossing\n")
    with pytest.raises(ValueError, match="crossing clade"):
        timing.run(*sources(tmp_path), tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("fault", ["bad_anchor", "duplicate_tree", "late_leaf", "late_syntax"])
def test_invalid_input_leaves_no_report(tmp_path, fault):
    panel(tmp_path, {"a": (GOOD, "A12 B12"), "z": (GOOD, "A12")})
    if fault == "bad_anchor":
        save(tmp_path / "self/A.anchors", "###\na@A1 absent 1\n")
    elif fault == "duplicate_tree":
        with ZipFile(tmp_path / "zip", "a") as archive:
            archive.writestr("z_root.nwk", "(z@A1,z@A2);")
    else:
        with ZipFile(tmp_path / "zip", "w") as archive:
            archive.writestr("a_root.nwk", "(a@A1,a@A2);")
            archive.writestr("z_root.nwk", "(z@A1,a@A2);" if fault == "late_leaf" else "(z@A1,z@A2)")
    out = tmp_path / "new" / "bad"
    with pytest.raises(ValueError, match="absent from BED|duplicate or unknown tree|z:"):
        timing.run(*sources(tmp_path), out)
    assert not out.parent.exists()
