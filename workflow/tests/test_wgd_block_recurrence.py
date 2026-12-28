"""Synthetic, file-level checks of co-block recurrence and conditional moments."""

import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import pytest
from test_wgd_family_edges import GOOD, GROUPS, OLD, SPECIES, F, panel, read, save

SCRIPT = Path(__file__).resolve().parents[1] / "support" / "wgd_block_recurrence.py"
sys.path.insert(0, str(SCRIPT.parent))
try:
    import wgd_block_recurrence as tool
finally:
    sys.path.pop(0)

MISS = "(((A1,A2),(B1,B2)),S1,(T1,O1))"


def blocks(root, sp, groups, chroms=None, reverse=False):
    """Assign distant arms even for same-chromosome blocks."""
    path = root / f"bed/{sp}.bed"
    rows = []
    for i, row in enumerate(path.read_text(encoding="utf-8-sig").splitlines()):
        og, gene = row.split("\t")[3].rsplit("@", 1)
        arm = int(gene[1:]) - 1
        chrom = (chroms or {}).get(og, ("x", "y", "z"))[arm]
        start = arm * 100000 + 4 * i
        rows.append(f"{chrom}\t{start}\t{start + 2}\t{og}@{gene}\n")
    save(path, "".join(rows))
    links = []
    for group in reversed(groups) if reverse else groups:
        links.append("###\n")
        for og in reversed(group) if reverse else group:
            x, y = (2, 1) if reverse else (1, 2)
            links.append(f"{og}@{sp}{x} {og}@{sp}{y} 1\n")
    save(root / f"self/{sp}.anchors", "".join(links))


def run(root, name="out"):
    out = root / name
    tool.run(root, root / "self", root / "zip", out)
    assert {p.name for p in out.iterdir()} == {"pairs.tsv", "species.tsv", "branches.tsv"}
    b, s, p = (read(out / f"{key}.tsv") for key in ("branches", "species", "pairs"))
    branches = {r["branch_id"]: r for r in b}
    species = {(r["branch_id"], r["species"]): r for r in s}
    pairs = {(r["branch_id"], r["species"], r["og_id"]): r for r in p}
    assert (len(branches), len(species), len(pairs)) == (len(b), len(s), len(p))
    assert all("variance" not in key for key in b[0])
    for r in s + b:
        assert int(r["unique_pairs"]) == int(r["ineligible"]) + int(r["all_eligible"])
        assert int(r["ineligible"]) == sum(int(r[key]) for key in tool.EXCLUSIONS)
        assert int(r["all_eligible"]) - int(r["eligible_extra_copies"]) == int(r["exact_eligible"])
        assert int(r["all_eligible"]) == int(r["all_placed"]) + sum(
            int(r[f"eligible_{state}"]) for state in tool.NONHITS
        )
    return branches, species, pairs


def test_matches_full_family_report_and_opportunities(tmp_path):
    cases = {
        "both": (GOOD, "A12 A21 B21"),
        "extra": (GOOD.replace("A1", "(A1,A3)"), "A12"),
        "third": ("(((A1,B1),(A2,B2),A3),S1,(T1,O1))", "A12"),
        "old": (OLD, "A12"),
        "multi": (GOOD, "A12 A13 B12", "A3"),
        "excluded": (GOOD, "A12 A13", "A3"),
        "two_species": (GOOD.replace("B2", "D1"), "A12"),
        "one": ("(((A1,B1),A2),S1,O1)", "A12", "B2"),
        "no_s": ("(((A1,B1),(A2,B2)),O1)", "A12", "S1"),
        "no_o": ("(((A1,B1),(A2,B2)),S1)", "A12", "O1"),
        "no_x": (GOOD.replace("A1", "A3"), "A12", "A1"),
        "absent": (None, "A12", "A1 A2"),
        "other_gene": ("((((A1,B1),(A3,B2)),A2),S1,O1)", "A12"),
    }
    panel(tmp_path, cases)
    full = tmp_path / "full"
    tool.edges.run(tmp_path, tmp_path / "self", tmp_path / "zip", full)
    with patch.object(ZipFile, "read", autospec=True, side_effect=ZipFile.read) as reads:
        b, s, p = run(tmp_path)
    assert Counter(call.args[1].filename for call in reads.call_args_list) == Counter(
        f"dir/{og}_root.nwk" for og in cases if og not in {"absent", "excluded"}
    )
    reference = {
        (r["branch_id"], r["species"], r["og_id"]): r
        for r in read(full / "pairs.tsv")
        if r["candidate_pairs"] == "1"
    }
    assert p.keys() == reference.keys()
    for key, row in p.items():
        for field in ("state", "daughter", "x", "y", "chrom_x", "chrom_y", "copies"):
            assert row[field] == reference[key][field]
        assert int(row["placed"]) == (reference[key]["state"] == "placed")
        for variant in ("all", "exact"):
            inside = row["eligible"] == "1" and (variant == "all" or row["copies"] == "2")
            for field in ("degree", "placed_neighbors", "corroborated"):
                assert row[f"{variant}_{field}"] == ("0" if inside else "NA")
    reasons = {
        "one": "insufficient_opposite",
        "no_s": "missing_sister",
        "no_o": "no_outgroup",
        "no_x": "missing_copy",
        "absent": "missing_tree",
    }
    for (branch, sp, og), row in p.items():
        if branch == F:
            assert row["reason"] == reasons.get(og, "eligible")
    assert p[F, "A", "two_species"]["placed"] == "1"
    assert p[F, "A", "third"]["state"] == "unresolved_split"
    assert p[F, "A", "old"]["state"] == "external_gene"
    assert p[F, "A", "other_gene"]["placed"] == "0"
    assert p[F, "A", "one"]["n_opposite_genes"] == "1"
    assert s[F, "A"]["nonunique_ogs"] == "2"
    assert b[F]["ineligible"] == "5"


def test_global_exclusion_before_opposite_filter(tmp_path):
    panel(tmp_path, {"g": (GOOD, "A12")})
    # Force a second provisional hit on parent, which has only one S tip.
    with patch.object(tool.edges, "split", return_value=(("g@A1",), ("g@A2",))):
        b, _, p = run(tmp_path)
    assert p["parent", "A", "g"]["reason"] == "insufficient_opposite"
    assert p[F, "A", "g"]["state"] == "ambiguous"
    assert b[F]["eligible_ambiguous"] == "1"
    assert all(r["all_placed"] == "0" for r in b.values())


def snapshot(out):
    return {p.name: p.read_bytes() for p in out.iterdir()}


def test_direct_incidence_not_components_and_nested_graph(tmp_path):
    cases = {
        "a": (GOOD, "A12"),
        "b": (GOOD, "A12", "A3"),
        "c": (GOOD, "A12"),
        "d": (MISS, "A12"),
        "e": (GOOD, "A12"),
        "gap": (None, "A12", "A1 A2"),
    }
    groups = ["abb", "bc", "abd", ["c", "gap"], ["gap", "e"]]
    for reverse in (False, True):
        root = tmp_path / str(reverse)
        panel(root, dict(reversed(cases.items())) if reverse else cases)
        blocks(root, "A", groups * (2 if reverse else 1), reverse=reverse)
        with (root / "self/A.anchors").open("a", encoding="utf-8") as stream:
            # A reversed link in another valid block, a cross-OG row, and
            # a mixed-arm block which would otherwise join c to e.
            stream.write("###\nb@A2 b@A1 1\nc@A2 c@A1 2\n")
            stream.write("###\na@A1 a@A2 1\ne@A1 c@A2 1\n")
            rejected = "###\ne@A1 e@A2 1\nc@A1 c@A2 1\nb@A2 d@A1 1\n"
            stream.write(rejected)
            if reverse:
                stream.write(rejected)
                stream.write("###\ne@A2 e@A1 1\nc@A2 c@A1 1\nd@A1 b@A2 1\n")
        b, s, p = run(root)
    assert snapshot(tmp_path / "False/out") == snapshot(tmp_path / "True/out")
    assert s[F, "A"]["has_invalid_arms"] == "1"
    assert s[F, "B"]["has_invalid_arms"] == "0"
    assert b[F]["species_with_invalid_arms"] == "1"
    assert b["R"]["species_with_invalid_arms"] == "0"
    for og, expected in zip("abcde", [(2, 1, 1), (3, 2, 1), (1, 1, 1), (2, 2, 0), (0, 0, 0)], strict=True):
        row = p[F, "A", og]
        assert tuple(int(row[f"all_{k}"]) for k in tool.graph.Local._fields) == expected
    assert p[F, "A", "gap"]["all_degree"] == "NA"
    assert p[F, "A", "b"]["exact_degree"] == "NA"
    assert p[F, "A", "a"]["exact_degree"] == "1"
    assert p[F, "A", "c"]["exact_degree"] == "0"
    for variant, expected in (
        ("all", (5, 4, 4, 3, 4, 2, 2.4, 3, 1.04)),
        ("exact", (4, 3, 2, 0, 1, 0, 0.5, 1, 0.25)),
    ):
        assert tuple(float(s[F, "A"][f"{variant}_{k}"]) for k in tool.SPECIES_METRICS) == expected


def test_chromosome_strata_both_daughters_and_local_deletion(tmp_path):
    cases = {og: (GOOD, "A12") for og in "abcdefg"}
    cases["a"] = (GOOD, "A12 B12", "A3")
    cases.update({og: (MISS, "A12") for og in "ijk"})
    panel(tmp_path, cases)
    chroms = {og: ("1", "1", "3") for og in "abi"}
    chroms.update({og: ("2", "1") for og in "cdjk"})
    blocks(tmp_path, "A", ["ab", "i", "cd", "j", "k", "ef"], chroms)
    blocks(tmp_path, "B", ["ag"], {"a": ("1", "1"), "g": ("1", "1")})
    b, s, p = run(tmp_path)
    assert p[F, "A", "c"]["x"] == "c@A2"
    assert p[F, "A", "a"]["chrom_x"] == p[F, "A", "a"]["chrom_y"] == "1"
    # Strata (n, k, m) are (3, 2, 1), (4, 2, 1), (2, 2, 1).
    assert float(s[F, "A"]["all_expected_H"]) == 1.5
    assert float(s[F, "A"]["all_variance_H"]) == pytest.approx(Fraction(13, 36))
    assert s[F, "A"]["all_variance_H_fraction"] == "13/36"
    assert s[F, "A"]["exact_variance_H_fraction"] == "5/36"
    assert s[F, "B"]["all_variance_H"] == "0"
    row = b[F]
    assert [row[f"all_{k}"] for k in ("placed", "H", "corroborated", "expected_H", "expected_corroborated")] == [
        "8", "4", "8", "2.5", "5",
    ]
    # a uses different partners across daughters. Removing (A,1) loses only
    # b,c,d. The identically named chromosome in B and its two OGs survive.
    assert tuple(int(row[f"all_{k}"]) for k in tool.graph.OG_METRICS) == (10, 7, 7, 1, 4)
    assert tuple(int(row[f"exact_{k}"]) for k in tool.graph.OG_METRICS) == (10, 7, 6, 0, 4)


def test_shared_support_within_one_daughter_and_sequence_only_opposite(tmp_path):
    tree = GOOD.replace("A1", "(A1,C1)").replace("A2", "(A2,C2)")
    panel(tmp_path, {"a": (tree, "A12 C12"), "b": (tree, "A12 C12"), "m": (tree, "A12", "A3")})
    blocks(tmp_path, "A", ["abm"])
    with (tmp_path / "self/A.anchors").open("a", encoding="utf-8") as stream:
        stream.write("###\nm@A1 m@A3 1\n")
    blocks(tmp_path, "C", ["ab"])
    (tmp_path / "self/B.anchors").write_bytes(b"")
    (tmp_path / "bed/B.bed").unlink()
    b, s, p = run(tmp_path)
    assert s[F, "A"]["nonunique_ogs"] == "1" and (F, "A", "m") not in p
    assert s[F, "B"]["missing_bed"] == s[F, "B"]["empty_anchors"] == "1"
    assert p[F, "A", "a"]["all_degree"] == "1"
    assert b[F]["all_corroborated"] == "4"
    assert tuple(int(b[F][f"all_{k}"]) for k in tool.graph.OG_METRICS) == (2, 2, 2, 0, 2)


def test_missing_inventory_and_unsupported_branches(tmp_path):
    groups = {k: v for k, v in GROUPS.items() if k != "parent"}
    panel(tmp_path, {"g": (GOOD, "A12 B12")}, {**groups, "root": SPECIES})
    (tmp_path / "self/B.anchors").write_bytes(b"")
    (tmp_path / "bed/S.bed").unlink()
    save(tmp_path / "self/S.anchors", "###\ng@S1 g@S1 1\n")
    b, s, p = run(tmp_path)
    assert "root" not in b
    assert b[F]["status"] == p[F, "A", "g"]["reason"] == "unresolved_parent"
    assert b[F]["empty_anchors"] == "B"
    assert s[F, "B"]["empty_anchors"] == s[F, "C"]["missing_anchors"] == "1"
    assert "S" in b[F]["missing_beds"].split(",")
    assert b["tip:A"]["status"] == "tip"
    assert s["tip:A", "A"]["daughter"] == "NA"
    assert b["tip:A"]["unique_pairs"] == b["tip:A"]["all_eligible"] == "0"
    assert all(r["exact_min_corroborated_ogs_after_chromosome"] == "0" for r in b.values())
    del groups["L"]
    other = tmp_path / "multi"
    panel(other, {"g": (GOOD, "A12")}, groups)
    b, _, p = run(other)
    assert b[F]["status"] == "unresolved_daughters"
    assert b[F]["unique_pairs"] == "0" and all(k[0] != F for k in p)


def test_cli_and_fail_closed(tmp_path):
    panel(tmp_path, {"g": (GOOD, "A12"), "z": (GOOD, "A12")})
    raw, archive, out = tmp_path / "self", tmp_path / "zip", tmp_path / "out"
    args = [
        sys.executable, "-IB", SCRIPT, "--panel", tmp_path, "--anchors", raw,
        "--gene-trees", archive, "--out", out,
    ]
    subprocess.run(args, check=True)
    original = snapshot(out)
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 2 and "already exists" in result.stderr
    assert snapshot(out) == original
    invalid = tmp_path / "invalid"

    def reject(message):
        with pytest.raises(ValueError, match=message):
            tool.run(tmp_path, raw, archive, invalid)
        assert not invalid.exists()

    path = raw / "A.anchors"
    valid = path.read_bytes()
    for content, message in (
        (b"", "all self anchor files are empty"),
        (b"###\n", "empty anchors"),
        (b"###\ng@A1 alien 1\n", "absent from BED"),
    ):
        path.write_bytes(content)
        reject(message)
    path.write_bytes(valid)
    for name, tree, message in (
        ("missing", "(g@A1);", "duplicate or unknown"),
        ("z", "", "empty tree"),
        ("z", "(z@A1,z@A1);", "duplicate or mismatched"),
        ("z", "(z@A1,z@A2)", "incomplete Newick"),
    ):
        with ZipFile(archive, "w") as stream:
            stream.writestr("g_root.nwk", "(g@A1,g@A2);")
            stream.writestr(f"{name}_root.nwk", tree)
        reject(message)
    assert snapshot(out) == original


def test_all_graphs_up_to_five_vertices_against_all_labelings():
    for n in range(6):
        possible = list(combinations(range(n), 2))
        for mask in range(1 << len(possible)):
            edges = [edge for i, edge in enumerate(possible) if mask & (1 << i)]
            degrees = Counter(sum(v in e for e in edges) for v in range(n))
            for k in range(n + 1):
                trials = total = squared = supported = 0
                for hits in combinations(range(n), k):
                    selected = [(x, y) for x, y in edges if x in hits and y in hits]
                    trials += 1
                    total += len(selected)
                    squared += len(selected) ** 2
                    supported += len({v for edge in selected for v in edge})
                mean = Fraction(total, trials)
                variance = Fraction(squared, trials) - mean**2
                result = tool.graph.moments(degrees, k)
                assert result == (len(edges), mean, variance, Fraction(supported, trials))
                assert isinstance(result[2], Fraction)


@pytest.mark.parametrize(("n", "k"), [(8, 4), (10, 8)])
def test_generated_uniform_and_colocalized_panels(tmp_path, n, k):
    # In A, realize each uniform fixed-k labeling exactly once. In B,
    # keep the same trees, prevalence and degrees but pair the hits together.
    cases, chroms = {}, {}
    uniform, clustered = [], []
    for i, hits in enumerate(combinations(range(n), k)):
        ids = [f"og{i}_{j}" for j in range(n)]
        for j, og in enumerate(ids):
            cases[og] = (GOOD if j in hits else MISS, "A12 B12")
            chroms[og] = (f"c{i}", f"d{i}")
        order = sorted(range(n), key=hits.__contains__)
        for j in range(0, n, 2):
            uniform.append(ids[j:j + 2])
            clustered.append([ids[order[j]], ids[order[j + 1]]])
    panel(tmp_path, cases)
    blocks(tmp_path, "A", uniform, chroms)
    blocks(tmp_path, "B", clustered, chroms)
    _, s, _ = run(tmp_path)
    a, b = s[F, "A"], s[F, "B"]
    for variant in ("all", "exact"):
        for key in ("eligible", "placed", "edges", "variance_H", "expected_H", "expected_corroborated"):
            assert a[f"{variant}_{key}"] == b[f"{variant}_{key}"]
        for key in ("H", "corroborated"):
            expected = float(a[f"{variant}_expected_{key}"])
            assert int(a[f"{variant}_{key}"]) == expected
            assert int(b[f"{variant}_{key}"]) > expected
        assert b[f"{variant}_corroborated"] == b[f"{variant}_placed"]
        assert float(a[f"{variant}_variance_H"]) > 0
