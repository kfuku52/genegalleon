"""Checks for the primary all-branch self-synteny screen."""

import pytest

from workflow.support.wgd_self_tree import SelfTreeScan, _components


def tree(newick):
    from nwkit.util import read_tree
    return read_tree(newick, "auto", True)


def example(n=1, *, species="AB", anchors="AB", separate=True):
    positions, pairs = [], []
    for sp in species:
        for i in range(n):
            prefix = f"{sp}{i}"
            for copy in "xy":
                positions.append(dict(gene_id=prefix + copy, species=sp, locus_id=prefix + copy,
                                      seqid=copy, rank=i + 1, start=10*i, end=10*i + 5))
            if sp in anchors:
                pairs.append(dict(gene_a=prefix + "y", gene_b=prefix + "x", species=sp,
                                  block_id=str(i if separate else 0)))
    return positions, pairs


def scan(*args, **kwargs):
    return SelfTreeScan(tree("((A:1,B:1):1,C:2);"), *example(*args, **kwargs))


def observe(s, family, newick):
    t = tree(newick)
    s.observe(family, t, {name: name[0] for name in t.leaf_names()})


def results(s, ages=(), minimum=1):
    return {r["descendant_taxa"]: r for r in s.rows(ages, .01, minimum)}


def test_same_node_required_for_both_daughters_even_in_one_og():
    s = scan()
    observe(s, "og", "((((A0x,B1x),(A0y,B1y)),((A1x,B0x),(A1y,B0y))),C0);")
    r = results(s)["A,B"]
    assert (r["eligible_families"], r["matched_families"], r["supporting_families"]) == (1, 1, 0)
    assert r["assessment"] == "below_threshold"
    assert [p["replicated_node"] for p in s.pairs([])] == [0, 0]


def test_one_vote_per_og_and_ks_is_supplementary():
    s = scan(2)
    observe(s, "og", "((((A0x,B0x),(A0y,B0y)),((A1x,B1x),(A1y,B1y))),C0);")
    r = results(s)
    assert len(r) == 4 and r["C"]["assessment"] == "missing_genome"
    assert r["A,B"]["supporting_families"] == 1 and r["A,B"]["ks_unavailable_pairs"] == 4
    ages = [dict(gene_a=sp+"0y", gene_b=sp+"0x", ks_status="ok", ks=.9, placement_status="interval_supported",
                 species_event_id=r[clade]["species_event_id"]) for sp, clade in (("A", "A,B"), ("B", "B"))]
    aged = results(s, ages)["A,B"]
    assert aged == dict(r["A,B"], ks_same_pairs=1, ks_other_pairs=1, ks_unavailable_pairs=2)
    ages[0]["ks"] = "NA"
    assert results(s, ages)["A,B"]["ks_same_pairs"] == 0


@pytest.mark.parametrize("separate, expected", [(True, "supported"), (False, "localized")])
def test_spread_and_single_component_sensitivity(separate, expected):
    s = scan(3, separate=separate)
    for i in range(3):
        observe(s, str(i), f"(((A{i}x,B{i}x),(A{i}y,B{i}y)),C0);")
    r = results(s, minimum=3)["A,B"]
    assert r["assessment"] == expected
    assert r["fewest_components"] == (3 if separate else 1)
    assert r["worst_one_component_score"] == pytest.approx(2/3 if separate else 0)
    assert _components([("1", "A", ("x", "y"), [1, 2]), ("2", "A", ("y", "z"), [3]),
                        ("1", "A", ("a", "b"), [4])]) == (2, 1)


def test_missing_side_and_sister_are_unassessed():
    s = scan(species="A")
    observe(s, "og", "(((A0x,B0x),(A0y,B0y)),C0);")
    assert results(s)["A,B"]["assessment"] == "missing_genome"
    assert results(s)["A,B"]["self_tree_score"] == "NA"
    s = scan()
    observe(s, "og", "((A0x,B0x),(A0y,B0y));")
    assert results(s)["A,B"]["assessment"] == "insufficient_families"
    with pytest.raises(ValueError, match="membership"):
        s.observe("bad", tree("(A0x,B0x);"), {"A0x": "B", "B0x": "A"})


@pytest.mark.parametrize("rank, start, votes", [(2, 10, 0), (5, 2, 0), (5, 10, 1)])
def test_terminal_excludes_tandems_and_overlaps(rank, start, votes):
    pos, pairs = example()
    pos[1].update(seqid="x", rank=rank, start=start, end=start + 5)
    s = SelfTreeScan(tree("((A:1,B:1):1,C:2);"), pos, pairs)
    observe(s, "og", "(((A0x,A0y),B0x),C0);")
    assert results(s)["A"]["supporting_families"] == votes
    assert results(s)["A,B"]["supporting_families"] == 0
