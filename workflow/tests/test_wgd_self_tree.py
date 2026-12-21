"""Checks for the primary all-branch self-synteny screen."""

import pytest

from workflow.support.wgd_self_tree import SelfTreeScan, _components, plot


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


@pytest.mark.parametrize("mode, expected", [("basic", "2 taxa"), ("age", "A"), ("genome", "B")])
def test_pdf_marks_only_primary_supported_branches(tmp_path, monkeypatch, mode, expected):
    from matplotlib.figure import Figure

    rows = results(scan())
    rows["A,B"]["assessment"] = "supported"
    ages = []
    genomes = []
    if mode != "basic":
        for name, row in rows.items():
            status = {"A": "supported", "A,B": "age_sensitive"}.get(name, row["assessment"])
            ages.append(dict(row, age_assessment=status, age_score="NA", density_only_score="NA"))
            if mode == "genome":
                genomes.append(dict(row, primary_assessment="supported" if name == "B" else "not_significant",
                                    components=2, clean_families=2, eligible=10, q=.01 if name == "B" else 1.))

    figures = []

    def capture(fig, path, **kwargs):
        if path.suffix == ".pdf":
            figures.append(fig)

    monkeypatch.setattr(Figure, "savefig", capture)
    plot(tree("((A:1,B:1):1,C:2);"), list(rows.values()), tmp_path, age_rows=ages, genome_rows=genomes)
    fig, = figures
    ax, = fig.axes
    labels = {t.get_text(): t.get_position()[1] for t in ax.texts}
    if mode == "genome":
        assert "age sensitive" in labels and "Adj. P" in labels
    marks = [(x, y) for line in ax.lines if line.get_marker() == "D" for x, y in line.get_xydata()]
    assert sorted(y for _, y in marks) == sorted([labels["Supported WGD"], labels[expected]])
    x, = [x for x, y in marks if y == labels[expected]]
    edge, = [line for line in ax.lines if line.get_linestyle() == "-"
             and list(line.get_ydata()) == [labels[expected]] * 2]
    assert x == pytest.approx(sum(edge.get_xdata()) / 2)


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

def test_project_only_genes_missing_from_the_family():
    pos, pairs = example(species="ABD")
    s = SelfTreeScan(tree("(((A:1,D:1):1,B:2):1,C:3);"), pos, pairs)
    observe(s, "partial", "(((A0x,B0x),(A0y,B0y)),C0);")
    partial = results(s)["A,B,D"]
    assert partial["assessment"] == "supported"
    assert partial["complete_case_score"] == partial["strict_score"] == "NA"
    assert partial["partial_supporting_families"] == 1
    assert results(s)["A,D"]["assessment"] == "insufficient_families"
    # D is observed elsewhere in the tree. Dropping it from the target split would be wrong.
    observe(s, "discordant", "(((A0x,B0x),(A0y,B0y)),(D0x,C0));")
    observe(s, "full", "((((A0x,D0x),B0x),(A0y,B0y)),C0);")
    observe(s, "no_sister", "((A0x,B0x),(A0y,B0y));")
    r = results(s)["A,B,D"]
    assert (r["eligible_families"], r["complete_families"], r["supporting_families"]) == (3, 2, 2)
    assert r["self_tree_score"] == pytest.approx(2 / 3)
    assert r["strict_score"] == pytest.approx(1 / 3)
    assert r["complete_case_score"] == .5
    pairs = {p["family_id"]: p["complete_family"] for p in s.pairs([])}
    assert pairs == {"partial": 0, "full": 1}


def triple_scan(edges, *, tandem=False):
    pos, _ = example()
    pairs = []
    for sp, blocks in edges.items():
        pos.append(dict(gene_id=sp+"0z", species=sp, locus_id=sp+"0z", seqid="x" if tandem else "z",
                        rank=2, start=20, end=25))
        for (a, b), block in zip(("xy", "yz", "xz"), blocks, strict=True):
            if block:
                pairs.append(dict(gene_a=sp+"0"+a, gene_b=sp+"0"+b, species=sp, block_id=block))
    s = SelfTreeScan(tree("((A:1,B:1):1,C:2);"), pos, pairs)
    observe(s, "og", "((((A0x,B0x),(A0y,B0y)),(A0z,B0z)),C0);")
    return s


@pytest.mark.parametrize("edges, nested, depth, closed, replicated", [
    ({"A": ("a", "a", "a"), "B": ("d", "d", "d")}, 1, 0, 0, 0),
    ({"A": ("a", "b", None), "B": (None, "d", None)}, 0, 1, 0, 0),
    ({"A": ("a", "b", "c"), "B": ("d", "e", None)}, 1, 1, 1, 0),
    ({"A": ("a", "b", "c"), "B": ("a", "b", "c")}, 1, 1, 1, 1),
])
def test_triplication_requires_three_distinct_groups_and_blocks(edges, nested, depth, closed, replicated):
    s = triple_scan(edges)
    r = results(s)["A,B"]
    assert r["three_group_families"] == r["supporting_families"] == 1
    assert (r["nested_replicated_families"], r["depth_three_families"],
            r["triangle_families"], r["replicated_triangle_families"]) == (nested, depth, closed, replicated)
    record, = s.copy_rows()
    assert record["family_id"] == "og"
    if closed:
        assert len({record[key] for key in ("block_ab", "block_ac", "block_bc")}) == 3
    else:
        assert record["block_bc"] == "NA"


def test_open_triplet_does_not_merge_adjacent_outer_loci():
    s = triple_scan({"A": ("a", "b", None), "B": ("d", "e", None)}, tandem=True)
    assert results(s)["A,B"]["nested_replicated_families"] == 1
    assert results(s)["A,B"]["depth_three_families"] == 0


def test_one_group_with_multiple_genes_is_not_an_extra_copy_group():
    s = scan(2)
    observe(s, "og", "((((A0x,A1x),B0x),((A0y,A1y),B0y)),C0);")
    assert results(s)["A,B"]["supporting_families"] == 1
    assert results(s)["A,B"]["three_group_families"] == 0
    assert list(s.copy_rows()) == []


def test_block_screen_preserves_primary_votes_and_records_conflict():
    s = scan(4, separate=False)
    for i in range(3):
        observe(s, f"tip{i}", f"(((A{i}x,A{i}y),B{i}x),C0);")
    observe(s, "older", "(((A3x,B3x),(A3y,B3y)),C0);")
    blocks = []
    rows = {r["descendant_taxa"]: r for r in s.rows([], .01, 1, block_output=blocks)}
    tip = rows["A"]
    assert tip["assessment"] == "supported" and tip["supporting_families"] == 3
    assert tip["block_sensitive"] == 1 and tip["block_score"] == 0
    assert tip["dense_block_families"] == 3 and tip["block_review"] == "ancestor_conflict"
    assert tip["block_assessment"] == "below_threshold"
    assert rows["C"]["block_score"] == "NA"
    assert rows["C"]["block_assessment"] == "missing_genome"
    assert len(blocks) == 3
    detail, = [r for r in blocks if r["branch_id"] == tip["branch_id"]]
    assert detail["ancestor_branch_ids"] == str(rows["A,B"]["branch_id"])
    assert detail["family_ids"] == "tip0,tip1,tip2"
    assert detail["placement"] == "mixed" and detail["leading_branch_id"] == tip["branch_id"]
    assert next(r for r in blocks if r["species"] == "B")["placement"] == "sparse"
    relaxed = {r["descendant_taxa"]: r for r in s.rows([], .01, 1, max_ancestor_families=1)}
    assert relaxed["A"]["block_supporting_families"] == 3
    assert relaxed["A"]["block_sensitive"] == 0


def test_block_votes_deduplicate_ogs_and_exclude_same_family_from_conflicts():
    s = scan(3, separate=False)
    observe(s, "og", "((((A0x,A0y),(A1x,A1y)),((A2x,B2x),(A2y,B2y))),C0);")
    blocks = []
    rows = {r["descendant_taxa"]: r for r in s.rows([], .01, 1, block_output=blocks, min_block_families=1)}
    assert rows["A"]["block_supporting_families"] == 1
    tied = [r for r in blocks if r["species"] == "A"]
    assert len(tied) == 2
    assert all(r["supporting_families"] == 1 and r["placement"] == "tie" and
               r["leading_branch_id"] == "NA" for r in tied)
    assert results(s)["A"]["block_supporting_families"] == 0
    assert results(s)["A"]["block_review"] == "sparse_blocks"


def test_block_filter_cannot_pool_daughters_from_different_splits():
    pos, pairs = example(3)
    for r in pairs:
        if r["block_id"] == "2":
            r["block_id"] = "0" if r["species"] == "A" else "1"
    s = SelfTreeScan(tree("((A:1,B:1):1,C:2);"), pos, pairs)
    observe(s, "multi", "((((A0x,B0x),(A0y,B0y)),((A1x,B1x),(A1y,B1y))),C0);")
    observe(s, "single", "(((A2x,B2x),(A2y,B2y)),C0);")
    r = next(r for r in s.rows([], .01, 1, min_block_families=2) if r["descendant_taxa"] == "A,B")
    assert r["supporting_families"] == 2
    assert r["block_supporting_families"] == r["block_fewest_components"] == 1
    assert r["block_score"] == .5 and not r["block_sensitive"]


def test_block_link_can_be_rescued_elsewhere_without_adding_spread():
    pos, pairs = example(4, separate=False)
    pairs.extend([dict(p, block_id="extra") for p in pairs if p["gene_a"][1] != "3"])
    s = SelfTreeScan(tree("((A:1,B:1):1,C:2);"), pos, pairs)
    for i in range(3):
        observe(s, f"tip{i}", f"(((A{i}x,A{i}y),B{i}x),C0);")
    observe(s, "older", "(((A3x,B3x),(A3y,B3y)),C0);")
    r = results(s, minimum=2)["A"]
    assert r["block_supporting_families"] == 3 and r["block_fewest_components"] == 1
    assert r["block_assessment"] == "localized"
    with pytest.raises(ValueError, match="threshold"):
        s.rows([], .01, 1, min_block_families=0)


def test_strict_spread_recomputed_after_sparse_block_is_dropped():
    pos, pairs = example(4, species="A", separate=False)
    pairs[-1]["block_id"] = "other"
    s = SelfTreeScan(tree("((A:1,B:1):1,C:2);"), pos, pairs)
    for i in range(4):
        observe(s, f"tip{i}", f"(((A{i}x,A{i}y),B{i}x),C0);")
    row = results(s, minimum=2)["A"]
    assert row["assessment"] == "supported" and row["block_assessment"] == "localized"
    assert row["block_review"] == "limited_spread"
    assert row["fewest_components"] == 2 and row["block_fewest_components"] == 1


def test_weighted_plot_keeps_observed_bins_and_marks_unreplicated_leader():
    from workflow.support.wgd_self_tree import _weighted_cells

    row = dict(repeated_depth_histogram="2:2,4:1", weighted_status="one_reference",
               leading_depth="4", leading_share="0.9")
    assert _weighted_cells(row) == ("2/4x", "4x? (90%)")
    row.update(weighted_status="target_conflict")
    assert _weighted_cells(row) == ("2/4x", "split")
