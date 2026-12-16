"""Conditional block enrichment, held-out refits and full split scores."""

from types import SimpleNamespace

import numpy as np
import pytest

from workflow.support import wgd_age_weight as age
from workflow.support import wgd_block_calibration as block
from workflow.support import wgd_ssd


def tree(text):
    from nwkit.util import read_tree

    return read_tree(text, "auto", True)


def test_integrated_weights_and_multiple_testing():
    # With n=k=1 the marginal likelihood is (1+p)/2.
    assert block._weights(1, 1, .25, .5, 1, None) == pytest.approx(.625 / .875)
    assert block._weights(1, 1, .25, .5, .25, None) == pytest.approx(.75 + .25 * .625 / .875)
    for excess in (None, .2):
        w = block._weights(np.arange(8), 7, .1, .5, .75, excess)
        assert all(np.diff(w) > 0)
        assert block._weights(3, 4, .1, .5, 1, excess) > block._weights(3, 100, .1, .5, 1, excess)
        assert block._weights(3, 5, .1, .9, 1, excess) > block._weights(3, 5, .1, .2, 1, excess)
    assert block._weights(0, 2000, .9, .5, 1., None) == pytest.approx(1 / 2002)
    assert block.adjust([.01, 1, .01]) == pytest.approx([.0275, 1, .0275])
    assert block._refit([]) is None
    with np.errstate(all="raise"):
        assert np.isfinite(block._weights(2, 2, .99, .5, 1., 1 - np.finfo(float).eps))


def test_conditional_permutations_and_single_region_exclusion():
    keys = [('A', i) for i in range(6)]
    context = SimpleNamespace(component={k: k for k in keys}, size=dict.fromkeys(keys, 10),
                              rank={('A', 10): .5})
    rows = [block.Opportunity(str(i), (('A', 2),), (keys[i % 6],) if i < 30 else (), i < 30)
            for i in range(60)]
    panel = block.Panel(context, rows, .8, 42)
    draws = np.concatenate(list(panel.permutations(512)))
    assert draws.shape == (512, 30)
    assert draws.sum(axis=1).mean() == pytest.approx(15, abs=.4)
    assert panel.evaluate(499)[1] == 1/500
    assert panel.evaluate(499) == block.Panel(context, rows[::-1], .8, 42).evaluate(499)
    context.component = dict.fromkeys(keys, keys[0])
    assert block.Panel(context, rows, .8, 42).evaluate(499)[:2] == (0., 1.)
    assert block.Panel(context, [], .8, 42).evaluate(499) == (0., 1., [])
    # Perfectly confounded exposure and copy number leave no exchangeable controls.
    fixed = [block.Opportunity(r.family, (('A', 2 if r.hit else 3),), r.blocks, r.hit) for r in rows]
    assert next(block.Panel(context, fixed, .8, 42).permutations(9)).all()


def observe(scan, data, name, text):
    family = tree(text)
    membership = {gene: gene[0] for gene in family.leaf_names()}
    topology = scan.observe(name, family, membership)
    data.observe(name, family, topology)


def example(species_tree, n, species, anchors):
    positions, pairs = [], []
    for sp in species:
        for i in range(n):
            for arm in "xyz":
                gene = f"{sp}{i}{arm}"
                positions.append(dict(gene_id=gene, species=sp, locus_id=gene,
                                      seqid=arm, rank=i+1, start=10*i, end=10*i+5))
            for x, y, b in anchors(i, sp):
                pairs.append(dict(gene_a=f"{sp}{i}{x}", gene_b=f"{sp}{i}{y}", species=sp, block_id=b))
    scan = age.AgeScan(species_tree, None, {}, positions=positions, anchors=pairs)
    return scan, block.BlockScan(scan, 7)


def score(scan, species):
    return [age.score_branch(row, .25) for row in scan.evidence(age.node_ages(species), .01, 3)]


def test_multiple_blocks_one_vote_and_same_node_in_both_daughters():
    species = tree("((A:1,B:1):1,C:2);")
    scan, data = example(species, 2, "AB", lambda i, s: [('x', 'y', 1), ('x', 'y', 2), ('x', 'z', 3)])
    observe(scan, data, "f", "(((A0x,B0x),(A0y,B0y)),C0z);")
    observe(scan, data, "g", "(((A1x,A1y),(B1x,B1y)),C1z);")
    rows = score(scan, species)
    branches, folds, _, blocks = block.analyze(data, rows, 49, 7, .05)
    ab, = [r for r in branches if r['descendant_taxa'] == 'A,B']
    assert ab['clean_families'] == ab['hits'] == 1
    assert 0 < ab['anchored_votes'] <= 1
    assert ab['score'] == ab['refit_score']
    assert ab['refit_folds'] == 0
    assert all(f['training_branches'] == 'NA' for f in folds)
    assert len([r for r in blocks if r['branch_id'] == ab['branch_id']]) == 4
    assert data.component['A', 1] == data.component['A', 2] != data.component['B', 1]
    c, = [r for r in branches if r['descendant_taxa'] == 'C']
    assert c['status'] == 'missing_genome' and c['q'] == c['score'] == 'NA'
    with pytest.raises(ValueError, match="Mismatched"):
        block.analyze(data, rows[::-1], 49, 7, .05)


def test_blind_pair_can_miss_a_split_retained_in_all_block_score():
    species = tree("((A:1,B:1):1,C:2);")
    scan, data = example(species, 2, "AB", lambda i, s: [('x', 'z', 1)] + ([('x', 'y', 2)] if not i else []))
    observe(scan, data, "og", "((((A0x,B0x),(A0y,B0y)),C0z),(A0z,B0z));")
    result, _, _, _ = block.analyze(data, score(scan, species), 49, 7, .05)
    ab, = [r for r in result if r['descendant_taxa'] == 'A,B']
    assert ab['hits'] == 0 and ab['clean_families'] == 1 and ab['score'] > 0


def test_refit_excludes_target_clade_and_training_ogs(tmp_path):
    species = tree("((A:1,B:1):1,(C:1,D:1):1);")
    scan, data = example(species, 160, "ABCD", lambda i, sp: [('x','y',i % 12)] if i < 80 else [])
    for i in range(160):
        if i < 80:
            text = f"(((A{i}x,A{i}y),(B{i}x,B{i}y)),((C{i}x,C{i}y),(D{i}x,D{i}y)));"
        else:
            text = f"(((A{i}x,B{i}x),(A{i}y,B{i}y)),((C{i}x,D{i}x),(C{i}y,D{i}y)));"
        observe(scan, data, f"OG{i}", text)
    ages = score(scan, species)
    out, folds, _, _ = block.analyze(data, ages, 499, 7, .05)
    ids = {r['descendant_taxa']: str(r['branch_id']) for r in out}
    for r in folds:
        if str(r['branch_id']) == ids["A,B"]:
            assert set(r['training_branches'].split(',')) == {ids['C'], ids['D']}
    for r in out:
        if len(r['descendant_taxa']) == 1:
            assert r['refit_folds'] == 2
            assert r['refit_assessment'] == r['assessment'] == 'enriched'
    node = next(n for n in scan.groups if scan.taxa[n] == {'A'})
    first = data.rows[node][0]
    partition = block._seed(7, first.family) % 2
    other = next(r.family for r in data.rows[node] if block._seed(7, r.family) % 2 != partition)
    assert first in data.partitions(node, {first.blocks[0]: {other}})[partition]
    report = block.write_results(tmp_path, data, ages, 499, 7, .05, wgd_ssd.write_table)
    assert report['refit_enriched'] == 4
    for name in ('branches', 'folds', 'weights', 'test_weights'):
        assert len((tmp_path / f"block_{name}.tsv").read_text().splitlines()) > 1


@pytest.mark.parametrize("draws", [0, 99])
def test_per_genome_opportunity_recovers_an_obscured_ancestral_split(tmp_path, draws):
    from workflow.support import wgd_block_hierarchy as model

    species = tree("((A:2,(B:1,C:1):1):1,D:3);")

    def anchors(i, sp):
        if i >= 40 or sp == "D":
            return []
        return [('x', 'z', 1)] if sp == "B" else [('x', 'y', i % 5)]

    scan, _ = example(species, 80, "ABCD", anchors)
    pairs = [dict(species_a=a, species_b=b, used=1, shared=1000, divergence_age=age, conserved=k)
             for a, b, age, k in [('A','B',2,415), ('A','C',2,400), ('A','D',3,225),
                                   ('B','C',1,725), ('B','D',3,220), ('C','D',3,210)]]
    coords = {s: {g: ("chr", j) for j, g in enumerate(scan.genes) if g[0] == s} for s in "ABCD"}
    calibration = SimpleNamespace(pairs=pairs, metadata={"radius": 10})
    h = model.Hierarchy(calibration, {}, [], (coords, coords))
    data = block.BlockScan(scan, 7, h, permutations=bool(draws))
    for i in range(80):
        if i < 40:
            # B has the longest block, but its selected pair spans a later duplication.
            newick = f"(((A{i}x,((B{i}x,B{i}z),C{i}x)),(A{i}y,(B{i}y,C{i}y))),D{i}x);"
        else:
            newick = f"(((A{i}x,A{i}y),(((B{i}x,B{i}z),B{i}y),(C{i}x,C{i}y))),D{i}x);"
        observe(scan, data, str(i), newick)
    # C and B each lack a second positioned gene. This is not a control for A.
    observe(scan, data, "ineligible", "(((A0x,A0y),(B0x,C0x)),D0x);")
    rows = score(scan, species)
    for _ in range(2):
        block.write_results(tmp_path, data, rows, draws, 7, .05, wgd_ssd.write_table)
        abc, = [r for r in h.rows if r["descendant_taxa"] == "A,B,C"]
        tests = {r["species"]: r for r in h.genomes if r["branch_id"] == abc["branch_id"]}
        assert tests["A"]["total"] == 80 and tests["C"]["linked"] == 40
        assert tests["B"]["linked"] == 0
        if draws:
            assert abc["restricted_q"] == 1
        else:
            assert not data.rows and not data.available and "restricted_q" not in abc
        assert abc["primary_assessment"] == "supported"
        assert abc["assessment"] == abc["equal_assessment"] == "enriched"


def test_shared_topology_keeps_observed_and_positioned_copies_separate():
    species = tree("((A:1,B:1):1,C:2);")
    scan, data = example(species, 1, "AB", lambda i, sp: [('x', 'y', 1)])
    # The two positioned B genes are on the same side. The other B tip
    # affects the observed clade but cannot replicate the positioned split.
    for right, expected in (("B_missing", False), ("B0z", True)):
        family = tree(f"(((A0x,(B0x,B0y)),(A0y,{right})),C0x);")
        membership = {gene: gene[0] for gene in family.leaf_names()}
        topology = scan.observe(right, family, membership)
        split = family.common_ancestor([topology.leaves["A0x"], topology.leaves["A0y"]])
        assert topology.observed[split] == frozenset("AB")
        assert (split in topology.replicated) is expected
        data.observe(right, family, topology)
