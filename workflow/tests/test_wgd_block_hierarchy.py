"""Age-conditioned WGD screens and genome-level tests."""

from itertools import combinations, product
from types import SimpleNamespace

import numpy as np
import pytest

from workflow.support import wgd_block_hierarchy as model


def test_quality_counts_duplicates_once_and_uses_actual_context():
    coords = {"A": {f"a{i}": ("chr", i) for i in range(4)},
              "B": {"b1": ("x", 1), "b2": ("z", 1)}, "C": {"c1": ("1", 1)}}
    members = {1: dict(A="a1,a2", B="b1", C="c1"), 2: dict(A="a3", B="", C="c2")}
    quality = model.genome_quality([], (coords, coords), members, radius=2)
    assert quality["A"]["markers"] == quality["A"]["covered"] == 2
    assert quality["A"]["quality"] == pytest.approx(10/16)
    assert quality["B"]["quality"] == quality["C"]["quality"] == 0
    positions = [dict(species="A", gene_id="a1", seqid="only")]
    native = model.genome_quality(positions, (coords, coords), members, radius=2)
    assert native["A"]["placed"] == 1 and native["A"]["covered"] == 1


def test_context_removes_age_quality_confounding_and_pools_genomes():
    quality = {sp: {"quality": x} for sp, x in zip("ABCDEFGH", [.91, .57, .78, .39, .88, .61, .76, .4], strict=True)}
    effects = dict(zip(quality, [.9, -.8, -.9, .8, -.8, .7, .7, -.6], strict=True))
    pairs = []
    for i, (a, b) in enumerate(combinations(quality, 2)):
        age = i % 5 + 1
        log_odds = -.3 - .45 * age + 2 * (quality[a]["quality"] + quality[b]["quality"] - 1.4)
        log_odds += effects[a] + effects[b] + np.sin(i) * .15
        pairs.append(dict(species_a=a, species_b=b, used=1, divergence_age=age, shared=20000,
                          conserved=round(20000 * model.expit(log_odds))))
    default = model.fit_context(pairs, quality)
    assert default.quality_identifiable and not default.quality_included and default.quality == 0.
    fit = model.fit_context(pairs, quality, use_quality=True)
    assert fit.quality_included
    assert fit.quality_identifiable and fit.quality > 0
    assert fit.age == pytest.approx(-.45, abs=.07)
    assert fit.genome_variance > 0 and fit.effects["A"] > fit.effects["B"]
    assert fit.survival("A", .8, 2., 2.) > fit.survival("A", .8, 3., 4.)
    assert fit.survival("A", .8, 3., 4.) > fit.survival("A", .2, 3., 4.)
    mean = np.mean([fit.survival("A", .8, x, x) for x in np.linspace(1, 5, 5000)])
    assert fit.survival("A", .8, 1., 5.) == pytest.approx(mean, abs=.0001)
    equal = model.fit_context(pairs, dict.fromkeys(quality, {"quality": .75}), use_quality=True)
    assert default.effects == pytest.approx(equal.effects)
    assert default.age == pytest.approx(equal.age)
    assert not equal.quality_identifiable and equal.quality == 0.
    with pytest.raises(ValueError, match="age contrast"):
        model.fit_context([dict(r, divergence_age=1) for r in pairs], quality)


def test_exact_conditional_test_matches_exhaustive_label_permutation():
    strata = [(5, 3, 2, 2), (4, 2, 3, 2), (3, 3, 3, 3)]
    possible = [[sum(j < paired for j in selected) for selected in combinations(range(n), hits)]
                for n, paired, hits, _ in strata]
    sums = [sum(v) for v in product(*possible)]
    assert model.exact_tail(strata) == pytest.approx(sum(x >= 7 for x in sums) / len(sums))
    assert model.exact_tail([(3, 3, 2, 2)]) == 1
    assert model.exact_tail([]) == 1


def test_genome_weights_and_daughter_intersection():
    tests = {sp: dict(p=p, context=w, paired=1) for sp, p, w in
             [('A', .001, .9), ('B', .3, .1), ('C', .001, .5)]}
    groups = [{'A','B'}, {'C'}]
    assert model.combine(tests, groups, False) == pytest.approx(.002)
    assert model.combine(tests, groups, True) == pytest.approx(.001/.9)
    tests['C']['p'] = .6
    assert model.combine(tests, groups, True) == .6
    tests['C']['paired'] = 0
    assert model.combine(tests, groups, True) == 1.


def test_donor_heterogeneity_and_one_branch_case():
    assert model.donor_offset([]) == (None, None)
    assert model.donor_offset([(2., .1)]) == (2., 0.)
    offset, tau = model.donor_offset([(2., .1), (-2., .1)])
    assert offset == pytest.approx(0) and tau > 0
    fake = SimpleNamespace(context={"branch":{"A":.9,"B":.1}})
    ctx, extra = model.Hierarchy.parameters(fake, "branch", [('A',1), ('B',2)], 0)
    assert np.allclose(ctx, extra) and extra[0] > extra[1]
