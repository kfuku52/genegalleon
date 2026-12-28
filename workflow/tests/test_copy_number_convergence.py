"""Independent finite examples for the convergence scores, sampler and ranks."""

import json
from collections import Counter
from itertools import combinations, product
from math import exp

import numpy as np
import pytest
from scipy.stats import t

from workflow.demo import dataset
from workflow.support.copy_number_convergence import (
    StemPool,
    branch_changes,
    branch_support,
    scan,
    select_auto,
    step_up_cutoff,
    wagner_gaps,
)
from workflow.support.copy_number_convergence_null import Phylogeny, _prune, _transitions, simulate_stems


@pytest.fixture
def tree():
    # ((c,d), (e,(a,b))). Unequal edge lengths and non-exchangeable tips.
    return Phylogeny(
        tuple("abcde"), [(0, 1), (2, 3), (4, 5), (6, 7)], np.array([0.13, 0.25, 0.8, 0.41, 0.6, 0.7, 0.2, 0.36])
    )


def test_maximal_stems_and_sorted_descendants(tree):
    assert tree.foreground([1, 1, 1, 0, 1]) == {7: ["a", "b", "e"], 2: ["c"]}
    assert list(tree.foreground([1, 1, 1, 0, 1])) == [7, 2]
    assert tree.foreground([1, 1, 0, 0, 0]) == {5: ["a", "b"]}


@pytest.mark.parametrize(
    "children",
    [
        [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)],
        [(0, 1), (2, 6), (3, 7), (4, 8), (5, 9)],
        [(4, 1), (6, 2), (0, 5), (3, 8), (7, 9)],
    ],
)
def test_every_nontrivial_labeling_and_simulated_stem_set(children):
    tree = Phylogeny(tuple("abcdef"), children, np.arange(1, 11, dtype=float))
    descendants = [{name} for name in tree.names]
    for a, b in children:
        descendants.append(descendants[a] | descendants[b])
    possible = {}
    for p in range(1, 6):
        for positive in combinations(tree.names, p):
            pure = {i for i, tips in enumerate(descendants) if tips <= set(positive)}
            maximal = {i for i in pure if not any(descendants[i] < descendants[j] for j in pure)}
            found = tree.foreground([int(name in positive) for name in tree.names])
            assert found == {i: sorted(descendants[i]) for i in maximal}
            possible.setdefault((p, len(maximal)), set()).add(tuple(sorted(maximal)))
            tx = len(set(positive) & set("ace"))
            possible.setdefault((p, len(maximal), tx), set()).add(tuple(sorted(maximal)))
    for target, patterns in possible.items():
        source = [name in "ace" for name in tree.names] if len(target) == 3 else None
        draws = simulate_stems(tree, target, 199, 5, source)
        assert all(tuple(sorted(draw)) in patterns for draw in draws)


def test_branch_posteriors_match_dense_gaussian_conditioning(tree):
    # Independent reference via root-to-tip incidence A and residual precision P.
    a = np.column_stack([np.eye(5), [1, 1, 0, 0, 0], [0, 0, 1, 1, 0], [1, 1, 0, 0, 1]])
    d = np.diag(tree.lengths)
    precision = np.linalg.inv(a @ d @ a.T)
    one = precision.sum(axis=1)
    p = precision - np.outer(one, one) / one.sum()
    variance = np.diag(d - d @ a.T @ p @ a @ d)
    counts = np.array([[0, 16, 1, 8, 12], [2, 2, 0, 0, 1], [0, 0, 0, 0, 0], [3, 3, 3, 3, 3]])
    effects, scores = branch_changes(tree, counts)
    for i, x in enumerate(np.log1p(counts[:2])):
        mean = d @ a.T @ p @ x
        np.testing.assert_allclose(effects[i], mean, atol=1e-14)
        expected = 2 * t.cdf(mean / np.sqrt(variance * (x @ p @ x) / 4), 4) - 1
        np.testing.assert_allclose(scores[i], expected, rtol=0, atol=5.1e-13)
    assert not scores[2:].any() and not effects[2:].any()
    scaled = Phylogeny(tree.names, tree.children, 1000 * tree.lengths)
    np.testing.assert_allclose(branch_changes(scaled, counts), (effects, scores), atol=1e-12)


def test_wagner_gaps_against_every_minimum_integer_reconstruction(tree):
    # Clipping ancestral states to the tip range cannot increase the cost.
    # Enumerate all 3^5 tip profiles and all 3^4 internal assignments per profile.
    counts = np.array(list(product(range(3), repeat=5)), dtype=np.uint8)
    ancestors = np.array(list(product(range(3), repeat=4)))
    parents = [5, 5, 6, 6, 7, 7, 8, 8]
    for tips, gaps in zip(counts, wagner_gaps(tree, counts), strict=True):
        states = np.column_stack((np.tile(tips, (len(ancestors), 1)), ancestors))
        changes = states[:, :-1] - states[:, parents]
        costs = np.abs(changes).sum(axis=1)
        optima = changes[costs == costs.min()]
        for sign in (1, -1):
            possible = np.maximum(sign * optima, 0).max(axis=0)
            np.testing.assert_array_equal(np.maximum(sign * gaps, 0), possible)

    # The two root edges can each carry the entire two-copy change, but
    # assigning both maxima at once would exceed the global minimum of two.
    np.testing.assert_array_equal(wagner_gaps(tree, np.array([[2, 2, 0, 0, 2]])), [[0, 0, 0, 0, 0, 0, -2, 2]])


def test_wagner_screen_rejects_opposite_signs_as_well_as_overlap():
    tree = Phylogeny(tuple("abcd"), [(0, 1), (2, 3), (4, 5)], np.ones(6))
    counts = np.array([[1, 0, 0, 1023], [511, 1023, 1023, 0]])
    effects, raw, gaps, scores = branch_support(tree, counts, "wagner")
    # The distant extreme reverses the Brownian sign on a in each profile.
    np.testing.assert_array_equal(np.sign(raw[:, 0]), [-1, 1])
    np.testing.assert_array_equal(gaps[:, 0], [1, -512])
    assert not scores[:, 0].any()
    assert raw[:, 4:].all() and not gaps[:, 4:].any() and not scores[:, 4:].any()
    assert scores[:, 1:4].all()
    np.testing.assert_array_equal(scores[:, 1:4], raw[:, 1:4])
    sensitivity = branch_support(tree, counts, "brownian")
    for actual, expected in zip(sensitivity, (effects, raw, gaps, raw), strict=True):
        np.testing.assert_array_equal(actual, expected)


def exact_masses(tree, target, transcriptome):
    """Sum over all 2^9 assignments, including all four ancestral states."""
    parent = (5, 5, 6, 6, 7, 7, 8, 8)
    sets = [{i} for i in range(5)] + [{0, 1}, {2, 3}, {0, 1, 4}, set(range(5))]
    height = np.mean([0.13 + 0.7 + 0.36, 0.25 + 0.7 + 0.36, 0.8 + 0.2, 0.41 + 0.2, 0.6 + 0.36])
    grid = list(product((0.25, 1, 4, 16), (0.2, 0.5, 0.8)))
    masses = {}
    for states in product((0, 1), repeat=9):
        positive = {i for i in range(5) if states[i]}
        stems = tuple(i for i, j in enumerate(parent) if sets[i] <= positive and not sets[j] <= positive)
        counts = len(positive), len(stems)
        if transcriptome is not None:
            counts += (sum(transcriptome[i] for i in positive),)
        if counts != target:
            continue
        weights = masses.setdefault(stems, np.zeros(len(grid)))
        for j, (rate, frequency) in enumerate(grid):
            prior = (1 - frequency, frequency)
            weight = prior[states[-1]]
            for child, ancestor in enumerate(parent):
                u = exp(-rate * tree.lengths[child] / height)
                weight *= (1 - u) * prior[states[child]] + u * (states[ancestor] == states[child])
            weights[j] += weight
    return masses


@pytest.mark.parametrize(
    "target,transcriptome",
    [
        ((3, 2), None),
        # Both possible two-tip clades mix sources.
        ((3, 2, 1), (1, 0, 1, 0, 0)),
        ((3, 2, 2), (1, 0, 1, 0, 0)),
    ],
)
def test_conditional_ctmc_against_exact_assignment_probabilities(tree, target, transcriptome):
    exact = exact_masses(tree, target, transcriptome)
    np.testing.assert_allclose(
        np.exp(_prune(tree, target, _transitions(tree), transcriptome)[-1][target][:, 0]),
        sum(exact.values()),
        rtol=1e-13,
    )
    # Compare conditional pattern probabilities after updating the grid weights.
    probs = np.array([weights.sum() for weights in exact.values()])
    probs /= probs.sum()
    assert np.ptp(probs) > 0.05  # a uniform shuffle would be wrong
    draws = simulate_stems(tree, target, 50000, 713, transcriptome)
    observed = Counter(tuple(sorted(row)) for row in draws)
    assert observed.keys() == exact.keys()
    frequencies = np.array([observed[pattern] for pattern in exact]) / len(draws)
    assert np.all(np.abs(frequencies - probs) < 6 * np.sqrt(probs * (1 - probs) / len(draws)))
    np.testing.assert_array_equal(draws, simulate_stems(tree, target, len(draws), 713, transcriptome))
    assert not np.array_equal(draws, simulate_stems(tree, target, len(draws), 714, transcriptome))


def test_seeded_stem_order_and_redundant_source_constraint(tree):
    # Freeze the original stream, including the order of stems in each draw.
    original = [[6, 4], [6, 4], [5, 2], [5, 3], [5, 3], [6, 0], [6, 4], [6, 4], [6, 4], [6, 4], [6, 1], [5, 3]]
    np.testing.assert_array_equal(simulate_stems(tree, (3, 2), 12, 713), original)
    for source in (0, 1):
        draws = simulate_stems(tree, (3, 2, 3 * source), 12, 713, [source] * 5)
        np.testing.assert_array_equal(draws, original)
    mixed = simulate_stems(tree, (3, 2, 1), 12, 713, np.array([True, False, True, False, False]))
    np.testing.assert_array_equal(
        mixed, [[6, 4], [6, 1], [5, 3], [6, 4], [5, 3], [6, 4], [6, 4], [6, 4], [6, 4], [6, 4], [6, 1], [5, 3]]
    )


def test_source_constraints_can_force_a_single_mixed_clade_placement(tree):
    # Of {ab+c, ab+d, cd+a, cd+b, cd+e}, only cd+e includes both d and e.
    source = [0, 0, 0, 1, 1]
    draws = simulate_stems(tree, (3, 2, 2), 199, 5, source)
    np.testing.assert_array_equal(draws, np.tile([6, 4], (199, 1)))
    with pytest.raises(ValueError, match="No foreground placement"):
        simulate_stems(tree, (3, 2, 3), 199, 5, source)
    for invalid in ([1, 0], [0, 0, 2, 0, 1]):
        with pytest.raises(ValueError, match="binary transcriptome"):
            simulate_stems(tree, (3, 2, 1), 199, 5, invalid)


def exhaustive(scores, patterns, sizes):
    """Enumerate every candidate subset, with no histograms or compression."""
    statistics = []
    for pattern in patterns:
        statistics.append(
            [
                max(0, max(min(sign * scores[i] for i in group) for group in combinations(pattern, k)))
                for sign in (1, -1)
                for k in sizes
            ]
        )
    ranks = [[sum(other[j] >= value for other in statistics) for j, value in enumerate(row)] for row in statistics]
    best = [min(row) for row in ranks]
    adaptive = [sum(other <= value for other in best) / len(best) for value in best]
    return statistics, ranks, adaptive


@pytest.mark.parametrize("repeated", [False, True])
def test_inclusive_min_p_matches_all_subsets_and_all_null_patterns(repeated):
    # Four identical sister pairs conditioned on four singleton clades.
    # All 16 possible placements have equal probability by symmetry.
    patterns = list(product((0, 1), (2, 3), (4, 5), (6, 7)))
    if repeated:
        patterns.extend([patterns[7], patterns[7], patterns[14]])
    scores = np.array([0.9, -0.7, 0.6, -0.6, 0.6, -0.8, -0.7, 0.6])
    sizes = (2, 3, 4)
    stats, ranks, adjusted = exhaustive(scores, patterns, sizes)
    n = len(patterns)
    assert any(p > min(row) / n for p, row in zip(adjusted, ranks, strict=True))
    for i, observed in enumerate(patterns):
        pool = StemPool(observed, patterns[:i] + patterns[i + 1 :])
        summary, components = scan(scores, pool, sizes)
        assert [c["statistic"] for c in components] == stats[i]
        assert [c["tail_count"] for c in components] == ranks[i]
        assert [c["p_component"] for c in components] == [count / n for count in ranks[i]]
        assert [c["is_best"] for c in components] == [v == min(ranks[i]) and v < n for v in ranks[i]]
        assert summary["min_p"] == min(ranks[i]) / n
        assert summary["p"] == adjusted[i]
        assert summary["min_p"] <= summary["p"] <= 1
        np.testing.assert_allclose([c["null_mean"] for c in components], np.mean(stats[:i] + stats[i + 1 :], axis=0))
    for j in range(1, n + 1):
        assert sum(p <= j / n for p in adjusted) <= j


@pytest.mark.parametrize("repeated", [False, True])
def test_auto_inclusive_component_calibration_against_every_subset_and_pattern(repeated):
    scores = np.array([0.9, 0.6, 0.6, 0.3, 0, -0.3, -0.7, -0.7, -0.8])
    patterns = list(combinations(range(len(scores)), 4))
    if repeated:
        patterns.extend([patterns[0], patterns[0], patterns[17], patterns[-1]])
    sizes = (2, 3, 4)
    _, ranks, adjusted = exhaustive(scores, patterns, sizes)
    n = len(patterns)
    for i, observed in enumerate(patterns):
        pool = StemPool(observed, patterns[:i] + patterns[i + 1 :])
        summary, components = scan(scores, pool, sizes)

        # Independently compare each observed component to *all* pattern
        # minima, including repeated observations and equality at both ranks.
        calibrated_summary, calibrated = scan(scores, pool, sizes, auto=True)
        for key in ("status", "foreground_clades", "n_increase", "n_decrease", "min_p", "p"):
            assert calibrated_summary[key] == summary[key]
        assert calibrated_summary["winners"] == "[]" and not any(c["is_best"] for c in calibrated)
        expected = [sum(min(other) <= tail for other in ranks) / n for tail in ranks[i]]
        assert [c["p_component_calibrated"] for c in calibrated] == expected
        assert min(expected) == summary["p"] == adjusted[i]
        assert all("p_component_calibrated" not in c for c in components)
        for cutoff in {0, *expected} - {1}:
            selection = select_auto(calibrated, cutoff)
            k = max((sizes[j % len(sizes)] for j, p in enumerate(expected) if p <= cutoff), default=None)
            flags = [p <= cutoff and sizes[j % len(sizes)] == k for j, p in enumerate(expected)]
            assert [c["is_best"] for c in calibrated] == flags
            assert selection["best_k"] == (str(k) if k else "")
            assert selection["n_best"] == sum(flags)
            assert selection["selected_p"] == min(
                (p for p, flag in zip(expected, flags, strict=True) if flag), default=""
            )


@pytest.mark.parametrize(
    "sign,strong,opposing,expected_k,full_p",
    [(1, 5, 0, 10, 0.04), (-1, 6, 0, 10, 0.04), (1, 5, 2, 5, 0.06), (-1, 6, 2, 6, 0.06)],
)
def test_auto_prefers_full_unless_the_joint_search_rules_it_out(sign, strong, opposing, expected_k, full_p):
    # Only the observation has the strong subset, but three other patterns
    # match its weakest of ten. Opposite-sign extremes can enlarge the joint
    # tail without changing *any* of the observed marginal P values.
    direction = "increase" if sign == 1 else "decrease"
    scores = sign * np.array([0.9] * strong + [0.4] * (20 - strong) + [-0.8] * 2 + [0.0] * 18)
    draws = [range(10, 20)] * 3 + [range(20, 30)] * opposing + [range(30, 40)] * (96 - opposing)
    pool = StemPool(range(10), draws)
    result, parts = scan(scores, pool, range(2, 11), auto=True)
    assert result["min_p"] == result["p"] == 0.01
    assert [c["k"] for c in parts if c["p_component"] == result["min_p"]] == list(range(2, strong + 1))
    (full,) = [c for c in parts if c["k"] == 10 and c["direction"] == direction]
    assert full["p_component"] == 0.04 and full["p_component_calibrated"] == full_p
    # The two opposite extremes cannot supply ten stems. They affect the
    # joint search through k=2 but never the prespecified full-only test.
    full_only, _ = scan(scores, pool, [10])
    assert full_only["p"] == 0.04
    cutoff = step_up_cutoff([result["p"]], 0.05)
    assert cutoff == 0.05
    selected = select_auto(parts, cutoff)
    assert selected["best_k"] == str(expected_k) and selected["direction"] == direction
    assert selected["selected_p"] == (0.04 if expected_k == 10 else 0.01)
    assert json.loads(selected["winners"]) == [
        {"direction": direction, "k": expected_k, "supported_ids": list(range(1, expected_k + 1))}
    ]
    assert [(c["direction"], c["k"]) for c in parts if c["is_best"]] == [(direction, expected_k)]

    # Uninformative OGs count in the catalog. At equality only the strong
    # subset passes. One more null OG removes even that rejection.
    assert select_auto(parts, step_up_cutoff([result["p"]] + [1] * 4, 0.05))["best_k"] == str(strong)
    assert select_auto(parts, step_up_cutoff([result["p"]] + [1] * 5, 0.05)) == {
        "direction": "none",
        "best_k": "",
        "n_best": 0,
        "winners": "[]",
        "selected_p": "",
    }
    assert not any(c["is_best"] for c in parts)


def test_auto_selects_both_passing_directions_even_at_unequal_p_and_keeps_boundary_ties():
    scores = np.array([0.9, 0.6, 0.6, -0.8, -0.5, -0.5] + [0.6] * 3 + [0.0] * 9)
    pool = StemPool(range(6), [range(6, 12)] + [range(12, 18)] * 98)
    result, parts = scan(scores, pool, range(2, 7), auto=True)
    assert result["min_p"] == result["p"] == 0.01
    assert select_auto(parts, 0.01)["direction"] == "decrease"
    selection = select_auto(parts, 0.02)
    assert selection["direction"] == "both" and selection["best_k"] == "3"
    assert selection["selected_p"] == 0.01 and selection["n_best"] == 2
    assert json.loads(selection["winners"]) == [
        {"direction": "increase", "k": 3, "supported_ids": [1, 2, 3]},
        {"direction": "decrease", "k": 3, "supported_ids": [4, 5, 6]},
    ]
    assert [(c["k"], c["p_component_calibrated"], c["boundary_ids"]) for c in parts if c["is_best"]] == [
        (3, 0.02, "2,3"),
        (3, 0.01, "5,6"),
    ]
    assert parts[0]["n_supported"] == 3 and parts[0]["boundary_ids"] == "2,3"


def test_catalog_step_up_uses_last_passing_rank_and_its_critical_value():
    # Earlier ranks need not pass individually. The critical value can lie
    # above every rejected OG P. Ties at the boundary must survive rounding.
    assert step_up_cutoff([1, 0.02, 0.02], 0.05) == 1 / 30
    assert step_up_cutoff([1, 0.02, 0.02], 0.05, "by") == 0
    assert step_up_cutoff([1, 0.01, 0.01], 0.05, "by") == 1 / 55
    assert step_up_cutoff([0.21] * 3 + [1] * 7, 0.7) == 0.21
    assert step_up_cutoff([0.05, 0.05], 0.05) == 0.05
    assert step_up_cutoff([np.nextafter(0.05, 1.0)], 0.05) == 0


def test_screened_changes_and_inclusive_min_p_on_exact_pair_null():
    children = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11), (12, 13)]
    tree = Phylogeny(tuple("abcdefgh"), children, np.ones(14))
    counts = np.array([[9, 2, 9, 2, 2, 0, 0, 2]])
    _, raw, gaps, scores = branch_support(tree, counts, "wagner")
    assert raw[0, :8].all()
    np.testing.assert_array_equal(gaps[0], [7, 0, 7, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0])
    np.testing.assert_array_equal(np.sign(scores[0]), np.sign(gaps[0]))

    # Choose one tip from each sister pair. Four of 16 equiprobable patterns
    # include both gains and four include both losses. Exactly one does both.
    observed = (0, 2, 5, 6)
    others = [p for p in product((0, 1), (2, 3), (4, 5), (6, 7)) if p != observed]
    result, parts = scan(scores[0], StemPool(observed, others), np.arange(2, 5))
    assert [c["tail_count"] for c in parts] == [4, 16, 16, 4, 16, 16]
    assert result["min_p"] == 4 / 16 and result["p"] == 7 / 16
    assert result["direction"] == "both" and result["best_k"] == "2"
    assert json.loads(result["winners"]) == [
        {"direction": "increase", "k": 2, "supported_ids": [1, 2]},
        {"direction": "decrease", "k": 2, "supported_ids": [3, 4]},
    ]


def test_all_cutoff_and_search_ties_and_absent_support():
    pool = StemPool(np.arange(6), np.tile(np.arange(6, 12), (7, 1)))
    scores = np.array([0.9, 0.6, 0.6, -0.8, -0.5, -0.5] + [0.0] * 6)
    result, parts = scan(scores, pool, [2, 3, 4])
    assert result["direction"] == "both" and result["best_k"] == "2,3" and result["n_best"] == 4
    assert json.loads(result["winners"]) == [
        {"direction": direction, "k": k, "supported_ids": members}
        for direction, members in (("increase", [1, 2, 3]), ("decrease", [4, 5, 6]))
        for k in (2, 3)
    ]
    assert result["p"] == 1 / 8
    assert parts[0]["supported_ids"] == "1,2,3" and parts[0]["boundary_ids"] == "2,3"
    assert parts[3]["supported_ids"] == "4,5,6" and parts[3]["boundary_ids"] == "5,6"
    for part in parts[2::3]:
        assert part["statistic"] == part["n_supported"] == part["is_best"] == 0
        assert part["p_component"] == 1 and part["supported_ids"] == part["boundary_ids"] == ""
    for values in (np.zeros(12), np.ones(12), np.eye(1, 12)[0], scores):
        result, parts = scan(values, pool, [4, 5])
        assert result["direction"] == "none" and result["best_k"] == "" and not result["n_best"]
        assert result["winners"] == "[]"
        assert result["min_p"] == result["p"] == 1
        assert all(not c["is_best"] for c in parts)


def test_only_one_possible_placement_is_uninformative_even_with_positive_scores():
    # With three positive tips, the clade count is the depth of the lone
    # negative tip. Only b has depth two.
    tree = Phylogeny(tuple("abcd"), [(2, 3), (1, 4), (0, 5)], np.ones(6))
    observed = list(tree.foreground([1, 0, 1, 1]))
    assert observed == [0, 4]
    pool = StemPool(observed, simulate_stems(tree, (3, 2), 199, 9))
    assert pool.weights.tolist() == [200]
    _, scores = branch_changes(tree, np.array([[9, 2, 9, 9]]))
    result, components = scan(scores[0], pool, [2])
    assert components[0]["statistic"] > 0 and components[0]["tail_count"] == 200
    assert result["status"] == "uninformative" and result["direction"] == "none"
    assert result["min_p"] == result["p"] == 1
    assert scan(np.zeros(6), pool, [2])[0]["status"] == "no_support"
    auto, parts = scan(scores[0], pool, [2], auto=True)
    assert auto["status"] == "uninformative" and all(c["p_component_calibrated"] == 1 for c in parts)
    assert select_auto(parts, 0.05)["winners"] == "[]"


@pytest.mark.parametrize("rule", ["brownian", "wagner"])
def test_source_only_signal_disappears_with_many_possible_placements(rule):
    # Each sister pair has a transcriptome with 0 copies and a genome with 3.
    # Sixteen singleton clades force one positive per pair. Fixing 14 positive
    # transcriptomes leaves 120 placements, all with identical order statistics.
    tree = Phylogeny(tuple(map(str, range(32))), [(i, i + 1) for i in range(0, 62, 2)], np.ones(62))
    source = np.tile([1, 0], 16)
    observed = [*range(0, 28, 2), 29, 31]
    scores = branch_support(tree, np.array([[0, 3] * 16]), rule)[-1][0]
    ordinary = StemPool(observed, simulate_stems(tree, (16, 16), 9999, 17))
    matched = StemPool(observed, simulate_stems(tree, (16, 16, 14), 9999, 17, source))
    assert len(matched.weights) == 120
    assert np.all(source[matched.stems].sum(axis=1) == 14)
    sizes = range(2, 17)
    result, _ = scan(scores, ordinary, sizes)
    assert result["p"] < 0.01 and result["direction"] == "decrease" and result["best_k"] == "14"
    result, components = scan(scores, matched, sizes, auto=True)
    assert result["p"] == result["min_p"] == 1 and result["status"] == "uninformative"
    assert all(c["tail_count"] == 10000 and c["p_component_calibrated"] == 1 for c in components)
    assert select_auto(components, 0.05)["winners"] == "[]"


@pytest.mark.parametrize("rule", ["brownian", "wagner"])
def test_planted_panel_and_controls_on_ten_foreground_stems(tmp_path, rule):
    first, second = tmp_path / "one", tmp_path / "two"
    dataset.convergence_panel(first)
    dataset.convergence_panel(second)
    assert {p.name: p.read_bytes() for p in first.iterdir()} == {p.name: p.read_bytes() for p in second.iterdir()}
    with pytest.raises(ValueError, match="new destination"):
        dataset.convergence_panel(first)
    rows = dataset.table(first / "orthogroup_copy_number.tsv")
    names = tuple(rows[0])[2:]
    traits = {row["species"]: int(row["status"]) for row in dataset.table(first / "traits.tsv")}
    assert len(names) == 40 and sum(traits.values()) == 10
    # Ten quartets. Specify the postorder independently of the Newick parser.
    pairs = [(i, i + 1) for i in range(0, 60, 2)]
    joins = [(60, 61), (63, 64), (65, 66), (68, 69), (62, 71), (67, 73), (70, 74), (72, 75), (76, 77)]
    tree = Phylogeny(names, pairs + joins, np.array([1.0] * 40 + [0.1] * 38))
    observed = list(tree.foreground([traits[name] for name in names]))
    assert [names[i] for i in observed] == [f"F{i:02d}" for i in range(1, 11)]
    pool = StemPool(observed, simulate_stems(tree, (10, 10), 9999, 17))
    counts = np.array([[int(row[name]) for name in names] for row in rows])
    _, _, _, scores = branch_support(tree, counts, rule)
    tested = {row["Orthogroup"]: scan(score, pool, (5, 6)) for row, score in zip(rows, scores, strict=True)}
    for name, direction, k, ids in (("001", "increase", 5, "1,3,6,7,10"), ("1", "decrease", 6, "2,3,4,6,8,9")):
        result, parts = tested[name]
        assert result["p"] < 0.01 and result["direction"] == direction and result["best_k"] == str(k)
        assert [c["supported_ids"] for c in parts if c["is_best"]] == [ids]
    mixed = tested["mixed"][1]
    assert [c["n_supported"] for c in mixed] == [5, 0, 5, 0]
    assert [c["supported_ids"] for c in mixed] == ["1,3,6,7,10", "", "2,4,5,8,9", ""]
    assert tested["NA"][0]["p"] == 1
    assert tested["NULL"][0]["n_increase"] == 1 and tested["NULL"][0]["p"] > 0.05
    assert tested["nan"][0]["p"] > 0.05
    assert tested["neutral"][0]["p"] > 0.05
    full, parts = scan(scores[2], pool, range(5, 11))
    assert full["direction"] == "increase" and full["p"] < 0.01
    assert parts[5]["is_best"] == 1 and parts[5]["n_supported"] == 10

    sources = {row["species"]: row["source_type"] for row in dataset.table(first / "quality.tsv")}
    assert set(sources) == set(names) and Counter(sources.values()) == {"genome": 34, "transcriptome": 6}
    tx = np.array([sources[name] == "transcriptome" for name in names])
    np.testing.assert_array_equal(tx, counts[1] == 0)
    matched = StemPool(observed, simulate_stems(tree, (10, 10, 6), 9999, 17, tx))
    assert len(matched.weights) > 1
    losses, _ = scan(scores[1], matched, (5, 6))
    assert losses["p"] == 1 and losses["status"] == "uninformative"
    gains, _ = scan(scores[2], matched, range(5, 11))
    assert gains["p"] < 0.01 and gains["direction"] == "increase"
