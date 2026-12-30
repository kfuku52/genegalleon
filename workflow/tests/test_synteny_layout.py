import itertools
import json
import math
import random
import tracemalloc
import weakref
from collections import Counter
from types import SimpleNamespace

import numpy as np
import pytest

from workflow.support import synteny_layout as layout


def genes(prefix, seqids, count=8):
    return [SimpleNamespace(gene_id=f"{prefix}{sid}_{i}", seqid=sid, start=i * 10, end=i * 10 + 5)
            for sid in seqids for i in range(count)]


def block_file(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def test_signed_two_track_optimum_and_original_identifiers_are_preserved(tmp_path):
    genomes = [genes("a", ["chr1"]), genes("b", ["chr1"])]
    tracks = [{"species": "A", "fixed_orientation": {"chr1": "+"}}, {"species": "B"}]
    simple = block_file(tmp_path, "ab.simple", "achr1_0 achr1_7 bchr1_0 bchr1_7 8 -\n")
    original = json.dumps([[vars(g) for g in row] for row in genomes])
    orders, directions, report = layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": simple}])
    assert orders == [["chr1"], ["chr1"]]
    assert directions == [{"chr1": False}, {"chr1": True}]
    assert report["globally_optimal"] and report["orientation_changed"]
    assert report["objective_after"]["twist"] == 0
    assert report["objective_before"]["twist"] == 1
    assert original == json.dumps([[vars(g) for g in row] for row in genomes])
    assert (tmp_path / "ab.simple").read_text().endswith("8 -\n")


def test_layout_block_membership_does_not_scan_the_selected_order(tmp_path):
    comparisons = 0

    class SeqID(str):
        __hash__ = str.__hash__

        def __eq__(self, other):
            nonlocal comparisons
            comparisons += 1
            return str.__eq__(self, other)

    ids = [SeqID(f"s{i}") for i in range(96)]
    tracks = [{"species": s, "seqids": ids} for s in "AB"]
    genomes = [genes(s, ids + ["hidden"], 2) for s in "ab"]
    simple = block_file(tmp_path, "many.simple", "as95_0 as95_1 bs95_0 bs95_1 1 -\n" * 128
                        + "ahidden_0 ahidden_1 bs95_0 bs95_1 1 +\n")
    _, _, report = layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": simple}], mode="none")
    assert report["displayed_block_counts"] == [128]
    assert report["excluded_block_counts"] == [1]
    assert report["objective_before"]["twist"] == 1
    assert comparisons < 8 * (len(ids) + 128)


def test_layout_releases_parsed_rows_before_scoring_and_preserves_line_boundaries(tmp_path, monkeypatch):
    tracks = [{"species": s, "seqids": ["x"]} for s in "AB"]
    genomes = [genes(s, ["x", "hidden"]) for s in "ab"]
    text = ("# heading\r\nStartGeneA StartGeneB\rred*ax_0 ax_1 bx_2 bx_3 3 +\u2028"
            "ahidden_1 ahidden_2 bx_4 bx_7 2 +\x85ax_3 ax_5 bx_0 bx_7 4 -")
    simple = block_file(tmp_path, "ab", text)
    read_blocks = layout.read_blocks
    crossing_weight = layout.crossing_weight
    seen = []

    class Rows(list):
        pass

    def track_rows(*args):
        blocks, excluded = read_blocks(*args)
        tracked = [(a, b, Rows(rows)) for a, b, rows in blocks]
        seen.extend(weakref.ref(rows) for _, _, rows in tracked)
        return tracked, excluded

    def score(x, y, weights):
        assert seen and all(ref() is None for ref in seen)
        return crossing_weight(x, y, weights)

    monkeypatch.setattr(layout, "read_blocks", track_rows)
    monkeypatch.setattr(layout, "crossing_weight", score)
    _, _, report = layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": simple}], mode="none")
    assert report["displayed_block_counts"] == [2]
    assert report["excluded_block_counts"] == [1]
    assert 0 < report["objective_before"]["twist"] < 1


def test_middle_track_is_one_joint_decision_using_both_edges(tmp_path):
    tracks = [{"species": "A", "fixed_orientation": {"chr1": "+"}}, {"species": "D"},
              {"species": "T", "fixed_orientation": {"chr1": "+"}}]
    genomes = [genes(p, ["chr1"]) for p in "adt"]
    first = block_file(tmp_path, "ad", "achr1_0 achr1_7 dchr1_0 dchr1_7 8 -\n")
    second = block_file(tmp_path, "dt", "dchr1_0 dchr1_1 tchr1_0 tchr1_1 2 +\n")
    edges = [{"tracks": [0, 1], "blocks": first}, {"tracks": [1, 2], "blocks": second}]
    _, directions, report = layout.optimize_layout(tracks, genomes, edges)
    assert directions == [{"chr1": False}, {"chr1": True}, {"chr1": False}]
    assert report["displayed_block_counts"] == [1, 1]
    assert report["species_order"] == ["A", "D", "T"]
    assert report["objective_after"]["total"] < report["objective_before"]["total"]
    # Ignoring the upper edge would choose the opposite middle-track direction.
    _, only_lower, _ = layout.optimize_layout(tracks[1:], genomes[1:], [{"tracks": [0, 1], "blocks": second}])
    assert only_lower[0] == {"chr1": False}


@pytest.mark.parametrize("seed", range(5))
def test_crossing_weight_matches_independent_quadratic_count_with_ties(seed):
    rng = random.Random(seed)
    x = np.array([rng.randrange(4) for _ in range(30)], dtype=float)
    y = np.array([rng.randrange(5) for _ in range(30)], dtype=float)
    w = np.array([rng.random() for _ in range(30)])
    expected = sum(w[i] * w[j] for i in range(len(x)) for j in range(i)
                   if (x[i] - x[j]) * (y[i] - y[j]) < 0)
    assert layout.crossing_weight(x, y, w) == pytest.approx(expected)


def test_crossing_weight_batches_array_reads_and_preserves_float64_rounding():
    class BulkArray(np.ndarray):
        def __getitem__(self, index):
            assert not isinstance(index, (int, np.integer)), "per-block NumPy scalar read"
            return super().__getitem__(index)

    x = np.array([1., 0., -0., 2., 0., 2., 3., 4., 2., 1., 3., 6.]).view(BulkArray)
    y = np.array([2., 5., 3., 0., 4., 2., 2., 6., 5., 1., 3., 1.])
    w = np.array([.12, .015, .01, 0., .38, .05, .00035, .68, .29, .72, .11, .031]).view(BulkArray)
    # The original Fenwick result changes by one ULP if the zero-width
    # block is dropped before compressing the y ranks.
    expected = "0x1.f30e438fa1c95p-2"
    assert layout.crossing_weight(x, y, w).hex() == expected
    assert layout.crossing_weight([], [], []) == 0.

    # Pad with zero-width ties on strided columns. Cross the list limit
    # first in block count, then in tree size (one extra slot for rank 0).
    for size in range(layout._CROSSING_LIST_LIMIT - 1, layout._CROSSING_LIST_LIMIT + 2):
        rows = np.zeros((len(x) + size - 1, 3))
        rows[:len(x)] = np.column_stack((x, y, w))
        assert layout.crossing_weight(*rows[:size].T).hex() == expected
        rows[len(x):, 1] = np.arange(size - 1)
        assert layout.crossing_weight(*rows.T).hex() == expected


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.longdouble, np.dtype("f8").newbyteorder("S"), np.int64])
def test_crossing_weight_large_edge_preserves_coordinate_ties_and_scalar_promotion(dtype):
    size = layout._CROSSING_LIST_LIMIT + 1
    x = np.full(size, 2**53, dtype=np.int64)
    x[-1] += 1  # Casting to float64 would tie this with the first group.
    y = np.ones(size)
    y[-1] = 0
    w = np.zeros(size, dtype=dtype)
    w[0], w[1], w[-1] = 2**24, 1, 1
    # The last block crosses both nonzero members of the first group.
    # Match the installed NumPy's promotion of a scalar added to a float.
    expected = 0.
    expected += w[0]
    expected += w[1]
    assert layout.crossing_weight(x, y, w) == float(expected)
    assert layout.crossing_weight((x - x[0]).astype(dtype), y, w) == float(expected)


def test_crossing_weight_large_edge_uses_compact_binary64_storage():
    size = 8192
    i = np.arange(size)
    x = (i // 3).astype(float)
    y = (i * 401 % size).astype(float)  # Permute all 8192 ranks.
    w = np.ldexp((i % 17).astype(float), -(i % 50))
    layout.crossing_weight(x[:1], y[:1], w[:1])  # Warm up lazy NumPy imports.
    tracing = tracemalloc.is_tracing()
    if not tracing:
        tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        initial = tracemalloc.get_traced_memory()[0]
        result = layout.crossing_weight(x, y, w)
        peak = tracemalloc.get_traced_memory()[1] - initial
    finally:
        if not tracing:
            tracemalloc.stop()
    # Original Fenwick result. Omitting the zero weights changes four ULPs.
    assert result.hex() == "0x1.b0c66e5fc0b5dp+20"
    # Four native buffers need about 32 bytes/block. Leave room for sorting
    # and allocation overhead, but not another list of boxed floats.
    assert peak < 48 * size


def test_cached_full_spans_keep_signed_endpoints_and_orientation_tie_break(tmp_path):
    tracks = [{"species": s, "orientation": {"x": "-" if s != "D" else "+"}} for s in "ABCD"]
    genomes = [genes(s, ["x"]) for s in "ABCD"]
    edges = []
    for i, (a, b) in enumerate(zip("ABCD", "BCDA", strict=True)):
        source = block_file(tmp_path, a + b, f"{a}x_0 {a}x_7 {b}x_0 {b}x_7 8 -\n")
        edges.append({"tracks": [i, (i + 1) % 4], "blocks": source})
    # Reversals leave all midpoints unchanged. Both alternating solutions
    # have zero twist, but the second one visited changes fewer input signs.
    _, directions, report = layout.optimize_layout(tracks, genomes, edges)
    assert directions == [{"x": True}, {"x": False}, {"x": True}, {"x": False}]
    assert report["evaluations"] == 17
    assert report["objective_before"]["twist"] == .5
    assert report["objective_after"]["twist"] == 0.


def count_edge_scores(monkeypatch):
    calls = Counter()
    crossing = layout.crossing_weight

    def counted(x, y, weights):
        calls[len(weights)] += 1
        return crossing(x, y, weights)

    monkeypatch.setattr(layout, "crossing_weight", counted)
    return calls


@pytest.mark.parametrize("scale", ["shared", "independent"])
@pytest.mark.parametrize("exact", [True, False])
def test_edge_score_reuse_and_eviction_preserve_full_result(tmp_path, monkeypatch, scale, exact):
    if not exact:
        monkeypatch.setattr(layout, "EXACT_STATES", 0)
    tracks = [{"species": s, "seqids": ["b", "a"]} for s in "ABCD"]
    tracks[0]["orientation"] = {"b": "-"}
    tracks[3].update(fixed_order=True, fixed_orientation={"a": "+", "b": "-"})
    genomes = [genes(s, ["a", "b", "off"], 6 + i) for i, s in enumerate("ABCD")]
    edges = []
    for a, b in [(0, 1), (1, 2), (2, 0), (2, 3), (3, 0)]:
        p, q = "ABCD"[a], "ABCD"[b]
        text = f"{p}off_0 {p}off_1 {q}a_0 {q}a_1 2 +\n"
        if a != 3:  # One edge has only excluded blocks.
            text += (f"{p}a_0 {p}a_{5 + a} {q}b_0 {q}b_{5 + b} 6 -\n"
                     f"{p}b_1 {p}b_3 {q}a_2 {q}a_5 3 +\n"
                     f"{p}b_3 {p}b_3 {q}b_1 {q}b_1 1 -\n")
        edges.append({"tracks": [a, b], "blocks": block_file(tmp_path, p + q, text)})

    calls = count_edge_scores(monkeypatch)

    def solve(limit):
        calls.clear()
        monkeypatch.setattr(layout, "_EDGE_CACHE_SIZE", limit)
        result = layout.optimize_layout(tracks, genomes, edges, scale_mode=scale, gaps=[0., .01, .02, .03])
        return result, calls.total()

    result, cached = solve(layout._EDGE_CACHE_SIZE)
    limited, evicted = solve(len(edges))
    direct, uncached = solve(0)
    assert result == limited == direct
    assert result[2]["globally_optimal"] is exact
    assert result[2]["displayed_block_counts"] == [3, 3, 3, 3, 0]
    assert cached < evicted < uncached == len(edges) * result[2]["evaluations"]
    if exact:
        assert result[2]["evaluations"] == 1 + 8**3
        assert cached == 3 * 8**2 + 2 * 8  # Only the signed orders of each edge's two tracks matter.
    else:
        assert cached < uncached / 2


@pytest.mark.parametrize("size", [128, 129])
def test_oversized_track_bypasses_only_its_own_edges(tmp_path, monkeypatch, size):
    seqids = [str(i) for i in range(size)]
    tracks = [{"species": "A", "fixed_order": True, "fixed_orientation": dict.fromkeys(seqids, "-")},
              {"species": "B"}, {"species": "C"}]
    genomes = [genes("a", seqids, 2), genes("b", ["x"], 2), genes("c", ["x"], 2)]
    last = seqids[-1]
    ab = block_file(tmp_path, "ab", f"a{last}_0 a{last}_1 bx_0 bx_1 2 -\n")
    bc = block_file(tmp_path, "bc", "bx_0 bx_1 cx_0 cx_1 2 +\nbx_0 bx_0 cx_0 cx_0 1 +\n")
    edges = [{"tracks": [0, 1], "blocks": ab}, {"tracks": [1, 2], "blocks": bc}]
    calls = count_edge_scores(monkeypatch)
    _, _, report = layout.optimize_layout(tracks, genomes, edges)
    assert report["evaluations"] == 5
    assert calls[1] == (2 if size == 128 else 5)
    assert calls[2] == 4


def test_joint_exact_solution_matches_independent_permutation_flip_enumeration(tmp_path):
    tracks = [{"species": "A", "seqids": ["1", "2"]}, {"species": "B", "seqids": ["1", "2"]}]
    genomes = [genes(p, ["1", "2"], 4) for p in "ab"]
    raw = [("1", 0, 3, "2", 0, 3, -1), ("2", 0, 2, "1", 1, 3, 1), ("1", 1, 2, "1", 0, 1, 1)]
    source = block_file(tmp_path, "ab", "".join(f"a{a}_{p} a{a}_{q} b{b}_{r} b{b}_{s} 4 {'+' if sign == 1 else '-'}\n"
                                                   for a, p, q, b, r, s, sign in raw))
    _, _, report = layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": source}])
    def independent(order_a, order_b, flip_a, flip_b):
        ratio, gap = .79 / 8, .01
        positions, weights, lengths, twisted = [], [], [], []
        for a, p, q, b, r, s, sign in raw:
            if sign == -1:
                r, s = s, r
            weight = (abs(p - q) + abs(r - s)) * ratio / 2
            if flip_a[int(a) - 1]:
                p, q = 3 - p, 3 - q
            if flip_b[int(b) - 1]:
                r, s = 3 - r, 3 - s
            x = .12 + order_a.index(a) * (4 * ratio + gap) + (p + q) * ratio / 2
            y = .12 + order_b.index(b) * (4 * ratio + gap) + (r + s) * ratio / 2
            weights.append(weight)
            lengths.append(weight * math.hypot((x - y) * 20, .6 * 8))
            twisted.append(weight if (q - p) * (s - r) < 0 else 0)
            positions.append((x, y))
        crossing = sum(weights[i] * weights[j] for i in range(3) for j in range(i)
                       if (positions[i][0] - positions[j][0]) * (positions[i][1] - positions[j][1]) < 0)
        norm = sum(weights[i] * weights[j] for i in range(3) for j in range(i))
        return sum(lengths) / (sum(weights) * math.hypot(20, 8)) + sum(twisted) / sum(weights) + crossing / norm
    candidates = (independent(a, b, fa, fb) for a in itertools.permutations(["1", "2"])
                  for b in itertools.permutations(["1", "2"]) for fa in itertools.product((False, True), repeat=2)
                  for fb in itertools.product((False, True), repeat=2))
    assert report["objective_after"]["total"] == pytest.approx(min(candidates), abs=1e-12)
    assert report["globally_optimal"] is True


def test_local_search_tries_adjacent_groups_then_members_in_order(tmp_path, monkeypatch):
    monkeypatch.setattr(layout, "EXACT_STATES", 0)
    ids = list("pqrstu")
    tracks = [{"species": "A", "groups": [ids[1:4], ids[4:]]}, {"species": "B", "fixed_order": True}]
    genomes = [genes(s, ids, 2) for s in "ab"]
    text = "".join(f"a{x}_0 a{x}_1 b{x}_0 b{x}_1 1 +\n" for x in ids)
    edges = [{"tracks": [0, 1], "blocks": block_file(tmp_path, "ab", text)}]
    observed = []
    crossing_weight = layout.crossing_weight

    def score(x, y, weights):
        observed.append("".join(ids[i] for i in np.argsort(x)))
        return crossing_weight(x, y, weights)

    monkeypatch.setattr(layout, "crossing_weight", score)
    orders, _, report = layout.optimize_layout(tracks, genomes, edges, mode="order", restarts=1, max_rounds=1)
    assert orders == [ids, ids]
    assert report["evaluations"] == 8
    # Baseline, restart, barycentric proposal, two group moves and three within groups.
    assert observed == ["pqrstu"] * 3 + ["qrsptu", "ptuqrs", "prqstu", "pqsrtu", "pqrsut"]


def test_local_search_does_not_retain_all_full_length_orders(tmp_path):
    ids = [f"s{i}" for i in range(512)]
    tracks = [{"species": "A", "groups": [ids[3:9], ids[21:150]]}, {"species": "B", "fixed_order": True}]
    genomes = [genes("a", ids, 1), genes("b", ["x"], 1)]
    edges = [{"tracks": [0, 1], "blocks": block_file(tmp_path, "ab", "as0_0 as0_0 bx_0 bx_0 1 +\n")}]
    tracing = tracemalloc.is_tracing()
    if not tracing:
        tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        initial = tracemalloc.get_traced_memory()[0]
        orders, _, report = layout.optimize_layout(tracks, genomes, edges, mode="order", restarts=1, max_rounds=1)
        peak = tracemalloc.get_traced_memory()[1] - initial
    finally:
        if not tracing:
            tracemalloc.stop()
    assert orders == [ids, ["x"]]
    assert report["evaluations"] == len(ids) + 2
    # Retaining all 512 proposals alone needs 2 MiB of pointers on 64-bit hosts.
    assert peak < 1024 * 1024


def test_bounded_search_preserves_groups_locks_and_seed(tmp_path, monkeypatch):
    monkeypatch.setattr(layout, "EXACT_STATES", 0)
    tracks = [{"species": "A", "seqids": ["a", "b", "c", "d"], "groups": [["a", "b"], ["c", "d"]],
               "fixed_orientation": {"a": "+"}}, {"species": "B", "fixed_order": True}]
    genomes = [genes("a", ["a", "b", "c", "d"]), genes("b", ["a", "b", "c", "d"])]
    source = block_file(tmp_path, "ab", "".join(f"a{x}_0 a{x}_7 b{y}_0 b{y}_7 8 -\n"
                                                   for x, y in zip("abcd", "dcba", strict=True)))
    edges = [{"tracks": [0, 1], "blocks": source}]
    one = layout.optimize_layout(tracks, genomes, edges, restarts=3, max_rounds=5)
    two = layout.optimize_layout(tracks, genomes, edges, restarts=3, max_rounds=5)
    assert one == two
    order, directions, report = one
    assert abs(order[0].index("a") - order[0].index("b")) == 1
    assert abs(order[0].index("c") - order[0].index("d")) == 1
    assert order[1] == list("abcd")
    assert directions[0]["a"] is False
    assert report["globally_optimal"] is False
    assert report["objective_after"]["total"] <= report["objective_before"]["total"] + 1e-12


@pytest.mark.parametrize("mode", ["none", "order", "order_orientation"])
def test_uninformative_zero_width_connections_keep_input_order_and_direction(tmp_path, mode):
    tracks = [{"species": "A", "seqids": list("dcba")}, {"species": "B", "seqids": list("badc")}]
    genomes = [genes(p, list("abcd"), 1) for p in "ab"]
    source = block_file(tmp_path, "ab", "".join(f"a{x}_0 a{x}_0 b{x}_0 b{x}_0 1 -\n" for x in "abcd"))
    order, direction, report = layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": source}], mode=mode)
    assert order == [list("dcba"), list("badc")]
    assert not any(value for row in direction for value in row.values())
    assert report["objective_after"]["total"] == 0
    assert report["displayed_block_counts"] == [4]


@pytest.mark.parametrize("change", ["noncontiguous", "overlap", "bad-lock", "unknown", "bad-score", "cross-sequence"])
def test_invalid_layout_constraints_and_sources_fail(tmp_path, change):
    tracks = [{"species": "A", "seqids": list("abc")}, {"species": "B", "seqids": list("abc")}]
    genomes = [genes(p, list("abc")) for p in "ab"]
    text = "aa_0 aa_7 ba_0 ba_7 8 +\n"
    if change == "noncontiguous":
        tracks[0]["groups"] = [["a", "c"]]
    elif change == "overlap":
        tracks[0]["groups"] = [["a", "b"], ["b", "c"]]
    elif change == "bad-lock":
        tracks[0]["fixed_orientation"] = {"unknown": "+"}
    elif change == "unknown":
        tracks[0]["fixed_oder"] = True
    elif change == "bad-score":
        text = text.replace(" 8 +", " 0 +")
    else:
        text = text.replace("aa_7", "ab_7")
    with pytest.raises(ValueError):
        layout.optimize_layout(tracks, genomes, [{"tracks": [0, 1], "blocks": block_file(tmp_path, "ab", text)}])


def test_panel_schema_rejects_unknown_comparisons_species_and_duplicate_json(tmp_path):
    from workflow.support.synteny_multitrack import load_panels

    pair = {"analysis_id": "ad", "target": {"species": "A"}, "query": {"species": "D"}}
    valid = {"panels": [{"panel_id": "adt", "tracks": [{"species": "A"}, {"species": "D"}], "comparisons": ["ad"]}]}
    path = tmp_path / "panels.json"
    path.write_text(json.dumps(valid))
    assert load_panels(path, [pair]) == valid["panels"]
    for key, value in (("comparisons", ["missing"]), ("tracks", [{"species": "A"}, {"species": "T"}]), ("seed", False)):
        bad = json.loads(json.dumps(valid))
        bad["panels"][0][key] = value
        path.write_text(json.dumps(bad))
        with pytest.raises(ValueError):
            load_panels(path, [pair])
    path.write_text('{"panels":[],"panels":[]}')
    with pytest.raises(ValueError, match="Duplicate"):
        load_panels(path, [pair])
