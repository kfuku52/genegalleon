"""Outgroup depth must distinguish a recurring track from a single high window."""

import pytest
from nwkit.clade_index import CladeIndex
from nwkit.util import read_tree

from workflow.support.wgd_depth import DepthScan, ordered_chain


def tree(text):
    return read_tree(text, "auto", True, quiet=True)


def sample(tmp_path, copies=5, *, ambiguous=False, missing=False, second=None):
    # Two full windows + one short terminal window. Include a repeated block on
    # one target contig and inversions. The reference is the basal outgroup.
    ref, target, links, members = [], [], [], []
    for i in range(250):
        ref.append(f"r{i//100}\t{i}\t{i+1}\tR_{i}\n")
        members.append({"og": f"g{i}", "R": f"R_{i}", "T": ", ".join(f"T_{i}_{c}" for c in range(copies))})
    for c in range(copies):
        for i in range(250):
            j = 250-i if c % 2 else i
            target.append(f"t{c}\t{j}\t{j+1}\tT_{i}_{c}\n")
        for w in range(3):
            if c == copies-1 and w == 1 and missing:
                continue
            block = ["###\n"] + [f"R_{i}\tT_{i}_{c}\t8\n" for i in range(100*w+10, 100*w+90, 10) if i < 250]
            links.extend(block)
            if c == 0:
                links.extend(block)
    row = dict(species_a="R", species_b="T")
    for key, data in (("bed_a", ref), ("bed_b", target), ("anchors", links)):
        path = tmp_path / key
        path.write_text("".join(data))
        row[key] = str(path)
    st = tree("((T:1,X:1):1,(R:1,Q:1):1);")
    pairs = [row]
    if second:
        for i, member in enumerate(members):
            member["Q"] = f"Q_{i}"
        (tmp_path / "q.bed").write_text("".join(ref).replace("R_", "Q_"))
        (tmp_path / "q.anchors").write_text("".join(
            line.replace("R_", "Q_") for line in links
            if line.startswith("#") or int(line.split()[1].split("_")[-1]) < second))
        pairs.append(dict(row, species_a="Q", bed_a=str(tmp_path / "q.bed"), anchors=str(tmp_path / "q.anchors")))
    scan = DepthScan(st, pairs, members, "og")
    for i in [10, 20, 30, 110, 120, 130]:
        if ambiguous and i % 100 != 10:
            continue
        reference = f"(R_{i},Q_{i})" if second else f"R_{i}"
        gt = tree(f"(({','.join(members[i]['T'].split(', '))}),{reference});")
        scan.observe(f"g{i}", gt, {g: g[0] for g in gt.leaf_names()})
    return scan


def results(scan, supported):
    index = CladeIndex(scan.tree)
    primary = [dict(species_event_id=index.clade_id_for_node(n),
                    age_assessment="supported" if frozenset(n.leaf_names()) in supported else "below_threshold")
               for n in scan.tree.descendants()]
    tables = {}
    for name, rows, fields in scan.results(primary):
        assert all(set(r) == set(fields) for r in rows)
        tables[name] = rows
    return tables


@pytest.mark.parametrize("copies", [2, 3, 4, 5, 6])
def test_no_ploidy_cap_and_no_double_count(tmp_path, copies):
    tables = results(sample(tmp_path, copies), {frozenset("T")})
    pair, = tables["depth_pairs"]
    assert pair["windows"] == pair["windows_at_max"] == pair["contigs_at_max"] == 2
    assert pair["repeated_depth"] == pair["max_3og"] == pair["raw_max"] == copies
    assert pair["placement"] == "single_supported"
    assert len(tables["depth_tracks"]) == copies*2
    assert {t["supported_ogs"] for t in tables["depth_tracks"]} == {3}
    assert any(r["target_first_rank"] > r["target_last_rank"] for r in tables["depth_tracks"])
    branch, = [r for r in tables["depth_branches"] if r["pairs"]]
    assert branch["depth_status"] == "one_reference" and branch["repeated_depth"] == copies


def test_peak_and_repeated_depth_differ(tmp_path):
    tables = results(sample(tmp_path, missing=True), {frozenset("TX")})
    pair, = tables["depth_pairs"]
    assert pair["max_2og"] == 5 and pair["repeated_depth"] == 4
    assert pair["depth_histogram"] == "4:1,5:1"
    assert any(r["depth_status"] == "one_daughter" for r in tables["depth_branches"])


def test_unobserved_and_wrong_split_do_not_vote(tmp_path):
    scan = sample(tmp_path, ambiguous=True)
    # A gene from the other daughter below the T-side node invalidates the split.
    gt = tree("((T_20_0,R_extra),R_20);")
    scan.observe("g20", gt, {"T_20_0": "T", "R_extra": "R", "R_20": "R"})
    tables = results(scan, {frozenset("T")})
    pair, = tables["depth_pairs"]
    assert pair["max_1og"] == 5 and pair["max_2og"] == 0
    assert pair["windows_at_max"] == 0 and pair["repeated_depth"] == "NA"
    assert tables["depth_tracks"][0]["tested_ogs"] == 2
    assert any(r["depth_status"] == "insufficient" for r in tables["depth_branches"])


def test_no_forced_placement_or_promotion(tmp_path):
    scan = sample(tmp_path)
    for calls, placement in [(set(), "none_supported"), ({frozenset("TX"), frozenset("T")}, "multiple_supported")]:
        tables = results(scan, calls)
        pair, = tables["depth_pairs"]
        assert pair["placement"] == placement and pair["repeated_depth"] == 5
        assert all(r["repeated_depth"] == "NA" for r in tables["depth_branches"])


def test_chain_is_ordered_and_tandems_have_one_vote():
    chain = ordered_chain([(1, 3, "a"), (2, 2, "a"), (3, 4, "b"), (4, 6, "c"), (5, 5, "d"), (6, 8, "e")])
    assert len(chain) == 4 and len({x[2] for x in chain}) == 4
    assert sorted(chain) == chain and chain == sorted(chain, key=lambda x: x[1])

@pytest.mark.parametrize(("second", "depth", "label"), [(5, 5, "multiple_references"), (4, "NA", "discordant")])
def test_cross_reference_consistency(tmp_path, second, depth, label):
    tables = results(sample(tmp_path, second=second), {frozenset("T")})
    branch, = [r for r in tables["depth_branches"] if r["pairs"]]
    assert (branch["repeated_depth"], branch["depth_status"]) == (depth, label)
    assert branch["references"] == branch["informative_pairs"] == 2
    assert branch["min_repeated_depth"] == second and branch["max_repeated_depth"] == 5
    assert branch["pairs_at_max"] == (2 if second == 5 else 1)
    assert branch["repeated_depth_histogram"] == ("5:2" if second == 5 else "4:1,5:1")
