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


def reference_panel(newick, supported, *, missing=(), risk=(), sensitive=(), short=(), quality=None):
    from workflow.support.wgd_depth_reference import select

    st = tree(newick)
    index = CladeIndex(st)
    primary = []
    for n in st.descendants():
        clade = "".join(sorted(n.leaf_names()))
        status = "supported" if clade in supported else "age_sensitive" if clade in sensitive else "below_threshold"
        primary.append(dict(species_event_id=index.clade_id_for_node(n), assessment="below_threshold",
                            age_assessment=status, clade=clade))
    genomes = {s: dict(quality=(quality or {}).get(s, 1), risk=int(s in risk), window_contigs=1 if s in short else 2)
               for s in st.leaf_names() if s not in missing}
    panels, audit = select(st, primary[::-1], genomes)
    key = {r["species_event_id"]: r["clade"] for r in primary}
    return ({key[r["species_event_id"]]: panels[r["branch_id"]] for r in audit},
            {(key[r["species_event_id"]], r["species"]): r for r in audit})


def test_auto_panel_unique_paths_diversity_and_both_daughters():
    panels, audit = reference_panel("(((((A:1,B:1):1,C:2):1,(D:2,E:2):1):1,F:4):1,G:5);",
                                    {"ABC", "A", "G"})
    assert panels["ABC"][0] == ["D", "F", "E"]
    assert set(panels["ABC"][1]) == {"B", "C"}
    assert audit["ABC", "A"]["reason"] == "later_event"
    assert audit["ABC", "G"]["events"] == 1
    assert audit["A", "D"]["reason"] == "earlier_event"
    assert panels["A"] == (["B", "C"], ["A"])
    assert audit["ABC", "D"]["split"] != audit["ABC", "F"]["split"]
    assert audit["ABC", "D"]["split"] == audit["ABC", "E"]["split"]
    assert audit["ABC", "E"]["reason"] == "reserve"


def test_auto_panel_quality_flags_and_finite_supply():
    topology = "((((T:1,A:1):1,B:2):1,C:3):1,D:4);"
    panels, _ = reference_panel(topology, {"T"}, quality={"A": .1})
    assert panels["T"][0] == ["B", "C", "D"]
    panels, audit = reference_panel(topology, {"T"}, risk={"A"}, sensitive={"B"}, short={"C"})
    assert panels["T"][0] == ["D", "A", "B"]
    assert audit["T", "C"]["reason"] == "too_few_contigs"
    panels, audit = reference_panel(topology, {"T"}, missing={"B", "D"}, short={"C"})
    assert panels["T"][0] == ["A"]
    assert audit["T", "B"]["reason"] == "no_genome"
    panels, _ = reference_panel(topology, set())
    assert not panels


def test_auto_depth_genomes_require_consistent_representatives(tmp_path):
    from workflow.support.wgd_depth_reference import genome_quality, read_sources

    full, subset, protein = (tmp_path / name for name in ("full", "subset", "seq"))
    full.write_text("x\t0\t2\tT_a\nx\t2\t4\tT_b\ny\t0\t2\tT_c\n")
    subset.write_text("x\t0\t2\tT_a\n")
    protein.write_text(">T_a\nM\n>T_b\nM\n>T_c\nM\n")
    row = dict(species="T", alignment_bed="full", bed="subset", protein="seq", risk="1")

    def sources(rows):
        return read_sources(rows, {"T"}, lambda x, _: tmp_path / x, {}, lambda path: "digest")

    for bad in ([], [row, row], [dict(row, species="Z")], [dict(row, risk="yes")], [dict(row, protein="")]):
        with pytest.raises(ValueError):
            sources(bad)
    data = sources([row])
    with pytest.raises(ValueError, match="whole contigs"):
        genome_quality(data, [{"T": "T_a"}])
    subset.write_text("x\t0\t2\tT_a\nx\t2\t4\tT_b\n")
    score = genome_quality(data, [{"T": "T_a"}, {"T": "T_c"}])["T"]
    assert (score["placed"], score["loci"], score["covered_ogs"], score["conserved_ogs"], score["risk"]) == (2, 3, 1, 2, 1)
    protein.write_text(">T_a\nM\n>T_b\nM\n")
    with pytest.raises(ValueError, match="Missing depth proteins"):
        genome_quality(data, [{"T": "T_a"}])


@pytest.mark.parametrize("observations, trigger", [
    ([4, 4], None), ([1, 1], "unresolved"), ([2, "NA"], "insufficient"), ([4, 5], "discordant"),
])
def test_reserve_trigger_retains_originals(observations, trigger):
    from workflow.support.wgd_depth_reference import reserve_reasons

    pairs = [dict(branch_id=3, repeated_depth=x) for x in observations]
    assert reserve_reasons(pairs) == ({} if trigger is None else {3: trigger})


def test_reserve_is_additive_and_uses_primary_views(tmp_path):
    from hashlib import sha256
    from zipfile import ZipFile

    from workflow.support.wgd_depth_reference import run
    from workflow.support.wgd_ssd import write_table

    st = tree("((T:1,X:1):3,((R:1,S:1):1,U:2):2);")
    sources, pairs, hashes = {}, [], {}
    for sp in "TRSU":
        bed, fasta = tmp_path / f"{sp}.bed", tmp_path / f"{sp}.pep"
        bed.write_text("".join(f"{c}\t{i}\t{i+1}\t{sp}_{i}_{c}\n" for c in range(2) for i in range(100)))
        fasta.write_text("".join(f">{sp}_{i}_{c}\nMA\n" for c in range(2) for i in range(100)))
        sources[sp] = dict(bed=str(bed), protein=str(fasta))
    for sp in "RSU":
        anchors = tmp_path / f"{sp}.anchors"
        anchors.write_text("".join("###\n" + "".join(
            f"{sp}_{i}_{ref}\tT_{i}_{target}\t10\n" for i in (10, 30, 60, 80))
            for ref in range(2) for target in range(1 if sp == "S" else 2)))
        hashes[str(anchors)] = sha256(anchors.read_bytes()).hexdigest()
        pairs.append(dict(species_a=sp, species_b="T", bed_a=sources[sp]["bed"],
                          bed_b=sources["T"]["bed"], anchors=str(anchors)))
    members, membership = [], {}
    with ZipFile(tmp_path / "trees.zip", "w") as archive:
        for i in (10, 30, 60, 80):
            row = {sp: f"{sp}_{i}_0, {sp}_{i}_1" for sp in "TRSU"}
            family = f"g{i}"
            members.append(dict(row, family=family))
            membership[family] = {g: sp for sp in row for g in row[sp].split(", ")}
            archive.writestr(f"trees/{family}_root.nwk", f"(({row['T']}),(({row['R']},{row['S']}),({row['U']})));")
    plan = dict(depth_genomes=sources, depth_pairs=pairs, input_hashes=hashes, gene_trees=tmp_path / "trees.zip")
    index = CladeIndex(st)
    primary = [dict(species_event_id=index.clade_id_for_node(n), assessment="below_threshold",
                    age_assessment="supported" if n.name == "T" else "below_threshold") for n in st.descendants()]
    tables = run(plan, tmp_path, 1, st, primary, members, "family", membership.get, write_table)
    result = {name: rows for name, rows, _ in tables}
    assert [r["repeated_depth"] for r in result["depth_pairs"]] == [2, 1, 2]
    branch, = [r for r in result["depth_branches"] if r["pairs"]]
    assert (branch["depth_status"], branch["repeated_depth"], branch["references"]) == ("discordant", "NA", 3)
    assert "discordant" in (tmp_path / "depth_comparisons.tsv").read_text()
    consensus, = [r for r in result["depth_consensus"] if r["weighted_status"] == "replicated"]
    assert consensus["weighted_depth"] == 2 and consensus["leading_share"] == pytest.approx(2 / 3)
    parallel = tmp_path / "parallel"
    parallel.mkdir()
    assert run(plan, parallel, 2, st, primary, members, "family", membership.get, write_table) == tables
    for name in ("depth_comparisons.tsv", "depth_genomes.tsv", "depth_selection.tsv"):
        assert (tmp_path / name).read_bytes() == (parallel / name).read_bytes()
    with pytest.raises(ValueError, match="Cached depth BED"):
        pairs[0]["bed_a"] = sources["S"]["bed"]
        run(plan, tmp_path, 1, st, primary, members, "family", membership.get, write_table)


def test_reference_weight_uses_recurrent_contigs_coverage_quality_and_og_stability():
    from workflow.support.wgd_depth_reference import weight_comparisons

    def pair(ref, depth, covered=3, windows=4):
        return dict(species_event_id="E", branch_id=7, reference=ref, target="T",
                    repeated_depth=depth, covered=covered, windows=windows)

    def window(ref, contig, lo, mid, hi):
        return dict(reference=ref, target="T", reference_contig=contig,
                    depth_1og=lo, depth_2og=mid, depth_3og=hi)

    quality = {r: {"quality": .5 if r == "A" else 1.} for r in "ABC"}
    pairs = [pair("A", 3), pair("B", 2), pair("C", "NA", 0, 0)]
    windows = [window("A", 1, 5, 4, 4), window("A", 1, 4, 4, 4),
               window("A", 2, 3, 3, 2), window("A", 3, 0, 0, 0)]
    windows += [window("B", i, 2, 2, 2) for i in range(3)] + [window("B", 3, 0, 0, 0)]
    a, b, c = weight_comparisons(pairs, windows, quality)
    assert (a["depth_1og"], a["depth_3og"], a["supporting_contigs"]) == (3, 2, 2)
    assert a["weight"] == pytest.approx(.5 * .75 * .5 * 2 / 3)
    assert b["weight"] == pytest.approx(.75 * 2 / 3)
    assert (a["target_share"], b["target_share"]) == pytest.approx((.2, .8))
    assert c["weight"] == c["target_share"] == 0 and c["depth_1og"] == "NA"


@pytest.mark.parametrize("panel,status,depth,leader", [
    ([(2, .2), (2, .15), (3, .65)], "one_reference", "NA", 3),
    ([(2, .26), (2, .25), (3, .49)], "replicated", 2, 2),
    ([(2, .3), (3, .2), (4, .5)], "no_majority", "NA", "NA"),
    ([(1, .7), (2, .3)], "unresolved", "NA", 1),
    ([("NA", 0)], "insufficient", "NA", "NA"),
])
def test_conservative_weighted_leader(panel, status, depth, leader):
    from workflow.support.wgd_depth_reference import depth_consensus

    rows = [dict(species_event_id="E", branch_id=2, depth_status="discordant")]
    votes = [dict(species_event_id="E", target="T", reference=str(i), repeated_depth=d, target_share=s)
             for i, (d, s) in enumerate(panel)]
    result, = depth_consensus(rows, votes)
    assert (result["weighted_status"], result["weighted_depth"], result["leading_depth"]) == (status, depth, leader)
    assert result == next(depth_consensus(rows, reversed(votes)))


def test_coverage_cannot_override_a_discordant_or_missing_daughter():
    from workflow.support.wgd_depth_reference import depth_consensus, with_consensus

    rows = [dict(species_event_id="E", branch_id=2, depth_status="discordant")]
    votes = [dict(species_event_id="E", target=t, reference=r, repeated_depth=d, target_share=.5)
             for t, d in [("T", 2), ("U", 3)] for r in "RS"]
    result, = depth_consensus(rows, votes)
    assert result["weighted_status"] == "target_conflict" and result["weighted_depth"] == "NA"
    assert result["weighted_distribution"] == "2:0.5,3:0.5"
    for v in votes[2:]:
        v.update(target_share=0, repeated_depth="NA")
    assert next(depth_consensus(rows, votes))["weighted_status"] == "insufficient"
    assert with_consensus(rows, []) is rows
    with pytest.raises(ValueError, match="branches must match"):
        with_consensus(rows, [result, result])


def test_parallel_alignments_share_budget_and_preserve_input_order(monkeypatch, tmp_path):
    from threading import Barrier

    from workflow.support import wgd_depth_reference as module

    barrier = Barrier(2, timeout=10)
    used = {}

    def align(sources, ref, target, directory, cpus):
        used[ref, target] = cpus
        barrier.wait()
        return directory / "direct.anchors"

    paths = {("R", name): tmp_path / name for name in ("X", "Y")}
    monkeypatch.setattr(module, "compute_pair", align)
    results = module.compute_missing({}, paths, 17)
    assert list(results) == list(paths)
    assert sorted(used.values()) == [8, 9]
    assert all(results[k] == d / "direct.anchors" for k, d in paths.items())


def test_parallel_alignment_failure_is_not_a_missing_observation(monkeypatch, tmp_path):
    from workflow.support import wgd_depth_reference as module

    def fail(*args):
        raise RuntimeError("alignment failed")

    monkeypatch.setattr(module, "compute_pair", fail)
    assert module.compute_missing({}, {}, 8) == {}
    with pytest.raises(RuntimeError, match="alignment failed"):
        module.compute_missing({}, {("R", "A"): tmp_path / "a", ("R", "B"): tmp_path / "b"}, 16)
