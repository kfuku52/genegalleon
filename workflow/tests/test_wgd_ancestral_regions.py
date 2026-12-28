"""Offline native-file and exact-null tests for the optional ancestral region screen."""

import csv
import subprocess
import sys
from collections import defaultdict
from itertools import product
from zipfile import ZipFile

import pytest

from workflow.support import wgd_ancestral_regions as model

A, B, C, OUTGROUP, X = "A_one", "B_two", "A_one_extra", "O_out", "X_old"
TARGET = f"{B},{C},{A}"
IDS = {A: 8, B: 13, C: 7, OUTGROUP: 0, X: 2, f"{A},{C}": 5, TARGET: 32, f"{TARGET},{OUTGROUP}": 9}


def table(path, rows):
    with path.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def tree_for(state, a, b, c, o, x):
    # C is a target descendant globally misplaced beyond its immediate
    # outgroup. Only the four actual anchor copies define the local split.
    diagonal = f"(({a[0]},{b[0]}),({a[1]},{b[1]}))"
    quartet = {
        "D": diagonal,
        "S": f"(({a[0]},{b[1]}),({a[1]},{b[0]}))",
        "species": f"(({a[0]},{a[1]}),({b[0]},{b[1]}))",
        "star": f"({a[0]},{a[1]},{b[0]},{b[1]})",
        "skew": f"((({a[0]},{b[0]}),{a[1]}),{b[1]})",
        "older": f"((({a[0]},{o}),{b[0]}),({a[1]},{b[1]}))",
        "missing": f"(({a[0]},{b[0]}),{b[1]})",
    }.get(state, diagonal)
    if state in ("no_sister", "older"):
        return f"({quartet},({c},{x}));"
    label = "[&U]" if state == "unrooted" else "[&R]"
    return f"{label}(({quartet}99:1,{o}),({c},{x}))[&&NHX:nwkit_rooted=yes];"


def fixture(tmp_path, specs, *, direct=1e-10):
    """Each spec gives anchor tree states and a string of singleton marker phases."""
    tree = tmp_path / "species.nwk"
    tree.write_text(f"({X},({OUTGROUP},({B},({C},'{A}')98:1)old:2));")
    evidence = tmp_path / "hierarchy"
    evidence.mkdir()
    branches = [["species_event_id", "branch_id", "descendant_taxa", "status", "p", "q"]]
    for clade, branch in IDS.items():
        p, q = {A: (.01, .08), TARGET: (.6, .9), f"{A},{C}": (.2, .7)}.get(clade, ("NA", "NA"))
        branches.append([f"node{branch}", branch, clade, "tested" if p != "NA" else "no_opportunities", p, q])
    table(evidence / "hierarchy_branches.tsv", branches)
    genomes = [["species_event_id", "branch_id", "species", "p"]]
    if direct is not None:
        genomes.append(["node32", 32, A, direct])
    table(evidence / "hierarchy_genomes.tsv", genomes)
    members = tmp_path / "MCL_Orthogroups.tsv"
    rows = [["Orthogroup", A, B, C, OUTGROUP, X]]
    source = tmp_path / "synteny"
    source.mkdir()
    manifest = source / "self.tsv"
    comparisons = [list(model.PAIR_FIELDS)]
    beds, anchors, trees = {A: [], B: []}, {A: [], B: []}, {}
    for i, (states, markers) in enumerate(specs):
        base = i * 10000
        for sp in (A, B):
            anchors[sp].append(["###"])
        for j, state in enumerate(states):
            og = f"OG{i * 100 + j:07d}"
            genes = {}
            for sp in (A, B):
                # Names and columns deliberately disagree with physical arm order.
                pair = [f"{sp}_locus.{og}_z", f"{sp}_locus.{og}_a"]
                genes[sp] = pair
                anchors[sp].append([*(pair if sp == A else reversed(pair)), "76L"])
                for arm, gene in enumerate(pair):
                    start = base + 2000 * arm + j * 10
                    beds[sp].append(["chr1", start, start + 5, gene, 0, "+"])
            c, o, x = (f"{sp}_{og}" for sp in (C, OUTGROUP, X))
            rows.append([og, ", ".join(genes[A]), ",".join(genes[B]), c, o, x])
            if state != "absent":
                trees[og] = tree_for(state, genes[A], genes[B], c, o, x)
        for j, marker in enumerate(markers):
            og = f"M{i}_{j}"
            row = [og]
            for sp in (A, B):
                gene = f"{sp}_{og}"
                row.append(gene + (f", {gene}_unmapped" if marker == "M" and sp == B else ""))
                arm = (j % 2) ^ (sp == B and marker == "S")
                start = base + 2000 * arm + 5 + j
                beds[sp].append(["chr1", start, start + 1, gene, 0, "-"])
            rows.append([*row, "", "", ""])
    for sp in (A, B):
        bed = f"{sp}.bed"
        path = f"{sp}.self.self.lifted.anchors"
        table(source / bed, reversed(beds[sp]))
        table(source / path, anchors[sp])
        comparisons.append([sp, sp, bed, bed, path])
    table(manifest, comparisons)
    table(members, rows)
    archive = tmp_path / "trees.zip"
    with ZipFile(archive, "w") as stream:
        for og in reversed(trees):
            stream.writestr(f"rooted/{og}_root.nwk", trees[og])
        stream.writestr("other.nwk", "ignored")
    return tree, evidence, members, manifest, archive, tmp_path / "results"


def results(out):
    rows = read(out / "branches.tsv")
    assert [int(r["branch_id"]) for r in rows] == sorted(IDS.values())
    branches = {r["descendant_taxa"]: r for r in rows}
    assert {c: r["species_event_id"] for c, r in branches.items()} == {c: f"node{i}" for c, i in IDS.items()}
    return branches, read(out / "pairs.tsv"), read(out / "regions.tsv")


def test_cli_local_phase_full_pair_panel_by_and_no_overwrite(tmp_path):
    tree, evidence, members, manifest, archive, out = fixture(tmp_path, [("DD", "D"), ("SS", "S")] * 7)
    cmd = [sys.executable, model.__file__, "--tree", tree, "--evidence", evidence, "--members", members,
           "--self", manifest, "--gene-trees", archive, "--out", out, "--cpus", "2"]
    subprocess.run(cmd, check=True)
    branches, pairs, regions = results(out)
    row = branches[TARGET]
    assert (row["status"], row["assessment"]) == ("tested", "supported")
    assert (row["baseline_p"], row["baseline_q"]) == ("0.6", "0.9")
    assert (row["possible_pairs"], row["tested_pairs"]) == ("2", "1")
    assert (row["best_species_a"], row["best_species_b"]) == (A, B)
    assert float(row["direct_parent_p"]) == pytest.approx(3e-10)
    assert float(row["phase_p"]) == float(row["region_p"]) == 2 / 2**14
    assert float(row["combined_p"]) == 4 / 2**14
    factor = len(IDS) * sum(1 / i for i in range(1, len(IDS) + 1))
    assert float(row["combined_q"]) == pytest.approx(factor * 4 / 2**14)
    assert float(branches[A]["combined_p"]) == .01
    assert float(branches[A]["combined_q"]) == pytest.approx(factor * .01 / 2)
    assert branches[B]["assessment"] == "unassessed"
    assert branches[f"{A},{C}"]["combined_p"] == "0.4"
    assert [(r["species_a"], r["species_b"], r["status"]) for r in pairs] == [
        (A, C, "missing_self"), (A, OUTGROUP, "missing_self"), (C, OUTGROUP, "missing_self"), (B, OUTGROUP, "missing_self"),
        (A, B, "tested"), (C, B, "missing_self")]
    assert float(pairs[-2]["phase_p"]) == 1 / 2**14
    assert len(regions) == 14 and all(r["agreements"] == "2" for r in regions)
    assert [r["predicted_phase"] for r in regions[:2]] == ["diagonal", "swapped"]
    assert (regions[0]["b1_start"], regions[0]["b1_end"], regions[0]["b2_start"]) == ("0", "15", "2000")
    original = {p.name: p.read_bytes() for p in out.iterdir()}
    failure = subprocess.run(cmd, capture_output=True, text=True)
    assert failure.returncode and "already exists" in failure.stderr
    assert {p.name: p.read_bytes() for p in out.iterdir()} == original


@pytest.mark.parametrize("good,direct", [(0, 1e-12), (4, 1e-12), (8, .1), (8, None)])
def test_opposing_balanced_and_ungated_phase(tmp_path, good, direct):
    inputs = fixture(tmp_path, [("DD", "D")] * good + [("SS", "D")] * (8 - good), direct=direct)
    model.run(*inputs)
    branches, pairs, _ = results(inputs[-1])
    row = branches[TARGET]
    p = sum(sum(signs) >= good for signs in product((0, 1), repeat=8)) / 256
    assert float(pairs[-2]["phase_p"]) == p
    assert int(row["discordant_regions"]) == 8 - good
    assert int(row["discordances"]) == 2 * (8 - good)
    assert float(row["phase_p"]) == min(1., 2*p)
    assert float(row["region_p"]) == max(min(1., 2*p), 3 * direct if direct else 1.)
    assert row["assessment"] == "not_significant"


def test_seed_is_held_out_and_exclusions_are_auditable(tmp_path):
    inputs = fixture(tmp_path, [
        (["species", "S", "D", "S"], "DS"),
        ("SDD", "M"),
        ("D", ""),
        (["no_sister", "older", "star", "skew", "unrooted", "missing", "absent", "species"], "D"),
        ("SSD", "SSD"),
    ])
    model.run(*inputs)
    branches, pairs, regions = results(inputs[-1])
    assert [r["block_a"] for r in regions] == ["4", "1", "2", "5", "3"]
    excluded, tied, opposite, majority, single = regions
    assert (tied["seed_family"], tied["predicted_phase"], tied["vote"]) == ("OG0000001", "swapped", "tied")
    assert (tied["agreements_ids"], tied["discordances_ids"]) == ("OG0000003", "OG0000002")
    assert (opposite["marker_diagonal"], opposite["seed_family"], opposite["vote"]) == (
        "0", "OG0000100", "discordant")
    assert (single["vote"], single["agreements"]) == ("unscored", "0")
    assert (excluded["missing_outgroup"], excluded["older"], excluded["species_specific"]) == ("1", "1", "1")
    assert (excluded["unresolved"], excluded["missing_copy"], excluded["missing_tree"]) == ("3", "1", "1")
    assert (majority["phase_source"], majority["predicted_phase"], majority["vote"]) == ("markers", "swapped", "agree")
    assert (majority["agreements"], majority["discordances"]) == ("2", "1")
    assert float(pairs[-2]["phase_p"]) == .75
    assert branches[TARGET]["informative_regions"] == "2"


def test_no_pseudoreplication_from_many_genes_one_region(tmp_path):
    inputs = fixture(tmp_path, [("D" * 70, "D")])
    model.run(*inputs)
    branches, _, _ = results(inputs[-1])
    row = branches[TARGET]
    assert (row["status"], row["agreements"], row["phase_p"]) == ("limited_spread", "70", "NA")
    assert (row["region_p"], row["combined_p"]) == ("NA", "1.0")


def test_all_pairs_across_daughters_use_their_own_projection(tmp_path):
    inputs = fixture(tmp_path, [("DD", "D")] * 5)
    _, _, members, manifest, archive, out = inputs
    # Add a second genome in A's daughter. Its physical copies follow the
    # opposite phase with B. For the nested A,C target B is inside the MRCA.
    for suffix in (".bed", ".self.self.lifted.anchors"):
        original = manifest.parent / (A + suffix)
        (manifest.parent / (C + suffix)).write_text(original.read_text().replace(A, C))
    with manifest.open("a") as stream:
        stream.write(f"{C}\t{C}\t{C}.bed\t{C}.bed\t{C}.self.self.lifted.anchors\n")
    rows = read(members)
    with ZipFile(archive, "w") as stream:
        for row in rows:
            row[C] = row[A].replace(A, C)
            if not row["Orthogroup"].startswith("OG"):
                continue
            a, aa = row[A].split(", ")
            c, cc = row[C].split(", ")
            b, bb = row[B].split(",")
            stream.writestr(row["Orthogroup"] + "_root.nwk",
                            f"(((({a},{cc}),{b}),(({aa},{c}),{bb})),{row[OUTGROUP]});")
    table(members, [list(rows[0]), *(list(row.values()) for row in rows)])
    model.run(*inputs)
    branches, pairs, _ = results(out)
    assert branches[TARGET]["tested_pairs"] == "2"
    assert float(branches[TARGET]["phase_p"]) == 2 / 32
    assert [(p["species_a"], p["species_b"], float(p["phase_p"])) for p in pairs[-2:]] == [
        (A, B, 1 / 32), (C, B, 1.)]
    assert pairs[0]["older"] == "10" and pairs[0]["phase_p"] == "NA"


def test_polytomy_and_empty_manifest_keep_unassessed_panel(tmp_path):
    inputs = fixture(tmp_path, [("DD", "D")], direct=None)
    tree, evidence, _, manifest, _, out = inputs
    tree.write_text(f"(({OUTGROUP},({A},{B},{C})),{X});")
    path = evidence / "hierarchy_branches.tsv"
    rows = read(path)
    table(path, [list(rows[0]), *(list(r.values()) for r in rows if r["branch_id"] != "5")])
    table(manifest, [list(model.PAIR_FIELDS)])
    model.run(*inputs)
    branches = {r["descendant_taxa"]: r for r in read(out / "branches.tsv")}
    assert set(branches) == set(IDS) - {f"{A},{C}"}
    assert branches[TARGET]["status"] == "nonbinary"
    assert branches[TARGET]["phase_p"] == "NA"
    missing = branches[f"{TARGET},{OUTGROUP}"]
    assert (missing["status"], missing["combined_q"], missing["assessment"]) == ("missing_self", "NA", "unassessed")
    assert len(read(out / "pairs.tsv")) == 3
    assert read(out / "regions.tsv") == []


def test_disjoint_selection_precedes_tree_availability_and_phase(tmp_path):
    inputs = fixture(tmp_path, [("DD", "D"), (["absent"] * 3, "D"), ("SS", "S")])
    # Move the larger block's first arm into the first block's second arm
    # in A alone. Block 3 has overlapping arms in B and is unusable.
    for sp, lo, shift in ((A, 10000, 7990), (B, 22000, 1999)):
        path = inputs[3].parent / f"{sp}.bed"
        with path.open() as stream:
            rows = list(csv.reader(stream, delimiter="\t"))
        for row in rows:
            if lo <= int(row[1]) < lo + 100:
                row[1:3] = [int(x) - shift for x in row[1:3]]
        table(path, rows)
    model.run(*inputs)
    _, pairs, regions = results(inputs[-1])
    assert (pairs[-2]["candidate_regions"], pairs[-2]["excluded_blocks_b"]) == ("2", "1")
    assert [(r["block_a"], r["block_b"], r["missing_tree"]) for r in regions] == [("2", "2", "3")]


def test_ambiguous_pairs_singletons_and_shared_og_cannot_be_reused():
    bed, genes, blocks = {}, {}, []
    for i, families in enumerate([["f", "g", "g", "h"], ["f", "j"], ["k", "l"]]):
        links = []
        for j, family in enumerate(families):
            pair = tuple(f"sp_{i}_{j}_{arm}" for arm in ("a", "b"))
            for gene in pair:
                genes[gene] = family, "sp", False
                bed[gene] = gene[-1], i * 100 + j * 10, i * 100 + j * 10 + 5
            links.append(pair)
        blocks.append((i, links + links[:1]))
    for i, name in enumerate(("marker", "anchor", "partner", "partial")):
        genes[name] = name, "sp", True
        bed[name] = ("a" if name != "partner" else "b", 5 + i, 36 if name == "partial" else 10 + i)
    blocks[0][1].append(("anchor", "partner"))
    genome = model.Genome(bed, blocks, genes)
    assert genome.ambiguous == 1
    assert set(genome.blocks[0].pairs) == {"f", "h"}
    assert genome.markers(genome.blocks[0]) == {"marker": 0}
    count, selected = model._select(genome, genome, 1, defaultdict(list))
    assert count == 5
    assert [(r.a.number, r.b.number) for r in selected] == [(0, 0), (2, 2)]
    # In the second genome f occurs only in block 0. Its presence in
    # block 1 of the first genome still prevents a second vote via j.
    other = model.Genome(bed, [blocks[0], (1, [blocks[1][1][1]]), blocks[2]], genes)
    count, selected = model._select(genome, other, 1, defaultdict(list))
    assert count == 4
    assert [(r.a.number, r.b.number) for r in selected] == [(0, 0), (2, 2)]


def test_even_one_nested_sister_copy_prevents_a_phase_vote():
    genes = {name: ("og", name[0], False) for name in ("a1", "a2", "b1", "b2", "o1", "o2")}
    tree = model.FamilyTree("((((a1,b1),o1),(a2,b2)),o2);", "og", genes, {"a": 1, "b": 2, "o": 4})
    assert tree.project(("a1", "a2", "b1", "b2"), 4) == "older"


@pytest.mark.parametrize("source,old,new", [
    ("membership", f"{B}_locus.OG0000000_z", f"{B}_locus.OG0000000_a"),
    ("membership", f"{C}_OG0000000", f"{A}_OG0000000"),
    ("bed", "chr1\t0\t5", "chr1\t0\t0"),
    ("bed", "\t0\t+", "\t0"),
    ("anchors", f"{A}_locus.OG0000000_z", f"{A}_unknown"),
    ("anchors", "\t76L", ""),
])
def test_invalid_gene_or_coordinate_inputs_are_errors(tmp_path, source, old, new):
    inputs = fixture(tmp_path, [("DD", "D")])
    parent = inputs[3].parent
    path = {"membership": inputs[2], "bed": parent / f"{A}.bed",
            "anchors": parent / f"{A}.self.self.lifted.anchors"}[source]
    assert old in path.read_text()
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(ValueError):
        model.run(*inputs)
    assert not inputs[-1].exists()


@pytest.mark.parametrize("filename,old,new", [
    ("hierarchy_branches", TARGET, f"{B},{C},{OUTGROUP}"),
    ("hierarchy_branches", "node32\t32", "node32\t13"),
    ("hierarchy_branches", "node32\t32", "node13\t32"),
    ("hierarchy_genomes", "node32\t32", "node13\t32"),
    ("hierarchy_genomes", "node32\t32", "node32\t13"),
    ("hierarchy_genomes", A, OUTGROUP),
    ("hierarchy_genomes", "1e-10", "nan"),
])
def test_bad_branch_or_genome_ids_fail_before_output(tmp_path, filename, old, new):
    inputs = fixture(tmp_path, [("DD", "D")])
    path = inputs[1] / f"{filename}.tsv"
    assert old in path.read_text()
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(ValueError):
        model.run(*inputs)
    assert not inputs[-1].exists()


def test_wrong_family_gene_and_duplicate_tree_are_errors(tmp_path):
    inputs = fixture(tmp_path, [("DD", "D")])
    archive = inputs[4]
    with ZipFile(archive, "a") as stream:
        stream.writestr("OG0000000_root.nwk", "(bad,worse);")
    with pytest.raises(ValueError, match="Duplicate"):
        model.run(*inputs)
    with ZipFile(archive, "w") as stream:
        stream.writestr("OG0000000_root.nwk", f"({A}_locus.OG0000001_a,{OUTGROUP}_OG0000000);")
    with pytest.raises(ValueError, match="mismatched gene"):
        model.run(*inputs)
    assert not inputs[-1].exists()
