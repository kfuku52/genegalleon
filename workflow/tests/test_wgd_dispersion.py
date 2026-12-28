"""Synthetic, offline checks for the standalone one-edge WGD test."""

import csv
import math
import subprocess
import sys
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path

import pytest

from workflow.support import wgd_dispersion as model
from workflow.support.wgd_self_tree import BLOCK_FIELDS, PAIR_FIELDS


def panel(paths):
    return {i: (0, *path) for i, path in enumerate(paths)}


def score(paths, direct_parent_p=0.):
    """Use maximal direct evidence by default to isolate the other safeguards."""
    families = panel(paths)
    regions = {og: og for og in families}
    return model.dispersion_test(families, regions, regions, direct_parent_p)


def enumerate_null(paths):
    """Enumerate placements of both sets of D labels, independently of the implementation."""
    left = [i for i, path in enumerate(paths) if path[0] != "P"]
    right = [i for i, path in enumerate(paths) if path[1] != "P"]
    for x, y in product(combinations(left, sum(a == "D" for a, b in paths)),
                        combinations(right, sum(b == "D" for a, b in paths))):
        yield sum((a == "P" or i in x) and (b == "P" or i in y) and a + b != "PP"
                  for i, (a, b) in enumerate(paths))


def test_exact_tail_matches_all_assignments_in_two_strata():
    first = ["PP", "PD", "DP", "DD", "--", "--"]
    second = ["P-", "DP", "D-", "-D", "--"]
    samples = [a + b for a, b in product(enumerate_null(first), enumerate_null(second))]
    families = {(s, i): (s, *path) for s, paths in enumerate((first, second)) for i, path in enumerate(paths)}
    result = model.association_test(families)
    assert result["shared_families"] == 4
    assert result["informative_strata"] == 2
    assert result["expected_shared"] == pytest.approx(sum(samples) / len(samples))
    assert result["association_p"] == pytest.approx(sum(x >= 4 for x in samples) / len(samples))
    flipped = {og: (s, b, a) for og, (s, a, b) in families.items()}
    assert model.association_test(flipped)["association_p"] == result["association_p"]


def test_displaced_dd_needs_parent_evidence_and_pp_is_held_out():
    paths = ["DD"] * 10 + ["--"] * 90
    ambiguous = score(paths)
    p = 1 / math.comb(100, 10)
    assert ambiguous["status"] == "ambiguous_dd"
    assert ambiguous["association_p"] == pytest.approx(p, abs=0)
    assert ambiguous["dispersion_p"] is None
    assert score(paths + ["P-"])["status"] == "ambiguous_dd"
    for n in (1, 100):
        result = score(paths + ["PP"] * n)
        assert result["pp_families"] == n
        assert result["shared_families"] == 10
        assert result["dispersion_p"] == ambiguous["association_p"]
    direct = score(["PP"] * 100 + ["--"] * 50)
    assert direct["status"] == "no_displacement"
    assert direct["association_p"] == 1 and direct["dispersion_p"] is None


def test_mixed_displacement_and_independent_child_bursts():
    mixed = score(["PD", "DP"] * 6 + ["--"] * 60)
    assert mixed["pd_families"] == mixed["dp_families"] == 6
    assert mixed["dd_families"] == 0 and mixed["dispersion_p"] < 1e-10
    # Two large bursts, sharing exactly the expected number under independence.
    null = score(["PP", "PP"] + ["D-"] * 18 + ["-D"] * 28 + ["DD"] * 12 + ["--"] * 42)
    assert null["left_d_families"] == 30 and null["right_d_families"] == 40
    assert null["expected_shared"] == null["dd_families"] == 12
    assert null["dispersion_p"] > .5
    assert score(["PP"] + ["D-", "-D"] * 40)["association_p"] == 1
    with pytest.raises(ValueError, match="Expected P"):
        score(["XP"])


def test_dispersion_requires_a_valid_direct_probability():
    paths = ["PD", "DP"] * 3 + ["--"] * 12
    with pytest.raises(TypeError, match="direct_parent_p"):
        model.dispersion_test(panel(paths), {}, {})
    for p in (None, -.1, 1.1, math.nan, math.inf):
        with pytest.raises(ValueError):
            score(paths, p)
    association = model.association_test(panel(paths))["association_p"]
    assert 0 < association < .1
    for p in (0., association / 2, .1, 1.):
        result = score(paths, p)
        assert result["association_p"] == association
        assert result["direct_parent_p"] == p
        assert result["dispersion_p"] == max(association, p)


def write(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        table = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


PARENT = "B,A,A2"
LEFT = "A2,A"
IDS = {"B": 11, PARENT: 4, "O": 8, "A2": 0, LEFT: 7, "A": 2}


def fixture(tmp_path, paths, *, copies=None, region=None, genomes=((PARENT, "A", 1e-12), (PARENT, "B", .2))):
    tree = tmp_path / "species.nwk"
    tree.write_text("[&R](O:2,(B:1,('A2':.5,A:.5)98:5e-1)old:1)[&&NHX:nwkit_rooted=yes];\n")
    directory = tmp_path / "evidence"
    directory.mkdir()
    counts = tmp_path / "MCL_Orthogroups.GeneCount.tsv"
    records = {c: dict(species_event_id=f"event-{i}", branch_id=i) for c, i in IDS.items()}
    baseline = []
    for clade, record in records.items():
        p, q = {"O": ("NA", "NA"), "B": (.001, .03), LEFT: (.01, .07)}.get(clade, (.5, .75))
        baseline.append(dict(record, descendant_taxa=clade, p=p, q=q,
                             status="no_opportunities" if clade == "O" else "tested"))
    write(directory / "hierarchy_branches.tsv", list(baseline[0]), baseline)
    write(directory / "hierarchy_genomes.tsv", ["species_event_id", "branch_id", "species", "p"],
          (dict(records[c], species=sp, p=p) for c, sp, p in genomes))
    pairs, rows = [], []
    blocks = defaultdict(set)

    def match(clade, sp, family, replicated, block):
        pairs.append(dict(records[clade], family_id=family, species=sp, replicated_node=int(replicated),
                          gene_a=f"{sp}_{family}_a", gene_b=f"{sp}_{family}_b"))
        if replicated:
            blocks[clade, sp, block].add(family)

    for i, path in enumerate(paths):
        og = {0: "001", 1: "1", 2: "NA"}.get(i, f"og{i}")
        values = dict(A=2, A2=2, B=2, O=1)
        values.update((copies or {}).get(i, {}))
        rows.append(dict(Orthogroup=og, Total=sum(n for n in values.values() if isinstance(n, int)), **values))
        block = region(i) if region else i
        if path[0] == "P":
            match(PARENT, "A", og, path == "PP", block)
        if path[1] == "P":
            match(PARENT, "B", og, path == "PP", block)
        if path[0] == "D":
            for species in ("A", "A2"):
                match(LEFT, species, og, True, block)
        if path[1] == "D":
            match("B", "B", og, True, block)
    write(counts, list(rows[0]), rows)
    write(directory / "self_tree_pairs.tsv", PAIR_FIELDS, pairs)
    write(directory / "self_tree_blocks.tsv", BLOCK_FIELDS,
          (dict(records[c], species=sp, block_id=k, family_ids=",".join(sorted(ogs)), supporting_families=len(ogs))
           for (c, sp, k), ogs in blocks.items()))
    return tree, directory, counts


def target(inputs):
    return next(row for row in model.evaluate(*inputs) if row["descendant_taxa"] == PARENT)


def command(inputs, out):
    tree, directory, counts = inputs
    return [sys.executable, str(Path(model.__file__)), "--tree", str(tree), "--evidence", str(directory),
            "--counts", str(counts), "--out", str(out)]


def test_public_cli_panel_ids_by_and_exclusive_output(tmp_path):
    paths = ["PP", "PD", "DP", "DD"] * 4 + ["--"] * 64
    inputs = fixture(tmp_path, paths)
    original = {path: path.read_bytes() for path in tmp_path.rglob("*") if path.is_file()}
    out = tmp_path / "output.tsv"
    cmd = command(inputs, out)
    subprocess.run(cmd, check=True)
    rows = read(out)
    assert [int(r["branch_id"]) for r in rows] == sorted(IDS.values())
    assert {r["species_event_id"] for r in rows} == {f"event-{i}" for i in IDS.values()}
    by_clade = {r["descendant_taxa"]: r for r in rows}
    row = by_clade[PARENT]
    assert (row["left_branch_id"], row["right_branch_id"]) == ("7", "11")
    assert row["status"] == "tested" and row["assessment"] == "supported"
    assert float(row["baseline_p"]) == .5 and float(row["baseline_q"]) == .75
    assert [row[f"{k}_families"] for k in ("pp", "pd", "dp", "dd")] == ["4"] * 4
    assert row["left_components"] == row["right_components"] == "8"
    p = 3 * 1e-12  # A2 has no genome row but still counts.
    expected = score(paths, p)
    assert float(row["association_p"]) == expected["association_p"] < p
    assert float(row["direct_parent_p"]) == p
    assert float(row["dispersion_p"]) == expected["dispersion_p"] == p < 1e-10
    factor = 6 * (49 / 20)  # All six branches, including the unavailable tip.
    assert float(row["combined_p"]) == 2 * p
    assert float(row["combined_q"]) == factor * 2 * p
    assert by_clade["B"]["status"] == "tip"
    assert by_clade["B"]["combined_p"] == by_clade["B"]["baseline_p"] == "0.001"
    assert float(by_clade["B"]["combined_q"]) == pytest.approx(.001 * factor / 2)
    assert by_clade["O"]["combined_q"] == "NA" and by_clade["O"]["assessment"] == "unassessed"
    assert float(by_clade[LEFT]["combined_p"]) == .02
    assert by_clade[LEFT]["assessment"] == "not_significant"
    assert {path for path in tmp_path.rglob("*") if path.is_file()} == set(original) | {out}
    failed = subprocess.run(command(inputs, inputs[0]), capture_output=True, text=True)
    assert failed.returncode == 2 and "exists" in failed.stderr
    assert all(path.read_bytes() == content for path, content in original.items())


def test_tiny_dd_tail_with_weak_direct_parent_evidence(tmp_path):
    # Shared anchor survival can align independent child bursts despite a few PP hits.
    paths = ["PP"] * 2 + ["DD"] * 10 + ["--"] * 90
    inputs = fixture(tmp_path, paths, genomes=[(PARENT, "A", .125), (LEFT, "A", 0.), ("B", "B", 0.)])
    out = tmp_path / "output.tsv"
    subprocess.run(command(inputs, out), check=True)
    rows = {row["descendant_taxa"]: row for row in read(out)}
    row = rows[PARENT]
    assert row["status"] == "tested" and row["assessment"] == "not_significant"
    assert float(row["association_p"]) == pytest.approx(1 / math.comb(100, 10), abs=0)
    assert float(row["direct_parent_p"]) == float(row["dispersion_p"]) == .375
    assert float(row["combined_p"]) == .75 and float(row["combined_q"]) == 1.
    assert rows["B"]["combined_p"] == rows["B"]["baseline_p"] == "0.001"


@pytest.mark.parametrize("genomes", [[], [(LEFT, "A", 0.)], [(PARENT, "B", .5)]])
def test_empty_missing_or_weak_genome_evidence_cannot_rescue_dd(tmp_path, genomes):
    result = target(fixture(tmp_path, ["PP"] + ["DD"] * 10 + ["--"] * 90, genomes=genomes))
    assert result["status"] == "tested" and result["association_p"] < 1e-10
    assert result["direct_parent_p"] == result["dispersion_p"] == result["combined_p"] == 1.
    assert result["assessment"] == "not_significant"


def test_association_limits_dispersion_when_parent_evidence_is_strong(tmp_path):
    paths = ["PP"] + ["DD"] * 5 + ["--"] * 15
    genomes = [(PARENT, "A2", 1.), (PARENT, "B", 1e-6), (PARENT, "A", .5)]
    result = target(fixture(tmp_path, paths, genomes=genomes))
    assert result["direct_parent_p"] == 3 * 1e-6
    assert result["dispersion_p"] == result["association_p"] == 1 / math.comb(20, 5)
    assert result["combined_p"] == 2 * result["association_p"]


def test_missing_absent_and_insufficient_copy_opportunities(tmp_path):
    copies = {0: {"O": 0}, 1: {"A2": "NA"}, 2: {"B": "."}, 3: {"O": ""}, 4: {"B": 1},
              5: {"A": 0, "A2": 1}}
    result = target(fixture(tmp_path, ["DD", "DD", "DD", "PP", "--", "--"], copies=copies))
    assert result["eligible_families"] == 0 and result["dd_families"] == 0
    assert result["status"] == "no_eligible_families" and result["dispersion_p"] is None
    assert result["combined_p"] == 1


def test_copy_and_coverage_strata_prevent_spurious_overlap(tmp_path):
    paths = ["PP"] + ["DD"] * 8 + ["--"] * 30
    # Counts in different strata cannot provide controls for the saturated DD stratum.
    copies = {i: {"B": 3} if i % 2 else {"A2": 0} for i in range(9, len(paths))}
    result = target(fixture(tmp_path, paths, copies=copies))
    assert score(paths)["dispersion_p"] < .001
    assert result["status"] == "fixed_margins" and result["informative_strata"] == 0
    assert result["expected_shared"] == 8 and result["association_p"] == 1


def test_fixed_stratum_cannot_rescue_one_region(tmp_path):
    paths = ["PP"] + ["DD"] * 9 + ["--"] * 30
    result = target(fixture(tmp_path, paths, copies={1: {"B": 3}}, region=lambda i: int(i == 1)))
    assert result["association_p"] < .001
    assert result["left_components"] == result["right_components"] == 1
    assert result["status"] == "limited_spread" and result["dispersion_p"] is None


def test_duplicates_single_region_and_bridging_og(tmp_path):
    inputs = fixture(tmp_path, ["PP"] + ["DD"] * 6 + ["--"] * 30, region=lambda i: i % 2)
    pairs, blocks = (inputs[1] / f"self_tree_{name}.tsv" for name in ("pairs", "blocks"))
    before = target(inputs)
    assert before["left_components"] == before["right_components"] == 2
    write(pairs, PAIR_FIELDS, read(pairs) * 2)
    write(blocks, BLOCK_FIELDS, read(blocks) * 2)
    assert target(inputs) == before
    rows = read(blocks)
    # A second block for the same OG joins both regions, even across species.
    for row in rows:
        if row["species"] == "A" and row["branch_id"] == "7" and row["block_id"] == "0":
            row.update(family_ids=row["family_ids"] + ",1", supporting_families=4)
    write(blocks, BLOCK_FIELDS, rows)
    result = target(inputs)
    assert result["dd_families"] == 6 and result["association_p"] == before["association_p"]
    assert result["left_components"] == 1 and result["right_components"] == 2
    assert result["status"] == "limited_spread" and result["dispersion_p"] is None


def test_ignore_grandchildren_unreplicated_child_and_conflicting_parent_splits(tmp_path):
    inputs = fixture(tmp_path, ["P-", "-D", "-D", "PP", "--"])
    pairs = inputs[1] / "self_tree_pairs.tsv"
    blocks = inputs[1] / "self_tree_blocks.tsv"
    extra = [dict(branch_id=IDS[c], species_event_id=f"event-{IDS[c]}", family_id=og, species=sp, replicated_node=r,
                  gene_a=f"{sp}_{og}_a", gene_b=f"{sp}_{og}_b")
             for c, og, sp, r in [(PARENT, "001", "B", 0), (LEFT, "1", "A", 0), ("A", "NA", "A", 1)]]
    write(pairs, PAIR_FIELDS, read(pairs) + extra)
    write(blocks, BLOCK_FIELDS, read(blocks) + [
        dict(species="A", branch_id=2, block_id=3, species_event_id="event-2", supporting_families=1, family_ids="NA")])
    result = target(inputs)
    assert result["ambiguous_pp_families"] == 1 and result["pp_families"] == 1
    assert result["left_d_families"] == result["shared_families"] == 0
    assert result["right_d_families"] == 2


def test_topology_is_a_set_match_and_never_a_traversal_number(tmp_path):
    inputs = fixture(tmp_path, ["PP", "PD", "DP", "DD", "--"])
    before = model.evaluate(*inputs)
    inputs[0].write_text("(((A,A2)swap,B),O);")
    assert model.evaluate(*inputs) == before
    for tree in ("(((A,B),A2),O);", "(((A,A),B),O);", "(((A,A2),B),X);",
                 "[&U](((A,A2),B),O);", "(((A,A2),B),O)[&&NHX:nwkit_rooted=unknown];",
                 "(((A,A2),B),O);(A,B);", "(((A,A2),B),O)"):
        inputs[0].write_text(tree)
        with pytest.raises(ValueError):
            model.evaluate(*inputs)


@pytest.mark.parametrize("filename,field,value", [
    ("hierarchy_branches", "species_event_id", "event-4"),
    ("hierarchy_branches", "branch_id", "4"),
    ("hierarchy_branches", "descendant_taxa", "B,B"),
    ("hierarchy_branches", "p", "nan"),
    ("hierarchy_branches", "q", "1.1"),
    ("hierarchy_branches", "q", "NA"),
    ("hierarchy_genomes", "species_event_id", "event-7"),
    ("hierarchy_genomes", "branch_id", "7"),
    ("hierarchy_genomes", "species", "O"),
    ("hierarchy_genomes", "p", "-0.1"),
    ("hierarchy_genomes", "p", "1.1"),
    ("hierarchy_genomes", "p", "nan"),
    ("hierarchy_genomes", "p", "NA"),
    ("hierarchy_genomes", "p", ""),
    ("self_tree_pairs", "species_event_id", "event-7"),
    ("self_tree_pairs", "branch_id", "7"),
    ("self_tree_pairs", "species", "O"),
    ("self_tree_pairs", "replicated_node", "yes"),
    ("self_tree_pairs", "family_id", "unknown"),
    ("self_tree_pairs", "gene_a", "A_1_a"),
    ("self_tree_blocks", "family_ids", "unknown"),
    ("self_tree_blocks", "branch_id", "7"),
    ("counts", "Orthogroup", "1"),
    ("counts", "Total", "9"),
    ("counts", "A", "-1"),
    ("counts", "B", "1.5"),
])
def test_invalid_inputs_fail_before_creating_output(tmp_path, filename, field, value):
    inputs = fixture(tmp_path, ["PP", "DD", "--"])
    path = inputs[2] if filename == "counts" else inputs[1] / f"{filename}.tsv"
    rows = read(path)
    rows[0][field] = value
    write(path, list(rows[0]), rows)
    out = tmp_path / "invalid.tsv"
    with pytest.raises(SystemExit) as exc:
        model.main(command(inputs, out)[2:])
    assert exc.value.code == 2
    assert not out.exists()


def test_genome_table_is_required_and_rejects_duplicate_species(tmp_path):
    inputs = fixture(tmp_path, ["PP", "DD", "--"])
    path = inputs[1] / "hierarchy_genomes.tsv"
    rows = read(path)
    path.rename(tmp_path / "saved.tsv")
    with pytest.raises(FileNotFoundError, match="hierarchy_genomes"):
        model.evaluate(*inputs)
    for duplicate in (rows[0], dict(rows[0], p=1.)):
        write(path, list(rows[0]), rows + [duplicate])
        with pytest.raises(ValueError, match="Duplicate"):
            model.evaluate(*inputs)


def test_incomplete_tables_wrong_species_and_unavailable_anchors(tmp_path):
    inputs = fixture(tmp_path, ["--"] * 4)
    assert target(inputs)["status"] == "no_parent_support"
    data = inputs[2].read_text()
    for bad in (data.replace("\tA2\t", "\tX\t"), data.replace("\tA2\t", "\tA\t"), data + "short\t0\n"):
        inputs[2].write_text(bad)
        with pytest.raises(ValueError):
            model.evaluate(*inputs)
    inputs[2].write_text(data.replace("Orthogroup", "family_id"))
    assert target(inputs)["eligible_families"] == 4
    path = inputs[1] / "hierarchy_branches.tsv"
    rows = read(path)
    write(path, list(rows[0]), rows[1:])
    with pytest.raises(ValueError, match="every nonroot"):
        model.evaluate(*inputs)


def test_parent_precedence_and_local_sister_coverage(tmp_path):
    inputs = fixture(tmp_path, ["PP", "--", "--"], copies={0: {"B": 3}, 1: {"B": 0}, 2: {"O": "NA"}})
    pairs = inputs[1] / "self_tree_pairs.tsv"
    blocks = inputs[1] / "self_tree_blocks.tsv"
    # An additional nested duplication in a PP family cannot enter as a D.
    tip = dict(species="B", branch_id=11, species_event_id="event-11")
    write(pairs, PAIR_FIELDS, read(pairs) + [
        dict(tip, family_id="001", gene_a="B_001_a", gene_b="B_001_c", replicated_node=1)])
    write(blocks, BLOCK_FIELDS, read(blocks) + [
        dict(tip, block_id=2, supporting_families=1, family_ids="001")])
    rows = {row["descendant_taxa"]: row for row in model.evaluate(*inputs)}
    assert rows[PARENT]["pp_families"] == rows[PARENT]["eligible_families"] == 1
    assert rows[PARENT]["right_d_families"] == rows[PARENT]["shared_families"] == 0
    # B is the sister for LEFT. A missing more distant O does not exclude that OG.
    assert rows[LEFT]["eligible_families"] == 2


def test_polytomies_keep_the_panel_without_arbitrary_resolutions(tmp_path):
    inputs = fixture(tmp_path, ["--"], genomes=[])
    path = inputs[1] / "hierarchy_branches.tsv"
    rows = read(path)
    write(path, list(rows[0]), [row for row in rows if row["descendant_taxa"] != LEFT])
    inputs[0].write_text("((A,B,A2),O);")
    assert target(inputs)["status"] == "nonbinary"
    write(path, list(rows[0]), [row for row in rows if row["descendant_taxa"] != PARENT])
    inputs[0].write_text("((A,A2),B,O);")
    with pytest.raises(ValueError, match="rooted"):
        model.evaluate(*inputs)
    inputs[0].write_text("((A,A2),B,O)[&&NHX:nwkit_rooted=yes];")
    assert len(model.evaluate(*inputs)) == 5
