"""Synthetic panels for the stand-alone ancestral linkage producer."""

import csv
import hashlib
import json
import math
import random
import re
import runpy
from collections import defaultdict
from itertools import pairwise
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "support" / "wgd_ancestral_linkage.py"
tool = runpy.run_path(str(SCRIPT))


def training(og):
    return hashlib.sha256(og.encode()).digest()[0] < 128


def panel(root, *, size=36, count=8, extras=False, partial=False, duplicates=None):
    """Single retained genes alternate between local copies, differently in A and B."""
    root.mkdir()
    species = ["A", "B", "R"] + (["C", "D", "F"] if extras else [])
    branches = [("focal", "A,B,C" if extras else "A,B")]
    if extras:
        branches.append(("AC", "A,C"))
    branches.extend((s, s) for s in species)
    with (root / "branches.tsv").open("w") as handle:
        handle.write("species_event_id\tbranch_id\tdescendant_taxa\tstatus\tassessment\n")
        for name, taxa in branches:
            handle.write(f"id:{name}\t{name}\t{taxa}\tunused\tunknown\n")

    records = defaultdict(list)
    with (root / "members.tsv").open("w") as handle:
        handle.write("Orthogroup\t" + "\t".join(species) + "\n")
        for i in range(count * size):
            r, j = divmod(i, size)
            og = f"OG{i:05}"
            cells = []
            for s in species:
                if partial and ((s == "A" and i % 7 == 0) or (s == "B" and i % 9 == 0)):
                    cells.append("")
                    continue
                copy = (j // 2) % 2 if s == "B" else j % 2
                chrom = f"chr{r}"
                if s in "ABC":
                    chrom += f".{copy}"
                elif s == "F":
                    chrom = f"scaffold{i}"  # No usable windows.
                genes = [f"{s}_{og}"]
                if s == "D" or (partial and s == "R" and i % 11 == 0):
                    genes.append(f"{s}_{og}_unplaced")  # Still a duplicated outgroup OG.
                if partial and s == "B" and i % 5 == 0:
                    genes.append(f"{s}_{og}_extra")
                pos = 10 * (size - j if s == "B" else j)
                records[s].append((chrom, pos, genes[0]))
                if genes[-1].endswith("_extra"):
                    records[s].append((chrom, pos + 3, genes[-1]))
                if duplicates and s in duplicates.get(i, ""):
                    genes.append(f"{s}_{og}_other")
                    records[s].append((f"chr{r}.{1 - copy}", pos, genes[-1]))
                cells.append(", ".join(genes))
            handle.write("\t".join([og, *cells]) + "\n")
    for s, rows in records.items():
        with (root / f"{s}.bed").open("w") as handle:
            for chrom, pos, gene in sorted(rows):
                handle.write(f"{chrom}\t{pos}\t{pos + 2}\t{gene}\t0\t+\n")
    return root


def run(root, name="out", *flags):
    out = root / name
    tool["main"](
        [
            "--branches",
            str(root / "branches.tsv"),
            "--members",
            str(root / "members.tsv"),
            "--bed-dir",
            str(root),
            "--out",
            str(out),
            *flags,
        ]
    )
    tables = []
    for filename in ("branches", "regions", "linkage"):
        with (out / f"{filename}.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert all(None not in row and None not in row.values() for row in rows)
        tables.append(rows)
    return tables


def move_genes(path, heldout_only):
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    slots = [row for row in rows if not heldout_only or not training(row[3].split("_")[1])]
    genes = [row[3] for row in slots]
    if heldout_only:
        n = len(genes) // 2
        genes = genes[n:] + genes[:n]
    else:
        random.Random(11).shuffle(genes)
    for row, gene in zip(slots, genes, strict=True):
        row[3] = gene
    path.write_text("".join("\t".join(row) + "\n" for row in rows))


def discovery(tables):
    branches, regions, links = tables
    return (
        [(b["outgroup"], b["shared_regions"]) for b in branches],
        [
            (
                r["branch_id"],
                r["region_id"],
                r["chrom"],
                r["start"],
                r["end"],
                r["anchors"],
                [block[:3] for block in json.loads(r["intervals"])],
            )
            for r in regions
        ],
        [row for row in links if row["role"] == "train"],
    )


def test_differential_loss_and_seeded_control(tmp_path):
    root = panel(tmp_path / "panel")
    observed = run(root)
    branches, regions, links = observed
    assert [b["branch_id"] for b in branches] == ["focal", "A", "B", "R"]
    assert all(b["status"] == "terminal" for b in branches[1:])
    assert all(b["panel_p"] == "NA" for b in branches[1:])
    branch = branches[0]
    assert list(branch)[-3:] == ["p", "shuffle_seed", "panel_p"]
    assert list(regions[0])[-4:] == ["p", "a_multi_interval_ogs", "b_multi_interval_ogs", "paired_2x2_ogs"]
    assert branch["status"] == "tested" and branch["outgroup"] == "R"
    assert int(branch["tested_regions"]) >= 6
    assert int(branch["split_regions"]) >= 5
    assert all(r["a_multi_interval_ogs"] == r["b_multi_interval_ogs"] == r["paired_2x2_ogs"] == "0" for r in regions)
    assert float(branch["p"]) < 1e-6
    assert float(branch["panel_p"]) == 4 * float(branch["p"])
    assert int(branch["hit_ogs"]) > 0.8 * int(branch["test_ogs"]) > 70
    assert len({(r["species"], r["gene_id"]) for r in links}) == len(links)
    assert {r["role"] for r in links} == {"train", "test"}
    assert all((r["role"] == "train") == training(r["og_id"]) for r in links)
    assert len({r["og_id"] for r in links if r["role"] == "test"}) == int(branch["hit_ogs"])
    assert list(links[0]) == [
        "branch_id",
        "region_id",
        "species",
        "copy_id",
        "og_id",
        "gene_id",
        "role",
    ]
    joint = []
    for r in regions:
        if r["status"] == "tested":
            joint.append(max(float(r["a_p"]), float(r["b_p"])))
            assert float(r["p"]) == joint[-1]
    assert float(branch["p"]) == min(joint) * int(branch["shared_regions"])

    null = run(root, "null", "--shuffle-seed", "17")
    assert null == run(root, "repeat", "--shuffle-seed", "17")
    assert discovery(observed) == discovery(null)
    control = null[0][0]
    assert control["test_ogs"] == branch["test_ogs"]
    assert float(control["p"]) > 0.05
    assert float(control["panel_p"]) == 1
    assert int(control["hit_ogs"]) < 0.3 * int(control["test_ogs"])
    for left, right in zip(regions, null[1], strict=True):
        for key in ("a_population", "a_covered", "a_draws", "b_population", "b_covered", "b_draws"):
            assert left[key] == right[key]


def test_one_conserved_daughter_and_shuffled_genome(tmp_path):
    root = panel(tmp_path / "panel")
    original = run(root)
    move_genes(root / "B.bed", heldout_only=True)
    path = root / "branches.tsv"
    path.write_text(path.read_text().replace("unknown", "supported"))
    shifted = run(root, "shifted")
    assert discovery(original) == discovery(shifted)
    assert float(shifted[0][0]["p"]) == 1
    assert sum(int(r["b_hits"]) for r in shifted[1]) == 0
    assert sum(int(r["a_hits"]) for r in shifted[1]) > 70
    for s in "AB":
        move_genes(root / f"{s}.bed", heldout_only=False)
    shuffled = run(root, "shuffled")[0][0]
    assert shuffled["p"] == "NA" or float(shuffled["p"]) > 0.05


def test_duplicate_species_and_poor_references_add_no_votes(tmp_path):
    base = run(panel(tmp_path / "base"))
    root = panel(tmp_path / "large", extras=True)
    branches, regions, links = run(root)
    assert branches[0]["outgroup"] == "R"
    assert branches[0]["daughter_a"] == "AC"
    for key in ("test_ogs", "hit_ogs", "p", "shared_regions"):
        assert branches[0][key] == base[0][0][key]
    for x, y in zip(base[1], [r for r in regions if r["branch_id"] == "focal"], strict=True):
        for key in ("a_population", "a_covered", "a_draws", "a_hits", "a_p"):
            assert x[key] == y[key]
    assert len({(r["branch_id"], r["species"], r["gene_id"]) for r in links}) == len(links)
    assert {r["species"] for r in links if r["branch_id"] == "focal"} == set("ABC")
    (root / "C.bed").unlink()
    reduced = run(root, "reduced")[0][0]
    assert reduced["p"] == base[0][0]["p"] and reduced["missing_beds"] == "C"
    assert float(reduced["panel_p"]) == 8 * float(reduced["p"])
    (root / "R.bed").unlink()
    assert run(root, "missing")[0][0]["status"] == "no_usable_outgroup"


def test_outgroup_choice_survives_loss_of_heldout_signal(tmp_path):
    root = panel(tmp_path / "panel", extras=True)
    # F sorts before R and has the same gene inventory but disrupted neighborhoods.
    reference, rival = root / "R.bed", root / "F.bed"
    rival.write_text(reference.read_text().replace("R_", "F_"))
    move_genes(rival, heldout_only=False)
    before = run(root)
    move_genes(reference, heldout_only=True)
    after = run(root, "shifted")
    assert before[0][0]["outgroup"] == "R"
    assert discovery(before) == discovery(after)
    assert float(before[0][0]["p"]) < 0.001 and float(after[0][0]["p"]) == 1


def test_heldout_names_and_positions_do_not_change_discovery(tmp_path):
    root = panel(tmp_path / "panel", count=2)
    original = run(root, "original", "--max-gap", "0")

    def rename(match):
        og = match[0]
        if training(og):
            return og
        # Change OG and gene IDs while keeping the hash assignment fixed.
        new = f"renamed{og}"
        while training(new):
            new += "x"
        return new

    for path in [root / "members.tsv", *root.glob("*.bed")]:
        path.write_text(re.sub(r"OG\d+", rename, path.read_text()))
    renamed = run(root, "renamed", "--max-gap", "0")
    assert original[:2] == renamed[:2] and original[2] != renamed[2]
    assert discovery(original) == discovery(renamed)

    # Remove even the intervening test positions from the training chromosomes.
    for path in root.glob("*.bed"):
        kept, moved = [], []
        for i, line in enumerate(path.read_text().splitlines()):
            gene = line.split("\t")[3]
            if training(gene.split("_")[1]):
                kept.append(line)
            else:
                moved.append(f"background\t{i}\t{i + 1}\t{gene}")
        path.write_text("\n".join(kept + moved) + "\n")
    shifted = run(root, "shifted", "--max-gap", "0")
    assert discovery(original) == discovery(shifted)
    assert all(r["status"] == "missing_test_markers" for r in shifted[1])


def test_paired_2x2_requires_the_same_og_in_both_daughters(tmp_path):
    # AC vs B. OG7 qualifies in A and C but counts once, OG9 qualifies via C.
    # In the second window the two daughters duplicate different OGs.
    duplicates = {7: "ABC", 9: "BC", 11: "B", 48: "A", 50: "B"}
    root = panel(tmp_path / "panel", count=3, extras=True, duplicates=duplicates)
    # Leave a third shared prediction with no outgroup test markers.
    path = root / "R.bed"
    lines = path.read_text().splitlines(True)
    path.write_text("".join(line for line in lines if not line.startswith("chr2\t") or training(line.split()[3][2:])))
    branches, regions, _ = run(root)
    paired, disjoint, missing = [r for r in regions if r["branch_id"] == "focal"]
    assert branches[0]["split_regions"] == "2"
    assert paired["a_multi_interval_ogs"] == "2" and paired["b_multi_interval_ogs"] == "3"
    assert paired["paired_2x2_ogs"] == "2"
    assert disjoint["a_multi_interval_ogs"] == disjoint["b_multi_interval_ogs"] == "1"
    assert disjoint["paired_2x2_ogs"] == "0"
    assert missing["status"] == "missing_test_markers" and missing["paired_2x2_ogs"] == "0"
    assert branches[0]["best_region"] == disjoint["region_id"]
    assert float(branches[0]["p"]) == 3 * float(disjoint["p"])


def test_incomplete_retention_and_repeated_ogs(tmp_path):
    root = panel(tmp_path / "panel", partial=True)
    branches, regions, links = run(root)
    assert float(branches[0]["p"]) < 0.001
    assert all(int(r["og_id"][2:]) % 11 for r in links)
    assert any(r["gene_id"].endswith("_extra") for r in links)
    for r in regions:
        assert r["b_multi_interval_ogs"] == "0"  # Tandem copies in one interval count once.
        for side, species in zip("ab", "AB", strict=True):
            hits = {
                g["og_id"]
                for g in links
                if g["species"] == species
                and g["role"] == "test"
                and g["region_id"] == r["region_id"]
            }
            assert int(r[f"{side}_hits"]) == len(hits)
    (root / "A.bed").unlink()
    missing = run(root, "missing")
    assert missing[0][0]["missing_beds"] == "A"
    assert missing[0][0]["status"] == "missing_daughter_train"
    assert not missing[1] and not missing[2]


def test_constant_coverage_and_no_test_genes(tmp_path):
    root = panel(tmp_path / "panel", count=1)
    # All held-out reference slots lie in the only window.
    path = root / "R.bed"
    lines = path.read_text().splitlines()
    train = [line for line in lines if training(line.split("\t")[3][2:])]
    test = [line for line in lines if line not in train]
    rows = train[:1] + test + train[1:]
    path.write_text(
        "".join(f"chr0\t{i}\t{i + 1}\t{line.split()[3]}\n" for i, line in enumerate(rows))
    )
    branches, regions, _ = run(root)
    assert branches[0]["status"] == "unidentifiable" and branches[0]["p"] == "NA"
    assert branches[0]["panel_p"] == "NA"
    assert regions[0]["status"] == "constant_coverage"
    assert regions[0]["a_draws"] == regions[0]["a_population"]
    path.write_text("\n".join(train) + "\n")
    branches, regions, _ = run(root, "train_only")
    assert regions[0]["status"] == "missing_test_markers"
    assert branches[0]["p"] == "NA"


def test_tandem_copies_of_one_og_cannot_anchor_a_segment(tmp_path):
    root = panel(tmp_path / "panel", count=1)
    path = root / "members.tsv"
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    genes = [f"tandem{i}" for i in range(20)]
    for row in rows[1:]:
        if training(row[0]):
            row[1] = ", ".join(genes)
            break
    path.write_text("".join("\t".join(row) + "\n" for row in rows))
    (root / "A.bed").write_text(
        "".join(f"chr\t{i}\t{i + 1}\t{gene}\n" for i, gene in enumerate(genes))
    )
    branches, regions, links = run(root)
    assert branches[0]["status"] == "no_shared_prediction"
    assert regions[0]["a_population"] == "0" and regions[0]["p"] == "NA"
    assert not links


def test_single_copy_synteny_is_testable_without_split_support(tmp_path):
    root = panel(tmp_path / "panel")
    reference = (root / "R.bed").read_text()
    for s in "AB":
        (root / f"{s}.bed").write_text(reference.replace("R_", f"{s}_"))
    branches, regions, links = run(root, "observed", "--window", "10")
    assert float(branches[0]["p"]) < 0.001
    assert branches[0]["split_regions"] == "0"
    assert all(r["a_multi_species"] == r["b_multi_species"] == "0" for r in regions)
    assert all(r["paired_2x2_ogs"] == "0" for r in regions)
    for left, right in pairwise(regions):
        if left["chrom"] == right["chrom"]:
            assert int(left["end"]) <= int(right["start"])
    assert len(links) == len({(r["species"], r["gene_id"]) for r in links})


def test_exact_tail_and_disjoint_schedule():
    tail, block = tool["upper_tail"], tool["Block"]
    assert tail(10, 3, 4, 2) == (3 * math.comb(7, 2) + 7) / math.comb(10, 4)
    assert tail(10, 3, 4, 0) == 1
    assert tail(10, 10, 4, 4) is None
    blocks = [block("chr", 0, 20, 1, 5), block("chr", 0, 10, 2, 3), block("chr", 10, 20, 3, 3)]
    assert {b.region for b in tool["disjoint"](blocks)} == {2, 3}


@pytest.mark.parametrize(
    "filename,old,new,message",
    [
        ("members.tsv", "\tA\tB", "\tA\tA", "duplicate column"),
        ("members.tsv", "\tA\tB", "\t../A\tB", "invalid identifier"),
        ("members.tsv", "A_OG00000", "A_OG00000,", "invalid identifier"),
        ("members.tsv", "A_OG00000", "A_OG00001", "repeated gene"),
        ("members.tsv", "\nOG00000\t", "\nOG00001\t", "duplicate OG"),
        ("branches.tsv", "\tfocal\t", "\t\t", "invalid identifier"),
        ("branches.tsv", "\tA,B\t", "\tA,X\t", "unknown taxon"),
        ("branches.tsv", "\tA,B\t", "\tA,A\t", "duplicate/unknown"),
        ("branches.tsv", "\tfocal\t", "\tA\t", "duplicate branch"),
        ("branches.tsv", "unused", "bad\tfield", "wrong column count"),
        ("A.bed", "A_OG00000", "A_OG00001", "repeated BED gene"),
        ("A.bed", "\t0\t2\t", "\t50\t52\t", "unsorted interval"),
        ("A.bed", "\t0\t2\t", "\t0\t0\t", "invalid or unsorted"),
        ("A.bed", "A_OG00000", "bad name", "invalid identifier"),
    ],
)
def test_invalid_input(tmp_path, capsys, filename, old, new, message):
    root = panel(tmp_path / "panel", count=1)
    path = root / filename
    path.write_text(path.read_text().replace(old, new, 1))
    with pytest.raises(SystemExit) as error:
        run(root)
    assert error.value.code == 2 and message in capsys.readouterr().err
    assert not (root / "out").exists()


def test_unresolved_hierarchy_and_output_protection(tmp_path):
    root = panel(tmp_path / "panel", count=1)
    path = root / "branches.tsv"
    path.write_text(
        "".join(line for line in path.read_text().splitlines(True) if "\tB\t" not in line)
    )
    assert run(root)[0][0]["status"] == "unresolved_daughters"
    with pytest.raises(SystemExit):
        run(root)
