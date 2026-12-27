"""Exercise the public reports on a synthetic panel, genomes and normalized depths."""

import csv
import gzip
import random
import re
import subprocess
import sys
from statistics import median
from unittest.mock import patch
from zipfile import ZipFile

import pytest

from workflow.support import wgd_haplotig_qc as qc
from workflow.support import wgd_terminal_flanks as review
from workflow.support import wgd_terminal_origins as origins

TIP = "000:A|Ω'[]"
FIRST = "001:Ω;'[x]"
OLD = "0007"
CASES = (
    # OG, tree, focal membership count, assembly configuration
    (FIRST, "((A1,A2),B1,C1,D1)", 2, "same"),
    (OLD, "(((A1,B1),(A2,B2)),C1,D1)", 2, "reverse"),
    ("star", "(A1,A2,B1,C1,D1)", 3, "one_side"),
    ("absent", None, 2, "ambiguous"),
    ("bare", "((A1,B1),(A2,B2))", 2, "close"),
    ("wider", "(((A1,C1),(A2,C2)),D1,E1)", 3, "partial"),
    ("edge", "(A1,A2,B1,C1)", 2, "touching"),
    ("many", None, 3, "multiple"),
)
DEPTH_HEADER = "library\tgene_id\trelative_depth\n"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        assert len(reader.fieldnames) == len(set(reader.fieldnames))
        rows = list(reader)
    assert all(None not in row and None not in row.values() for row in rows)
    return rows


def write(path, rows, fields=None):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cli(script, *args):
    return subprocess.run([sys.executable, "-B", script, *args], capture_output=True, text=True, check=False)


def assembly(rng, index, mode, bed, fasta):
    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    left, right = dna(5000), dna(5000)
    x = left + "A" * 100 + right
    y = left + "C" * 100 + right
    if mode == "reverse":
        y = y.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    elif mode == "ambiguous":
        y = "N" * 5000 + y[5000:]
    elif mode == "one_side":
        y = y[:5100] + dna(5000)
    elif mode == "partial":
        y = y[:7600] + dna(2500)
    a, b = f"0{index}:x", f"0{index}:y"
    bed.append(f"{a}\t5000\t5100\tA_{index}.1\t0\t+\n")
    if mode in ("close", "touching"):
        # A gap of 9,999 bp shares one base. A gap of 10,000 shares none.
        offset = int(mode == "close")
        x += y[offset:]
        bed.append(f"{a}\t{15100-offset}\t{15200-offset}\tA_{index}.2\t0\t-\n")
    else:
        bed.append(f"{b}\t5000\t5100\tA_{index}.2\t0\t-\n")
        fasta.append(f">{b} description\n{y}\n")
    if mode == "multiple":
        bed.append(f"{b}\t7200\t7300\tA_{index}.3\n")
    fasta.append(f">{a}\n{x[:5000].lower()}\n{x[5000:]}\n")


@pytest.fixture(scope="module")
def sources(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("panel")
    species = "ABCDE"
    groups = {TIP: "A", "0": "AB", "NA": "ABC", "R": "ABCD", **{s: s for s in species[1:]}}
    (tmp_path / "hierarchy_branches.tsv").write_text(
        "branch_id\tdescendant_taxa\n" + "".join(f"{k}\t{','.join(v)}\n" for k, v in groups.items())
    )
    bed, raw = tmp_path / "bed", tmp_path / "self"
    bed.mkdir()
    raw.mkdir()
    membership = ["Orthogroup\t" + "\t".join(species)]
    loci, anchors, fasta = [], [], []
    rng = random.Random(203)
    with ZipFile(tmp_path / "trees.zip", "w") as archive:
        for i, (og, tree, copies, mode) in enumerate(CASES, 1):
            tokens = set(re.findall(r"[A-E]\d", tree or "")) | {f"A{j+1}" for j in range(copies)}
            ids = {t: f"{t[0]}_{i}.{t[1]}" for t in sorted(tokens)}
            cells = [", ".join(g for t, g in ids.items() if t[0] == s) for s in species]
            membership.append("\t".join([og, *cells]))
            if tree:
                text = re.sub(r"[A-E]\d", lambda m, names=ids: names[m[0]], tree)
                archive.writestr(f"{og}_root.nwk", text + ";")
            assembly(rng, i, mode, loci, fasta)
            anchors.append(f"###\nA_{i}.2 A_{i}.1 1\n")
            if mode == "multiple":
                anchors.append(f"###\nA_{i}.1 A_{i}.3 1\n")
    (tmp_path / "MCL_Orthogroups.tsv").write_text("\n".join(membership) + "\n")
    (bed / "A.bed").write_text("".join(loci))
    (raw / "A.anchors").write_text("".join(anchors))
    (bed / "B.bed").write_text("X\t0\t10\tB_2.1\nY\t0\t10\tB_2.2\n")
    (raw / "B.anchors").write_text("###\nB_2.1 B_2.2 2\n")
    with gzip.open(tmp_path / "A.fa.gz", "wt") as stream:
        stream.writelines(fasta)
    previous = tmp_path / "origins"
    origins.run(tmp_path, raw, tmp_path / "trees.zip", previous)
    return (previous / "pairs.tsv").read_bytes(), (tmp_path / "A.fa.gz").read_bytes(), (bed / "A.bed").read_bytes()


@pytest.fixture
def panel(tmp_path, sources):
    pairs, genome, bed = tmp_path / "pairs.tsv", tmp_path / "A.fa.gz", tmp_path / "A.bed"
    for path, data in zip((pairs, genome, bed), sources, strict=True):
        path.write_bytes(data)
    return pairs, "A", genome, bed, tmp_path / "new"


def arguments(panel):
    pairs, sp, genome, bed, out = panel
    return ["--pairs", pairs, "--species", sp, "--genome", genome, "--bed", bed, "--out", out]


def test_end_to_end_and_denominators(panel):
    pairs, _, _, _, out = panel
    result = cli(review.__file__, *arguments(panel))
    assert (result.returncode, result.stdout, result.stderr) == (0, "", "")
    assert sorted(p.name for p in out.iterdir()) == ["pairs.tsv", "summary.tsv"]
    source = [p for p in read(pairs) if p["species"] == "A" and p["unique"] == "1"]
    rows = read(out / "pairs.tsv")
    assert len(rows) == len(source) == 7
    for before, after in zip(source, rows, strict=True):
        assert before.items() <= after.items()
        assert "replicated_node" not in after
    by_og = {r["og_id"]: r for r in rows}
    assert by_og[FIRST]["branch_id"] == TIP and by_og[FIRST]["terminal"] == "1"
    assert by_og[OLD]["ancestor_id"] == "0" and by_og[OLD]["anchored"] == "1"
    assert by_og["wider"]["ancestor_id"] == "NA" and by_og["wider"]["reason"] == "missing_sister"
    assert by_og["bare"]["witness_no_outgroup"] == "1"
    assert by_og["absent"]["reason"] == "missing_tree"
    assert by_og[OLD]["orientation"] == "-" and by_og[FIRST]["orientation"] == "+"
    assert by_og["star"]["qc"] == "no_flank_signal"
    assert float(by_og["star"]["left_shared"]) == 1 and float(by_og["star"]["min_shared"]) == 0
    assert 0.45 < float(by_og["wider"]["min_shared"]) < 0.55
    for key in ("absent", "bare"):
        p = by_og[key]
        assert p["qc"] == "insufficient_flanks"
        assert all(p[k] == "NA" for k in ("left_shared", "right_shared", "min_shared", "orientation", "similar_flanks"))
    for key in (FIRST, OLD, "edge", "wider"):
        assert by_og[key]["qc"] == "sequence_only"
        assert by_og[key]["both_half_depth"] == "NA" and by_og[key]["libraries"] == "0"

    summary = read(out / "summary.tsv")
    expected = {
        "all": (7, 5), "eligible": (4, 3), "terminal": (1, 1), "witnessed": (2, 2),
        "assigned": (2, 1), "unresolved": (2, 1), "ineligible": (3, 2),
    }
    assert len(summary) == 14
    for i, subset in enumerate(("unique", "exact")):
        groups = {r["group"]: r for r in summary if r["subset"] == subset}
        assert groups.keys() == expected.keys()
        assert groups["all"]["assigned_witnessed"] == groups["eligible"]["assigned_witnessed"] == "1"
        assert groups["all"]["sequence_only"] == str(4-i)
        assert groups["all"]["no_score"] == "2"
        assert groups["all"]["no_flank_signal"] == str(1-i)
        assert groups["ineligible"]["witnessed"] == "1"
        assert groups["ineligible"]["assigned"] == str(1-i)
        for group, r in groups.items():
            assert (r["branch_id"], r["species"]) == (TIP, "A")
            assert int(r["subset_pairs"]) == expected["all"][i]
            assert int(r["pairs"]) == expected[group][i]
            assert int(r["pairs"]) == int(r["no_score"]) + int(r["evaluable"])
            assert r["depth_discordant"] == r["possible_haplotig"] == "0"
            scores = [
                min(float(p["left_shared"]), float(p["right_shared"])) for p in rows
                if p[subset] == "1" and p["similar_flanks"] != "NA"
                and (group == "all" or (p["eligible"] == "0" if group == "ineligible" else p[group] == "1"))
            ]
            assert int(r["evaluable"]) == len(scores)
            assert r["median_min_shared"] == (str(median(scores)) if scores else "NA")


@pytest.mark.parametrize("with_depth", [False, True])
def test_legacy_cli_parity(panel, tmp_path, with_depth):
    pairs, species, genome, bed, out = panel
    previous = [r for r in read(pairs) if r["species"] == species and r["unique"] == "1"]
    legacy, report = tmp_path / "self_tree_pairs.tsv", tmp_path / "legacy.tsv"
    legacy.write_text("\t".join((*qc.KEYS, "replicated_node")) + "\n" + "".join(
        f"q\t{TIP}\tA\t{p['og_id']}\t{p['x']}\t{p['y']}\t1\n" for p in previous
    ))
    options = []
    if with_depth:
        depth = tmp_path / "depth.tsv"
        depth.write_text(DEPTH_HEADER + "".join(
            f"{lib}\t{p[key]}\t{0.71 if p['og_id'] == OLD and key == 'y' and lib == 'b' else value}\n"
            for p in previous for key in ("x", "y") for lib, value in (("a", 0.3), ("b", 0.7))
        ))
        options = ["--depth", depth]
    result = cli(qc.__file__, "--pairs", legacy, "--species", species, "--genome", genome,
                 "--bed", bed, "--output", report, *options)
    assert result.returncode == 0, result.stderr
    with patch.object(gzip, "open", wraps=gzip.open) as opened:
        review.main(list(map(str, [*arguments(panel), *options])))
        opened.assert_called_once()
    for old, new in zip(read(report), read(out / "pairs.tsv"), strict=True):
        assert (old["family_id"], old["gene_a"], old["gene_b"]) == (new["og_id"], new["x"], new["y"])
        assert all(old[k] == new[k] for k in qc.FIELDS if k not in qc.KEYS)
    if with_depth:
        all_rows = [r for r in read(out / "summary.tsv") if r["group"] == "all"]
        for r in all_rows:
            assert r["possible_haplotig"] == ("3" if r["subset"] == "unique" else "2")
            assert r["depth_discordant"] == "1" and r["sequence_only"] == "0"


def test_order_plain_fasta_and_no_clobber(panel, tmp_path):
    pairs, species, genome, bed, out = panel
    review.run(*panel)
    original = {f.name: f.read_bytes() for f in out.iterdir()}
    with pytest.raises(FileExistsError):
        review.run(*panel)
    rows = read(pairs)
    changed = tmp_path / "reordered.tsv"
    write(changed, reversed(rows), list(reversed(rows[0])))
    plain = tmp_path / "genome.fa"
    plain.write_bytes(gzip.decompress(genome.read_bytes()))
    bed.write_bytes(b"\xef\xbb\xbf" + bed.read_bytes())
    second = tmp_path / "second"
    review.run(changed, species, plain, bed, second)
    assert original == {f.name: f.read_bytes() for f in second.iterdir()}
    assert original == {f.name: f.read_bytes() for f in out.iterdir()}
    link = tmp_path / "dangling"
    link.symlink_to(tmp_path / "missing")
    result = cli(review.__file__, *arguments((*panel[:-1], link)))
    assert result.returncode == 2 and "already exists" in result.stderr
    assert link.is_symlink() and not link.exists()


def test_no_unique_distinct_from_absent_species(panel):
    pairs, _, _, _, out = panel
    source = read(pairs)
    write(pairs, [p for p in source if p["species"] == "B"])
    result = cli(review.__file__, *arguments(panel))
    assert result.returncode == 2 and "No pairs" in result.stderr and not out.exists()
    write(pairs, [p for p in source if p["og_id"] == "many"])
    with patch.object(qc, "_flanks") as flanks:
        review.run(*panel)
        flanks.assert_not_called()
    assert read(out / "pairs.tsv") == []
    summary = read(out / "summary.tsv")
    assert len(summary) == 14
    for r in summary:
        assert r["branch_id"] == TIP and r["median_min_shared"] == "NA"
        assert all(v == "0" for k, v in r.items() if k not in ("branch_id", "species", "subset", "group", "median_min_shared"))


@pytest.mark.parametrize(("og", "change"), [
    (FIRST, {"species": ""}),
    (FIRST, {"branch_id": "other"}),
    (FIRST, {"branch_id": "B"}),
    (FIRST, {"og_id": "bad id"}),
    (FIRST, {"x": "A_1.2", "chrom_x": "01:y"}),
    (FIRST, {"y": "B_2.1"}),
    (FIRST, {"y": "A_unknown"}),
    (FIRST, {"chrom_x": "01:y"}),
    (FIRST, {"chrom_y": "01:x"}),
    (FIRST, {"unique": "0"}),
    (FIRST, {"exact": "0"}),
    (FIRST, {"eligible": "true"}),
    (FIRST, {"eligible": "0"}),
    (FIRST, {"reason": "missing_tree"}),
    (FIRST, {"copies": "1"}),
    (FIRST, {"candidate_pairs": "2"}),
    (FIRST, {"unresolved": "1"}),
    ("star", {"exact": "1"}),
    ("star", {"unresolved": "0"}),
    ("star", {"ancestor_id": "001"}),
    ("many", {"candidate_pairs": "1", "unique": "1"}),
    ("many", {"candidate_pairs": "3"}),
    ("many", {"unique": "2"}),
    ("absent", {"reason": "other"}),
    ("absent", {"terminal": "1"}),
    ("absent", {"missing_genes": ""}),
    ("bare", {"witness_no_outgroup": "0"}),
    ("bare", {"anchored": "1"}),
    (OLD, {"terminal": "1"}),
    (OLD, {"witnessed": "0"}),
    (OLD, {"anchor_testable": "0"}),
    (OLD, {"witness_testable": "0"}),
    (OLD, {"assigned": "0"}),
    (OLD, {"ancestor_id": ""}),
    (OLD, {"ancestor_id": TIP}),
    (OLD, {"ancestor_id": "B"}),
    (OLD, {"ancestor_hits": "0"}),
    (OLD, {"event_id": ""}),
    (OLD, {"tested_ancestors": "-1"}),
])
def test_inconsistent_origins_rejected_before_fasta(panel, og, change):
    pairs, _, _, _, out = panel
    rows = read(pairs)
    next(p for p in rows if p["og_id"] == og and p["species"] == "A").update(change)
    write(pairs, rows)
    with patch.object(qc, "_flanks") as flanks, pytest.raises(ValueError):
        review.run(*panel)
    flanks.assert_not_called()
    assert not out.exists()


def test_bad_table_and_repeated_seeds(panel):
    pairs, _, _, _, out = panel
    lines = pairs.read_text().splitlines()
    original = read(pairs)
    for altered in (
        [], lines[:1], [lines[0].replace("ancestor_id", "exact"), *lines[1:]],
        [lines[0].replace("exact", ""), *lines[1:]], [lines[0].replace("exact", "unknown"), *lines[1:]],
        [*lines, lines[1] + "\textra"], [*lines, "wrong\twidth"],
    ):
        pairs.write_text("\n".join(altered) + "\n")
        with pytest.raises(ValueError):
            review.run(*panel)
        assert not out.exists()
    first = next(p for p in original if p["og_id"] == FIRST)
    second = next(p for p in original if p["og_id"] == OLD and p["species"] == "A")
    for extra in (
        first, dict(first, og_id="other"),
        dict(first, x=first["y"], y=first["x"], chrom_x=first["chrom_y"], chrom_y=first["chrom_x"]),
        dict(second, og_id=FIRST), dict(first, og_id="other", x=second["x"], chrom_x=second["chrom_x"]),
        dict(first, species="different"),
    ):
        write(pairs, [extra, *original])
        with pytest.raises(ValueError):
            review.run(*panel)
        assert not out.exists()


def test_depth_requires_complete_valid_libraries(panel, tmp_path):
    pairs, _, _, _, out = panel
    tested = [p for p in read(pairs) if p["species"] == "A" and p["unique"] == "1"]
    genes = [p[k] for p in tested for k in ("x", "y")]
    valid = DEPTH_HEADER + "".join(f"lib\t{g}\t0.5\n" for g in genes)
    depth = tmp_path / "bad.tsv"
    for data in (
        DEPTH_HEADER, valid.replace("relative_depth", "value"), valid.replace("gene_id", "library"),
        valid.replace("\nlib\t", "\n \t", 1), valid.replace("0.5", "nan", 1), valid.replace("0.5", "-1", 1),
        valid + f"lib\t{genes[0]}\t0.3\n", valid + "lib\tB_1\t0.3\n", valid + f"l2\t{genes[1]}\t0.5\n",
    ):
        depth.write_text(data)
        with pytest.raises(ValueError):
            review.run(*panel, depth=depth)
        assert not out.exists()


def test_invalid_bed_and_reference(panel):
    _, _, genome, bed, out = panel
    original = bed.read_text()
    for bad in (
        "", "broken\n", original + original, original.replace("A_1.1", "B_1.1"),
        original.replace("5000", "-2", 1), original.replace("5100", "5000", 1),
        original.replace("01:x", "different"), original.replace("5100", "99999", 1),
    ):
        bed.write_text(bad)
        with pytest.raises(ValueError):
            review.run(*panel)
        assert not out.exists()
    bed.write_text(original)
    fasta = gzip.decompress(genome.read_bytes())
    for invalid in (b"", fasta + b">01:x\nACGT\n", fasta.replace(b">01:x", b">"), b">01:x\nN\n"):
        genome.write_bytes(gzip.compress(invalid))
        with pytest.raises(ValueError):
            review.run(*panel)
        assert not out.exists()
    genome.write_bytes(gzip.compress(fasta)[:-6])
    result = cli(review.__file__, *arguments(panel))
    assert result.returncode == 2 and "Traceback" not in result.stderr and not out.exists()


def test_missing_copy_unresolved_parent_and_ambiguous_hits(panel):
    pairs, _, _, _, out = panel
    source = read(pairs)
    a = {r["og_id"]: r for r in source if r["species"] == "A"}
    a["absent"].update(reason="missing_copy", observed_genes="1", missing_gene_count="1",
                       observed_focal_genes="1", missing_genes=a["absent"]["y"])
    a["wider"]["reason"] = "unresolved_parent"
    a[OLD].update(ancestor_hits="2", tested_ancestors="2", assigned="0", ambiguous="1",
                  ancestor_id="", event_id="", all_focal="0", both_anchors="0")
    write(pairs, source)
    review.run(*panel)
    checked = {p["og_id"]: p for p in read(out / "pairs.tsv")}
    assert checked["absent"]["reason"] == "missing_copy"
    assert checked["wider"]["assigned"] == "1"
    assert checked[OLD]["ambiguous"] == checked[OLD]["witnessed"] == "1"
    assert checked[OLD]["assigned"] == checked[OLD]["unresolved"] == "0"
