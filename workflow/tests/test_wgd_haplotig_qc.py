"""Sequence and depth diagnostics on paired loci of known orientation."""

import csv
import gzip
import random
import sys

import pytest

from workflow.support import wgd_haplotig_qc as qc


def data(tmp_path, *, reverse=False, low_complexity=False):
    rng = random.Random(24)
    locus = "".join(rng.choices("ACGT", k=10100)) if not low_complexity else "N" * 10100
    other = locus.translate(str.maketrans("ACGT", "TGCA"))[::-1] if reverse else locus
    genome = tmp_path / "genome.fna.gz"
    with gzip.open(genome, "wt") as f:
        f.write(f">X description\n{locus}\n>Y\n{other}\n")
    bed = tmp_path / "self.bed"
    bed.write_text("X\t5000\t5100\tA_a\nY\t5000\t5100\tA_b\n")
    pairs = tmp_path / "pairs.tsv"
    pairs.write_text("\t".join((*qc.KEYS, "replicated_node")) + "\n"
                     "q\t1\tA\tog\tA_a\tA_b\t1\nq\t1\tB\tog\tB_a\tB_b\t1\n"
                     "q\t2\tA\tother\tA_a\tA_b\t0\n")
    return pairs, "A", genome, bed


@pytest.mark.parametrize("reverse", [True, False])
def test_flanks_and_depth_require_both_copies_in_each_library(tmp_path, reverse):
    args = data(tmp_path, reverse=reverse)
    r, = qc.audit(*args)
    assert r["orientation"] == ("-" if reverse else "+")
    assert r["left_shared"] == r["right_shared"] == 1
    assert r["qc"] == "sequence_only" and r["both_half_depth"] == "NA"
    path = tmp_path / "depth.tsv"
    depths = "library\tgene_id\trelative_depth\nl1\tA_a\t0.5\nl1\tA_b\t0.3\nl2\tA_b\t0.7\n"
    for val, expected in [(.55, "possible_haplotig"), (.99, "depth_discordant")]:
        path.write_text(depths + f"l2\tA_a\t{val}\n")
        row, = qc.audit(*args, depth=path)
        assert row["qc"] == expected and row["libraries"] == 2
    for bad in ("", "l2\tA_a\tnan\n", "l2\tA_a\t-1\n", "l2\tA_b\t0.5\n"):
        path.write_text(depths + bad)
        with pytest.raises(ValueError, match="[Dd]epth"):
            list(qc.audit(*args, depth=path))


def test_ambiguous_and_overlapping_flanks_are_unassessed(tmp_path):
    args = data(tmp_path, low_complexity=True)
    assert next(qc.audit(*args))["qc"] == "insufficient_flanks"
    args = data(tmp_path)
    args[-1].write_text("X\t5000\t5100\tA_a\nX\t6200\t6300\tA_b\n")
    assert next(qc.audit(*args))["similar_flanks"] == "NA"
    args[-1].write_text("X\t5000\t5100\tA_a\nZ\t5000\t5100\tA_b\n")
    with pytest.raises(ValueError, match="Missing reference"):
        list(qc.audit(*args))


def test_qc_cli_keeps_ids_and_does_not_overwrite_input(tmp_path, monkeypatch):
    pairs, sp, genome, bed = data(tmp_path)
    out = tmp_path / "result.tsv"
    monkeypatch.setattr(sys, "argv", ["qc", "--pairs", str(pairs), "--species", sp,
                                     "--genome", str(genome), "--bed", str(bed), "--output", str(out)])
    qc.main()
    with out.open() as f:
        r, = csv.DictReader(f, delimiter="\t")
    assert (r["species_event_id"], r["family_id"], r["qc"]) == ("q", "og", "sequence_only")
    with pytest.raises(FileExistsError):
        qc.main()
