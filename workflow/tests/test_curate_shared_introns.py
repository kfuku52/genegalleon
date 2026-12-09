import gzip

import pytest

from workflow.support.curate_shared_introns import curate


def gff_row(kind, first, last, attrs, phase="."):
    return f"ctg\ttool\t{kind}\t{first}\t{last}\t.\t+\t{phase}\t{attrs}\n"


def model(gene, transcript, cds_first, cds_last, *, next_exon=40, extra=""):
    return "".join([
        gff_row("mRNA", 1, 80, f"ID={transcript};Parent={gene}"),
        gff_row("exon", 1, 20, f"Parent={transcript}"),
        gff_row("exon", next_exon, 80, f"Parent={transcript}"),
        gff_row("CDS", cds_first, 20, f"Parent={transcript}", "0"),
        gff_row("CDS", next_exon, cds_last, f"Parent={transcript}", "0"),
        gff_row("intron", 21, 39, f"ID={transcript}.i;Parent={transcript}{extra}"),
    ])


@pytest.mark.parametrize("extra,next_exon,omitted", [("", 40, 2), (";Note=direct evidence", 40, 0), ("", 41, 0)])
def test_curate_preserves_models_and_checks_every_parent(tmp_path, extra, next_exon, omitted):
    text = (
        "##gff-version 3\n" + model("g1", "t1", 1, 80)
        + model("g2", "t2", 2, 70, next_exon=next_exon, extra=extra) + "##FASTA\n>ctg\nACGT\n"
    )
    source = tmp_path / "input.gff3.gz"
    with gzip.open(source, "wt") as stream:
        stream.write(text)
    output = tmp_path / "review"
    report = curate(source, output)
    assert report["omitted_rows"] == omitted
    expected = "".join(row for row in text.splitlines(keepends=True) if not omitted or "\tintron\t" not in row)
    assert (output / "annotation.gff3").read_text() == expected
    if next_exon == 40:
        pair, = report["candidate_pairs"]
        assert pair["contained_transcript"] == "t2"
        assert pair["contained_cds_frame"] == "mixed"
    else:
        assert report["candidate_pairs"] == []
    with pytest.raises(FileExistsError):
        curate(source, output)
