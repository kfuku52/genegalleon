"""Exercise CDSKIT, DIAMOND, MCL, MAFFT and NWKIT with small synthetic families."""

import csv
import gzip
import os
import subprocess
from pathlib import Path
from zipfile import ZipFile

import pytest

from workflow.demo import blocks, dataset
from workflow.support import paralog_ks as ks


@pytest.mark.parametrize("name", ["run_wgd_ksd", "GG_GENOME_ANNOTATION_RUN_WGD_KSD"])
def test_old_ks_setting_reports_replacement(tmp_path, name):
    entry = Path(__file__).resolve().parents[1] / "gg_genome_annotation_entrypoint.sh"
    result = subprocess.run(
        ["bash", str(entry)],
        cwd=entry.parent.parent,
        env={**os.environ, "GG_COMMON_TMP_ROOT": str(tmp_path), name: "1"},
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0 and name in result.stderr
    assert "run_paralog_ks" in result.stderr and "GG_GENOME_ANNOTATION_RUN_PARALOG_KS" in result.stderr


def test_preparation_and_code():
    assert ks.prepare_cds("gene", "au-g.gctTGA", 1) == ("ATGGCT", "MA")
    assert ks.prepare_cds("gene", "ATGGCTTGA", 2) == ("ATGGCTTGA", "MAW")
    assert ks.prepare_cds("gene", "ATGTAGXXXGCTTAA", 1) == ("ATGNNNNNNGCT", "MXXA")
    assert ks.prepare_cds("gene", "ATGTAGTGA", 1) == ("ATGNNN", "MX")
    assert ks.prepare_cds("gene", "ATGGCTT", 1) == ("ATGGCTNNN", "MAX")
    with pytest.raises(ValueError, match="Invalid CDS"):
        ks.prepare_cds("gene", "ATG!AA", 1)


def test_untranslated_records_still_participate_in_duplicate_detection(tmp_path):
    cds = tmp_path / "cds.fa"
    cds.write_text(">a\nNNN\n>b\nATGTAA\n")
    assert ks.load_genes(cds, 1) == {"b": ("ATG", "M")}
    cds.write_text(">a\nNNN\n>a\nATG\n")
    with pytest.raises(ValueError, match="Duplicate"):
        ks.load_genes(cds, 1)


def test_mixed_family_queue_stays_within_the_gene_budget():
    groups = [range(20)] + [range(2)] * 100
    pending = ks._pending_families(groups, 2)
    assert pending > 6
    assert sum(map(len, groups[:pending])) <= 120 < sum(map(len, groups[: pending + 1]))
    assert ks._pending_families([range(2)] * 40, 2) == 6


def test_real_families_weighting_cap_and_parallel_repeatability(tmp_path, capsys):
    cds = tmp_path / "cds.fa.gz"
    with gzip.open(cds, "wt") as handle:
        for i in range(3):
            seq = dataset.simulated({"seed": 52}, i)[:450]
            handle.write(f">a|{i} description\n{seq}TAA\n")
            tail = seq[78:240] + seq[249:] if i == 1 else seq[78:]
            handle.write(f">b|{i}\n{seq[:60]}GCAGCCGCTGCGGCTGCA{tail}TAA\n")
            if not i:
                handle.write(f">c|{i}\n{seq}TAA\n")
    one, two = tmp_path / "one.tsv", tmp_path / "two.tsv"
    ks.run(cds, one, 1, 1, 3)
    ks.run(cds, two, 1, 2, 3)
    assert one.read_bytes() == two.read_bytes()
    rows = dataset.table(one)
    assert len(rows) == 5
    assert [r["Paralog1"] for r in rows] == ["a|0", "a|0", "b|0", "a|1", "a|2"]
    assert [float(r["Weight"]) for r in rows] == [0.5, 1, 0.5, 1, 1]
    assert rows[1]["status"] == "identical"
    # Removing the triple switches to the pair-only thread pool. Compare
    # both the gapped and ungapped estimates to the serial fit.
    ks.run(cds, two, 1, 2, 2)
    assert "Excluded 1 families" in capsys.readouterr().err
    pairs = dataset.table(two)
    assert [r["codons"] for r in pairs] == ["147", "150"]
    assert [r | {"Family": ""} for r in pairs] == [r | {"Family": ""} for r in rows[3:]]


def test_no_pairs_and_invalid_input_do_not_publish_partial_results(tmp_path, monkeypatch):
    cds, out = tmp_path / "seq.fa", tmp_path / "result.tsv"
    cds.write_text(">solo\nATGTTCGCTTAA\n")
    ks.run(cds, out, 1, 2, 1000)
    assert out.read_text().splitlines() == ["\t".join(("Family", *ks.FIELDS))]
    with pytest.raises(ValueError, match="different"):
        ks.run(cds, cds, 1, 1, 1)
    cds.write_text(">a\nATGTTCGCT\n>a\nATGTTTGCT\n")
    with pytest.raises(ValueError, match="Duplicate"):
        ks.run(cds, out, 1, 2, 1000)

    def fail(*args):
        yield [{"Paralog1": "a", "Paralog2": "b"}]
        raise RuntimeError("Alignment failed")

    out.write_text("previous result\n")
    cds.write_text(">a\nATGTTCGCT\n>b\nATGTTTGCT\n")
    monkeypatch.setattr(ks, "estimates", fail)
    with pytest.raises(RuntimeError, match="Alignment failed"):
        ks.run(cds, out, 1, 1, 1000)
    assert out.read_text() == "previous result\n"


def test_demo_checks_pair_identity_and_estimates(tmp_path):
    blocks.jcvi(tmp_path, {"seed": 52})
    root = tmp_path / "output"
    plot = root / "species_jcvi_dotplot/Demo_plant_jcvi_dotplot.zip"
    plot.parent.mkdir(parents=True)
    with ZipFile(plot, "w") as archive:
        prefix = "Demo_plant.jcvi_dotplot/Demo_plant."
        for suffix in ("pdf", "karyotype.pdf"):
            archive.writestr(prefix + suffix, b"%PDF")
        archive.writestr(prefix + "anchors", "".join(f"gene_0_{i}\tgene_1_{i}\n" for i in range(36)))
    path = root / "species_cds_wgd_ksd/Demo_plant_wgd_ksd.tsv"
    path.parent.mkdir()
    with path.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("Family", *ks.FIELDS))
        for i in range(36):
            writer.writerow(
                [i, f"Demo_plant_gene_0_{i}", f"Demo_plant_gene_1_{i}", 0.2, 0.1, 0.5, 1, 150, "ok", 2, 0.2, 1]
            )
    assert blocks.check_dotplot(tmp_path, None)["ks_pairs"] == 36
    text = path.read_text()
    path.write_text(text.replace("gene_1_0", "gene_1_2"))
    with pytest.raises(ValueError, match="Incorrect paralog"):
        blocks.check_dotplot(tmp_path, None)
    path.write_text(text.replace("0.2", "nan", 1))
    with pytest.raises(ValueError, match="Invalid paralog"):
        blocks.check_dotplot(tmp_path, None)
