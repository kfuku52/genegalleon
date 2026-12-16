import csv
import gzip
import subprocess
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"
SPECIES = "Osmunda_regalis"


def run_summary(tmp_path, busco_rows, *, file_prefix="", file_suffix=".fa.gz", with_filtered=False, mixed=False, compressed=False):
    inputs = {name: tmp_path / name for name in ("assembly", "metadata", "merge", "busco_isoform", "busco_cds")}
    for path in inputs.values():
        path.mkdir()
    source = inputs["busco_cds"] / f"{SPECIES}_busco.full.tsv"
    header = "# Busco id\tStatus\tSequence\tScore\tLength\n"
    source.write_text(("# The lineage dataset is: embryophyta_odb12\n" if mixed else "") + header + busco_rows)
    if mixed:
        (inputs["busco_cds"] / "Solanum_tarnii_busco.full.tsv").write_text(
            "# The lineage dataset is: solanales_odb12\n" + header + "88at2759\tComplete\tSolanum_tarnii_g1\t50\t100\n"
        )
    (inputs["merge"] / f"{SPECIES}_tpm.tsv").write_text(
        "target_id\tERR2040894\n" + f"{SPECIES}_g2\t7.5\n{SPECIES}_g1\t2.5\n"
    )
    if compressed:
        tpm = inputs["merge"] / f"{SPECIES}_tpm.tsv"
        tpm.with_suffix(".tsv.gz").write_bytes(gzip.compress(tpm.read_bytes()))
        tpm.unlink()
    assembly = inputs["assembly"] / f"{SPECIES}_assembly_stat.tsv"
    assembly.write_text(
        "file\tformat\ttype\tnum_seqs\tsum_len\tN50\n"
        f"{file_prefix}{SPECIES}_isoform{file_suffix}\tFASTA\tDNA\t3\t600\t224\n"
        f"{file_prefix}{SPECIES}_longestCDS{file_suffix}\tFASTA\tDNA\t3\t300\t126\n"
    )
    if with_filtered:
        with assembly.open("a") as handle:
            handle.write(f"{file_prefix}{SPECIES}_longestCDS_contamination_removal{file_suffix}\tFASTA\tDNA\t2\t250\t190\n")
    output = tmp_path / "summary"
    output.mkdir()
    # A previous expression table must not survive a new empty BUSCO result.
    (output / "expression.tsv").write_text("stale expression data\n")
    result = subprocess.run(
        [
            "Rscript", str(SUPPORT / "multispecies_transcriptome_summary.r"),
            f"--dir_assembly_stat={inputs['assembly']}",
            f"--dir_amalgkit_metadata={inputs['metadata']}",
            f"--dir_amalgkit_merge={inputs['merge']}",
            f"--dir_busco_isoform={inputs['busco_isoform']}",
            f"--dir_busco_longest_cds={inputs['busco_cds']}",
            f"--dir_myscript={SUPPORT}",
        ],
        cwd=output, text=True, capture_output=True, timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert source.read_text().endswith(busco_rows)
    with (output / "assembly_stat_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == (3 if with_filtered else 2)
    assert {row["N50"] for row in rows} == ({"224", "126", "190"} if with_filtered else {"224", "126"})
    assert (output / "assembly_stat_summary.pdf").stat().st_size > 0
    assert "Ending multispecies_transcriptome_summary.r" in result.stdout
    return output, result


@pytest.mark.parametrize("file_suffix", [".fa.gz", ".ffn", ".fasta"])
def test_assembly_type_ignores_role_words_in_parent_directories(tmp_path, file_suffix):
    output, _result = run_summary(tmp_path, "", file_prefix="/data/longestCDS.backup/", file_suffix=file_suffix)
    with (output / "assembly_stat_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["assembly_type"], row["N50"]) for row in rows] == [("isoform", "224"), ("longestCDS", "126")]


def test_filtered_longest_cds_remains_a_distinct_assembly_type(tmp_path):
    output, _result = run_summary(tmp_path, "", with_filtered=True)
    with (output / "assembly_stat_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["assembly_type"]: row["N50"] for row in rows} == {
        "isoform": "224", "longestCDS": "126", "longestCDS_contamination_removal": "190",
    }


@pytest.mark.parametrize("busco_rows", ["88at2759\tMissing\n844at2759\tMissing\n", ""])
def test_empty_busco_preserves_assembly_summary_without_fabricated_expression(tmp_path, busco_rows):
    output, result = run_summary(tmp_path, busco_rows)
    assert "no detected BUSCO genes" in result.stdout
    with (output / "busco_table.tsv").open() as handle:
        assert list(csv.DictReader(handle, delimiter="\t")) == []
    assert not (output / "expression.tsv").exists()
    assert not (output / "expression.imputed.tsv").exists()
    assert not list(output.glob("multisp_*.pdf"))


@pytest.mark.parametrize("second_status", ["Complete", "Fragmented"])
def test_detected_busco_keeps_expression_values_and_busco_order(tmp_path, second_status):
    output, result = run_summary(
        tmp_path,
        f"88at2759\tComplete\t{SPECIES}_g1\t50\t100\n"
        f"844at2759\t{second_status}\t{SPECIES}_g2\t40\t90\n",
        compressed=second_status == "Fragmented",
    )
    assert "no detected BUSCO genes" not in result.stdout
    with (output / "expression.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["busco_id"]: float(row["ERR2040894"]) for row in rows} == {
        "88at2759": 2.5, "844at2759": 7.5,
    }
    assert not list(output.glob("multisp_*.pdf"))


def test_mixed_lineages_keep_marker_sets_distinct(tmp_path):
    rows = f"88at2759\tComplete\t{SPECIES}_g1\t50\t100\n"
    output, result = run_summary(tmp_path, rows, mixed=True)
    assert result.stdout.count("Starting collect_common_BUSCO_gene.py") == 1
    assert "BUSCO lineages differ" in result.stdout
    with (output / "busco_table.tsv").open() as handle:
        markers = {row["busco_id"]: (row[SPECIES], row["Solanum_tarnii"])
                   for row in csv.DictReader(handle, delimiter="\t")}
    assert markers == {
        "embryophyta_odb12::88at2759": (f"{SPECIES}_g1", "-"),
        "solanales_odb12::88at2759": ("-", "Solanum_tarnii_g1"),
    }
    assert not (output / "expression.tsv").exists()
    assert not list(output.glob("multisp_*.pdf"))
