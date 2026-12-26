import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT_PATH = Path(__file__).resolve().parents[1] / "support" / "summarize_gg_input_generation_runs.py"
LEGACY_PATH = SCRIPT_PATH.with_name("summarize_inputprep_runs.py")


def run_script(*args, script=SCRIPT_PATH):
    return subprocess.run(
        [sys.executable, str(script), *args],
        capture_output=True,
        text=True,
        check=False,
    )


def assert_cli_error(completed, *messages):
    assert completed.returncode != 0
    assert completed.stdout == ""
    assert "Traceback" not in completed.stderr
    assert "error:" in completed.stderr
    for message in messages:
        assert message in completed.stderr


def write_summary_tsv(path):
    path.write_text(
        (
            "started_utc\tended_utc\tduration_sec\texit_code\tprovider\tinput_generation_mode\trun_format_inputs\trun_validate_inputs\trun_cds_fx2tab\trun_species_busco\trun_multispecies_summary\trun_generate_species_trait\tbusco_lineage\tbusco_lineage_resolved\tstrict\toverwrite\tdownload_only\tdry_run\tdownload_timeout\tinput_dir\tdownload_manifest\tdownload_dir\ttask_plan_output\tspecies_cds_dir\tspecies_cds_fx2tab_dir\tspecies_busco_full_dir\tspecies_busco_short_dir\tspecies_gff_dir\tspecies_genome_dir\tspecies_trait_output\tfile_multispecies_summary\tnum_species_cds\tnum_species_cds_fx2tab\tnum_species_gff\tnum_species_genome\tnum_species_busco_full\tnum_species_busco_short\tnum_species_trait\tnum_trait_columns\tcds_sequences_before\tcds_sequences_after\tcds_first_sequence_name\tstage_format_status\tstage_validate_status\tstage_cds_fx2tab_status\tstage_species_busco_status\tstage_multispecies_summary_status\tstage_trait_status\tconfig_file\n"
            "2026-02-19T10:00:00Z\t2026-02-19T10:10:00Z\t600\t0\tall\tsingle\t1\t1\t1\t1\t1\t0\tauto\teukaryota_odb12\t0\t0\t0\t0\t120\t/i1\t/m1\t/d1\t/t1\t/c1\t/cf1\t/bf1\t/bs1\t/g1\t/gn1\t/st1\t/ms1\t100\t100\t100\t100\t100\t100\t0\t0\t3000\t2900\tGenus_species_A\tok\tok\tok\tok\tok\tskipped\t/p1\n"
            "2026-02-19T12:00:00Z\t2026-02-19T12:01:00Z\t60\t1\tphycocosm\tsingle\t1\t1\t1\t1\t1\t1\tauto\teukaryota_odb12\t1\t0\t0\t0\t120\t/i2\t/m2\t/d2\t/t2\t/c2\t/cf2\t/bf2\t/bs2\t/g2\t/gn2\t/st2\t/ms2\t50\t49\t49\t40\t50\t50\t0\t0\t2000\t1800\tMicroglena_spYARC_gene1\tfailed\tskipped\tskipped\tskipped\tskipped\tfailed\t/p2\n"
            "2026-02-19T13:00:00Z\t2026-02-19T13:05:00Z\t300\t0\tensemblplants\tarray_finalize\t1\t1\t1\t1\t1\t1\tauto\teukaryota_odb12\t0\t1\t0\t0\t120\t/i3\t/m3\t/d3\t/t3\t/c3\t/cf3\t/bf3\t/bs3\t/g3\t/gn3\t/st3\t/ms3\t120\t120\t120\t120\t120\t120\t118\t4\t4000\t3950\tOstreococcus_lucimarinus_OSTLU_25062\tok\tok\tok\tok\tok\tok\t/p3\n"
        ),
        encoding="utf-8",
    )


def test_summarize_inputprep_runs_stdout(tmp_path):
    infile = tmp_path / "inputprep_runs.tsv"
    write_summary_tsv(infile)

    completed = run_script("--infile", str(infile), "--last-n", "2")
    assert completed.returncode == 0, completed.stderr
    text = completed.stdout
    assert "GG Input Generation Run Summary" in text
    assert "total_runs\t3" in text
    assert "successful_runs\t2" in text
    assert "failed_runs\t1" in text
    assert "latest_provider\tensemblplants" in text
    assert "latest_stage_status\tformat=ok;validate=ok;cds_fx2tab=ok;species_busco=ok;multispecies_summary=ok;trait=ok" in text
    assert "Runs By Provider" in text
    assert "all\t1" in text
    assert "phycocosm\t1" in text
    assert "ensemblplants\t1" in text
    assert "Recent Runs (n=2)" in text
    assert "2026-02-19T10:00:00Z" not in text
    assert "2026-02-19T12:00:00Z\t1\tphycocosm" in text
    assert "2026-02-19T13:00:00Z\t0\tensemblplants" in text


def test_summarize_inputprep_runs_outfile(tmp_path):
    infile = tmp_path / "inputprep_runs.tsv"
    write_summary_tsv(infile)
    outfile = tmp_path / "reports" / "summary.txt"

    completed = run_script("--infile", str(infile), "--outfile", str(outfile))
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout == ""
    assert outfile.exists()
    out = outfile.read_text(encoding="utf-8")
    assert "GG Input Generation Run Summary" in out
    legacy = run_script("--infile", str(infile), script=LEGACY_PATH)
    assert legacy.returncode == 0, legacy.stderr
    assert legacy.stdout == out


def test_summarize_inputprep_runs_missing_file_fails(tmp_path):
    missing = tmp_path / "no_file.tsv"
    completed = run_script("--infile", str(missing))
    assert_cli_error(completed, "Input file not found", missing.name)


@pytest.mark.parametrize("script", [SCRIPT_PATH, LEGACY_PATH], ids=["current", "legacy"])
@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
def test_rejects_output_alias_without_overwriting_history(tmp_path, script, alias):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    original = infile.read_bytes()
    outfile = tmp_path / "summary.txt"
    if alias == "symlink":
        outfile.symlink_to(infile.name)
    elif alias == "hardlink":
        os.link(infile, outfile)
    else:
        outfile = infile

    completed = run_script("--infile", infile, "--outfile", outfile, script=script)
    assert infile.read_bytes() == original
    assert outfile.samefile(infile)
    assert_cli_error(completed, "--infile", "--outfile", "same file")


def test_last_n_zero_keeps_aggregates_and_detail_header_only(tmp_path):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    completed = run_script("--infile", infile, "--last-n", "0")
    assert completed.returncode == 0, completed.stderr
    summary, details = completed.stdout.split("Recent Runs (n=0)\n")
    assert "total_runs\t3" in summary
    assert "latest_provider\tensemblplants" in summary
    assert "Runs By Provider\nall\t1\nensemblplants\t1\nphycocosm\t1\n" in summary
    assert details.startswith("started_utc\texit_code\tprovider\t")
    assert details.endswith("\tcds_first_sequence_name\n")
    assert len(details.splitlines()) == 1


def test_negative_last_n_leaves_output_untouched(tmp_path):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    outfile = tmp_path / "summary.txt"
    outfile.write_bytes(b"previous report")
    completed = run_script("--infile", infile, "--outfile", outfile, "--last-n", "-1")
    assert_cli_error(completed, "--last-n", "non-negative")
    assert outfile.read_bytes() == b"previous report"


@pytest.mark.parametrize("contents", [b"", b"started_utc\texit_code\n"])
def test_empty_history(tmp_path, contents):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(contents)
    completed = run_script("--infile", infile)
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout == "No runs found.\n"


def test_older_header_keeps_empty_fields_and_sorts_runs(tmp_path):
    infile = tmp_path / "runs.tsv"
    infile.write_text(
        "started_utc\texit_code\tprovider\n2026-02-02\t0\tcafé\n2026-02-01\tunknown\t\n", encoding="utf-8"
    )
    completed = run_script("--infile", infile)
    assert completed.returncode == 0, completed.stderr
    assert "successful_runs\t1\nfailed_runs\t1\n" in completed.stdout
    assert "latest_started_utc\t2026-02-02\n" in completed.stdout
    header, first, second = completed.stdout.splitlines()[-3:]
    padding = "\t" * (len(header.split("\t")) - 3)
    assert first == "2026-02-01\tunknown\t" + padding
    assert second == "2026-02-02\t0\tcafé" + padding


@pytest.mark.parametrize(
    ("bad_row", "reason"),
    [
        (b"2026-02-02\t1", "truncated"),
        (b"2026-02-02\t1\tall", "truncated"),
        (b'2026-02-02\t1\tall\t"unfinished', "unexpected end"),
        (b"2026-02-02\t1\tall\t\xff", "UTF-8"),
    ],
)
def test_bad_history_reports_line_and_preserves_output(tmp_path, bad_row, reason):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(b"started_utc\texit_code\tprovider\tnotes\n2026-02-01\t0\tall\tok\n\n" + bad_row)
    outfile = tmp_path / "summary.txt"
    outfile.write_bytes(b"previous report")
    completed = run_script("--infile", infile, "--outfile", outfile, "--last-n", "0")
    assert_cli_error(completed, str(infile), "line 4", reason)
    assert outfile.read_bytes() == b"previous report"


def test_directory_input_and_output_are_cli_errors(tmp_path):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    assert_cli_error(run_script("--infile", tmp_path), str(tmp_path))
    assert_cli_error(run_script("--infile", infile, "--outfile", tmp_path), str(tmp_path))


def test_unwritable_stdout_is_a_cli_error(tmp_path):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    with infile.open("rb") as read_only:
        completed = subprocess.run(
            [sys.executable, SCRIPT_PATH, "--infile", infile],
            stdout=read_only,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
    assert completed.returncode != 0
    assert "Cannot write to stdout" in completed.stderr
    assert "Traceback" not in completed.stderr
    assert "Exception ignored" not in completed.stderr
