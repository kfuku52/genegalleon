import errno
import os
import stat
import subprocess
import sys
from codecs import BOM_UTF8
from pathlib import Path

import pytest

from workflow.support import summarize_gg_input_generation_runs as summary

SCRIPT_PATH = Path(__file__).resolve().parents[1] / "support" / "summarize_gg_input_generation_runs.py"
LEGACY_PATH = SCRIPT_PATH.with_name("summarize_inputprep_runs.py")


def run_script(*args, script=SCRIPT_PATH, umask=-1):
    return subprocess.run(
        [sys.executable, str(script), *args],
        capture_output=True,
        text=True,
        check=False,
        timeout=10,
        umask=umask,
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


@pytest.mark.parametrize("existing", [False, True], ids=["new", "existing"])
@pytest.mark.parametrize("symlink", [False, True], ids=["direct", "symlink"])
def test_partial_write_preserves_report_and_allows_retry(tmp_path, existing, symlink):
    infile = tmp_path / "runs.tsv"
    write_summary_tsv(infile)
    target = tmp_path / "reports" / "summary.txt"
    target.parent.mkdir()
    if existing:
        target.write_bytes(b"previous report")
        target.chmod(0o640)
    outfile = target
    if symlink:
        outfile = tmp_path / "latest"
        outfile.symlink_to(target.relative_to(tmp_path))
    before = set(tmp_path.rglob("*"))
    args = ["--infile", infile, "--outfile", outfile]

    # Limit only the child. This report exceeds 64 bytes but fits in the text buffer.
    limited = """
import resource, runpy, signal, sys
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (64, 64))
sys.argv.pop(0)
runpy.run_path(sys.argv[0], run_name="__main__")
"""
    failed = subprocess.run(
        [sys.executable, "-B", "-c", limited, SCRIPT_PATH, *args], capture_output=True, text=True, timeout=10
    )
    assert failed.returncode == 2
    assert_cli_error(failed, f"Cannot write to {outfile}", os.strerror(errno.EFBIG))
    assert set(tmp_path.rglob("*")) == before
    if existing:
        assert target.read_bytes() == b"previous report"
        assert stat.S_IMODE(target.stat().st_mode) == 0o640

    # A restrictive umask must not strip the previous report's group read bit.
    retry = run_script(*args, umask=0o077 if existing else 0o007)
    assert retry.returncode == 0, retry.stderr
    assert retry.stdout == ""
    assert outfile.is_symlink() == symlink
    assert target.read_text(encoding="utf-8") == summary.format_summary(summary.read_rows(infile), 10)
    assert stat.S_IMODE(target.stat().st_mode) == (0o640 if existing else 0o660)
    assert set(tmp_path.rglob("*")) == before | {target}


def test_failed_replacement_cleans_up_complete_temporary_report(tmp_path, monkeypatch):
    target = tmp_path / "summary.txt"
    target.write_bytes(b"previous report")

    def fail_replace(source, destination):
        assert Path(source).parent == target.parent
        assert Path(destination) == target
        assert Path(source).read_bytes() == b"complete report"
        assert target.read_bytes() == b"previous report"
        raise PermissionError("replacement denied")

    with monkeypatch.context() as patch:
        patch.setattr(os, "replace", fail_replace)
        with pytest.raises(PermissionError, match="replacement denied"):
            summary.write_output("complete report", target)
    assert target.read_bytes() == b"previous report"
    assert set(tmp_path.iterdir()) == {target}
    other_link = tmp_path / "previous.txt"
    os.link(target, other_link)
    summary.write_output("retry", target)
    assert target.read_bytes() == b"retry"
    assert other_link.read_bytes() == b"previous report"
    assert set(tmp_path.iterdir()) == {target, other_link}


def test_read_only_report_is_not_replaced(tmp_path):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(b"")
    target = tmp_path / "summary.txt"
    target.write_bytes(b"previous report")
    target.chmod(0o444)
    completed = run_script("--infile", infile, "--outfile", target)
    assert_cli_error(completed, f"Cannot write to {target}")
    assert target.read_bytes() == b"previous report"
    assert set(tmp_path.iterdir()) == {infile, target}


def test_fifo_output_remains_a_stream(tmp_path):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(b"")
    fifo = tmp_path / "stream"
    os.mkfifo(fifo)
    with os.fdopen(os.open(fifo, os.O_RDONLY | os.O_NONBLOCK), "rb") as reader:
        completed = run_script("--infile", infile, "--outfile", fifo)
        assert completed.returncode == 0, completed.stderr
        assert fifo.is_fifo()
        assert reader.read() == b"No runs found.\n"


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

    infile.write_bytes(BOM_UTF8 + infile.read_bytes())
    with_bom = run_script("--infile", infile)
    assert with_bom.returncode == 0, with_bom.stderr
    assert with_bom.stdout == completed.stdout


def test_quoted_tab_stays_in_one_field(tmp_path):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(b'notes\texit_code\n"one\ttwo"\t1\n')
    assert summary.read_rows(infile) == [{"notes": "one\ttwo", "exit_code": "1"}]


@pytest.mark.parametrize(
    ("contents", "duplicate"),
    [
        (b"started_utc\texit_code\texit_code\n2026-02-01\t1\t0\n", "exit_code"),
        (b"notes\tprovider\tnotes\n", "notes"),
        (BOM_UTF8 + b'"started_utc"\tstarted_utc\n', "started_utc"),
    ],
)
def test_duplicate_header_rejected_before_output(tmp_path, contents, duplicate):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(contents)
    completed = run_script("--infile", infile)
    assert_cli_error(completed, str(infile), "line 1", "duplicate", duplicate)


@pytest.mark.parametrize("prefix", [BOM_UTF8[:1], BOM_UTF8[:2]])
def test_incomplete_bom_is_invalid_utf8(tmp_path, prefix):
    infile = tmp_path / "runs.tsv"
    infile.write_bytes(prefix)
    assert_cli_error(run_script("--infile", infile), str(infile), "line 1", "invalid UTF-8")


@pytest.mark.parametrize(
    ("bad_row", "reason"),
    [
        (b"2026-02-02\t1", "truncated"),
        (b"2026-02-02\t1\tall", "truncated"),
        (b"2026-02-02\t0\tall\tok\t1", "extra"),
        (b"2026-02-02\t0\tall\tok\t", "extra"),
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
