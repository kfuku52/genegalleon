#!/usr/bin/env python3

import argparse
import csv
import errno
import os
import re
import stat
import sys
from contextlib import suppress
from pathlib import Path
from shutil import SameFileError

DEFAULT_COLUMNS = [
    "started_utc",
    "exit_code",
    "provider",
    "input_generation_mode",
    "stage_format_status",
    "stage_validate_status",
    "stage_cds_fx2tab_status",
    "stage_species_busco_status",
    "stage_multispecies_summary_status",
    "stage_trait_status",
    "num_species_cds",
    "num_species_cds_fx2tab",
    "num_species_gff",
    "num_species_genome",
    "num_species_busco_full",
    "num_species_busco_short",
    "num_species_trait",
    "num_trait_columns",
    "cds_sequences_before",
    "cds_sequences_after",
    "cds_first_sequence_name",
]


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Summarize gg_input_generation run history from gg_input_generation_runs.tsv."
    )
    parser.add_argument(
        "--infile",
        default="workspace/output/input_generation/gg_input_generation_runs.tsv",
        help="Path to gg_input_generation run summary TSV.",
    )
    parser.add_argument(
        "--last-n",
        type=int,
        default=10,
        help="Number of recent runs to show. Use 0 to omit detail rows.",
    )
    parser.add_argument(
        "--outfile",
        default="-",
        help="Output path, distinct from the input file. Use '-' for stdout.",
    )
    return parser


def _checked_lines(handle):
    # Text streams decode ahead. Locate invalid bytes on the physical line
    # where they occur, even in a quoted field spanning multiple lines.
    for number, line in enumerate(handle, 1):
        if number == 1:
            # The utf-8-sig decoder can silently drop an incomplete BOM at EOF.
            line = line.removeprefix("\ufeff")
        if not line.isascii() and re.search(r"[\udc80-\udcff]", line):
            raise ValueError(f"{handle.name}: line {number}: invalid UTF-8")
        yield line


def read_rows(path):
    rows = []
    with open(path, "rt", encoding="utf-8", errors="surrogateescape", newline="") as handle:
        reader = csv.DictReader(_checked_lines(handle), delimiter="\t", strict=True)
        try:
            headers = set()
            for name in reader.fieldnames or ():
                if name in headers:
                    raise ValueError(f"{path}: line {reader.line_num}: duplicate TSV header {name!r}")
                headers.add(name)

            for row in reader:
                # DictReader stores extra cells under the None key.
                if None in row:
                    expected = len(headers)
                    actual = expected + len(row[None])
                    raise ValueError(
                        f"{path}: line {reader.line_num}: extra TSV fields (expected {expected}, got {actual})"
                    )
                # DictReader uses None for missing cells and "" for explicit empty cells.
                if None in row.values():
                    missing = next(key for key, value in row.items() if value is None)
                    raise ValueError(f"{path}: line {reader.line_num}: truncated TSV row, missing {missing!r}")
                rows.append(row)
        except csv.Error as exc:
            raise ValueError(f"{path}: line {reader.reader.line_num}: invalid TSV: {exc}") from exc
    return rows


def parse_exit_code(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return 999


def sorted_rows(rows):
    return sorted(rows, key=lambda x: x.get("started_utc", ""))


def format_summary(rows, last_n):
    if len(rows) == 0:
        return "No runs found.\n"

    ordered = sorted_rows(rows)
    latest = ordered[-1]
    successful = sum(1 for row in ordered if parse_exit_code(row.get("exit_code", "")) == 0)
    failed = len(ordered) - successful

    provider_counts = {}
    for row in ordered:
        provider = row.get("provider", "")
        provider_counts[provider] = provider_counts.get(provider, 0) + 1

    lines = []
    lines.append("GG Input Generation Run Summary")
    lines.append("total_runs\t{}".format(len(ordered)))
    lines.append("successful_runs\t{}".format(successful))
    lines.append("failed_runs\t{}".format(failed))
    lines.append("latest_started_utc\t{}".format(latest.get("started_utc", "")))
    lines.append("latest_exit_code\t{}".format(latest.get("exit_code", "")))
    lines.append("latest_provider\t{}".format(latest.get("provider", "")))
    lines.append(
        "latest_stage_status\tformat={};validate={};cds_fx2tab={};species_busco={};multispecies_summary={};trait={}".format(
            latest.get("stage_format_status", ""),
            latest.get("stage_validate_status", ""),
            latest.get("stage_cds_fx2tab_status", ""),
            latest.get("stage_species_busco_status", ""),
            latest.get("stage_multispecies_summary_status", ""),
            latest.get("stage_trait_status", ""),
        )
    )
    lines.append("")
    lines.append("Runs By Provider")
    for provider in sorted(provider_counts.keys()):
        lines.append("{}\t{}".format(provider, provider_counts[provider]))
    lines.append("")

    detail_count = max(0, int(last_n))
    lines.append("Recent Runs (n={})".format(detail_count))
    lines.append("\t".join(DEFAULT_COLUMNS))
    if detail_count:
        for row in ordered[-detail_count:]:
            values = [row.get(col, "") for col in DEFAULT_COLUMNS]
            lines.append("\t".join(values))
    lines.append("")
    return "\n".join(lines)


def _publish_report(text, outpath, mode):
    temporary = outpath.with_name(f".gg-summary-{os.urandom(8).hex()}.tmp")
    # Let the umask govern new reports. Stage replacements privately until
    # we can apply the old report's permissions independently of the umask.
    fd = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666 if mode is None else 0o600)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
            if mode is not None:
                os.fchmod(fd, mode)
        # Closing the text stream can still fail while flushing buffered data.
        os.replace(temporary, outpath)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def _write_output(text, outfile, infile):
    if outfile == "-":
        sys.stdout.write(text)
        sys.stdout.flush()
        return
    outpath = Path(outfile).expanduser().resolve()
    try:
        existing = outpath.stat()
    except FileNotFoundError:
        outpath.parent.mkdir(parents=True, exist_ok=True)
        mode = None
    else:
        if infile is not None and os.path.samestat(existing, infile.stat()):
            raise SameFileError(f"--outfile and --infile refer to the same file: {infile}")
        if not stat.S_ISREG(existing.st_mode):
            # Keep stream semantics for devices and FIFOs. Never rename over them.
            with open(outpath, "wt", encoding="utf-8") as handle:
                handle.write(text)
            return
        mode = existing.st_mode & 0o777
        # A writable parent alone would allow replacing a read-only report.
        if not mode & 0o222 or not os.access(outpath, os.W_OK):
            raise PermissionError(errno.EACCES, os.strerror(errno.EACCES), str(outpath))
    _publish_report(text, outpath, mode)


def write_output(text, outfile):
    _write_output(text, outfile, infile=None)


def main():
    parser = build_arg_parser()
    args = parser.parse_args()
    if args.last_n < 0:
        parser.error("--last-n must be non-negative")

    try:
        infile = Path(args.infile).expanduser().resolve()
        rows = read_rows(infile)
    except FileNotFoundError:
        parser.error(f"Input file not found: {args.infile}")
    except (OSError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))

    text = format_summary(rows, args.last_n)
    try:
        _write_output(text, args.outfile, infile)
    except SameFileError as exc:
        parser.error(str(exc))
    except (OSError, RuntimeError, ValueError) as exc:
        if args.outfile == "-":
            # Prevent a second failed flush at interpreter shutdown.
            with suppress(OSError):
                sys.stdout.close()
            parser.error(f"Cannot write to stdout: {exc}")
        parser.error(f"Cannot write to {args.outfile}: {exc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
