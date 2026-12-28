#!/usr/bin/env python3

import argparse
import json
import re
import tempfile
from contextlib import nullcontext
from pathlib import Path

import pandas

HEADER = [
    "species",
    "sum_file",
    "selected_clade",
    "conserved_hogs",
    "single_count",
    "duplicated_count",
    "duplicated_unexpected_count",
    "duplicated_expected_count",
    "missing_count",
    "single_pct",
    "duplicated_pct",
    "duplicated_unexpected_pct",
    "duplicated_expected_pct",
    "missing_pct",
    "protein_count",
    "consistent_count",
    "consistent_partial_count",
    "consistent_fragment_count",
    "inconsistent_count",
    "inconsistent_partial_count",
    "inconsistent_fragment_count",
    "contamination_count",
    "contamination_partial_count",
    "contamination_fragment_count",
    "unknown_count",
    "consistent_pct",
    "consistent_partial_pct",
    "consistent_fragment_pct",
    "inconsistent_pct",
    "inconsistent_partial_pct",
    "inconsistent_fragment_pct",
    "contamination_pct",
    "contamination_partial_pct",
    "contamination_fragment_pct",
    "unknown_pct",
    "top_detected_clade",
    "top_detected_taxid",
    "top_detected_proteins",
    "top_detected_pct",
    "detected_clade_count",
]

COMPLETENESS_COUNTS_RE = re.compile(
    r"^S:(?P<single>\d+),D:(?P<duplicated>\d+)\[U:(?P<duplicated_unexpected>\d+),E:(?P<duplicated_expected>\d+)\],M:(?P<missing>\d+)$"
)
COMPLETENESS_PCTS_RE = re.compile(
    r"^S:(?P<single>[0-9.]+)%,D:(?P<duplicated>[0-9.]+)%\[U:(?P<duplicated_unexpected>[0-9.]+)%,E:(?P<duplicated_expected>[0-9.]+)%\],M:(?P<missing>[0-9.]+)%$"
)
PROTEOME_COUNTS_RE = re.compile(
    r"^A:(?P<consistent>\d+)\[P:(?P<consistent_partial>\d+),F:(?P<consistent_fragment>\d+)\],"
    r"I:(?P<inconsistent>\d+)\[P:(?P<inconsistent_partial>\d+),F:(?P<inconsistent_fragment>\d+)\],"
    r"C:(?P<contamination>\d+)\[P:(?P<contamination_partial>\d+),F:(?P<contamination_fragment>\d+)\],"
    r"U:(?P<unknown>\d+)$"
)
PROTEOME_PCTS_RE = re.compile(
    r"^A:(?P<consistent>[0-9.]+)%\[P:(?P<consistent_partial>[0-9.]+)%,F:(?P<consistent_fragment>[0-9.]+)%\],"
    r"I:(?P<inconsistent>[0-9.]+)%\[P:(?P<inconsistent_partial>[0-9.]+)%,F:(?P<inconsistent_fragment>[0-9.]+)%\],"
    r"C:(?P<contamination>[0-9.]+)%\[P:(?P<contamination_partial>[0-9.]+)%,F:(?P<contamination_fragment>[0-9.]+)%\],"
    r"U:(?P<unknown>[0-9.]+)%$"
)


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Summarize per-species OMArk .sum outputs into one TSV table."
    )
    parser.add_argument(
        "--omark_outdir",
        metavar="PATH",
        required=True,
        help="Directory containing per-species OMArk output folders.",
    )
    parser.add_argument(
        "--outfile",
        metavar="PATH",
        default="omark_summary.tsv",
        help="Output TSV path.",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--selection", type=Path, help="Current genome-evolution OMArk selection")
    mode.add_argument("--check-legacy", nargs="+", metavar="SPECIES",
                      help="Check a local genome cohort for a shared reference without writing a table")
    return parser


def _default_row(sum_path: Path) -> dict:
    species = sum_path.parent.name if sum_path.parent.name else sum_path.stem
    return {
        "species": species,
        "sum_file": str(sum_path),
        "selected_clade": "-",
        "conserved_hogs": pandas.NA,
        "single_count": pandas.NA,
        "duplicated_count": pandas.NA,
        "duplicated_unexpected_count": pandas.NA,
        "duplicated_expected_count": pandas.NA,
        "missing_count": pandas.NA,
        "single_pct": pandas.NA,
        "duplicated_pct": pandas.NA,
        "duplicated_unexpected_pct": pandas.NA,
        "duplicated_expected_pct": pandas.NA,
        "missing_pct": pandas.NA,
        "protein_count": pandas.NA,
        "consistent_count": pandas.NA,
        "consistent_partial_count": pandas.NA,
        "consistent_fragment_count": pandas.NA,
        "inconsistent_count": pandas.NA,
        "inconsistent_partial_count": pandas.NA,
        "inconsistent_fragment_count": pandas.NA,
        "contamination_count": pandas.NA,
        "contamination_partial_count": pandas.NA,
        "contamination_fragment_count": pandas.NA,
        "unknown_count": pandas.NA,
        "consistent_pct": pandas.NA,
        "consistent_partial_pct": pandas.NA,
        "consistent_fragment_pct": pandas.NA,
        "inconsistent_pct": pandas.NA,
        "inconsistent_partial_pct": pandas.NA,
        "inconsistent_fragment_pct": pandas.NA,
        "contamination_pct": pandas.NA,
        "contamination_partial_pct": pandas.NA,
        "contamination_fragment_pct": pandas.NA,
        "unknown_pct": pandas.NA,
        "top_detected_clade": "-",
        "top_detected_taxid": pandas.NA,
        "top_detected_proteins": pandas.NA,
        "top_detected_pct": pandas.NA,
        "detected_clade_count": 0,
    }

def parse_sum_file(sum_path: Path) -> dict:
    row = _default_row(sum_path)
    lines = [line.rstrip("\n") for line in sum_path.read_text(encoding="utf-8").splitlines()]
    detected_rows = []
    in_detected_table = False

    for line in lines:
        if line.startswith("#The selected clade was "):
            row["selected_clade"] = line.replace("#The selected clade was ", "", 1).strip() or "-"
            continue
        if line.startswith("#Number of conserved HOGs is: "):
            row["conserved_hogs"] = int(line.rsplit(": ", 1)[1])
            continue
        if line.startswith("#On the whole proteome, there are "):
            match = re.search(r"(\d+)", line)
            if match:
                row["protein_count"] = int(match.group(1))
            continue
        if line.startswith("#Clade\tNCBI taxid\tNumber of associated proteins\tPercentage of proteome's total"):
            in_detected_table = True
            continue

        if in_detected_table:
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) >= 4:
                detected_rows.append(
                    {
                        "clade": fields[0],
                        "taxid": int(fields[1]) if fields[1].isdigit() else pandas.NA,
                        "proteins": int(fields[2]) if fields[2].isdigit() else pandas.NA,
                        "pct": float(fields[3].rstrip("%")) if fields[3].rstrip("%") else pandas.NA,
                    }
                )
            continue

        match = COMPLETENESS_COUNTS_RE.fullmatch(line)
        if match:
            for key, value in match.groupdict().items():
                row[f"{key}_count"] = int(value)
            continue

        match = COMPLETENESS_PCTS_RE.fullmatch(line)
        if match:
            for key, value in match.groupdict().items():
                row[f"{key}_pct"] = float(value)
            continue

        match = PROTEOME_COUNTS_RE.fullmatch(line)
        if match:
            for key, value in match.groupdict().items():
                row[f"{key}_count"] = int(value)
            continue

        match = PROTEOME_PCTS_RE.fullmatch(line)
        if match:
            for key, value in match.groupdict().items():
                row[f"{key}_pct"] = float(value)
            continue

    if detected_rows:
        detected_rows.sort(
            key=lambda entry: (
                entry["proteins"] if entry["proteins"] is not pandas.NA else -1,
                entry["clade"],
            ),
            reverse=True,
        )
        top = detected_rows[0]
        row["top_detected_clade"] = top["clade"]
        row["top_detected_taxid"] = top["taxid"]
        row["top_detected_proteins"] = top["proteins"]
        row["top_detected_pct"] = top["pct"]
        row["detected_clade_count"] = len(detected_rows)

    return row


def read_profile(path, clade=None, hogs=None):
    """Require complete native counts for a workflow-managed result."""
    row = parse_sum_file(path)
    selected = row["selected_clade"]
    conserved = row["conserved_hogs"]
    required = ["conserved_hogs", "protein_count", "single_count", "duplicated_count", "missing_count"]
    required.extend(f"{key}_count" for key in PROTEOME_COUNTS_RE.groupindex)
    if (selected == "-" or any(pandas.isna(row[key]) for key in required)
            or conserved <= 0 or row["protein_count"] <= 0
            or row["single_count"] + row["duplicated_count"] + row["missing_count"] != conserved):
        raise ValueError(f"Incomplete or invalid OMArk summary: {path}")
    if clade is not None and selected != clade:
        raise ValueError(f"Expected OMArk clade {clade}, got {selected} in {path}")
    if hogs is not None and conserved != hogs:
        raise ValueError(f"Expected {hogs} conserved HOGs for {selected}, got {conserved} in {path}")
    return row


def find_sum_files(omark_outdir: Path):
    if not omark_outdir.exists():
        return []
    paths = set(omark_outdir.rglob("*.sum"))
    # Shared per-species result directories can be symlinks.
    paths.update(omark_outdir.glob("*/*.sum"))
    return sorted(
        path
        for path in paths
        if path.is_file() and not any(part.startswith(".") for part in path.relative_to(omark_outdir).parts)
    )


def main():
    parser = build_arg_parser()
    args = parser.parse_args()

    omark_outdir = Path(args.omark_outdir).expanduser().resolve()
    if args.check_legacy:
        references = set()
        for name in args.check_legacy:
            row = parse_sum_file(omark_outdir / name / (name + ".sum"))
            references.add((row["selected_clade"], row["conserved_hogs"]))
        if len(references) != 1 or any(
            clade == "-" or pandas.isna(hogs) or hogs <= 0 for clade, hogs in references
        ):
            parser.error("Legacy OMArk results lack a shared clade and conserved HOG count. "
                         "Move the local omark and omamer_search directories aside and rerun run_species_omark=1.")
        return
    outfile = Path(args.outfile).expanduser().resolve()
    from fasta_sequence_store import exclusive_lock
    with exclusive_lock(args.selection.parent / ".omark.lock") if args.selection else nullcontext():
        if args.selection:
            from input_generation_array_state import safe_component
            from species_omark import result_directory

            state = json.loads(args.selection.read_text())
            directory = args.selection.parent / state["cache"]
            clade, hogs = state.get("reference", (None, None))
            if "profiles" in state and set(state["profiles"]) != set(state["queries"]):
                raise ValueError("Incomplete OMArk profile selection")
            rows = []
            for name, key in state["queries"].items():
                result = result_directory(directory, name, state["contract"], key)
                profile = state.get("profiles", {}).get(name, "omark")
                if not safe_component(profile):
                    raise ValueError(f"Invalid OMArk profile for {name}")
                summary = result / profile / (name + ".sum")
                published = omark_outdir / name / summary.name
                if "profiles" in state and not published.samefile(summary):
                    raise ValueError(f"Published OMArk summary differs from selection for {name}")
                row = read_profile(summary, clade, hogs)
                clade, hogs = row["selected_clade"], row["conserved_hogs"]
                row.update(species=name, sum_file=str(published))
                rows.append(row)
        else:
            rows = [parse_sum_file(sum_path) for sum_path in find_sum_files(omark_outdir)]
        df = pandas.DataFrame(rows, columns=HEADER)
        df = df.sort_values(["species", "sum_file"], kind="mergesort").reset_index(drop=True)
        outfile.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=outfile.parent) as tmp:
            temporary = Path(tmp) / "summary.tsv"
            df.to_csv(temporary, sep="\t", index=False)
            temporary.replace(outfile)


if __name__ == "__main__":
    main()
