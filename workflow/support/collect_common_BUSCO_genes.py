#!/usr/bin/env python3
# coding: utf-8

import argparse
import csv
import os
import re
import warnings
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
from busco_table_utils import SOURCE_COORDINATE_PATTERN, normalize_species_label

BUSCO_TABLE_COLUMNS = ["busco_id", "sequence", "orthodb_url", "description"]
LINEAGE_PATTERN = re.compile(r"lineage dataset is:[ \t]*(\S+)", re.IGNORECASE)


def read_busco_lineage(path):
    names = set()
    with open(path, encoding="utf-8") as rows:
        for row in rows:
            if not row.strip():
                continue
            if not row.startswith("#"):
                break
            match = LINEAGE_PATTERN.search(row)
            if match:
                names.add(match[1])
    if len(names) > 1:
        raise ValueError(f"Conflicting BUSCO lineage datasets in {path}: {', '.join(sorted(names))}")
    return next(iter(names), "")


def empty_busco_table():
    return pd.DataFrame({col: pd.Series(dtype="string") for col in BUSCO_TABLE_COLUMNS})


def read_busco_table(path_to_table):
    rows = []
    with open(path_to_table, encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for fields in reader:
            if (len(fields) == 0) or (not any(fields)):
                continue
            if fields[0].startswith("#"):
                continue
            description = "\t".join(fields[6:]).strip() if len(fields) > 6 else "-"
            rows.append(
                {
                    "busco_id": fields[0],
                    "sequence": fields[2] if (len(fields) > 2 and fields[2]) else "-",
                    "orthodb_url": fields[5] if (len(fields) > 5 and fields[5]) else "-",
                    "description": description if description else "-",
                }
            )
    if len(rows) == 0:
        return empty_busco_table()
    table = pd.DataFrame(rows, columns=BUSCO_TABLE_COLUMNS, dtype="string")
    table.loc[:, "sequence"] = table.loc[:, "sequence"].str.replace(SOURCE_COORDINATE_PATTERN, "", regex=True)
    for col in ["sequence", "orthodb_url", "description"]:
        table[col] = table[col].fillna("-").astype("string")
    return table


def process_species_table(path_to_table, species_infile):
    tmp_table = read_busco_table(path_to_table)

    first_rows = tmp_table.drop_duplicates(subset=["busco_id"], keep="first", ignore_index=True)
    repeated = tmp_table["busco_id"].duplicated(keep=False)
    if repeated.any():
        copies = defaultdict(list)
        for busco_id, sequence in tmp_table.loc[repeated, ["busco_id", "sequence"]].itertuples(index=False, name=None):
            copies[busco_id].append(sequence)
        repeated_sequences = {busco_id: ",".join(sequences) for busco_id, sequences in copies.items()}
        replace_rows = first_rows["busco_id"].isin(repeated_sequences)
        first_rows.loc[replace_rows, "sequence"] = first_rows.loc[replace_rows, "busco_id"].map(repeated_sequences)

    tmp_metadata = first_rows.loc[:, ["busco_id", "orthodb_url", "description"]]
    tmp_sequence = first_rows.loc[:, ["busco_id", "sequence"]].rename(columns={"sequence": species_infile})
    return species_infile, tmp_sequence, tmp_metadata


def first_non_missing(series):
    non_missing = series.dropna()
    if len(non_missing) == 0:
        return "-"
    return non_missing.iloc[0]


def build_arg_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("--busco_outdir", metavar="PATH", default="", type=str, help="Path used by --busco_outdir.")
    parser.add_argument(
        "--outfile", metavar="PATH", default="busco_summary.tsv", type=str, help="Path used by --outfile."
    )
    parser.add_argument("--ncpu", metavar="INT", default=1, type=int, help="Number of worker threads.")
    parser.add_argument(
        "--lineage-map", metavar="PATH",
        help="Write species and BUSCO lineages to PATH and qualify marker IDs when lineages differ.",
    )
    return parser


def main():
    parser = build_arg_parser()
    args = parser.parse_args()
    args.ncpu = max(1, int(args.ncpu))
    print("Starting collect_common_BUSCO_gene.py")

    species_infiles = []
    if os.path.isdir(args.busco_outdir):
        species_infiles = sorted(
            f
            for f in os.listdir(path=args.busco_outdir)
            if (not f.startswith(".")) and f.endswith(".tsv") and os.path.isfile(os.path.join(args.busco_outdir, f))
        )
    else:
        warnings.warn(f"BUSCO output directory does not exist. Skipping: {args.busco_outdir}")

    sequence_tables = {}
    metadata_tables = {}

    tasks = []
    seen_species_labels = set()
    for species_infile in species_infiles:
        path_to_table = os.path.join(args.busco_outdir, species_infile)
        if not os.path.exists(path_to_table):
            warnings.warn(f"full_table.tsv does not exist. Skipping: {species_infile}")
            continue
        species_label = normalize_species_label(species_infile)
        if species_label in seen_species_labels:
            raise ValueError(f"Ambiguous BUSCO full tables for species: {species_label}")
        seen_species_labels.add(species_label)
        tasks.append((species_infile, species_label, path_to_table))

    lineages = {}
    if args.lineage_map is not None:
        lineages = {species: read_busco_lineage(path) for _, species, path in tasks}
        with open(args.lineage_map, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("species", "lineage"))
            writer.writerows(lineages.items())

    if len(tasks) == 0:
        pd.DataFrame(columns=["busco_id", "orthodb_url", "description"]).to_csv(args.outfile, sep="\t", index=None)
        print("Ending collect_common_BUSCO_gene.py")
        raise SystemExit(0)

    if args.ncpu == 1:
        for species_infile, species_label, path_to_table in tasks:
            print(f"Working on {species_infile}", flush=True)
            species, tmp_sequence, tmp_metadata = process_species_table(path_to_table, species_label)
            sequence_tables[species] = tmp_sequence
            metadata_tables[species] = tmp_metadata
    else:
        max_workers = min(args.ncpu, len(tasks))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {
                executor.submit(process_species_table, path_to_table, species_label): species_infile
                for species_infile, species_label, path_to_table in tasks
            }
            for future in as_completed(futures):
                species_infile = futures[future]
                print(f"Working on {species_infile}", flush=True)
                species, tmp_sequence, tmp_metadata = future.result()
                sequence_tables[species] = tmp_sequence
                metadata_tables[species] = tmp_metadata

    if len(sequence_tables) == 0:
        pd.DataFrame(columns=["busco_id", "orthodb_url", "description"]).to_csv(args.outfile, sep="\t", index=None)
        print("Ending collect_common_BUSCO_gene.py")
        raise SystemExit(0)

    ordered_species = [
        species_label for _species_infile, species_label, _path_to_table in tasks if species_label in sequence_tables
    ]
    if len(set(lineages.values())) > 1:
        for species in ordered_species:
            # A legacy table without a lineage header has no verified shared marker set.
            namespace = lineages[species] or f"unrecorded/{species}"
            for table in (sequence_tables[species], metadata_tables[species]):
                table["busco_id"] = namespace + "::" + table["busco_id"]

    merged_sequence = pd.concat(
        [sequence_tables[species].set_index("busco_id") for species in ordered_species],
        axis=1,
        sort=False,
    ).reset_index()

    metadata_frames = [metadata_tables[species] for species in ordered_species if species in metadata_tables]
    if len(metadata_frames) > 0:
        merged_metadata = pd.concat(metadata_frames, ignore_index=True)
        merged_metadata.loc[:, ["orthodb_url", "description"]] = merged_metadata.loc[
            :, ["orthodb_url", "description"]
        ].replace("-", pd.NA)
        merged_metadata = merged_metadata.groupby("busco_id", as_index=False, sort=False).first().fillna("-")
    else:
        merged_metadata = pd.DataFrame(columns=["busco_id", "orthodb_url", "description"])

    merged_table = merged_metadata.merge(merged_sequence, on="busco_id", how="outer")
    species_columns = [c for c in ordered_species if c in merged_table.columns]

    for species_col in ordered_species:
        if species_col not in merged_table.columns:
            merged_table[species_col] = "-"
    if len(species_columns) > 0:
        merged_table.loc[:, ordered_species] = merged_table.loc[:, ordered_species].fillna("-").astype("string")
        keep_rows = (merged_table.loc[:, ordered_species] != "-").any(axis=1)
        dropped_rows = int((~keep_rows).sum())
        if dropped_rows > 0:
            print(f"Dropping {dropped_rows} BUSCO rows with no genes in any species.", flush=True)
        merged_table = merged_table.loc[keep_rows, :]

    for col in ["orthodb_url", "description"]:
        if col not in merged_table.columns:
            merged_table[col] = "-"
    merged_table.loc[:, ["orthodb_url", "description"]] = (
        merged_table.loc[:, ["orthodb_url", "description"]].fillna("-").astype("string")
    )

    column_order = ["busco_id", "orthodb_url", "description"] + ordered_species
    merged_table = merged_table.loc[:, column_order]
    merged_table = merged_table.sort_values("busco_id", kind="mergesort").reset_index(drop=True)

    merged_table.to_csv(args.outfile, sep="\t", index=None)
    print("Ending collect_common_BUSCO_gene.py")


if __name__ == "__main__":
    main()
