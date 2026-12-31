"""Emit a draft for an explicitly reviewed, one-library-per-run accession table."""

import argparse
import csv
import json
import re


def known(value):
    return value.strip().lower() not in {"", ".", "-", "na", "n/a", "unknown", "missing", "none", "not provided",
                                         "not applicable", "not collected", "unspecified", "unidentified", "unclassified"}


def convert(stream):
    reader = csv.DictReader(stream, delimiter="\t")
    columns = {"run", "scientific_name", "taxid", "library_strategy", "library_layout",
               "platform", "tissue", "exclusion", "selected"}
    if set(reader.fieldnames or []) != columns or len(reader.fieldnames) != len(columns):
        raise ValueError("Expected reviewed columns: " + ", ".join(sorted(columns)))
    libraries, ids = [], set()
    for row in reader:
        if None in row or None in row.values() or row["selected"] not in ("0", "1"):
            raise ValueError(f"Invalid selection at line {reader.line_num}")
        run = row["run"].strip().upper()
        if run in ids:
            raise ValueError(f"Duplicate accession at line {reader.line_num}: {run}")
        ids.add(run)
        if row["selected"] == "0":
            continue
        name = row["scientific_name"]
        layout = {"single": "SE", "paired": "PE"}.get(row["library_layout"].lower())
        if (row["exclusion"] != "no" or not layout or row["library_strategy"].lower() != "rna-seq"
                or row["platform"].upper() != "ILLUMINA" or not re.fullmatch("[EDS]RR[0-9]+", run)
                or not re.fullmatch("[1-9][0-9]*", row["taxid"])
                or not known(row["tissue"]) or row["run"] != run
                or not re.fullmatch(r"[A-Za-z][A-Za-z-]* [A-Za-z][A-Za-z-]*( [A-Za-z0-9-]+)*", name)
                or any(not known(part) or part.lower() in {"sp", "spp", "cf", "aff"} for part in name.split())):
            raise ValueError(f"Invalid or excluded short-read selection at line {reader.line_num}")
        if not libraries:
            species, taxid = row["scientific_name"], int(row["taxid"])
        if (row["scientific_name"], int(row["taxid"])) != (species, taxid):
            raise ValueError("A plan requires one species and taxid")
        libraries.append(dict(sample=run, library=run, tissue=row["tissue"], library_type="bulk-rna",
                              taxid=taxid, layout=layout, orientation="unstranded", trim="auto", input_bases=0,
                              runs=[dict(id=run, taxid=taxid, source="accession")]))
    if not libraries:
        raise ValueError("No selected runs")
    return dict(schema=1, species=species, taxid=taxid, libraries=libraries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table")
    parser.add_argument("--one-library-per-run", action="store_true", required=True)
    args = parser.parse_args()
    with open(args.table, newline="") as stream:
        print(json.dumps(convert(stream), indent=2))
