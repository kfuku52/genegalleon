#!/usr/bin/env python3
"""Annotate fixed copy-number modules using reviewed UniProt hits and direct GO terms."""

import argparse
import csv
import gzip
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import output_transaction
from orthogroup_copy_number_trait_selection import read_table
from scipy.stats import false_discovery_control, hypergeom

ASPECTS = {"BP": "biological process", "MF": "molecular function", "CC": "cellular component"}
GO = {key: f"Gene Ontology ({name})" for key, name in ASPECTS.items()}


def load_membership(path):
    m = read_table(path)
    if not {"Orthogroup", "variable", "channel", "module"} <= set(m):
        raise ValueError("Expected module membership, including the unassigned background.")
    if (
        m.empty
        or m.duplicated(["Orthogroup", "channel"]).any()
        or not m.channel.isin(["dosage", "presence"]).all()
        or not m.variable.isin(["True", "False"]).all()
        or m.Orthogroup.str.strip().eq("").any()
    ):
        raise ValueError("Invalid or duplicate membership rows.")
    m["variable"] = m.variable.eq("True")
    assigned = m[m.module != ""]
    if not assigned.variable.all() or assigned.groupby("module").channel.nunique().gt(1).any():
        raise ValueError("Each module must contain only variable groups within one channel.")
    return m


def hit_id(hit):
    if not hit.strip() or hit.strip() in {"NA", "-"}:
        return ""
    token = hit.split()[0]
    return token.split("|")[1] if token.startswith("sp|") else token


def load_hits(path, membership):
    t = read_table(path)
    columns = [col for col in t if col.startswith("besthit_")]
    if not columns or "Orthogroup" not in t or t.Orthogroup.duplicated().any():
        raise ValueError("Expected unique Orthogroup IDs with besthit_ columns.")
    hits = {}
    for og, *values in t[["Orthogroup", *columns]].itertuples(index=False, name=None):
        hits[og] = {ref for v in values if (ref := hit_id(v))}
    for _, cohort in membership.groupby("channel"):
        if set(cohort.Orthogroup) != hits.keys():
            raise ValueError("Membership must cover the full annotated catalog per channel.")
    return hits, t.set_index("Orthogroup")[columns]


def load_reference(path, wanted):
    opener = gzip.open if str(path).endswith(".gz") else open
    lookup = {}
    proteins = {}
    names = {}
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        required = {"Entry", "Entry Name", "Pfam", *GO.values()}
        if (
            not reader.fieldnames
            or not required.issubset(reader.fieldnames)
            or len(set(reader.fieldnames)) != len(reader.fieldnames)
        ):
            raise ValueError("Expected UniProt accession, id, go_p, go_f, go_c and xref_pfam fields.")
        for row in reader:
            acc = row["Entry"]
            refs = wanted.intersection((acc, row["Entry Name"]))
            if not refs:
                continue
            if not acc or acc in proteins or any(k in lookup for k in refs) or None in row or None in row.values():
                raise ValueError("Malformed or ambiguous UniProt entry.")
            lookup.update(dict.fromkeys(refs, acc))
            info = {"id": row["Entry Name"], "pfam": row["Pfam"]}
            for aspect, col in GO.items():
                terms = set()
                for value in row[col].split("; "):
                    if not value:
                        continue
                    match = re.fullmatch(r"(.+) \[(GO:\d{7})\]", value)
                    if not match:
                        raise ValueError(f"Malformed GO label for {acc}: {value}")
                    name, term = match.groups()
                    if names.setdefault(term, name) != name:
                        raise ValueError(f"Conflicting labels for {term}")
                    terms.add(term)
                info[aspect] = terms
            proteins[acc] = info
    return lookup, proteins, names


def aggregate(proteins, mapped, aspect):
    terms = {k: v[aspect] for k, v in proteins.items() if v[aspect]}
    consensus = {}
    for og, refs in mapped.items():
        available = [terms[acc] for acc in refs if acc in terms]
        if available:
            votes = Counter(t for group in available for t in group)
            consensus[og] = {term for term, n in votes.items() if 2 * n >= len(available)}
    return terms, consensus


def enrich(m, mapped, proteins, names):
    # Include all eligible module x term tests, even if a term never hits a
    # particular module. Zero overlaps have p=1 and need no materialized row.
    rows = []
    total = 0
    for aspect in ASPECTS:
        terms, consensus = aggregate(proteins, mapped, aspect)
        for channel, subset in m[m.variable].groupby("channel"):

            def refs(ogs, terms=terms):
                return {k for og in ogs for k in mapped[og] if k in terms}

            for unit, data, units in [
                ("protein", terms, refs),
                ("OG", consensus, lambda ogs, consensus=consensus: set(ogs) & consensus.keys()),
            ]:
                bg = units(subset.Orthogroup)
                counts = Counter(t for k in bg for t in data[k])
                eligible = {t for t, n in counts.items() if n >= 3}
                for module, frame in subset[subset.module != ""].groupby("module"):
                    selected = units(frame.Orthogroup)
                    if not selected:
                        continue
                    total += len(eligible)
                    found = Counter(t for k in selected for t in data[k])
                    for t in sorted(eligible.intersection(found)):
                        rows.append(
                            (module, channel, unit, aspect, t, names[t], len(bg), counts[t], len(selected), found[t])
                        )
    table = pd.DataFrame(rows, columns="module channel unit aspect GO term universe marked tested hits".split())
    table["fold"] = table.hits * table.universe / (table.marked * table.tested)
    table["p"] = hypergeom.sf(
        table.hits.astype(int) - 1, table.universe.astype(int), table.marked.astype(int), table.tested.astype(int)
    )
    table["bh"] = (
        np.minimum(1.0, false_discovery_control(table.p.to_numpy()) * (total / len(table))) if rows else np.nan
    )
    table["tests"] = total
    return table.sort_values(["module", "p", "unit", "GO"])


def annotate(m, hits, raw, lookup, proteins, names):
    mapped = {og: {lookup[h] for h in values if h in lookup} for og, values in hits.items()}
    annotations = raw.copy()
    annotations["accessions"] = [";".join(sorted(mapped[k])) for k in raw.index]
    annotations["unmapped"] = [";".join(sorted(hits[k] - lookup.keys())) for k in raw.index]
    annotations["pfam_ids"] = [
        ";".join(sorted({v.strip() for acc in mapped[k] for v in proteins[acc]["pfam"].split(";") if v.strip()}))
        for k in raw.index
    ]
    for aspect in ASPECTS:
        _, consensus = aggregate(proteins, mapped, aspect)
        annotations[aspect] = [
            "; ".join(f"{names[t]} [{t}]" for t in sorted(consensus.get(og, ()))) for og in raw.index
        ]
    test = enrich(m, mapped, proteins, names)
    passing = test[test.bh <= 0.05]
    robust = passing.groupby(["module", "GO"]).unit.nunique()
    confirmed = set(robust[robust == 2].index)
    test["both_units"] = [(item.module, item.GO) in confirmed for item in test.itertuples()]
    summary = []
    by_module = dict(tuple(test[test.unit == "OG"].groupby("module")))
    for key, frame in m[m.module != ""].groupby("module"):
        refs = {acc for k in frame.Orthogroup for acc in mapped[k]}
        common = Counter(proteins[acc]["id"] for k in frame.Orthogroup for acc in sorted(mapped[k]))
        row = [
            key,
            frame.channel.iloc[0],
            len(frame),
            sum(bool(mapped[k]) for k in frame.Orthogroup),
            len(refs),
            "; ".join(f"{k} ({n})" for k, n in common.most_common(5)),
        ]
        group = by_module.get(key, test.iloc[:0])
        for aspect in ASPECTS:
            sub = group[(group.aspect == aspect) & (group.hits >= 2)]
            sub = sub.sort_values(["both_units", "p", "GO"], ascending=[False, True, True])
            row.append("; ".join(f"{r.term} [{r.GO}] ({r.hits}/{r.tested})" for r in sub.head(3).itertuples()))
        row.append(int(group.both_units.sum()))
        summary.append(row)
    return {
        "functions.tsv": pd.DataFrame(
            summary, columns="module channel n_og mapped_og unique_proteins examples BP MF CC n_both_bh05".split()
        ),
        "member_annotations.tsv": m[m.module != ""].join(annotations, on="Orthogroup"),
        "catalog.tsv": annotations.reset_index(),
        "enrichment.tsv": test,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("membership", "copy-number", "uniprot", "outdir"):
        parser.add_argument("--" + name, required=True)
    args = parser.parse_args()
    m = load_membership(args.membership)
    hits, raw = load_hits(args.copy_number, m)
    lookup, proteins, names = load_reference(args.uniprot, set().union(*hits.values()))
    if not lookup:
        raise ValueError("No matching reviewed UniProt entries.")
    tables = annotate(m, hits, raw, lookup, proteins, names)
    targets = [Path(args.outdir) / key for key in tables]
    validate_outputs_do_not_replace_inputs(
        [("membership", args.membership), ("copy_number", args.copy_number), ("uniprot", args.uniprot)],
        [(t.name, str(t)) for t in targets],
    )
    with output_transaction(targets, create_parents=True) as staged:
        for target in targets:
            tables[target.name].to_csv(staged[target], sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
