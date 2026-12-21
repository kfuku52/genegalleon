"""Offline taxonomy controls and a simulated diploid read library."""

import gzip
import json
import random
from zipfile import ZipFile

from workflow.demo import dataset as d


def reads(dest):
    # Same simulation as workflow/tests/test_smudgeplot_runtime.py, generated locally.
    dest.mkdir(parents=True, exist_ok=True)
    rng = random.Random(19)
    genome = "".join(rng.choices("ACGT", k=1_000_000))
    alt = list(genome)
    for i in range(41, len(alt), 83):
        alt[i] = rng.choice([b for b in "ACGT" if b != alt[i]])
    with gzip.open(dest / "diploid.fastq.gz", "wt", compresslevel=1) as f:
        for j, hap in enumerate((genome, "".join(alt))):
            for i in range(24000):
                start = rng.randrange(len(hap) - 1000)
                f.write(f"@{j}_{i}\n{hap[start : start + 1000]}\n+\n{'I' * 1000}\n")


def filtered(out, prefix, n, negative=None):
    (report,) = (out / f"{prefix}_contamination_removal_tsv").glob("*.tsv")
    rows = d.table(report)
    lost = [r for r in rows if r["is_compatible_lineage"] == "False"]
    d.require(len(rows) == n and len(lost) == 1 and lost[0]["lca_taxid"] == "3702", "Incorrect negative control")
    if negative:
        d.require(lost[0]["query"] == negative, "Wrong sequence removed")
    kept = {
        row.get("new_seq_name", row["query"])
        for row in rows
        if row["is_compatible_lineage"] == "True" and row["lca_taxid"] == "13333"
    }
    (fasta,) = (out / f"{prefix}_contamination_removal_fasta").glob("*.fa.gz")
    cleaned = d.read_records(fasta)
    d.require(len(kept) == n - 1 and kept == cleaned.keys(), "Clean FASTA mismatch")
    return {"kept": len(kept), "excluded": lost[0]["query"]}


def annotation(ws, sp, n):
    out = ws / "output"
    results = dict(
        cds=filtered(out, "species_cds", n, sp + "_gene_Marker02"),
        genome=filtered(out, "species_genome", n, "syntheticMarker02"),
    )
    rows = d.table(out / f"species_scaffold_taxonomy/{sp}_scaffold_taxonomy.tsv")
    d.require(
        [r["scaffold"] for r in rows if r["rank"] == "family" and r["incompatible_count"] == "1"]
        == ["syntheticMarker02"],
        "Incorrect scaffold",
    )
    with ZipFile(out / f"species_dnaseq_smudgeplot/{sp}_smudgeplot.zip") as z:
        sm = json.loads(z.read(f"{sp}.smudgeplot/smudgeplot_smudgeplot_report.json"))
    with ZipFile(out / f"species_dnaseq_genomescope/{sp}_genomescope.zip") as z:
        fit = json.loads(z.read(f"{sp}.genomescope/coverage_selection.json"))
    results["dominant_structure"] = max(sm["smudges"], key=lambda r: r["fraction"])["structure"]
    results["coverage"] = sm["haploid_coverage"]
    results["primary_fit"] = fit["results"][0]["status"]
    d.require(
        results["dominant_structure"] == "AB"
        and 20 < results["coverage"] < 28
        and fit["selected_source"] == "smudgeplot"
        and fit["ploidy"] == 2
        and results["primary_fit"] == "success",
        "Unexpected simulated diploid fit",
    )
    return results
