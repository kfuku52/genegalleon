"""Recover a deliberately hidden marker and quantify the refined transcripts."""

import random
import shutil

from workflow.demo import checks, dataset, runner
from workflow.demo.dataset import require

HOST = "Amborella_trichopoda"
PANEL = {HOST, "Arabidopsis_thaliana", "Cephalotus_follicularis"}
HIDDEN = "Marker08"
EFFECTIVE = "output/input_generation/gene_model_refinement/effective"


def prepare(src, ws):
    # Use a private three-species panel. Keep the genomic sequence intact.
    manifest = "input/input_generation/local.tsv"
    records = dataset.table(src / manifest)
    selected = [row for row in records if row["species_key"] in PANEL]
    require(len(selected) == len(PANEL), "Missing rescue species")
    dataset.write_table(ws / manifest, records[0].keys(), [row.values() for row in selected])
    for directory in ("downloads/uniprot_sprot", "downloads/busco_downloads", "input/species_rnaseq", "truth"):
        shutil.copytree(src / directory, ws / directory)
    runner.prepare_taxonomy(ws)
    dataset.write(
        ws / "panel.nwk", "(Amborella_trichopoda:100,(Arabidopsis_thaliana:49,Cephalotus_follicularis:49)n3:51)n0;\n"
    )
    # A deterministic negative control exercises screening without downloading Rfam.
    control = "".join(random.Random(812).choices("ACGT", k=600))
    dataset.write(ws / "decoy.fa", f">synthetic_negative_control\n{control}\n")
    (ws / "assets").mkdir()
    for species in sorted(PANEL):
        for original in (src / "assets").glob(species + ".*"):
            dest = ws / "assets" / original.name
            if species == HOST and original.name.endswith(".cds.fa"):
                genes = dataset.read_records(original)
                dataset.write(ws / "hidden.fa", f">{HIDDEN}\n{genes.pop(HIDDEN)[1]}\n")
                dataset.write(dest, "".join(f">{k}\n{v[1]}\n" for k, v in genes.items()))
            elif species == HOST and original.suffix == ".gff3":
                dataset.write(
                    dest,
                    "".join(
                        line
                        for line in original.read_text().splitlines(keepends=True)
                        if not line.startswith(f"synthetic{HIDDEN}\t")
                    ),
                )
            else:
                shutil.copyfile(original, dest)
    return dict(
        run_format_inputs=1,
        run_validate_inputs=1,
        run_species_busco=1,
        species_busco_mode="proteins",
        run_gene_model_rescue=1,
        run_gene_model_refinement=1,
        run_gene_model_rescue_swissprot=1,
        gene_model_rescue_rrna_reference="/workspace/decoy.fa",
        gene_model_protein_evidence="off",  # No OMA database in this offline fixture. Keep Swiss-Prot QC.
        gene_model_rescue_tree="/workspace/panel.nwk",
        gene_model_rescue_common_references=2,
        gene_model_rescue_nearest_references=1,
    )


def rescued_gene(ws):
    (row,) = dataset.table(ws / "output/input_generation/gene_model_rescue.swissprot/loci.tsv")
    require(row["species"] == HOST and row["support_accessions"].startswith("DEMO"), "Missing rescue support")
    return row["gene_id"]


def check(ws, _):
    base = ws / "output/input_generation"
    for stage in ("gene_model_rescue", "gene_model_refinement"):
        root = base / stage
        require((root / ".gg-products.json.gz").is_file(), f"Missing cleanup record for {stage}")
        for name in ("genome.unique.gff", "intervals.zip", "loci.sqlite3", "catalog.json", "genes.pep"):
            require(not any(root.rglob(name)), f"Intermediate retained in {stage}: {name}")
    panel = checks.indexed(base / "gene_model_rescue/augmented/inputs.tsv", "species")
    require(
        panel.keys() == PANEL
        and {s: int(r["rescued_models"]) for s, r in panel.items()} == {s: int(s == HOST) for s in PANEL},
        "Unexpected rescued models",
    )
    gene = rescued_gene(ws)
    hits = dataset.table(base / "gene_model_rescue.swissprot/hits.tsv")
    require(
        any(r["gene_id"] == gene and r["protein_name"] == f"Simulated match {HIDDEN}" for r in hits), "Wrong rescue hit"
    )
    refined = dataset.read_records(ws / EFFECTIVE / f"species_cds/{HOST}.fa.gz")
    require(refined[gene][1] == dataset.read_records(ws / "hidden.fa")[HIDDEN][1], "Recovered CDS differs from truth")
    qc = checks.indexed(base / "gene_model_refinement.review/busco/busco_comparison.tsv", "species")
    require(
        qc.keys() == PANEL
        and all(
            r["refinement_status"] == "analysed" and r["before_complete"] == r["after_complete"] == "2"
            for r in qc.values()
        ),
        "Refinement BUSCO mismatch",
    )
    return {"marker": HIDDEN, "recovered": gene}


def quantification(ws, assembly):
    # Reuse the actual metadata produced by the independent RNA assembly.
    shutil.copytree(assembly / "output/transcriptome_assembly/amalgkit_metadata", ws / "input/amalgkit_metadata")
    return dict(run_transcript_quantification=1, representative_inputs=str(ws / EFFECTIVE / "inputs.tsv"))


def check_quantification(ws, _):
    merged = ws / f"output/transcriptome_quantification/amalgkit_merge/{HOST}/{HOST}"
    counts = checks.indexed(checks.fpath(merged, "est_counts"), "target_id")
    metadata = checks.indexed(checks.fpath(merged, "metadata"), "run")
    truth = dataset.table(ws / "truth/fragments.tsv")
    restored = rescued_gene(ws) + ".t1"
    require(metadata.keys() == {r["library"] for r in truth}, "Wrong quantification libraries")
    for row in truth:
        target = restored if row["gene"] == HIDDEN else row["gene"]
        require(float(counts[target][row["library"]]) == int(row["pairs"]), "Incorrect refined transcript abundance")
    return {"libraries": len(metadata), "restored_pairs": {k: int(counts[restored][k]) for k in metadata}}
