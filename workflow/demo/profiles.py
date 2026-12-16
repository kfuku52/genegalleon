"""Build tiny simulated references inside the runtime, only in the new demo workspace."""

import gzip
import json
import subprocess
from pathlib import Path


def references(workspace):
    assets = workspace / "assets"
    taxa = sorted(json.loads((workspace / "recipe.json").read_text())["species"])
    sequences = {}
    for sp in taxa:
        output = subprocess.check_output(["seqkit", "translate", "--trim", assets / f"{sp}.cds.fa"], text=True)
        for record in output.split(">")[1:]:
            name, *aa = record.splitlines()
            sequences[sp, name] = "".join(aa)

    downloads = workspace / "downloads"
    lineage_files(downloads, sequences, len(taxa), "demo_odb12", ("Marker00", "VariableA"))
    # Only the ubiquitous Marker families are represented in simulated reads.
    lineage_files(downloads, sequences, len(taxa), "reads_odb12", ("Marker00", "Marker01"))
    dest = downloads / "uniprot_sprot"
    dest.mkdir()
    with (dest / "uniprot_sprot.pep").open("w") as fasta, gzip.open(dest / "uniprot_sprot.meta.tsv.gz", "wt") as meta:
        columns = (
            "accession signal_start signal_end transmem_aa transmem_count transmem_regions kegg_gene "
            "kegg_orthology go_ids go_aspects go_terms go_evidence gene_name_primary gene_name_synonyms "
            "ec_numbers subcellular_location keywords interpro_ids pfam_ids reactome_ids organism taxid"
        ).split()
        print(*columns, sep="\t", file=meta)
        for i, ((sp, label), seq) in enumerate(sequences.items(), 1):
            ident = f"DEMO{i:05d}"
            species = sp.replace("_", " ")
            print(f">sp|{ident}|{ident}_DEMO Simulated match {label} OS={species} PE=4 SV=1\n{seq}", file=fasta)
            print(ident, *([""] * (len(columns) - 3)), species, "", sep="\t", file=meta)

    # One local position-specific scoring matrix exercises RPS-BLAST.
    # This is an artificial profile, not a Pfam assignment.
    db = downloads / "pfam/Pfam_LE"
    db.mkdir(parents=True)
    sequence = next(seq for (_, gene), seq in sequences.items() if gene.startswith("YABBY"))
    (db / "target.fa").write_text(f">gnl|CDD|90000001 Demo01, Simulated family\n{sequence}\n")
    subprocess.run(
        [
            "psiblast",
            "-parse_deflines",
            "-subject",
            "target.fa",
            "-query",
            "target.fa",
            "-save_pssm_after_last_round",
            "-out_pssm",
            "demo.smp",
            "-num_iterations",
            "1",
        ],
        cwd=db,
        check=True,
        stdout=subprocess.DEVNULL,
    )
    (db / "profiles").write_text("demo.smp\n")
    subprocess.run(
        ["makeprofiledb", "-in", "profiles", "-out", "Pfam", "-title", "Demo", "-dbtype", "rps"],
        cwd=db,
        check=True,
        stdout=subprocess.DEVNULL,
    )

    motifs = downloads / "jaspar"
    motifs.mkdir()
    # Example from the first bundled YABBY promoter.
    matrix = "".join(" ".join("0.97" if b == base else "0.01" for b in "ACGT") + "\n" for base in "CAATATCTCT")
    (motifs / "demo.txt").write_text(
        "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\n"
        "A 0.25 C 0.25 G 0.25 T 0.25\n\nMOTIF demo01 Synthetic\nletter-probability matrix: alength= 4 w= 10 nsites= 100 E= 0\n"
        + matrix
    )


def lineage_files(downloads, sequences, taxon_count, label, markers):
    lineage = downloads / "busco_downloads/lineages" / label
    (lineage / "hmms").mkdir(parents=True)
    (lineage / "dataset.cfg").write_text(
        f"name={label}\ndomain=eukaryota\ncreation_date=2026-01-01\n"
        f"number_of_BUSCOs=2\nnumber_of_species={taxon_count}\nncbi_taxid=3193\n"
        "max_intron=10000\nmax_seq_len=5000\nspecies=arabidopsis\nOrthoDB_version=12.0\ndataset_version=01\n"
    )
    # One simulated single-copy family and one with both loss and duplication.
    # No external HMM, BUSCO result or curated functional label is bundled.
    ancestors = []
    for i, gene in enumerate(markers, 1):
        name = f"{i}at3193"
        # Train the variable family on a third species so neither of the
        # two Arabidopsis paralogs is its own reference.
        source = "Spinacia_oleracea" if label == "demo_odb12" else "Amborella_trichopoda"
        protein = sequences[source, gene]
        ancestors.append(f">{name}\n{protein}\n")
        subprocess.run(
            ["hmmbuild", "--cpu", "1", "--amino", "--informat", "afa", "-n", name, lineage / f"hmms/{name}.hmm", "-"],
            input=ancestors[-1],
            text=True,
            check=True,
            stdout=subprocess.DEVNULL,
        )
    (lineage / "ancestral").write_text("".join(ancestors))
    with gzip.open(lineage / "refseq_db.faa.gz", "wt") as refseq:
        refseq.writelines(a.replace("at3193\n", "at3193_demo\n") for a in ancestors)
    (lineage / "scores_cutoff").write_text("1at3193\t100\n2at3193\t100\n")
    (lineage / "links_to_ODB12.txt").write_text("1at3193\t-\tDemo marker 1\n2at3193\t-\tDemo marker 2\n")


if __name__ == "__main__":
    references(Path("/workspace"))
