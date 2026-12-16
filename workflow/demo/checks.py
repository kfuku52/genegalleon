"""Output contracts for a fresh offline run. Avoid exact likelihoods and plot bytes."""

import json
import math
import sqlite3
from collections import Counter
from contextlib import closing

from workflow.demo.dataset import read_records, require, reverse, sha256, table


def indexed(path, key):
    rows = table(path)
    result = {r[key]: r for r in rows}
    require(len(result) == len(rows), f"Duplicate {key} in {path}")
    return result


def pdf(path):
    with path.open("rb") as stream:
        require(stream.read(5) == b"%PDF-", f"Invalid PDF: {path}")
        stream.seek(-32, 2)
        require(b"%%EOF" in stream.read(), f"Incomplete PDF: {path}")


def lengths(path):
    return {k: int(r["length"]) for k, r in indexed(path, "#id").items()}


def expected_cds(root, sp):
    return {f"{sp}_gene_{k}": v[1] for k, v in read_records(root / f"assets/{sp}.cds.fa").items()}


def input_generation(root, recipe):
    out = root / "output/input_generation"
    records = indexed(out / "gg_input_generation_species.tsv", "species_key")
    require(records.keys() == recipe["species"].keys(), "Input species mismatch")
    size = 0
    for sp, row in records.items():
        expected = expected_cds(root, sp)
        require(
            all(row[k + "_status"] == "write" for k in ("cds", "genome", "gff"))
            and int(row["cds_unresolved_records"]) == 0,
            f"Unresolved input: {sp}",
        )
        actual = read_records(root / f"input/species_cds/{sp}_cds.fa.gz")
        require({k: v[1] for k, v in actual.items()} == expected, f"Formatted CDS mismatch for {sp}")
        require(
            lengths(out / f"species_cds_fx2tab/{sp}_fx2tab_cds.tsv") == {k: len(v) for k, v in expected.items()},
            f"CDS size mismatch for {sp}",
        )
        size += len(expected)
    return dict(species=len(records), cds=size)


def transcriptome_generation(root, recipe):
    sp = recipe["read_species"]
    out = root / "output/transcriptome_assembly"
    for name in (
        "metadata",
        "getfastq",
        "assembly",
        "longest_cds",
        "longest_cds_fx2tab",
        "assembly_statistics",
        "quant",
        "merge",
    ):
        record = json.loads((out / f"artifact_provenance/{sp}.{name}.json").read_text())
        require(record["outputs"], f"Missing transcriptome output: {name}")
    merged = out / f"amalgkit_merge/{sp}/{sp}"
    metadata = indexed(fpath(merged, "metadata"), "run")
    counts = indexed(fpath(merged, "est_counts"), "target_id")
    tpms = indexed(fpath(merged, "tpm"), "target_id")
    truth = table(root / "truth/fragments.tsv")
    libs = {r["library"] for r in truth}
    require(metadata.keys() == libs and counts.keys() == tpms.keys(), "Wrong libraries or transcripts")
    refs = {k: v[1] for k, v in read_records(root / f"assets/{sp}.cds.fa").items() if k.startswith("Marker")}
    transcripts = read_records(out / f"longest_cds_transcript/{sp}_longestCDS.transcript.fa.gz")
    assignments = {}
    # Assembly can reverse a contig, rename it or trim terminal bases.
    for target, (_, seq) in transcripts.items():
        middle = seq[len(seq) // 2 - 40 : len(seq) // 2 + 40]
        matches = [k for k, s in refs.items() if middle in s or reverse(middle) in s]
        require(len(matches) == 1, f"Ambiguous transcript {target}")
        key = target.split("-i")[0]
        require(key not in assignments, f"Duplicated assembled marker: {key}")
        assignments[key] = matches[0]
    require(
        Counter(assignments.values()) == Counter(list(refs)) and counts.keys() == assignments.keys(),
        "Missing or duplicated marker",
    )
    for lib in libs:
        expected = {r["gene"]: int(r["pairs"]) for r in truth if r["library"] == lib}
        require(
            int(metadata[lib]["total_spots"]) == recipe["read_pairs"]
            and 95 <= float(metadata[lib]["mapping_rate"]) <= 100,
            f"Low mapping rate in {lib}",
        )
        for k, gene in assignments.items():
            require(
                math.isclose(float(counts[k][lib]), expected[gene], rel_tol=0.05, abs_tol=1),
                f"Unexpected fragment count for {lib}/{gene}",
            )
        require(
            all(float(r[lib]) >= 0 for r in tpms.values()) and abs(sum(float(r[lib]) for r in tpms.values()) - 1e6) < 5,
            f"Invalid merged TPM: {lib}",
        )
    return dict(
        libraries=len(libs),
        markers=len(refs),
        mapping_percent={k: float(r["mapping_rate"]) for k, r in metadata.items()},
    )


def fpath(prefix, suffix):
    plain = prefix.with_name(prefix.name + "_" + suffix + ".tsv")
    compressed = plain.with_suffix(".tsv.gz")
    if compressed.is_file():
        require(not plain.exists(), f"Ambiguous table: {plain}")
        return compressed
    return plain


def genome_annotation(root, recipe):
    sp = sorted(recipe["species"])[0]
    out = root / "output"
    gff = indexed(out / f"species_gff_info/{sp}_gff_info.tsv", "gene_id")
    cds = lengths(out / f"species_cds_fx2tab/{sp}_fx2tab_cds.tsv")
    genome = lengths(out / f"species_genome_fx2tab/{sp}_fx2tab_genome.tsv")
    require(
        cds == {k: len(v) for k, v in expected_cds(root, sp).items()} and gff.keys() == cds.keys(), "Annotation IDs"
    )
    require(
        genome == {k: len(v[1]) for k, v in read_records(root / f"assets/{sp}.genome.fa").items()}, "Genome windows"
    )
    for gene, r in gff.items():
        require(
            1 <= int(r["start"]) <= int(r["end"]) <= genome[r["chromosome"]] and int(r["feature_size"]) == cds[gene],
            f"Annotation bounds: {gene}",
        )
    return dict(species=sp, models=len(cds))


def fractionation_bias(root, recipe):
    out = root / "fractionation/output/kffractbias/synthetic"
    genes = table(out / "synthetic.genes.tsv")
    counts = json.loads((out / "synthetic.summary.json").read_text())["counts"]
    expected = table(root / "truth/synteny.tsv")

    def pairs(rows):
        return sorted((r["target_gene"], r["query_genes"]) for r in rows)

    require(
        pairs(genes) == pairs(expected)
        and counts["synteny_pair_count"] == len(expected)
        and all(r["retained"] == "1" for r in genes),
        "Incorrect synteny or retention",
    )
    pdf(out / "synthetic.plot.pdf")
    return dict(pairs=len(genes), windows=len(table(out / "synthetic.windows.tsv")))


def genome_evolution(root, recipe):
    og = root / "output/orthofinder/Orthogroups"
    groups = indexed(og / "Orthogroups.tsv", "Orthogroup")
    counts = indexed(og / "Orthogroups.GeneCount.tsv", "Orthogroup")
    families = {}
    for r in table(root / "truth/loci.tsv"):
        if r["origin"] == "simulated":
            key = r["gene"]
            families.setdefault("Variable" if key.startswith("Variable") else key, set()).add(
                r["species"] + "_gene_" + key
            )
    observed = {}
    for k, row in groups.items():
        genes = set()
        for sp in recipe["species"]:
            members = row[sp].split(", ") if row[sp] else []
            require(int(counts[k][sp]) == len(members), f"Orthogroup copy count: {sp}/{k}")
            genes.update(members)
        observed[frozenset(genes)] = k
    require(
        all(frozenset(members) in observed for members in families.values()),
        "OrthoFinder failed to recover marker families or duplication/loss",
    )
    return dict(orthogroups=len(groups), known_groups=len(families))


def queries(root):
    return set((root / "input/query_gene/YABBY").read_text().splitlines())


def gene_evolution(root, recipe):
    out = root / "output/query2family"
    expected = queries(root)
    expression = indexed(out / "character_expression/YABBY_expression.tsv", "gene_id")
    gff = indexed(out / "character_gff_info/YABBY_gff.tsv", "gene_id")
    require(expected == expression.keys() == gff.keys(), "Family IDs")
    for sp in recipe["species"]:
        for k, r in indexed(root / f"input/species_expression/{sp}_tpm.tsv", "gene_id").items():
            if k in expected:
                require(
                    all(
                        math.isclose(float(expression[k][s]), float(r[s]), abs_tol=1e-5) for s in r.keys() - {"gene_id"}
                    ),
                    f"Family TPM: {k}",
                )
    branches = indexed(out / "stat_branch/YABBY_stat.branch.tsv", "branch_id")
    mapped = indexed(out / "mapdnds_branch/YABBY_mapdNdS.tsv", "branch_id")
    require(
        len(branches) == 2 * len(expected) - 1
        and len(mapped) == len(branches) - 1
        and mapped.keys() == {k for k, row in branches.items() if row["parent"] != "-999"}
        and {r["node_name"] for r in branches.values() if r["so_event"] == "L"} == expected,
        "Gene tree topology or taxa",
    )
    for k, r in mapped.items():
        require(
            branches[k]["node_name"] == r["node_name"]
            and r["status"] == "ok"
            and all(0 <= float(r[name]) < math.inf for name in ("dn", "ds", "omega", "count_n", "count_s")),
            f"Invalid mapping for branch {k}",
        )
    for name in (
        "alignment_stats_cleaned",
        "alignment_stats_original",
        "clipkit",
        "gff_info",
        "primary_fasta",
        "promoter_fasta",
        "query_fasta",
        "expression_matrix",
        "iqtree",
        "mafft",
        "mapdnds",
        "mapdnds_parameter",
        "query_blast",
        "summary_statistics",
        "tree_plot",
        "tree_root",
    ):
        family_artifacts(out, "YABBY", name)
    pdf(out / "tree_plot/YABBY_tree_plot.pdf")
    return dict(tips=len(expected), mapped_branches=len(mapped))


def gene_summary(root, recipe):
    prefix = root / "output/gene_summary/query2family/query2family"
    copies = indexed(fpath(prefix, "copy_number"), "species")
    presence = indexed(fpath(prefix, "presence_absence"), "species")
    expected = queries(root)
    summary = indexed(fpath(prefix, "summary"), "query")
    require(int(float(summary["YABBY"]["No_of_taxa_clean"])) == len(expected), "Incomplete family")
    require(copies.keys() == presence.keys() == recipe["species"].keys(), "Summary species")
    for sp in copies:
        require(
            int(copies[sp]["YABBY"]) == sum(k.startswith(sp + "_") for k in expected) and presence[sp]["YABBY"] == "1",
            f"Family copies: {sp}",
        )
    out = root / "output/query2family"
    return dict(database_branches=database(out, "YABBY"), species=len(copies))


def database(out, family):
    branches = indexed(out / f"stat_branch/{family}_stat.branch.tsv", "branch_id")
    with closing(sqlite3.connect((out / "gg_orthogroup.db").as_uri() + "?mode=ro", uri=True)) as db:
        require(
            db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
            and not db.execute("PRAGMA foreign_key_check").fetchall(),
            "DB integrity",
        )
        require(db.execute("SELECT orthogroup FROM tree").fetchall() == [(family,)], "Family database")
        stored = db.execute("SELECT orthogroup,branch_id,node_name FROM branch").fetchall()
        require(
            len(stored) == len(branches)
            and all(f == family and branches[str(i)]["node_name"] == n for f, i, n in stored),
            "DB branch correspondence",
        )
    return len(branches)


def progress_summary(root, recipe):
    family = indexed(root / "query2family_summary.tsv", "query")["YABBY"]
    tx = indexed(root / "transcriptome_assembly_summary.tsv", "species")[recipe["read_species"]]
    for row, names in (
        (family, "mafft clipkit iqtree_tree rooted_tree tree_plot mapdnds_branch stat_branch character_expression"),
        (tx, "amalgkit_merge amalgkit_quant longest_cds assembly_stat safely_removed"),
    ):
        for name in names.split():
            require(row[name] == "1", f"Progress reports {name} incomplete")
    return dict(query="YABBY", species=recipe["read_species"])


def family_artifacts(out, family, name):
    suffix = "wgd_ssd" if name == "wgd_ssd_classification" else name
    record = json.loads((out / f"artifact_provenance/{family}.{suffix}.json").read_text())
    items = record["outputs"] + [item for item in record["optional_outputs"] if item.get("state") == "present"]
    require(record["step"] == name and items, f"Missing provenance for {name}")
    if name == "mapdnds":
        require(record["parameters"]["backend"] == "nwkit", "Unexpected dN/dS backend")
    for item in items:
        path = out / item["path"]
        require(path.stat().st_size > 0 and sha256(path) == item["sha256"], f"Invalid artifact: {path}")
