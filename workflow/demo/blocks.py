"""Additional analyses derived from the demo's eight pairs of duplicated blocks."""

import math
import shutil
from zipfile import ZipFile

from workflow.demo import checks
from workflow.demo.dataset import read_records, require, simulated, table, write, write_table


def synteny(src, ws):
    p = ws / "input"
    shutil.copytree(src / "fractionation/input", p)
    # Eight genes spaced 1000 bases apart on each simulated chromosome.
    write(p / "target.sizes", "target_chr\t8000\n")
    write(p / "query.sizes", "query_a\t8000\nquery_b\t8000\n")
    write_table(
        p / "synteny_pairs.tsv",
        "analysis_id target_species query_species target_sizes query_sizes".split(),
        [["synthetic", "Target_species", "Query_species", "input/target.sizes", "input/query.sizes"]],
    )
    return dict(
        genome_evolution_mode="synteny",
        run_pairwise_synteny=1,
        synteny_plot_formats="pdf",
        synteny_dotplot_min_length=0,
    )


def check_synteny(ws, species):
    root = ws / "output/genome_evolution/synteny"
    anchors = table(root / "analysis/synthetic/anchors.tsv")
    pairs = {(row["target_gene"], row["query_gene"]) for row in anchors}
    require(
        len(anchors) == 16
        and pairs == {(f"Target_species_T1_{i}", f"Query_species_Q{j}_{i}") for i in range(1, 9) for j in (1, 2)},
        "Incorrect syntenic anchors",
    )
    for plot in ("dotplot", "karyotype"):
        checks.pdf(root / f"plots/synthetic/{plot}.pdf")
    return {"anchors": len(anchors)}


def subgenomes(ws):
    p = ws / "input"
    write_table(
        p / "subgenome_analyses.tsv",
        "analysis_id species mapping_file retention_file homoeolog_file expression_file samples_file".split(),
        [["demo", "Query_species", "map.tsv", "retention.tsv", "pairs.tsv", "expression.tsv", "samples.tsv"]],
    )
    # Local assignments are known by construction. Retention is equal,
    # and S2 has higher simulated expression in each tissue.
    genes = [(i, j, f"Q{j}_{i}", f"B{i}", f"L{i}") for i in range(1, 9) for j in (1, 2)]
    write_table(
        p / "map.tsv",
        "gene_id group_id subgenome assignment_scope assignment_basis evidence".split(),
        [(gene_id, "demo", f"S{j}", "local", "curated", "simulation") for i, j, gene_id, block, locus in genes],
    )
    write_table(
        p / "retention.tsv",
        "group_id block_id locus_id subgenome callable retained".split(),
        [("demo", block, locus, f"S{j}", 1, 1) for i, j, gene_id, block, locus in genes],
    )
    write_table(
        p / "pairs.tsv",
        "pair_id block_id gene_id".split(),
        [(locus, block, gene_id) for i, j, gene_id, block, locus in genes],
    )
    samples = ["leaf1", "leaf2", "root1", "root2"]
    write_table(
        p / "expression.tsv",
        ["gene_id", *samples],
        [[gene_id, *[i * j + ((i + x) % 3) for x in range(4)]] for i, j, gene_id, block, locus in genes],
    )
    write_table(p / "samples.tsv", "column tissue biological_id".split(), [(name, name[:-1], name) for name in samples])
    return dict(
        genome_evolution_mode="subgenome",
        run_subgenome_dominance=1,
        subgenome_bootstrap_replicates=100,
        subgenome_permutation_replicates=100,
    )


def check_subgenomes(ws, species):
    root = ws / "output/genome_evolution/subgenome_dominance/demo"
    rows = table(root / "statistics.tsv")
    effects = {(r["metric"], r["tissue"]): float(r["effect"]) for r in rows}
    require(
        len(rows) == 5
        and all(r["n_loci"] == "8" and r["status"] == "estimated" for r in rows)
        and effects["retention_difference", ""] == 0
        and all(effects["expression_detection_difference", tissue] == 0 for tissue in ("leaf", "root"))
        and all(effects["expression_log2_ratio", tissue] < 0 for tissue in ("leaf", "root")),
        "Unexpected subgenome retention or expression",
    )
    checks.pdf(root / "contrasts.pdf")
    return {"contrasts": len(rows)}


def self_comparison(src, ws):
    p = ws / "input"
    shutil.copytree(src / "fractionation/input", p)
    # Diverge six codons in the second copy so self-hit filtering can
    # distinguish it from the first. Preserve the reading frame.
    path = p / "species_cds/Query_species.cds.fa"
    cds = read_records(path)
    write(
        path,
        "".join(
            f">{k}\n" + (seq if k.startswith("Q1") else seq[:60] + "GCAGCCGCTGCGGCTGCA" + seq[78:]) + "\n"
            for k, (_, seq) in cds.items()
        ),
    )
    for sp in ("Target_species", "Query_species"):
        for suffix, match in [("cds", ">"), ("gff", "ID=")]:
            path = next((p / ("species_" + suffix)).glob(sp + ".*"))
            write(path, path.read_text().replace(match, match + sp + "_gene_"))
    write_table(
        p / "fractionation_bias_pairs.tsv",
        "analysis_id mode target_species query_species quota window_size self_hit_percent diagonal_bound".split(),
        [["selfdemo", "self", "Query_species", "Query_species", "1:1", "4", "98", "3"]],
    )


def check_self(ws, species):
    root = ws / "output/genome_evolution/self_fractionation_bias_summary"
    row = checks.indexed(root / "self_fractionation_bias_summary.tsv", "analysis_id")["selfdemo"]
    require(
        row["interchromosomal_pair_count"] == "8" and row["target_gene_count"] == "16", "Incorrect self-synteny counts"
    )
    checks.pdf(root / "self_fractionation_bias_summary.pdf")
    return {"pairs": 8}


def jcvi(ws, recipe):
    genome = []
    cds = []
    gff = ["##gff-version 3\n"]
    sp = "Demo_plant"
    for j in range(2):
        seq = ""
        for i in range(36):
            gene = f"gene_{j}_{i}"
            coding = simulated(recipe, f"pair{i}")[:450] + "TAA"
            if j:
                coding = coding[:60] + "GCAGCCGCTGCGGCTGCA" + coding[78:]
            start = len(seq) + 1
            seq += coding + "N" * 47
            cds.append(f">{sp}_{gene}\n{coding}\n")
            for typ, ann, phase in [
                ("gene", f"ID={gene}", "."),
                ("mRNA", f"ID={gene}.t;Parent={gene}", "."),
                ("CDS", f"Parent={gene}.t", "0"),
            ]:
                gff.append(f"chr{j}\tsynthetic\t{typ}\t{start}\t{start + len(coding) - 1}\t.\t+\t{phase}\t{ann}\n")
        genome.append(f">chr{j}\n{seq}\n")
    for name, lines, ext in [("genome", genome, "genome.fa"), ("cds", cds, "cds.fa"), ("gff", gff, "gff3")]:
        write(ws / f"input/species_{name}/{sp}.{ext}", "".join(lines))


def check_dotplot(ws, _):
    with ZipFile(ws / "output/species_jcvi_dotplot/Demo_plant_jcvi_dotplot.zip") as archive:
        prefix = "Demo_plant.jcvi_dotplot/Demo_plant."
        for suffix in ("pdf", "karyotype.pdf"):
            require(archive.read(prefix + suffix).startswith(b"%PDF"), "Missing JCVI plot")
        anchors = archive.read(prefix + "anchors").decode().splitlines()
        pairs = {tuple(sorted(line.split()[:2])) for line in anchors if not line.startswith("#")}
        require(pairs == {(f"gene_0_{i}", f"gene_1_{i}") for i in range(36)}, "Incorrect syntenic pairs")
    rows = table(ws / "output/species_cds_wgd_ksd/Demo_plant_wgd_ksd.tsv")
    observed = {(r["Paralog1"], r["Paralog2"]) for r in rows}
    expected = {(f"Demo_plant_{a}", f"Demo_plant_{b}") for a, b in pairs}
    require(len(rows) == len(expected) and observed == expected, "Incorrect paralog Ks pairs")
    require(len({r["Family"] for r in rows}) == len(rows), "Incorrect Ks family membership")
    for row in rows:
        ks, ka = float(row["Ks"]), float(row["Ka"])
        require(row["status"] == "ok" and int(row["codons"]) == 150, "Incomplete paralog Ks estimate")
        require(0 < ks < math.inf and 0 < ka < math.inf, "Invalid paralog distances")
        require(float(row["Weight"]) == 1 and float(row["Distance"]) == ks, "Incorrect Ks weighting")
        require(math.isclose(float(row["Omega"]), ka / ks), "Inconsistent Ka/Ks")
    return {"anchors": len(pairs), "ks_pairs": len(rows)}
