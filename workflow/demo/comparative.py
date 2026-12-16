"""Small, synthetic upstream inputs for orthogroup and quality analyses."""

from workflow.demo import checks, dataset
from workflow.demo.dataset import require

REFERENCE = "Arabidopsis_thaliana"
BRANCH = REFERENCE + "<2>"
GO_METHOD = "cafe_branch_flags_all_go"
# The first simulated single-copy marker follows the two curated families.
# Check that OrthoFinder actually recovered this group before awarding coverage.
GROUP = "OG0000002"


def prepare(ws, species):
    tree = (ws / "truth/dated_species_tree.nwk").read_text()
    for sp in species:
        tree = tree.replace(sp + ":", sp + "_gene_Marker00:")
    dataset.write(ws / f"output/orthogroup/rooted_tree/{GROUP}_root.nwk", tree)
    genes = [r["gene"] for r in dataset.table(ws / "truth/loci.tsv") if r["species"] == REFERENCE]
    dataset.write_table(
        ws / f"output/species_cds_annotation/{REFERENCE}_annotation.tsv",
        ["gene_id", "sprot_best", "sprot_recname", "go_ids", "go_aspects", "go_terms"],
        [
            (
                f"{REFERENCE}_gene_{gene}",
                "DEMO",
                "Simulated product",
                "GO:0008150" if i % 2 else "GO:0009987",
                "BP",
                "biological process" if i % 2 else "cellular process",
            )
            for i, gene in enumerate(genes)
        ],
    )
    # Exercise the independent summary reader with OMArk-format inputs.
    # No OMArk command is credited for these files.
    for i, sp in enumerate(species):
        dataset.write(
            ws / f"output/genome_evolution/omark/{sp}/{sp}.sum",
            "#The selected clade was Demo\n#Number of conserved HOGs is: 10\n"
            f"S:{10 - i},D:0[U:0,E:0],M:{i}\nS:{100 - i * 10}.00%,D:0.00%[U:0.00%,E:0.00%],M:{i * 10}.00%\n"
            "#On the whole proteome, there are 10 proteins\n"
            "A:10[P:0,F:0],I:0[P:0,F:0],C:0[P:0,F:0],U:0\n"
            "A:100.00%[P:0.00%,F:0.00%],I:0.00%[P:0.00%,F:0.00%],C:0.00%[P:0.00%,F:0.00%],U:0.00%\n",
        )
    return dict(
        run_orthogroup_grampa=1,
        run_cafe=1,
        n_gamma_cats_cafe=2,
        run_go_enrichment=1,
        target_branch_go=BRANCH,
        change_direction_go="decrease",
        go_category="BP",
        go_enrichment_method=GO_METHOD,
        run_build_species_omark_summary=1,
    )


def check(ws, species):
    out = ws / "output/genome_evolution"
    omark = checks.indexed(out / "omark_summary_table/omark_summary.tsv", "species")
    require(
        omark.keys() == set(species)
        and all(
            int(omark[sp]["single_count"]) == 10 - i and int(omark[sp]["missing_count"]) == i
            for i, sp in enumerate(species)
        ),
        "Incorrect OMArk summaries",
    )
    groups = checks.indexed(ws / "output/orthofinder/Orthogroups_filtered/Orthogroups.selected.tsv", "Orthogroup")
    require(all(groups[GROUP][sp] == sp + "_gene_Marker00" for sp in species), "Unexpected marker group")
    (score,) = dataset.table(out / "grampa_orthogroup/grampa_summary.tsv")
    require(
        score["file_name"] == f"{GROUP}_root.nwk"
        and int(score["total_score"]) == int(score["dups"]) + int(score["losses"]),
        "Incorrect reconciliation",
    )
    cafe = out / "cafe"
    changes = checks.indexed(cafe / "cafe_output/Gamma_change.tab", "FamilyID")
    go = cafe / "go_enrichment" / GO_METHOD
    flags = checks.indexed(go / "family_branch_flags.tsv", "FamilyID")
    require(
        changes.keys() == flags.keys()
        and GROUP in changes
        and flags.keys() <= groups.keys()
        and all(int(changes[k][BRANCH]) == int(r["target_change"]) for k, r in flags.items()),
        "CAFE target mismatch",
    )
    checks.pdf(cafe / "summary_plot/summary_all.pdf")
    terms = dataset.table(go / f"enrichment_significant_decrease_{BRANCH}_all_go.tsv")
    require(
        {r["go_ids"] for r in terms} == {"GO:0008150", "GO:0009987"}
        and all(0 <= float(r["p_value_adjusted"]) <= 1 for r in terms),
        "Missing GO tests",
    )
    return {"omark_summaries": len(omark), "cafe_families": len(flags), "go_terms": len(terms)}
