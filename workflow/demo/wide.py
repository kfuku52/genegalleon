"""Bounded offline integration run using only the simulated plant dataset."""

import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from zipfile import ZipFile

from workflow.demo import blocks, checks, comparative, dataset, extended, rescue, runner
from workflow.demo import quality as controls
from workflow.demo.dataset import require


def build_references(ws, runtime):
    mounts = [f"{ws}:/workspace", f"{runner.ROOT}/workflow/demo:/demo:ro"]
    if "GG_CONTAINER_DOCKER_IMAGE" in runtime:
        cmd = [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--pull",
            "never",
            "--cpus",
            "1",
            "--user",
            f"{os.getuid()}:{os.getgid()}",
            "-v",
            mounts[0],
            "-v",
            mounts[1],
            "-w",
            "/workspace",
            runtime["GG_CONTAINER_DOCKER_IMAGE"],
        ]
    else:
        cmd = [
            shutil.which("apptainer") or shutil.which("singularity"),
            "exec",
            "--bind",
            mounts[0],
            "--bind",
            mounts[1],
            "--pwd",
            "/workspace",
            runtime["gg_container_image_path"],
        ]
    subprocess.run(cmd + ["bash", "-c", "export PATH=/opt/conda/bin:$PATH; python /demo/profiles.py"], check=True)


def input_options(ws):
    dest = ws / "input/input_generation"
    dataset.write_table(
        dest / "trait_plan.tsv",
        ["database", "source_column", "output_trait", "value_type", "aggregation"],
        [["demo", "simulated_trait", "simulated_trait", "numeric", "mean"]],
    )
    dataset.write_table(
        dest / "trait_database_sources.tsv",
        ["database", "acquisition_mode", "uri", "species_column", "delimiter"],
        [["demo", "bulk", "/workspace/truth/species_trait.tsv", "species", "tsv"]],
    )
    return dict(
        run_species_taxonomy=1,
        run_generate_species_trait=1,
        species_trait_output="/workspace/output/demo_traits.tsv",
        run_multispecies_summary=1,
        run_species_busco=1,
        species_busco_mode="proteins",
    )


def tree_options(ws, species, rows):
    options = {
        r["run_flag"]: 1
        for r in rows
        if r["entrypoint"] == "genome_evolution"
        and r["scenario"] in ("markers", "multicopy")
        and r["run_flag"] != "run_species_busco"
    }
    dataset.write_table(
        ws / "input/folds.tsv", ["leaf_name", "fold"], [(sp, str(i + 1)) for i, sp in enumerate(species)]
    )
    options.update(
        **comparative.prepare(ws, species),
        run_species_taxonomy=1,
        run_orthogroup_method_comparison=1,
        run_single_copy_ortholog_decay_plot=1,
        strictly_single_copy_only=1,
        species_tree_rooting="outgroup,Amborella_trichopoda",
        species_tree_output_storage="files",
        grampa_h1="Arabidopsis_thaliana",
        orthogroup_decay_replicates=10,
        orthogroup_table="OG",
        run_constrained_tree=1,
        run_plot_constrained_tree=1,
        timetree_constraint=0,
        mcmctree_divergence_time_constraints_str="Amborella_trichopoda,Oryza_sativa,90,110",
        run_mcmctree1=1,
        run_mcmctree2=1,
        run_convert_tree_format=1,
        run_plot_mcmctreer=1,
        mcmc_burnin=2000,
        mcmc_sampfreq=10,
        mcmc_nsample=12000,
        mcmc_max_generations=200000,
        run_mcmctree_calibration_diagnostics=1,
        run_og_selection=1,
        min_num_gene=4,
        remove_unannotated_orthogroups="no",
        run_orthogroup_copy_number_trait_pgls=1,
        run_copy_number_quality_diagnostics=1,
        run_orthogroup_copy_number_trait_selection=1,
        orthogroup_copy_number_trait="simulated_trait",
        orthogroup_copy_number_trait_selection_folds="/workspace/input/folds.tsv",
    )
    return options


def summary_options(ws, species):
    # Bind simulated annotations to the actual query catalogue and trial inputs.
    contract = dataset.sha256(ws / "truth/loci.tsv")
    base = {"gene_model_contract_sha256": contract, "family_catalog_sha256": sha256(b'["YABBY"]').hexdigest()}
    demo = ws / "demo"
    dataset.write(
        demo / "method.json", json.dumps({"gene_model_contract_sha256": contract, "default": {"program": "GeneRax"}})
    )
    dataset.write(demo / "branches.json", json.dumps([{"branch_id": sp, "descendants": [sp]} for sp in species]))
    dataset.write(
        demo / "reconciliation.json",
        json.dumps(
            dict(
                base,
                schema="reconciliation_summary_v1",
                require_complete_reconciliation=True,
                inputs={"branches": {"path": "branches.json", "sha256": dataset.sha256(demo / "branches.json")}},
            )
        ),
    )
    sources = []
    queries = sorted(checks.queries(ws))
    for sp in species:
        path = demo / (sp + ".tsv")
        dataset.write_table(
            path,
            ["gene_id", "orthogroup", "demo_product"],
            [(k, "YABBY", "Simulated family") for k in queries if k.startswith(sp + "_")],
        )
        sources.append(dict(species=sp, path=path.name, sha256=dataset.sha256(path), product_column="demo_product"))
    dataset.write(demo / "products.json", json.dumps(dict(base, schema="gene_annotation_database_v1", sources=sources)))
    dataset.write_table(
        ws / "output/orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.annotated.tsv",
        ["Orthogroup", "besthit_demo"],
        [["YABBY", "Simulated family"]],
    )
    return dict(
        run_species_taxonomy=1,
        run_csubst_site_convergence_summary=1,
        csubst_site_trait="is_carnivorous",
        run_csubst_scan_aa_change_summary=1,
        run_csubst_scan_candidate_sites=1,
        run_hgt_candidate_summary=1,
        run_hgt_trait_focus=1,
        run_hgt_summary_plots=1,
        gene_family_database_reconciliation=1,
        reconciliation_species_tree="/workspace/truth/dated_species_tree.nwk",
        run_reconciliation_summary=1,
        reconciliation_summary_config="/workspace/demo/reconciliation.json",
        run_gene_annotation_database=1,
        gene_annotation_manifest="/workspace/demo/products.json",
        reconciliation_method_manifest="/workspace/demo/method.json",
    )


def batch(cpus, *jobs):
    """Run ordered CPU lanes. Additional dependencies must precede their consumers."""
    lanes = min(cpus, 1 + max(lane for lane, *_ in jobs))
    tails = [None] * lanes
    futures = {}

    def run(job, budget, previous, dependencies):
        if previous is not None:
            previous.result()
        for dependency in dependencies:
            dependency.result()
        job(budget)

    with ThreadPoolExecutor(max_workers=lanes) as pool:
        for lane, job, *needs in jobs:
            i = lane % lanes
            budget = cpus // lanes + int(i < cpus % lanes)
            deps = [futures[producer] for producer in needs]
            tails[i] = futures[job] = pool.submit(run, job, budget, tails[i], deps)
        for future in futures.values():
            future.result()


def run_wide(folder, config, rows, report, cpus):
    src, family, ann = (folder / name for name in ("workspace", "family", "annotation"))
    recipe = json.loads((src / "recipe.json").read_text())
    species = sorted(recipe["species"])
    require(
        len(species) == 7
        and {"Amborella_trichopoda", "Arabidopsis_thaliana", "Oryza_sativa", "Spinacia_oleracea"} <= set(species)
        and recipe["marker_families"] >= 9
        and recipe["read_species"] == "Amborella_trichopoda",
        "Wide uses the seven-species plant panel with Amborella reads and at least nine marker families",
    )
    build_references(src, report["runtime"])
    attempts = {}
    # No flag is green until its own run, required events and output checks pass.
    for row in rows:
        row["result"] = "not_run"

    def attempt(ws, stage, budget, options, *, case=None, lineage=None, run_rows=rows):
        runtime = dict(report["runtime"])
        if lineage:
            runtime["GG_COMMON_BUSCO_LINEAGE"] = lineage
        result = {"status": "failed", "workspace": str(ws.relative_to(folder))}
        report["steps"][case or stage] = result
        selected = [
            r
            for r in run_rows
            if r["entrypoint"] == stage
            and (not r["run_flag"] or options.get(r["run_flag"], r["planned_suite"] == "demo"))
        ]
        for row in selected:
            attempts.setdefault((stage, row["run_flag"]), []).append(result)
        runner.run_step(ws, stage, config, run_rows, runtime, result, budget, options)
        return result

    def step(ws, stage, budget, options, verify=None, *, case=None, lineage=None):
        result = attempt(ws, stage, budget, options, case=case, lineage=lineage)
        values = {} if case else getattr(checks, stage)(ws, recipe)
        if verify:
            values.update(verify(ws, species) or {})
        result.update(results=values, status="passed")

    def inputs(n):
        step(src, "input_generation", n, input_options(src), check_inputs, lineage="demo_odb12")

    def counts(n):
        extended.prepare_counts(src, family)
        step(
            family,
            "genome_evolution",
            n,
            {**extended.flags(rows, "genome_evolution", 0), **extended.WGD},
            lambda ws, _: extended.check_wgd(ws),
            case="wgd",
        )
        extra("subgenomes", n, blocks.subgenomes(folder / "subgenomes"), blocks.check_subgenomes)

    def extra(case, n, opts, verify, lineage=None):
        step(
            folder / case,
            "genome_evolution",
            n,
            {**extended.flags(rows, "genome_evolution", 0), **opts},
            verify,
            case=case,
            lineage=lineage,
        )

    def regions(n):
        step(src, "fractionation_bias", n, {})
        extra("synteny", n, blocks.synteny(src, folder / "synteny"), blocks.check_synteny)

    repaired = folder / "rescue"

    def recover(n):
        step(
            repaired,
            "input_generation",
            n,
            {**extended.flags(rows, "input_generation", 0), **rescue.prepare(src, repaired)},
            rescue.check,
            case="rescue",
            lineage="reads_odb12",
        )

    def prepare_family(_):
        # Separate the known simulation tree and synthetic WGD panel from the
        # species tree estimated from actual BUSCO hits and OrthoFinder results.
        for ws in (family, ann):
            extended.prepare_case(src, ws)
            for name in (
                "assets",
                "downloads/uniprot_sprot",
                "downloads/busco_downloads",
                "downloads/mmseqs2",
                "downloads/cdskit_models",
            ):
                shutil.copytree(src / name, ws / name)
        for name in ("jaspar", "pfam"):
            shutil.copytree(src / "downloads" / name, family / "downloads" / name)

    def trees(n):
        trees_ws = folder / "trees"
        for name in ("input", "truth", "downloads/uniprot_sprot"):
            shutil.copytree(src / name, trees_ws / name)
        shutil.copyfile(src / "recipe.json", trees_ws / "recipe.json")
        runner.prepare_taxonomy(trees_ws)
        (trees_ws / "input/species_trait").mkdir(exist_ok=True)
        shutil.copyfile(src / "truth/species_trait.tsv", trees_ws / "input/species_trait/species_trait.tsv")
        for kind in ("full", "short"):
            name = "species_cds_busco_" + kind
            shutil.copytree(
                src / "output/input_generation" / name,
                trees_ws / "output" / name,
                ignore=shutil.ignore_patterns("single_copy"),
            )
        step(trees_ws, "genome_evolution", n, tree_options(trees_ws, species, rows), check_trees, lineage="demo_odb12")

    localization = dict(
        run_cdskit_localize=1,
        cdskit_localize_model="/workspace/downloads/cdskit_models/demo.json",
        cdskit_localize_no_model_download=1,
        cdskit_localize_organism_group="plant",
    )

    def genes(n):
        options = dict(
            extended.FAMILY,
            **localization,
            iqtree_search_threads=min(2, n),
            iqtree_followup_threads=min(2, n),
            jaspar_file="demo.txt",
        )
        options.update({r["run_flag"]: 1 for r in rows if r["entrypoint"] == "gene_evolution"})
        step(family, "gene_evolution", n, options, lambda ws, _: check_family(ws, options))
        step(family, "gene_summary", n, summary_options(family, species), check_summary)

    def quality(n):
        controls.reads(ann / "input/species_dnaseq" / recipe["read_species"])
        step(
            ann,
            "genome_annotation",
            n,
            dict(
                run_multispecies_summary=1,
                **localization,
                contamination_removal_rank="family",
                run_genome_mmseqs2taxonomy=1,
                run_cds_mmseqs2taxonomy=1,
                run_cds_contamination_removal=1,
                run_genome_contamination_removal=1,
                run_scaffold_taxonomy=1,
                run_smudgeplot=1,
                run_genomescope=1,
                run_annotation=1,
                run_scaffold_histogram=1,
                run_busco_cds=1,
                run_busco_genome=1,
                run_uniprot_annotation=1,
            ),
            check_annotation,
            lineage="reads_odb12",
        )
        step(
            family,
            "transcriptome_generation",
            n,
            dict(
                contamination_removal_rank="family",
                run_longestcds_mmseqs2taxonomy=1,
                run_longestcds_contamination_removal=1,
                run_busco_contamination_removed_longest_cds=1,
                run_multispecies_summary=1,
                run_busco_isoforms=1,
                run_busco_longest_cds=1,
            ),
            check_transcripts,
            lineage="reads_odb12",
        )

    def quantify(n):
        step(
            repaired,
            "genome_annotation",
            n,
            {**extended.flags(rows, "genome_annotation", 0), **rescue.quantification(repaired, family)},
            rescue.check_quantification,
            case="quantification",
            lineage="reads_odb12",
        )

    def additional(n):
        # Run the independent self comparison with its own event contract.
        root = folder / "self"
        ws = root / "fractionation"
        blocks.self_comparison(src, ws)
        self_rows = [
            dict(r, required_stage="LOCUSKIT self-synteny retention for Query_species (1:1)")
            for r in rows
            if r["entrypoint"] == "fractionation_bias"
        ]
        record = attempt(root, "fractionation_bias", n, {}, case="self_comparison", run_rows=self_rows)
        step(
            ws,
            "genome_evolution",
            n,
            {**extended.flags(rows, "genome_evolution", 0), "run_self_fractionation_bias": 1},
            blocks.check_self,
            case="self_summary",
        )
        record["status"] = "passed"

        # A separate two-species run checks the native transcriptome-mode
        # BUSCO path. Protein-mode input hits are not interchangeable here.
        cds = folder / "cds"
        shutil.copytree(src / "downloads/busco_downloads", cds / "downloads/busco_downloads")
        dest = cds / "input/species_cds"
        dest.mkdir(parents=True)
        for sp in species[:2]:
            shutil.copyfile(src / f"input/species_cds/{sp}_cds.fa.gz", dest / f"{sp}_cds.fa.gz")
        extra("cds", n, dict(genome_evolution_mode="species_tree", run_species_busco=1), check_cds, "reads_odb12")

        plot = folder / "jcvi"
        blocks.jcvi(plot, recipe)
        step(
            plot,
            "genome_annotation",
            n,
            {
                **extended.flags(rows, "genome_annotation", 0),
                "run_genome_fx2tab": 1,
                "run_jcvi_dotplot": 1,
                "run_paralog_ks": 1,
            },
            blocks.check_dotplot,
            case="jcvi",
        )

    def progress(n):
        step(family, "progress_summary", n, {})

    # Start tree inference as soon as measured BUSCO hits are available.
    # Only quantification consumes both the refined reference and RNA metadata.
    try:
        batch(
            cpus,
            (0, inputs),
            (1, counts),
            (2, regions),
            (3, recover),
            (0, trees),
            (1, prepare_family, inputs),
            (1, genes),
            (2, quality, prepare_family),
            (3, additional, inputs),
            (2, quantify, recover),
            (1, progress, quality),
        )
    finally:
        # The same flag may participate in multiple independent scenarios.
        for row in rows:
            observed = attempts.get((row["entrypoint"], row["run_flag"]))
            if observed:
                row["result"] = "passed" if all(r["status"] == "passed" for r in observed) else "failed"


def check_inputs(ws, species):
    extended.check_taxonomy(ws)
    out = ws / "output"
    observed = checks.indexed(out / "demo_traits.tsv", "species")
    expected = checks.indexed(ws / "truth/species_trait.tsv", "species")
    require(
        observed.keys() == expected.keys()
        and all(float(observed[k]["simulated_trait"]) == float(expected[k]["simulated_trait"]) for k in species),
        "Incorrect local trait import",
    )
    summary = checks.indexed(out / "input_generation/annotation_summary/annotation_summary.tsv", "Species")
    for sp in species:
        row = summary[sp.replace("_", " ")]
        dup = int(sp == "Arabidopsis_thaliana")
        loss = int(sp == "Amborella_trichopoda")
        require(
            row["busco_cds_lineage"] == "demo_odb12"
            and [int(row["busco_cds_" + s]) for s in ("single", "duplicated", "missing", "total")]
            == [2 - dup - loss, dup, loss, 2],
            f"Unexpected marker assignments for {sp}",
        )
    return {"traits": len(observed), "profiles": 2}


def check_hits(path):
    hits = [line.split("\t")[:2] for line in path.read_text().splitlines() if line and not line.startswith("#")]
    require(
        sorted(hits) == [["1at3193", "Complete"], ["2at3193", "Complete"]], f"Expected two complete markers in {path}"
    )


def check_cds(ws, species):
    for sp in species[:2]:
        check_hits(ws / f"output/species_cds_busco_full/{sp}.busco.full.tsv")
    return {"species": 2}


def check_annotation(ws, species):
    extended.check_annotation(ws)
    sp = species[0]
    out = ws / "output"
    for kind in ("cds", "genome"):
        check_hits(out / f"species_{kind}_busco_full/{sp}_busco.full.tsv")
    row = checks.indexed(out / "annotation_summary/annotation_raw_counts.tsv", "label")[sp.replace("_", " ")]
    require(
        int(row["num_sprot"]) == int(row["num_gene"]) == len(checks.expected_cds(ws, sp)) and row["num_busco"] == "2",
        "Incorrect merged annotation counts",
    )
    return controls.annotation(ws, sp, int(row["num_gene"]))


def check_transcripts(ws, species):
    out = ws / "output/transcriptome_assembly"
    recipe = json.loads((ws / "recipe.json").read_text())
    sp = recipe["read_species"]
    for kind in ("cdna_isoforms", "longest_cds"):
        check_hits(out / f"busco_full_{kind}/{sp}_busco.full.tsv")
    checks.pdf(out / "annotation_summary/assembly_stat_summary.pdf")
    require(len(dataset.table(out / "annotation_summary/busco_table.tsv")) == 2, "Missing transcript markers")
    check_hits(out / f"busco_full_longest_cds_contamination_removal/{sp}_busco.full.tsv")
    count = recipe["marker_families"]
    removed = controls.filtered(out, "longest_cds", count)
    reference = dataset.read_records(ws / f"assets/{sp}.cds.fa")["Marker02"][1]
    transcripts = dataset.read_records(out / f"longest_cds_transcript/{sp}_longestCDS.transcript.fa.gz")
    middle = reference[len(reference) // 2 - 40 : len(reference) // 2 + 40]
    observed = {
        k.split("-i")[0] for k, (_, seq) in transcripts.items() if middle in seq or dataset.reverse(middle) in seq
    }
    require(observed == {removed["excluded"]}, "Wrong transcript removed")
    return dict(longest_cds=removed, complete_after_removal=2)


def check_trees(ws, species):
    extended.check_taxonomy(ws)
    results = extended.check_species_trees(ws, species)
    results.update(comparative.check(ws, species))
    root = ws / "output/species_tree"
    status = json.loads((root / "species_tree_summary/dated_species_tree.nwk.convergence.json").read_text())
    require(status["state"] == "passed" and status["completed_chains"] == 4, "Dated tree did not converge")
    checks.pdf(root / "species_tree_summary/dated_species_tree.pdf")
    (diagnostic,) = (root / "mcmctree_calibration_diagnostics").glob("*/status.json")
    results["calibration_diagnostics"] = json.loads(diagnostic.read_text())["status"]
    require(
        results["calibration_diagnostics"] == "diagnostics_pass" and dataset.table(diagnostic.parent / "summary.tsv"),
        "Missing calibration diagnostics",
    )
    out = ws / "output/genome_evolution"
    for kind in ("dna", "pep"):
        for label in ("pp1", "pp2", "pp3", "q1", "q2", "q3", "f1", "f2", "f3", "optimized"):
            checks.pdf(root / f"single_copy_astral_{kind}/single_copy.astral.{kind}.{label}.pdf")
        rows = dataset.table(out / f"grampa_busco_{kind}/grampa_summary.tsv")
        require(
            {r["file_name"] for r in rows} == {"1at3193.busco.root.nwk", "2at3193.busco.root.nwk"},
            "Missing reconciled marker trees",
        )
    for name in (
        "trait_selection/trait_0001.cv.tsv",
        "quality_diagnostics/busco_quality.tsv",
        "trait_pgls/orthogroup_copy_number_trait_pgls.tsv",
    ):
        require(dataset.table(out / "orthogroup_copy_number" / name), f"Missing {name}")
    return results


def check_family(ws, options):
    results = extended.check_family(ws, options)
    out = ws / "output/query2family"
    profile = dataset.table(out / "rpsblast/YABBY_rpsblast.tsv")
    require(any(r["sacc"] == "CDD:90000001" for r in profile), "Missing simulated domain hit")
    matches = dataset.table(out / "uniprot_annotation/YABBY_uniprot.tsv")
    require(any(r["sprot_best"].startswith("DEMO") for r in matches), "Missing simulated protein hit")
    with (out / "fimo/YABBY_fimo.tsv").open() as stream:
        require(any(line.startswith("demo01\t") for line in stream), "Missing simulated promoter hit")
    predictions = checks.indexed(out / "cdskit_localize/YABBY_cdskit_localize.tsv", "seq_id")
    require(
        predictions.keys() == set(checks.queries(ws)) and all(r["predicted_class"] for r in predictions.values()),
        "Family localization predictions do not match queries",
    )
    results["localizations"] = len(predictions)
    results["profile_hits"] = len(profile)
    return results


def check_summary(ws, species):
    extended.check_taxonomy(ws)
    out = ws / "output/gene_summary/query2family"
    require(dataset.table(out / "reconciliation/branch_summary.tsv"), "Missing reconciliation summary")
    for suffix in ("gene_annotation_database", "reconciliation_summary", "csubst_aa_change_summary"):
        record = json.loads((out / f"artifact_provenance/query2family.{suffix}.json").read_text())
        require(record["outputs"], f"Missing {suffix} outputs")
    (manifest,) = out.glob("*candidate_sites_*_manifest.tsv")
    require("support_bh_candidate_count" in manifest.read_text().splitlines()[0], "Missing CSUBST candidate manifest")
    hgt = ws / "output/query2family_hgt"
    checks.pdf(hgt / "plots/hgt_branch_overview.pdf")
    require((hgt / "hgt_gene_candidates.tsv").stat().st_size > 0, "Missing transfer candidate table")
    with ZipFile(hgt / "trait_focus.zip") as archive:
        require(archive.read("trait_focus/trait_selection.tsv"), "Missing trait focus")
    (path,) = (ws / "output/query2family_csubst_site").glob("csubst_site_is_carnivorous_*.zip")
    with ZipFile(path) as archive:
        require(
            archive.read(path.stem + ".txt").strip() == b"No analyzable branch combinations.",
            "Unexpected CSUBST site summary",
        )
