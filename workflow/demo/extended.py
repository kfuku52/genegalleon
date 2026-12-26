"""Additional cases use fresh workspaces and explicitly named reference caches."""

import json
import math
import os
import re
import shutil
from pathlib import Path

from workflow.demo import checks, runner
from workflow.demo.dataset import SOURCE, input_file, read_records, require, sha256, table, write_table

REFERENCES = ("cdskit_models", "jaspar", "pfam", "uniprot_sprot")
WGD = dict(
    genome_evolution_mode="wgd",
    run_wgd_ssd=1,
    wgd_count_bootstrap=0,
    wgd_ks_bootstrap=20,
    wgd_max_states=128,
    wgd_count_rate_model="relaxed",
    wgd_count_family_gamma_shape="none",
    wgd_count_event_fractions="0.5",
    wgd_count_relaxed_hyper_iterations=2000,
)
FAMILY = dict(
    wgd_evidence_dir="/workspace/output/genome_evolution/wgd_ssd",
    cdskit_localize_model="targeting5-v1",
    cdskit_localize_no_model_download=1,
    cdskit_localize_organism_group="plant",
    uniprot_annotation_method="mmseqs2",
    pgls_methods="all",
    native_ou_max_shifts=1,
    csubst_max_arity=2,
    radte_uncertainty="laplace",
    radte_species_intervals_tsv="none",
    rsc_predictors="is_carnivorous",
    rsc_responses="tissue1",
)


def prepare_counts(src, ws):
    species = sorted(json.loads((src / "recipe.json").read_text())["species"])
    require(len(species) == 7, "The synthetic WGD case requires seven species")
    # Small independent copy-number panel. The first three families have
    # several duplicated species, the rest have isolated terminal gains.
    duplicated = [(0, 1, 2, 6), (1, 2, 5), (1, 2, 4), (3,), (2,), (1,), (0, 6), (5,), (4,), (3,), (2,), (1,)]
    target = ws / "output/orthofinder/Orthogroups"
    counts = []
    groups = []
    for i, pattern in enumerate(duplicated):
        ns = [1 + int(j in pattern) for j in range(len(species))]
        name = f"OG{i:03}"
        counts.append([name, *ns, sum(ns)])
        groups.append(
            [name, *[", ".join(f"{sp}_g{i}c{n}" for n in range(nc)) for sp, nc in zip(species, ns, strict=True)]]
        )
    write_table(target / "Orthogroups.GeneCount.tsv", ["Orthogroup", *species, "Total"], counts)
    write_table(target / "Orthogroups.tsv", ["Orthogroup", *species], groups)
    tree = ws / "output/species_tree/species_tree_summary/undated_species_tree.nwk"
    tree.parent.mkdir(parents=True)
    shutil.copyfile(src / "truth/dated_species_tree.nwk", tree)
    (ws / "input").mkdir()


def flags(rows, stage, enabled):
    return {r["run_flag"]: int(enabled) for r in rows if r["entrypoint"] == stage and r["run_flag"]}


def prepare_case(src, ws):
    for sub in ("input", "truth"):
        shutil.copytree(src / sub, ws / sub, dirs_exist_ok=True)
    shutil.copyfile(src / "recipe.json", ws / "recipe.json")
    runner.prepare_taxonomy(ws)
    runner.prepare_traits(ws)


def enabled_extensions(rows, stage, options):
    for row in rows:
        if row["entrypoint"] == stage and row["planned_suite"] == "extended" and options.get(row["run_flag"]) == 1:
            yield row


def run_case(ws, stage, options, config, rows, report, cpus):
    result = {"status": "failed"}
    report["extended"][ws.name + "/" + stage] = result
    # If execution or a later output assertion fails, distinguish the attempt
    # from a case that was never started. Only complete() can award a pass.
    for row in enabled_extensions(rows, stage, options):
        if row.get("result") != "passed":
            row["result"] = "failed"
    runner.run_step(ws, stage, config, rows, report["runtime"], result, cpus, options)
    return result


def complete(result, rows, stage, options):
    result["status"] = "passed"
    for row in enabled_extensions(rows, stage, options):
        row["result"] = "passed"


def check_wgd(ws):
    out = ws / "output/genome_evolution/wgd_ssd"
    require(len(table(out / "counts.tsv")) == 12 and table(out / "count_candidates.tsv"), "Incomplete WGD scan")
    require(
        json.loads((out / "summary.json").read_text())["candidate_model"] == "native_gene_count", "Unexpected WGD model"
    )
    checks.pdf(out / "wgd_count_scan.pdf")


def check_family(ws, options):
    out = ws / "output/query2family"
    alias = dict(
        extract_query_fasta="query_fasta",
        extract_primary_fasta="primary_fasta",
        collect_gff_info="gff_info",
        rps_blast="rpsblast",
        cdskit_trim="clipkit",
        generate_expression_matrix="expression_matrix",
        extract_promoter_fasta="promoter_fasta",
        mapdnds_parameter_estimation="mapdnds_parameter",
        native_ou="ou_native",
        summary="summary_statistics",
    )
    names = {alias.get(k[4:], k[4:]) for k, v in options.items() if k.startswith("run_") and v == 1}
    names.add("generax_ufboot")
    for name in names:
        checks.family_artifacts(out, "YABBY", name)
    checks.pdf(out / "tree_plot/YABBY_tree_plot.pdf")
    branches = checks.indexed(out / "stat_branch/YABBY_stat.branch.tsv", "branch_id")
    mapped = checks.indexed(out / "mapdnds_branch/YABBY_mapdNdS.tsv", "branch_id")
    require(
        len(mapped) == len(branches) - 1 and all(branches[k]["node_name"] == r["node_name"] for k, r in mapped.items()),
        "Full-family branch correspondence",
    )
    return dict(producers=len(names), mapped_branches=len(mapped))


def check_taxonomy(ws):
    records = checks.indexed(ws / "output/species_taxonomy/species_taxonomy.tsv", "species")
    species = json.loads((ws / "recipe.json").read_text())["species"]
    require(
        records.keys() == species.keys() and all(r["resolution_status"] == "resolved" for r in records.values()),
        "Unresolved demo taxonomy",
    )


def check_annotation(ws):
    sp = sorted(json.loads((ws / "recipe.json").read_text())["species"])[0]
    out = ws / "output"
    records = checks.indexed(out / f"species_cds_uniprot_annotation/{sp}_uniprot.tsv", "gene_id")
    predictions = checks.indexed(out / f"species_cds_cdskit_localize/{sp}_cdskit_localize.tsv", "seq_id")
    stats = checks.lengths(out / f"species_cds_fx2tab/{sp}_fx2tab_cds.tsv")
    require(records.keys() == predictions.keys() == stats.keys(), "Annotation IDs do not match the CDS")
    require(any(r["sprot_best"] for r in records.values()), "No Swiss-Prot hits")
    require(
        all(r["predicted_class"] and 0 <= float(r["p_noTP"]) <= 1 for r in predictions.values()), "Invalid localization"
    )
    checks.pdf(out / f"species_genome_scaffold_histogram/{sp}_scaffold_histogram.pdf")
    return dict(species=sp, genes=len(stats))


def annotation(folder, config, rows, report, args):
    stage = "genome_annotation"
    ws = folder / "annotation"
    prepare_case(folder / "workspace", ws)
    for name in ("uniprot_sprot", "cdskit_models"):
        shutil.copytree(args.resources / name, ws / "downloads" / name)
    options = dict(
        run_cdskit_localize=1,
        run_uniprot_annotation=1,
        run_scaffold_histogram=1,
        **{k: v for k, v in FAMILY.items() if k.startswith(("cdskit_", "uniprot_"))},
    )
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    require(
        {"cdskit localize", "UniProt annotation (mmseqs2)", "scaffold size histogram"} <= set(result["executed"]),
        "Missing annotation stage",
    )
    result["results"] = check_annotation(ws)
    complete(result, rows, stage, options)


def orthogroups(folder, config, rows, report, args):
    src = folder / "workspace"
    ws = folder / "orthogroups"
    for name in ("input", "truth"):
        shutil.copytree(src / name, ws / name)
    shutil.copyfile(src / "recipe.json", ws / "recipe.json")
    runner.prepare_taxonomy(ws)
    shutil.copytree(args.resources / "uniprot_sprot", ws / "downloads/uniprot_sprot")
    # Select the sole expanded group, then process every selected family.
    options = dict(
        run_og_selection=1,
        run_single_copy_ortholog_decay_plot=1,
        run_orthogroup_method_comparison=1,
        run_species_taxonomy=1,
        orthogroup_table="OG",
        remove_unannotated_orthogroups="no",
        min_num_gene=8,
        orthogroup_decay_replicates=10,
    )
    stage = "genome_evolution"
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    check_taxonomy(ws)
    out = ws / "output"
    for producer in ("orthogroup_selection", "orthogroup_method_comparison", "single_copy_ortholog_decay"):
        record = json.loads((out / f"artifact_provenance/genome_evolution/{producer}.json").read_text())
        require(record["outputs"], f"No output for {producer}")
    selected = table(out / "orthofinder/Orthogroups_filtered/Orthogroups.GeneCount.selected.tsv")
    require(len(selected) == 1 and int(selected[0]["Total"]) == 8, "Expected one expanded orthogroup")
    name = selected[0]["Orthogroup"]
    result["family"] = name
    complete(result, rows, stage, options)
    runner.prepare_traits(ws)
    stage = "gene_evolution"
    options = dict(mode_gene_evolution="orthogroup", run_extract_query_fasta=0, run_query_blast=0)
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    for step in ("primary_fasta", "mafft", "clipkit", "iqtree", "mapdnds", "summary_statistics", "tree_plot"):
        checks.family_artifacts(out / "orthogroup", name, step)
    complete(result, rows, stage, options)
    stage = "gene_summary"
    options = dict(gene_family_source="orthogroup", run_species_taxonomy=1)
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    check_taxonomy(ws)
    require("Species taxonomy" in result["executed"], "Taxonomy stage not executed")
    copies = table(out / "gene_summary/orthogroup/orthogroup_copy_number.tsv")
    require(sum(int(r[name]) for r in copies) == 8, "Orthogroup summary copy counts")
    checks.database(out / "orthogroup", name)
    complete(result, rows, stage, options)


def check_markers(ws, species, *, strict=False):
    out = ws / "output"
    for sp in species:
        for kind, ext in (("full", "tsv"), ("short", "txt")):
            path = out / f"species_cds_busco_{kind}/{sp}.busco.{kind}.{ext}"
            require(path.stat().st_size > 0, f"Missing BUSCO results for {sp}")
    tree = out / "species_tree"
    summary = checks.indexed(tree / "busco_summary_table/busco_summary.tsv", "busco_id")
    groups = {}
    for path in (tree / "single_copy_cds_fasta").glob("*.cds.fa.gz"):
        name = path.name.removesuffix(".cds.fa.gz")
        expected = {sp for sp in species if summary[name][sp] != "-" and "," not in summary[name][sp]}
        sequences = read_records(path)
        require(
            expected == sequences.keys() and all(seq and len(seq) % 3 == 0 for _, seq in sequences.values()),
            f"Invalid marker {name}",
        )
        groups[name] = len(expected)
    selection = all if strict else any
    require(
        groups
        and set(groups)
        == {k for k, r in summary.items() if selection(r[sp] != "-" and "," not in r[sp] for sp in species)},
        "Incomplete marker set",
    )
    return dict(species=len(species), markers=len(groups), all_species=sum(n == len(species) for n in groups.values()))


def check_species_trees(ws, species):
    root = ws / "output/species_tree"
    results = check_markers(ws, species, strict=True)
    for ext in ("cds", "pep"):
        path = root / f"concatenated_alignment/concat.{ext}.trimal.fa.gz"
        alignment = read_records(path)
        lengths = {len(seq) for _, seq in alignment.values()}
        require(set(species) == alignment.keys() and len(lengths) == 1 and min(lengths) > 0, f"Invalid {ext} alignment")
        results[ext + "_sites"] = min(lengths)
    require(results["cds_sites"] == 3 * results["pep_sites"], "Concatenated translation length")

    def check_tips(path):
        leaves = re.findall(r"[(,]\s*([A-Z][a-z]+_[a-z]+)(?=[:,)])", path.read_text())
        require(sorted(leaves) == sorted(species), f"Wrong species in {path}")

    for kind in ("pep", "dna"):
        check_tips(root / f"concatenated_iqtree_{kind}/concat.{kind}.rooted.nwk")
        genes = list((root / f"single_copy_iqtree_{kind}").glob("*.nwk"))
        require(len(genes) == results["markers"], "Missing individual gene tree")
        for path in genes:
            check_tips(path)
        check_tips(root / f"single_copy_astral_{kind}/single_copy.astral.{kind}.optimized.nwk")
    check_tips(root / "species_tree_summary/undated_species_tree.nwk")
    for name in ("species_trees", "busco_cds"):
        checks.pdf(root / f"species_tree_summary/{name}.pdf")
    return results


def markers(folder, config, rows, report, args):
    # Real BUSCO needs the original, larger CDS collection and a separately
    # installed lineage. Nothing from the working project is modified.
    ws = folder / "markers"
    src = folder / "workspace"
    species = json.loads((src / "recipe.json").read_text())["species"]
    target = ws / "input/species_cds"
    target.mkdir(parents=True)
    for name, spec in species.items():
        path = input_file(SOURCE, "species_cds", name)
        require(sha256(path) == spec["source"]["species_cds"], f"Wrong marker input: {name}")
        shutil.copyfile(path, target / path.name)
    shutil.copytree(src / "truth", ws / "truth")
    runner.prepare_taxonomy(ws)
    cache = "busco_downloads"
    shutil.copytree(args.resources / cache, ws / "downloads" / cache)
    stage = "genome_evolution"
    options = {
        **flags(rows, stage, 0),
        "run_species_busco": 1,
        "run_build_species_busco_summary": 1,
        "run_extract_species_tree_fasta": 1,
        "strictly_single_copy_only": 1,
        "species_tree_rooting": "outgroup,Amborella_trichopoda",
        "run_individual_mafft": 1,
        "run_individual_trimal": 1,
        "run_concat_alignment": 1,
        "run_concat_iqtree_dna": 1,
        "run_concat_iqtree_protein": 1,
        "run_individual_iqtree_dna": 1,
        "run_individual_iqtree_pep": 1,
        "run_astral_dna": 1,
        "run_astral_pep": 1,
        "run_plot_species_trees": 1,
        "species_tree_output_storage": "files",
    }
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    result["results"] = check_species_trees(ws, species)
    complete(result, rows, stage, options)


def _case_string(value, field):
    require(isinstance(value, str) and value.strip() and "\0" not in value, f"{field}: expected a nonempty string")
    return value


def _check_file_path(value, field):
    # Check the spelling only. Resolve against the current fixture just before copying.
    path = Path(os.path.normpath(_case_string(value, field)))
    require(
        path.name and not path.is_absolute() and ".." not in path.parts,
        f"{field}: expected a relative file path inside the workspace",
    )


def _validate_evidence(evidence, field):
    require(isinstance(evidence, dict), f"{field}: expected an evidence object")
    _check_file_path(evidence.get("output"), f"{field}.output")
    require("stage" in evidence or "producer" in evidence, f"{field}: expected stage or producer")
    if "stage" in evidence:
        _case_string(evidence["stage"], f"{field}.stage")
    if "producer" in evidence:
        _check_file_path(evidence["producer"], f"{field}.producer")
    if "rows" in evidence:
        count = evidence["rows"]
        require(type(count) is int and count >= 0, f"{field}.rows: expected a nonnegative integer")
    if "sha256" in evidence:
        digest = evidence["sha256"]
        require(
            isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest),
            f"{field}.sha256: expected 64 lowercase hexadecimal digits",
        )


def load_cases(path, config, rows):
    """Read the entire plan before doing any work. Fixtures can still change before copying."""
    try:
        cases = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError(f"Cannot read --cases JSON file {path}: {exc}") from exc
    require(isinstance(cases, list) and cases, f"{path}: expected a nonempty list of extended cases")
    prepared = []
    for i, case in enumerate(cases, 1):
        where = f"{path}: case {i}"
        require(isinstance(case, dict), f"{where}: expected an object")
        stage = _case_string(case.get("entrypoint"), f"{where}.entrypoint")
        name = f"gg_{stage}_entrypoint.sh"
        require(stage in runner.SETTINGS and name in config, f"{where}.entrypoint: unknown entrypoint {stage!r}")
        source = path.parent / _case_string(case.get("workspace"), f"{where}.workspace")
        try:
            require(source.is_dir(), f"{where}.workspace: expected an existing directory at {source}")
        except OSError as exc:
            raise ValueError(f"{where}.workspace: {exc}") from exc

        options = flags(rows, stage, 0)
        settings = case.get("settings", {})
        require(isinstance(settings, dict), f"{where}.settings: expected an object")
        for key, value in settings.items():
            field = f"{where}.settings.{key}"
            require(key not in options, f"{field}: use expect to enable run flags")
            require(key in config[name]["editable_parameters"], f"{field}: unknown setting for {stage}")
            require(
                (isinstance(value, str) and "\0" not in value)
                or isinstance(value, int)
                or (isinstance(value, float) and math.isfinite(value)),
                f"{field}: expected a string, number or boolean",
            )
        expect = case.get("expect")
        require(isinstance(expect, dict) and expect, f"{where}.expect: expected a nonempty object")
        for flag, evidence in expect.items():
            field = f"{where}.expect.{flag}"
            require(flag in options, f"{field}: unknown flag for {stage}")
            _validate_evidence(evidence, field)
            options[flag] = 1
        options.update(settings)
        prepared.append((stage, source, options, expect))
    return prepared


def run_extended(folder, config, rows, report, args, *, cases=None):
    if args.cases and cases is None:
        cases = load_cases(args.cases, config, rows)
    report["extended"] = {}
    ws = folder / "family"
    src = folder / "workspace"
    # Recreate just the pristine file set. The main workspace now also
    # contains formatted inputs and published results.
    taxonomy = folder / "input-taxonomy"
    for path in json.loads((src / "manifest.json").read_text()):
        destination = taxonomy / path
        destination.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src / path, destination)
    runner.prepare_taxonomy(taxonomy)
    options = dict(run_species_taxonomy=1)
    result = run_case(taxonomy, "input_generation", options, config, rows, report, args.cpus)
    check_taxonomy(taxonomy)
    complete(result, rows, "input_generation", options)
    prepare_counts(src, ws)
    stage = "genome_evolution"
    options = {**flags(rows, stage, 0), **WGD}
    result = run_case(ws, stage, options, config, rows, report, args.cpus)
    check_wgd(ws)
    complete(result, rows, stage, options)
    if args.resources and all((args.resources / name).is_dir() for name in REFERENCES):
        prepare_case(src, ws)
        for name in REFERENCES:
            shutil.copytree(args.resources / name, ws / "downloads" / name)
        stage = "gene_evolution"
        options = {**flags(rows, stage, 1), **FAMILY}
        result = run_case(ws, stage, options, config, rows, report, args.cpus)
        result["results"] = check_family(ws, options)
        complete(result, rows, stage, options)
        stage = "gene_summary"
        options = dict(run_csubst_scan_aa_change_summary=1, run_species_taxonomy=1)
        result = run_case(ws, stage, options, config, rows, report, args.cpus)
        check_taxonomy(ws)
        require({"Species taxonomy", "CSUBST scan summary"} <= set(result["executed"]), "Missing summary stage")
        changes = table(
            ws / "output/gene_summary/query2family/query2family_csubst_aa_change_all_candidates_summary.tsv"
        )
        require(
            all(r["orthogroup"] == "YABBY" and int(r["support_unit_count"]) >= 1 for r in changes),
            "Invalid CSUBST candidates",
        )
        result["results"] = checks.gene_summary(ws, json.loads((ws / "recipe.json").read_text()))
        result["results"]["candidates"] = len(changes)
        complete(result, rows, stage, options)
    else:
        report["missing_references"] = [
            name for name in REFERENCES if not args.resources or not (args.resources / name).is_dir()
        ]
        for row in rows:
            if row["entrypoint"] == "gene_evolution" and row["planned_suite"] == "extended":
                row["result"] = "missing_references"
    if args.resources and (args.resources / "uniprot_sprot").is_dir():
        if (args.resources / "cdskit_models").is_dir():
            annotation(folder, config, rows, report, args)
        orthogroups(folder, config, rows, report, args)
    if args.resources and (args.resources / "busco_downloads/lineages/embryophyta_odb12").is_dir():
        markers(folder, config, rows, report, args)
    if args.cases:
        run_additional_cases(folder, config, rows, report, args, cases=cases)
    missing = [r for r in rows if r["planned_suite"] == "extended" and r.get("result") != "passed"]
    if missing:
        report["status"] = "incomplete"
        raise RuntimeError(f"{len(missing)} flags still unverified. See {folder}/coverage.tsv")


def run_additional_cases(folder, config, rows, report, args, *, cases=None):
    """Run site-supplied fixtures with declared per-flag evidence in fresh copies."""
    if cases is None:
        cases = load_cases(args.cases, config, rows)
    for i, (stage, source, options, expect) in enumerate(cases):
        source = source.resolve()
        ws = folder / f"case-{i:03}"
        require(source.is_dir() and not folder.is_relative_to(source), "Invalid fixture directory")
        require(not any(p.is_symlink() for p in source.rglob("*")), "Case fixtures cannot contain links")
        for evidence in expect.values():
            path = source / evidence["output"]
            require(
                path.resolve().is_relative_to(source) and not path.exists(), "Expected a new output in the workspace"
            )
            if "producer" in evidence:
                meta = source / evidence["producer"]
                require(meta.resolve().is_relative_to(source) and not meta.exists(), "Expected new provenance")
        shutil.copytree(source, ws)
        result = run_case(ws, stage, options, config, rows, report, args.cpus)
        result["outputs"] = {}
        for flag, evidence in expect.items():
            path = ws / evidence["output"]
            require(
                path.resolve().is_relative_to(ws) and path.is_file() and path.stat().st_size > 0,
                f"Missing output for {flag}",
            )
            if "stage" in evidence:
                require(evidence["stage"] in result["executed"], f"Stage skipped for {flag}")
            digest = sha256(path)
            if "producer" in evidence:
                meta = ws / evidence["producer"]
                require(meta.resolve().is_relative_to(ws), "Provenance outside workspace")
                record = json.loads(meta.read_text())
                require(any(item["sha256"] == digest for item in record["outputs"]), f"Provenance mismatch for {flag}")
            if "sha256" in evidence:
                require(digest == evidence["sha256"], f"Content mismatch for {flag}")
            if "rows" in evidence:
                require(len(table(path)) == evidence["rows"], f"Row count mismatch for {flag}")
            result["outputs"][flag] = digest
        complete(result, rows, stage, options)
