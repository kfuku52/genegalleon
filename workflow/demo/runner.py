"""Drive the real scheduler-neutral wrappers in a private workspace."""

import csv
import json
import os
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from workflow.demo import checks
from workflow.demo.dataset import HERE, require

ROOT = HERE.parents[1]
SETTINGS = {
    "input_generation": dict(
        provider="local",
        download_manifest="/workspace/input/input_generation/local.tsv",
        strict=1,
        require_cds=1,
        require_gff=1,
        require_genome=1,
        **{f"species_{k}_dir": f"/workspace/input/species_{k}" for k in ("cds", "gff", "genome")},
    ),
    "transcriptome_generation": dict(
        mode_transcriptome_assembly="fastq",
        assembly_method="rnaSPAdes",
        amalgkit_rrna_filter="no",
        orf_representative_mode="length",
    ),
    "genome_annotation": dict(genome_annotation_backend="none"),
    "fractionation_bias": {},
    "genome_evolution": dict(genome_evolution_mode="all"),
    "gene_evolution": dict(
        mode_gene_evolution="query2family",
        gene_family_output_storage="files",
        exp_value_type="identity",
        treevis_synteny=0,
        gene_tree_model="GTR+G4",
    ),
    "gene_summary": dict(gene_family_source="query2family"),
    "progress_summary": dict(mode_transcriptome_assembly="fastq", gene_family_output_storage="files"),
}


# Fractionation owns a separate workspace. Once input generation has published
# the species files, RNA assembly and annotation write disjoint result trees.
BATCHES = (
    ("input_generation", "fractionation_bias"),
    ("transcriptome_generation", "genome_annotation"),
    ("genome_evolution",),
    ("gene_evolution",),
    ("gene_summary",),
    ("progress_summary",),
)


def run_demo(ws, config, rows, report, cpus):
    def run(stage, budget):
        run_step(ws, stage, config, rows, report["runtime"], report["steps"][stage], budget)

    batches = BATCHES if cpus > 1 else [(name,) for name in SETTINGS]
    for batch in batches:
        if "gene_evolution" in batch:
            prepare_traits(ws)
        report["steps"].update((stage, {}) for stage in batch)
        if len(batch) == 1:
            run(batch[0], cpus)
        else:
            # The second job is smaller. Give the first the odd CPU, if any.
            with ThreadPoolExecutor(max_workers=1) as pool:
                other = pool.submit(run, batch[1], cpus // 2)
                run(batch[0], cpus - cpus // 2)
                other.result()


def schema():
    return json.loads(subprocess.check_output(["bash", "./dev", "config-schema", "json"], cwd=ROOT))["entrypoints"]


def coverage(config):
    with (HERE / "coverage.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    require(sorted(s for batch in BATCHES for s in batch) == sorted(SETTINGS), "Incomplete demo schedule")
    expected = {
        (name.removeprefix("gg_").removesuffix("_entrypoint.sh"), key)
        for name, info in config.items()
        for key in info["editable_parameters"]
        if key.startswith("run_")
    }
    keys = [(r["entrypoint"], r["run_flag"]) for r in rows if r["run_flag"] != ""]
    if len(keys) != len(set(keys)) or set(keys) != expected:
        raise ValueError(f"Update demo coverage: {set(keys) ^ expected}")
    require(
        {r["entrypoint"] for r in rows}
        == set(SETTINGS)
        == {k.removeprefix("gg_").removesuffix("_entrypoint.sh") for k in config},
        "Unregistered entrypoint",
    )
    for row in rows:
        require(row["planned_suite"] in {"demo", "extended"} and row["scenario"], "Incomplete demo coverage")
        if row["planned_suite"] == "demo":
            require(row["required_stage"] not in ("", "-"), "Missing stage check")
    return rows


def runtime():
    request = os.environ.get("GG_TEST_RUNTIME", "auto")
    require(request in {"auto", "sif", "docker"}, "Expected GG_TEST_RUNTIME=auto, sif or docker")
    sif = Path(
        os.environ.get("GENEGALLEON_SIF") or os.environ.get("gg_container_image_path") or ROOT / "genegalleon.sif"
    )
    if request != "docker" and sif.is_file() and (shutil.which("apptainer") or shutil.which("singularity")):
        return {"gg_container_image_path": str(sif.resolve())}
    require(request != "sif", "SIF or Apptainer/Singularity unavailable")
    image = os.environ.get("GG_CONTAINER_DOCKER_IMAGE", "local/genegalleon:dev")
    image_id = subprocess.check_output(["docker", "image", "inspect", "--format", "{{.Id}}", image], text=True).strip()
    require(image_id.startswith("sha256:"), "Prebuilt Docker image unavailable")
    return {"GG_CONTAINER_RUNTIME": "docker", "GG_CONTAINER_DOCKER_IMAGE": image_id}


def run_step(folder, stage, config, rows, container, report, cpus=4, options=None):
    name = "gg_" + stage + "_entrypoint.sh"
    info = config[name]
    settings = {
        r["run_flag"]: int(r["planned_suite"] == "demo")
        for r in rows
        if r["entrypoint"] == stage and r["run_flag"] != ""
    }
    settings.update(SETTINGS[stage])
    if stage == "transcriptome_generation" and cpus == 1:
        # The usual 4 GiB reserve consumes the entire single-CPU budget.
        settings["assembly_ram_offset"] = 1
    if stage == "gene_evolution" and options is None:
        settings["iqtree_search_threads"] = min(3, cpus)
    if options is not None:
        settings.update(options)
    unknown = settings.keys() - set(info["editable_parameters"])
    require(not unknown, f"Unregistered demo options for {stage}: {unknown}")
    stages = [
        r["required_stage"]
        for r in rows
        if r["entrypoint"] == stage and r["required_stage"] != "-" and (not r["run_flag"] or settings[r["run_flag"]])
    ]
    if settings.get("gene_family_source") == "orthogroup":
        stages = ["Orthogroup completion" if s == "Query family completion" else s for s in stages]
    report.update(cpus=cpus, settings=settings, required_stages=stages, status="failed")
    ws = folder / "fractionation" if stage == "fractionation_bias" else folder
    env = {
        k: v
        for k, v in os.environ.items()
        if k
        in {
            "USER",
            "HOME",
            "LANG",
            "PATH",
            "TMPDIR",
            "DOCKER_HOST",
            "DOCKER_CONTEXT",
            "DOCKER_CONFIG",
            "XDG_RUNTIME_DIR",
        }
    }
    env.update(
        gg_workspace_dir=str(ws),
        gg_workflow_dir=str(ROOT / "workflow"),
        GG_DOCKER_OFFLINE="1",
        GG_COMMON_TMP_ROOT="workspace",
        GG_COMMON_GENETIC_CODE="1",
        GG_COMMON_REFERENCE_SPECIES="Arabidopsis_thaliana",
        GG_COMMON_BUSCO_LINEAGE="embryophyta_odb12",
        GG_TASK_CPUS=str(cpus),
        GG_MEM_PER_CPU_GB="4",
        GG_ARRAY_TASK_ID="1",
        SLURM_ARRAY_TASK_ID="1",
        SLURM_CPUS_PER_TASK=str(cpus),
        SLURM_MEM_PER_CPU="4096",
        PYTHONDONTWRITEBYTECODE="1",
    )
    env.update(container)
    env.update({info["environment_prefix"] + k.upper(): str(v) for k, v in settings.items()})
    metrics = ws / "output/resource_metrics"
    previous = set(metrics.glob("attempt-*.json"))
    log = folder / f"{stage}.log"
    print("Running", stage, flush=True)
    start = time.monotonic()
    with log.open("w") as stream:
        result = subprocess.run(
            ["bash", str(ROOT / "workflow" / name)], env=env, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT
        )
    report.update(exit_code=result.returncode, seconds=round(time.monotonic() - start, 3))
    if result.returncode:
        raise RuntimeError(f"{stage} failed. See {log}")
    logs = log.read_text(errors="replace")
    require(": Ending" in logs and "Exception ignored in atexit" not in logs, f"Incomplete invocation: {log}")
    attempts = [json.loads(p.read_text()) for p in set(metrics.glob("attempt-*.json")) - previous]
    # A completed gene workflow deliberately returns 8 to its wrapper.
    # resource_metrics owns that contract, including the completeness check.
    # Genome annotation execs the transcriptome wrapper for a quantification-only job.
    workflow = "gg_" + stage
    if stage == "genome_annotation" and settings.get("run_transcript_quantification"):
        workflow = "gg_transcriptome_generation"
    matching = [m for m in attempts if m["workflow"] == workflow and m["execution_accepted"]]
    require(len(matching) == 1, f"Expected one accepted {stage} run")
    record = matching[0]
    executed = {m["stage"] for m in record["stage_boundaries"]} - set(record["skipped_stages"])
    require(set(stages) <= executed, f"Missing stages for {stage}: {set(stages) - executed}")
    report.update(
        core_exit_code=record["exit_code"], peak_process_rss_gb=record["peak_process_rss_gb"], executed=sorted(executed)
    )
    if options is None:
        recipe = json.loads((folder / "recipe.json").read_text())
        report["results"] = getattr(checks, stage)(folder, recipe)
        report["status"] = "passed"
    print(stage, report["seconds"], "s", flush=True)


def prepare_taxonomy(folder):
    import sqlite3
    from contextlib import closing

    path = folder / "downloads/ete_taxonomy/taxa.sqlite"
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("CREATE TABLE stats(version INTEGER)")
        db.execute("INSERT INTO stats VALUES(2)")
        db.execute(
            "CREATE TABLE species(taxid INTEGER PRIMARY KEY, parent INTEGER, spname TEXT COLLATE NOCASE, rank TEXT, track TEXT)"
        )
        db.execute("CREATE TABLE synonym(taxid INTEGER, spname TEXT)")
        db.execute("CREATE TABLE merged(taxid_old INTEGER, taxid_new INTEGER)")
        for node in json.loads((folder / "truth/lineages.json").read_text())["nodes"]:
            path_to_root = [int(i) for i in node["track"].split(",")]
            node["parent"] = path_to_root[1] if len(path_to_root) > 1 else node["taxid"]
            db.execute("INSERT INTO species VALUES(:taxid,:parent,:spname,:rank,:track)", node)


def prepare_traits(folder):
    for path in (
        "input/species_trait/species_trait.tsv",
        "output/species_tree/species_tree_summary/dated_species_tree.nwk",
    ):
        (folder / path).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(folder / "truth" / Path(path).name, folder / path)
