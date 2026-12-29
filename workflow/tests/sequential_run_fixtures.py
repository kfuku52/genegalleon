"""Small synthetic publications and child process for the sequential CLI tests."""

import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

SUPPORT = Path(__file__).resolve().parents[1] / "support"
SPECIES = "Plant_one"
RUNS = ("SRR3", "ERR2", "DRR1")
HEADER = ("run\tscientific_name\tinstrument\tlib_layout\tis_sampled\texclusion\tspecies_token\t"
          "biosample\texperiment\tsample_group\ttotal_spots\ttotal_bases\tspot_length\tdata_source\tprivate_file\tnote\n")
ROWS = [f'{run}\tPlant one\tIllumina HiSeq\tsingle\tyes\tno\tPlant_one\tSAMN{10000001+i}\t{run[0]}RX{run[3:]}'
        f'\tleaf\t2000\t400000\t200\tsra\tno\t"leaf\t{i}"\n'
        for i, run in enumerate(RUNS)]
OUTPUT = "output/transcriptome_quantification"
CONTAINER_VIEW = "/workspace/output/input_generation/gene_model_refinement/effective"
SOURCE_ID = "tx|1"
GENOMIC_TARGET = "tx%7C1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def expand(directory, run, paired=False):
    directory.mkdir(parents=True)
    paths = []
    for suffix in (("_1", "_2") if paired else ("",)):
        path = directory / f"{run}{suffix}.amalgkit.fastq.gz"
        path.write_bytes(gzip.compress(b"@read\nACTG\n+\nIIII\n" * 1024, mtime=0))
        paths.append(path)
    return paths


def quantify(reads, target=GENOMIC_TARGET):
    count = sum(gzip.decompress(path.read_bytes()).count(b"@read\n") for path in reads)
    return f"target_id\tlength\teff_length\test_counts\ttpm\n{target}\t100\t80\t{count}\t1000000\n"


def use_task_scratch(workspace, scratch, fault, fastq):
    # Exercise task_tmp's real workspace ID and directory layout. Simulate
    # a successful tool that mistakenly retains its raw input on Run two.
    command = (
        'import os, pathlib, sys\n'
        'reads = pathlib.Path(os.environ["GG_TMP_TASK_ROOT"]) / "downloads"\n'
        'reads.mkdir()\n'
        '(reads / sys.argv[1]).write_bytes(sys.stdin.buffer.read())'
    )
    raw = fault == "external_tmp"
    filename = "raw.tmp" if raw else workspace.name + ".fastq.gz"
    subprocess.run(
        [sys.executable, "-B", SUPPORT / "task_tmp.py", "--workflow", "gg_transcriptome_generation",
         "--", sys.executable, "-B", "-c", command, filename],
        input=gzip.decompress(fastq.read_bytes()) if raw else b"raw reads",
        check=True, env=dict(os.environ, GG_TMP_MOUNT=scratch, GG_TMP_WORKSPACE_ID=str(workspace),
                             delete_tmp_dir="0" if raw or fault == "external_reads" else "1"),
    )


def replace_path(path):
    # Preserve names and contents to exercise physical identity checks.
    if path.is_dir():
        previous = path.rename(path.with_name(path.name + "-original"))
        path.mkdir()
        for child in list(previous.iterdir()):
            child.rename(path / child.name)
    else:
        copy = path.with_name(path.name + ".copy")
        copy.write_bytes(path.read_bytes())
        copy.replace(path)


def native_fastq(metadata, completion, *, bind):
    """Use the native producer before quant and its stats reader after retirement."""
    from shell_static_helpers import function_body

    core = (SUPPORT.parent / "core/gg_transcriptome_generation_core.sh").read_text()
    command = """
    gg_support_dir=$1
    source "$1/gg_core_bootstrap.sh"
    py=$2
    python() { "$py" -B "$@"; }
    """
    if bind:
        command += function_body(core, "bind_amalgkit_getfastq_completion_manifest")
        command += '\nbind_amalgkit_getfastq_completion_manifest "$4" "$3"\n'
    else:
        command += function_body(core, "validate_amalgkit_getfastq_completion_manifest_index")
        command += """
        validate_amalgkit_getfastq_completion_manifest_index "$4" "$3" no stats
        source "$1/gg_entrypoint_config_vars.sh"
        source "$1/gg_util/01_runtime_config.sh"
        source "$1/gg_util/02_container_scheduler.sh"
        gg_apply_registered_env_overrides gg_transcriptome_generation_entrypoint.sh
        test "$quantification_only:$amalgkit_quant_storage:$gzip_final_outputs" = 1:directory:1
        test "$representative_inputs" = "$GG_TRANSCRIPTOME_REPRESENTATIVE_INPUTS"
        test "$getfastq_io_slots:$getfastq_io_psi:$getfastq_io_wait_seconds" = 2:12:34
        test "$getfastq_io_dir" = "$GG_TRANSCRIPTOME_GETFASTQ_IO_DIR"
        """
    subprocess.run(["bash", "-c", command, "test", SUPPORT, sys.executable, metadata, completion], check=True)


def audit_provenance(workspace):
    import artifact_provenance as provenance

    logical = workspace / "output/.gg_global_artifacts"
    store = provenance.GeneFamilyOutputStore(logical)
    for stage in ("getfastq", "quant", "merge"):
        manifest = workspace / OUTPUT / "artifact_provenance" / f"Plant_one.{stage}.json"
        assert provenance.audit_manifest(json.loads(manifest.read_bytes()), store, logical, workspace) == ("current", "")


def mock_entrypoint():
    sys.path.insert(0, str(SUPPORT))
    import artifact_provenance

    env = os.environ
    workspace = Path(env["gg_workspace_dir"])
    root = workspace.parent
    run = workspace.name
    assert env["GG_TRANSCRIPTOME_QUANTIFICATION_ONLY"] == env["GG_ARRAY_TASK_ID"] == "1"
    assert env["GG_TRANSCRIPTOME_AMALGKIT_QUANT_STORAGE"] == "directory"
    assert env["GG_TRANSCRIPTOME_GZIP_FINAL_OUTPUTS"] == "1"
    mode, changes = json.loads(Path("fault").read_text())
    if mode == "offline":
        assert env["GG_CONTAINER_RUNTIME"] == "docker" and env["GG_DOCKER_OFFLINE"] == "1"
    if mode == "resources":
        assert [env[name] for name in ("GG_TASK_CPUS", "GG_MEM_PER_CPU_GB", "GG_MEM_TOTAL_GB", "NSLOTS",
                                       "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_CPU", "SLURM_MEM_PER_NODE")] == [
            "8", "3", "24", "8", "8", "3072", "24576",
        ]
    scratch = str(root.parent / "scratch")
    external = mode in {"external", "external_reads", "external_copy", "external_tmp", "replaced_scratch"}
    expected = scratch if external else {"env": "env", "auto": "auto", "nig": "auto"}.get(mode, "workspace")
    assert env["GG_COMMON_TMP_ROOT"] == expected
    if expected == "auto":
        expected = subprocess.check_output(
            ["bash", "-c", "source support/gg_tmp_storage.sh && gg_resolve_tmp_root"], text=True,
        ).strip()
        assert expected == (scratch if mode == "nig" else "workspace")
    assert env["TMPDIR"] == (scratch if mode == "env" else str(workspace))
    assert [env["GG_TRANSCRIPTOME_GETFASTQ_IO_" + k] for k in ("SLOTS", "DIR", "PSI", "WAIT_SECONDS")] == [
        "2", str(root.parent / "pool"), "12", "34",
    ]
    assert not any("outside" in value for value in env.values())
    inputs = Path(env["GG_TRANSCRIPTOME_REPRESENTATIVE_INPUTS"])
    assert inputs.name == "inputs.tsv"
    reference, = (inputs.parent / "species_transcript").iterdir()
    with (gzip.open(reference, "rt") if reference.suffix == ".gz" else reference.open()) as handle:
        target = handle.readline().split()[0][1:]
    metadata, = (workspace / "input/amalgkit_metadata").iterdir()
    with metadata.open(newline="") as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert row["run"] == run and row["note"] == "leaf\t" + str(RUNS.index(run))
    with (root.parent / "calls").open("a") as stream:
        print(run, file=stream)
    fault = mode if run == RUNS[1] else ""
    if fault == "replaced_view":
        # Simulate publication of a fresh gene assignment for unchanged FASTA bytes.
        publish_view(inputs.parent, gene="other")
    output = workspace / OUTPUT
    reads = output / "amalgkit_getfastq" / SPECIES
    files = expand(reads / run, run, row["lib_layout"] == "paired")
    if expected != "workspace":
        use_task_scratch(workspace, scratch, fault, files[0])
    if fault in {"task_tmp", "retired_tmp"}:
        task = "0_Plant_one" if fault == "task_tmp" else ".gg-tmp-retire-test/scratch"
        downloads = output / "tmp" / task / "downloads"
        downloads.mkdir(parents=True)
        (downloads / "raw.tmp").write_bytes(gzip.decompress(files[0].read_bytes()))
    print("peak", sum(p.stat().st_size for p in root.rglob("*.fastq.gz")))
    if fault == "interrupted":
        sys.exit(130)
    quant = output / "amalgkit_quant" / SPECIES
    (quant / run).mkdir(parents=True)
    abundance = quant / run / f"{run}_abundance.tsv"
    abundance.write_text(quantify(files, target) if fault != "abundance" else "target_id\n")
    if fault == "length":
        abundance.write_text(abundance.read_text().replace("\t100\t", "\t0\t"))
    info = quant / run / f"{run}_run_info.json"
    info.write_text(json.dumps({"p_pseudoaligned": 101 if fault == "invalid" else 95}))
    mapping = quant / "transcript_gene.tsv"
    gene = "other" if fault in {"wrong_gene", "replaced_view"} else "gene"
    source = "other" if fault == "wrong_source" else SOURCE_ID
    mapping.write_text(f"target_id\tgene_id\tsource_transcript_id\n{target}\t{gene}\t{source}\n" if fault != "map" else "target_id\n")
    prefix = "Wrong_species" if fault == "alias" else SPECIES
    audit = dict(canonical_species_key=SPECIES, canonical_scientific_name="Plant one",
                 metadata_scientific_name="Plant one", metadata_prefix=prefix,
                 declared_taxid=row.get("taxid_species") or row.get("taxid", ""), resolved_taxid="",
                 resolution_method="exact_species_key", alias_path=f"fasta/Plant_one_for_kallisto_index{''.join(reference.suffixes)}",
                 reference_fasta=str(reference))
    if fault == "container_alias":
        audit["reference_fasta"] = CONTAINER_VIEW + "/species_transcript/Plant_one.fa"
    if fault == "wrong_taxid":
        audit["declared_taxid"] = "9"
    with (quant / "reference_aliases.tsv").open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows([audit.keys(), audit.values()])
    if fault == "extra":
        (quant / "SRR9").mkdir()
    stats = reads / run / "getfastq_stats.tsv"
    qc = dict(num_dumped="1024", bp_dumped="4096", num_rejected="0", bp_rejected="0",
              num_written="1024", bp_written="4096", num_fastp_in="1024", bp_fastp_in="4096",
              num_fastp_out="1000", bp_fastp_out="4000", num_rrna_in="0", bp_rrna_in="0",
              num_rrna_out="0", bp_rrna_out="0", bp_discarded="96",
              fastp_duplication_rate="2.5", fastp_insert_size_peak="200")
    # Acquisition writes more counters than AMALGKIT merge publishes.
    counters = dict(**qc, num_contam_in="0", num_contam_out="0", bp_contam_in="0", bp_contam_out="0",
                    bp_specified_for_extraction="600000", bp_until_target_size="499999999999999")
    if fault == "blank_duplication":
        counters["fastp_duplication_rate"] = ""
        qc["fastp_duplication_rate"] = "101"
    if fault == "na_duplication":
        counters["fastp_duplication_rate"] = "NA"
    if fault == "absent_duplication":
        del counters["fastp_duplication_rate"]
        qc["fastp_duplication_rate"] = "101"
    if mode == "resources":
        counters["fastp_duplication_rate"] = ""
        qc["fastp_duplication_rate"] = "NA"
    with stats.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows([["run", *counters], [run, *counters.values()]])
    if fault == "unbound_stats":
        (reads / "SRR9").mkdir()
        (reads / "SRR9/getfastq_stats.tsv").write_text("run\tnum_written\tbp_fastp_in\nSRR9\t1024\t4096\n")

    completion = reads / "getfastq_completion.json"
    snapshot = dict(run=run, layout=row["lib_layout"], fingerprint=sha(metadata), outputs=[dict(name=p.name) for p in files])
    completion.write_text(json.dumps(dict(schema_version=3, run_count=1, status="complete", runs=[snapshot])))
    native_fastq(metadata, completion, bind=True)
    if mode in {"", "unexpected_sibling"} or mode.endswith("_copy") or changes:
        # Publish both trees through the core's real directory transaction.
        native_env = dict(env, PATH=f"{Path(sys.executable).parent}:{env['PATH']}", PYTHONDONTWRITEBYTECODE="1")
        for directory in (reads, quant):
            staged = directory.rename(output / "staged")
            subprocess.run(["bash", "-ec", 'source "$1/gg_util.sh"; mv_out_replace_dir "$2" "$3"',
                            "test", SUPPORT, staged, directory], env=native_env, check=True)
        if mode == "unexpected_sibling":
            (reads.parent / "Other_species").mkdir()
    manifest = json.loads(completion.read_bytes())
    entry, = manifest["runs"]
    if fault == "completion":
        entry["run"] = "SRR9"
    if fault == "legacy_source":
        manifest["read_source"] = "public-original"
    if fault == "fractional":
        entry["files"][0]["size"] = 0.5
    if fault == "extra_file_field":
        entry["files"][0]["alias"] = "SRR9"
    if fault == "stats_size":
        entry["stats"]["size"] = float(entry["stats"]["size"])
    if fault in {"completion", "legacy_source", "fractional", "extra_file_field", "stats_size"}:
        completion.write_text(json.dumps(manifest))
    merge = output / "amalgkit_merge" / SPECIES
    merge.mkdir(parents=True)
    matrices = {}
    for label, suffix, value in (("effective_length", "eff_length", 80), ("estimated_counts", "est_counts", 1024 * len(files)),
                                 ("tpm", "tpm", 1000000)):
        matrix = merge / f"Plant_one_{suffix}.tsv.gz"
        matrices[label] = matrix
        with gzip.open(matrix, "wt") as stream:
            column = "SRR9" if fault == "matrix" and label == "effective_length" else run
            if fault == suffix:
                value = 0
            stream.write(f"target_id\t{column}\n{target}\t{value}\n")
    merged = merge / "Plant_one_metadata.tsv"
    result = {**row, **qc, "mapping_rate": "95.0"}
    for key in ("num_fastp_in", "total_spots", "total_bases", "spot_length"):
        if key in result:
            result[key] += ".0"
    if fault:
        result.update(changes)
    if mode == "added_long_spot":
        result["spot_length"] = "5000" if fault else "200.0"
    if mode == "resources":
        result.update(instrument="ILLUMINA HISEQ", data_source="SRA", total_bases="4e5")
        del result["note"]  # Descriptive fields need not survive the native merge.
    if fault.startswith("invalid_"):
        result[fault.removeprefix("invalid_")] = "broken"
    if fault.startswith("missing_"):
        del result["lib_layout" if fault == "missing_layout" else fault.removeprefix("missing_")]
    with merged.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerows([result.keys(), result.values()])
    if fault in {"extra_species", "extra_merge"}:
        extra = merge.parent / "Other_species" if fault == "extra_species" else merge
        extra.mkdir(exist_ok=True)
        (extra / "Other_species_metadata.tsv").write_text("run\tscientific_name\nSRR9\tOther species\n")
        for suffix in ("tpm", "est_counts", "eff_length"):
            with gzip.open(extra / f"Other_species_{suffix}.tsv.gz", "wt") as stream:
                stream.write("target_id\tSRR9\ntx9\t42\n")

    def record(stage, sources, outputs, **params):
        dest = output / "artifact_provenance" / f"Plant_one.{stage}.json"
        args = ["record", "--step", "transcriptome_" + stage, "--family-id", SPECIES, "--manifest", str(dest),
                "--workspace-root", str(workspace), "--logical-root", str(workspace / "output/.gg_global_artifacts")]
        for flag, values in (("--input", sources), ("--output", outputs), ("--parameter", params)):
            for key, value in values.items():
                args.extend([flag, f"{key}={value}"])
        assert artifact_provenance.main(args) == 0

    acquisition = dict(rrna_filter="no", rrna_filter_jobs="1", rrna_filter_chunk_spots="5000000",
                       rrna_filter_memory_limit="32G", contam_filter="no", contam_filter_rank="domain",
                       read_name="trinity", remove_sra="yes", remove_tmp="yes", dump_print="yes",
                       aws="yes", ncbi="yes", ena="yes", redo="no")
    if fault == "incomplete_settings":
        del acquisition["remove_tmp"]
    record("getfastq", dict(metadata=metadata), dict(completion_manifest=completion), **acquisition)
    record("quant", dict(metadata=metadata, getfastq_completion=completion, reference=reference),
           dict(quant_directory=quant), reference_type="species_transcript", quant_backend="auto",
           oarfish_seq_tech="auto", oarfish_options="", clean_fastq="yes" if fault == "clean" else "no",
           build_index="yes", transcript_gene_map_sha256=sha(mapping))
    record("merge", dict(metadata=metadata, quant_directory=quant, getfastq_stats_1=stats),
           dict(**matrices, metadata_output=merged), **({"unexpected": "yes"} if fault == "merge_settings" else {}))
    if fault == "redirect_proof":
        proof = output / "artifact_provenance/Plant_one.quant.json"
        payload = json.loads(proof.read_bytes())
        payload["inputs"][-1].update(scope="workspace", path="output/input_generation/gene_model_refinement/effective/species_transcript/Plant_one.fa")
        proof.write_text(json.dumps(payload))
    if fault in {"expanded_copy", "retimed_copy", "recompressed_copy", "truncated_copy"}:
        data = gzip.decompress(files[0].read_bytes())
        if fault == "retimed_copy":
            data = gzip.compress(data, mtime=1)
        if fault == "recompressed_copy":
            data = gzip.compress(data, compresslevel=1, mtime=0)
        if fault == "truncated_copy":
            data = data[:-3]
        (reads / run / "raw.tmp").write_bytes(data)
    if fault in {"raw_copy", "external_copy", "generation_copy", "generation_named_copy"}:
        destination = root if fault.startswith("generation_") else workspace
        if fault == "external_copy":
            key = hashlib.sha256(str(workspace).encode()).hexdigest()[:24]
            destination = Path(scratch) / f"genegalleon-{os.getuid()}" / key
        name = "orphan.fastq.gz" if fault == "generation_named_copy" else "raw.tmp"
        (destination / name).write_bytes(files[0].read_bytes())
    if mode == "resources":
        (workspace / "unrelated.tmp").write_bytes(b"x" * files[0].stat().st_size)
    for path in files:
        marker = Path(str(path) + ".safely_removed")
        if fault == "renamed":
            path.rename(marker)
            continue
        if fault != "lingering":
            path.unlink()
        if fault != "marker":
            marker.write_text("This fastq file was safely removed after downstream completion in gg_transcriptome_generation.\n")
    if fault == "nonzero":
        sys.exit(7)
    if fault == "proof":
        (output / "artifact_provenance/Plant_one.quant.json").unlink()
    if fault == "hidden":
        (workspace / ".orphan.FQ.gz.part").write_bytes(b"reads")
    if fault == "stale":
        info.write_text('{"p_pseudoaligned":90}')
    if fault == "missing":
        matrices["tpm"].unlink()
    if fault == "redirect":
        info.unlink()
        info.symlink_to(inputs)
    replacements = {
        "replaced_generation": root, "replaced_workspace": workspace, "replaced_scratch": Path(scratch),
        "replaced_pool": root.parent / "pool", "replaced_staged": metadata, "replaced_index": root / "completed.tsv",
        "replaced_metadata": root.parent / "workspace/input/amalgkit_metadata" / metadata.name,
        "replaced_cds": inputs.parent / "species_cds/Plant_one.fa",
        "replaced_previous": root / RUNS[0] / OUTPUT / "amalgkit_merge/Plant_one/Plant_one_metadata.tsv",
    }
    if fault in replacements:
        replace_path(replacements[fault])
    if mode in {"", "offline"} or mode.endswith("_copy") or changes:
        native_fastq(metadata, completion, bind=False)
        audit_provenance(workspace)


def publish_view(view, gene="gene", location=None, kind="transcriptome_assembly"):
    sequence = view.name == "sequence"
    root = view.parent if sequence else view
    transcript = view / ("species_transcript/Plant_one.fa.gz" if sequence else "species_transcript/Plant_one.fa")
    if not transcript.exists():
        transcript.parent.mkdir(parents=True)
        target = SOURCE_ID if sequence and kind == "transcriptome_assembly" else GENOMIC_TARGET
        sequence_bytes = f">{target} selected transcript\n".encode() + (b"A" * 50 + b"\n") * 2
        transcript.write_bytes(gzip.compress(sequence_bytes, mtime=0) if sequence else sequence_bytes)
    mapping = view / "representative_map.tsv"
    mapping.write_text(f"species\tsource_transcript_id\tgene_id\nPlant_one\t{SOURCE_ID}\t{gene}\nPlant_one\texcluded\tgene2\n")
    inputs = view / "inputs.tsv"
    if sequence:
        inputs.write_text("species\tsource_kind\tcds\tprotein\tgenetic_code\ttranscript\n"
                          f"Plant_one\t{kind}\tspecies_cds/Plant_one.fa.gz\tspecies_protein/Plant_one.fa.gz\t1\t"
                          "species_transcript/Plant_one.fa.gz\n")
    else:
        base = location or view
        cds = view / "species_cds/Plant_one.fa"
        cds.parent.mkdir(exist_ok=True)
        cds.write_bytes(transcript.read_bytes())
        inputs.write_text("species\tcds\tcds_sha256\ttranscript\ttranscript_sha256\trepresentative_map\trepresentative_map_sha256\n"
                          f"Plant_one\t{base}/species_cds/Plant_one.fa\t{sha(cds)}\t{base}/species_transcript/Plant_one.fa\t"
                          f"{sha(transcript)}\t{base}/representative_map.tsv\t{sha(mapping)}\n")
    files = {str(p.relative_to(root)): sha(p) for p in (inputs, transcript, mapping)}
    if not sequence:
        files[str(cds.relative_to(root))] = sha(cds)
    (root / "receipt.json").write_text(json.dumps(dict(key="fixture", files=files)))
    return inputs


if __name__ == "__main__":
    mock_entrypoint()
