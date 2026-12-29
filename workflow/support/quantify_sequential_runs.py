#!/usr/bin/env python3
"""Quantify public short-read Runs in fresh, independent native workspaces."""

import argparse
import csv
import hashlib
import io
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from urllib.parse import quote

# artifact_provenance imports content_digest_cache, which opens its database
# during import, even for --help or a failed preflight.
if __name__ == "__main__":
    os.environ.pop("GG_CONTENT_DIGEST_CACHE", None)
    sys.dont_write_bytecode = True

from detect_amalgkit_read_technology import (
    RUN_PLATFORM_FIELDS,
    normalize_search_text,
    platform_family_from_text,
)
from fasta_sequence_store import open_text
from filesystem_io import receipted_compressed_member
from getfastq_io import setting
from runtime_asset_io import file_sha
from sequential_run_validation import (
    OUTPUT,
    SAMPLE_FIELDS,
    SAMPLING_FIELDS,
    check_outputs,
    check_public_source,
    check_sampling,
    physical,
    regular,
    table,
)
from validate_transcriptome_quant_outputs import selected_runs
from workflow_observation import path_signature, strict_json_loads

ENTRYPOINT = Path(__file__).resolve().parents[1] / "gg_transcriptome_generation_entrypoint.sh"


class MetadataSnapshot:
    """Give the strict TSV reader and native selected_runs the same bytes."""

    def __init__(self, path):
        self.name = path.name
        self.data = path.read_bytes()

    def open(self, mode="r", *, encoding, newline):
        return io.TextIOWrapper(io.BytesIO(self.data), encoding=encoding, newline=newline)


def read_metadata(path):
    match = re.fullmatch(r"([A-Z][a-z]+_[a-z][a-z-]*)_metadata\.tsv", path.name)
    if not match:
        raise ValueError("Expected Genus_species_metadata.tsv")
    species = match[1]
    version = path_signature(path)
    snapshot = MetadataSnapshot(path)
    rows = list(table(snapshot))
    # Apply cohort-wide eligibility before a blank flag can change meaning in a singleton.
    if selected_runs(snapshot) != [row["run"] for row in rows]:
        raise ValueError("Every metadata row must be eligible for quantification")
    if path_signature(regular(path)) != version:
        raise ValueError(f"Metadata changed during preflight: {path}")
    native_fields = {"exclusion", "is_sampled", "species_token", "taxid", "taxid_species", *SAMPLE_FIELDS, *SAMPLING_FIELDS}
    for key in rows[0]:
        if key.lower() in native_fields and key != key.lower():
            raise ValueError(f"Use the native column spelling {key.lower()}")
    taxids = set()
    for row in rows:
        run = row["run"]
        if not re.fullmatch(r"[SED]RR[0-9]{1,15}", run):
            raise ValueError(f"Expected a public SRR, ERR or DRR accession, got {run!r}")
        if row["scientific_name"] != species.replace("_", " ") or row.get("species_token", "") not in ("", species):
            raise ValueError(f"Expected the exact species name and token for {species} in {run}")
        taxid = row.get("taxid_species") or row.get("taxid")
        if taxid:
            taxids.add(taxid)
            if len(taxids) != 1 or not re.fullmatch("[1-9][0-9]*", taxid):
                raise ValueError(f"Inconsistent or invalid species TaxID for {run}")
        families = {platform_family_from_text(normalize_search_text(row.get(k))) for k in RUN_PLATFORM_FIELDS}
        if families - {None} != {"illumina"} or row["lib_layout"].lower() not in {"paired", "single"}:
            raise ValueError(f"Expected an Illumina single or paired library for {run}")
        check_sampling(row)
        if any("\r" in value or "\n" in value for value in row.values()):
            raise ValueError(f"Expected one physical line per Run in {path}")
        check_public_source(row)
    return species, rows, version


@dataclass(frozen=True)
class Reference:
    root: Path
    fasta: Path
    sha256: str
    genes: dict
    lengths: dict
    versions: dict


def reference_targets(reference, mapping, species, kind):
    # Match verify_quant_transcripts. A published map may also include genes
    # excluded from the FASTA. Only genomic transcript IDs are URL-escaped.
    if kind not in {"genome_annotation", "transcriptome_assembly"}:
        raise ValueError(f"Unknown transcript source for {species}")
    lengths = {}
    target = None
    with open_text(reference) as stream:
        for line in stream:
            if line.startswith(">"):
                target = line.split(maxsplit=1)[0][1:]
                if not target or target in lengths:
                    raise ValueError(f"Empty or duplicate transcript in {reference}")
                lengths[target] = 0
            elif line.strip():
                if target is None:
                    raise ValueError(f"Missing FASTA header in {reference}")
                lengths[target] += len("".join(line.split()))
    if not lengths or 0 in lengths.values():
        raise ValueError(f"Empty transcript reference or target in {reference}")
    genes = {}
    for item in table(mapping):
        if item["species"] != species:
            continue
        source = item["source_transcript_id"]
        target = quote(source, safe="._-:") if kind == "genome_annotation" else source
        if target in lengths:
            pair = (item["gene_id"], source)
            if not pair[0] or genes.setdefault(target, pair) != pair:
                raise ValueError(f"Missing or ambiguous representative gene for {target}")
    if genes.keys() != lengths.keys():
        raise ValueError(f"Incomplete representative map for {species}")
    return genes, lengths


def check_reference(inputs, species):
    # Only accept the two published refinement layouts. The native verifier also
    # checks transcript identities and generates the target-to-gene map before acquisition.
    view = inputs.parent
    sequence = view.name == "sequence"
    root = view.parent if sequence else view
    if (inputs.name != "inputs.tsv" or root == root.parent
            or root.parts[1] in {"workspace", "script", "gg_tmp", "gg_getfastq_io"}):
        raise ValueError("Use a published inputs.tsv outside reserved container mounts")
    receipt = regular(root / "receipt.json")
    versions = {p: path_signature(p) for p in (inputs, receipt)}
    publication = strict_json_loads(receipt.read_bytes())
    members = publication["files"]
    if ("key" not in publication or not isinstance(members, dict)
            or any(not isinstance(value, str) for value in members.values())
            or file_sha(inputs) != members[str(inputs.relative_to(root))]):
        raise ValueError("Manifest differs from the published refinement view")
    rows = list(table(inputs))
    matches = [r for r in rows if r["species"] == species]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one reference for {species} in {inputs}")
    row = matches[0]
    # The entrypoint mounts this external root read-only at its host spelling.
    # verified_input_rows locates the receipt from every CDS path. /workspace
    # always denotes the new Run and cannot stand in for a previous publication.
    if not sequence:
        for item in rows:
            cds = root / "species_cds" / (item["species"] + ".fa")
            if (not item["species"] or Path(item["species"]).name != item["species"]
                    or item["cds"] not in (str(cds), str(cds) + ".gz")):
                raise ValueError("Incompatible genomic CDS path. /workspace belongs to the new Run. "
                                 "Use a publication with absolute paths at its host location or a published sequence/inputs.tsv")
        # CDS bytes aren't an input to quantification. Reject redirection
        # of the path used to locate the genomic publication nonetheless.
        for path in (root / "species_cds", Path(row["cds"])):
            if path.is_symlink():
                raise ValueError("Redirected genomic CDS path")
            versions[path] = path_signature(path)
    for role, name in (("transcript", f"species_transcript/{species}.fa"), ("representative_map", "representative_map.tsv")):
        path = root / receipted_compressed_member(members, str(view.relative_to(root) / name))
        if not sequence or role == "transcript":
            expected = path.relative_to(view) if sequence else path
            if row[role] != str(expected):
                raise ValueError(f"Unexpected {role} path for {species}. The external reference is mounted at {root}")
        if role == "transcript":
            reference = path
        else:
            mapping = path
        versions[path] = path_signature(regular(path))
        digest = file_sha(path)
        if digest != members[str(path.relative_to(root))] or (not sequence and digest != row[role + "_sha256"]):
            raise ValueError(f"Changed refinement input {path}")
    kind = row["source_kind"] if sequence else "genome_annotation"
    genes, lengths = reference_targets(reference, mapping, species, kind)
    return Reference(root, reference, members[str(reference.relative_to(root))], genes, lengths, versions)


def automatic_scratch(env):
    helper = ENTRYPOINT.parent / "support/gg_tmp_storage.sh"
    return subprocess.run(
        ["bash", "-c", 'source "$1" && gg_resolve_tmp_root', "bash", helper],
        check=True, env=env, stdout=subprocess.PIPE, text=True,
    ).stdout.removesuffix("\n")


def child_environment(inputs, metadata, reference_root, output):
    # Start clean, including shell hooks, bind mounts, container-prefixed
    # variables, alternate bootstraps, persistent caches and scheduler arrays.
    resources = {"GG_TASK_CPUS", "GG_MEM_PER_CPU_GB", "GG_MEM_TOTAL_GB", "NSLOTS",
                 "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_CPU", "SLURM_MEM_PER_NODE"}
    keep = resources | {
        "PATH", "HOME", "USER", "LANG", "LC_ALL", "JOB_ID", "SGE_ROOT", "SLURM_JOB_ID",
        "GG_SITE_PROFILE", "GG_COMMON_TMP_ROOT",
        "GG_CONTAINER_RUNTIME", "GG_CONTAINER_DOCKER_IMAGE", "GG_DOCKER_OFFLINE", "gg_container_image_path",
        "GG_TRANSCRIPTOME_GETFASTQ_IO_SLOTS", "GG_TRANSCRIPTOME_GETFASTQ_IO_DIR",
        "GG_TRANSCRIPTOME_GETFASTQ_IO_PSI", "GG_TRANSCRIPTOME_GETFASTQ_IO_WAIT_SECONDS",
    }
    env = {key: os.environ[key] for key in keep if key in os.environ}
    # The scheduler uses these in Bash arithmetic before binding the workspace.
    # Reject expressions even in fallbacks shadowed by an explicit setting.
    for key in resources:
        if env.get(key) and not re.fullmatch("[1-9][0-9]*", env[key]):
            raise ValueError(f"{key} requires a positive decimal integer")
    if env.get("GG_CONTAINER_RUNTIME", "").lower() not in {"", "auto", "docker"}:
        raise ValueError("GG_CONTAINER_RUNTIME must be auto or docker")
    if env.get("GG_DOCKER_OFFLINE", "") not in {"", "0", "1"}:
        raise ValueError("GG_DOCKER_OFFLINE must be 0 or 1")
    for key in ("GG_CONTAINER_DOCKER_IMAGE", "gg_container_image_path"):
        if env.get(key, "").startswith("-"):
            raise ValueError(f"Container options are not permitted in {key}")
    # Never give the child a writable mount into an input tree. Check the
    # existing parent of the generation too, before mkdir or native bootstrap.
    protected = [reference_root, metadata, *(p for p in metadata.parents if p.name.casefold() in {"input", "amalgkit_metadata"})]

    def inside(path, parent):
        # samefile also covers alternate case spellings on macOS.
        return any(parent.samefile(p) for p in (path, *path.parents))

    if any(inside(output.parent, tree) for tree in protected):
        raise ValueError("Output must be outside the refinement and metadata input trees")

    directories = {path: path.stat() for path in (output.parent, reference_root)}

    def writable_base(value, label):
        path = Path(value)
        if (not path.is_absolute() or path == path.parent or not physical(path).is_dir()
                or any(inside(path, tree) or inside(tree, path) for tree in protected)):
            raise ValueError(f"{label} requires a separate absolute directory outside the input trees")
        directories[path] = path.stat()
        return path

    # The entrypoint also binds its workflow directory at /script.
    writable_base(ENTRYPOINT.parent, "Workflow directory")
    scratch = env.get("GG_COMMON_TMP_ROOT") or "auto"
    env["GG_COMMON_TMP_ROOT"] = scratch
    if scratch == "auto":
        # Check the effective mount before bootstrap. Keep auto in the child
        # so it also qualifies the device when it actually mounts scratch.
        scratch = automatic_scratch(env)
    elif scratch == "env" or scratch.startswith("age:"):
        if scratch != "env" and not re.fullmatch("age:[1-9][0-9]{0,9}", scratch):
            raise ValueError("Expected age:<positive GiB> scratch")
        scratch = env["TMPDIR"] = os.environ.get("TMPDIR", "")
        if not Path(scratch).is_absolute():
            raise ValueError("External scratch requires an absolute TMPDIR")
    external = None if scratch == "workspace" else writable_base(scratch, "Scratch")
    io_prefix = "GG_TRANSCRIPTOME_GETFASTQ_IO_"
    if setting("slots", env.get(io_prefix + "SLOTS", "0"), 999):
        setting("psi", env.get(io_prefix + "PSI", "0"), 100)
        if not setting("wait-seconds", env.get(io_prefix + "WAIT_SECONDS", "86400"), 99999999):
            raise ValueError("getfastq I/O wait seconds must be positive")
        writable_base(env.get(io_prefix + "DIR", ""), "I/O pool")
    env.update(GG_ARRAY_TASK_ID="1", GG_ARRAY_TASK_COUNT="1", GG_TRANSCRIPTOME_QUANTIFICATION_ONLY="1",
               GG_TRANSCRIPTOME_REPRESENTATIVE_INPUTS=str(inputs), GG_TRANSCRIPTOME_AMALGKIT_QUANT_STORAGE="directory",
               GG_TRANSCRIPTOME_GZIP_FINAL_OUTPUTS="1")
    return env, external, directories


def fresh_task_scratch(external, workspace):
    if external is None:
        return None
    # task_tmp.py keys GG_TMP_WORKSPACE_ID by the physical host path. A
    # fresh workspace must have no existing scratch to adopt or inspect.
    user_root = physical(external) / f"genegalleon-{os.getuid()}"
    key = hashlib.sha256(str(workspace).encode()).hexdigest()[:24]
    directory = user_root / key
    if user_root.is_symlink() or os.path.lexists(directory):
        raise ValueError(f"Unsafe or pre-existing task scratch at {directory}")
    return directory


def completed_runs(root, destination):
    if root is None:
        return {}
    root = physical(root)
    if destination.is_relative_to(root):
        raise ValueError("Keep the new generation outside the previous generation")
    runs = {}
    for item in table(regular(root / "completed.tsv")):
        run = item["run"]
        if (not re.fullmatch("[SED]RR[0-9]+", run) or run in runs
                or item != dict(run=run, workspace=run, output=str(Path(run) / OUTPUT))):
            raise ValueError("Invalid previous completion index")
        runs[run] = root / run
    return runs


def copy_verified_run(source, workspace, staged, row, species, reference):
    """Only copy a completed, independently sampled Run with the exact current contract."""
    metadata = regular(physical(source) / "input/amalgkit_metadata" / staged.name)
    if metadata.read_bytes() != staged.read_bytes():
        return False
    output = source / OUTPUT
    manifest = regular(output / "artifact_provenance" / f"{species}.quant.json")
    inputs = strict_json_loads(manifest.read_bytes())["inputs"]
    alias, = table(regular(output / "amalgkit_quant" / species / "reference_aliases.tsv"))
    if inputs[-1]["sha256"] != reference.sha256 or alias["reference_fasta"] != str(reference.fasta):
        return False
    mapping = regular(output / "amalgkit_quant" / species / "transcript_gene.tsv")
    if {r["target_id"]: (r["gene_id"], r["source_transcript_id"]) for r in table(mapping)} != reference.genes:
        return False
    versions = check_outputs(source, metadata, row, species, reference, None)
    # No links back to the prior generation and no copy of caches or downloads.
    shutil.copytree(output, workspace / OUTPUT, symlinks=True)
    if any(path_signature(p) != version for p, version in versions.items()):
        raise ValueError(f"Previous Run changed while copying {source}")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--metadata", required=True, type=Path, help="Genus_species_metadata.tsv")
    parser.add_argument("--representative-inputs", required=True, type=Path, help="Published refinement inputs.tsv")
    parser.add_argument("--output-root", required=True, type=Path, help="New directory under an existing parent")
    parser.add_argument("--independent-run-budget", required=True, action="store_true",
                        help="Apply the native getfastq sampling budget independently to each Run. Reads may differ from cohort sampling.")
    parser.add_argument("--reuse-from", type=Path, help="Previously verified independent Run generation")
    args = parser.parse_args()
    metadata = regular(args.metadata)
    inputs = regular(args.representative_inputs)
    root = args.output_root.absolute()
    physical(root.parent)
    if os.path.lexists(root) or re.search(r"[:,\\\x00-\x1f\x7f]", root.name):
        raise ValueError(f"Expected a safe, unused output root at {root}")
    species, rows, metadata_version = read_metadata(metadata)
    reference = check_reference(inputs, species)
    env, external, directories = child_environment(inputs, metadata, reference.root, root)
    previous = {}
    completed = completed_runs(args.reuse_from, root)

    def check_bindings():
        # Mounts and the generation can gain children. Their physical
        # directories must still be the ones qualified before launch.
        for path, original in directories.items():
            if not os.path.samestat(original, physical(path).stat()):
                raise ValueError(f"Directory replaced during quantification: {path}")
        if path_signature(regular(metadata)) != metadata_version:
            raise ValueError(f"Metadata changed during quantification: {metadata}")
        for path, version in reference.versions.items():
            if path_signature(path) != version:
                raise ValueError(f"Published refinement input changed during quantification: {path}")
            if version is not None:
                physical(path)

    check_bindings()
    root.mkdir(mode=0o700)
    directories[root] = physical(root).stat()
    index_path = root / "completed.tsv"
    expected_entries = {index_path.name}
    with index_path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["run", "workspace", "output"])
        stream.flush()
        index_version = path_signature(index_path)
        for index, row in enumerate(rows):
            if index and env["GG_COMMON_TMP_ROOT"] == "auto" and automatic_scratch(env) != str(external or "workspace"):
                raise ValueError("Automatic scratch selection changed during quantification")
            check_bindings()
            if path_signature(regular(index_path)) != index_version:
                raise ValueError(f"Completion index changed: {index_path}")
            workspace = root / row["run"]
            scratch = fresh_task_scratch(external, workspace)
            workspace.mkdir()
            expected_entries.add(workspace.name)
            directories[workspace] = physical(workspace).stat()
            staged = workspace / "input/amalgkit_metadata" / metadata.name
            staged.parent.mkdir(parents=True)
            with staged.open("x", encoding="utf-8", newline="") as handle:
                tsv = csv.writer(handle, delimiter="\t", lineterminator="\n")
                tsv.writerows([row.keys(), row.values()])
            staged_version = path_signature(regular(staged))
            check_bindings()
            source = completed.get(workspace.name)
            if source and copy_verified_run(source, workspace, staged, row, species, reference):
                scratch = None
                print(f"Reused verified Run {workspace.name} from {source}", flush=True)
            else:
                print(f"Quantifying {workspace.name} in {workspace}", flush=True)
                subprocess.run(["bash", ENTRYPOINT], cwd=ENTRYPOINT.parent, check=True,
                               env=dict(env, gg_workspace_dir=str(workspace), TMPDIR=env.get("TMPDIR", str(workspace))))
            check_bindings()
            current = check_outputs(workspace, staged, row, species, reference, scratch)
            if current[staged] != staged_version:
                raise ValueError(f"Staged metadata replaced during quantification: {staged}")
            # Guard the handoff against a child writing back to the previous
            # Run. A single writer needs no repeated scans of older workspaces.
            for path, version in chain(previous.items(), current.items()):
                if path_signature(path) != version:
                    raise ValueError(f"Quantification output changed: {path}")
            check_bindings()
            # Only the index and launched Run directories belong at the root.
            # Check sibling names without descending into completed workspaces.
            changed = expected_entries.symmetric_difference(os.listdir(root))
            if changed:
                raise ValueError(f"Generation entry added or removed: {root / min(changed)}")
            if path_signature(index_path) != index_version or not os.path.samestat(os.fstat(stream.fileno()), index_path.stat()):
                raise ValueError(f"Completion index changed: {index_path}")
            writer.writerow([row["run"], workspace.name, Path(workspace.name) / OUTPUT])
            stream.flush()
            index_version = path_signature(index_path)
            # Drop transient cache and download entries after this Run's check.
            published = workspace / OUTPUT
            previous = {p: v for p, v in current.items()
                        if p in (workspace, staged, scratch) or p.is_relative_to(published)}
            del directories[workspace]


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, csv.Error, ValueError, TypeError, KeyError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Sequential quantification stopped. {exc}")
