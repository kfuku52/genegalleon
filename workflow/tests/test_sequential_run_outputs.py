"""Output contracts and fail-before-advance behavior of the sequential CLI."""

import gzip
import json

import pytest
from sequential_run_fixtures import OUTPUT, RUNS, SPECIES, sha
from test_quantify_sequential_runs import index
from test_quantify_sequential_runs import launch as launch
from test_quantify_sequential_runs import native_python as native_python


def test_unexpected_species_beside_native_locks_stops_before_second_run(launch):
    invoke, root, _, _ = launch
    result = invoke("unexpected_sibling")
    assert result.returncode != 0 and "Unexpected species outputs" in result.stderr, result.stderr
    assert (root / RUNS[0] / OUTPUT / "amalgkit_getfastq/Other_species").is_dir()
    assert (root.parent / "calls").read_text().splitlines() == [RUNS[0]]
    assert not index(root) and not (root / RUNS[1]).exists()


# Inject these changes before recording native merge provenance on Run two.
MERGE_CHANGES = {
    "metadata": {"run": "SRR9"},
    "excluded": {"exclusion": "yes"},
    "layout": {"lib_layout": "paired"},
    "not_sampled": {"is_sampled": "no"},
    "wrong_token": {"species_token": "Plant_two"},
    "bad_rate": {"mapping_rate": "101"},
    "other_rate": {"mapping_rate": "94"},
    "altered_instrument": {"instrument": "PacBio"},
    "altered_data_source": {"data_source": "ena"},
    "altered_biosample": {"biosample": "SAMN10000001"},
    "altered_experiment": {"experiment": "SRX3"},
    "altered_sample_group": {"sample_group": "root"},
    "introduced_fastq_ftp": {"fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR000/SRR000009/SRR000009.fastq.gz"},
    "introduced_read1_path": {"read1_path": "/private/reads.fastq.gz"},
    "introduced_gsa_status": {"gsa_selection_status": "pending_input_counts"},
    "introduced_count_status": {"Read_Count_Status": "pending_input_counts"},
    **{f"altered_{key}": {key: "1"} for key in (
        "num_fastp_in", "num_fastp_out", "bp_fastp_in", "fastp_duplication_rate", "bp_discarded",
        "num_rrna_out", "spot_length", "total_spots", "total_bases",
    )},
}


@pytest.mark.parametrize("fault", [
    "nonzero", "interrupted", "abundance", "invalid", "completion", "matrix", *MERGE_CHANGES,
    "missing_layout", "length", "missing_mapping_rate", "missing_num_fastp_in", "missing_num_fastp_out",
    "external_reads", "missing_bp_dumped", "missing_instrument", "missing_spot_length", "missing_data_source",
    "blank_duplication", "na_duplication", "absent_duplication", "raw_copy", "external_copy",
    "expanded_copy", "retimed_copy", "recompressed_copy", "truncated_copy", "generation_copy", "generation_named_copy",
    "task_tmp", "retired_tmp", "external_tmp", "legacy_source", "missing_biosample", "added_long_spot",
    "replaced_generation", "replaced_workspace", "replaced_scratch", "replaced_pool",
    "replaced_metadata", "replaced_staged", "replaced_index", "replaced_cds", "replaced_previous",
    "missing_sample_group", "missing_total_spots", "missing_total_bases", "invalid_total_spots", "invalid_total_bases",
    "extra_species", "extra_merge", "incomplete_settings", "clean", "merge_settings", "redirect_proof", "container_alias",
    "wrong_taxid", "unbound_stats", "fractional", "stats_size", "extra_file_field",
    "eff_length", "est_counts", "tpm", "wrong_gene", "wrong_source", "replaced_view", "renamed",
    "stale", "missing", "lingering", "hidden", "marker", "redirect", "map", "alias", "extra", "proof",
])
def test_failure_preserves_work_and_stops_before_next_run(launch, fault):
    invoke, root, metadata, _ = launch
    settings = {}
    if fault == "added_long_spot":
        metadata.write_text(metadata.read_text().replace("\tspot_length\t", "\t").replace("\t200\t", "\t"))
    if fault in {"external_reads", "external_copy", "external_tmp", "replaced_scratch"}:
        scratch = root.parent / "scratch"
        scratch.mkdir()
        settings["GG_COMMON_TMP_ROOT"] = str(scratch)
    result = invoke(fault, merged=MERGE_CHANGES.get(fault), **settings)
    assert result.returncode != 0
    assert (root.parent / "calls").read_text().splitlines() == list(RUNS[:2]), result.stderr
    assert [item["run"] for item in index(root)] == [RUNS[0]]
    assert (root / RUNS[0] / OUTPUT / "amalgkit_merge").is_dir()
    assert (root / RUNS[1] / OUTPUT).is_dir() and not (root / RUNS[2]).exists()
    if fault in ("lingering", "interrupted"):
        assert list(root.rglob("*.fastq.gz"))
    if fault == "renamed":
        marker, = (root / RUNS[1]).rglob("*.safely_removed")
        assert gzip.decompress(marker.read_bytes()).startswith(b"@read\n")
    if fault == "replaced_view":
        assert "Published refinement input changed" in result.stderr
    if fault in {"task_tmp", "retired_tmp", "external_tmp"}:
        leftover, = (scratch if fault == "external_tmp" else root).rglob("raw.tmp")
        assert leftover.read_bytes() == b"@read\nACTG\n+\nIIII\n" * 1024
        assert list((root / RUNS[1]).rglob("*.safely_removed"))
        assert "scratch" in result.stderr
    if fault in {"expanded_copy", "retimed_copy", "recompressed_copy", "truncated_copy"}:
        directory = root / RUNS[1] / OUTPUT / "amalgkit_getfastq" / SPECIES
        leftover = directory / RUNS[1] / "raw.tmp"
        reads = b"@read\nACTG\n+\nIIII\n" * 1024
        if fault in {"retimed_copy", "recompressed_copy"}:
            original = json.loads((directory / "getfastq_completion.json").read_bytes())["runs"][0]["files"][0]
            assert sha(leftover) != original["sha256"]
            assert (leftover.stat().st_size == original["size"]) == (fault == "retimed_copy")
            assert gzip.decompress(leftover.read_bytes()) == reads
        else:
            assert leftover.read_bytes() == (reads[:-3] if fault == "truncated_copy" else reads)
        assert list(directory.rglob("*.safely_removed"))
        assert str(leftover) in result.stderr
    if fault.startswith("introduced_"):
        field, = MERGE_CHANGES[fault]
        assert field.lower() in result.stderr
    if fault == "legacy_source":
        assert "getfastq completion" in result.stderr
    if fault == "added_long_spot":
        assert "short reads" in result.stderr
    if fault == "external_reads":
        leftover, = scratch.rglob("*.fastq.gz")
        assert leftover.name == f"{RUNS[1]}.fastq.gz" and leftover.read_bytes() == b"raw reads"
        assert str(leftover) in result.stderr
    if fault in {"raw_copy", "external_copy", "generation_copy", "generation_named_copy"}:
        name = "orphan.fastq.gz" if fault == "generation_named_copy" else "raw.tmp"
        leftover, = (scratch if fault == "external_copy" else root).rglob(name)
        if fault.startswith("generation_"):
            assert leftover.parent == root
        completion, = (root / RUNS[1]).rglob("getfastq_completion.json")
        assert sha(leftover) == json.loads(completion.read_bytes())["runs"][0]["files"][0]["sha256"]
        assert str(leftover) in result.stderr and list((root / RUNS[1]).rglob("*.safely_removed"))
    if fault.endswith("_duplication"):
        assert "fastp_duplication_rate" in result.stderr
    if fault.startswith("replaced_"):
        assert "changed" in result.stderr or "replaced" in result.stderr, result.stderr
    if fault == "length":
        assert "lengths differ" in result.stderr
    if fault.startswith(("missing_num", "missing_bp", "missing_sample", "missing_total", "missing_biosample", "altered_")) or "rate" in fault:
        field = fault.split("_", 1)[1] if fault.startswith(("missing_", "altered_")) else "mapping_rate"
        assert field in result.stderr
    if fault.startswith("invalid_"):
        assert "broken" in result.stderr
    if fault in {"extra_species", "extra_merge"}:
        assert "amalgkit_merge" in result.stderr or "merge outputs" in result.stderr
    before = {path: sha(path) for path in root.rglob("*") if path.is_file()}
    assert invoke().returncode != 0
    assert all(sha(path) == digest for path, digest in before.items())
