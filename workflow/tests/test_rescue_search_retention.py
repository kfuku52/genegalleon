"""Predictor inputs remain reproducible without repeated permanent FASTAs."""
import gzip
import hashlib
import json
import zipfile
from pathlib import Path

import pytest

from workflow.support import rescue_prediction_cache as cache
from workflow.support import rescue_search_inputs as inputs


class Genome:
    def __init__(self, sequence="aaATGAAATAAcc"):
        self.sequence = sequence

    def fetch(self, seqid, start, end):
        assert seqid == "chr1"
        return self.sequence[start:end]

    def get_reference_length(self, seqid):
        assert seqid == "chr1"
        return len(self.sequence)


def fixture(directory):
    proteins = {"Self": {"g": "MK"}, "Relative": {"g": "ML"}}
    regions = [{"id": "q1", "donor": "Self", "query": "g"},
               {"id": "q2", "donor": "Relative", "query": "g"}]
    with gzip.open(directory / inputs.LOCAL_RECORDS, "wt") as out:
        inputs.write_record(out, inputs.local_record(1, ("chr1", 2, 11), regions, proteins, "ATGAAATAA"))
    inputs.write_genome_records(directory, regions, {"q1": "q1", "q2": "q2"}, proteins)
    (directory / "genome_prediction_query_mapping.tsv").write_text(
        "candidate\trepresentative\nq1\tq1\nq2\tq2\n")
    return proteins, regions


def test_exact_input_regeneration_and_optional_combined_diagnostics(tmp_path):
    proteins, _ = fixture(tmp_path)
    result = inputs.export_inputs(tmp_path, tmp_path / "export", Genome(), proteins, combined=True)
    assert result == {"local_windows": 1, "combined_diagnostics": True}
    export = tmp_path / "export"
    assert (export / "intervals/1/region.fa").read_bytes() == b">interval\nATGAAATAA\n"
    assert (export / "intervals/1/queries.fa").read_bytes() == b">q1\nMK\n>q2\nML\n"
    assert (export / "queries.fa").read_bytes() == b">q1\nMK\n>q2\nML\n"
    assert (export / "regions.fa").read_bytes() == b">q1\nATGAAATAA\n>q2\nATGAAATAA\n"
    assert (export / "unresolved.unique.fa").read_bytes() == b">q1\nMK\n>q2\nML\n"
    assert (export / "unresolved.fa").read_bytes() == b">q1\nMK\n>q2\nML\n"
    inputs.export_inputs(tmp_path, tmp_path / "minimal", Genome(), proteins)
    assert not (tmp_path / "minimal/regions.fa").exists()
    assert not (tmp_path / "minimal/queries.fa").exists()
    with pytest.raises(FileExistsError):
        inputs.export_inputs(tmp_path, export, Genome(), proteins)


@pytest.mark.parametrize("change", ["genome", "protein", "coordinate", "index", "schema"])
def test_changed_or_invalid_inputs_cannot_be_regenerated(tmp_path, change):
    proteins, _ = fixture(tmp_path)
    genome = Genome()
    if change == "genome":
        genome.sequence = "aaATGACATAAcc"
    elif change == "protein":
        proteins["Self"]["g"] = "MM"
    else:
        row = next(inputs.records(tmp_path / inputs.LOCAL_RECORDS))
        if change == "coordinate":
            row["end"] = 100
        elif change == "index":
            row["index"] = "../../other"
        else:
            row["schema"] = 999
        with gzip.open(tmp_path / inputs.LOCAL_RECORDS, "wt") as out:
            inputs.write_record(out, row)
    with pytest.raises(ValueError):
        inputs.export_inputs(tmp_path, tmp_path / "out", genome, proteins)


def test_genome_aliases_are_not_repeated_as_query_bodies(tmp_path):
    proteins = {"Self": {"g": "MK"}, "Relative": {"g": "MK"}}
    regions = [{"id": "q1", "donor": "Self", "query": "g"},
               {"id": "q2", "donor": "Relative", "query": "g"}]
    inputs.write_genome_records(tmp_path, regions, {"q1": "q1", "q2": "q1"}, proteins)
    rows = list(inputs.records(tmp_path / inputs.GENOME_RECORDS))
    assert len(rows) == 1 and rows[0]["candidate"] == "q1"
    (tmp_path / "genome_prediction_query_mapping.tsv").write_text(
        "candidate\trepresentative\nq1\tq1\nq2\tq1\n")
    inputs.export_inputs(tmp_path, tmp_path / "export", Genome(), proteins, combined=True)
    assert (tmp_path / "export/unresolved.fa").read_text() == ">q1\nMK\n>q2\nMK\n"


@pytest.mark.parametrize("rows", ["q1\tq2\n", "q1\tq1\nq1\tq1\n", "q1\tq1\textra\n"])
def test_invalid_aliases_cannot_recreate_diagnostic_queries(tmp_path, rows):
    proteins, _ = fixture(tmp_path)
    (tmp_path / "genome_prediction_query_mapping.tsv").write_text("candidate\trepresentative\n" + rows)
    with pytest.raises(ValueError, match="alias"):
        inputs.export_inputs(tmp_path, tmp_path / "export", Genome(), proteins, combined=True)


@pytest.mark.parametrize("retain", [False, True])
def test_successful_interval_inputs_retained_only_on_request(tmp_path, monkeypatch, retain):
    from workflow.support import rescue_gene_models as rescue
    proteins = {"Self": {"g": "MK"}}
    regions = [{"id": "q1", "donor": "Self", "query": "g"}]
    windows = {("chr1", 2, 11): regions}
    def predict(command, directory, label, stdout):
        assert (directory / "region.fa").read_text() == ">interval\nATGAAATAA\n"
        assert (directory / "queries.fa").read_text() == ">q1\nMK\n"
        Path(stdout).write_text("##PAF\tq1\t2\t0\t2\t+\tinterval\t9\t0\t6\t2\t2\t60\tcg:Z:2M\n"
                               "interval\tminiprot\tmRNA\t1\t6\t.\t+\t.\tID=MP000001;Target=q1 1 2;Identity=1\n"
                               "interval\tminiprot\tCDS\t1\t6\t.\t+\t0\tParent=MP000001\n")
    monkeypatch.setattr(rescue, "run", predict)
    result = rescue.search_intervals(tmp_path, windows, proteins, Genome(), 1, 20000, 2,
                                     retain_inputs=retain)
    assert result[0]["cds"] == [[0, 6, 0]]
    assert (tmp_path / "intervals/1/region.fa").exists() is retain
    assert (tmp_path / "intervals/1/queries.fa").exists() is retain
    assert (tmp_path / "intervals/1/models.gff").exists()
    row = next(inputs.records(tmp_path / inputs.LOCAL_RECORDS))
    assert row["region_sha256"] == inputs.sequence_sha("ATGAAATAA")


def test_compact_interval_work_is_bounded_and_archived(tmp_path, monkeypatch):
    from workflow.support import rescue_gene_models as rescue
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    destination = tmp_path / "stage"
    destination.mkdir()
    monkeypatch.setattr(rescue.tempfile, "tempdir", str(scratch))
    proteins = {"Self": {"g": "MK"}}
    windows = {("chr1", i, i + 9): [{"id": f"q{i}", "donor": "Self", "query": "g"}] for i in range(1, 17)}

    def predict(command, directory, label, stdout):
        assert directory.is_relative_to(scratch)
        assert len(list(directory.parent.iterdir())) <= 4
        assert not (destination / "intervals").exists()
        (directory / "logs").mkdir()
        (directory / "logs/miniprot.log").write_text(directory.name)
        Path(stdout).write_text("##gff-version 3\n")

    monkeypatch.setattr(rescue, "run", predict)
    assert rescue.search_intervals(destination, windows, proteins, Genome("A" * 32), 1, 20000, 2, compact=True) == []
    assert not list(scratch.iterdir())
    with zipfile.ZipFile(destination / rescue.INTERVAL_ARCHIVE) as archive:
        assert archive.testzip() is None
        assert archive.namelist() == [
            f"intervals/{i}/{member}" for i in range(1, 17) for member in ("logs/miniprot.log", "models.gff")
        ]
        for i in range(1, 17):
            assert archive.read(f"intervals/{i}/logs/miniprot.log") == str(i).encode()
            assert archive.read(f"intervals/{i}/models.gff") == b"##gff-version 3\n"


def test_archive_reports_unreadable_diagnostics(tmp_path, monkeypatch):
    from workflow.support import rescue_gene_models as rescue

    interval = tmp_path / "1"
    logs = interval / "logs"
    logs.mkdir(parents=True)
    (interval / "models.gff").write_text("##gff-version 3\n")
    scandir = rescue.os.scandir

    def unreadable(path):
        if isinstance(path, (str, Path)) and Path(path) == logs:
            raise PermissionError("Cannot read predictor logs")
        return scandir(path)

    monkeypatch.setattr(rescue.os, "scandir", unreadable)
    with zipfile.ZipFile(tmp_path / "intervals.zip", "w") as archive:
        with pytest.raises(PermissionError, match="Cannot read predictor logs"):
            rescue.archive_interval(archive, interval)
    assert (interval / "models.gff").is_file()


@pytest.mark.parametrize("compact", [False, True])
def test_failed_interval_retains_actual_inputs_and_reconstruction_record(tmp_path, monkeypatch, compact):
    from workflow.support import rescue_gene_models as rescue
    proteins = {"Self": {"g": "MK"}}
    regions = [{"id": "q1", "donor": "Self", "query": "g"}]
    def fail(*args):
        raise RuntimeError("predictor failed")
    monkeypatch.setattr(rescue, "run", fail)
    with pytest.raises(RuntimeError, match="predictor failed"):
        rescue.search_intervals(tmp_path, {("chr1", 2, 11): regions}, proteins, Genome(), 1, 20000, 1,
                                compact=compact)
    if compact:
        assert not (tmp_path / "intervals").exists()
        with zipfile.ZipFile(tmp_path / rescue.INTERVAL_ARCHIVE) as archive:
            assert archive.read("intervals/1/region.fa") == b">interval\nATGAAATAA\n"
    else:
        assert (tmp_path / "intervals/1/region.fa").read_text() == ">interval\nATGAAATAA\n"
    assert len(list(inputs.records(tmp_path / inputs.LOCAL_RECORDS))) == 1


def test_streamed_alias_expansion_preserves_full_legacy_gff_and_model_order(tmp_path):
    from workflow.support import rescue_gene_models as rescue
    source = tmp_path / "unique.gff"
    source.write_text("##gff-version 3\n##PAF\tq1\t2\t0\t2\t+\tchr1\t9\t0\t6\t2\t2\t60\tcg:Z:2M\n"
                      "chr1\tminiprot\tmRNA\t1\t6\t.\t+\t.\tID=MP000001;Target=q1 1 2;Identity=1\n"
                      "chr1\tminiprot\tCDS\t1\t6\t.\t+\t0\tParent=MP000001\n")
    aliases = {"self_alias": "q1", "relative_alias": "q1"}
    destination = tmp_path / "legacy.gff"
    rescue.expand_miniprot_queries(source, destination, aliases)
    assert "".join(rescue.expand_miniprot_lines(source, aliases)).encode() == destination.read_bytes()
    expected = rescue.read_miniprot(destination)
    actual = list(rescue.iter_miniprot(rescue.expand_miniprot_lines(source, aliases)))
    assert actual == expected
    assert [m["query"] for m in actual] == list(aliases)
    assert [m["id"] for m in actual] == ["MP000001", "MP000002"]


@pytest.mark.parametrize("newline", ["\n", "\r\n", "\r"])
def test_expansion_preserves_disjoint_paf_blocks_and_multibyte_offsets(tmp_path, newline):
    from workflow.support import rescue_gene_models as rescue

    def aligned(query, model, comment=""):
        return (f"##PAF\t{query}\t2\t0\t2\t+\tchrα\t9\t0\t6\t2\t2\t60\tcg:Z:2M\n"
                f"chrα\tminiprot\tmRNA\t1\t6\t.\t+\t.\tID={model};Target={query} 1 2;Identity=1\n"
                f"chrα\tminiprot\tCDS\t1\t6\t.\t+\t0\tParent={model}\n"
                + comment)

    source = tmp_path / "unique.gff"
    header = "##gff-version 3\n# 入力\n"
    unmapped = "##PAF\tother\t2\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n"
    original = header + aligned("q", "MP000001", "# 前\n") + unmapped + aligned("q", "MP000002")
    source.write_bytes(original.replace("\n", newline).encode())
    aliases = {"o": "other", "a": "q", "b": "q"}
    expected = (header + unmapped.replace("other", "o") +
                aligned("a", "MP000001", "# 前\n") + aligned("a", "MP000002") +
                aligned("b", "MP000003", "# 前\n") + aligned("b", "MP000004"))
    assert "".join(rescue.expand_miniprot_lines(source, aliases)) == expected


def test_expansion_rejects_input_mutation_after_indexing(tmp_path):
    from workflow.support import rescue_gene_models as rescue

    source = tmp_path / "unique.gff"
    source.write_text("##gff-version 3\n##PAF\tq\t2\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n")
    stream = rescue.expand_miniprot_lines(source, {"q": "q"})
    assert next(stream) == "##gff-version 3\n"
    with source.open("a") as output:
        output.write("# modified\n")
    with pytest.raises(OSError, match="changed during expansion"):
        list(stream)


@pytest.mark.parametrize("value", [None, [], {}, {"format": "future", "retain_search_inputs": False},
                                  {"format": [], "retain_search_inputs": False},
                                  {"format": "compact", "retain_search_inputs": 0},
                                  {"format": "compact", "retain_search_inputs": False, "unknown": True}])
def test_unknown_storage_contract_is_rejected_before_any_preparation(value, tmp_path, monkeypatch):
    from workflow.support import rescue_gene_models as rescue
    def unexpected(*args):
        raise AssertionError("Malformed storage must not prepare or publish any model")
    monkeypatch.setattr(rescue, "prepared", unexpected)
    plan = {"species": ["Self"], "request": {"output_storage": value}}
    with pytest.raises(ValueError, match="output-storage"):
        rescue.rescue(tmp_path, plan, "Self", 1)
    assert not list(tmp_path.iterdir())


def test_legacy_plans_keep_their_original_retention_contract():
    from workflow.support import rescue_gene_models as rescue
    assert rescue.output_storage({"request": {}}) == {"format": "legacy", "retain_search_inputs": True}


@pytest.mark.parametrize("command", ["export-search-inputs", "export-models"])
@pytest.mark.parametrize("location", ["worker", "other_worker", "prepared", "future_stage", "symlink"])
def test_review_export_cannot_add_unreceipted_files_to_frozen_rescue_output(tmp_path, monkeypatch, command, location):
    import sys

    from workflow.support import rescue_gene_models as rescue
    root = tmp_path / "producer"
    worker = root / "rescued/Self"
    worker.mkdir(parents=True)
    (worker / "receipt.json").write_text('{"key":"frozen","files":{"evidence.txt":"untouched"}}')
    (worker / "evidence.txt").write_text("original genomic evidence")
    locations = {"worker": worker / "export", "other_worker": root / "rescued/Other/export",
                 "prepared": root / "prepared/Self/export", "future_stage": root / "augmented/review"}
    if location == "symlink":
        alias = tmp_path / "producer_alias"
        alias.symlink_to(root, target_is_directory=True)
        destination = alias / "rescued/Self/export"
    else:
        destination = locations[location]
    before = {str(p.relative_to(root)): p.read_bytes() for p in root.rglob("*") if p.is_file()}
    before_paths = {str(p.relative_to(root)) for p in root.rglob("*")}
    monkeypatch.setattr(rescue, "load", lambda *args, **kwargs: {"species": ["Self"]})
    def unexpected(*args, **kwargs):
        raise AssertionError("Unsafe export must stop before hashing or writing producer members")
    monkeypatch.setattr(rescue, "verified", unexpected)
    monkeypatch.setattr(rescue, "rescue_key", unexpected)
    monkeypatch.setattr(sys, "argv", ["rescue_gene_models.py", command, "--output", str(root),
                                    "--task-index", "1", "--destination", str(destination)])
    with pytest.raises(ValueError, match="outside the frozen rescue output"):
        rescue.main()
    assert not destination.exists()
    assert {str(p.relative_to(root)) for p in root.rglob("*")} == before_paths
    assert {str(p.relative_to(root)): p.read_bytes() for p in root.rglob("*") if p.is_file()} == before


def screened_inputs(tmp_path, *, mutate_plan=None, command_cpus=4):
    root, current = tmp_path / "previous", tmp_path / "current"
    old = root / "miniprot_predictions" / "Self"
    (old / "logs").mkdir(parents=True)
    current.mkdir()
    for path in (old, current):
        fixture(path)
    (current / "unresolved.unique.fa").write_text(">q1\nMK\n>q2\nML\n")
    contract = cache.prediction_search_contract()
    plan = {
        "species": ["Self", "Relative"], "donors": {"Self": ["Relative"]},
        "request": {
            "rrna": {"digest": "1" * 64, "policy": {"word_size": 11}, "blastn": "blastn", "scanner": "old"},
            "sources": {"Self": {"species": "Self", "genome": "/genome", "genetic_code": 1}},
            "parameters": {"max_intron": 20000, "min_support": 1},
            "files": {"/genome": "2" * 64},
            "tools": {"miniprot": "test", "miniprot_sha256": "3" * 64, "prediction_search_contract": contract},
        },
    }
    if mutate_plan is not None:
        mutate_plan(plan["request"])
    (root / "plan.json").write_text(json.dumps(plan))
    (old / cache.SEARCH_CONTRACT_FILE).write_text(json.dumps(contract))
    index, search = cache.genome_search_commands(old, 1, command_cpus, 20000)
    (old / "logs/miniprot_index.command.json").write_text(json.dumps(index))
    (old / "logs/miniprot_genome.command.json").write_text(json.dumps(search))
    (old / "genome.unique.gff").write_text("##gff-version 3\n")
    (old / "old_accepted.json").write_text("not used")
    files = {str(p.relative_to(old)): hashlib.sha256(p.read_bytes()).hexdigest()
             for p in old.rglob("*") if p.is_file()}
    key = {"species": "Self", "plan": hashlib.sha256((root / "plan.json").read_bytes()).hexdigest()}
    (old / "receipt.json").write_text(json.dumps({"key": key, "files": files}))
    plan["request"]["screened_search_cache"] = cache.freeze_screened_search(root, ["Self", "Relative"], current)
    return plan, old, current


def test_screened_search_copies_only_exact_gff_and_fences_it_through_publication(tmp_path):
    plan, old, current = screened_inputs(tmp_path)
    plan["request"]["rrna"]["scanner"] = "new"
    plan["request"]["parameters"]["min_support"] = 3
    before = set(current.iterdir())
    proof = cache.FreshDigestBatch()
    assert cache.reuse_screened_search(plan, "Relative", current, 4, proof) == "no_checkpoint"
    assert cache.reuse_screened_search(plan, "Self", current, 4, proof) == "reused"
    result = current / "genome.unique.gff"
    assert set(current.iterdir()) - before == {result}
    assert result.read_bytes() == (old / result.name).read_bytes()
    assert not result.samefile(old / result.name)
    (old / result.name).write_text("changed")
    with pytest.raises(OSError, match="changed"):
        proof.check()


@pytest.mark.parametrize("field", ["donors", "genome", "genetic_code", "max_intron", "miniprot_sha256",
                                    "blastn", "digest", "policy", "command", "alias", "queries"])
def test_screened_search_recomputes_when_keys_or_aliases_differ(tmp_path, field):
    plan, _, current = screened_inputs(tmp_path, command_cpus=2 if field == "command" else 4)
    request = plan["request"]
    expected = "different_inputs"
    if field == "donors":
        plan["donors"]["Self"].append("Other")
    elif field == "genome":
        request["files"]["/genome"] = "4" * 64
    elif field == "genetic_code":
        request["sources"]["Self"][field] = 2
    elif field == "max_intron":
        request["species_profiles"] = {"Self": {field: 50000}}
    elif field == "miniprot_sha256":
        request["tools"][field] = "5" * 64
    elif field == "command":
        expected = "different_command"
    elif field == "alias":
        (current / "genome_prediction_query_mapping.tsv").write_text("candidate\trepresentative\nq2\tq1\n")
        expected = "different_queries"
    elif field == "queries":
        with gzip.open(current / inputs.GENOME_RECORDS, "wt") as f:
            f.write("{}\n")
        expected = "different_queries"
    else:
        request["rrna"][field] = "different"
    assert cache.reuse_screened_search(plan, "Self", current, 4, cache.FreshDigestBatch()) == expected
    assert not (current / "genome.unique.gff").exists()


@pytest.mark.parametrize("name", ["receipt.json", "genome.unique.gff", "genome_prediction_query_mapping.tsv",
                                  inputs.GENOME_RECORDS, "logs/miniprot_index.command.json", "logs/miniprot_genome.command.json",
                                  cache.SEARCH_CONTRACT_FILE, "plan.json"])
def test_screened_search_rejects_replaced_members(tmp_path, name):
    plan, old, current = screened_inputs(tmp_path)
    path = old.parents[1] / name if name == "plan.json" else old / name
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="hash mismatch"):
        cache.reuse_screened_search(plan, "Self", current, 4, cache.FreshDigestBatch())
    assert not (current / "genome.unique.gff").exists()


@pytest.mark.parametrize("replacement", [b">q1\nMK\n>q2\nMM\n", b">q1\nMK\n>q2\nML\n>x\nML\n"])
def test_screened_search_requires_real_fasta_to_match_evidence(tmp_path, replacement):
    plan, _, current = screened_inputs(tmp_path)
    (current / "unresolved.unique.fa").write_bytes(replacement)
    with pytest.raises(ValueError, match="Miniprot FASTA"):
        cache.reuse_screened_search(plan, "Self", current, 4, cache.FreshDigestBatch())


@pytest.mark.parametrize("change", [lambda r: r.pop("rrna"), lambda r: r.update(admission_cache={"root": "elsewhere"}),
                                    lambda r: r.update(screened_search_cache={"root": "elsewhere"})])
def test_screened_search_requires_direct_screened_generation(tmp_path, change):
    with pytest.raises(ValueError, match="screened Miniprot|direct prediction"):
        screened_inputs(tmp_path, mutate_plan=change)


def test_screened_search_rejects_links_and_overlapping_output(tmp_path):
    plan, old, current = screened_inputs(tmp_path)
    with pytest.raises(ValueError, match="separate"):
        cache.freeze_screened_search(old.parents[1], ["Self"], old / "another")
    gff = old / "genome.unique.gff"
    duplicate = tmp_path / "another.gff"
    gff.rename(duplicate)
    gff.symlink_to(duplicate)
    with pytest.raises(ValueError, match="Unsafe"):
        cache.reuse_screened_search(plan, "Self", current, 4, cache.FreshDigestBatch())
