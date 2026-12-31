import gzip
import io
import json
import os
import subprocess
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / "support"


def make_catalog(m, plan, catalog, compressed):
    reference = catalog / "assembly" / ("full.fa.gz" if compressed else "full.fa")
    reference.parent.mkdir(parents=True, exist_ok=True)
    sequence = b">t1\nCCATGAAATAGTT\n>t2\nCATGAAAAAATAGA\n>t3\nATGAAA\n>t4\nAGTT\n"
    reference.write_bytes(gzip.compress(sequence) if compressed else sequence)
    libraries = m.read_json(plan)["libraries"]
    run = {"plan_sha256": m.digest(plan)}
    for key in ("manifest", "resolved"):
        path = catalog / (key + ".tsv")
        path.write_text("id\tlibrary\n" + "".join(f"{run['id']}\t{lib['library']}\n"
                                                 for lib in libraries for run in lib["runs"]))
        run[key] = path.name
        run[key + "_sha256"] = m.digest(path)
    m.write_json(catalog / "run.json", run)
    results = []
    (catalog / "quant").mkdir(exist_ok=True)
    for i, lib in enumerate(libraries, 1):
        result = {key: lib[key] for key in ("library", "sample", "tissue")}
        result["fit"] = {"mapped_reads": 0}
        for kind, labels in (("transcripts", ["t1", "t2", "t3", "t4"]), ("groups", ["t3", "t4"])):
            path = catalog / "quant" / (f"{i:04}.{kind}.tsv" + (".gz" if compressed else ""))
            body = (f"{kind[:-1]}\ttpm\n" + "".join(f"{label}\t0\n" for label in labels)).encode()
            path.write_bytes(gzip.compress(body) if compressed else body)
            result[kind] = path.name
        results.append(result)
    stages = {}
    for name in ("assembly", "quant"):
        stages[name] = {"complete": True, "outputs": {
            p.name: {"sha256": m.digest(p), "bytes": p.stat().st_size} for p in (catalog / name).iterdir()}}
    m.write_json(catalog / "summary.json", {"provenance": "run.json", "quant": True, "libraries": 2,
                 "quantification": results, "stages": stages})


HIT = "t1\tP12345\t99\t12\t0\t0\t1\t36\t1\t12\t1e-6\t40\t1\t12\n"


def make_models(path, species):
    from gg_mintx_aioi import digest, inventory

    path.mkdir()
    first, other = species + "_t1", species + "_t2"
    (path / "mapping.tsv").write_text(
        "product_id\ttranscript\tgroup\tstrand\tstart\tend\tbaseline_representative\tfinal_representative\tstatus\tpartial_id\n"
        f"{other}\tt2\tt3\t+\t2\t13\tt3\tt1\tcomplete_nonselected\t.\n"
        f"{first}\tt1\tt3\t+\t3\t11\tt3\tt1\tselected\t.\n"
        f".\tt3\tt3\t+\t1\t6\tt3\tt1\tpartial_nonselected\t{species}_t3\n"
        ".\tt4\tt4\t.\t.\t.\tt4\t.\tuncalled_nonselected\t.\n"
    )
    (path / "groups.tsv").write_text(
        "group\tbaseline_representative\tfinal_representative\tproduct_id\treason\tmembers\tcomplete\tpartial\n"
        f"t3\tt3\tt1\t{first}\talternate_complete\t3\t2\t1\n"
        "t4\tt4\t.\t.\tno_complete\t1\t0\t0\n")
    for kind, seq, longer in (("cds", "ATGAAATAG", "ATGAAAAAATAG"), ("cdna", "CCATGAAATAGTT", "CATGAAAAAATAGA"),
                              ("proteins", "MK", "MKK")):
        selected = f">{first}\n{seq}\n"
        (path / f"representatives.{kind}.fa").write_text(selected)
        (path / f"isoforms.{kind}.fa").write_text(selected + f">{other}\n{longer}\n")
    counts = dict(groups=2, isoforms=2, exported=1, replacements=1, partial_predictions=1, prefix=species,
                  sample_summary_sha256=digest(path.parent / "catalog/summary.json"), sha256=inventory(path))
    (path / "counts.json").write_text(json.dumps(counts))


@pytest.fixture
def job(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import gg_mintx as mintx

    plans = tmp_path / "input/mintx"
    plans.mkdir(parents=True)
    species = "Genus_species"
    (plans / "Another_species.json").write_text("{}")
    plan = plans / f"{species}.json"
    libraries = []
    for i, layout in enumerate(("PE", "SE")):
        runs = []
        for name in (("R1", "R2") if i == 0 else ("R3",)):
            run = dict(id=name, taxid=11, source="fastq", left=name + ".fq")
            (plans / run["left"]).write_text("@read\nAGA\n+\nIII\n")
            if layout == "PE":
                run["right"] = name + "_2.fq"
                (plans / run["right"]).write_text("@read\nTCT\n+\nIII\n")
            runs.append(run)
        libraries.append(dict(sample=f"a{i}", tissue=("leaf", "root")[i], library=f"lib{i}", library_type="bulk-rna",
                              taxid=11, layout=layout, orientation="unstranded", trim="auto", input_bases=0, runs=runs))
    plan.write_text(json.dumps(dict(schema=1, species="Genus species", taxid=11, libraries=libraries)))
    args = mintx.parse_args(["--plans", str(plans), "--index", "2", "--output", str(tmp_path / "output/transcriptome_assembly/mintx"),
                             "--scratch", str(tmp_path / "scratch"), "--sra-cache", str(tmp_path / "cache"),
                             "--threads", "3", "--memory-gb", "8", "--genetic-code", "1"])
    calls = []
    root = args.output / species

    def native(*argv, env):
        calls.append((argv, env.get("MINTX_VDB_LIBRARY")))
        if argv[1] == "swissprot":
            assert "--bind-query" in argv and "--no-auto-download-db" in argv
            assert argv[argv.index("--query") + 1].is_file()
            with gzip.open(argv[argv.index("--evidence-out") + 1], "wt") as stream:
                stream.write(HIT)
            return
        out = argv[argv.index("-o") + 1]
        if argv[2] == "coassemble":
            assert argv[argv.index("--plan") + 1] == plan and "--quant" in argv
            assert argv[argv.index("--max-memory") + 1] == "8G" and argv[argv.index("-t") + 1] == 3
            assert argv[argv.index("--scratch-dir") + 1].is_dir()
            make_catalog(mintx, plan, out, "--gzip" in argv)
        elif argv[2] == "products":
            assert argv[argv.index("--prefix") + 1] == species and "--complete-fallback" in argv
            make_models(out, species)
        else:
            assert argv[2] in {"postprocess", "annotate"}
            out.mkdir()
            if argv[2] == "postprocess":
                (out / "summary.json").write_text('{"markers":{"status":"assessed","complete":0,"missing":5}}')
            else:
                (out / "alignments.tsv").write_text(HIT)
                (out / "summary.json").write_text('{"annotation":{"hits":1,"mapped":1}}')
                (out / "annotations.tsv").write_text("transcript\tterm\nt1\tterm1\n")

    monkeypatch.setenv("MINTX_VDB_LIBRARY", "untrusted")
    monkeypatch.setattr(mintx, "invoke", native)
    monkeypatch.setattr(mintx, "tool_identity", lambda name: "tool-digest")
    return mintx, args, plan, root, calls


@pytest.mark.parametrize("gzip_flag", [0, 1])
def test_full_resume_products_and_optional_stages(job, gzip_flag, tmp_path):
    m, args, plan, root, calls = job
    args.gzip = gzip_flag
    m.run(args)
    assert [call[0][2] for call in calls] == ["coassemble", "products"]
    assert all(vdb is None and "--download" not in argv for argv, vdb in calls)
    assert m.read_json(root / "complete.json")["markers"] == "unmeasured"
    assert (root / "models/transcript_gene_map.tsv").read_text().splitlines()[1:] == [
        "Genus_species_t2\tGenus_species_t3\t0", "Genus_species_t1\tGenus_species_t3\t1"]
    catalog = m.inventory(root / "catalog")
    assert m.complete(root, plan)
    m.run(args)
    assert len(calls) == 2
    for fq in plan.parent.glob("*.fq"):
        fq.unlink()
    args.mode = "postprocess"
    configure_optional(args, tmp_path)
    m.run(args)
    assert [argv[1:3] for argv, _ in calls[2:]] == [
        ("workflow", "products"), ("workflow", "postprocess"), ("swissprot", "annotate"), ("workflow", "annotate")]
    assert m.inventory(root / "catalog") == catalog
    args.mode = "full"
    args.mapping.write_text("id\tterm\nx\ty\n")
    m.run(args)
    assert len(calls) == 7 and calls[-1][0][1:3] == ("workflow", "annotate")
    (root / "catalog" / "quant" / ("0001.groups.tsv.gz" if gzip_flag else "0001.groups.tsv")).write_text("changed")
    assert not m.complete(root, plan)
    with pytest.raises(ValueError, match="digest mismatch"):
        m.run(args)
    assert not (root / "complete.json").exists() and len(calls) == 7


def test_sra_permissions_and_retry(job, tmp_path, monkeypatch):
    m, args, plan, root, calls = job
    data = m.read_json(plan)
    data["libraries"][1]["runs"] = [{"id": "ERR123456", "source": "accession", "taxid": 11},
                                     {"id": "local", "source": "sra", "taxid": 11, "left": "a.sra"}]
    plan.write_text(json.dumps(data))
    (plan.parent / "a.sra").write_bytes(b"data")
    args.vdb_library = "relative"
    with pytest.raises(ValueError, match="absolute"):
        m.run(args)
    vdb = tmp_path / "libncbi-vdb.so.3"
    vdb.write_bytes(b"fixture")
    args.vdb_library = str(vdb)
    original = m.invoke

    def interrupted(*argv, **kwargs):
        original(*argv, **kwargs)
        raise subprocess.CalledProcessError(4, "mintx")

    monkeypatch.setattr(m, "invoke", interrupted)
    with pytest.raises(subprocess.CalledProcessError):
        m.run(args)
    assert not (root / "catalog.gg.json").exists()
    assert "--download" not in calls[0][0] and calls[0][1] == str(vdb)
    args.download = 1
    monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert {"--resume", "--download", "--sra-cache"} <= set(calls[1][0])
    assert calls[-1][1] is None
    (plan.parent / "a.sra").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Input changed"):
        m.run(args)
    plan.write_text(plan.read_text() + "\n")
    with pytest.raises(ValueError, match="Changed plan"):
        m.run(args)


def test_postprocess_rollback(job, monkeypatch):
    m, args, plan, root, calls = job
    args.mode = "postprocess"
    with pytest.raises(ValueError, match="verified"):
        m.run(args)
    args.mode = "full"
    m.run(args)
    saved = m.inventory(root / "models")
    args.mode = "postprocess"
    original = m.invoke

    def incomplete(*argv, **kwargs):
        original(*argv, **kwargs)
        (root / "models/isoforms.cdna.fa").write_text(">absent\nA\n")

    monkeypatch.setattr(m, "invoke", incomplete)
    with pytest.raises(ValueError, match="isoform"):
        m.run(args)
    assert m.inventory(root / "models") == saved and not (root / "complete.json").exists()
    monkeypatch.setattr(m, "invoke", original)
    m.run(args)
    assert (root / "complete.json").exists()


@pytest.mark.parametrize(("key", "value"), [("index", 0), ("index", 3), ("genetic_code", 2), ("threads", 0),
                                           ("memory_gb", -1), ("mapping", "incomplete"), ("lineage", "auto")])
def test_preflight(job, key, value):
    m, args, _, _, calls = job
    setattr(args, key, value)
    with pytest.raises(ValueError):
        m.run(args)
    assert not calls


def test_reviewed_converter(job):
    from gg_mintx_plan import convert

    table = ("run\tscientific_name\ttaxid\tlibrary_strategy\tlibrary_layout\tplatform\ttissue\texclusion\tselected\n"
             "ERR123456\tGenus species\t11\tRNA-Seq\tpaired\tILLUMINA\tflower\tno\t1\n"
             "ERR123457\tGenus species\t11\tRNA-Seq\tsingle\tILLUMINA\tleaf\texcluded\t0\n")
    libraries = convert(io.StringIO(table))["libraries"]
    assert len(libraries) == 1 and libraries[0]["runs"][0]["id"] == "ERR123456"
    with pytest.raises(ValueError, match="Duplicate accession"):
        convert(io.StringIO(table.replace("ERR123457", "ERR123456")))
    for invalid in ("excluded\t1", "unknown", "ERRbad", "ONT", "invalid"):
        previous = {"excluded\t1": "excluded\t0", "unknown": "flower", "ERRbad": "ERR123456",
                    "ONT": "ILLUMINA", "invalid": "paired"}[invalid]
        with pytest.raises(ValueError):
            convert(io.StringIO(table.replace(previous, invalid)))


def test_documented_plan_and_rejected_inputs(job, tmp_path):
    m, _, _, _, _ = job
    docs = (SUPPORT.parents[1] / "docs/optional-backends.md").read_text()
    example = docs.split("`" * 3 + "json\n")[1].split("`" * 3)[0]
    plan = tmp_path / "Arabidopsis_thaliana.json"
    plan.write_text(example)
    sources, reads = m.validate_plan(plan)
    assert sources == {"fastq", "sra", "accession"} and len(reads) == 5
    for key, value in (("id", "F2"), ("taxid", 1), ("source", "unknown"), ("right", "reads/f1_R1.fq.gz")):
        data = json.loads(example)
        data["libraries"][0]["runs"][0][key] = value
        plan.write_text(json.dumps(data))
        with pytest.raises(ValueError):
            m.validate_plan(plan)


@pytest.mark.parametrize("broken", ["quant/0001.transcripts.tsv.gz", "summary.json", "run.json", "assembly/full.fa.gz"])
def test_catalog_needs_positive_native_evidence(job, monkeypatch, broken):
    m, args, _, root, calls = job
    original = m.invoke

    def incomplete(*argv, **kwargs):
        original(*argv, **kwargs)
        path = root / "catalog" / broken
        if broken == "run.json":
            path.write_text('{"plan_sha256":"other"}')
        elif broken == "summary.json":
            path.write_text('{"status":"partial"}')
        else:
            path.unlink()

    monkeypatch.setattr(m, "invoke", incomplete)
    with pytest.raises((ValueError, FileNotFoundError)):
        m.run(args)
    assert len(calls) == 1 and not (root / "catalog.gg.json").exists()
    assert not (root / "complete.json").exists()


@pytest.mark.parametrize("stage", ["models", "assessment"])
def test_replacement_after_native_validation(job, monkeypatch, tmp_path, stage):
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    m.run(args)
    previous = m.inventory(root / stage)
    receipt = root / f"{stage}.gg.json"
    saved = receipt.read_bytes()
    args.mode = "postprocess"
    validator = "export" if stage == "models" else "check_postprocessing"
    original = getattr(m, validator)

    def replace(directory, *values, **kwargs):
        result = original(directory, *values, **kwargs)
        if directory.name == stage:
            (directory / ("counts.json" if stage == "models" else "summary.json")).write_text('{"status":"pending"}')
        return result

    with monkeypatch.context() as patch:
        patch.setattr(m, validator, replace)
        with pytest.raises(ValueError, match="changed"):
            m.run(args)
    assert not m.complete(root, plan) and not (root / "complete.json").exists()
    assert m.inventory(root / stage) == previous and receipt.read_bytes() == saved
    m.run(args)
    assert m.complete(root, plan) and sum(argv[2] == "coassemble" for argv, _ in calls) == 1


def test_interrupted_products_restore_and_retry(job):
    m, args, plan, root, calls = job
    m.run(args)
    original = m.inventory(root / "models")
    (root / "models").rename(root / ".models.previous")
    (root / "models").mkdir()
    (root / "models/partial").write_text("interrupted")
    m.write_json(root / ".models.pending", {"path": str(root / "models"), "previous": m.read_json(root / "models.gg.json")})
    m.run(args)
    assert len(calls) == 2 and m.complete(root, plan)
    assert original == m.inventory(root / "models")
    saved, = root.glob(".models.interrupted-*/models/partial")
    assert saved.read_text() == "interrupted"


def test_shell_resources_and_index_validation(tmp_path):
    core = SUPPORT.parent / "core/gg_transcriptome_generation_core.sh"
    (tmp_path / "input/mintx").mkdir(parents=True)
    script = """
set -euo pipefail
gg_support_dir=$1
source "$1/gg_util.sh"
GG_CORE_SOURCE_ONLY=1 source "$2"
GG_ARRAY_TASK_ID=2
GG_COMMON_TMP_ROOT=workspace
gg_workspace_input_dir=$PWD/input
gg_workspace_output_dir=$PWD/output
gg_workspace_downloads_dir=$PWD/downloads
GG_MEM_TOOL_GB=2
GG_TASK_CPUS=1
genetic_code=1
run_mintx_species
"""
    result = subprocess.run(["bash", "-c", script, "_", SUPPORT, core], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode != 0 and "MinTx array index 2 outside" in result.stderr
    assert not (tmp_path / "output").exists()


@pytest.mark.parametrize("mode", ["full", "postprocess"])
def test_untracked_files_survive_retries(job, mode):
    module, args, _, root, calls = job
    module.run(args)
    (root / "models/notes").write_text("keep")
    before = module.inventory(root / "models")
    args.mode = mode
    with pytest.raises(ValueError, match="Untracked"):
        module.run(args)
    assert module.inventory(root / "models") == before
    assert len(calls) == 2


@pytest.mark.parametrize("damage", [
    "one_library", "other_library", "log", "receipt", "missing_receipt", "missing_quant_receipt",
    "digest", "bytes", "manifest", "resolved", "no_manifest", "no_resolved", "no_assembly", "unverified_reference",
    "wrong_sample", "wrong_tissue", "duplicate", "swapped", "missing_fit", "missing_group", "input_reads",
    "run_table_library", "run_group_sample", "fit_library", "table_library", "summary_resolved", "table_failed", "run_species", "summary_taxid", "fit_layout",
    "only_header", "bad_value", "wrong_table_library", "provenance", "quant", "no_manifest_sha", "no_resolved_sha",
])
def test_native_receipts_and_library_coverage(job, monkeypatch, damage):
    module, args, _, root, calls = job
    original = module.invoke
    catalog = root / "catalog"

    def damaged(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "coassemble":
            return
        run = module.read_json(catalog / "run.json")
        summary = module.read_json(catalog / "summary.json")
        quant = summary["stages"]["quant"]
        results = summary["quantification"]
        first, second = results
        table = catalog / "quant" / first["transcripts"]
        entry = quant["outputs"][table.name]
        if damage == "one_library":
            results.pop()
        elif damage == "other_library":
            second["library"] = "other"
        elif damage == "log":
            first["transcripts"] = "quant.log"
        elif damage == "receipt":
            quant["complete"] = False
        elif damage == "missing_receipt":
            del summary["stages"]
        elif damage == "missing_quant_receipt":
            del summary["stages"]["quant"]
        elif damage in ("manifest", "resolved"):
            run[damage + "_sha256"] = "0" * 64
        elif damage in ("no_manifest", "no_resolved", "no_manifest_sha", "no_resolved_sha"):
            del run[damage.removeprefix("no_").replace("_sha", "_sha256")]
        elif damage == "no_assembly":
            del summary["stages"]["assembly"]
        elif damage == "unverified_reference":
            summary["stages"]["assembly"]["outputs"]["full.fa.gz"]["sha256"] = "0" * 64
        elif damage in ("wrong_sample", "wrong_tissue"):
            key = damage.removeprefix("wrong_")
            first[key] = second[key]
        elif damage == "duplicate":
            second["groups"] = first["groups"]
        elif damage == "swapped":
            first["transcripts"], second["transcripts"] = second["transcripts"], first["transcripts"]
        elif damage == "missing_fit":
            del first["fit"]
        elif damage == "fit_library":
            first["fit"]["library"] = second["library"]
        elif damage == "fit_layout":
            first["fit"]["layout"] = "SE"
        elif damage == "summary_taxid":
            summary["taxid"] = 12
        elif damage == "run_species":
            run["species"] = "Other species"
        elif damage in ("run_table_library", "run_group_sample"):
            key, kind = ("library", "transcripts") if damage == "run_table_library" else ("sample", "groups")
            name = first[kind]
            repeated = dict(quant["outputs"][name])
            repeated[key] = second[key]
            run["stages"] = {"quant": {"complete": True, "outputs": {name: repeated}}}
        elif damage == "table_library":
            entry["library"] = second["library"]
        elif damage == "table_failed":
            entry["status"] = "incomplete"
        elif damage == "summary_resolved":
            summary["resolved_sha256"] = "0" * 64
        elif damage == "missing_group":
            del quant["outputs"][first["groups"]]
        elif damage in ("input_reads", "only_header", "bad_value", "wrong_table_library"):
            content = {"input_reads": b"transcript\tinput_reads\nt1\t10\n", "only_header": b"transcript\ttpm\n",
                       "bad_value": b"transcript\ttpm\nt1\tnan\n",
                       "wrong_table_library": b"library\ttranscript\ttpm\nlib1\tt1\t9\n"}
            table.write_bytes(gzip.compress(content[damage]))
            entry.update(sha256=module.digest(table), bytes=table.stat().st_size)
        elif damage == "provenance":
            summary["provenance"] = "other.json"
        elif damage == "quant":
            summary["quant"] = False
        elif damage == "bytes":
            entry["bytes"] += 1
        else:
            entry["sha256"] = "0" * 64
        module.write_json(catalog / "run.json", run)
        module.write_json(catalog / "summary.json", summary)

    monkeypatch.setattr(module, "invoke", damaged)
    with pytest.raises(ValueError):
        module.run(args)
    assert len(calls) == 1 and not (root / "catalog.gg.json").exists() and not (root / "complete.json").exists()
    args.mode = "postprocess"
    with pytest.raises(ValueError, match="verified"):
        module.run(args)
    args.mode = "full"
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert "--resume" in calls[1][0]


def configure_optional(args, tmp_path):
    args.db_dir = tmp_path / "db"
    args.db_dir.mkdir()
    (args.db_dir / "markers").write_text("marker")
    args.lineage = "plants"
    args.mapping, args.swissprot_fasta = tmp_path / "terms.tsv", tmp_path / "sprot.fa"
    args.mapping.write_text("id\tterm\n")
    args.swissprot_fasta.write_text(">prot\nMAT\n")


@pytest.mark.parametrize("option,stage", [
    ("--db-dir", "assessment"), ("--swissprot-fasta", "evidence"), ("--mapping", "functions"),
])
@pytest.mark.parametrize("mode", ["full", "postprocess"])
def test_reference_replacement_during_production(job, tmp_path, monkeypatch, option, stage, mode):
    m, args, plan, root, calls = job
    monkeypatch.chdir(tmp_path)
    if mode == "postprocess":
        m.run(args)
        for read in plan.parent.glob("*.fq"):
            read.unlink()
    configure_optional(args, tmp_path)
    args = m.parse_args(["--plans", "input/mintx", "--index", "2", "--output", str(args.output),
                         "--scratch", "scratch", "--sra-cache", "cache", "--threads", "3",
                         "--memory-gb", "8", "--genetic-code", "1", "--mode", mode,
                         "--db-dir", "db", "--lineage", "plants", "--swissprot-fasta", "sprot.fa",
                         "--mapping", "terms.tsv", "--source", "Swiss-Prot"])
    native = m.invoke
    reference = tmp_path / {"assessment": "db/markers", "evidence": "sprot.fa", "functions": "terms.tsv"}[stage]
    original = reference.read_bytes()

    def replace_reference(*argv, **kwargs):
        if option in argv:
            supplied = argv[argv.index(option) + 1]
            assert supplied == (reference.parent if stage == "assessment" else reference)
            replacement = tmp_path / "replacement"
            replacement.write_bytes(original + b"changed\n")
            replacement.replace(reference)
        native(*argv, **kwargs)

    monkeypatch.setattr(m, "invoke", replace_reference)
    with pytest.raises(ValueError, match="reference"):
        m.run(args)
    assert not (root / f"{stage}.gg.json").exists() and not (root / "complete.json").exists()
    reference.write_bytes(original)
    monkeypatch.setattr(m, "invoke", native)
    args.mode = "full"
    m.run(args)
    assert m.complete(root, plan)
    assert sum(option in argv for argv, _ in calls) == 2
    assert sum(argv[2] == "coassemble" for argv, _ in calls) == 1
    previous = len(calls)
    m.run(args)
    assert len(calls) == previous and m.complete(root, plan)
    # A failed forced refresh must preserve the previous verified generation.
    receipt = root / f"{stage}.gg.json"
    saved = receipt.read_bytes(), m.inventory(root / stage)
    args.mode = "postprocess"
    monkeypatch.setattr(m, "invoke", replace_reference)
    with pytest.raises(ValueError, match="reference"):
        m.run(args)
    assert (receipt.read_bytes(), m.inventory(root / stage)) == saved
    assert not (root / "complete.json").exists()
    reference.write_bytes(original)
    monkeypatch.setattr(m, "invoke", native)
    args.mode = "full"
    m.run(args)
    assert m.complete(root, plan)
    reference.write_bytes(original + b"changed\n")
    assert not m.complete(root, plan)


@pytest.mark.parametrize(("command", "directory", "section"), [
    ("postprocess", "assessment", "markers"), ("annotate", "functions", "annotation"),
])
@pytest.mark.parametrize("damage", ["log", "no_result", "incomplete"])
def test_native_optional_results(job, monkeypatch, tmp_path, command, directory, section, damage):
    module, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    original = module.invoke

    def damaged(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[1:3] == ("workflow", command):
            summary = root / directory / "summary.json"
            (summary.parent / "run.log").write_text("finished")
            if damage in ("log", "no_result"):
                (summary.parent / "alignments.tsv").unlink(missing_ok=True)
            if damage == "log":
                summary.unlink()
            elif damage == "incomplete":
                module.write_json(summary, {section: {"complete": False, "hits": 2}})
            else:
                module.write_json(summary, {"complete": True})

    monkeypatch.setattr(module, "invoke", damaged)
    with pytest.raises(ValueError):
        module.run(args)
    assert not (root / (directory + ".gg.json")).exists() and not (root / "complete.json").exists()
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert module.complete(root, plan)
    assert sum(argv[2] == "coassemble" for argv, _ in calls) == 1


@pytest.mark.parametrize("command", [("workflow", "products"), ("workflow", "postprocess"),
                                     ("swissprot", "annotate"), ("workflow", "annotate")])
@pytest.mark.parametrize("error", [False, True])
def test_postprocessing_cannot_modify_catalog(job, monkeypatch, tmp_path, command, error):
    module, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    module.run(args)
    catalog = root / "catalog"
    saved = module.inventory(catalog)
    receipt = (root / "catalog.gg.json").read_bytes()
    for path in plan.parent.glob("*.fq"):
        path.unlink()
    args.mode = "postprocess"
    original = module.invoke

    def mutating(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[1:3] == command:
            (catalog / "run.json").write_text("changed")
            (catalog / "assembly/full.fa.gz").unlink()
            if error:
                raise subprocess.CalledProcessError(9, "mintx")

    monkeypatch.setattr(module, "invoke", mutating)
    with pytest.raises((ValueError, subprocess.CalledProcessError)):
        module.run(args)
    assert not (root / "complete.json").exists()
    assert module.inventory(catalog) == saved and (root / "catalog.gg.json").read_bytes() == receipt
    monkeypatch.setattr(module, "invoke", original)
    module.run(args)
    assert module.complete(root, plan)
    assert sum(argv[2] == "coassemble" for argv, _ in calls) == 1


@pytest.mark.parametrize(("filename", "before", "after"), [
    ("counts.json", '"replacements": 1', '"replacements": 0'),
    ("groups.tsv", "alternate_complete", "baseline_complete"),
    ("groups.tsv", "t4\tt4\t.\t.", "t4\tt4\tt4\tGenus_species_t4"),
    ("mapping.tsv", ".\tt4\tt4", "bogus\tt4\tt4"),
    ("mapping.tsv", "t4\t.\tuncalled", "t4\tt4\tuncalled"),
    ("mapping.tsv", "t4\t.\t.\t.\tt4", "t4\t+\t0\t3\tt4"),
    ("counts.json", '"exported": 1', '"exported": 2'),
    ("counts.json", '"isoforms": 2', '"isoforms": 1'),
    ("counts.json", '"partial_predictions": 1', '"partial_predictions": 0'),
    ("counts.json", '"prefix": "Genus_species"', '"prefix": "Other_species"'),
    ("groups.tsv", "3\t2\t1", "3\t1\t1"),
    ("groups.tsv", "t3\tt1", "t3\tt2"),
    ("mapping.tsv", "t2\tt3", "t1\tt3"),
    ("mapping.tsv", "\tt1\tselected", "\tt2\tselected"),
])
def test_product_counts_and_group_consistency(job, monkeypatch, filename, before, after):
    module, args, _, root, _ = job
    original = module.invoke

    def inconsistent(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "products":
            path = root / "models" / filename
            assert before in path.read_text()
            path.write_text(path.read_text().replace(before, after))
            if filename != "counts.json":
                counts = module.read_json(path.parent / "counts.json")
                counts["sha256"][filename] = module.digest(path)
                module.write_json(path.parent / "counts.json", counts)

    monkeypatch.setattr(module, "invoke", inconsistent)
    with pytest.raises(ValueError):
        module.run(args)
    assert not (root / "models.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("compressed", [0, 1])
def test_native_quantification_reports_zero_counts_and_preserves_receipts(job, compressed):
    module, args, plan, root, _ = job
    args.gzip = compressed
    module.run(args)
    assert module.complete(root, plan)
    catalog = root / "catalog"
    raw = (catalog / "summary.json").read_bytes()
    assert all(lib["fit"]["mapped_reads"] == 0 for lib in json.loads(raw)["quantification"])
    args.mode = "postprocess"
    module.run(args)
    assert (catalog / "summary.json").read_bytes() == raw


@pytest.mark.parametrize("section,key,bad,good", [
    ("fit", "measured", 0, 1), ("fit", "measured", "false", "true"),
    ("fit", "is_partial", "1", "0"), ("quant", "complete", False, True),
    ("quant", "complete", "0", "1"), ("assembly", "status", "failed", "success"),
    ("assembly", "status", "pending", "complete"), ("quant", "status", "pending", "completed"),
    ("fit", "status", "pending", "ok"), ("fit", "status", "queued", "success"),
])
def test_native_catalog_status(job, monkeypatch, section, key, bad, good):
    m, args, plan, root, calls = job
    native = m.invoke

    def declare(*argv, **kwargs):
        native(*argv, **kwargs)
        if argv[2] == "coassemble":
            path = root / "catalog" / ("summary.json" if section == "fit" else "run.json")
            data = m.read_json(path)
            record = (data["quantification"][0]["fit"] if section == "fit"
                      else data.setdefault("stages", {}).setdefault(section, {}))
            record[key] = good if "--resume" in argv else bad
            m.write_json(path, data)

    monkeypatch.setattr(m, "invoke", declare)
    with pytest.raises(ValueError):
        m.run(args)
    assert len(calls) == 1 and not (root / "catalog.gg.json").exists()
    m.run(args)
    assert "--resume" in calls[1][0] and m.complete(root, plan)


def test_input_reads_are_not_quantification(job, monkeypatch):
    m, args, plan, root, calls = job
    original = m.invoke

    def input_counts(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            catalog = root / "catalog"
            m.write_json(catalog / "run.json", {"plan_sha256": m.digest(plan),
                         "stages": {"quant": {"complete": True}}})
            m.write_json(catalog / "summary.json", {"quantification": [
                {"library": lib, "input_reads": 15} for lib in ("lib0", "lib1")]})

    monkeypatch.setattr(m, "invoke", input_counts)
    with pytest.raises(ValueError):
        m.run(args)
    assert len(calls) == 1 and not (root / "catalog.gg.json").exists()


@pytest.mark.parametrize("kind", ["markers", "annotation"])
@pytest.mark.parametrize("skipped", [True, False])
def test_empty_optional_tables(job, tmp_path, kind, skipped):
    m, *_ = job
    directory = tmp_path / kind
    directory.mkdir()
    (directory / "report.tsv").write_text("marker_id\tstatus\n" if kind == "markers" else "transcript\tterm\n")
    if skipped:
        m.write_json(directory / "summary.json", {"status": "skipped"})
    with pytest.raises(ValueError):
        m.check_postprocessing(directory, kind)


@pytest.mark.parametrize("damage", ["omitted", "unrelated"])
def test_complete_set_must_match_catalog(job, monkeypatch, damage):
    m, args, _, root, _ = job
    original = m.invoke

    def changed(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "products":
            return
        models = root / "models"
        mapping = models / "mapping.tsv"
        if damage == "omitted":
            mapping.write_text("".join(row for row in mapping.read_text().splitlines(True) if "\tt2\t" not in row))
            groups = models / "groups.tsv"
            groups.write_text(groups.read_text().replace("3\t2\t1", "2\t1\t1"))
            for path in models.glob("isoforms.*.fa"):
                path.write_bytes(path.with_name(path.name.replace("isoforms", "representatives")).read_bytes())
            m.write_json(models / "counts.json", {"selected": 1})
        else:
            mapping.write_text(mapping.read_text().replace("\tt2\t", "\tother\t"))

    monkeypatch.setattr(m, "invoke", changed)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "models.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("invalid", ["padded", "reverse", "tissue", "taxon"])
def test_ambiguous_reviewed_metadata(job, invalid):
    from gg_mintx_plan import convert

    header = "run\tscientific_name\ttaxid\tlibrary_strategy\tlibrary_layout\tplatform\ttissue\texclusion\tselected\n"
    selected = "ERR123456\tGenus species\t11\tRNA-Seq\tpaired\tILLUMINA\tflower\tno\t1\n"
    excluded = " ERR123456 \tGenus species\t11\tRNA-Seq\tpaired\tILLUMINA\tflower\texcluded\t0\n"
    rows = {"padded": selected + excluded, "reverse": excluded + selected,
            "tissue": selected.replace("flower", "."), "taxon": selected.replace("Genus species", "Genus sp.")}
    with pytest.raises(ValueError):
        convert(io.StringIO(header + rows[invalid]))


@pytest.mark.parametrize(("cpu", "ram", "cap", "expected"), [
    ("2", "6", "14", ("6", "10")), ("0", "1", "9", ("8", "9")), ("1", "1", "14", ("7", "14")),
    ("8", "2", "14", None), ("2", "16", "14", None), ("-1", "0", "14", None), ("0", "bad", "14", None),
])
def test_mintx_core_reservations(tmp_path, cpu, ram, cap, expected):
    core = SUPPORT.parent / "core/gg_transcriptome_generation_core.sh"
    source = core.read_text()
    route = source[source.index('if [[ "${requested_assembly_method}" == mintx ]]'):source.index("# Setting modes")]
    script = """
set -eu
gg_support_dir=$1
source "$1/gg_util.sh"
GG_CORE_SOURCE_ONLY=1 source "$2"
GG_ARRAY_TASK_ID=2
GG_COMMON_TMP_ROOT=workspace
gg_workspace_input_dir=$PWD/input
gg_workspace_output_dir=$PWD/output
gg_workspace_downloads_dir=$PWD/downloads
GG_MEM_TOTAL_GB=16
GG_MEM_TOOL_RESERVE_GB=2
GG_TASK_CPUS=8
assembly_cpu_offset=$3
assembly_ram_offset=$4
GG_MEM_TOOL_GB=$5
genetic_code=1
requested_assembly_method=mintx
python() { printf '%s\\n' "$@" > cli.args; }
""" + route + "exit 39"
    result = subprocess.run(["bash", "-c", script, "_", SUPPORT, core, cpu, ram, cap],
                            cwd=tmp_path, text=True, capture_output=True)
    if expected is None:
        assert result.returncode != 0 and not (tmp_path / "cli.args").exists()
    else:
        assert result.returncode == 0, result.stderr
        args = (tmp_path / "cli.args").read_text().splitlines()
        assert args[0] == str(SUPPORT / "gg_mintx.py")
        assert args[args.index("--index") + 1] == "2"
        assert (args[args.index("--threads") + 1], args[args.index("--memory-gb") + 1]) == expected


@pytest.mark.parametrize("when", ["after", "during", "resume"])
def test_local_reads_cannot_trade_places(job, monkeypatch, when):
    m, args, plan, root, _ = job
    left, right = plan.parent / "R1.fq", plan.parent / "R1_2.fq"
    one, two = plan.parent / "one", plan.parent / "two"
    left.rename(one)
    right.rename(two)
    left.symlink_to(one)
    right.symlink_to(two)
    original = m.invoke

    def swap():
        left.unlink()
        right.unlink()
        left.symlink_to(two)
        right.symlink_to(one)

    def coassembly(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            if when == "during":
                swap()
            if when == "resume":
                raise subprocess.CalledProcessError(1, "coassemble")

    try:
        monkeypatch.setattr(m, "invoke", coassembly)
        if when == "after":
            m.run(args)
            swap()
        elif when == "resume":
            with pytest.raises(subprocess.CalledProcessError):
                m.run(args)
            swap()
            monkeypatch.setattr(m, "invoke", original)
        with pytest.raises(ValueError):
            m.run(args)
        assert not (root / "complete.json").exists()
        assert one.read_text().startswith("@read\nAGA") and two.read_text().startswith("@read\nTCT")
    finally:
        left.unlink(missing_ok=True)
        right.unlink(missing_ok=True)


@pytest.mark.parametrize("damage", ["unreported", "unrelated", "removed", "exchanged", "hash", "summary", "baseline"])
def test_product_provenance_even_with_matching_counts(job, monkeypatch, damage):
    m, args, _, root, _ = job
    original = m.invoke

    def inconsistent(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "products":
            return
        models = root / "models"
        counts = m.read_json(models / "counts.json")
        mapping = models / "mapping.tsv"
        if damage == "removed":
            mapping.write_text("".join(line for line in mapping.read_text().splitlines(True) if "\tt2\t" not in line))
            groups = models / "groups.tsv"
            groups.write_text(groups.read_text().replace("3\t2\t1", "2\t1\t1"))
            for path in models.glob("isoforms.*.fa"):
                path.write_bytes(path.with_name(path.name.replace("isoforms", "representatives")).read_bytes())
            counts["isoforms"] = 1
        elif damage == "exchanged":
            for path in models.glob("*.cdna.fa"):
                path.write_text(path.read_text().replace("CCATGAAATAGTT", "AAAA"))
        elif damage == "unrelated":
            mapping.write_text(mapping.read_text().replace("\tt2\t", "\tother\t"))
        elif damage == "baseline":
            mapping.write_text(mapping.read_text().replace("\tt3\tt1\tpartial_nonselected", "\tt2\tt1\tpartial_nonselected"))
        for key in counts["sha256"]:
            counts["sha256"][key] = m.digest(models / key)
        if damage == "hash":
            counts["sha256"]["groups.tsv"] = "0" * 64
        elif damage == "unreported":
            del counts["sha256"]["isoforms.cds.fa"]
        elif damage == "summary":
            counts["sample_summary_sha256"] = "0" * 64
        m.write_json(models / "counts.json", counts)

    monkeypatch.setattr(m, "invoke", inconsistent)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "models.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("problem", ["bad_hits", "bad_alignments", "skipped", "empty", "missing_hits", "zero",
                                    "unmeasured_fit", "unmeasured_annotation", "unmeasured_term",
                                    "unmeasured_transcripts", "unmeasured_groups"])
def test_native_headerless_annotation(job, monkeypatch, tmp_path, problem):
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    original = m.invoke

    def annotate(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble" and problem == "unmeasured_fit":
            path = root / "catalog/summary.json"
            summary = m.read_json(path)
            summary["quantification"][0]["fit"]["status"] = "unmeasured"
            m.write_json(path, summary)
        if argv[2] == "coassemble" and problem in {"unmeasured_transcripts", "unmeasured_groups"}:
            path = root / "catalog/summary.json"
            summary = m.read_json(path)
            name = summary["quantification"][0][problem.removeprefix("unmeasured_")]
            table = path.parent / "quant" / name
            rows = gzip.decompress(table.read_bytes()).decode().splitlines()
            rows[0] += "\tstatus"
            table.write_bytes(gzip.compress(("\n".join([rows[0], *(r + "\tunmeasured" for r in rows[1:])]) + "\n").encode()))
            summary["stages"]["quant"]["outputs"][name].update(sha256=m.digest(table), bytes=table.stat().st_size)
            m.write_json(path, summary)
        if argv[1] == "swissprot":
            if problem in ("bad_hits", "zero", "unmeasured_annotation"):
                data = b"query\thit\n" if problem == "bad_hits" else b""
                (root / "evidence/hits.tsv.gz").write_bytes(gzip.compress(data))
            if problem == "missing_hits":
                (root / "evidence/hits.tsv.gz").write_bytes(b"")
        elif argv[2] == "annotate":
            functions = root / "functions"
            if problem == "unmeasured_term":
                (functions / "annotations.tsv").write_text("transcript\tterm\tstatus\nt1\tterm1\tunmeasured\n")
            if problem == "skipped":
                m.write_json(functions / "summary.json", {"annotation": {"status": "skipped"}})
            if problem in ("empty", "zero", "bad_alignments", "unmeasured_annotation"):
                (functions / "alignments.tsv").write_text("one\ttwo\n" if problem == "bad_alignments" else "")
                (functions / "annotations.tsv").write_text("transcript\tterm\n")
                annotation = {"hits": 0, "mapped": 0}
                if problem == "unmeasured_annotation":
                    annotation["status"] = "unmeasured"
                m.write_json(functions / "summary.json", {"annotation": annotation})

    monkeypatch.setattr(m, "invoke", annotate)
    if problem == "zero":
        m.run(args)
        assert m.complete(root, plan)
    else:
        with pytest.raises(ValueError):
            m.run(args)
        assert not (root / "functions.gg.json").exists() and not (root / "complete.json").exists()
        if problem in ("bad_hits", "missing_hits"):
            assert calls[-1][0][1] == "swissprot" and not (root / "evidence.gg.json").exists()
        if problem in {"unmeasured_fit", "unmeasured_transcripts", "unmeasured_groups"}:
            assert not (root / "catalog.gg.json").exists()
        if problem.startswith("unmeasured"):
            problem = "valid" if problem == "unmeasured_term" else "zero"
            m.run(args)
            assert m.complete(root, plan)


@pytest.mark.parametrize("status", ["skipped", "partial", "unmeasured", None])
def test_markers_require_assessed_status(job, tmp_path, status):
    m, *_ = job
    markers = tmp_path / "assessment"
    markers.mkdir()
    m.write_json(markers / "summary.json", {"markers": {"status": status, "complete": 0, "missing": 5}})
    with pytest.raises(ValueError):
        m.check_postprocessing(markers, "markers")


def test_selected_plan_species_and_index_must_agree(job):
    m, args, plan, root, calls = job
    (plan.parent / ".draft.json").write_text("{}")
    args.index = 1
    (plan.parent / "Another_species.json").write_bytes(plan.read_bytes())
    with pytest.raises(ValueError, match="species"):
        m.run(args)
    assert not calls and not root.exists()
    args.index = 2
    m.run(args)
    assert m.complete(root, plan)
    assert calls[0][0][calls[0][0].index("--plan") + 1] == plan


@pytest.mark.parametrize("when", ["tool_identity", "intent", "coassembly"])
def test_plan_replacement_cannot_change_the_approved_species(job, monkeypatch, when):
    m, args, plan, root, calls = job
    original = plan.read_bytes()
    other = json.loads(original)
    other.update(species="Different species", taxid=22)
    for library in other["libraries"]:
        library["taxid"] = 22
        for run in library["runs"]:
            run["taxid"] = 22

    def replace():
        replacement = plan.with_suffix(".new")
        replacement.write_text(json.dumps(other))
        replacement.replace(plan)

    identify, write, invoke = m.tool_identity, m.write_json, m.invoke

    def identify_tool(name):
        replace()
        return identify(name)

    def write_intent(path, data):
        write(path, data)
        if path.name == "coassemble.json":
            replace()

    def assemble(*argv, **kwargs):
        replace()
        invoke(*argv, **kwargs)
        plan.write_bytes(original)

    with monkeypatch.context() as patch:
        if when == "tool_identity":
            patch.setattr(m, "tool_identity", identify_tool)
        elif when == "intent":
            patch.setattr(m, "write_json", write_intent)
        else:
            patch.setattr(m, "invoke", assemble)
        with pytest.raises(ValueError, match="plan"):
            m.run(args)
    assert not (root / "catalog.gg.json").exists() and not (root / "complete.json").exists()
    if when != "coassembly":
        assert not calls and not (root / "catalog").exists()
    plan.write_bytes(original)
    m.run(args)
    assert m.complete(root, plan) and m.read_json(root / "catalog.gg.json")["identity"]["plan_sha256"] == m.digest(plan)


def refresh_receipt(m, root, key, **inputs):
    name = m.STAGES[key]
    receipt = root / f"{name}.gg.json"
    record = m.read_json(receipt)
    record["inputs"].update(inputs)
    record["files"] = m.inventory(root / name)
    m.write_json(receipt, record)
    done = root / "complete.json"
    m.write_json(done, {**m.read_json(done), key: m.digest(receipt)})


@pytest.mark.parametrize("case", ["pending", "duplicate", "missing", "table", "measurement", "identity", "valid"])
def test_repeated_quantification(job, monkeypatch, tmp_path, case):
    import sys

    m, args, plan, root, calls = job
    native = m.invoke
    catalog = root / "catalog"
    receipt, done = root / "catalog.gg.json", root / "complete.json"

    def repeat(change):
        run = m.read_json(catalog / "run.json")
        results = m.read_json(catalog / "summary.json")["quantification"]
        assert all(row["fit"]["mapped_reads"] == 0 for row in results)
        if change == "pending":
            results[1]["fit"]["status"] = "pending"
        elif change == "duplicate":
            results[1] = results[0]
        elif change == "missing":
            results.pop()
        elif change == "table":
            results[0]["groups"] = results[1]["groups"]
        elif change == "measurement":
            results[1]["fit"]["mapped_reads"] = 1
        elif change == "identity":
            results[1]["fit"]["library_id"] = "lib0"
        else:
            results.reverse()
        m.write_json(catalog / "run.json", {**run, "quantification": results})

    def produce(*argv, **kwargs):
        native(*argv, **kwargs)
        if argv[2] == "coassemble":
            repeat("valid" if "--resume" in argv else case)

    monkeypatch.setattr(m, "invoke", produce)
    if case != "valid":
        with pytest.raises(ValueError):
            m.run(args)
        assert len(calls) == 1 and not receipt.exists() and not done.exists()
    m.run(args)
    assert m.complete(root, plan)
    if case != "valid":
        assert "--resume" in calls[1][0]
        # Recreate an older producer's consistent hashes, including the model binding.
        repeat(case)
        m.write_json(receipt, {**m.read_json(receipt), "files": m.inventory(catalog)})
        m.write_json(done, {**m.read_json(done), "catalog": m.digest(receipt)})
        refresh_receipt(m, root, "models", catalog=m.digest(receipt))
    report = tmp_path / "progress.tsv"
    subprocess.run([sys.executable, SUPPORT / "transcriptome_assembly_output_summary.py",
                    "--dir_transcriptome_assembly", args.output.parent, "--mode", "mintx", "--out", report],
                   cwd=tmp_path, check=True)
    assert report.read_text().splitlines()[-1] == f"Genus_species\t2\t{int(case == 'valid')}"
    for path in plan.parent.glob("*.fq"):
        path.unlink()
    args.mode = "postprocess"
    calls.clear()
    if case == "valid":
        m.run(args)
        assert m.complete(root, plan) and [cmd[2] for cmd, _ in calls] == ["products"]
    else:
        with pytest.raises(ValueError):
            m.run(args)
        assert not done.exists() and not calls


def test_repeated_quant_receipts_on_progress_and_replay(job):
    m, args, plan, root, calls = job
    m.run(args)
    catalog = root / "catalog"
    run = m.read_json(catalog / "run.json")
    run["stages"] = m.read_json(catalog / "summary.json")["stages"]
    entry = run["stages"]["quant"]["outputs"]["0001.transcripts.tsv.gz"]
    # Simulate an older producer that certified the entire catalog by hash.
    for library in ("lib0", "lib1"):
        entry["library_id"] = library
        m.write_json(catalog / "run.json", run)
        receipt = root / "catalog.gg.json"
        done = root / "complete.json"
        m.write_json(receipt, {**m.read_json(receipt), "files": m.inventory(catalog)})
        m.write_json(done, {**m.read_json(done), "catalog": m.digest(receipt)})
        refresh_receipt(m, root, "models", catalog=m.digest(receipt))
        assert m.complete(root, plan) == (library == "lib0")
    args.mode = "postprocess"
    with pytest.raises(ValueError, match="mismatched native transcripts"):
        m.run(args)
    assert len(calls) == 2 and not done.exists()


@pytest.mark.parametrize("key", ["models", "markers", "annotation", "evidence"])
def test_progress_rejects_mixed_catalog_generations(job, tmp_path, monkeypatch, key):
    import sys

    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    m.run(args)
    old = root.rename(tmp_path / "old")
    native = m.invoke

    def second(*argv, **kwargs):
        native(*argv, **kwargs)
        if argv[2] == "coassemble":
            summary = root / "catalog/summary.json"
            m.write_json(summary, {**m.read_json(summary), "generation": 2})

    monkeypatch.setattr(m, "invoke", second)
    m.run(args)
    assert m.complete(root, plan)
    name = m.STAGES[key]
    (root / name).rename(tmp_path / "current")
    (old / name).rename(root / name)
    (old / f"{name}.gg.json").replace(root / f"{name}.gg.json")
    done = root / "complete.json"
    m.write_json(done, {**m.read_json(done), key: m.read_json(old / "complete.json")[key]})
    before = m.inventory(root)
    report = tmp_path / "progress.tsv"
    subprocess.run([sys.executable, SUPPORT / "transcriptome_assembly_output_summary.py",
                    "--dir_transcriptome_assembly", args.output.parent, "--gg_workspace_input_dir", plan.parent.parent,
                    "--mode", "mintx", "--out", report], cwd=tmp_path, check=True)
    assert report.read_text().splitlines()[-1] == "Genus_species\t2\t0"
    assert before == m.inventory(root)
    calls.clear()
    m.run(args)
    assert m.complete(root, plan) and all(argv[2] != "coassemble" for argv, _ in calls)


@pytest.mark.parametrize("damage", ["groups", "native_summary", "summary", "evidence", "missing_evidence",
                                    "missing_annotation", "baseline", "isoforms"])
def test_completion_checks_product_inputs_and_contents(job, tmp_path, damage):
    m, args, plan, root, calls = job
    if damage in {"evidence", "missing_annotation", "missing_evidence"}:
        configure_optional(args, tmp_path)
    m.run(args)
    done = root / "complete.json"
    catalog, models = root / "catalog", root / "models"
    counts = models / "counts.json"
    if damage == "groups":
        summary = m.read_json(catalog / "summary.json")
        for row in summary["quantification"]:
            table = catalog / "quant" / row["groups"]
            table.write_bytes(gzip.compress(b"group\ttpm\nt4\t0\n"))
            summary["stages"]["quant"]["outputs"][table.name].update(sha256=m.digest(table), bytes=table.stat().st_size)
        m.write_json(catalog / "summary.json", summary)
        receipt = root / "catalog.gg.json"
        m.write_json(receipt, {**m.read_json(receipt), "files": m.inventory(catalog)})
        m.write_json(done, {**m.read_json(done), "catalog": m.digest(receipt)})
        checksum = m.digest(catalog / "summary.json")
        m.write_json(counts, {**m.read_json(counts), "sample_summary_sha256": checksum})
        refresh_receipt(m, root, "models", catalog=m.digest(receipt), summary=checksum)
    elif damage in {"summary", "evidence"}:
        refresh_receipt(m, root, "models" if damage == "summary" else "annotation", **{damage: "0" * 64})
    elif damage.startswith("missing_"):
        m.write_json(done, {**m.read_json(done), damage.removeprefix("missing_"): "unmeasured"})
    else:
        if damage == "baseline":
            mapping = models / "transcript_gene_map.tsv"
            mapping.write_text(mapping.read_text().replace("\t1\n", "\t0\n"))
        elif damage == "isoforms":
            (models / "isoforms.cds.fa").write_bytes((models / "representatives.cds.fa").read_bytes())
        else:
            m.write_json(counts, {**m.read_json(counts), "sample_summary_sha256": "0" * 64})
        refresh_receipt(m, root, "models")
    assert not m.complete(root, plan)
    calls.clear()
    if damage in {"groups", "native_summary", "baseline", "isoforms"}:
        with pytest.raises(ValueError):
            m.run(args)
        assert not calls and not done.exists()
        if damage == "groups":
            return
        args.mode = "postprocess"
    m.run(args)
    assert m.complete(root, plan) and all(argv[2] != "coassemble" for argv, _ in calls)


@pytest.mark.parametrize("location", ["relative", "catalog", "plan"])
def test_progress_requires_replay_locations(job, tmp_path, location):
    import sys

    m, args, plan, root, calls = job
    m.run(args)
    before = m.inventory(root)
    original_plan = plan.read_bytes()
    if location == "catalog":
        args.output = tmp_path / "moved/mintx"
        args.output.mkdir(parents=True)
        root = root.rename(args.output / root.name)
    elif location == "plan":
        args.plans = tmp_path / "copied/mintx"
        args.plans.mkdir(parents=True)
        plan = args.plans / plan.name
        plan.write_bytes(original_plan)
        args.index = 1
    report = tmp_path / "progress.tsv"
    result = subprocess.run([sys.executable, SUPPORT / "transcriptome_assembly_output_summary.py",
                             "--dir_transcriptome_assembly", args.output.parent.relative_to(tmp_path),
                             "--gg_workspace_input_dir", plan.parent.parent.relative_to(tmp_path),
                             "--mode", "mintx", "--out", report], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    args.mode = "postprocess"
    if location != "relative":
        snapshot = m.read_plan(plan)
        with pytest.raises(ValueError, match="location"):
            m.coassemble(args, root, snapshot, *m.validate_plan(snapshot), "tool-digest", {})
    assert [argv[2] for argv, _ in calls] == ["coassemble", "products"]
    assert before == m.inventory(root) and original_plan == plan.read_bytes()
    assert report.read_text().splitlines()[-1] == f"Genus_species\t{args.index}\t{int(location == 'relative')}"


def test_progress_uses_selected_plan_and_verified_receipts(job, tmp_path):
    import sys

    m, args, plan, root, _ = job
    m.run(args)
    (plan.parent / ".draft.json").write_text("{}")
    report = tmp_path / "progress.tsv"
    for state in ("1", "0"):
        if state == "0":
            (root / "catalog/summary.json").write_text("{}")
        result = subprocess.run([sys.executable, SUPPORT / "transcriptome_assembly_output_summary.py",
                                 "--dir_transcriptome_assembly", args.output.parent,
                                 "--gg_workspace_input_dir", plan.parent.parent, "--mode", "mintx", "--out", report],
                                cwd=tmp_path, text=True, capture_output=True)
        assert result.returncode == 0, result.stderr
        assert report.read_text().splitlines() == ["species\tGG_ARRAY_TASK_ID\tmintx", "Another_species\t1\t0",
                                                  f"Genus_species\t2\t{state}"]


def test_negative_strand_cdna_can_be_oriented(job, monkeypatch):
    m, args, plan, root, _ = job
    original = m.invoke

    def oriented(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            reference = root / "catalog/assembly/full.fa.gz"
            reference.write_bytes(gzip.compress(gzip.decompress(reference.read_bytes()).replace(
                b"CATGAAAAAATAGA", b"TCTATTTTTTCATG")))
            summary = m.read_json(root / "catalog/summary.json")
            summary["stages"]["assembly"]["outputs"][reference.name].update(
                sha256=m.digest(reference), bytes=reference.stat().st_size)
            m.write_json(root / "catalog/summary.json", summary)
            return
        models = root / "models"
        mapping = models / "mapping.tsv"
        mapping.write_text(mapping.read_text().replace("t2\tt3\t+", "t2\tt3\t-"))
        counts = m.read_json(models / "counts.json")
        counts["sha256"][mapping.name] = m.digest(mapping)
        m.write_json(models / "counts.json", counts)

    monkeypatch.setattr(m, "invoke", oriented)
    m.run(args)
    assert m.complete(root, plan)


@pytest.mark.parametrize("stage", ["catalog", "models", "complete"])
def test_r3_unowned_completion(job, stage):
    m, args, _, root, calls = job
    root.mkdir(parents=True)
    (root / "complete.json").write_bytes(b'{"other":"retain"}\n')
    if stage != "complete":
        (root / stage).mkdir()
        (root / stage / "notes").write_bytes(b"untouched")
    os.utime(root, (1000, 1000))
    timestamp = root.stat().st_mtime_ns
    before = m.inventory(root)
    with pytest.raises(ValueError):
        m.run(args)
    assert before == m.inventory(root) and not calls
    assert root.stat().st_mtime_ns == timestamp


@pytest.mark.parametrize("damage", ["generic", "generic_tables", "input_fit", "failed_fit", "duplicate", "foreign", "missing", "extra_table",
                                    "manifest_omit", "manifest_swap", "resolved_substitute", "resolved_repeat",
                                    "resolved_conflict", "table_conflict", "rejected_fit"])
def test_r3_catalog_membership(job, monkeypatch, damage):
    m, args, plan, root, calls = job
    original = m.invoke

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "coassemble":
            return
        catalog = root / "catalog"
        run = m.read_json(catalog / "run.json")
        summary = m.read_json(catalog / "summary.json")
        if damage.startswith(("manifest", "resolved")):
            field = damage.split("_")[0]
            path = catalog / run[field]
            text = path.read_text()
            changed = {"manifest_omit": text.replace("R2\tlib0\n", ""),
                       "manifest_swap": text.replace("R2\tlib0", "R2\tlib1"),
                       "resolved_substitute": text.replace("R2", "other"),
                       "resolved_repeat": text + "R2\tlib0\n",
                       "resolved_conflict": "run_id\tid\tlibrary\nR1\tR1\tlib0\nR2\tother\tlib0\nR3\tR3\tlib1\n"}
            path.write_text(changed[damage])
            run[field + "_sha256"] = m.digest(path)
            m.write_json(catalog / "run.json", run)
            return
        outputs = summary["stages"]["quant"]["outputs"]
        for library in summary["quantification"]:
            if damage in ("input_fit", "generic"):
                library["fit"] = {"input_reads": 10}
            if damage == "failed_fit":
                library["fit"]["status"] = "unsuccessful"
            if damage == "rejected_fit":
                library["fit"]["status"] = "rejected"
            for kind in ("transcripts", "groups"):
                path = catalog / "quant" / library[kind]
                rows = gzip.decompress(path.read_bytes()).decode().splitlines(True)
                if damage in ("generic", "generic_tables"):
                    rows = ["metric\tcount\ninput_reads\t10\n"]
                elif damage == "table_conflict":
                    rows = ["library_id\t" + rows[0], *("lib0\t" + line for line in rows[1:])]
                elif damage == "duplicate":
                    rows.append(rows[-1])
                elif damage == "foreign":
                    rows[-1] = "other\t0\n"
                elif damage == "missing" and kind == "transcripts":
                    rows.pop()
                elif damage == "extra_table":
                    path = path.with_name(f"0003.{kind}.tsv.gz")
                path.write_bytes(gzip.compress("".join(rows).encode()))
                outputs[path.name] = {"bytes": path.stat().st_size, "sha256": m.digest(path)}
        m.write_json(catalog / "summary.json", summary)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "catalog.gg.json").exists() and not (root / "complete.json").exists()
    assert len(calls) == 1 and plan.is_file()


@pytest.mark.parametrize("damage", ["header", "substitute", "alignment_only", "unmeasured", "status_only", "no_terms", "no_query",
                                    "failed_markers", "invalid_score", "missing_complete", "no_mapping_result",
                                    "rejected_annotation"])
def test_r3_optional_measurements(job, monkeypatch, tmp_path, damage):
    m, args, _, root, _ = job
    configure_optional(args, tmp_path)
    original = m.invoke
    header = "\t".join(f"column{i}" for i in range(14)) + "\n"

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if damage in ("status_only", "missing_complete"):
            if argv[2] == "postprocess":
                markers = {"status": "assessed"}
                if damage == "missing_complete":
                    markers["missing"] = 5
                m.write_json(root / "assessment/summary.json", {"markers": markers})
            return
        if damage == "failed_markers":
            if argv[2] == "postprocess":
                m.write_json(root / "assessment/summary.json", {"status": "unsuccessful",
                             "markers": {"status": "assessed", "complete": 0, "missing": 5}})
            return
        if damage == "invalid_score":
            invalid = HIT.replace("1e-6", "-1")
            if argv[1] == "swissprot":
                (root / "evidence/hits.tsv.gz").write_bytes(gzip.compress(invalid.encode()))
            if argv[1:3] == ("workflow", "annotate"):
                (root / "functions/alignments.tsv").write_text(invalid)
            return
        if argv[1] == "swissprot" and damage == "header":
            (root / "evidence/hits.tsv.gz").write_bytes(gzip.compress(header.encode()))
        elif argv[1:3] == ("workflow", "annotate"):
            directory = root / "functions"
            if damage == "alignment_only":
                for path in directory.iterdir():
                    if path.name != "alignments.tsv":
                        path.unlink()
            elif damage == "unmeasured":
                m.write_json(directory / "summary.json", {"annotation": {"hits": 0}})
            elif damage == "no_terms":
                (directory / "annotations.tsv").unlink()
            elif damage == "no_mapping_result":
                (directory / "annotations.tsv").unlink()
                m.write_json(directory / "summary.json", {"annotation": {"hits": 1, "mapped": 0}})
            elif damage == "rejected_annotation":
                m.write_json(directory / "summary.json", {"annotation": {"status": "rejected", "hits": 1, "mapped": 1}})
            elif damage == "no_query":
                (directory / "annotations.tsv").write_text("transcript\tterm\nunknown\tterm1\n")
            else:
                (directory / "alignments.tsv").write_text(header if damage == "header" else HIT.replace("t1", "t2"))

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "complete.json").exists()
    marker_failure = damage in ("status_only", "failed_markers", "missing_complete")
    assert not (root / ("assessment.gg.json" if marker_failure else "functions.gg.json")).exists()


@pytest.mark.parametrize("damage", ["truncated", "selected_only", "exchanged", "protein", "interval", "strand", "partial_id"])
def test_r3_coding_association(job, monkeypatch, damage):
    m, args, _, root, _ = job
    original = m.invoke

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "products":
            return
        models = root / "models"
        if damage == "selected_only":
            for path in models.glob("*.cds.fa"):
                path.write_text(path.read_text().replace("ATGAAATAG\n", "A\n"))
        elif damage in ("truncated", "exchanged"):
            for path in models.glob("*.cds.fa"):
                text = path.read_text().replace("ATGAAATAG", "@").replace("ATGAAAAAATAG", "ATGAAATAG")
                path.write_text(text.replace("@", "A" if damage == "truncated" else "ATGAAAAAATAG"))
        elif damage == "protein":
            for path in models.glob("*.proteins.fa"):
                path.write_text(path.read_text().replace("MK\n", "MM\n"))
        else:
            path = models / "mapping.tsv"
            old, new = {"interval": ("+\t3\t11", "+\t4\t12"), "strand": ("+\t3", "-\t3"),
                        "partial_id": ("Genus_species_t3", "wrong")}[damage]
            assert old in path.read_text()
            path.write_text(path.read_text().replace(old, new))
        counts = m.read_json(models / "counts.json")
        counts["sha256"] = {name: m.digest(models / name) for name in counts["sha256"]}
        m.write_json(models / "counts.json", counts)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "models.gg.json").exists() and not (root / "complete.json").exists()


@pytest.mark.parametrize("collision", ["scratch", "cache", "database", "vdb", "sibling", "link"])
def test_native_inputs_outside_writable_paths(job, collision, tmp_path):
    m, args, plan, root, calls = job
    m.run(args)
    if collision == "scratch":
        args.scratch = plan.parent
    elif collision == "cache":
        args.sra_cache = root / "models"
    elif collision == "database":
        args.db_dir, args.lineage = args.output, "plants"
    elif collision == "vdb":
        data = m.read_json(plan)
        data["libraries"][1]["runs"] = [dict(id="ERR123456", source="accession", taxid=11)]
        plan.write_text(json.dumps(data))
        args.vdb_library = str(root / "models/counts.json")
    else:
        configure_optional(args, tmp_path)
        args.mapping = args.output / "Other_species/terms.tsv"
        args.mapping.parent.mkdir()
        args.mapping.write_text("id\tterm\n")
        if collision == "link":
            alias = tmp_path / "terms"
            alias.symlink_to(args.mapping)
            args.mapping = alias
    before = m.inventory(root)
    try:
        with pytest.raises(ValueError, match="overlap"):
            m.run(args)
        assert before == m.inventory(root) and len(calls) == 2
    finally:
        if collision == "link":
            args.mapping.unlink()


def test_completion_survives_untracked_catalog_file(job):
    m, args, _, root, calls = job
    m.run(args)
    (root / "catalog/notes").write_text("keep")
    before = m.inventory(root)
    with pytest.raises(ValueError):
        m.run(args)
    assert before == m.inventory(root) and len(calls) == 2


def test_r3_unowned_transaction_preserves_completion(job):
    m, args, _, root, calls = job
    m.run(args)
    (root / "models/notes").write_text("personal")
    m.write_json(root / ".models.pending", {"path": str(root / "models")})
    before = m.inventory(root)
    with pytest.raises(ValueError):
        m.run(args)
    assert m.inventory(root) == before and len(calls) == 2


@pytest.mark.parametrize("conflict", [False, True])
def test_r3_library_identity_across_native_records(job, monkeypatch, conflict):
    m, args, plan, root, _ = job
    original = m.invoke

    def reordered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "coassemble":
            return
        catalog = root / "catalog"
        run = m.read_json(catalog / "run.json")
        resolved = m.read_json(plan)
        if conflict:
            resolved["libraries"][0]["runs"][1]["library"] = "lib1"
        else:
            summary = m.read_json(catalog / "summary.json")
            summary["quantification"].reverse()
            m.write_json(catalog / "summary.json", summary)
        path = catalog / "resolved.json"
        m.write_json(path, resolved)
        run.update(resolved=path.name, resolved_sha256=m.digest(path))
        m.write_json(catalog / "run.json", run)

    monkeypatch.setattr(m, "invoke", reordered)
    if conflict:
        with pytest.raises(ValueError):
            m.run(args)
        assert not (root / "catalog.gg.json").exists()
    else:
        m.run(args)
        assert m.complete(root, plan)


@pytest.mark.parametrize("field", ["manifest", "resolved"])
@pytest.mark.parametrize("change", ["library_type", "orientation", "trim", "input_bases", "run", "tsv", "split", "empty"])
def test_approved_library_settings_and_grouping(job, monkeypatch, field, change):
    m, args, plan, root, calls = job
    catalog = root / "catalog"
    original = m.invoke

    def replace_receipt(invalid):
        native = m.read_json(catalog / "run.json")
        data = m.read_json(plan)
        first = data["libraries"][0]
        path = catalog / f"{field}.json"
        if change == "tsv":
            path = path.with_suffix(".tsv")
            orientation = "reverse" if invalid else "unstranded"
            path.write_text("id\tlibrary\torientation\nR1\tlib0\tunstranded\n"
                            f"R2\tlib0\t{orientation}\nR3\tlib1\tunstranded\n")
        else:
            if invalid:
                if change == "split":
                    data["libraries"].append({**first, "runs": [first["runs"].pop()]})
                elif change == "empty":
                    data["libraries"].append({**first, "library": "extra", "runs": []})
                elif change == "run":
                    first["runs"][1]["trim"] = "off"
                else:
                    first[change] = {"orientation": "reverse", "trim": "off", "library_type": "other",
                                     "input_bases": 12345}[change]
            m.write_json(path, data)
        native.update({field: path.name, field + "_sha256": m.digest(path)})
        m.write_json(catalog / "run.json", native)

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            replace_receipt("--resume" not in argv)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    receipt = root / "catalog.gg.json"
    done = root / "complete.json"
    assert not receipt.exists() and not done.exists()
    m.run(args)
    assert "--resume" in calls[1][0] and m.complete(root, plan)

    # Simulate a catalog certified by a previous producer, with fresh hashes.
    replace_receipt(True)
    m.write_json(receipt, {**m.read_json(receipt), "files": m.inventory(catalog)})
    m.write_json(done, {**m.read_json(done), "catalog": m.digest(receipt)})
    assert not m.complete(root, plan)
    args.mode = "postprocess"
    with pytest.raises(ValueError):
        m.run(args)
    assert len(calls) == 3 and not done.exists()


@pytest.mark.parametrize("changes", ["one_library", "all_libraries"])
def test_group_abundance_matches_export(job, monkeypatch, changes):
    m, args, _, root, calls = job
    original = m.invoke

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            catalog = root / "catalog"
            summary = m.read_json(catalog / "summary.json")
            for row in summary["quantification"]:
                table = catalog / "quant" / row["groups"]
                table.write_bytes(gzip.compress(b"group\ttpm\nt3\t0\n"))
                summary["stages"]["quant"]["outputs"][table.name].update(
                    sha256=m.digest(table), bytes=table.stat().st_size)
                if changes == "one_library":
                    break
            m.write_json(catalog / "summary.json", summary)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "complete.json").exists()
    assert len(calls) == (1 if changes == "one_library" else 2)


def test_consistent_run_ids_and_measured_zero_results(job, tmp_path, monkeypatch):
    m, args, plan, root, _ = job
    configure_optional(args, tmp_path)
    original = m.invoke

    def measured(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "coassemble":
            catalog = root / "catalog"
            run = m.read_json(catalog / "run.json")
            resolved = catalog / run["resolved"]
            resolved.write_text("run_id\tid\tlibrary_id\nR1\tR1\tlib0\nR2\tR2\tlib0\nR3\tR3\tlib1\n")
            run["resolved_sha256"] = m.digest(resolved)
            m.write_json(catalog / "run.json", run)
        elif argv[2] == "postprocess":
            counts = {"single_copy": 0, "duplicated": 0, "missing": 5}
            m.write_json(root / "assessment/summary.json", {"markers": {"status": "assessed", "counts": counts}})
        elif argv[1:3] == ("workflow", "annotate"):
            (root / "functions/annotations.tsv").write_text("transcript\tterm\n")
            m.write_json(root / "functions/summary.json", {"annotation": {"hits": 1, "mapped": 0}})

    monkeypatch.setattr(m, "invoke", measured)
    m.run(args)
    assert m.complete(root, plan)


@pytest.mark.parametrize("change", ["mates", "technical", "source", "se_right", "local_sra", "accession", "absolute",
                                    "outside", "assigned", "no_archive", "escape", "nested_cache", "alias", "linked",
                                    "wrong_cached_target", "shared_archive", "separate_archives", "missing_file",
                                    "same_resolution", "split_resolution"])
def test_resolved_reads_match_approved_plan(job, monkeypatch, tmp_path, change):
    m, args, plan, root, calls = job
    original = m.invoke
    if change not in {"mates", "technical", "source", "se_right", "absolute"}:
        data = m.read_json(plan)
        run = data["libraries"][1]["runs"][0]
        if change == "local_sra":
            run.update(source="sra", left="archive.sra")
            (plan.parent / run["left"]).write_bytes(b"archive")
        else:
            run.update(id="ERR123456", source="accession")
            del run["left"]
            data["libraries"][1]["runs"].append(dict(id="local", source="sra", taxid=11, left="ERR123456.sra"))
            if change in {"shared_archive", "separate_archives"}:
                data["libraries"][1]["runs"].append(dict(id="ERR654321", source="accession", taxid=11))
            (plan.parent / "ERR123456.sra").write_bytes(b"local")
            (tmp_path / "ERR123456.sra").write_bytes(b"other")
        m.write_json(plan, data)
        args.vdb_library = tmp_path / "libncbi-vdb.so.3"
        args.vdb_library.write_bytes(b"fixture")

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "coassemble":
            return
        catalog = root / "catalog"
        record = m.read_json(catalog / "run.json")
        data = m.read_json(plan)
        first, second = data["libraries"][0]["runs"]
        single = data["libraries"][1]["runs"][0]
        if change == "mates":
            first["left"], first["right"] = first["right"], first["left"]
        elif change == "technical":
            first["left"] = second["left"]
        elif change == "source":
            single["source"] = "sra"
        elif change == "se_right":
            single["right"] = first["right"]
        elif change == "local_sra":
            single["left"] = "other.sra"
        elif change == "absolute":
            first.update(left=str(plan.parent / first["left"]), right=str(plan.parent / first["right"]))
        else:
            single["source"] = "sra"
            base = {"outside": tmp_path, "assigned": plan.parent, "escape": args.sra_cache / "..",
                    "nested_cache": args.sra_cache / single["id"]}.get(change, args.sra_cache)
            if change != "no_archive":
                single["left"] = str(base / "ERR123456.sra")
            if change in {"same_resolution", "split_resolution"}:
                Path(single["left"]).write_bytes(b"manifest reads")
                manifest = catalog / "manifest.json"
                m.write_json(manifest, data)
                record.update(manifest=manifest.name, manifest_sha256=m.digest(manifest))
                if change == "split_resolution":
                    nested = base / single["id"] / "ERR123456.sra"
                    nested.parent.mkdir()
                    nested.write_bytes(b"different reads")
                    single["left"] = str(nested)
            elif change in {"shared_archive", "separate_archives"}:
                archive = Path(single["left"])
                archive.write_bytes(b"download")
                other = base / "ERR654321.sra"
                if change == "shared_archive":
                    other.hardlink_to(archive)
                else:
                    other.write_bytes(b"second")
                data["libraries"][1]["runs"][-1].update(source="sra", left=str(other))
                manifest = catalog / "manifest.json"
                m.write_json(manifest, data)
                record.update(manifest=manifest.name, manifest_sha256=m.digest(manifest))
            elif change in {"accession", "nested_cache"}:
                base.mkdir(exist_ok=True)
                Path(single["left"]).write_bytes(b"download")
            elif change == "alias":
                Path(single["left"]).symlink_to(plan.parent / "ERR123456.sra")
            elif change == "linked":
                Path(single["left"]).hardlink_to(plan.parent / "ERR123456.sra")
            elif change == "wrong_cached_target":
                other = base / "ERR654321.sra"
                other.write_bytes(b"other run")
                Path(single["left"]).symlink_to(other)
        path = catalog / "resolved.json"
        m.write_json(path, data)
        record.update(resolved=path.name, resolved_sha256=m.digest(path))
        m.write_json(catalog / "run.json", record)

    monkeypatch.setattr(m, "invoke", altered)
    if change in {"absolute", "accession", "nested_cache", "separate_archives", "same_resolution"}:
        m.run(args)
        for read in [*plan.parent.glob("*.fq"), *plan.parent.glob("*.sra"), *args.sra_cache.rglob("*.sra")]:
            read.unlink()
        args.sra_cache = tmp_path / "different-cache"
        args.mode = "postprocess"
        m.run(args)
        assert m.complete(root, plan) and [call[0][2] for call in calls] == ["coassemble", "products", "products"]
        if change == "same_resolution":
            monkeypatch.chdir(tmp_path)
            assert m.complete(root.relative_to(tmp_path), plan.relative_to(tmp_path))
            # A prior producer could certify a split resolution with valid hashes.
            catalog = root / "catalog"
            resolved = catalog / "resolved.json"
            data = m.read_json(resolved)
            run = data["libraries"][1]["runs"][0]
            run["left"] = str(Path(run["left"]).parent / run["id"] / "ERR123456.sra")
            m.write_json(resolved, data)
            native = catalog / "run.json"
            m.write_json(native, {**m.read_json(native), "resolved_sha256": m.digest(resolved)})
            receipt = root / "catalog.gg.json"
            m.write_json(receipt, {**m.read_json(receipt), "files": m.inventory(catalog)})
            done = root / "complete.json"
            m.write_json(done, {**m.read_json(done), "catalog": m.digest(receipt)})
            assert not m.complete(root, plan)
            with pytest.raises(ValueError, match="Conflicting SRA archives"):
                m.run(args)
            assert not done.exists() and len(calls) == 3
    else:
        try:
            with pytest.raises(ValueError):
                m.run(args)
        finally:
            if change == "shared_archive":
                (args.sra_cache / "ERR654321.sra").unlink(missing_ok=True)
            if change in {"alias", "linked", "wrong_cached_target"}:
                (args.sra_cache / "ERR123456.sra").unlink(missing_ok=True)
        assert not (root / "catalog.gg.json").exists() and not (root / "complete.json").exists()
        monkeypatch.setattr(m, "invoke", original)
        m.run(args)
        assert "--resume" in calls[1][0] and m.complete(root, plan)


@pytest.mark.parametrize(("column", "status", "valid"), [
    ("status", "skipped", "ok"), ("status", "failed", "ok"), ("status", "pending", "ok"),
    ("is_complete", False, True), ("measured", False, True), ("is_partial", True, False),
    ("is_complete", 0, 1), ("measured", 0, 1), ("is_partial", 1, 0),
])
@pytest.mark.parametrize("field", ["manifest", "resolved"])
@pytest.mark.parametrize("format", ["json", "tsv"])
def test_technical_run_status(job, monkeypatch, field, format, column, status, valid):
    m, args, plan, root, calls = job
    original = m.invoke

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] != "coassemble":
            return
        catalog = root / "catalog"
        record = m.read_json(catalog / "run.json")
        path = catalog / f"{field}.{format}"
        if format == "json":
            data = m.read_json(plan)
            data["libraries"][0]["runs"][1][column] = status
            m.write_json(path, data)
        else:
            path.write_text(f"id\tlibrary\t{column}\texit_code\nR1\tlib0\t{valid}\t0\n"
                            f"R2\tlib0\t{str(status).lower()}\t0\nR3\tlib1\t{valid}\t0\n")
        record[field] = path.name
        record[field + "_sha256"] = m.digest(path)
        m.write_json(catalog / "run.json", record)

    monkeypatch.setattr(m, "invoke", altered)
    with pytest.raises(ValueError):
        m.run(args)
    assert not (root / "catalog.gg.json").exists() and not (root / "complete.json").exists()
    status = valid
    m.run(args)
    assert "--resume" in calls[1][0] and m.complete(root, plan)


@pytest.mark.parametrize("change", ["missing", "duplicate", "too_many", "counts", "total",
                                    "failed_counts", "partial_counts", "zero", "valid"])
def test_optional_assessment_counts(job, monkeypatch, tmp_path, change):
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    original = m.invoke
    evidence = HIT + HIT.replace("t1", "t2")

    def altered(*argv, **kwargs):
        original(*argv, **kwargs)
        if argv[2] == "postprocess":
            counts = dict(total=5, complete=2, single_copy=1, duplicated=1, fragmented=1, missing=2)
            if change == "counts":
                counts["complete"] = 1
            elif change == "total":
                counts["total"] = 6
            elif change == "failed_counts":
                counts["status"] = "failed"
            elif change == "partial_counts":
                counts["is_partial"] = 1
            elif change == "zero":
                counts = dict(complete=0, missing=5, success=True)
            m.write_json(root / "assessment/summary.json", {"markers": {"status": "assessed", "counts": counts}})
        elif argv[1] == "swissprot":
            (root / "evidence/hits.tsv.gz").write_bytes(gzip.compress(evidence.encode()))
        elif argv[2] == "annotate":
            directory = root / "functions"
            (directory / "alignments.tsv").write_text(evidence)
            rows = {"missing": "", "duplicate": "t1\tterm1\n"}.get(change, "t2\tterm2\n")
            (directory / "annotations.tsv").write_text("transcript\tterm\nt1\tterm1\n" + rows)
            m.write_json(directory / "summary.json", {"annotation": {"hits": 2, "mapped": 3 if change == "too_many" else 2}})

    monkeypatch.setattr(m, "invoke", altered)
    if change not in {"valid", "zero"}:
        with pytest.raises(ValueError):
            m.run(args)
        stage = "functions" if change in {"missing", "duplicate", "too_many"} else "assessment"
        assert not (root / (stage + ".gg.json")).exists() and not (root / "complete.json").exists()
        monkeypatch.setattr(m, "invoke", original)
        if stage == "functions":
            args.mode = "postprocess"
    m.run(args)
    assert m.complete(root, plan) and sum(call[0][2] == "coassemble" for call in calls) == 1


def test_core_bootstrap_and_native_retry(job, tmp_path):
    """Execute forwarded defaults through the core and actual MinTx subprocess boundary."""
    m, _, plan, root, _ = job
    entry = (SUPPORT.parent / "gg_transcriptome_generation_entrypoint.sh").read_text()
    entry = entry[entry.index('gg_entrypoint_name="gg_transcriptome_generation_entrypoint.sh"'):
                  entry.index("if ! gg_entrypoint_prepare_container_runtime")]
    script = r"""
gg_support_dir=$1 gg_workspace_dir=$PWD transcriptome_launch_workflow=gg_transcriptome_generation
conda() { [[ "$*" == "activate base" ]]; }
""" + entry + r"""
[[ "$APPTAINERENV_assembly_method" == mintx && "$APPTAINERENV_run_amalgkit_getfastq" == 0 ]]
source "$2"
"""
    executable = tmp_path / "mintx"
    executable.write_text('''#!/usr/bin/env python3
import sys
from pathlib import Path
import gg_mintx as m
from test_gg_mintx import make_catalog, make_models
args = sys.argv[1:]
out = Path(args[args.index("-o") + 1])
if args[:2] == ["workflow", "coassemble"]:
    plan = Path(args[args.index("--plan") + 1])
    assert Path(args[args.index("--scratch-dir") + 1]).is_dir()
    assert "--download" not in args and "--quant" in args
    if "--resume" not in args:
        out.mkdir()
        (out / "run.json").write_text("{}")
        sys.exit(17)
    make_catalog(m, plan, out, "--gzip" in args)
else:
    assert args[:2] == ["workflow", "products"]
    make_models(out, args[args.index("--prefix") + 1])
''')
    executable.chmod(0o700)
    env = {k: os.environ[k] for k in ("HOME", "PATH", "TMPDIR", "PYTHONPYCACHEPREFIX") if k in os.environ}
    env.update(PATH=str(tmp_path) + os.pathsep + env["PATH"], PYTHONDONTWRITEBYTECODE="1",
               PYTHONPATH=os.pathsep.join(map(str, (SUPPORT, SUPPORT.parent / "tests"))),
               GG_TRANSCRIPTOME_ASSEMBLY_METHOD="mintx", GG_ARRAY_TASK_ID="2", GG_MEM_TOTAL_GB="12",
               GG_COMMON_TMP_ROOT="workspace")
    command = ["bash", "-eu", "-c", script, "_", SUPPORT, SUPPORT.parent / "core/gg_transcriptome_generation_core.sh"]
    failed = subprocess.run(command, cwd=tmp_path, env=env, text=True, capture_output=True)
    assert failed.returncode == 1 and "exit status 17" in failed.stderr, failed.stdout + failed.stderr
    assert not (root / "complete.json").exists()
    retry = subprocess.run(command, cwd=tmp_path, env=env, text=True, capture_output=True)
    assert retry.returncode == 0, retry.stdout + retry.stderr
    args = m.read_json(root / "catalog.gg.json")["command"]
    assert args[args.index("--plan") + 1] == str(plan)
    assert args[args.index("--max-memory") + 1] == "8G" and "--resume" in args
    assert m.complete(root, plan)


@pytest.mark.parametrize(("key", "flag", "stage"), [
    ("db_dir", "--db-dir", "assessment"), ("swissprot_fasta", "--swissprot-fasta", "evidence"),
    ("mapping", "--mapping", "functions"),
])
def test_configured_reference_link_retarget(job, tmp_path, monkeypatch, key, flag, stage):
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    source = getattr(args, key)
    replacement = tmp_path / "other"
    if source.is_dir():
        replacement.mkdir()
        (replacement / "markers").write_text("different markers")
    else:
        replacement.write_text("different data")
    link = tmp_path / "active"
    setattr(args, key, link)
    native = m.invoke

    def point(target):
        link.unlink(missing_ok=True)
        link.symlink_to(target)

    def retarget(*argv, **kwargs):
        native(*argv, **kwargs)
        if flag in argv:
            point(replacement)

    try:
        point(source)
        m.run(args)
        assert m.complete(root, plan)
        receipt = root / f"{stage}.gg.json"
        before = receipt.read_bytes(), m.inventory(root / stage)
        point(replacement)
        assert not m.complete(root, plan)
        point(source)
        assert m.complete(root, plan)
        args.mode = "postprocess"
        with monkeypatch.context() as patch, pytest.raises(ValueError, match="reference"):
            patch.setattr(m, "invoke", retarget)
            m.run(args)
        assert not (root / "complete.json").exists()
        assert (receipt.read_bytes(), m.inventory(root / stage)) == before
        point(source)
        args.mode = "full"
        # A fresh gzip header can change the evidence hash on forced
        # postprocessing. Retrying annotation must use the restored mapping.
        previous_calls = len(calls)
        m.run(args)
        assert m.complete(root, plan) and sum(argv[2] == "coassemble" for argv, _ in calls) == 1
        assert all(argv[2] == "annotate" for argv, _ in calls[previous_calls:])
    finally:
        link.unlink(missing_ok=True)


@pytest.mark.parametrize("stage", ["catalog", "models", "assessment", "functions"])
def test_pending_cached_native_results_do_not_count(job, tmp_path, stage):
    """An earlier producer could certify a pending result with accurate hashes."""
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    m.run(args)
    directory = root / stage
    receipt = root / f"{stage}.gg.json"
    done = root / "complete.json"
    record = m.read_json(receipt)
    key = next(key for key, name in m.STAGES.items() if name == stage)
    data_path = directory / ("counts.json" if stage == "models" else "summary.json")
    data = m.read_json(data_path)
    if stage == "catalog":
        table = directory / "quant/0001.groups.tsv.gz"
        with gzip.open(table, "wt") as stream:
            stream.write("group\ttpm\tstatus\nt3\t0\tok\nt4\t0\tpending\n")
        data["stages"]["quant"]["outputs"][table.name].update(sha256=m.digest(table), bytes=table.stat().st_size)
    else:
        data["status"] = "pending"
    m.write_json(data_path, data)
    m.write_json(receipt, {**record, "files": m.inventory(directory)})
    m.write_json(done, {**m.read_json(done), key: m.digest(receipt)})
    assert not m.complete(root, plan)
    calls.clear()
    with pytest.raises(ValueError, match="pending"):
        m.run(args)
    assert not done.exists() and not calls
    if stage != "catalog":
        args.mode = "postprocess"
        m.run(args)
        assert m.complete(root, plan)


@pytest.mark.parametrize("name", ["assessment", "functions", "evidence"])
@pytest.mark.parametrize("mode", ["full", "postprocess"])
@pytest.mark.parametrize("timing", ["stage", "publication"])
def test_optional_stage_receipt_replacement(job, tmp_path, monkeypatch, name, mode, timing):
    """An older valid measurement for the same catalog cannot satisfy a new request."""
    m, args, plan, root, calls = job
    configure_optional(args, tmp_path)
    m.run(args)
    catalog = m.inventory(root / "catalog")
    for read in plan.parent.glob("*.fq"):
        read.unlink()
    args.mode = mode
    receipt = root / f"{name}.gg.json"
    saved = {path: path.read_bytes() for path in (receipt, *(root / name).iterdir())}
    if name == "assessment":
        args.lineage = "other"
    elif name == "functions":
        args.source = "other"
    else:
        args.swissprot_fasta = tmp_path / "other.fa"
        args.swissprot_fasta.write_text(">other\nMKK\n")
    stage = m.stage

    def replace(path, *pos, **kwargs):
        validated = stage(path, *pos, **kwargs)
        if path.name == name and timing == "stage":
            restore()
        return validated

    def restore():
        assert receipt.read_bytes() != saved[receipt]
        for target, contents in saved.items():
            target.write_bytes(contents)

    snapshot = m.receipt_snapshot

    def late_swap(path, *args):
        data = snapshot(path, *args)
        if path == receipt:
            restore()
        return data

    with monkeypatch.context() as patch:
        patch.setattr(m, "stage", replace)
        if timing == "publication":
            patch.setattr(m, "receipt_snapshot", late_swap)
        with pytest.raises(ValueError, match="receipt"):
            m.run(args)
    assert not (root / "complete.json").exists() and not m.complete(root, plan)
    assert m.inventory(root / "catalog") == catalog
    m.run(args)
    assert m.complete(root, plan) and receipt.read_bytes() != saved[receipt]
    assert sum(call[0][2] == "coassemble" for call in calls) == 1


@pytest.mark.parametrize("provider,ext", [("ena", "gz"), ("ddbj", "bz2")])
@pytest.mark.parametrize("layout", ["PE", "SE"])
def test_public_run_resolves_only_matching_verified_cache_names(job, provider, ext, layout, tmp_path):
    from gg_mintx_receipts import check_run_source

    cache = tmp_path / "cache"
    run = "ERR123456"
    approved = dict(id=run, source="accession")
    base = cache / provider / run
    suffixes = ["_1", "_2"] if layout == "PE" else [""]
    paths = tuple(base / f"{run}{mate}.fastq.{ext}" for mate in suffixes)
    row = dict(zip(("left", "right")[:len(paths)], map(str, paths), strict=True))
    archives = {}
    request = {"cache": str(cache)}
    check_run_source(row, approved, tmp_path, request, archives, layout, True)
    assert archives[run] == paths
    for bad in ({}, {**row, "left": str(paths[0]).replace(run, "ERR999999")}, {**row, "right": row["left"]}):
        with pytest.raises(ValueError):
            check_run_source(bad, approved, tmp_path, request, {}, layout, True)


def test_interleaved_local_input_requires_paired_layout_and_no_second_file(job):
    m, _, plan, _, _ = job
    data = m.read_json(plan)
    run = data["libraries"][0]["runs"][0]
    run["interleaved"] = True
    m.write_json(plan, data)
    with pytest.raises(ValueError):
        m.validate_plan(plan)
    del run["right"]
    m.write_json(plan, data)
    assert len(m.validate_plan(plan)[1]) == 4
    data["libraries"][0]["layout"] = "SE"
    m.write_json(plan, data)
    with pytest.raises(ValueError):
        m.validate_plan(plan)
