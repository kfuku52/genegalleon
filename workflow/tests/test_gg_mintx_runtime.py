"""Offline coassembly through the core and the native refinement readers."""

import csv
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from Bio.Seq import Seq

pytestmark = pytest.mark.runtime
WORKFLOW = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(not shutil.which("mintx"), reason="requires optional mintx build")
def test_coassemble_refine_and_reexport_without_reads(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(WORKFLOW / "support"))
    import gene_model_transcriptome as reader

    plans = tmp_path / "input/mintx"
    plans.mkdir(parents=True)
    rng = random.Random(9817)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    templates = ["".join(rng.choices("ACGT", k=80)) + "ATG" + "".join(rng.choices(codons, k=400)) + "TAA"
                 + "".join(rng.choices("ACGT", k=80)) for _ in range(3)]
    libraries = []
    for i, tissue in enumerate(["flower", "leaf", "root"]):
        layout = "SE" if i == 2 else "PE"
        runs = []
        parts = 2 if tissue == "flower" else 1
        for part in range(parts):
            run = dict(id=f"R{i}_{part}", taxid=3702, source="fastq", left=f"{i}_{part}_1.fq")
            if layout == "PE":
                run["right"] = f"{i}_{part}_2.fq"
            runs.append(run)
            for mate, key in enumerate(("left", "right") if layout == "PE" else ("left",), 1):
                with (plans / run[key]).open("w") as stream:
                    for j in range(part, 1500, parts):
                        template = templates[j % 3]
                        start = (j * 17) % (len(template) - 299)
                        fragment = template[start:start+300]
                        read = fragment[:125] if mate == 1 else str(Seq(fragment[-125:]).reverse_complement())
                        stream.write(f"@s{i}_{j}/{mate}\n{read}\n+\n{'I' * len(read)}\n")
        libraries.append(dict(sample=f"s{i}", tissue=tissue, library=f"lib{i}", library_type="bulk-rna", taxid=3702,
                              layout=layout, orientation="unstranded", trim="auto", input_bases=0, runs=runs))
    species = "Arabidopsis_thaliana"
    plan = dict(schema=1, species="Arabidopsis thaliana", taxid=3702, libraries=libraries)
    (plans / "Acer_other.json").write_text("{}")
    (plans / f"{species}.json").write_text(json.dumps(plan) + "\n")
    env = dict(os.environ, gg_workspace_dir=str(tmp_path), gg_support_dir=str(WORKFLOW / "support"),
               GG_COMMON_TMP_ROOT="workspace", GG_TASK_CPUS="2", GG_MEM_TOTAL_GB="4", GG_MEM_TOOL_GB="3",
               GG_MEM_TOOL_RESERVE_GB="1", assembly_cpu_offset="1", assembly_ram_offset="2",
               GG_ARRAY_TASK_ID="2", assembly_method="mintx", gzip_final_outputs="1", genetic_code="1",
               quantification_only="0", mintx_download="0", mintx_mode="full")
    cmd = ["bash", WORKFLOW / "core/gg_transcriptome_generation_core.sh"]
    subprocess.run(cmd, cwd=tmp_path, env=env, check=True)
    root = tmp_path / "output/transcriptome_assembly/mintx" / species
    receipt = json.loads((root / "catalog.gg.json").read_text())
    command = receipt["command"]
    assert command[command.index("-t") + 1] == "1" and command[command.index("--max-memory") + 1] == "2G"
    assert "--download" not in command and "--quant" in command
    assert not (root.parent / "Acer_other").exists()
    models = root / "models"
    source = reader.read_sources(models / "inputs.tsv")[species]
    catalog = reader.build_catalog(species, source)
    selected = {locus["baseline_candidate_id"] for locus in catalog["loci"]}
    assert selected and all(locus["gene_id"].startswith(species + "_") for locus in catalog["loci"])
    assert selected == {name for name, _, _ in reader.fasta_records(models / "representatives.cds.fa")}
    reader.write_initial_cds(species, source, tmp_path / "initial.fa")
    expected = {name: seq for name, _, seq in reader.fasta_records(models / "representatives.cds.fa")}
    initial = {name: seq for name, _, seq in reader.fasta_records(tmp_path / "initial.fa")}
    assert initial == {locus["gene_id"]: expected[locus["baseline_candidate_id"]] for locus in catalog["loci"]}
    assert all(candidate["quality"]["usable"] for locus in catalog["loci"] for candidate in locus["candidates"])
    reader.write_selected_transcripts(source["transcript"], selected, tmp_path / "selected.fa")
    assert {name: seq for name, _, seq in reader.fasta_records(tmp_path / "selected.fa")} == {
        name: seq for name, _, seq in reader.fasta_records(models / "representatives.cdna.fa")}
    before = (root / "catalog.gg.json").read_bytes()
    reads = list(plans.glob("*.fq"))
    assert len(reads) == 7
    for path in reads:
        path.unlink()
    subprocess.run(cmd, cwd=tmp_path, env={**env, "mintx_mode": "postprocess"}, check=True)
    assert (root / "catalog.gg.json").read_bytes() == before
    assert reader.read_sources(models / "inputs.tsv")[species] == source

    report = tmp_path / "progress.tsv"
    for expected in ("1", "0"):
        if expected == "0":
            (models / "isoforms.cds.fa").unlink()
        subprocess.run([sys.executable, WORKFLOW / "support/transcriptome_assembly_output_summary.py",
                        "--dir_transcriptome_assembly", root.parents[1], "--mode", "auto", "--out", report],
                       cwd=tmp_path, check=True)
        with report.open() as stream:
            assert list(csv.DictReader(stream, delimiter="\t")) == [
                {"species": "Acer_other", "GG_ARRAY_TASK_ID": "1", "mintx": "0"},
                {"species": species, "GG_ARRAY_TASK_ID": "2", "mintx": expected}]
