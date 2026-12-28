"""BUSCO protein preservation and input-integrity contracts."""
import gzip
import inspect
import io
import json
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio import Phylo

from workflow.support import busco_guide_tree as guide
from workflow.support import busco_reference_quality as quality
from workflow.support import pairwise_synteny, rescue_gene_models
from workflow.support.rescue_gene_models import patristic_distances


def test_quality_import_does_not_require_guide_tree_implementations(tmp_path, monkeypatch):
    # The shared quality module still exports patristic_distances.
    monkeypatch.setitem(sys.modules, "nwkit", None)
    monkeypatch.setitem(sys.modules, "nwkit.tree_features", SimpleNamespace(patristic_distances=quality.patristic_distances))
    monkeypatch.syspath_prepend(str(Path(guide.__file__).parent))
    module = runpy.run_path(guide.__file__)
    short = tmp_path / "short.txt"
    short.write_text("BUSCO version is: fixture\nlineage dataset is: test_odb12\n"
                     "BUSCO was run in mode: proteins\nC:95.0%,n:20\n")
    assert module["busco_quality"](short)["complete_pct"] == 95
    assert module["neighbors"](None, ["A"], 0, {}) == {"A": []}
    with pytest.raises(ImportError, match="nwkit"):
        module["nj"](None, [], tmp_path, "guide")


def test_nearest_species_resolve_distance_and_quality_ties(monkeypatch):
    tree = Phylo.read(io.StringIO("(A:1,B:1,C:1,D:2);"), "newick")
    names = ["D", "C", "B", "A"]
    qualities = {name: {"complete_pct": pct} for name, pct in zip(names, [100, 95, 95, 90], strict=True)}
    assert guide.neighbors(tree, names, 2, qualities) == {
        "D": ["B", "C"], "C": ["B", "A"], "B": ["C", "A"], "A": ["B", "C"],
    }

    def unexpected_distance_calculation(_tree):
        pytest.fail("No distances are needed for zero neighbors")

    monkeypatch.setattr("nwkit.tree_features.nearest_tips", unexpected_distance_calculation)
    assert guide.neighbors(tree, names, 0, qualities) == {name: [] for name in names}


@pytest.mark.parametrize("pairs, error", [
    ([(1, 2, "0.3"), (0, 2, "0.2"), (0, 1, "0.1")], None),
    ([(0, 1, "bad"), (0, 2, "0.2")], "Incomplete pairwise distance matrix"),
    ([(0, 1, "0.1"), (0, 2, "0.2"), (0, 1, "0.1")], "Invalid pairwise matrix indices"),
    ([(0, 1, "nan"), (0, 2, "0.2"), (1, 2, "0.3")], "Invalid k-mer distance"),
])
def test_pairwise_distance_reader_preserves_matrices_and_error_priority(tmp_path, pairs, error):
    path = tmp_path / "pairwise.tsv"
    path.write_text(
        "i\tj\tdistance\tshared\tsaturated\tpanel_0\tcount_0\tpanel_1\tcount_1\n"
        + "".join(f"{i}\t{j}\t{distance}\t22\t2\t{distance}\t11\t{distance}\t11\n"
                  for i, j, distance in pairs)
    )
    if error is not None:
        with pytest.raises(ValueError, match=error):
            guide._read_pairwise_distances(path, ["A", "B", "C"], 24, 10)
        return
    matrices, minimum_shared, saturated = guide._read_pairwise_distances(path, ["A", "B", "C"], 24, 10)
    assert [matrix.tolist() for matrix in matrices] == [
        [[0.0, 0.1, 0.2], [0.1, 0.0, 0.3], [0.2, 0.3, 0.0]]
    ] * 3
    assert (minimum_shared, saturated) == (22, 6)


def test_matching_sketch_proof_reuses_only_its_first_content_read(tmp_path, monkeypatch):
    payload, meta = tmp_path / 'sketch.bin', tmp_path / 'sketch.json'
    payload.write_bytes(b'cached sketch')
    meta.write_text(json.dumps({'sha256': guide.digest(payload)}))
    state = sys.modules[guide.FreshDigestBatch.__module__]
    original = state.digest
    reads = []
    def digest(path):
        reads.append(Path(path))
        return original(path)
    monkeypatch.setattr(state, 'digest', digest)
    proof = guide.FreshDigestBatch()
    assert guide.cache_matches(payload, meta, proof=proof)
    assert proof.read([payload, meta])[str(payload)] == original(payload)
    assert reads.count(payload) == 1
    # The separate pre-comparison boundary still reads complete cache bytes.
    guide.FreshDigestBatch().read([payload])
    assert reads.count(payload) == 2


@pytest.mark.parametrize('changed', ['sketch', 'metadata'])
def test_matching_sketch_proof_rejects_same_byte_replacements(tmp_path, changed):
    payload, meta = tmp_path / 'sketch.bin', tmp_path / 'sketch.json'
    payload.write_bytes(b'cached sketch')
    meta.write_text(json.dumps({'sha256': guide.digest(payload)}))
    proof = guide.FreshDigestBatch()
    assert guide.cache_matches(payload, meta, proof=proof)
    path = payload if changed == 'sketch' else meta
    replacement = tmp_path / 'replacement'
    replacement.write_bytes(path.read_bytes())
    replacement.replace(path)
    with pytest.raises(OSError, match='changed'):
        proof.read([payload, meta])


def test_existing_quality_and_identifier_imports_keep_the_same_implementations():
    assert rescue_gene_models.COMPARABLE_QUALITY == guide.COMPARABLE_QUALITY == quality.COMPARABLE_QUALITY
    for name, consumers in (("busco_quality", (rescue_gene_models, guide)),
                            ("patristic_distances", (rescue_gene_models,)),
                            ("safe_token", (pairwise_synteny, rescue_gene_models, guide))):
        for consumer in consumers:
            function = getattr(consumer, name)
            assert inspect.getsource(function) == inspect.getsource(getattr(quality, name))
            if name == "patristic_distances":
                from nwkit.tree_features import patristic_distances as shared_distances
                assert function is shared_distances
            else:
                assert Path(function.__globals__["__file__"]).resolve() == Path(quality.__file__).resolve()


@pytest.mark.parametrize('packed', [False, True])
def test_declared_busco_contract_keeps_legacy_tables_without_claiming_proteins(tmp_path, packed):
    manifest = tmp_path / 'busco.json'
    assert guide.requires_single_copy(manifest, 'Plant_example')
    labels = ['busco_full', 'busco_short'] + (['busco_single_copy'] if packed else [])
    value = dict(schema_version=1, step='input_generation_species_busco', family_id='Plant_example',
                 inputs=[dict(label='species_cds')], outputs=[dict(label=label) for label in labels])
    manifest.write_text(json.dumps(value))
    assert guide.requires_single_copy(manifest, 'Plant_example') == packed
    with pytest.raises(ValueError, match='Unsupported BUSCO'):
        guide.requires_single_copy(manifest, 'Another_species')
    value['outputs'].append(dict(label='busco_full'))
    manifest.write_text(json.dumps(value))
    with pytest.raises(ValueError, match='Unsupported BUSCO'):
        guide.requires_single_copy(manifest, 'Plant_example')


def make_archive(tmp_path, name, sequences, duplicated=()):
    for folder in ("cds", "full", "short", "full/single_copy"):
        (tmp_path / folder).mkdir(parents=True, exist_ok=True)
    cds = tmp_path / "cds" / (name + ".fa")
    cds.write_text(">" + name + "_gene\nATGAAATAA\n")
    full = tmp_path / "full" / (name + ".busco.full.tsv")
    short = tmp_path / "short" / (name + ".busco.short.txt")
    run = tmp_path / "raw" / name / "run_test_odb12"
    proteins = run / "busco_sequences/single_copy_busco_sequences"
    proteins.mkdir(parents=True)
    rows = []
    for marker, sequence in sequences.items():
        rows.append(f"{marker}\tComplete\t{name}_gene:24-100\t1\t100\n")
        (proteins / (marker + ".faa")).write_text(f">{name}_gene:24-100 original\n{sequence}\n")
    for marker in duplicated:
        rows += [f"{marker}\tDuplicated\td1\n", f"{marker}\tDuplicated\td2\n"]
    full.write_text("# fixture\n" + "".join(rows))
    short.write_text("# BUSCO version is: fixture\n"
                     "# The lineage dataset is: test_odb12 (Creation date: 2026-01-01)\n"
                     "# BUSCO was run in mode: transcriptome\n"
                     f"C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:{len(sequences)+len(duplicated)}\n")
    archive = tmp_path / "full/single_copy" / (name + ".json.gz")
    args = guide.parser().parse_args(["preserve", "--run-dir", str(run), "--full", str(full),
                                      "--short", str(short), "--input", str(cds), "--species", name,
                                      "--output", str(archive)])
    guide.preserve(args)
    return args


def test_only_sole_complete_rows_are_single_copy(tmp_path):
    path = tmp_path / "full.tsv"
    path.write_text("# fixture\nA\tComplete\tid\nB\tComplete\tid\nB\tComplete\tid2\n"
                    "C\tDuplicated\tid\nD\tFragmented\tid\nE\tMissing\n")
    rows, universe = guide.single_copy_rows(path)
    assert rows == {"A": "id"} and universe == set("ABCDE")


@pytest.mark.parametrize("suffix", ["", ".gz"])
def test_single_copy_rows_preserve_order_and_ignore_repeated_incomplete_rows(tmp_path, suffix):
    path = tmp_path / ("full.tsv" + suffix)
    content = ("B\tComplete\t001\nA\tComplete\tNA\n"
               "C\tComplete\nC\tComplete\tsecond\n"
               "D\tMissing\nD\tComplete\tlate\nE\tFragmented\n")
    if suffix:
        with gzip.open(path, "wt") as handle:
            handle.write(content)
    else:
        path.write_text(content)
    rows, universe = guide.single_copy_rows(path)
    assert list(rows.items()) == [("B", "001"), ("A", "NA")]
    assert universe == set("ABCDE")


@pytest.mark.parametrize("content,message", [
    ("A\tComplete\nB\tinvalid\n", "Invalid BUSCO full-table row"),
    ("bad/id\tMissing\nA\tComplete\n", "BUSCO marker"),
    ("A\tComplete\tfirst\nA\tMissing\nA\tinvalid\n", "Invalid BUSCO full-table row"),
    ("A\tComplete\n", "Single-copy BUSCO lacks sequence ID"),
])
def test_single_copy_rows_keep_global_validation_and_error_priority(tmp_path, content, message):
    path = tmp_path / "full.tsv"
    path.write_text(content)
    with pytest.raises(ValueError, match=message):
        guide.single_copy_rows(path)


def test_preserve_exact_busco_protein_and_mapping_deterministically(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK*", "BUSCO2": "MXXDEK"}, ["BUSCO3"])
    before = args.output.read_bytes()
    guide.preserve(args)
    assert args.output.read_bytes() == before
    records, _ = guide.read_archive(args.output, args.species, args.full, args.short, args.input)
    assert set(records) == {"BUSCO1", "BUSCO2"}
    assert records["BUSCO1"]["sequence"] == "MDEK"
    assert records["BUSCO1"]["busco_sequence_id"] == "Plant_example_gene:24-100"
    assert records["BUSCO2"]["sequence"] == "MXXDEK"


@pytest.mark.parametrize("packed,mode", [(False, "transcriptome"), (True, "transcriptome"), (False, "proteins")])
def test_resume_imports_verified_single_copy_archive_and_legacy_tables(tmp_path, packed, mode):
    from workflow.support import input_generation_stage_resume as resume
    name = "Plant_example"
    args = make_archive(tmp_path / "source-data", name, {"BUSCO1": "MDEK"})
    if mode == "proteins":
        args.short.write_text(args.short.read_text().replace("mode: transcriptome", "mode: proteins"))
    source_root, target_root = tmp_path / "source-output", tmp_path / "target-output"
    for root in (source_root, target_root):
        (root / "tmp").mkdir(parents=True)
        (root / "tmp/busco_lineage.resolved.txt").write_text("test_odb12\n")
    (source_root / "artifact_provenance").mkdir()
    target_cds = tmp_path / "target-data" / args.input.name
    target_cds.parent.mkdir()
    target_cds.write_bytes(args.input.read_bytes())
    settings = dict(run_species_busco="1", busco_lineage="test_odb12",
                    species_busco_full_dir=str(args.full.parent), species_busco_short_dir=str(args.short.parent))
    target_settings = {**settings, "species_busco_full_dir": str(tmp_path / "target-full"),
                       "species_busco_short_dir": str(tmp_path / "target-short")}
    if mode == "proteins":
        settings.update(species_busco_mode=mode, genetic_code="1")
        target_settings.update(species_busco_mode=mode, genetic_code="1")
    entries = [("busco_full", args.full), ("busco_short", args.short)]
    if packed:
        entries.append(("busco_single_copy", args.output))
    parameters = dict(busco_lineage_request="test_odb12", busco_lineage_resolved="test_odb12",
                      busco_mode=mode, evalue="1e-03", limit="20")
    if mode == "proteins":
        parameters["genetic_code"] = "1"
    payload = dict(schema_version=1, step="input_generation_species_busco", family_id=name,
                   inputs=[dict(label="species_cds", sha256=guide.digest(args.input))],
                   outputs=[dict(label=label, sha256=guide.digest(path)) for label, path in entries],
                   parameters=parameters)
    (source_root / "artifact_provenance" / ("busco."+name+".json")).write_text(json.dumps(payload))
    assert resume.import_busco(source_root, target_root, name, args.input, target_cds, settings, target_settings)
    destination = tmp_path / "target-full/single_copy" / args.output.name
    assert destination.exists() == packed
    if packed:
        assert destination.read_bytes() == args.output.read_bytes()
        guide.read_archive(destination, name, tmp_path / "target-full" / args.full.name,
                           tmp_path / "target-short" / args.short.name, target_cds)
        args.output.write_bytes(args.output.read_bytes()+b"changed")
        with pytest.raises(ValueError, match="BUSCO output/input differs"):
            resume.import_busco(source_root, target_root, name, args.input, target_cds, settings, target_settings)


def test_changed_cds_and_full_table_are_rejected(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    args.input.write_text(">changed\nATGCCCTAA\n")
    with pytest.raises(ValueError, match="inputs changed"):
        guide.read_archive(args.output, args.species, args.full, args.short, args.input)


def test_internal_stop_and_duplicate_proteins_fail_preservation(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    protein = args.run_dir / "busco_sequences/single_copy_busco_sequences/BUSCO1.faa"
    protein.write_text(">a\nMD*EK\n")
    with pytest.raises(ValueError, match="Invalid BUSCO protein"):
        guide.preserve(args)
    protein.write_text(">a\nMDEK\n>b\nMDEK\n")
    with pytest.raises(ValueError, match="one record"):
        guide.preserve(args)


def test_flat_busco_layout(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    # The core passes run_LINEAGE; BUSCO 6 may publish directly under its root.
    args.run_dir = args.run_dir / "run_test_odb12"
    guide.preserve(args)
    assert args.output.exists()


def test_patristic_matrix_matches_biopython_including_polytomies(tmp_path):
    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("((A:0.2,B:0.7):0.3,C:0,D:0.8):10;")
    tree = Phylo.read(tree_path, "newick")
    distances = patristic_distances(tree)
    for a in distances:
        for b in distances:
            assert distances[a][b] == pytest.approx(tree.distance(a,b))


def test_corrupt_cache_metadata_is_a_miss(tmp_path):
    path, meta = tmp_path / "cache.bin", tmp_path / "cache.json"
    path.write_bytes(b"cache")
    meta.write_text("{bad")
    assert not guide.cache_matches(path, meta)
    meta.write_text(json.dumps({"sha256": guide.digest(path)}))
    assert guide.cache_matches(path, meta)
    path.write_bytes(b"changed")
    assert not guide.cache_matches(path, meta)


def test_archive_record_tampering_is_rejected(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    with gzip.open(args.output, "rt") as handle:
        data = json.load(handle)
    data["records"]["BUSCO1"]["busco_sequence_id"] = "different"
    with gzip.open(args.output, "wt") as handle:
        json.dump(data, handle)
    with pytest.raises(ValueError, match="Invalid archived"):
        guide.read_archive(args.output, args.species, args.full, args.short, args.input)


def test_preserve_rejects_protein_from_another_busco_match(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    protein = args.run_dir / "busco_sequences/single_copy_busco_sequences/BUSCO1.faa"
    protein.write_text(">Plant_other_gene:24-100\nMDEK\n")
    with pytest.raises(ValueError, match="protein ID"):
        guide.preserve(args)


def test_preserve_accepts_busco_metaeuk_wrapped_target_id(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    protein = args.run_dir / "busco_sequences/single_copy_busco_sequences/BUSCO1.faa"
    protein.write_text(">BUSCO1_ancestral|Plant_example_gene:24-100|+\nMDEK\n")
    guide.preserve(args)
    records, _ = guide.read_archive(args.output, args.species, args.full, args.short, args.input)
    assert records["BUSCO1"]["protein_id"] == "BUSCO1_ancestral|Plant_example_gene:24-100|+"


def test_preserve_accepts_busco_transcriptome_strand_target_id(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    protein = args.run_dir / "busco_sequences/single_copy_busco_sequences/BUSCO1.faa"
    protein.write_text(">Plant_example_gene:24-100|+ orig_seq_frame_1\nMDEK\n")
    guide.preserve(args)
    records, _ = guide.read_archive(args.output, args.species, args.full, args.short, args.input)
    assert records["BUSCO1"]["protein_id"] == "Plant_example_gene:24-100|+"


def test_preserve_cannot_replace_its_cds_input(tmp_path):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    original = args.input.read_bytes()
    args.output = args.input
    with pytest.raises(ValueError, match="overlap"):
        guide.preserve(args)
    assert args.input.read_bytes() == original


def test_preserve_detects_protein_change_during_read(tmp_path, monkeypatch):
    args = make_archive(tmp_path, "Plant_example", {"BUSCO1": "MDEK"})
    before = args.output.read_bytes()
    original = guide.fasta_records
    def changed_after_read(path):
        yield from original(path)
        path.write_text(path.read_text().replace("MDEK", "MDDD"))
    monkeypatch.setattr(guide, "fasta_records", changed_after_read)
    with pytest.raises(OSError, match="File changed"):
        guide.preserve(args)
    assert args.output.read_bytes() == before
