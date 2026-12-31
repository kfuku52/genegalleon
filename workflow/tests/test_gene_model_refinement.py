"""Frozen refinement contracts, ownership gates, and effective reader agreement."""

import copy
import csv
import gzip
import hashlib
import json
import shutil
import sqlite3
import subprocess
import sys
from contextlib import contextmanager
from functools import wraps
from importlib import import_module
from pathlib import Path

import pytest

from workflow.tests.test_projected_refinement import complementary_projection as complementary_projection

SUPPORT = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT))

refinement = import_module("gene_model_refinement")
validate_candidate = import_module("gene_model_catalog").validate_candidate


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def tiny_inputs(tmp_path):
    names = ["Species_target", "Species_donor1", "Species_donor2"]
    rows = []
    for name in names:
        cds, gff, genome = [tmp_path / (name + suffix) for suffix in (".cds.fa", ".gff3", ".genome.fa")]
        cds.write_text(">g\nATGAAACCCTAA\n")
        genome.write_text(">chr1\nATGAAACCCTAA\n")
        gff.write_text("##gff-version 3\n"
                       "chr1\ts\tgene\t1\t12\t.\t+\t.\tID=g\n"
                       "chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g\n"
                       "chr1\ts\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=t1\n"
                       "chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t2;Parent=g\n"
                       "chr1\ts\tCDS\t1\t6\t.\t+\t0\tID=c2;Parent=t2\n"
                       "chr1\ts\tCDS\t10\t12\t.\t+\t0\tID=c3;Parent=t2\n")
        rows.append(dict(species=name, cds=str(cds), gff=str(gff), genome=str(genome), genetic_code=1))
    inputs, edges = tmp_path / "inputs.tsv", tmp_path / "edges.tsv"
    write_tsv(inputs, list(rows[0]), rows)
    links = [dict(species_a=names[i], gene_a=names[i] + "_g", species_b=names[j], gene_b=names[j] + "_g")
             for i, j in ((0, 1), (0, 2), (1, 2))]
    write_tsv(edges, list(links[0]), links)
    return inputs, edges, rows


def test_sequence_only_pair_has_no_splice_junction_term():
    protein = 'MAEDEKMF'
    split = {'protein': protein, 'blocks': [[0, 12, 0], [24, 36, 0]]}
    single = {'protein': protein, 'blocks': [[0, 24, 0]]}
    assembly = {'protein': protein, 'blocks': [], 'sequence_only': True}
    assert refinement.pair_score(single, split).score == 0.85
    for known in (single, split):
        score = refinement.pair_score(assembly, known)
        assert (score.score, score.junction_similarity) == (1.0, 0.0)


def test_parallel_refinement_nominations_preserve_edge_order():
    known = {'protein': 'MAEDEKMF', 'blocks': [[0, 24, 0]],
             'quality': {'valid_orf': True, 'usable': True}}
    new = {**known, 'protein': 'W' * 18}
    donor_paths = ([known], [known, new], [])
    inputs = [(edge, ([known], 0, donor_paths[edge % 3]) if edge % 3 != 2 else None)
              for edge in range(521)]
    expected = [(edge, [1] if edge % 3 == 1 else []) for edge, _ in inputs]
    assert list(refinement._ordered_nominations(iter(inputs), refinement.DEFAULTS, 1)) == expected
    assert list(refinement._ordered_nominations(iter(inputs), refinement.DEFAULTS, 2)) == expected


def test_parallel_flanked_scores_keep_block_order():
    left = {'protein': 'M' * 12, 'blocks': [[0, 36, 0]]}
    right = {'protein': 'W' * 12, 'blocks': [[0, 36, 0]]}
    rows = [(i, None if i % 3 == 0 else (left, left if i % 3 == 1 else right)) for i in range(521)]
    one = list(refinement._ordered_scores(iter(rows), refinement.pair_score, (), 1))
    two = list(refinement._ordered_scores(iter(rows), refinement.pair_score, (), 2))
    assert one == two
    assert [i for i, _ in two] == list(range(len(rows)))
    assert two[0][1] is None
    assert two[1][1].identity == 1
    assert two[2][1].identity == 0


def test_parallel_cold_catalog_cli_preserves_restart_and_qc(tmp_path, monkeypatch):
    inputs, edges, rows = tiny_inputs(tmp_path)
    rows.extend({**rows[0], 'species': f'Species_donor{i}'} for i in range(3, 8))
    write_tsv(inputs, list(rows[0]), rows)
    root = tmp_path / 'parallel'
    refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    monkeypatch.setenv('GG_MEM_TOOL_GB', '36')

    def run(command):
        return subprocess.check_output([sys.executable, '-B', refinement.__file__, command,
                                        '--output', str(root), '--cpus', '8'], text=True)

    assert run('catalog').count('Completed catalog/') == len(rows)
    receipts = {path: path.read_bytes() for path in root.glob('catalog/*/receipt.json')}
    assert len(receipts) == len(rows)
    assert run('catalog').count('Reused catalog/') == len(rows)
    assert receipts == {path: path.read_bytes() for path in receipts}
    run('run')
    assert all(json.loads(run('qc'))['stages'].values())


def test_initial_assembly_cds_preserves_baselines_and_rejects_unmapped_candidates(tmp_path):
    species = 'Species_assembly'
    fasta = tmp_path / 'cds.fa'
    mapping = tmp_path / 'map.tsv'
    fasta.write_text('>z\nATGCCCTAA\n>a\natgaaataa\n>picked\nATGGGGTAA\n'
                     '>longer\nATGAAAGGGTAA\n>usable\nATGAAATAA\n>bad\nATGNNNGGGTAA\n')
    mapping.write_text(f'transcript_id\tgene_id\tbaseline\nz\t{species}_tie\t0\na\t{species}_tie\t0\n'
                       f'picked\t{species}_marked\t1\nlonger\t{species}_marked\t0\n'
                       f'usable\t{species}_excluded\t0\nbad\t{species}_excluded\t0\n')
    source = {'fasta': fasta, 'transcript_gene_map': mapping, 'genetic_code': 1}
    output = tmp_path / 'initial.fa'
    refinement.transcriptome.write_initial_cds(species, source, output)
    assert output.read_text() == f'>{species}_marked\nATGGGGTAA\n>{species}_tie\nATGAAATAA\n'
    with fasta.open('a') as stream:
        stream.write('>unmapped\nATGTAA\n')
    with pytest.raises(ValueError, match='Unmapped or duplicate transcriptome CDS ID: unmapped'):
        refinement.transcriptome.write_initial_cds(species, source, output)


@pytest.mark.parametrize("with_transcripts", [False, True])
def test_transcriptome_only_refinement_retains_explicit_baseline_and_verifies_outputs(tmp_path, with_transcripts):
    species, gene = 'Species_assembly', 'Species_assembly_gene'
    cds, mapping = tmp_path / 'cds.fa', tmp_path / 'map.tsv'
    cds.write_text('>short\nATGAAATAA\n>long\nATGAAAAAATAA\n')
    mapping.write_text(f'transcript_id\tgene_id\tbaseline\nshort\t{gene}\t1\nlong\t{gene}\t0\n')
    inputs, edges = tmp_path / 'assemblies.tsv', tmp_path / 'edges.tsv'
    fields = 'species\tcds\ttranscript_gene_map'
    record = f'{species}\t{cds.name}\t{mapping.name}'
    if with_transcripts:
        assembly = tmp_path / 'assembly.fa'
        assembly.write_text('>long\nATGAAAAAATAA\n>short\nCGCATGAAATAAGGG\n')
        fields += '\ttranscript'
        record += f'\t{assembly.name}'
    inputs.write_text(fields + '\n' + record + '\n')
    edges.write_text('species_a\tgene_a\tspecies_b\tgene_b\n')
    output = tmp_path / 'run'
    value = refinement.plan(output, transcriptome_inputs=inputs, edges=edges)
    effective = refinement.finalize(output, value)
    assert all(refinement.inspect_stages(output, value).values())
    choices = refinement.read_table(effective / 'sequence/representative_map.tsv.gz')
    assert len(choices) == 1 and choices[0]['source_transcript_id'] == 'short'
    assert choices[0]['reason'] == 'no_trusted_crossspecies_correspondence'
    assert not (effective / 'inputs.tsv').exists()
    if with_transcripts:
        manifest = effective / 'sequence' / 'inputs.tsv'
        quant_map = tmp_path / 'quant_target_gene.tsv'
        reference = Path(refinement.verify_quant_transcripts(manifest, species, quant_map))
        assert gzip.decompress(reference.read_bytes()).decode() == '>short\nCGCATGAAATAAGGG\n'
        assert refinement.read_table(quant_map) == [
            {'target_id': 'short', 'gene_id': gene, 'source_transcript_id': 'short'}]
        reference.write_text('>short\nATGAAATAA\n')
        with pytest.raises(ValueError, match='hash mismatch'):
            refinement.verify_quant_transcripts(manifest, species, quant_map)
    protein = effective / 'sequence/species_protein' / f'{species}.fa.gz'
    protein.write_text('damaged\n')
    assert not refinement.inspect_stages(output, value)['effective']


def classification_fixture(*, valid_original=False, other_locus=False):
    sequence = "ATG" + "AAA" * 18 + "TAA"
    original = {"candidate_id": "Species_target_t", "source_transcript_id": "t", "source_gene_id": "g",
                "seqid": "chr1", "strand": "+", "blocks": [[100, 130, 0]], "cds": sequence[:30],
                "origin": "original", "quality": {"valid_orf": valid_original}}
    locus = {"gene_id": "Species_target_g", "species": "Species_target", "seqid": "chr1", "strand": "+",
             "candidates": [original]}
    loci = [locus]
    if other_locus:
        loci.append({**copy.deepcopy(locus), "gene_id": "Species_target_neighbor",
                     "candidates": [{**copy.deepcopy(original), "blocks": [[150, 180, 0]]}]})
    catalog = {"species": "Species_target", "genetic_code": 1, "loci": loci}
    models = [dict(gene_id="Species_target_g", seqid="chr1", strand="+", cds=[[100, 160, 0]],
                   sequence=sequence, problems=[], donor_species=donor, donor_candidate=donor + "_t",
                   identity=1.0, coverage=1.0) for donor in ("Species_donor1", "Species_donor2")]
    edges = [dict(species_a="Species_target", gene_a="Species_target_g", species_b=donor,
                  gene_b=donor + "_g", weight=1.0, ambiguous=False)
             for donor in ("Species_donor1", "Species_donor2")]
    return catalog, models, edges


def classify(catalog, models, edges, rna=(), **params):
    return refinement.classify_predictions(models, catalog, edges, {**refinement.DEFAULTS, "min_cds_nt": 0, **params},
                                           list(rna), "assembly-sha256")


@pytest.mark.parametrize("problem", ["low_identity", "low_coverage"])
def test_weak_extra_donor_cannot_veto_two_qualifying_donors(problem):
    catalog, models, edges = classification_fixture()
    weak = {**copy.deepcopy(models[0]), "donor_species": "Species_weak",
            "donor_candidate": "Species_weak_t", "problems": [problem]}
    edges.append({**edges[0], "species_b": "Species_weak"})
    result = classify(catalog, models + [weak], edges)[0]
    assert result["status"] == "accepted"
    assert result["donors"] == ["Species_donor1", "Species_donor2"]
    assert result["alignments"][-1]["supports_path"] is False
    assert result["alignments"][-1]["problems"] == [problem]


def test_weak_donor_cannot_supply_independent_support():
    catalog, models, edges = classification_fixture()
    models[1]["problems"] = ["low_identity"]
    result = classify(catalog, models, edges)[0]
    assert result["status"] == "proposal"
    assert result["donors"] == ["Species_donor1"]
    assert result["problems"] == ["insufficient_independent_support"]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_new_short_junction_needs_review_but_inherited_junction_survives(strand):
    def model(blocks, **kwargs):
        return {"seqid": "chr1", "strand": strand, **kwargs, "blocks": blocks}

    blocks = [[40, 50, 0], [17, 25, 0], [0, 10, 0]]
    path = {"seqid": "chr1", "strand": strand, "cds": blocks}
    baseline = model([[0, 10, 0], [17, 25, 1]])
    check = refinement.introduces_short_intron
    assert check(path, [], 15)
    assert not check(path, [baseline], 15)
    assert check(path, [model(blocks, seqid="chr2")], 15)
    assert check(path, [model(blocks, strand="-" if strand == "+" else "+")], 15)
    assert not check(path, [], 7)
    assert check(path, [baseline], 16)


def test_classification_keeps_new_short_intron_as_proposal():
    catalog, models, edges = classification_fixture()
    for model in models:
        model["cds"] = [[100, 130, 0], [137, 167, 0]]
    row, = classify(catalog, models, edges)
    assert row["status"] == "proposal"
    assert "short_coding_intron" in row["problems"]


def test_classification_reuses_quality_only_for_identical_sequences(monkeypatch):
    catalog, models, edges = classification_fixture()
    changed = {**models[1], 'sequence': models[1]['sequence'][:-3] + 'AAA'}
    original, checked = refinement.validate_candidate, []

    def record(candidate, genetic_code):
        checked.append(candidate['cds'])
        return original(candidate, genetic_code)

    monkeypatch.setattr(refinement, 'validate_candidate', record)
    result, = classify(catalog, [*models, changed], edges)
    assert checked == [models[0]['sequence'], changed['sequence']]
    assert result['candidate']['cds'] == models[0]['sequence']
    assert result['status'] == 'proposal'
    assert 'invalid_predicted_coding_path' in result['problems']


@pytest.mark.parametrize("problem", ["frameshift", "noncanonical_splice", "assembly_gap", "outside_search_window"])
def test_structural_defect_still_vetoes_shared_path(problem):
    catalog, models, edges = classification_fixture()
    models[1]["problems"] = [problem]
    result = classify(catalog, models, edges)[0]
    assert result["status"] == "proposal"
    assert problem in result["problems"]


def test_source_coding_path_phase_inference_reaches_verified_analysis_gff_and_protein(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    Path(target['gff']).write_text('##gff-version 3\n'
                                 'chr1\ts\tgene\t1\t12\t.\t+\t.\tID=g\n'
                                 'chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g\n'
                                 'chr1\ts\tCDS\t1\t12\t.\t+\t.\tID=c1;Parent=t1\n'
                                 'chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t2;Parent=g\n'
                                 'chr1\ts\tCDS\t1\t12\t.\t+\t.\tID=c2;Parent=t2\n')
    root = tmp_path / 'refinement'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    refinement.finalize(root, value)
    refinement.verify_inputs(root / 'effective/inputs.tsv')
    assert gzip.decompress((root / 'effective/species_protein/Species_target.fa.gz').read_bytes()).decode() == '>Species_target_g\nMKP\n'
    assert '\tCDS\t1\t12\t.\t+\t0\t' in gzip.decompress((root / 'effective/analysis_gff/Species_target.gff3.gz').read_bytes()).decode()
    assert gzip.decompress((root / 'effective/source_annotation/Species_target.gff3.gz').read_bytes()).decode() == Path(target['gff']).read_text()
    locus = json.loads((root / 'catalog/Species_target/loci.jsonl').read_text())
    assert not locus['source_baseline_candidate_id']
    assert all(c['source_fasta_ids'] == [] for c in locus['candidates'])
    assert all(c['quality']['phase_inference_evidence'] == 'complete_genomic_cds_and_unique_source_coding_path' for c in locus['candidates'])
    review = import_module('plot_gene_model_refinement').collect(root, max_loci=2)
    assert review['species']['Species_target']['coding_path_phase_resolved_representatives'] == 1
    assert review['coding_path_phase_loci_available'] == 1
    assert [(r['species'], r['gene_id']) for r in review['details']] == [('Species_target', 'Species_target_g')]
    assert all(c['source_blocks'] == [[0, 12, -1]] for c in review['details'][0]['candidates'])


def test_gene_only_mismatch_is_archived_but_not_exported_as_genomic_representative(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    Path(target["gff"]).write_text("##gff-version 3\n"
                                 "chr1\ts\tgene\t1\t12\t.\t+\t.\tID=g\n"
                                 "chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g\n"
                                 "chr1\ts\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=t1\n")
    original = ">g\nATGCCCCCCTAA\n"
    Path(target["cds"]).write_text(original)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    assert (effective / "source_cds" / (target["species"] + ".fa")).read_text() == original
    assert gzip.decompress((effective / "species_cds" / (target["species"] + ".fa.gz")).read_bytes()).decode() == ""
    assert gzip.decompress((effective / "species_protein" / (target["species"] + ".fa.gz")).read_bytes()).decode() == ""
    assert "source_cds_sequence_mismatch" in (effective / "effective_exclusions.tsv").read_text()
    assert "ID=t1;Parent=g" in gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    assert refinement.verify_inputs(effective / "inputs.tsv")


@pytest.mark.parametrize("kind", ["five_prime_partial", "masked_iupac"])
def test_explained_formatter_difference_retains_dna_with_separate_translation_admission(tmp_path, kind):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    partial = kind == "five_prime_partial"
    genomic = "CCATGAAACCC" if partial else "ATGGRGTAA"
    supplied = "NNNCATGAAACCC" if partial else "ATGGNGTAA"
    coding = genomic[2:] if partial else genomic
    n = len(genomic)
    Path(target["genome"]).write_text(">chr1\n" + genomic + "\n")
    original = ">g\n" + supplied + "\n"
    Path(target["cds"]).write_text(original)
    Path(target["gff"]).write_text("##gff-version 3\n"
                                 f"chr1\ts\tgene\t1\t{n}\t.\t+\t.\tID=g\n"
                                 f"chr1\ts\tmRNA\t1\t{n}\t.\t+\t.\tID=t;Parent=g\n"
                                 f"chr1\ts\texon\t1\t{n}\t.\t+\t.\tID=e;Parent=t\n"
                                 f"chr1\ts\tCDS\t{3 if partial else 1}\t{n}\t.\t+\t0\tID=c;Parent=t\n")
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    species = target["species"]
    assert (effective / "source_cds" / (species + ".fa")).read_text() == original
    assert gzip.decompress((effective / "species_cds" / (species + ".fa.gz")).read_bytes()).decode() == f">{species}_g\n{coding}\n"
    assert gzip.decompress((effective / "source_annotation" / (species + ".gff3.gz")).read_bytes()).decode() == Path(target["gff"]).read_text()
    assert not [r for r in refinement.read_table(effective / "effective_exclusions.tsv") if r["species"] == species]
    admitted = next(r for r in refinement.read_table(effective / "translation_admission.tsv.gz") if r["species"] == species)
    quality = json.loads(admitted["quality"])
    assert not quality["sequence_mismatch"]
    assert quality["partial"] is partial
    assert quality["ambiguous"] is not partial
    assert admitted["status"] == ("included" if partial else "excluded")
    assert bool(gzip.decompress((effective / "species_protein" / (species + ".fa.gz")).read_bytes()).decode()) is partial
    assert refinement.verify_inputs(effective / "inputs.tsv")


@pytest.mark.parametrize('code,dual', [(27, 'TGA'), (28, 'TAA'), (31, 'TAA')])
def test_whole_rna_cannot_adopt_predicted_dual_coding_translation_context(code, dual):
    catalog, models, edges = classification_fixture()
    catalog['genetic_code'] = code
    for model in models:
        model['sequence'] = model['sequence'][:-3] + dual
    rna = [dict(species='Species_target', seqid='chr1', strand='+', cds_blocks='[[100,160]]',
                transcript_id='whole-target-RNA', count=5)]
    result = classify(catalog, models, edges, rna= rna)
    assert len(result) == 1
    row = result[0]
    assert row['rna_paths'] == ['whole-target-RNA']
    assert row['candidate']['quality']['translation_uncertain']
    assert not row['candidate']['quality']['valid_orf']
    assert row['status'] == 'proposal'
    assert 'invalid_predicted_coding_path' in row['problems']
    assert not row['candidate']['quality']['representative_eligible']


@pytest.mark.parametrize('code,dual', [(27, 'TGA'), (28, 'TAA'), (31, 'TAA')])
def test_effective_withholds_dual_context_protein_and_analysis_but_preserves_dna_gff_source(tmp_path, code, dual):
    inputs, edges, rows = tiny_inputs(tmp_path)
    sequence = 'ATGAAA' + dual
    before = {}
    for row in rows:
        row['genetic_code'] = code
        Path(row['cds']).write_text('>g\n' + sequence + '\n')
        Path(row['genome']).write_text('>chr1\n' + sequence + '\n')
        Path(row['gff']).write_text('##gff-version 3\nchr1\ts\tgene\t1\t9\t.\t+\t.\tID=g\n'
                                    'chr1\ts\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n'
                                    'chr1\ts\tCDS\t1\t9\t.\t+\t0\tID=c;Parent=t\n')
        for role in ('cds', 'genome', 'gff'):
            before[row[role]] = Path(row[role]).read_bytes()
    write_tsv(inputs, list(rows[0]), rows)
    evidence = [dict(species=row['species'], seqid='chr1', strand='+', cds_blocks='[[0,9]]',
                     transcript_id='whole-RNA', count=5) for row in rows]
    rna = tmp_path / 'rna.tsv'
    write_tsv(rna, list(evidence[0]), evidence)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, rna=rna, mode='off')
    effective = refinement.finalize(root, value)
    for row in rows:
        name = row['species']
        assert sequence in gzip.decompress((effective / 'species_cds' / (name + '.fa.gz')).read_bytes()).decode()
        assert '\tCDS\t1\t9\t' in gzip.decompress((effective / 'species_gff' / (name + '.gff3.gz')).read_bytes()).decode()
        assert gzip.decompress((effective / 'species_protein' / (name + '.fa.gz')).read_bytes()).decode() == ''
        assert gzip.decompress((effective / 'analysis_cds' / (name + '.fa.gz')).read_bytes()).decode() == ''
        assert '\tCDS\t' not in gzip.decompress((effective / 'analysis_gff' / (name + '.gff3.gz')).read_bytes()).decode()
        assert sequence in gzip.decompress((effective / 'all_candidates' / (name + '.fa.gz')).read_bytes()).decode()
        assert (effective / 'source_cds' / (name + '.fa')).read_bytes() == before[row['cds']]
        assert gzip.decompress((effective / 'source_annotation' / (name + '.gff3.gz')).read_bytes()) == before[row['gff']]
        assert '\tCDS\t1\t9\t' in gzip.decompress((effective / 'full_annotation' / (name + '.gff3.gz')).read_bytes()).decode()
    audit = refinement.read_table(effective / 'translation_admission.tsv.gz')
    assert all(row['status'] == 'excluded' and json.loads(row['quality'])['translation_uncertain']
               and json.loads(row['quality'])['rna_supported'] for row in audit)
    assert all(Path(path).read_bytes() == content for path, content in before.items())


def analysis_source(sequence, blocks, *, owner="t", strand="+", code=1):
    candidate = dict(candidate_id="Species_" + owner, source_transcript_id=owner, source_gene_id="g",
                     seqid="chr1", strand=strand, cds=sequence, blocks=blocks, origin="original")
    candidate["quality"] = validate_candidate(candidate, code)
    assert candidate["quality"]["usable"]
    return candidate


@pytest.mark.parametrize("strand,blocks,expected", [
    ("+", [[0, 1, 2], [10, 20, 1], [30, 31, 0]], [[11, 20, 0]]),
    ("-", [[40, 41, 2], [20, 30, 1], [0, 1, 0]], [[20, 29, 0]]),
])
def test_analysis_coding_view_clips_partial_bases_across_short_blocks_without_source_edits(strand, blocks, expected):
    candidate = analysis_source("TTATGAAATAAC", blocks, strand=strand)
    original = copy.deepcopy(candidate)
    analysis = refinement.analysis_coding_candidate(candidate)
    assert candidate == original
    assert analysis["cds"] == "ATGAAATAA"
    assert analysis["protein"] == candidate["protein"] == "MK"
    assert analysis["blocks"] == expected
    assert analysis["quality"]["translation_offset"] == 0
    assert analysis["analysis"] == dict(removed_first_bases=2, removed_final_bases=1,
                                        source_cds_length=12, analysis_cds_length=9)


def test_analysis_coding_view_recomputes_split_codon_phases_and_respects_genetic_code():
    candidate = analysis_source("TATGAAATAA", [[0, 5, 1], [10, 15, 2]])
    analysis = refinement.analysis_coding_candidate(candidate)
    assert analysis["blocks"] == [[1, 5, 0], [10, 15, 2]]
    assert analysis["junctions"] == [[5, 10, 1]]
    alternative_code = analysis_source("ATGTGATAA", [[0, 9, 0]], code=4)
    assert refinement.analysis_coding_candidate(alternative_code)["protein"] == "MW"
    invalid = copy.deepcopy(candidate)
    invalid["protein"] = "different"
    with pytest.raises(ValueError, match="reproduce the admitted protein"):
        refinement.analysis_coding_candidate(invalid)
    invalid["quality"]["usable"] = False
    with pytest.raises(ValueError, match="admitted source translation"):
        refinement.analysis_coding_candidate(invalid)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_analysis_gff_reconstructs_same_admitted_protein_and_keeps_source_metadata(tmp_path, strand):
    from Bio.Seq import Seq
    owner = "t,%raw"
    block = [20, 30, 1] if strand == "-" else [0, 10, 1]
    candidate = analysis_source("TATGAAATAA", [block], owner=owner, strand=strand)
    analysis = refinement.analysis_coding_candidate(candidate)
    start, end = block[0] + 1, block[1]
    selected = (f"##gff-version 3\nchr1\ts\tgene\t{start}\t{end}\t5.5\t{strand}\t.\tID=g\n"
                f"chr1\ts\tmRNA\t{start}\t{end}\t7.5\t{strand}\t.\tID=t%2C%25raw;Parent=g;Note=source%3Devidence\n"
                f"chr1\ts\texon\t{start}\t{end}\t9.5\t{strand}\t.\tID=e;Parent=t%2C%25raw;custom=kept\n"
                f"chr1\ts\tCDS\t{start}\t{end}\t.\t{strand}\t1\tID=c;Parent=t%2C%25raw;Target=q 1 2 +;Gap=M2\n"
                "chr1\ts\tgene\t40\t50\t.\t+\t.\tID=bad\n"
                "chr1\ts\tmRNA\t40\t50\t.\t+\t.\tID=not_admitted;Parent=bad\n"
                "chr1\ts\tCDS\t40\t50\t.\t+\t0\tParent=not_admitted\n")
    derived = refinement.analysis_gff_rows(selected, [analysis])
    assert "not_admitted" not in derived
    assert "Target=q 1 2 +;Gap=M2" in derived
    assert "Note=source%3Devidence" in derived
    assert f"\texon\t{start}\t{end}\t9.5\t{strand}\t" in derived
    genome = tmp_path / "genome.fa"
    genomic = "N" * 20 + str(Seq(candidate["cds"]).reverse_complement()) + "N" * 30 if strand == "-" else candidate["cds"] + "N" * 50
    genome.write_text(">chr1\n" + genomic + "\n")
    fasta, gff = tmp_path / "analysis.fa", tmp_path / "analysis.gff3"
    fasta.write_text(">" + owner + "\n" + analysis["cds"] + "\n")
    gff.write_text(derived)
    result = refinement.build_catalog("Species", fasta, gff, genome)
    reconstructed = result["loci"][0]["candidates"][0]
    assert reconstructed["cds"] == analysis["cds"]
    assert reconstructed["protein"] == analysis["protein"]
    assert reconstructed["blocks"] == analysis["blocks"]


def test_analysis_direct_gene_cds_keeps_existing_identity_without_synthetic_transcript_collision():
    candidate = analysis_source("TATGAAATAA", [[0, 10, 1]], owner="g")
    selected = ("##gff-version 3\nchr1\ts\tgene\t1\t10\t.\t+\t.\tID=g\n"
                "chr1\ts\tCDS\t1\t10\t.\t+\t1\tID=c;Parent=g\n")
    derived = refinement.analysis_gff_rows(selected, [refinement.analysis_coding_candidate(candidate)])
    assert "\tmRNA\t" not in derived
    assert "\tCDS\t2\t10\t.\t+\t0\tID=c;Parent=g" in derived
    assert derived.count("ID=g\n") == 1


def test_representative_gff_publishes_proven_source_phases_without_rewriting_source():
    gff = ("##gff-version 3\n"
           "chr1\ts\tgene\t1\t20\t.\t-\t.\tID=g\n"
           "chr1\ts\tmRNA\t1\t20\t.\t-\t.\tID=a;Parent=g\n"
           "chr1\ts\tmRNA\t1\t20\t.\t-\t.\tID=b;Parent=g\n"
           "chr1\ts\tCDS\t11\t20\t.\t-\t.\tID=hi;Parent=a,b;Note=source\n"
           "chr1\ts\tCDS\t1\t8\t.\t-\t1\tID=lo;Parent=a,b;Note=source\n")
    graph = refinement._gff_source_graph(gff, retain_attributes=False)
    proof = {}
    refinement.record_canonical_source_phases(proof, {
        "source_transcript_id": "a", "seqid": "chr1", "strand": "-",
        "source_blocks": [[10, 20, -1], [0, 8, 1]], "blocks": [[10, 20, 0], [0, 8, 2]],
    })
    representative = refinement._selected_gff_source_rows(graph, {"a"}, canonical_cds_phases=proof)
    assert "\tCDS\t11\t20\t.\t-\t0\tID=hi;Parent=a;Note=source" in representative
    assert "\tCDS\t1\t8\t.\t-\t2\tID=lo;Parent=a;Note=source" in representative
    shared = refinement._selected_gff_source_rows(graph, {"a", "b"}, canonical_cds_phases=proof)
    assert "\tCDS\t11\t20\t.\t-\t.\tID=hi;Parent=a,b" in shared
    assert refinement._selected_gff_source_rows(graph, set(), retain_all=True) == gff


def test_analysis_shared_cds_splits_per_owner_phase_and_avoids_active_gene_id_collisions():
    a = analysis_source("ATGAATGAAATAAC", [[0, 4, 0], [10, 20, 2]], owner="ta,1")
    b = analysis_source("ATGAAATAAC", [[10, 20, 2]], owner="tb%raw")
    candidates = [refinement.analysis_coding_candidate(a), refinement.analysis_coding_candidate(b)]
    selected = ("##gff-version 3\nchr1\ts\tgene\t1\t20\t.\t+\t.\tID=g1\n"
                "chr1\ts\tgene\t11\t20\t.\t+\t.\tID=g2\n"
                "chr1\ts\tmRNA\t1\t20\t.\t+\t.\tID=ta%2C1;Parent=g1\n"
                "chr1\ts\tmRNA\t11\t20\t.\t+\t.\tID=tb%25raw;Parent=g2\n"
                "chr1\ts\tCDS\t1\t4\t.\t+\t0\tID=up;Parent=ta%2C1\n"
                "chr1\ts\tCDS\t11\t20\t.\t+\t2\tID=shared;Parent=ta%2C1,tb%25raw;custom=source\n"
                "chr1\ts\tsequence_feature\t13\t18\t.\t+\t.\tID=child;Parent=shared\n")
    derived = refinement.analysis_gff_rows(selected, candidates)
    records = [(fields, refinement.parse_gff_attributes(fields[8])) for line in derived.splitlines()
               if not line.startswith("#") and len(fields := line.split("\t")) == 9]
    shared = [(fields, attrs) for fields, attrs in records if fields[2] == "CDS" and attrs.get("custom") == ("source",)]
    assert len(shared) == 2
    assert {(fields[3], fields[4], fields[7], attrs["Parent"]) for fields, attrs in shared} == {
        ("11", "18", "2", ("ta,1",)), ("13", "18", "0", ("tb%raw",))}
    identifiers = {attrs["ID"][0] for _, attrs in records if attrs.get("ID")}
    assert all(set(attrs.get("Parent", ())) <= identifiers for _, attrs in records)
    assert refinement.analysis_gff_rows(selected, list(reversed(candidates))) == derived
    collision = shared[0][1]["ID"][0]
    conflicting = selected.replace("ID=g2", "ID=" + collision).replace("Parent=g2", "Parent=" + collision)
    alternate = refinement.analysis_gff_rows(conflicting, candidates)
    records = [(fields, refinement.parse_gff_attributes(fields[8])) for line in alternate.splitlines()
               if not line.startswith("#") and len(fields := line.split("\t")) == 9]
    genes = {attrs["ID"][0] for fields, attrs in records if fields[2] == "gene"}
    cds = {attrs["ID"][0] for fields, attrs in records if fields[2] == "CDS" and attrs.get("ID")}
    assert not genes & cds


def test_two_donors_can_repair_partial_original_without_overwriting_it():
    catalog, models, edges = classification_fixture()
    original = copy.deepcopy(catalog)
    rows = classify(catalog, models, edges)
    assert len(rows) == 1
    assert rows[0]["status"] == "accepted"
    assert rows[0]["change_type"] == "model_revision"
    assert rows[0]["evidence_class"] == "homology_only_predicted"
    assert rows[0]["candidate"]["quality"]["representative_eligible"]
    assert catalog == original
    assert rows[0]["candidate"]["quality"]["valid_orf"]
    assert validate_candidate(rows[0]["candidate"])["usable"]


def test_many_isoforms_of_one_donor_are_not_independent_species_support():
    catalog, models, edges = classification_fixture()
    models[1]["donor_species"] = models[0]["donor_species"]
    rows = classify(catalog, models, edges)
    assert rows[0]["status"] == "proposal"
    assert "insufficient_independent_support" in rows[0]["problems"]
    assert not rows[0]["candidate"]["quality"]["representative_eligible"]


def test_prediction_correspondence_is_direction_independent_and_locus_specific():
    catalog, models, edges = classification_fixture()
    reverse = [{**e, 'species_a': e['species_b'], 'gene_a': e['gene_b'],
                'species_b': e['species_a'], 'gene_b': e['gene_a']} for e in edges]
    unrelated = {**edges[0], 'species_a': 'Other_target', 'ambiguous': True}
    accepted = classify(catalog, models, [unrelated, *reverse])
    assert accepted == classify(catalog, models, edges)
    ambiguous = {**reverse[0], 'ambiguous': True}
    row = classify(catalog, models, [*reverse, ambiguous])[0]
    assert row['status'] == 'proposal'
    assert 'ambiguous_locus_correspondence' in row['problems']
    untrusted = copy.deepcopy(models)
    untrusted[0]['donor_species'] = 'Unrelated_donor'
    assert 'untrusted_donor_correspondence' in classify(catalog, untrusted, reverse)[0]['problems']


@pytest.mark.parametrize("rna_supported", [False, True])
def test_source_sequence_contradiction_cannot_be_treated_as_homology_only_incompleteness(rna_supported):
    catalog, models, edges = classification_fixture()
    original = catalog["loci"][0]["candidates"][0]
    original["quality"].update(sequence_mismatch=True, partial=False, has_start=True, has_stop=True,
                               usable=False, valid_orf=False)
    before = copy.deepcopy(catalog)
    rna = [dict(species="Species_target", seqid="chr1", strand="+", cds_blocks="[[100,160]]",
                transcript_id="independent-complete-path", count="1")] if rna_supported else []
    row = classify(catalog, models, edges, rna)[0]
    assert row["status"] == ("accepted" if rna_supported else "proposal")
    assert row["candidate"]["quality"]["representative_eligible"] is rna_supported
    assert ("unresolved_source_sequence_mismatch" in row["problems"]) is not rna_supported
    assert catalog == before


def test_homology_addition_to_intact_gene_requires_target_path_for_representative_adoption():
    catalog, models, edges = classification_fixture(valid_original=True)
    row = classify(catalog, models, edges)[0]
    assert row["status"] == "accepted"
    assert row["change_type"] == "isoform_addition"
    assert not row["candidate"]["quality"]["representative_eligible"]
    rna = [dict(species="Species_target", seqid="chr1", strand="+", cds_blocks="[[100,160]]",
                transcript_id="rna-full-path", count="3")]
    row = classify(catalog, models[:1], edges, rna)[0]
    assert row["status"] == "accepted"
    assert row["evidence_class"] == "rna_path_supported"
    assert row["candidate"]["quality"]["representative_eligible"]
    # Individual junction/partial exon evidence is not a coexisting coding path.
    rna[0]["cds_blocks"] = "[[100,130]]"
    row = classify(catalog, models[:1], edges, rna)[0]
    assert row["status"] == "proposal"
    assert row["evidence_class"] == "homology_only_predicted"


def test_conservation_supported_adoption_changes_only_the_independent_gate():
    catalog, models, edges = classification_fixture(valid_original=True)
    baseline = classify(catalog, models, edges)[0]
    relaxed = classify(catalog, models, edges, isoform_adoption="conservation_supported")[0]
    expected = copy.deepcopy(baseline)
    expected["candidate"]["quality"].update(representative_eligible=True,
                                           representative_admission="conservation_supported")
    assert relaxed == expected
    assert relaxed["evidence_class"] == "homology_only_predicted"
    assert not relaxed["candidate"]["quality"]["rna_supported"]


@pytest.mark.parametrize("problem", ["frameshift", "internal_stop", "invalid_phase"])
def test_relaxing_rna_adoption_does_not_admit_failed_predictions(problem):
    catalog, models, edges = classification_fixture(valid_original=True)
    for model in models:
        model["problems"] = [problem]
    row = classify(catalog, models, edges, isoform_adoption="conservation_supported")[0]
    assert row["status"] == "proposal"
    assert not row["candidate"]["quality"]["representative_eligible"]


@pytest.mark.parametrize("policy,adoption", [("conserved", "unknown"), ("longest", "conservation_supported")])
def test_invalid_isoform_adoption_configuration_is_rejected(tmp_path, policy, adoption):
    inputs, edges, _ = tiny_inputs(tmp_path)
    with pytest.raises(ValueError, match="(?i)(adoption|conservation)"):
        refinement.plan(tmp_path / "run", inputs=inputs, edges=edges, mode="off",
                        policy=policy, isoform_adoption=adoption)


@pytest.mark.parametrize("case,problem", [
    ("other_locus", "overlap_other_locus"),
    ("unowned", "no_overlap_owned_locus"),
    ("wrong_strand", "wrong_locus_strand"),
    ("existing_path", "existing_coding_path"),
    ("pseudogene", "protected_annotation_exception"),
    ("translation_exception", "protected_annotation_exception"),
    ("sequence_exception", "protected_annotation_exception"),
])
def test_prediction_ownership_and_biological_exceptions_are_rejection_gates(case, problem):
    catalog, models, edges = classification_fixture(other_locus=case == "other_locus")
    if case == "unowned":
        for model in models:
            model["cds"] = [[300, 360, 0]]
    elif case == "wrong_strand":
        for model in models:
            model["strand"] = "-"
    elif case == "existing_path":
        catalog["loci"][0]["candidates"][0]["blocks"] = [[100, 160, 0]]
    elif case in {"pseudogene", "translation_exception", "sequence_exception"}:
        flag = "annotated_pseudogene" if case == "pseudogene" else case
        catalog["loci"][0]["candidates"][0]["quality"][flag] = True
    row = classify(catalog, models, edges)[0]
    assert row["status"] == "proposal"
    assert problem in row["problems"]
    assert not row["candidate"]["quality"]["representative_eligible"]


def test_prediction_identity_is_stable_across_order_and_donor_count():
    catalog, models, edges = classification_fixture()
    identifier = classify(catalog, models, edges)[0]["candidate"]["candidate_id"]
    assert classify(catalog, list(reversed(models)), edges)[0]["candidate"]["candidate_id"] == identifier
    extra = {**models[0], "donor_species": "Species_donor3"}
    assert classify(catalog, models + [extra], edges)[0]["candidate"]["candidate_id"] == identifier
    changed = copy.deepcopy(models)
    for model in changed:
        model["sequence"] = "ATG" + "CCC" * 18 + "TAA"
    assert classify(catalog, changed, edges)[0]["candidate"]["candidate_id"] != identifier


def test_noncoding_annotation_ownership_rejects_neighbor_transfer(tmp_path):
    catalog, models, edges = classification_fixture()
    source = tmp_path / "source.gff3"
    source.write_text("##gff-version 3\n"
                      "chr1\tprovider\tgene\t101\t130\t.\t+\t.\tID=g\n"
                      "chr1\tprovider\tmRNA\t101\t130\t.\t+\t.\tID=t;Parent=g\n"
                      "chr1\tprovider\tCDS\t101\t130\t.\t+\t0\tParent=t\n"
                      "chr1\tprovider\tgene\t151\t180\t.\t+\t.\tID=noncoding_gene\n"
                      "chr1\tprovider\tncRNA\t151\t180\t.\t+\t.\tID=noncoding_transcript;Parent=noncoding_gene\n")
    catalog["annotation_spans"] = refinement.annotation_ownership_spans(source, catalog)
    assert any(row["gene_id"].startswith("annotation:") for row in catalog["annotation_spans"])
    row = classify(catalog, models, edges)[0]
    assert row["status"] == "proposal"
    assert "overlap_other_locus" in row["problems"]
    assert not row["candidate"]["quality"]["representative_eligible"]


def test_exon_only_gtf_noncoding_owner_protects_the_entire_declared_locus(tmp_path):
    catalog, models, edges = classification_fixture()
    source = tmp_path / "implicit.gtf"
    source.write_text('chr1\tprovider\texon\t141\t150\t.\t+\t.\tgene_id "nc"; transcript_id "nct1";\n'
                      'chr1\tprovider\texon\t171\t180\t.\t+\t.\tgene_id "nc"; transcript_id "nct1";\n'
                      'chr1\tprovider\texon\t151\t160\t.\t+\t.\tgene_id "nc"; transcript_id "nct2";\n')
    catalog["annotation_spans"] = refinement.annotation_ownership_spans(source, catalog)
    assert catalog["annotation_spans"] == [{"seqid": "chr1", "start": 140, "end": 180, "gene_id": "annotation:nc", "strand": "+"}]
    row = classify(catalog, models, edges)[0]
    assert row["status"] == "proposal"
    assert "overlap_other_locus" in row["problems"]
    assert not row["candidate"]["quality"]["representative_eligible"]


def test_competing_predictions_for_separate_loci_cannot_both_claim_new_interval():
    catalog, models, edges = classification_fixture()
    second = copy.deepcopy(catalog["loci"][0])
    second["gene_id"] = "Species_target_second"
    second["candidates"][0].update(candidate_id="Species_target_second_t", source_transcript_id="second_t", source_gene_id="second",
                                   blocks=[[180, 210, 0]], cds="AAA" * 10)
    catalog["loci"].append(second)
    alternatives = [{**model, "gene_id": second["gene_id"], "cds": [[150, 210, 0]]} for model in models]
    edges += [{**edge, "gene_a": second["gene_id"], "gene_b": edge["gene_b"] + "_second"} for edge in edges]
    result = classify(catalog, models + alternatives, edges)
    assert len(result) == 2
    assert all(row["status"] == "proposal" and "competing_predictions_overlap" in row["problems"] for row in result)
    assert all(not row["candidate"]["quality"]["representative_eligible"] for row in result)


def test_off_mode_stages_restart_and_effective_catalog_agrees_with_source_path(tmp_path, monkeypatch):
    inputs, edges, rows = tiny_inputs(tmp_path)
    for row in rows:
        path = Path(row["gff"])
        source = path.read_text()
        path.write_text(source.replace("##gff-version 3\n", "##gff-version 3\n"
                                      "chr1\ts\texon\t1\t6\t.\t+\t.\tID=shared;Parent=t1,t2;Note=provider\n"))
    root = tmp_path / "run"
    sources = {row[role]: Path(row[role]).read_bytes() for row in rows for role in ("cds", "gff", "genome")}
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    assert refinement.plan(root, inputs=inputs, edges=edges, mode="off") == value
    effective = refinement.finalize(root, value)
    receipts = {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in root.rglob("receipt.json")}
    original_read = Path.read_text

    def reject_unused_selection_decode(path, *args, **kwargs):
        if path == root / "selection_final" / "selection.json":
            raise AssertionError("Verified effective resume decoded unused selections")
        return original_read(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "read_text", reject_unused_selection_decode)
        assert refinement.finalize(root, value) == effective
    assert receipts == {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in root.rglob("receipt.json")}
    manifest = refinement.verify_inputs(effective / "inputs.tsv")
    assert len(manifest) == 3
    for directory in ("catalog_index", "catalog_index_final"):
        summary = json.loads((root / directory / "summary.json").read_text())
        assert Path(summary["database"]) == root / directory / "loci.sqlite3"
        assert Path(summary["database"]).is_file()
        assert summary["candidate_count"] == 6
    for row in manifest:
        selected = refinement.build_catalog(row["species"], row["cds"], row["gff"], row["genome"])
        candidate = selected["loci"][0]["candidates"][0]
        assert candidate["source_transcript_id"] == "t1"
        assert candidate["cds"] == "ATGAAACCCTAA"
        full = gzip.decompress((effective / "full_annotation" / (row["species"] + ".gff3.gz")).read_bytes()).decode()
        assert "ID=t1;Parent=g" in full and "ID=t2;Parent=g" in full
        assert "ID=shared;Parent=t1,t2;Note=provider" in full
        assert "ID=shared;Parent=t1;Note=provider" in gzip.decompress(Path(row["gff"]).read_bytes()).decode()
        assert "ID=shared;Parent=t1;Note=provider" in gzip.decompress(Path(row["analysis_gff"]).read_bytes()).decode()
        assert gzip.decompress((effective / "source_annotation" / (row["species"] + ".gff3.gz")).read_bytes()) == sources[
            str(tmp_path / (row["species"] + ".gff3"))]
        assert row["representative_map_sha256"] == refinement.digest(effective / "representative_map.tsv.gz")
    assert all(Path(path).read_bytes() == content for path, content in sources.items())
    expected = [row["source_transcript_id"] for row in refinement.read_table(effective / "representative_map.tsv.gz")]
    assert expected == ["t1"] * 3


@pytest.mark.parametrize("boundary", ["second_species", "after_summary"])
def test_effective_rejects_common_map_changes_before_publication(tmp_path, monkeypatch, boundary):
    inputs, edges, rows = tiny_inputs(tmp_path)
    sources = {row[role]: Path(row[role]).read_bytes() for row in rows for role in ("cds", "gff", "genome")}
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    refinement.select(root, value, predictions=True)
    copied_map, coding_paths, changed = None, 0, False
    original_copy = refinement.copy_final_file

    def capture_copy(source, destination, *args, **kwargs):
        nonlocal copied_map
        result = original_copy(source, destination, *args, **kwargs)
        if Path(destination).name == "representative_map.tsv.gz":
            copied_map = Path(destination)
        return result

    def change_map():
        nonlocal changed
        assert copied_map is not None
        with copied_map.open("ab") as handle:
            handle.write(b"# changed after initial representative-map proof\n")
        changed = True

    original_coding = refinement.analysis_coding_candidate

    def change_between_species(*args, **kwargs):
        nonlocal coding_paths
        result = original_coding(*args, **kwargs)
        coding_paths += 1
        if boundary == "second_species" and coding_paths == 2:
            change_map()
        return result

    state = import_module("input_generation_array_state")
    original_replace = state.os.replace

    def change_after_summary(source, destination, *args, **kwargs):
        result = original_replace(source, destination, *args, **kwargs)
        if copied_map is not None and Path(destination) == copied_map.parent / "summary.json" and boundary == "after_summary":
            change_map()
        return result

    monkeypatch.setattr(refinement, "copy_final_file", capture_copy)
    monkeypatch.setattr(refinement, "analysis_coding_candidate", change_between_species)
    monkeypatch.setattr(state.os, "replace", change_after_summary)
    with pytest.raises(OSError):
        refinement.finalize(root, value)
    assert changed
    assert not (root / "effective" / "receipt.json").exists()
    assert (root / "effective.failed").exists()
    assert all(Path(path).read_bytes() == content for path, content in sources.items())


def test_frozen_plan_rejects_parameter_or_input_mutation(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    with pytest.raises(ValueError, match="Frozen refinement plan differs"):
        refinement.plan(root, inputs=inputs, edges=edges, mode="off", min_margin=.5)
    original = Path(rows[0]["gff"])
    original.write_text(original.read_text() + "# changed annotation metadata\n")
    with pytest.raises(ValueError, match="Frozen refinement input changed"):
        refinement.load(root)


def test_effective_input_tampering_fails_verification(tmp_path):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    manifest = effective / "inputs.tsv"
    row = refinement.read_table(manifest)[0]
    cds = Path(row["cds"])
    cds.write_bytes(gzip.compress(gzip.decompress(cds.read_bytes()).replace(b"AAA", b"CCC")))
    with pytest.raises(ValueError, match="Effective input changed"):
        refinement.verify_inputs(manifest)


def test_effective_verification_freshly_reads_every_unique_publication_file_once(tmp_path, monkeypatch):
    from collections import Counter

    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    manifest = effective / 'inputs.tsv'
    receipt = json.loads((effective / 'receipt.json').read_text())
    state = import_module('input_generation_array_state')
    original, reads = state.digest, Counter()

    def counted(path):
        reads[Path(path).resolve()] += 1
        return original(path)

    monkeypatch.setattr(state, 'digest', counted)
    rows = refinement.verify_inputs(manifest)
    expected = {effective / 'receipt.json', *(effective / path for path in receipt['files'])}
    assert reads == Counter({path.resolve(): 1 for path in expected})
    # A fresh invocation must still read all bytes and catch a changed source.
    genome = Path(rows[0]['genome'])
    genome.write_bytes(genome.read_bytes() + b'\n')
    with pytest.raises(ValueError, match='Effective input changed'):
        refinement.verify_inputs(manifest)
    assert reads[genome.resolve()] == 2


@pytest.mark.parametrize('target', ['genome', 'receipt', 'auxiliary'])
def test_effective_verification_rejects_changes_after_an_earlier_batch_hash(tmp_path, monkeypatch, target):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    manifest = effective / 'inputs.tsv'
    row = refinement.read_table(manifest)[0]
    path = {'genome': Path(row['genome']), 'receipt': effective / 'receipt.json',
            'auxiliary': effective / 'species_genetic_code.tsv'}[target]
    state = import_module('input_generation_array_state')
    original = state.digest

    def changed_after_hash(source):
        result = original(source)
        if Path(source).resolve() == path.resolve():
            path.write_bytes(path.read_bytes() + b'\n')
        return result

    monkeypatch.setattr(state, 'digest', changed_after_hash)
    with pytest.raises(OSError, match='changed while hashing'):
        refinement.verify_inputs(manifest)


def test_effective_verification_binds_parsing_before_the_hash_batch(tmp_path, monkeypatch):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    manifest, receipt_path = effective / 'inputs.tsv', effective / 'receipt.json'
    original = refinement.digest_paths

    def changed_before_batch(paths):
        rows = refinement.read_table(manifest)
        rows[0]['genetic_code'] = '4'
        write_tsv(manifest, list(rows[0]), rows)
        receipt = json.loads(receipt_path.read_text())
        receipt['files']['inputs.tsv'] = refinement.digest(manifest)
        refinement.atomic_json(receipt_path, receipt)
        return original(paths)

    monkeypatch.setattr(refinement, 'digest_paths', changed_before_batch)
    with pytest.raises(OSError, match='manifest or receipt changed while verifying'):
        refinement.verify_inputs(manifest)


def test_effective_gzip_default_matches_plain_and_resumes_both(tmp_path, monkeypatch):
    inputs, edges, _ = tiny_inputs(tmp_path)
    monkeypatch.delenv("GG_COMMON_GZIP_FINAL_OUTPUTS", raising=False)
    monkeypatch.delenv("gzip_final_outputs", raising=False)
    results = []
    for mode in ("default", "0"):
        if mode == "0":
            monkeypatch.setenv("gzip_final_outputs", mode)
        root = tmp_path / mode
        value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
        published = refinement.finalize(root, value)
        manifest = published / "inputs.tsv"
        rows = refinement.verify_inputs(manifest)
        layout = refinement.verify_inputs(manifest, "coding_layout").split("\t")
        assert layout[4] == rows[0]["representative_map"]
        assert layout[-1] == "1"
        data = {}
        for row in rows:
            for role in refinement.EFFECTIVE_VIEW_NAMES:
                path = Path(row[role])
                assert (path.suffix == ".gz") == (mode == "default")
                raw = path.read_bytes()
                assert hashlib.sha256(raw).hexdigest() == row[role + "_sha256"]
                data[row["species"], role] = gzip.decompress(raw) if mode == "default" else raw
        results.append(data)
        before = (published / "receipt.json").stat().st_ino
        monkeypatch.setenv("gzip_final_outputs", "1" if mode == "0" else "0")
        assert refinement.finalize(root, value) == published
        assert (published / "receipt.json").stat().st_ino == before
        assert refinement.verify_inputs(manifest) == rows
    assert results[0] == results[1]


def test_effective_genome_preserves_original_gzip_and_uses_manifest_path(tmp_path):
    import gzip

    inputs, edges, rows = tiny_inputs(tmp_path)
    for row in rows:
        plain = Path(row['genome'])
        compressed = plain.with_suffix('.fa.gz')
        compressed.write_bytes(gzip.compress(plain.read_bytes()))
        row['genome'] = str(compressed)
    write_tsv(inputs, list(rows[0]), rows)
    root = tmp_path / 'refinement'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    source = {row['species']: row['genome'] for row in rows}
    for row in refinement.verify_inputs(effective / 'inputs.tsv'):
        genome = Path(row['genome'])
        assert genome.suffix == '.gz'
        assert genome.read_bytes() == Path(source[row['species']]).read_bytes()
        with refinement.indexed_genome(genome) as reference:
            assert reference.references


def test_effective_verification_retains_external_role_paths_and_checks_their_bytes(tmp_path):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    manifest, receipt_path = effective / 'inputs.tsv', effective / 'receipt.json'
    rows = refinement.read_table(manifest)
    external = tmp_path / 'external-genome.fa'
    shutil.copyfile(rows[0]['genome'], external)
    rows[0]['genome'] = str(external)
    write_tsv(manifest, list(rows[0]), rows)
    receipt = json.loads(receipt_path.read_text())
    receipt['files']['inputs.tsv'] = refinement.digest(manifest)
    refinement.atomic_json(receipt_path, receipt)
    assert refinement.verify_inputs(manifest)[0]['genome'] == str(external)
    external.write_bytes(external.read_bytes() + b'\n')
    with pytest.raises(ValueError, match='Effective input changed'):
        refinement.verify_inputs(manifest)


def test_effective_verification_checks_role_hashes_and_unselected_receipt_members(tmp_path):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    effective = refinement.finalize(root, refinement.plan(root, inputs=inputs, edges=edges, mode='off'))
    manifest, receipt_path = effective / 'inputs.tsv', effective / 'receipt.json'
    rows = refinement.read_table(manifest)
    rows[0]['genome_sha256'] = '0' * 64
    write_tsv(manifest, list(rows[0]), rows)
    receipt = json.loads(receipt_path.read_text())
    receipt['files']['inputs.tsv'] = refinement.digest(manifest)
    refinement.atomic_json(receipt_path, receipt)
    with pytest.raises(ValueError, match='Effective input changed'):
        refinement.verify_inputs(manifest)
    rows[0]['genome_sha256'] = refinement.digest(rows[0]['genome'])
    write_tsv(manifest, list(rows[0]), rows)
    receipt['files']['inputs.tsv'] = refinement.digest(manifest)
    refinement.atomic_json(receipt_path, receipt)
    auxiliary = effective / 'species_genetic_code.tsv'
    auxiliary.write_bytes(auxiliary.read_bytes() + b'\n')
    with pytest.raises(ValueError, match='Effective view is incomplete or corrupt'):
        refinement.verify_inputs(manifest)


def test_correspondence_rejects_absent_locus(tmp_path):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    links = refinement.read_table(edges)
    links[0]["gene_b"] = "Species_donor1_absent"
    write_tsv(edges, list(links[0]), links)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    with pytest.raises(ValueError, match="absent locus"):
        refinement.correspondence(root, value)


def test_one_to_many_correspondence_abstains_for_ambiguous_duplicate_copy(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    donor = rows[1]
    genome, gff, cds = [Path(donor[role]) for role in ("genome", "gff", "cds")]
    genome.write_text(genome.read_text() + ">chr2\nATGAAATTTTAA\n")
    gff.write_text(gff.read_text() + "chr2\ts\tgene\t1\t12\t.\t+\t.\tID=g2\n"
                   "chr2\ts\tmRNA\t1\t12\t.\t+\t.\tID=t3;Parent=g2\n"
                   "chr2\ts\tCDS\t1\t12\t.\t+\t0\tID=c4;Parent=t3\n")
    cds.write_text(cds.read_text() + ">g2\nATGAAATTTTAA\n")
    links = refinement.read_table(edges)
    links.append({**links[0], "gene_b": donor["species"] + "_g2"})
    write_tsv(edges, list(links[0]), links)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    output = refinement.correspondence(root, value)
    actual = json.loads((output / "edges.json").read_text())
    duplicated = [edge for edge in actual if {edge["species_a"], edge["species_b"]} == {rows[0]["species"], donor["species"]}]
    assert len(duplicated) == 2 and all(edge["ambiguous"] for edge in duplicated)
    choices = json.loads((refinement.select(root, value) / "selection.json").read_text())["selections"]
    target = next(row for row in choices if row["species"] == rows[0]["species"])
    assert target["candidate_id"] == "Species_target_t1"
    assert target["status"] != "selected"


def test_qc_fails_on_corrupt_catalog_receipt_artifact(tmp_path):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    refinement.finalize(root, value)
    artifact = root / "catalog" / "Species_target" / "catalog.json"
    artifact.write_text(artifact.read_text() + "\n")
    result = subprocess.run([sys.executable, refinement.__file__, "qc", "--output", str(root)],
                            text=True, capture_output=True)
    assert result.returncode != 0
    assert "Corrupt refinement stage" in result.stderr


@pytest.mark.parametrize("damage", ["missing_catalog", "missing_index", "foreign_key", "upstream_key", "effective_key"])
def test_qc_requires_every_stage_and_its_current_dependency_key(tmp_path, damage):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    refinement.finalize(root, value)
    assert all(refinement.inspect_stages(root, value).values())
    if damage.startswith("missing_"):
        directory = root / ("catalog/Species_target" if damage == "missing_catalog" else "catalog_index")
        shutil.rmtree(directory)
    else:
        path = root / ("effective/receipt.json" if damage == "effective_key" else "selection_final/receipt.json")
        receipt = json.loads(path.read_text())
        if damage in {"foreign_key", "effective_key"}:
            receipt["key"]["plan"] = "other-run"
        else:
            receipt["key"]["dependencies"]["correspondence"] = "obsolete-stage"
        path.write_text(json.dumps(receipt))
    result = subprocess.run([sys.executable, refinement.__file__, "qc", "--output", str(root)],
                            text=True, capture_output=True)
    assert result.returncode != 0
    assert "Corrupt refinement stage" in result.stderr


@pytest.mark.parametrize("damage", ["genetic_code", "species", "missing_row"])
def test_copied_effective_manifest_cannot_change_unhashed_metadata(tmp_path, damage):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    published = effective / "inputs.tsv"
    copied = tmp_path / "copied.tsv"
    shutil.copyfile(published, copied)
    assert refinement.verify_inputs(copied) == refinement.verify_inputs(published)
    rows = refinement.read_table(copied)
    if damage == "missing_row":
        rows.pop()
    else:
        rows[0][damage] = "4" if damage == "genetic_code" else "Foreign_species"
    write_tsv(copied, list(rows[0]), rows)
    with pytest.raises(ValueError, match="manifest differs from the published view"):
        refinement.verify_inputs(copied)


def test_inconsistent_supplied_cds_is_archived_and_excluded_without_genomic_substitution(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    cds = Path(target["cds"])
    supplied = b">t1 conflicting supplied genotype\naTgCcCcCcTaA\n"
    cds.write_bytes(supplied)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, policy="longest", mode="off")
    effective = refinement.finalize(root, value)
    archived = effective / "source_cds" / (target["species"] + ".fa")
    assert archived.read_bytes() == supplied
    assert hashlib.sha256(archived.read_bytes()).hexdigest() == hashlib.sha256(cds.read_bytes()).hexdigest()
    assert gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()) == Path(target["gff"]).read_bytes()
    for role in ("species_cds", "species_protein"):
        assert gzip.decompress((effective / role / (target["species"] + ".fa.gz")).read_bytes()).decode() == ""
    assert "ID=t1" not in gzip.decompress((effective / "species_gff" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    assert "ID=t1;Parent=g" in gzip.decompress((effective / "full_annotation" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    excluded = refinement.read_table(effective / "effective_exclusions.tsv")
    assert [(r["gene_id"], r["reason"]) for r in excluded] == [(target["species"] + "_g", "source_cds_sequence_mismatch")]
    catalog = json.loads((root / "catalog" / target["species"] / "catalog.json").read_text())
    candidate = next(c for g in catalog["loci"] for c in g["candidates"] if c["source_transcript_id"] == "t1")
    assert candidate["cds"] == "ATGAAACCCTAA"
    assert candidate["source_cds"][0]["cds"] == "aTgCcCcCcTaA"
    assert not candidate["source_cds"][0]["sequence_agreement"]
    assert not candidate["quality"]["usable"]


def test_pseudogenic_transcript_type_preserves_cds_but_cannot_admit_protein(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    source.write_text(source.read_text().replace("\tmRNA\t1\t12\t.\t+\t.\tID=t1", "\tpseudogenic_transcript\t1\t12\t.\t+\t.\tID=t1"))
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, policy="longest", mode="off")
    effective = refinement.finalize(root, value)
    selected = refinement.build_catalog(target["species"], effective / "species_cds" / (target["species"] + ".fa.gz"),
                                        effective / "species_gff" / (target["species"] + ".gff3.gz"), target["genome"])
    candidate = selected["loci"][0]["candidates"][0]
    assert candidate["source_transcript_id"] == "t1"
    assert candidate["cds"] == "ATGAAACCCTAA"
    assert candidate["quality"]["annotated_pseudogene"]
    assert not candidate["quality"]["usable"]
    assert gzip.decompress((effective / "species_protein" / (target["species"] + ".fa.gz")).read_bytes()).decode() == ""
    assert "pseudogenic_transcript" in gzip.decompress((effective / "full_annotation" / (target["species"] + ".gff3.gz")).read_bytes()).decode()


def test_ancestor_axis_problem_is_excluded_consistently_from_effective_views(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    original = source.read_text().replace("chr1\ts\tgene\t1\t12\t.\t+", "chr2\ts\tgene\t1\t12\t.\t-")
    source.write_text(original)
    genome = Path(target["genome"])
    genome.write_text(genome.read_text() + ">chr2\nATGAAACCCTAA\n")
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    for role in ("species_cds", "species_protein"):
        assert gzip.decompress((effective / role / (target["species"] + ".fa.gz")).read_bytes()).decode() == ""
    assert "\tCDS\t" not in gzip.decompress((effective / "species_gff" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    exclusions = refinement.read_table(effective / "effective_exclusions.tsv")
    assert [(row["species"], row["reason"]) for row in exclusions] == [
        (target["species"], "invalid_annotation_structure:ancestor_contig_or_strand_mismatch")]
    assert gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()) == source.read_bytes()
    assert "chr2\ts\tgene\t1\t12\t.\t-" in gzip.decompress((effective / "full_annotation" / (target["species"] + ".gff3.gz")).read_bytes()).decode()


@pytest.mark.parametrize("attributes,identifier", [
    ('gene_id "g"; gene_name "value=retained";', "g"),
    ('gene_id "g%2C1";', "g%2C1"),
    ('ID=g%2C1;Name=value%3Dretained', "g,1"),
])
def test_gene_bound_expansion_uses_typed_gtf_and_gff_identities(attributes, identifier):
    original = f"chr1\ts\tgene\t101\t130\t.\t+\t.\t{attributes}\n"
    derived, changes = refinement.extend_gene_bounds(original, {identifier: (100, 160)})
    assert derived.split("\t")[3:5] == ["101", "160"]
    assert derived.split("\t")[8].strip() == attributes
    assert changes == [{"source_gene_id": identifier, "before": [101, 130], "after": [101, 160]}]


def test_full_gtf_view_preserves_noncoding_metadata_and_synthesizes_missing_graph_nodes():
    original = ('chr1\tprovider\tCDS\t1\t12\t.\t+\t0\tgene_id "g"; transcript_id "t"; custom "a=b;kept";\n'
                'chr1\tprovider\texon\t31\t42\t.\t-\t.\tgene_id "nc"; transcript_id "nct"; note "noncoding=kept";\n'
                'chr1\tprovider\tgene\t61\t72\t5.5\t+\t.\tgene_id "other"; gene_name "name=kept";\n')
    derived = refinement.selected_gff_rows(original, set(), retain_all=True)
    parsed = [(fields[2], refinement.parse_gff_attributes(fields[8])) for line in derived.splitlines()
              if not line.startswith("#") and len(fields := line.split("\t")) == 9]
    assert derived.startswith("##gff-version 3\n")
    assert {attrs["ID"][0] for kind, attrs in parsed if kind == "gene"} == {"g", "nc", "other"}
    assert {attrs["ID"][0] for kind, attrs in parsed if kind == "mRNA"} == {"t"}
    assert {attrs["ID"][0] for kind, attrs in parsed if kind == "transcript"} == {"nct"}
    assert any(kind == "CDS" and attrs["custom"] == ("a=b;kept",) and attrs["Parent"] == ("t",) for kind, attrs in parsed)
    assert any(kind == "exon" and attrs["note"] == ("noncoding=kept",) and attrs["Parent"] == ("nct",) for kind, attrs in parsed)
    assert any(attrs.get("gene_name") == ("name=kept",) for _, attrs in parsed)


def test_existing_gff3_structured_alignment_attributes_keep_original_syntax():
    original = ("##gff-version 3\nchr1\ts\tgene\t1\t12\t.\t+\t.\tID=g\n"
                "chr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n"
                "chr1\ts\tCDS\t1\t12\t.\t+\t0\tParent=t;Target=query 1 4 +;Gap=M4\n")
    for retain_all in (False, True):
        derived = refinement.selected_gff_rows(original, {"t"}, retain_all=retain_all)
        assert "Target=query 1 4 +;Gap=M4" in derived


def test_missing_explicit_gff3_gene_parent_is_synthesized_in_derived_views():
    original = ("##gff-version 3\nchr1\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g%2C1;custom=provider%3Devidence\n"
                "chr1\ts\tCDS\t1\t12\t.\t+\t0\tParent=t\n")
    for retain_all in (False, True):
        derived = refinement.selected_gff_rows(original, {"t"}, retain_all=retain_all)
        records = [(fields, refinement.parse_gff_attributes(fields[8])) for line in derived.splitlines()
                   if not line.startswith("#") and len(fields := line.split("\t")) == 9]
        identifiers = {attrs["ID"][0] for _, attrs in records if attrs.get("ID")}
        assert identifiers == {"t", "g,1"}
        assert all(set(attrs.get("Parent", ())) <= identifiers for _, attrs in records)
        assert "custom=provider%3Devidence" in derived


@pytest.mark.parametrize("compressed", [False, True])
def test_source_annotation_archive_preserves_decoded_crlf_bytes(tmp_path, compressed):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    path = Path(target["gff"])
    content = path.read_bytes().replace(b"\n", b"\r\n")
    if compressed:
        path = path.with_suffix(path.suffix + ".gz")
        path.write_bytes(gzip.compress(content))
        target["gff"] = str(path)
        write_tsv(inputs, list(rows[0]), rows)
    else:
        path.write_bytes(content)
    before = path.read_bytes()
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    assert gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()) == content
    assert path.read_bytes() == before


def test_coge_export_copies_share_the_same_catalog_and_effective_graph(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    path = Path(target['gff'])
    annotation = (
        'chr1\tCoGe\tgene\t1\t12\t.\t+\t.\tID=g',
        'chr1\tCoGe\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g',
        'chr1\tCoGe\texon\t1\t12\t.\t+\t.\tID=e1;Parent=t1',
        'chr1\tCoGe\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=t1',
    )
    text = '##gff-version 3\n' + ''.join(f'{line};coge_fid={copy * 4 + i}\n'
                  for copy in range(1, 4) for i, line in enumerate(annotation))
    path.write_text(text)
    root = tmp_path / 'run'
    plan = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    effective = refinement.finalize(root, plan)
    species = target['species']
    for view in ('species_gff', 'analysis_gff', 'full_annotation'):
        output = gzip.decompress((effective / view / (species + '.gff3.gz')).read_bytes()).decode()
        assert output.count('\tmRNA\t') == output.count('\tCDS\t') == 1
    assert gzip.decompress((effective / 'source_annotation' / (species + '.gff3.gz')).read_bytes()).decode() == text
    assert gzip.decompress((effective / 'species_transcript' / (species + '.fa.gz')).read_bytes()).decode().splitlines()[1] == 'ATGAAACCCTAA'
    assert gzip.decompress((effective / 'analysis_cds' / (species + '.fa.gz')).read_bytes()).decode().splitlines()[1] == 'ATGAAACCCTAA'


@pytest.mark.parametrize("implicit, grouped", [(False, False), (True, False), (False, True)])
def test_rna_confirmed_addition_expands_canonical_full_gtf_graph_without_changing_source(tmp_path, monkeypatch, implicit, grouped):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    genomic = "ATGGTACCCTAA" + "C" * 30 + "AGAAATAA" + "C" * 40
    for row in rows:
        Path(row["genome"]).write_text(">chr1\n" + genomic + "\n")
    Path(target["cds"]).write_text(">t1\nATGGTACCCTAA\n")
    source = ('chr1\tprovider\tgene\t1\t12\t5.5\t+\t.\tgene_id "g"; gene_name "coding=name";\n'
              'chr1\tprovider\ttranscript\t1\t12\t7.5\t+\t.\tgene_id "g"; transcript_id "t1";\n'
              'chr1\tprovider\tCDS\t1\t12\t.\t+\t0\tgene_id "g"; transcript_id "t1";\n'
              'chr1\tprovider\ttranscript\t1\t12\t.\t+\t.\tgene_id "g"; transcript_id "t2";\n'
              'chr1\tprovider\tCDS\t1\t6\t.\t+\t0\tgene_id "g"; transcript_id "t2";\n'
              'chr1\tprovider\tCDS\t10\t12\t.\t+\t0\tgene_id "g"; transcript_id "t2";\n'
              'chr1\tprovider\texon\t61\t72\t9.5\t+\t.\tgene_id "nc"; transcript_id "nct"; note "noncoding=kept";\n')
    if implicit:
        source = "".join(line for line in source.splitlines(keepends=True) if line.split("\t")[2] in {"CDS", "exon"})
    if grouped:
        source = source.replace('chr1\tprovider\texon\t61', '###\nchr1\tprovider\texon\t61')
    original = source.replace("\n", "\r\n").encode()
    Path(target["gff"]).write_bytes(original)
    for donor in rows[1:]:
        Path(donor["cds"]).write_text(">t1\nATGAAATAA\n")
        Path(donor["gff"]).write_text("##gff-version 3\nchr1\ts\tgene\t1\t50\t.\t+\t.\tID=g\n"
                                      "chr1\ts\tmRNA\t1\t50\t.\t+\t.\tID=t1;Parent=g\n"
                                      "chr1\ts\tCDS\t1\t3\t.\t+\t0\tParent=t1\n"
                                      "chr1\ts\tCDS\t45\t50\t.\t+\t0\tParent=t1\n")
    def predicted_paths(_tmp, windows, _proteins, _genome, _code, _max_intron, _cpus, *, compact, executable):
        return [dict(query=region["id"], seqid=seqid, strand="+", cds=[[0 - start, 3 - start, 0], [44 - start, 50 - start, 0]],
                     frameshift=False, coverage=1.0, identity=1.0)
                for (seqid, start, _end), regions in windows.items() for region in regions]
    monkeypatch.setattr(refinement.rescue, "search_intervals", predicted_paths)
    rna = tmp_path / 'whole_RNA_fixture.tsv'
    write_tsv(rna, ['species', 'seqid', 'strand', 'cds_blocks', 'transcript_id', 'count'],
              [dict(species=target['species'], seqid='chr1', strand='+', cds_blocks='[[0,3],[44,50]]',
                    transcript_id='mocked_whole_RNA', count=1)])
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, rna=rna, mode="conservative", min_cds_nt=0)
    effective = refinement.finalize(root, value)
    predictions = json.loads((root / "predictions" / target["species"] / "predictions.json").read_text())
    accepted = [row for row in predictions if row["status"] == "accepted"]
    assert len(accepted) == 1
    assert accepted[0]["candidate"]["quality"]["representative_eligible"]
    assert gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()) == original
    full = effective / "full_annotation" / (target["species"] + ".gff3.gz")
    records = [fields for line in gzip.decompress(full.read_bytes()).decode().splitlines() if not line.startswith("#") and len(fields := line.split("\t")) == 9]
    parsed = [(fields, refinement.parse_gff_attributes(fields[8])) for fields in records]
    identifiers = {attrs["ID"][0] for _, attrs in parsed if attrs.get("ID")}
    assert all(set(attrs.get("Parent", ())) <= identifiers for _, attrs in parsed)
    assert next(fields[3:5] for fields, attrs in parsed if attrs.get("ID") == ("g",)) == ["1", "50"]
    assert any(attrs.get("note") == ("noncoding=kept",) for _, attrs in parsed)
    if grouped:
        gene_group, _ = gzip.decompress(full.read_bytes()).decode().split('###\n', 1)
        predicted_id = accepted[0]["candidate"]["source_transcript_id"]
        assert f"ID={predicted_id};Parent=g;" in gene_group
        assert f"Parent={predicted_id}" in gene_group
    if not implicit:
        assert any(attrs.get("gene_name") == ("coding=name",) for _, attrs in parsed)
    audit = json.loads((effective / "gene_bounds_changes.json").read_text())
    assert any(row["species"] == target["species"] and row["source_gene_id"] == "g" and row["after"] == [1, 50] for row in audit)
    recatalog = refinement.build_catalog(target["species"], effective / "all_candidates" / (target["species"] + ".fa.gz"),
                                        full, effective / "species_genome" / (target["species"] + ".fa.gz"))
    assert recatalog["summary"]["candidates"] == 3
    assert all(candidate["quality"]["usable"] for gene in recatalog["loci"] for candidate in gene["candidates"])


def test_refined_representative_preserves_historical_rescue_locus_without_borrowing_old_path_support(tmp_path, monkeypatch):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target, name = rows[0], rows[0]['species']
    gene_id = name + '_ggrescue_locus'
    full_cds, old_cds = 'ATGAAAATGATGCCCTAA', 'ATGATGCCCTAA'
    genome = 'C' * 94 + full_cds + 'C' * 20
    history = {'representative_status': 'ambiguous', 'selection_policy': 'longest_cds_then_coding_shape',
               'locus_independent_donor_species_count': '2', 'orthology': 'unassigned', 'expected_copy': 'unassigned'}
    source_attrs = (';representative_status=ambiguous;representative_selection_policy=longest_cds_then_coding_shape'
                    ';locus_independent_donor_species_count=2;rescue_orthology=unassigned;rescue_expected_copy=unassigned')
    source = ('##gff-version 3\n'
              f'chr1\tgenegalleon_rescue\tgene\t101\t112\t.\t+\t.\tID={gene_id}{source_attrs}\n'
              f'chr1\tgenegalleon_rescue\tmRNA\t101\t112\t.\t+\t.\tID=old_primary;Parent={gene_id}{source_attrs};path_independent_donor_species_count=1\n'
              'chr1\tgenegalleon_rescue\tCDS\t101\t112\t.\t+\t0\tID=old_cds;Parent=old_primary\n'
              f'chr1\tgenegalleon_rescue\tmRNA\t104\t112\t.\t+\t.\tID=old_alternative;Parent={gene_id}{source_attrs};path_independent_donor_species_count=1;support=homology_coding_path\n'
              'chr1\tgenegalleon_rescue\tCDS\t104\t112\t.\t+\t0\tID=old_alt_cds;Parent=old_alternative\n')
    Path(target['cds']).write_text(f'>{gene_id}\n{old_cds}\n')
    Path(target['gff']).write_text(source)
    for row in rows:
        Path(row['genome']).write_text('>chr1\n' + genome + '\n')
        if row is not target:
            Path(row['cds']).write_text('>g\n' + full_cds + '\n')
            Path(row['gff']).write_text('##gff-version 3\nchr1\ts\tgene\t95\t112\t.\t+\t.\tID=g\n'
                                        'chr1\ts\tmRNA\t95\t112\t.\t+\t.\tID=t1;Parent=g\n'
                                        'chr1\ts\tCDS\t95\t112\t.\t+\t0\tID=c1;Parent=t1\n')
    links = refinement.read_table(edges)
    for edge in links:
        for side in ('a', 'b'):
            if edge['species_' + side] == name:
                edge['gene_' + side] = gene_id
    write_tsv(edges, list(links[0]), links)
    def predicted_paths(_tmp, windows, _proteins, _genome, _code, _max_intron, _cpus, *, compact, executable):
        return [dict(query=region['id'], seqid=seqid, strand='+', cds=[[94 - start, 112 - start, 0]],
                     frameshift=False, coverage=1., identity=1.)
                for (seqid, start, _end), regions in windows.items() for region in regions]
    monkeypatch.setattr(refinement.rescue, 'search_intervals', predicted_paths)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='conservative', min_cds_nt=0,
                            isoform_adoption='conservation_supported', min_margin=.01)
    effective = refinement.finalize(root, value)
    chosen, = [r for r in refinement.read_table(effective / 'representative_map.tsv.gz') if r['species'] == name]
    assert chosen['gene_id'] == gene_id and '_ggrefine_' in chosen['candidate_id']
    accepted, = [r for r in json.loads((root / 'predictions' / name / 'predictions.json').read_text()) if r['status'] == 'accepted']
    assert accepted['candidate']['quality']['representative_eligible']
    assert accepted['candidate']['quality']['representative_admission'] == 'conservation_supported'
    assert len(accepted['candidate']['support']['donors']) == 2
    assert gzip.decompress((effective / 'source_annotation' / (name + '.gff3.gz')).read_bytes()) == source.encode()
    assert list(refinement.rescue.fasta_records(effective / 'species_cds' / (name + '.fa.gz'))) == [(gene_id, gene_id, full_cds)]
    for role in ('species_gff', 'analysis_gff'):
        gff = effective / role / (name + '.gff3.gz')
        records = [line.split('\t') for line in gzip.decompress(gff.read_bytes()).decode().splitlines() if '\t' in line]
        gene_attrs, = [refinement.parse_gff_attributes(row[8]) for row in records if row[2] == 'gene']
        path_attrs, = [refinement.parse_gff_attributes(row[8]) for row in records if row[2] == 'mRNA']
        assert gene_attrs['ID'] == (gene_id,)
        assert gene_attrs['source_rescue_representative_status'] == ('ambiguous',)
        assert gene_attrs['source_rescue_locus_independent_donor_species_count'] == ('2',)
        assert 'representative_status' not in path_attrs and 'source_rescue_representative_status' not in path_attrs
        assert path_attrs['path_independent_donor_species_count'] == ('2',)
        catalog = refinement.build_catalog(name, effective / 'species_cds' / (name + '.fa.gz'), gff,
                                           effective / 'species_genome' / (name + '.fa.gz'))
        assert catalog['loci'][0]['gene_id'] == gene_id
        candidate, = catalog['loci'][0]['candidates']
        assert candidate['source_rescue_locus_provenance'] == history
        assert 'rescue_path_selection' not in candidate
        assert catalog['loci'][0]['source_rescue_locus_provenance'] == history
    full = effective / 'full_annotation' / (name + '.gff3.gz')
    full_catalog = refinement.build_catalog(name, effective / 'species_cds' / (name + '.fa.gz'), full,
                                          effective / 'species_genome' / (name + '.fa.gz'))
    selected_path, = [c for c in full_catalog['loci'][0]['candidates'] if c['source_transcript_id'] == chosen['source_transcript_id']]
    assert selected_path['source_rescue_locus_provenance'] == history and 'rescue_path_selection' not in selected_path
    assert 'ID=old_primary;' in gzip.decompress(full.read_bytes()).decode() and 'ID=old_alternative;' in gzip.decompress(full.read_bytes()).decode()


def test_historical_rescue_locus_count_cannot_be_borrowed_as_new_path_support():
    old = {'rescue_path_selection': {'representative_status': 'ambiguous', 'selection_policy': 'longest_cds_then_coding_shape',
                                   'locus_independent_donor_species_count': '2', 'path_independent_donor_species_count': '1'}}
    gene = {'gene_id': 'Target_ggrescue_locus', 'seqid': 'chr', 'strand': '+', 'candidates': [old]}
    candidate = {'candidate_id': 'new', 'source_transcript_id': 'new', 'blocks': [[0, 12, 0]],
                 'support': {'donors': ['Donor1', 'Donor2', 'Donor3', 'Target']}}
    lines = refinement.candidate_gff(gene, candidate, 'Target').splitlines()
    assert 'source_rescue_locus_independent_donor_species_count=2' in lines[0]
    assert 'path_independent_donor_species_count=3' in lines[1]
    assert 'representative_status=ambiguous' not in lines[1]
    altered = copy.deepcopy(old)
    altered['rescue_path_selection']['locus_independent_donor_species_count'] = '3'
    gene['candidates'].append(altered)
    with pytest.raises(ValueError, match='Conflicting historical rescue locus provenance'):
        refinement.candidate_gff(gene, candidate, 'Target')


@pytest.mark.parametrize("implicit", [False, True])
def test_gtf_without_id_parent_reexports_exact_selected_path_and_metadata(tmp_path, implicit):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    source.write_text('chr1\tprovider\tgene\t1\t12\t6.5\t+\t.\tgene_id "g"; gene_name "original name";\n'
                      'chr1\tprovider\ttranscript\t1\t12\t8.5\t+\t.\tgene_id "g"; transcript_id "t1"; custom "selected evidence";\n'
                      'chr1\tprovider\texon\t1\t12\t.\t+\t.\tgene_id "g"; transcript_id "t1"; exon_number "1"; custom "selected exon evidence";\n'
                      'chr1\tprovider\tCDS\t1\t12\t.\t+\t0\tgene_id "g"; transcript_id "t1";\n'
                      'chr1\tprovider\ttranscript\t1\t12\t.\t+\t.\tgene_id "g"; transcript_id "t2";\n'
                      'chr1\tprovider\tCDS\t1\t6\t.\t+\t0\tgene_id "g"; transcript_id "t2";\n'
                      'chr1\tprovider\tCDS\t10\t12\t.\t+\t0\tgene_id "g"; transcript_id "t2";\n')
    if implicit:
        source.write_text("".join(line for line in source.read_text().splitlines(keepends=True) if line.split("\t")[2] in {"CDS", "exon"}))
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, policy="longest", mode="off")
    effective = refinement.finalize(root, value)
    selected_gff = effective / "species_gff" / (target["species"] + ".gff3.gz")
    selected = refinement.build_catalog(target["species"], effective / "species_cds" / (target["species"] + ".fa.gz"), selected_gff, target["genome"])
    assert selected["summary"]["candidates"] == 1
    assert selected["loci"][0]["candidates"][0]["source_transcript_id"] == "t1"
    assert selected["loci"][0]["candidates"][0]["cds"] == "ATGAAACCCTAA"
    parsed = [(fields[2], refinement.parse_gff_attributes(fields[8])) for line in gzip.decompress(selected_gff.read_bytes()).decode().splitlines()
              if not line.startswith("#") and len(fields := line.split("\t")) == 9]
    assert all("t2" not in attributes.get("transcript_id", ()) for _feature, attributes in parsed)
    assert any(feature == "exon" and attributes.get("custom") == ("selected exon evidence",) for feature, attributes in parsed)
    if not implicit:
        assert any(attributes.get("custom") == ("selected evidence",) for _feature, attributes in parsed)
        assert '\tprovider\tgene\t1\t12\t6.5\t' in gzip.decompress(selected_gff.read_bytes()).decode()
    assert gzip.decompress((effective / "source_annotation" / (target["species"] + ".gff3.gz")).read_bytes()) == source.read_bytes()


def test_embedded_fasta_directive_is_exact_and_comment_mentions_are_preserved(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    source.write_text(source.read_text().replace("##gff-version 3\n", "##gff-version 3\n# provider comment mentions ##FASTA without starting a sequence section\n")
                      + "##FASTA\n>chr1\nATGAAACCCTAA\n")
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    selected = gzip.decompress((effective / "species_gff" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    assert "# provider comment mentions ##FASTA" in selected
    assert "ID=t1;Parent=g" in selected
    assert "\n##FASTA\n" not in selected
    full = gzip.decompress((effective / "full_annotation" / (target["species"] + ".gff3.gz")).read_bytes()).decode()
    assert "ID=t1;Parent=g" in full and "ID=t2;Parent=g" in full
    assert full.endswith("##FASTA\n>chr1\nATGAAACCCTAA\n")


def test_named_stage_guard_also_freezes_global_rna_evidence(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    rna = tmp_path / "rna.tsv"
    evidence = dict(species=rows[0]["species"], seqid="chr1", strand="+", cds_blocks="[[0,12]]", transcript_id="rna", count=1)
    write_tsv(rna, list(evidence), [evidence])
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, rna=rna, mode="off")
    refinement.catalog_species(root, value, rows[0]["species"])
    write_tsv(rna, list(evidence), [{**evidence, "count": 2}])
    with pytest.raises(ValueError, match="Frozen refinement input changed"):
        refinement.catalog_species(root, value, rows[0]["species"])


def test_saved_plan_rejects_changed_library_identity(tmp_path, monkeypatch):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    assert value["request"]["dependencies"]["pairwise_aligner_sha256"]
    original = refinement.importlib.metadata.version
    monkeypatch.setattr(refinement.importlib.metadata, "version", lambda name: "changed-library-version" if name == "biopython" else original(name))
    with pytest.raises(ValueError, match="Refinement implementation changed"):
        refinement.load(root)


@pytest.mark.parametrize("helper", ["format_species_constants.py", "format_species_writers.py"])
def test_saved_plan_binds_shared_formatter_identity_helpers(tmp_path, monkeypatch, helper):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    assert helper in value["request"]["implementation"]
    original = refinement.digest
    monkeypatch.setattr(refinement, "digest", lambda path: "changed-helper" if Path(path).name == helper else original(path))
    with pytest.raises(ValueError, match="Refinement implementation changed"):
        refinement.load(root)


@pytest.mark.parametrize('damage', ['receipt', 'content'])
def test_selection_does_not_publish_when_dependency_changes_during_build(tmp_path, monkeypatch, damage):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    refinement.correspondence(root, value)
    original = refinement.select_from_store

    def changed_dependency(*args, **kwargs):
        result = original(*args, **kwargs)
        path = root / 'correspondence' / ('receipt.json' if damage == 'receipt' else 'edges.json')
        path.write_text(path.read_text() + '\n')
        return result

    monkeypatch.setattr(refinement, 'select_from_store', changed_dependency)
    with pytest.raises(ValueError, match='Stage dependenc'):
        refinement.select(root, value)
    assert not (root / 'selection_initial/receipt.json').exists()
    assert (root / 'selection_initial.failed/selection.json').exists()


@pytest.mark.parametrize('predictions', [False, True])
def test_catalog_index_scratch_build_and_checked_publication(tmp_path, monkeypatch, predictions):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    db = refinement.catalog_index(root, value, predictions=predictions)
    expected = db.read_bytes()
    receipt = json.loads((db.parent / 'receipt.json').read_text())
    db.parent.rename(tmp_path / 'original-index')
    scratch = tmp_path / 'scratch'
    scratch.mkdir()
    built = []

    @contextmanager
    def scratch_directory(staging):
        with refinement.tempfile.TemporaryDirectory(dir=scratch) as directory:
            work = Path(directory)
            yield work
            built.append((work / 'loci.sqlite3').read_bytes())
            assert not (work / 'loci.sqlite3-journal').exists()

    monkeypatch.setattr(refinement, 'scratch_build_directory', scratch_directory)
    if predictions:
        # With no accepted predictions, copy the verified initial index
        # directly into staging without importing or opening it for writes.
        @wraps(refinement.build_store)
        def unexpected_reimport(*args):
            pytest.fail('Final index re-imported the locus catalogs')

        monkeypatch.setattr(refinement, 'build_store', unexpected_reimport)
    assert refinement.catalog_index(root, value, predictions=predictions) == db
    assert built == ([] if predictions else [expected])
    assert db.read_bytes() == expected
    published = json.loads((db.parent / 'receipt.json').read_text())
    assert published['key'] == receipt['key']
    assert published['files']['loci.sqlite3'] == receipt['files']['loci.sqlite3']
    assert published['files']['summary.json'] == receipt['files']['summary.json']
    assert not any(scratch.iterdir())


def test_final_catalog_index_rejects_catalog_receipt_change_after_initial_index(tmp_path, monkeypatch):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    refinement.catalog_index(root, value)
    for name in value['species']:
        refinement.predict_species(root, value, name)
    receipt = root / 'catalog' / value['species'][0] / 'receipt.json'

    def change_catalog(_root, _value, name, _cpus=1):
        if name == value['species'][-1]:
            receipt.write_bytes(receipt.read_bytes() + b'\n')

    monkeypatch.setattr(refinement, 'predict_species', change_catalog)
    with pytest.raises(ValueError, match='Initial refinement index catalog receipts changed'):
        refinement.catalog_index(root, value, predictions=True)
    assert not (root / 'catalog_index_final').exists()


@pytest.mark.parametrize('consumer', ['correspondence', 'selection_initial', 'selection_final', 'prediction', 'effective'])
@pytest.mark.parametrize('damage', ['receipt', 'content'])
def test_all_index_consumers_refuse_changes_during_cached_invocation(tmp_path, monkeypatch, consumer, damage):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    monkeypatch.setattr(refinement, '_INVOCATION_CACHE', {})
    final_index = consumer in {'selection_final', 'effective'}
    db = refinement.catalog_index(root, value, predictions=final_index)
    if consumer in {'selection_initial', 'selection_final'}:
        refinement.correspondence(root, value)
    elif consumer == 'prediction':
        refinement.select(root, value)
    elif consumer == 'effective':
        refinement.select(root, value, predictions=True)
    changed = False

    def change_index():
        nonlocal changed
        if changed:
            return
        if damage == 'receipt':
            receipt = db.parent / 'receipt.json'
            receipt.write_text(receipt.read_text() + '\n')
        else:
            with sqlite3.connect(db) as connection:
                gene, serialized = connection.execute('SELECT gene_id,json FROM loci WHERE species=?', ('Species_target',)).fetchone()
                locus = json.loads(serialized)
                for candidate in locus['candidates']:
                    candidate['quality']['audit_marker'] = 'changed_after_dependency_verification'
                connection.execute('UPDATE loci SET json=? WHERE species=? AND gene_id=?',
                                   (json.dumps(locus), 'Species_target', gene))
        changed = True

    if consumer == 'correspondence':
        original = refinement.iter_locus_keys

        def changing_keys(*args, **kwargs):
            yield from original(*args, **kwargs)
            change_index()

        monkeypatch.setattr(refinement, 'iter_locus_keys', changing_keys)
        def operation():
            return refinement.correspondence(root, value)
        publication = root / 'correspondence'
    elif consumer.startswith('selection_'):
        if final_index:
            original_copy = refinement.shutil.copyfile

            def changing_selection_copy(source, destination):
                result = original_copy(source, destination)
                if Path(source) == root / 'selection_initial/selection.json':
                    change_index()
                return result

            monkeypatch.setattr(refinement.shutil, 'copyfile', changing_selection_copy)
        else:
            original = refinement.select_from_store

            def changing_selection(*args, **kwargs):
                result = original(*args, **kwargs)
                change_index()
                return result

            monkeypatch.setattr(refinement, 'select_from_store', changing_selection)
        def operation():
            return refinement.select(root, value, predictions=final_index)
        publication = root / consumer
    elif consumer == 'prediction':
        original = refinement.rescue.stage

        def changing_prediction(run_root, relative, key, builder, guard=None):
            def changed_builder(path):
                builder(path)
                change_index()
            return original(run_root, relative, key, changed_builder, guard)

        monkeypatch.setattr(refinement.rescue, 'stage', changing_prediction)
        def operation():
            return refinement.predict_species(root, value, 'Species_target')
        publication = root / 'predictions' / 'Species_target'
    else:
        original = refinement.iter_loci

        def changing_loci(path, *args, **kwargs):
            if Path(path) == db:
                change_index()
            yield from original(path, *args, **kwargs)

        monkeypatch.setattr(refinement, 'iter_loci', changing_loci)
        def operation():
            return refinement.finalize(root, value)
        publication = root / 'effective'
    with pytest.raises(ValueError, match='Stage dependenc'):
        operation()
    assert changed
    assert not (publication / 'receipt.json').exists()
    assert publication.with_name(publication.name + '.failed').exists()


def test_effective_binds_directly_read_catalog_metadata_content(tmp_path, monkeypatch):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    monkeypatch.setattr(refinement, '_INVOCATION_CACHE', {})
    refinement.select(root, value, predictions=True)
    original = refinement.analysis_coding_candidate
    metadata = root / 'catalog' / 'Species_target' / 'catalog_metadata.json'

    def changing_metadata(*args, **kwargs):
        result = original(*args, **kwargs)
        metadata.write_text(metadata.read_text() + '\n')
        return result

    monkeypatch.setattr(refinement, 'analysis_coding_candidate', changing_metadata)
    with pytest.raises(ValueError, match='Stage dependency content changed'):
        refinement.finalize(root, value)
    assert not (root / 'effective' / 'receipt.json').exists()


@pytest.mark.parametrize('mutation_boundary', ['reading_id_map', 'hashing_outputs'])
def test_correspondence_binds_prepared_id_map_content_while_reading(tmp_path, monkeypatch, mutation_boundary):
    inputs, edges, _rows = tiny_inputs(tmp_path)
    root, anchor_root = tmp_path / 'run', tmp_path / 'anchors'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    anchor_root.mkdir()
    anchor_plan = {'synteny_jobs': [], 'request': {'sources': value['request']['sources'],
                                                  'files': value['request']['files']}}
    refinement.atomic_json(anchor_root / 'plan.json', anchor_plan)
    value['request'].update(rescue_output=str(anchor_root), edges=None)
    refinement.atomic_json(root / 'plan.json', value)
    for name in value['species']:
        directory = anchor_root / 'prepared' / name
        directory.mkdir(parents=True)
        mapping = directory / 'genes.id_map.tsv'
        write_tsv(mapping, ['jcvi_id', 'locus_id', 'original_id', 'status'],
                  [dict(jcvi_id='g', locus_id='g', original_id='g', status='selected')])
        refinement.atomic_json(directory / 'receipt.json', {'key': {'plan': refinement.digest(anchor_root / 'plan.json'), 'species': name},
                                                           'files': {'genes.id_map.tsv': refinement.digest(mapping)}})
    def frozen_producer(_root, *, inspect_only):
        assert inspect_only is True
        return anchor_plan

    monkeypatch.setattr(refinement.rescue, 'load', frozen_producer)
    original = refinement.read_table
    damaged = anchor_root / 'prepared' / value['species'][-1] / 'genes.id_map.tsv'

    def changing_id_map(path):
        result = original(path)
        if mutation_boundary == 'reading_id_map' and Path(path) == damaged:
            damaged.write_text(damaged.read_text() + '\n')
        return result

    monkeypatch.setattr(refinement, 'read_table', changing_id_map)
    original_hash_outputs = refinement.rescue.hash_outputs

    def changing_output_hashes(directory, **kwargs):
        result = original_hash_outputs(directory, **kwargs)
        if mutation_boundary == 'hashing_outputs' and (directory / 'edges.json').exists():
            damaged.write_text(damaged.read_text() + '\n')
        return result

    monkeypatch.setattr(refinement.rescue, 'hash_outputs', changing_output_hashes)
    with pytest.raises(ValueError, match='Stage dependency content changed'):
        refinement.correspondence(root, value)
    assert not (root / 'correspondence' / 'receipt.json').exists()


def test_refinement_reuses_verified_comparisons_from_an_older_rescue_backend(tmp_path, monkeypatch):
    job = {'a': 'A', 'b': 'B', 'index': 1, 'id': 'comparison_000001'}
    plan = {'request': {'tools': {'kfFractBias': 'legacy'}}, 'synteny_jobs': [job]}
    refinement.atomic_json(tmp_path / 'plan.json', plan)
    plan_hash = refinement.digest(tmp_path / 'plan.json')
    for name in ('A', 'B'):
        prepared = tmp_path / 'prepared' / name
        prepared.mkdir(parents=True)
        bed = prepared / 'genes.bed'
        bed.write_text('chr1\t0\t3\tx\t0\t+\n')
        refinement.atomic_json(prepared / 'receipt.json', {
            'key': {'plan': plan_hash, 'species': name}, 'files': {'genes.bed': refinement.digest(bed)}})
    comparison = tmp_path / 'synteny' / job['id']
    comparison.mkdir(parents=True)
    blocks = comparison / 'blocks.json'
    refinement.atomic_json(blocks, [])
    receipt = comparison / 'receipt.json'
    refinement.atomic_json(receipt, {'key': refinement.rescue.comparison_key(tmp_path, job),
                                     'files': {'blocks.json': refinement.digest(blocks)}})

    def unexpected_search(*_args, **_kwargs):
        pytest.fail('Refinement must consume the frozen comparison')

    monkeypatch.setattr(refinement.rescue, 'synteny', unexpected_search)
    with refinement.invocation_context(2):
        assert refinement.refinement_comparison(tmp_path, plan, job, None, 2, None, rebuild=True) == refinement.digest(receipt)
    refinement.atomic_json(blocks, [[['changed', 'payload']]])
    with refinement.invocation_context(2), pytest.raises(ValueError, match='Restore it using the original rescue plan'):
        refinement.refinement_comparison(tmp_path, plan, job, None, 2, None, rebuild=True)


def test_analysis_view_clips_only_known_partial_bases_and_retains_raw_cds(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    Path(target['cds']).write_text('>g\nTATGAAATAA\n')
    Path(target['genome']).write_text('>chr1\nTATGAAATAA\n')
    Path(target['gff']).write_text('##gff-version 3\n'
                                  'chr1\ts\tgene\t1\t10\t.\t+\t.\tID=g\n'
                                  'chr1\ts\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g\n'
                                  'chr1\ts\texon\t1\t10\t.\t+\t.\tParent=t1;Note=original\n'
                                  'chr1\ts\tCDS\t1\t10\t.\t+\t1\tParent=t1\n')
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off', policy='longest')
    effective = refinement.finalize(root, value)
    name = target['species']
    assert gzip.decompress((effective / 'species_cds' / (name + '.fa.gz')).read_bytes()).decode() == f'>{name}_g\nTATGAAATAA\n'
    assert gzip.decompress((effective / 'analysis_cds' / (name + '.fa.gz')).read_bytes()).decode() == f'>{name}_g\nATGAAATAA\n'
    assert gzip.decompress((effective / 'species_protein' / (name + '.fa.gz')).read_bytes()).decode() == f'>{name}_g\nMK\n'
    coding = refinement.build_catalog(name, effective / 'analysis_cds' / (name + '.fa.gz'),
                                      effective / 'analysis_gff' / (name + '.gff3.gz'), effective / 'species_genome' / (name + '.fa.gz'))
    candidate = coding['loci'][0]['candidates'][0]
    assert candidate['blocks'] == [[1, 10, 0]]
    assert candidate['cds'] == 'ATGAAATAA' and candidate['protein'] == 'MK'
    assert candidate['quality']['usable']
    assert 'Note=original' in gzip.decompress((effective / 'analysis_gff' / (name + '.gff3.gz')).read_bytes()).decode()
    admission = next(row for row in refinement.read_table(effective / 'coding_admission.tsv.gz') if row['species'] == name)
    assert (admission['head_bases_removed'], admission['tail_bases_removed']) == ('1', '0')
    layout = refinement.verify_inputs(effective / 'inputs.tsv', 'coding_layout').split('\t')
    assert Path(layout[0]) == effective / 'analysis_cds'
    assert Path(layout[2]) == effective / 'analysis_gff'
    assert layout[-1] == '1'


def test_coding_analysis_binds_common_code_and_rejects_mixed_code_models(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    for row in rows:
        row['genetic_code'] = 4
    write_tsv(inputs, list(rows[0]), rows)
    root = tmp_path / 'uniform'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    effective = refinement.finalize(root, value)
    assert refinement.verify_inputs(effective / 'inputs.tsv', 'coding_layout').split('\t')[-1] == '4'
    rows[0]['genetic_code'] = 1
    write_tsv(inputs, list(rows[0]), rows)
    mixed = tmp_path / 'mixed'
    value = refinement.plan(mixed, inputs=inputs, edges=edges, mode='off')
    effective = refinement.finalize(mixed, value)
    assert len(refinement.verify_inputs(effective / 'inputs.tsv', 'layout').split('\t')) == 6
    with pytest.raises(ValueError, match='one common genetic code'):
        refinement.verify_inputs(effective / 'inputs.tsv', 'coding_layout')


@pytest.mark.parametrize("encoded,decoded", [("t%2C1", "t,1"), ("t%252C1", "t%2C1"),
                                             ("t%3B1", "t;1"), ("t%3D1", "t=1")])
def test_effective_gff_preserves_escaped_identity_through_selected_readers(tmp_path, encoded, decoded):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    source.write_text(source.read_text().replace("ID=t1;", "ID=" + encoded + ";").replace("Parent=t1", "Parent=" + encoded))
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, policy="longest", mode="off")
    effective = refinement.finalize(root, value)
    selected_path = effective / "species_gff" / (target["species"] + ".gff3.gz")
    assert "ID=" + encoded + ";Parent=g" in gzip.decompress(selected_path.read_bytes()).decode()
    assert "Parent=" + encoded in gzip.decompress(selected_path.read_bytes()).decode()
    selected = refinement.build_catalog(target["species"], effective / "species_cds" / (target["species"] + ".fa.gz"), selected_path, target["genome"])
    assert selected["summary"]["candidates"] == 1
    assert selected["loci"][0]["candidates"][0]["source_transcript_id"] == decoded
    assert selected["loci"][0]["candidates"][0]["cds"] == "ATGAAACCCTAA"
    reader = import_module("gff2genestat")
    columns = ["sequence", "source", "feature", "start", "end", "score", "strand", "phase", "attributes"]
    traits = reader.process_single_gff(selected_path.name, str(selected_path.parent), [target["species"] + "_g"],
                                       "CDS", "longest", columns, ["gene_id", "feature_size", "gff_transcript_id"],
                                       representative_map=effective / "representative_map.tsv.gz")
    assert traits.iloc[0].gff_transcript_id == decoded
    assert traits.iloc[0].feature_size == 12
    resolver = import_module("cds_resolution")
    resolved, traits_path, report_path = resolver.resolve(effective / "species_cds" / (target["species"] + ".fa.gz"),
                                                         selected_path, target["genome"], tmp_path / "resolved",
                                                         representative_map=effective / "representative_map.tsv.gz")
    assert gzip.decompress(resolved.read_bytes()) == gzip.decompress((effective / "species_cds" / (target["species"] + ".fa.gz")).read_bytes())
    assert refinement.read_table(traits_path)[0]["gff_transcript_id"] == decoded
    assert json.loads(report_path.read_text())["accepted_count"] == 1


def test_literal_gtf_percent_identity_survives_catalog_export_and_cds_resolution(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    target = rows[0]
    source = Path(target["gff"])
    source.write_text('chr1\tprovider\tgene\t1\t12\t.\t+\t.\tgene_id "g";\n'
                      'chr1\tprovider\ttranscript\t1\t12\t.\t+\t.\tgene_id "g"; transcript_id "t%2C1";\n'
                      'chr1\tprovider\tCDS\t1\t12\t.\t+\t0\tgene_id "g"; transcript_id "t%2C1"; Note "source,metadata;literal%25";\n')
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    choices = refinement.read_table(effective / "representative_map.tsv.gz")
    assert next(row for row in choices if row["species"] == target["species"])["source_transcript_id"] == "t%2C1"
    selected_path = effective / "species_gff" / (target["species"] + ".gff3.gz")
    assert "ID=t%252C1" in gzip.decompress(selected_path.read_bytes()).decode()
    assert "Parent=t%252C1" in gzip.decompress(selected_path.read_bytes()).decode()
    selected = refinement.build_catalog(target["species"], effective / "species_cds" / (target["species"] + ".fa.gz"), selected_path, target["genome"])
    assert selected["loci"][0]["candidates"][0]["source_transcript_id"] == "t%2C1"
    attrs = [refinement.parse_gff_attributes(line.split("\t")[8]) for line in gzip.decompress(selected_path.read_bytes()).decode().splitlines() if "\tCDS\t" in line]
    assert attrs[0]["Note"] == ("source,metadata;literal%25",)
    resolver = import_module("cds_resolution")
    output, traits, report = resolver.resolve(effective / "species_cds" / (target["species"] + ".fa.gz"), selected_path,
                                              target["genome"], tmp_path / "resolved", representative_map=effective / "representative_map.tsv.gz")
    assert gzip.decompress(output.read_bytes()).decode() == ">" + target["species"] + "_g\nATGAAACCCTAA\n"
    assert refinement.read_table(traits)[0]["gff_transcript_id"] == "t%2C1"
    assert json.loads(report.read_text())["accepted_count"] == 1


@pytest.mark.parametrize("rna_case", ["absent", "whole_path", "partial", "disconnected"])
def test_original_short_isoform_requires_whole_target_rna_for_major_span_loss(tmp_path, rna_case):
    names = ["Species_target", "Species_donor1", "Species_donor2"]
    first, middle, last = "ATG" + "AAA" * 12, "CCC" * 18, "GGG" * 12 + "TAA"
    genomic = first + "N" * 20 + middle + "N" * 20 + last
    long_cds, short_cds = first + middle + last, first + last
    assert len(short_cds) < .70 * len(long_cds)
    all_blocks = [[0, 39], [59, 113], [133, 172]]
    rows = []
    for name in names:
        cds, gff, genome = [tmp_path / (name + suffix) for suffix in (".fa", ".gff3", ".genome.fa")]
        genome.write_text(">chr1\n" + genomic + "\n")
        annotation = "##gff-version 3\nchr1\tsource\tgene\t1\t172\t.\t+\t.\tID=g\n"
        paths = {"long": all_blocks, "short": [all_blocks[0], all_blocks[2]]} if name == names[0] else {"short": [all_blocks[0], all_blocks[2]]}
        for transcript, blocks in paths.items():
            annotation += f"chr1\tsource\tmRNA\t1\t172\t.\t+\t.\tID={transcript};Parent=g\n"
            annotation += "".join(f"chr1\tsource\tCDS\t{start + 1}\t{end}\t.\t+\t0\tParent={transcript}\n" for start, end in blocks)
        gff.write_text(annotation)
        cds.write_text(">" + ("long" if name == names[0] else "short") + "\n" + (long_cds if name == names[0] else short_cds) + "\n")
        rows.append(dict(species=name, cds=str(cds), gff=str(gff), genome=str(genome), genetic_code=1))
    inputs, edges, rna = tmp_path / "inputs.tsv", tmp_path / "edges.tsv", tmp_path / "rna.tsv"
    write_tsv(inputs, list(rows[0]), rows)
    links = [dict(species_a=names[0], gene_a=names[0] + "_g", species_b=donor, gene_b=donor + "_g") for donor in names[1:]]
    write_tsv(edges, list(links[0]), links)
    evidence_path = None
    if rna_case != "absent":
        blocks = [all_blocks[0], all_blocks[2]] if rna_case == "whole_path" else [all_blocks[0]] if rna_case == "partial" else [all_blocks[0], [130, 169]]
        evidence = dict(species=names[0], seqid="chr1", strand="+", cds_blocks=json.dumps(blocks), transcript_id="target-short-RNA", count=4)
        write_tsv(rna, list(evidence), [evidence])
        evidence_path = rna
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, rna=evidence_path, mode="off")
    output = refinement.select(root, value)
    decisions = json.loads((output / "selection.json").read_text())["selections"]
    target = next(row for row in decisions if row["species"] == names[0])
    catalog = json.loads((root / "catalog" / names[0] / "catalog.json").read_text())
    original_short = next(candidate for candidate in catalog["loci"][0]["candidates"] if candidate["source_transcript_id"] == "short")
    assert original_short["origin"] == "original"
    assert original_short["quality"].get("rna_supported", False) is (rna_case == "whole_path")
    assert original_short.get("support", {}).get("rna_paths", []) == (["target-short-RNA"] if rna_case == "whole_path" else [])
    assert catalog["loci"][0]["source_baseline_candidate_id"] == names[0] + "_long"
    if rna_case == "whole_path":
        assert target["source_transcript_id"] == "short"
        assert target["status"] == "conserved"
    else:
        assert target["source_transcript_id"] == "long"
        assert target["reason"] == "shorter_than_source_major_coding_span"


def test_fractional_rna_coordinates_cannot_claim_a_coding_path():
    catalog, models, edges = classification_fixture()
    rna = [dict(species="Species_target", seqid="chr1", strand="+", cds_blocks="[[100.5,160]]",
                transcript_id="fractional-coordinate", count="3")]
    with pytest.raises(ValueError, match="(?i)(RNA|coordinate|integer)"):
        classify(catalog, models, edges, rna)


def test_selected_gff_preserves_source_utr_exon_metadata_and_filters_shared_parents():
    original = ("##gff-version 3\n# source attribution\n"
                "chr1\tprovider\tgene\t1\t30\t7.5\t+\t.\tID=g;Name=gene-name\n"
                "chr1\tprovider\tmRNA\t1\t30\t4.5\t+\t.\tID=t1;Parent=g;Note=unselected\n"
                "chr1\tprovider\tmRNA\t1\t30\t8.5\t+\t.\tID=t2;Parent=g;Note=selected\n"
                "chr1\tprovider\tfive_prime_UTR\t1\t3\t.\t+\t.\tID=u5;Parent=t1,t2;Note=shared-UTR\n"
                "chr1\tprovider\texon\t1\t15\t.\t+\t.\tID=e1;Parent=t1,t2;custom=exon-evidence\n"
                "chr1\tprovider\tCDS\t4\t15\t.\t+\t0\tID=c1;Parent=t1,t2;protein_id=protein\n"
                "chr1\tprovider\tCDS\t22\t30\t.\t+\t0\tID=c2;Parent=t1\n"
                "chr1\tprovider\tthree_prime_UTR\t19\t30\t.\t+\t.\tID=u3;Parent=t2;Note=own-UTR\n"
                "##FASTA\n>chr1\nACGT\n")
    selected = refinement.selected_gff_rows(original, {"t2"})
    assert "ID=t1;" not in selected and "ID=c2;" not in selected
    assert "Parent=t1" not in selected
    assert "ID=u5;Parent=t2;Note=shared-UTR" in selected
    assert "ID=e1;Parent=t2;custom=exon-evidence" in selected
    assert "ID=c1;Parent=t2;protein_id=protein" in selected
    assert "ID=u3;Parent=t2;Note=own-UTR" in selected
    assert "chr1\tprovider\tgene\t1\t30\t7.5\t+\t.\tID=g;Name=gene-name\n" in selected
    assert "chr1\tprovider\tmRNA\t1\t30\t8.5\t+\t.\tID=t2;Parent=g;Note=selected\n" in selected
    assert "# source attribution" in selected
    assert "##FASTA" not in selected and ">chr1" not in selected


def test_refinement_keeps_full_organelle_annotation_but_effective_representatives_stay_nuclear(tmp_path):
    inputs, edges, rows = tiny_inputs(tmp_path)
    for row in rows:
        genome, gff = Path(row["genome"]), Path(row["gff"])
        genome.write_text(genome.read_text() + ">cp\nATGTGATAA\n")
        gff.write_text(gff.read_text() + "cp\ts\tregion\t1\t9\t.\t+\t.\tID=cp_region;genome=chloroplast\n"
                       "cp\ts\tgene\t1\t9\t.\t+\t.\tID=cp_gene\n"
                       "cp\ts\tmRNA\t1\t9\t.\t+\t.\tID=cp_transcript;Parent=cp_gene\n"
                       "cp\ts\tCDS\t1\t9\t.\t+\t0\tID=cp_cds;Parent=cp_transcript\n")
    root = tmp_path / "run"
    value = refinement.plan(root, inputs=inputs, edges=edges, mode="off")
    effective = refinement.finalize(root, value)
    for row in rows:
        full = gzip.decompress((effective / "full_annotation" / (row["species"] + ".gff3.gz")).read_bytes()).decode()
        assert "ID=cp_transcript;Parent=cp_gene" in full
        selected = gzip.decompress((effective / "species_gff" / (row["species"] + ".gff3.gz")).read_bytes()).decode()
        assert "cp_transcript" not in selected
        assert "cp_transcript" not in gzip.decompress((effective / "representative_map.tsv.gz").read_bytes()).decode()


@pytest.mark.parametrize("case,expected", [("matched", 1), ("tandem", 0), ("low_identity", 0), ("contig_break", 0)])
def test_flanking_anchors_nominate_only_unambiguous_existing_broken_locus(tmp_path, case, expected):
    catalog_module = import_module("gene_model_catalog")
    store = import_module("gene_model_store")
    directories, position_index = [], {}
    species = ["Species_target", "Species_donor"]
    for name in species:
        positions, loci = {}, []
        genes = ["left", "broken", "right"]
        if case == "tandem" and name == species[0]:
            genes.insert(2, "extra_copy")
        for number, gene in enumerate(genes):
            seqid = "chr2" if case == "contig_break" and name == species[0] and gene == "right" else "chr1"
            start = number * 1000
            gene_id = name + "_" + gene
            protein = "M" * 200 if not (case == "low_identity" and name == species[0] and gene == "broken") else "W" * 200
            positions[gene_id] = dict(gene_id=gene_id, seqid=seqid, start=start, end=start + 603)
            candidate = dict(candidate_id=gene_id + ".t", source_transcript_id=gene + ".t", source_gene_id=gene,
                             seqid=seqid, strand="+", cds="ATG" * 200 + "TAA", protein=protein,
                             blocks=[[start, start + 603, 0]], quality={"usable": True}, origin="original")
            loci.append(dict(species=name, gene_id=gene_id, seqid=seqid, strand="+", candidates=[candidate]))
        tracks = {}
        for seqid in {position["seqid"] for position in positions.values()}:
            ordered = sorted((position for position in positions.values() if position["seqid"] == seqid), key=lambda position: position["start"])
            tracks[seqid] = [position["start"] for position in ordered], ordered
        position_index[name] = positions, tracks
        directory = tmp_path / name
        catalog_module.write_catalog(dict(schema_version=1, species=name, loci=loci), directory)
        directories.append(directory)
    db = tmp_path / "loci.sqlite3"
    store.build_store(directories, db)
    anchors = [(name + "_left" for name in species), (name + "_right" for name in species)]
    anchors = [tuple(pair) for pair in anchors]
    actual = refinement.infer_flanked_loci(db, *species, anchors, position_index, refinement.DEFAULTS)
    assert len(actual) == expected
    if actual:
        assert actual[0]["gene_a"] == "Species_target_broken"
        assert actual[0]["gene_b"] == "Species_donor_broken"
        assert actual[0]["evidence"]["kind"] == "two_flanking_anchors"
        assert not actual[0]["ambiguous"]


def test_automatic_assembly_detection_rejects_input_changed_before_preparation(tmp_path, monkeypatch):
    transcriptome = refinement.transcriptome
    assembly_dir = tmp_path / 'assembled_transcripts_with_isoforms'
    assembly_dir.mkdir()
    assembly = assembly_dir / 'Plant_example_isoform.fa'
    assembly.write_text('>TRINITY_DN1_c0_g1_i1\nATGAAATAA\n')
    corset = tmp_path / 'corset_clusters' / 'Plant_example_corset.clusters.tsv'
    corset.parent.mkdir()
    corset.write_text('obsolete Corset output\n')
    discover = transcriptome.discover_assemblies

    def change_after_discovery(*args):
        result = discover(*args)
        assert result['Plant_example'][1:3] == ('trinity', None)
        assembly.write_text('>TRINITY_DN1_c0_g1_i1\nATGCCCTAA\n')
        return result

    monkeypatch.setattr(transcriptome, 'discover_assemblies', change_after_discovery)
    with pytest.raises(OSError, match='File changed while hashing'):
        transcriptome.prepare_assemblies(tmp_path, set(), tmp_path / 'prepared', 1, None,
                                        refinement.FreshDigestBatch())


def test_rna_bam_discovery_rejects_cross_species_aliases_and_reindexes_stale_index(tmp_path):
    first = tmp_path / 'Plant_first.bam'
    first.write_bytes(b'bam')
    index = first.with_suffix('.bam.bai')
    index.touch()
    old = first.stat().st_mtime - 10
    import os
    os.utime(index, (old, old))
    aliases = tmp_path / 'Plant_first'
    aliases.mkdir()
    (aliases / 'copy.bam').hardlink_to(first)
    assert refinement.refinement_rna.discover(tmp_path, ['Plant_first']) == {
        'Plant_first': [{'bam': str(first), 'index': None}]}
    alias_index = aliases / 'copy.bam.bai'
    alias_index.touch()
    assert refinement.refinement_rna.discover(tmp_path, ['Plant_first']) == {
        'Plant_first': [{'bam': str(aliases / 'copy.bam'), 'index': str(alias_index)}]}
    (tmp_path / 'Plant_second.bam').symlink_to(first)
    with pytest.raises(ValueError, match='assigned to multiple species'):
        refinement.refinement_rna.discover(tmp_path, ['Plant_first', 'Plant_second'])


@pytest.mark.parametrize('same_locus', [False, True])
def test_nearest_donor_fusion_uses_rna_from_a_qualifying_isoform_of_same_locus(tmp_path, monkeypatch, same_locus):
    panel = {'sister_clades': {'target': [[['fusion'], ['split1']], [['split2']]]}}
    search = refinement.refinement_native_splits.DonorSearch(
        panel, None, tmp_path, 1, {('fusion', 'chr', '+', ((0, 12), (20, 32))): 2})
    original, left, right = 'MMMMKKKK', 'MMMM', 'KKKK'
    alignments = []
    for donor, protein, identifier, score in [
        ('fusion', original, 'best', 100), ('fusion', original, 'rna_isoform', 95),
        ('split1', left, 'left', 90), ('split1', right, 'right', 90),
        ('split2', left, 'left', 90), ('split2', right, 'right', 90),
    ]:
        alignments.append((protein, {'donor': donor, 'query': identifier, 'bitscore': score,
                                     'identity': 1., 'coverage': 1.}, str(len(protein)), 0, len(protein)))
    split_positions = {'left': ('left', 'chr', '+', 0, 12), 'right': ('right', 'chr', '+', 20, 32)}
    search.positions = {'split1': split_positions, 'split2': split_positions,
                        'fusion': {'best': ('old', 'chr', '+', 0, 32),
                                   'rna_isoform': ('old' if same_locus else 'another_gene', 'chr', '+', 0, 32)}}
    search.observed_fusions['fusion'] = {'rna_isoform': 2}
    monkeypatch.setattr(search, 'alignments', lambda *args, **kwargs: iter(alignments))
    decision, = search.fission_support('target', {'split': {
        'source_protein': original, 'proteins': (left, right),
        'source_windows': (set(range(4)), set(range(4, 8))),
    }}, {'min_support': 2}).values()
    assert decision['reason'] == ('closest_donor_fusion_supported_by_rna' if same_locus
                                  else 'mixed_closest_donor_architectures')
    assert decision['fusion_annotation_support'][0]['query'] == 'best'
    assert decision['fusion_annotation_support'][0]['rna_witnesses'] == (2 if same_locus else 0)
    assert decision['fusion_annotation_support'][0].get('rna_supported_query') == ('rna_isoform' if same_locus else None)


@pytest.mark.parametrize('conflict', ['off_locus', 'off_locus_with_local_split', 'second_fusion_hit', 'duplicated_block'])
def test_fission_resolves_only_a_uniquely_flanked_conflict(tmp_path, monkeypatch, conflict):
    splits = refinement.refinement_native_splits
    panel = {'sister_clades': {'target': [[['fusion', 'split1']], [['split2']]]}}
    flanks = {'a': ('a', 'chr', '+', 0, 10), 'b': ('b', 'chr', '+', 100, 110)}
    split_positions = {'left': ('left', 'chr', '+', 20, 32), 'right': ('right', 'chr', '+', 40, 52)}
    fused_positions = {**flanks, 'best': ('best', 'other', '+', 20, 52),
                       'alternative': ('alternative', 'chr', '+', 20, 52),
                       'a2': ('a2', 'other', '+', 0, 10), 'b2': ('b2', 'other', '+', 100, 110)}
    calls = []

    def flanking_blocks(target, donor):
        calls.append((target, donor))
        blocks = [[('a', 'b'), ('b', 'a')]]
        if conflict == 'duplicated_block':
            blocks.append([('a', 'a2'), ('b', 'b2')])
        return blocks, flanks

    search = splits.DonorSearch(panel, None, tmp_path, 1,
                               {('fusion', 'other', '+', ((20, 32), (40, 52))): 2},
                               flanking_blocks=flanking_blocks)
    search.observed_fusions['fusion'] = {'best': 2} if conflict.startswith('off_locus') else {}
    search.positions = {'split1': split_positions, 'split2': split_positions, 'fusion': fused_positions}
    original, left, right = 'MMMMKKKK', 'MMMM', 'KKKK'
    hits = [('fusion', original, 'best', 100)]
    if conflict == 'second_fusion_hit':
        hits.append(('fusion', original, 'alternative', 90))
    if conflict == 'off_locus_with_local_split':
        search.positions['fusion'].update(split_positions)
        hits.extend(('fusion', protein, gene, 100) for protein, gene in ((left, 'left'), (right, 'right')))
    hits += [(donor, protein, gene, 100)
             for donor in ('split1', 'split2') for protein, gene in ((left, 'left'), (right, 'right'))]
    alignments = [(protein, {'donor': donor, 'query': identifier, 'bitscore': score,
                             'identity': 1., 'coverage': 1.}, str(len(protein)), 0, len(protein))
                  for donor, protein, identifier, score in hits]
    monkeypatch.setattr(search, 'alignments', lambda *args, **kwargs: iter(alignments))
    candidate = {'source_protein': original, 'proteins': (left, right),
                 'source_windows': (set(range(4)), set(range(4, 8))),
                 'source_span': {'seqid': 'chr', 'strand': '+', 'start': 20, 'end': 52}}
    decisions = search.fission_support('target', {1: candidate, 2: candidate},
                                       {'min_support': 2, 'max_interval': 1000})
    assert calls == [('target', 'fusion')]
    for decision in decisions.values():
        if conflict.startswith('off_locus'):
            assert decision['reason'] == 'supported_split'
            assert decision['off_locus_fusion_donors'] == ['fusion']
            assert ('fusion' in {hit['species'] for hit in decision['support']}) == (
                conflict == 'off_locus_with_local_split')
        else:
            assert decision['reason'] == 'mixed_closest_donor_architectures'
            assert 'off_locus_fusion_donors' not in decision


@pytest.fixture
def flanked_native_pair(tmp_path, monkeypatch):
    from types import SimpleNamespace

    n = refinement.refinement_native_splits
    target = {'l': ('l', 'chr', '+', 20, 120), 'r': ('r', 'chr', '+', 2100, 2200)}
    blocks = {'far': [[('l', 'high'), ('r', 'low')]]}
    panel = {'donors': {'target': ['near', 'far', 'third']},
             'sister_clades': {'target': [[['near']], [['far', 'third']]]}}
    calls = []

    def flanks(species, donor):
        calls.append((species, donor))
        return (blocks[donor], target) if donor in blocks else None

    search = n.DonorSearch(panel, None, tmp_path, 1, flanking_blocks=flanks)
    search.positions = {
        'near': {'x': ('x', 'c', '+', 10, 310), 'y': ('y', 'c', '+', 10310, 10610)},
        'far': {'x': ('x', 'd', '-', 100500, 100800), 'y': ('y', 'd', '-', 200, 500),
                'insertion': ('i', 'd', '+', 800, 900),
                'low': ('lo', 'd', '+', 10, 110), 'high': ('hi', 'd', '+', 101000, 101100)}}
    a, b = 'M' * 100, 'K' * 100
    candidate = {'source_protein': a + b, 'proteins': (a, b),
                 'source_windows': (set(range(100)), set(range(100, 200))),
                 'source_span': dict(seqid='chr', strand='+', start=1000, end=2000)}

    def alignment(p, donor, query, score=100, identity=1., coverage=1.):
        return p, dict(donor=donor, query=query, bitscore=score, identity=identity, coverage=coverage), str(len(p)), 0, len(p)

    hits = [alignment(p, d, q) for d in ('near', 'far') for p, q in ((a, 'x'), (b, 'y'))]
    monkeypatch.setattr(search, 'alignments', lambda *args, **kwargs: iter(hits))
    params = dict(refinement.DEFAULTS)

    def evaluate(**kwargs):
        return search.fission_support('target', {'pair': candidate}, params, **kwargs)['pair']

    return SimpleNamespace(search=search, panel=panel, blocks=blocks, target=target, calls=calls, candidate=candidate,
                           hits=hits, alignment=alignment, params=params, evaluate=evaluate)


def _anchor_data(*blocks, swap=False):
    rows = [[(d, t, s) if swap else (t, d, s) for t, d, s in block] for block in blocks]
    raw = ''.join('###\n' + ''.join(f'{t}\t{d}\t{s}\n' for t, d, s in block) for block in rows)
    return [[(t, d) for t, d, _ in block] for block in rows], raw.encode()


@pytest.fixture
def scored_native_pair(flanked_native_pair):
    f = flanked_native_pair
    f.candidate['owner'] = 'gene'
    f.target.update(target_gene=('target_gene', 'chr', '+', 1000, 2000), r=('r', 'chr', '-', 2100, 2200),
                    u=('u', 'chr', '+', 0, 10), v=('v', 'chr', '+', 2300, 2400))
    f.near = f.search.positions['near']
    f.near.update(lo=('lo', 'c', '+', 0, 8), hi=('hi', 'c', '-', 10700, 10800),
                  lo2=('lo2', 'other', '+', 0, 8), hi2=('hi2', 'other', '+', 11000, 11100))
    f.direct = [('l', 'lo', 200), ('target_gene', 'x', '273L'), ('target_gene', 'y', 597),
                ('r', 'y', '47L'), ('r', 'hi', 563)]
    f.elsewhere = [('u', 'lo2', 300), ('v', 'hi2', 400)]
    return f


@pytest.mark.parametrize('case', ['normal', 'swapped', 'unreceipted', 'changed'])
def test_native_scores_follow_verified_pair_orientation(tmp_path, scored_native_pair, case):
    f = scored_native_pair
    swapped = case == 'swapped'
    job = dict(id='pair', a='near' if swapped else 'target', b='target' if swapped else 'near')
    refinement.atomic_json(tmp_path / 'plan.json', {'request': {'schema': refinement.rescue.SCHEMA},
                                                    'synteny_jobs': [job]})

    def receipt(directory, members, **deps):
        directory.mkdir(parents=True)
        for name, data in members.items():
            (directory / name).write_bytes(data)
        files = {name: refinement.digest(directory / name) for name in members}
        refinement.atomic_json(directory / 'receipt.json', {'key': {'dependencies': deps}, 'files': files})
        return refinement.digest(directory / 'receipt.json')

    blocks, raw = _anchor_data(f.direct, f.elsewhere, swap=swapped)
    bed = ''.join(f'{c}\t{a}\t{b}\t{t}\t0\t{s}\n' for t, c, s, a, b in f.target.values())
    prepared = receipt(tmp_path / 'prepared' / 'target', {'genes.bed': bed.encode()})
    directory = tmp_path / 'synteny' / 'pair'
    member = 'target.query.lifted.anchors'
    members = {'blocks.json': json.dumps(blocks).encode()}
    if case != 'unreceipted':
        members[member] = raw
    comparison = receipt(directory, members)
    if case == 'unreceipted':
        (directory / member).write_bytes(raw)
    correspondence = receipt(tmp_path / 'correspondence', {'edges.json': b'[]'},
                             anchors={'pair': comparison}, prepared={'target': prepared})
    selection = tmp_path / 'selected'
    selected = receipt(selection, {'selection.json': b'{}'}, correspondence=correspondence)
    with refinement.ReceiptSnapshot(refinement.rescue.verified) as proof:
        load = refinement.native_fission_blocks(tmp_path, {'rescue_output': tmp_path}, selection, selected, proof)
        if case == 'changed':
            (directory / member).write_bytes(raw.replace(b'47L', b'46L'))
            with pytest.raises(ValueError, match='Stage dependency content changed'):
                load('target', 'near')
            return
        f.blocks['near'], target = load('target', 'near')
        assert target == f.target
        assert (f.evaluate()['reason'] == 'supported_split') == (case != 'unreceipted')


@pytest.mark.parametrize('case', [
    'direct', 'inverted', 'left_minus', 'not_lifted', 'source_lifted', 'flank_lifted', 'second_primary',
    'source_boundary', 'flank_boundary', 'same_strand', 'wrong_partner_strand', 'wrong_query_strand',
    'other_target', 'other_source', 'other_flank', 'duplicate', 'other_tie', 'not_nearest',
    'partial', 'same_chromosome', 'unplaced', 'long', 'rival_hit',
])
def test_short_native_adjudicates_only_one_incompatible_lifted_edge(scored_native_pair, case):
    f = scored_native_pair
    rows, pos = f.direct, f.near
    scores = {'not_lifted': (3, 47), 'source_lifted': (2, '597L'), 'flank_lifted': (4, '563L'),
              'second_primary': (1, 273), 'source_boundary': (2, 470), 'flank_boundary': (4, 470)}
    if case in scores:
        i, score = scores[case]
        rows[i] = (*rows[i][:2], score)
    elif case in ('inverted', 'left_minus'):
        pos.update(x=('x', 'c', '-', 10310, 10610), y=('y', 'c', '-', 10, 310))
        if case == 'inverted':
            rows[0], rows[-1] = ('l', 'hi', 200), ('r', 'lo', 563)
        else:
            f.target['target_gene'] = ('target_gene', 'chr', '-', 1000, 2000)
            f.candidate['source_span']['strand'] = '-'
            f.blocks['far'] = [[('l', 'low'), ('r', 'high')]]
            rows[0], rows[3] = ('l', 'lo', 563), ('l', 'y', '47L')
    elif case == 'same_strand':
        f.target['r'] = ('r', 'chr', '+', 2100, 2200)
    elif case == 'wrong_partner_strand':
        pos['hi'] = ('hi', 'c', '+', 10700, 10800)
    elif case == 'wrong_query_strand':
        pos['y'] = ('y', 'c', '-', 10310, 10610)
    elif case in ('other_target', 'other_source', 'other_flank'):
        t, q = {'other_target': ('z', 'y'), 'other_source': ('target_gene', 'z'), 'other_flank': ('z', 'hi')}[case]
        f.elsewhere.append((t, q, 300))
    elif case == 'duplicate':
        rows.append(rows[3])
    elif case in ('other_tie', 'not_nearest'):
        f.target['z'] = ('z', 'chr', '-', 2100 if case == 'other_tie' else 2050, 2150)
        pos['z'] = ('z', 'c', '-', 10900, 11000)
        rows.append(('z', 'z', 100))
    elif case in ('partial', 'same_chromosome'):
        pos.update(lo2=('lo2', 'c', '+', 0, 500 if case == 'partial' else 10800),
                   hi2=('hi2', 'c', '+', 11000, 11100))
    elif case == 'unplaced':
        f.elsewhere.append(('z', 'unknown', 100))
    elif case == 'long':
        pos['y'] = ('y', 'c', '+', 10311, 10611)
    elif case == 'rival_hit':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'near', 'copy', 95))
    f.blocks['near'] = refinement.refinement_native_splits.scored_anchor_blocks(*_anchor_data(rows, f.elsewhere))
    record = f.evaluate()
    if case not in ('direct', 'inverted', 'left_minus'):
        assert record['reason'] == 'insufficient_collinear_donor_species'
        return
    assert record['basis'] == 'oriongeno_and_flanked_donor_pairs'
    assert [h['species'] for h in record['support']] == ['far', 'near']
    pair = record['support'][1]
    assert pair['relative_locus'] == 'ambiguous'
    evidence = pair['internal_anchors']
    flank, partner, _ = rows[0] if case == 'left_minus' else rows[-1]
    assert evidence['disregarded_edge'] == dict(target=flank, query='y', score=47, lifted=True,
                                                reason='weak_lifted_link_incompatible_with_flank_orientation')
    assert evidence['lifted_source_link'] == dict(target='target_gene', query='x', score=273, lifted=True)
    assert evidence['primary_links'] == [dict(target='target_gene', query='y', score=597),
                                         dict(target=flank, query=partner, score=563)]
    assert f.search.relative_locus('target', 'near', f.candidate['source_span'], ['x', 'y']) is None
    assert f.evaluate() == record and len(f.calls) == 2


@pytest.mark.parametrize('case', [
    'direct', 'inverted', 'nearest', 'target_overlap', 'donor_overlap', 'inside', 'same_chromosome',
    'singleton', 'unexamined', 'third_block', 'unplaced', 'duplicate', 'repeated', 'extra_partner',
    'rival_partner', 'rival_primary', 'rival_source', 'rival_query', 'remote_primary', 'primary_alias',
])
def test_lifted_edge_flank_reuse_requires_a_checked_empty_interval(scored_native_pair, case):
    f = scored_native_pair
    n = refinement.refinement_native_splits
    f.target['v'] = ('v', 'chr', '+', 2040, 2080)
    f.near['extra'] = ('extra', 'other', '-', 11200, 11300)
    extra = ('r', 'extra', 200)
    other = [*f.elsewhere, extra]
    blocks = [other, f.direct]
    if case == 'inverted':
        other[:2] = [('u', 'hi2', 300), ('v', 'lo2', 400)]
        f.near.update(lo2=('lo2', 'other', '+', 200, 250), extra=('extra', 'other', '+', 0, 100))
        blocks.reverse()
    elif case in ('nearest', 'target_overlap'):
        start = 2300 if case == 'nearest' else 2090
        f.target['v'] = ('v', 'chr', '+', start, start+50)
    elif case in ('donor_overlap', 'inside'):
        start = 11099 if case == 'donor_overlap' else 6000
        f.near['extra'] = ('extra', 'other', '-', start, start+100)
    elif case == 'same_chromosome':
        for q in ('lo2', 'hi2', 'extra'):
            _, _, strand, start, end = f.near[q]
            f.near[q] = (q, 'c', strand, start+20000, end+20000)
    elif case in ('singleton', 'unexamined'):
        blocks.append([other.pop()] + ([other.pop()] if case == 'unexamined' else []))
    elif case in ('third_block', 'repeated', 'rival_partner', 'rival_primary', 'rival_source', 'rival_query'):
        t, q = {'third_block': ('r', 'unknown'), 'repeated': ('r', 'extra'), 'rival_partner': ('u', 'extra'),
                'rival_primary': ('v', 'hi'), 'rival_source': ('target_gene', 'extra'),
                'rival_query': ('v', 'x')}[case]
        blocks.append([(t, q, 400)])
    elif case in ('unplaced', 'duplicate', 'extra_partner'):
        other.append({'unplaced': ('missing', 'z', 400), 'duplicate': extra, 'extra_partner': ('r', 'lo2', 100)}[case])
    elif case == 'remote_primary':
        f.target.update(p=('p', 'remote', '+', 0, 20), q=('q', 'remote', '-', 100, 120))
        f.near['z'] = ('z', 'c', '+', 8, 10)
        blocks.append([('p', 'z', 300), ('q', 'hi', 400)])
    elif case == 'primary_alias':
        f.near['extra'] = ('hi', *f.near['extra'][1:])
    f.blocks['near'] = n.scored_anchor_blocks(*_anchor_data(*blocks))
    record = f.evaluate()
    if case not in ('direct', 'inverted'):
        assert record['fallback']['excluded_donors']['near'] == 'ambiguous_flanks'
        assert record['reason'] == 'insufficient_collinear_donor_species'
        return
    assert record['basis'] == 'oriongeno_and_flanked_donor_pairs'
    vote = record['support'][1]
    assert vote['relative_locus'] == 'ambiguous'
    assert vote['internal_anchors']['external_marker_reuse'] == {
        'reason': 'outside_empty_interval_on_other_donor_chromosome', 'target': 'r', 'query': 'extra',
        'outer_anchors': [list(row[:2]) for row in other[:2]],
        'donor_interval': ['other', 250, 11000, '-'] if case == 'inverted' else ['other', 8, 11000, '+']}
    assert f.evaluate() == record and len(f.calls) == 2


@pytest.mark.parametrize('fault', ['absent', 'bad_score', 'bad_mark', 'extra', 'truncated', 'swapped',
                                   'reordered', 'merged', 'non_utf8', 'no_header', 'extra_field'])
def test_unmatched_scores_never_partially_enable_native_proofs(scored_native_pair, fault):
    f = scored_native_pair
    blocks, raw = _anchor_data(f.direct, f.elsewhere)
    bad = {'absent': None, 'bad_score': raw.replace(b'400', b'NaN'), 'bad_mark': raw.replace(b'47L', b'47LL'),
           'extra': raw + b'###\nu v 1\n', 'truncated': raw.rsplit(b'\n', 2)[0],
           'swapped': _anchor_data(f.direct, f.elsewhere, swap=True)[1],
           'reordered': _anchor_data(f.direct, f.elsewhere[::-1])[1], 'merged': raw.replace(b'\n###\n', b'\n'),
           'non_utf8': raw.replace(b'400', b'\xff'), 'no_header': raw[4:], 'extra_field': raw.replace(b'400', b'400 2')}
    f.blocks['near'] = refinement.refinement_native_splits.scored_anchor_blocks(blocks, bad[fault])
    assert f.blocks['near'] == blocks
    assert f.evaluate()['reason'] == 'insufficient_collinear_donor_species'


@pytest.mark.parametrize('case', [
    'inside', 'elsewhere', 'same_chromosome', 'minus_target', 'long_consecutive', 'boundary', 'higher_minimum',
    'one_branch', 'minimum', 'no_pooling', 'no_inside', 'overlap_interval', 'partial_query', 'unplaced', 'inverted_bounds',
    'duplicate', 'rival_query', 'rival_source', 'split_blocks', 'no_score', 'lifted', 'short_unanchored',
    'tie', 'insufficient_paired', 'distant', 'overlap', 'missing_flank', 'wrong_owner', 'fusion', 'start',
])
def test_independent_primary_native_pairs(scored_native_pair, case):
    f = scored_native_pair
    n = refinement.refinement_native_splits
    # One nonconsecutive pair and one inverted pair at the 100 kb limit.
    f.near['i'] = ('i', 'c', '-', 400, 500)
    links = [('target_gene', 'x', 273), ('target_gene', 'y', 597)]
    near = [[f.direct[0], *links, f.direct[-1]]]
    far = [[('l', 'high', 300), *links, ('r', 'low', 400)]]
    if case in ('elsewhere', 'same_chromosome', 'overlap_interval', 'partial_query', 'no_inside', 'unplaced'):
        near.insert(0, f.elsewhere)
        if case in ('same_chromosome', 'overlap_interval', 'partial_query'):
            end = {'same_chromosome': 10850, 'overlap_interval': 10699, 'partial_query': 10609}[case]
            f.near.update(lo2=('lo2', 'c', '+', end-5, end), hi2=('hi2', 'c', '+', 11000, 11100))
        elif case == 'no_inside':
            far.append(f.elsewhere)
            f.search.positions['far'].update(lo2=f.near['lo2'], hi2=f.near['hi2'])
        elif case == 'unplaced':
            f.elsewhere.append(('missing', 'unknown', 50))
    elif case == 'minus_target':
        f.candidate['source_span']['strand'] = '-'
        f.target['target_gene'] = ('target_gene', 'chr', '-', 1000, 2000)
        for block in (near[0], far[0]):
            block[0], block[-1] = ('l', block[-1][1], 300), ('r', block[0][1], 400)
    elif case == 'long_consecutive':
        del f.search.positions['far']['insertion']
    elif case in ('boundary', 'insufficient_paired'):
        p, h, _, start, length = f.hits[3]
        paired = 90 if case == 'boundary' else 89
        h.update(identity=.50, coverage=.90)
        f.hits[3] = p, h, str(paired) + 'A-' * (100 - paired), start, length
    elif case in ('minimum', 'higher_minimum', 'no_pooling'):
        f.params['min_support'] = 3
        if case == 'higher_minimum':
            f.search.positions['third'] = f.search.positions['far']
            f.blocks['third'] = n.scored_anchor_blocks(*_anchor_data(*far))
        if case == 'no_pooling':
            near.append(f.elsewhere)
            f.search.positions['third'] = {q: f.near[q] for q in 'xy'}
        if case != 'minimum':
            f.hits.extend(f.alignment(p, 'third', q) for p, q in zip(f.candidate['proteins'], 'xy', strict=True))
    elif case == 'one_branch':
        f.panel['sister_clades']['target'] = [[['near', 'far']]]
    elif case == 'inverted_bounds':
        far[0][0], far[0][-1] = ('l', 'low', 300), ('r', 'high', 400)
    elif case == 'duplicate':
        far[0].append(links[0])
    elif case in ('rival_query', 'rival_source'):
        far.append([('other', 'x', 300)] if case == 'rival_query' else [('target_gene', 'unknown', 300)])
    elif case == 'split_blocks':
        far.append([far[0].pop(2)])
    elif case == 'lifted':
        far[0][2] = ('target_gene', 'y', '597L')
    elif case == 'short_unanchored':
        del f.near['i']
        near.append(f.elsewhere)
        near[0].pop(1)
    elif case == 'tie':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'far', 'copy', 95, coverage=.2))
    elif case == 'distant':
        f.search.positions['far']['x'] = ('x', 'd', '-', 100501, 100801)
    elif case == 'overlap':
        f.near['y'] = ('y', 'c', '+', 309, 609)
    elif case == 'missing_flank':
        far[0].pop()
    elif case == 'wrong_owner':
        f.candidate['owner'] = 'gene.1'
    elif case == 'fusion':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'third', 'fusion'))
    elif case == 'start':
        f.candidate.update(genetic_code=1, paths=[{'sequence': 'TTG'}, {'sequence': 'ATG'}])
    f.blocks['near'] = n.scored_anchor_blocks(*_anchor_data(*near, swap=True), swap=True)
    f.blocks['far'] = _anchor_data(*far)[0] if case == 'no_score' else n.scored_anchor_blocks(*_anchor_data(*far))
    record = f.evaluate()
    if case in ('inside', 'elsewhere', 'same_chromosome', 'minus_target', 'long_consecutive', 'boundary', 'higher_minimum'):
        assert record['reason'] == 'supported_split' and record['basis'] == 'oriongeno_and_primary_donor_pairs'
        assert record['fallback']['complementary_reason'] == 'missing_short_consecutive_pair'
        assert record['fallback']['primary_pair_species'] == [h['species'] for h in record['support']]
        assert len(record['support']) == f.params['min_support'] and len(record['split_support_groups']) == 2
        assert all(h['pair_role'] == 'primary_pair' and len(h['internal_anchors']['primary_links']) == 2
                   for h in record['support'])
        if case in ('elsewhere', 'same_chromosome'):
            assert record['fallback']['inside_species'] == ['far']
            assert record['support'][1]['relative_locus'] == 'ambiguous'
        assert f.evaluate() == record and len(f.calls) == f.params['min_support']
    else:
        assert record['reason'] == 'insufficient_collinear_donor_species' and 'basis' not in record
        if case == 'no_inside':
            assert record['fallback']['primary_pairs']['reason'] == 'missing_inside_primary_pair'
        if case == 'one_branch':
            assert record['fallback']['primary_pairs']['reason'] == 'split_support_on_one_sister_branch'
        if case == 'no_pooling':
            assert record['fallback']['anchor_species'] == ['third']
            assert record['fallback']['primary_pairs']['primary_pair_species'] == ['far', 'near']
        causes = {'insufficient_paired': 'insufficient_paired_coverage', 'no_score': 'missing_anchor_scores',
                  'lifted': 'lifted_source_assignment', 'rival_source': 'rival_source_assignment',
                  'rival_query': 'rival_target_assignment', 'duplicate': 'ambiguous_flanks'}
        if case in causes:
            assert record['fallback']['primary_pairs']['excluded_donors']['far'] == causes[case]


@pytest.mark.parametrize('case', [
    'both', 'several_remote', 'local', 'extra_local', 'singleton', 'duplicate', 'repeated', 'unknown', 'mixed', 'negative',
    'two_markers', 'rival_source', 'rival_query', 'unplaced_extra', 'overlap', 'lifted',
])
def test_primary_pair_accepts_only_remote_outer_marker_assignments(scored_native_pair, case):
    f = scored_native_pair
    n = refinement.refinement_native_splits
    f.target.update(p=('p', 'remote', '+', 0, 10), q=('q', 'remote', '-', 100, 120))
    f.target.update(p2=('p2', 'remote', '+', 0, 10), q2=('q2', 'remote', '-', 100, 120))
    f.near.update(i=('i', 'c', '-', 400, 500), z=('z', 'c', '+', 0, 7))
    links = [('target_gene', 'x', 273), ('target_gene', 'y', 597)]
    remote = [('p', 'z', 500), ('q', 'hi', 400)]
    near = [[f.direct[0], *links, f.direct[-1]], remote]
    # The second bounding marker belongs to a disjoint empty interval,
    # not the inverted block containing the pair.
    far = [[('l', 'high', 300), *links, ('r', 'low', 400)], f.elsewhere, [('p2', 'lo2', 300), ('q2', 'z', 400)]]
    f.search.positions['far'].update(lo2=('lo2', 'd', '+', 700000, 700100),
                                     hi2=('hi2', 'd', '+', 710000, 710100), z=('z', 'd', '-', 720000, 720100))
    if case == 'several_remote':
        f.target.update(p3=('p3', 'another', '+', 0, 10), q3=('q3', 'another', '-', 100, 120))
        f.near['z3'] = ('z3', 'c', '+', 11000, 11100)
        near.append([('p3', 'hi', 300), ('q3', 'z3', 400)])
    elif case == 'local':
        for t in 'pq':
            f.target[t] = (t, 'chr', *f.target[t][2:])
    elif case == 'extra_local':
        near.append([('u', 'lo2', 300), ('v', 'hi', 300)])
        f.near['lo2'] = ('lo2', 'c', '+', 20000, 20100)
    elif case == 'singleton':
        remote.pop(0)
    elif case == 'duplicate':
        remote.append(remote[0])
    elif case == 'repeated':
        near.append([remote[-1]])
    elif case == 'unknown':
        del f.near['z']
    elif case == 'mixed':
        f.target['p'] = ('p', 'third', '+', 0, 10)
    elif case == 'negative':
        f.target['p'] = ('p', 'remote', '+', -1, 10)
    elif case == 'two_markers':
        remote[0] = ('p', 'lo', 500)
    elif case in ('rival_source', 'rival_query', 'unplaced_extra'):
        t, d = {'rival_source': ('target_gene', 'z'), 'rival_query': ('p', 'x'), 'unplaced_extra': ('bad', 'hi')}[case]
        near.append([(t, d, 500)])
    elif case == 'overlap':
        f.search.positions['far']['lo2'] = ('lo2', 'd', '+', 100850, 100950)
    elif case == 'lifted':
        near[0][1] = ('target_gene', 'x', '273L')
    f.blocks['near'] = n.scored_anchor_blocks(*_anchor_data(*near, swap=True), swap=True)
    f.blocks['far'] = n.scored_anchor_blocks(*_anchor_data(*far))
    record = f.evaluate()
    if case not in ('both', 'several_remote'):
        assert record['reason'] == 'insufficient_collinear_donor_species'
        excluded = record['fallback']['primary_pairs']['excluded_donors']
        assert excluded == {'far' if case == 'overlap' else 'near': {
            'rival_query': 'rival_target_assignment', 'rival_source': 'rival_source_assignment',
            'lifted': 'lifted_source_assignment', 'overlap': 'competing_flanking_interval'
        }.get(case, 'ambiguous_flanks')}
        return
    assert record['basis'] == 'oriongeno_and_primary_donor_pairs'
    assert record['fallback']['inside_species'] == ['near']
    for vote, t, d, other in zip(record['support'], ('u', 'r'), ('lo2', 'hi'), ('p2', 'q'), strict=True):
        reuse = vote['internal_anchors']['external_marker_reuse']
        assert reuse['reason'] == 'other_target_chromosomes' and [t, d] in reuse['outer_anchors']
        assert (reuse['target'], reuse['query']) == (t, d)
        expected = [{'target': other, 'seqid': 'remote'}]
        if case == 'several_remote' and d == 'hi':
            expected.insert(0, {'target': 'p3', 'seqid': 'another'})
        assert reuse['other_targets'] == expected
    assert f.evaluate() == record and len(f.calls) == 2


@pytest.mark.parametrize('case', [
    'both', 'reverse_blocks', 'local_reuse_only', 'wrong_direct', 'wrong_inverted', 'unknown_strand',
    'unchecked_bound', 'third_partner', 'overlapping_bounds', 'other_local', 'same_block', 'remote_fragment',
    'malformed', 'duplicate_edge', 'source_alias', 'query_alias', 'internal_singleton', 'internal_partner',
    'shared_right', 'outer_right', 'outer_reordered', 'outer_crossed', 'outer_target_overlap', 'outer_donor_overlap',
    'outer_two_partners', 'outer_rival', 'outer_alias', 'outer_unchecked', 'outer_collision',
    'outer_crossed_only', 'outer_other_overlap',
])
def test_primary_pair_checks_the_reused_edge_and_the_containing_block(scored_native_pair, case):
    f = scored_native_pair
    n = refinement.refinement_native_splits
    f.near['i'] = ('i', 'c', '-', 400, 500)
    far = f.search.positions['far']
    far.update(high=('hi', 'd', '-', 101000, 101100), lo2=('lo2', 'd', '+', 700000, 700100),
               hi2=('hi2', 'd', '+', 710000, 710100))
    links = [('target_gene', 'x', 273), ('target_gene', 'y', 597)]
    direct = [f.direct[0], *links, f.direct[-1]]
    inverted = [('l', 'high', 300), *links, ('r', 'low', 400)]
    empty = [('l', 'lo2', 300), ('v', 'hi2', 400)]

    def remote(pos, marker, size):
        chrom, start = pos[marker][1], pos[marker][3]
        rows = []
        for i in range(size):
            t, d = f't{i}', f'd{i}'
            f.target[t] = (t, 'remote', '+', i*100, i*100+50)
            pos[d] = (d, chrom, '+', start+i*200, start+i*200+50)
            rows.append((t, d if i else marker, 500))
        pos.update(p=('p', 'another', '+', 0, 50), q=('q', 'another', '+', 100, 150))
        return [rows, [('t0', 'p', 200), ('t1', 'q', 400)]]

    near_blocks = [direct, *remote(f.near, 'hi', 5)]
    far_blocks = [inverted, empty, *remote(far, 'lo2', 16)]
    if case == 'reverse_blocks':
        near_blocks.reverse()
        far_blocks.reverse()
    elif case == 'local_reuse_only':
        far_blocks.pop()
    elif case == 'wrong_direct':
        f.near['lo'] = ('lo', 'c', '-', 0, 8)
    elif case in ('wrong_inverted', 'unknown_strand'):
        far['high'] = ('hi', 'd', '+' if case == 'wrong_inverted' else '.', 101000, 101100)
    elif case == 'unchecked_bound':
        inverted[0] = ('u', 'high', 300)
        far.update(outer=('outer', 'd', '-', 101200, 101300))
        inverted.insert(0, ('l', 'outer', 200))
        f.target['u'] = ('u', 'chr', '+', 130, 150)
    elif case == 'third_partner':
        far_blocks.append([('l', 'p', 300), ('u', 'q', 300)])
    elif case == 'overlapping_bounds':
        far['lo2'] = ('lo2', 'd', '+', 101099, 101200)
    elif case == 'other_local':
        far_blocks.append([('u', 'lo2', 200), ('l', 'd2', 300)])
    elif case == 'same_block':
        far_blocks[2].append(('t0', 'd0', 100))
    elif case == 'remote_fragment':
        far_blocks[2] = far_blocks[2][:1]
    elif case == 'malformed':
        far['d9'] = ('d9', 'd', '+', 100, 100)
    elif case == 'duplicate_edge':
        far_blocks.append([('t0', 'lo2', 400), ('t1', 'd0', 300)])
    elif case == 'source_alias':
        f.target['t3'] = ('target_gene', *f.target['t3'][1:])
    elif case == 'query_alias':
        far['d3'] = ('x', *far['d3'][1:])
    elif case == 'internal_singleton':
        f.target['inner'] = ('inner', 'chr', '+', 1050, 1150)
        far_blocks.append([('inner', 'p', 100)])
    elif case == 'internal_partner':
        far['inner'] = ('inner', 'd', '+', 1200, 1250)
        inverted.append(('v', 'inner', 100))
    elif case == 'shared_right':
        empty[-1] = ('r', 'hi2', 400)
    elif case.startswith('outer_'):
        # v bounds the distant empty interval. Beyond r in the containing
        # block, its partner must be below low because the block is inverted.
        far['tail'] = ('tail', 'd', '-', 0, 8)
        inverted.append(('v', 'tail', 200))
        if case == 'outer_reordered':
            inverted.reverse()
            far_blocks.reverse()
        elif case in ('outer_crossed', 'outer_crossed_only'):
            far['tail'] = ('tail', 'd', '-', 101200, 101300)
            if case == 'outer_crossed_only':
                # Only v recurs. There is no second assignment for u or
                # the remote target of lo2 to trigger the stricter proof.
                empty[0] = ('u', 'lo2', 300)
                far_blocks.pop()
        elif case == 'outer_other_overlap':
            empty[0] = ('u', 'lo2', 300)
            far['lo2'] = ('lo2', 'd', '+', 101099, 101200)
        elif case == 'outer_target_overlap':
            f.target['v'] = ('v', 'chr', '+', 2199, 2400)
        elif case == 'outer_donor_overlap':
            far['tail'] = ('tail', 'd', '-', 0, 11)
        elif case == 'outer_two_partners':
            far['copy'] = ('copy', 'd', '-', 8, 10)
            inverted.append(('v', 'copy', 100))
        elif case == 'outer_rival':
            far_blocks[2].append(('t1', 'tail', 200))
        elif case == 'outer_alias':
            far['tail'] = ('hi2', *far['tail'][1:])
        elif case == 'outer_unchecked':
            f.target['next'] = ('next', 'chr', '+', 2500, 2600)
            far_blocks.append([('v', 'p', 200), ('next', 'q', 200)])
        elif case == 'outer_collision':
            f.target['next'] = ('next', 'chr', '+', 2500, 2600)
            far['copy'] = ('copy', 'd', '-', 7, 9)
            inverted.append(('next', 'copy', 100))
    f.blocks['near'] = n.scored_anchor_blocks(*_anchor_data(*near_blocks, swap=True), swap=True)
    f.blocks['far'] = n.scored_anchor_blocks(*_anchor_data(*far_blocks))
    record = f.evaluate()
    if case not in ('both', 'reverse_blocks', 'local_reuse_only', 'shared_right', 'outer_right', 'outer_reordered'):
        assert record['reason'] == 'insufficient_collinear_donor_species'
        rejected = 'near' if case == 'wrong_direct' else 'far'
        assert rejected in record['fallback']['primary_pairs']['excluded_donors']
        if case.startswith('outer_'):
            assert record['fallback']['primary_pairs']['excluded_donors'] == {'far': 'ambiguous_flanks'}
        return
    assert record['basis'] == 'oriongeno_and_primary_donor_pairs'
    assert record['fallback']['inside_species'] == ['near']
    for vote, edge, reverse in zip(record['support'], (('l', 'lo2'), ('r', 'hi')), (True, False), strict=True):
        proof = vote['internal_anchors']
        assert proof['inverted'] == reverse
        assert [link['query'] for link in proof['primary_links']] == ['x', 'y']
        reuse = proof['external_marker_reuse']
        assert (reuse['target'], reuse['query']) == edge
        assert reuse['other_targets'] == [{'target': 't0', 'seqid': 'remote'}]
        if reverse:
            assert vote['relative_locus'] == 'ambiguous'
            assert proof['outer_anchors'] == [['l', 'high'], ['r', 'low']]
            assert reuse['outer_anchors'] == [['l', 'lo2'], ['r' if case == 'shared_right' else 'v', 'hi2']]
            assert reuse['containing_link'] == ['l', 'high']
            assert reuse['donor_interval'] == ['d', 700100, 710000, '+']
            assert proof['donor_interval'] == ['d', 110, 101000, '-']
    assert f.evaluate() == record and len(f.calls) == 2


@pytest.mark.parametrize('case', [
    'direct', 'inverted', 'one_link', 'different_blocks', 'similar_id', 'two_ids', 'rival', 'partial',
    'same_chromosome', 'opposite_orientation', 'unplaced', 'other_target', 'other_source', 'duplicate',
    'unanchored', 'long_pair', 'tie', 'extra_copy',
])
def test_short_pair_requires_direct_links_and_uninformative_disagreement(flanked_native_pair, case):
    f = flanked_native_pair
    f.candidate['owner'] = 'gene'
    f.target['target_gene'] = ('target_gene', 'chr', '+', 1000, 2000)
    pos = f.search.positions['near']
    pos.update(lo=('lo', 'c', '+', 0, 8), hi=('hi', 'c', '+', 10700, 10800),
               lo2=('lo2', 'other', '+', 0, 8), hi2=('hi2', 'other', '+', 11000, 11100))
    direct = [('l', 'lo'), ('target_gene', 'x'), ('target_gene', 'y'), ('r', 'hi')]
    elsewhere = [('l', 'lo2'), ('r', 'hi2')]
    f.blocks['near'] = [direct, elsewhere]
    if case == 'inverted':
        direct[0], direct[-1] = ('l', 'hi'), ('r', 'lo')
        pos.update(y=('y', 'c', '-', 10, 310), x=('x', 'c', '-', 10310, 10610))
    elif case in ('one_link', 'different_blocks'):
        link = direct.pop(2)
        if case == 'different_blocks':
            f.blocks['near'].append([direct[0], link, direct[-1]])
    elif case == 'similar_id':
        f.candidate['owner'] = 'gen'
    elif case == 'two_ids':
        f.target['gene'] = f.target['target_gene']
    elif case == 'rival':
        elsewhere.append(('target_gene', 'lo2'))
    elif case in ('same_chromosome', 'partial', 'opposite_orientation'):
        low = {'same_chromosome': 10800, 'partial': 500, 'opposite_orientation': 8}[case]
        pos.update(lo2=('lo2', 'c', '+', 0, low), hi2=('hi2', 'c', '+', 11000, 11100))
        if case == 'opposite_orientation':
            elsewhere[:] = [('l', 'hi2'), ('r', 'lo2')]
    elif case == 'unplaced':
        elsewhere.append(('target_gene', 'unknown'))
    elif case == 'other_target':
        f.blocks['near'].append([('other', 'x')])
    elif case == 'other_source':
        f.target['other'] = ('other', 'chr', '+', 1050, 1500)
        elsewhere.append(('other', 'lo2'))
    elif case == 'duplicate':
        direct.append(('target_gene', 'hi'))
    elif case == 'unanchored':
        direct[1:3] = []
    elif case == 'long_pair':
        pos['y'] = ('y', 'c', '+', 10311, 10611)
    elif case == 'tie':
        f.hits.append(f.alignment(f.candidate['proteins'][0], 'near', 'copy', 95))
    elif case == 'extra_copy':
        pos['copy'] = ('copy', 'c', '+', 400, 500)
    record = f.evaluate()
    if case in ('direct', 'inverted'):
        assert record['reason'] == 'supported_split'
        far, near = record['support']
        assert far['relative_locus'] == 'inside' and far['pair_role'] == 'complement'
        assert near['relative_locus'] == 'ambiguous' and near['pair_role'] == 'anchor'
        assert near['internal_anchors']['target_ids'] == ['target_gene']
        assert near['internal_anchors']['donor_interval'] == ['c', 8, 10700, pos['x'][2]]
        assert f.evaluate() == record and len(f.calls) == 2
    else:
        assert record['reason'] == 'insufficient_collinear_donor_species'
        assert 'near' in record['fallback']['excluded_donors']


@pytest.mark.parametrize('case', ['intervening_gene', 'consecutive', 'higher_minimum', 'score_boundary'])
def test_native_split_conserved_interval_complements_short_pair(flanked_native_pair, case):
    f = flanked_native_pair
    if case == 'consecutive':
        del f.search.positions['far']['insertion']
    elif case == 'higher_minimum':
        f.params['min_support'] = 3
        f.search.positions['third'] = f.search.positions['far']
        f.blocks['third'] = f.blocks['far']
        f.hits.extend([f.alignment(p, 'third', q) for p, q in zip(f.candidate['proteins'], 'xy', strict=True)])
    elif case == 'score_boundary':
        p, h, _, start, length = f.hits[2]
        h.update(identity=.50, coverage=.90)
        f.hits[2] = p, h, '80' + 'A-' * 20, start, length
        f.hits.insert(0, f.alignment(p, 'far', 'other', 94.9))
    record = f.evaluate()
    assert record['reason'] == 'supported_split'
    assert record['basis'] == 'oriongeno_and_flanked_donor_pairs'
    assert record['fallback']['original_reason'] == 'insufficient_collinear_donor_species'
    assert record['fallback']['anchor_species'] == ['near']
    assert record['fallback']['complementary_species'] == (['far', 'third'] if case == 'higher_minimum' else ['far'])
    assert len(record['support']) == f.params['min_support']
    assert len(record['split_support_groups']) == 2
    far, near = record['support'][:2]
    assert far['gap_bases'] == 100_000 and far['relative_locus'] == 'inside'
    assert far['consecutive'] == (case == 'consecutive')
    assert near['gap_bases'] == 10_000 and near['consecutive'] and near['relative_locus'] is None
    assert {r['species'] for r in record['support']} == {d for _, d in f.calls}
    assert f.evaluate() == record
    assert len(f.calls) == len(record['support'])


@pytest.mark.parametrize(('case', 'cause'), [
    ('no_flanks', 'missing_conserved_flanks'), ('one_flank', 'missing_conserved_flanks'),
    ('wrong_orientation', 'ambiguous_flanks'), ('ambiguous', 'ambiguous_flanks'),
    ('outside', 'off_locus_pair'), ('partial', 'ambiguous_flanks'),
    ('distant', 'noncollinear_or_distant_pair'), ('dispersed', 'noncollinear_or_distant_pair'),
    ('order', 'noncollinear_or_distant_pair'), ('strand', 'noncollinear_or_distant_pair'),
    ('same_gene', 'noncollinear_or_distant_pair'), ('missing', 'missing_paired_protein_hit'),
    ('tie', 'ambiguous_protein_hit'), ('near_tie', 'ambiguous_protein_hit'),
    ('higher_weak', 'ambiguous_protein_hit'), ('weak', 'insufficient_full_length_homology'),
    ('coverage', 'insufficient_full_length_homology'), ('paired', 'insufficient_full_length_homology'),
    ('configured', 'insufficient_full_length_homology'),
])
def test_native_extended_pair_must_be_unambiguous_and_flanked(flanked_native_pair, case, cause):
    f = flanked_native_pair
    positions = f.search.positions['far']
    if case == 'no_flanks':
        f.blocks.clear()
    elif case == 'one_flank':
        del positions['high']
    elif case == 'wrong_orientation':
        f.blocks['far'] = [[('l', 'low'), ('r', 'high')]]
    elif case in ('outside', 'ambiguous'):
        positions.update(low2=('lo2', 'other', '+', 10, 110), high2=('hi2', 'other', '+', 1500, 1600))
        f.blocks['far'] = (f.blocks['far'] if case == 'ambiguous' else []) + [[('l', 'high2'), ('r', 'low2')]]
    elif case == 'partial':
        positions['low'] = ('lo', 'd', '+', 600, 700)
    elif case == 'distant':
        positions['x'] = ('x', 'd', '-', 100501, 100801)
    elif case == 'dispersed':
        positions['x'] = ('x', 'other', '-', 100500, 100800)
    elif case == 'order':
        positions['x'], positions['y'] = positions['y'], positions['x']
    elif case == 'strand':
        positions['x'] = ('x', 'd', '+', 100500, 100800)
    elif case == 'same_gene':
        positions['x'] = ('y', 'd', '-', 100500, 100800)
    elif case == 'missing':
        f.hits.pop()
    elif case in ('tie', 'near_tie', 'higher_weak'):
        score = {'tie': 100, 'near_tie': 95, 'higher_weak': 110}[case]
        f.hits.append(f.alignment(f.candidate['proteins'][0], 'far', 'other', score,
                                  coverage=.40 if case == 'higher_weak' else 1.))
    elif case == 'weak':
        f.params['minimum_identity'] = .40
        f.hits[2][1]['identity'] = .499
    elif case == 'coverage':
        f.hits[3][1]['coverage'] = .899
    elif case == 'paired':
        p, h, _, start, length = f.hits[3]
        f.hits[3] = p, h, '79' + 'A-' * 21, start, length
    elif case == 'configured':
        f.params['minimum_coverage'] = .98
        f.hits[2][1]['coverage'] = .97
    record = f.evaluate()
    assert record['reason'] == 'insufficient_collinear_donor_species'
    assert record['fallback']['excluded_donors']['far'] == cause
    assert record['minimum_species'] == 2 and sum(record['support_exclusions'].values()) == 1
    assert [r['species'] for r in record['support']] == ['near']


@pytest.mark.parametrize(('case', 'cause'), [
    ('no_anchor', 'missing_short_consecutive_pair'), ('anchor_near_tie', 'missing_short_consecutive_pair'),
    ('same_branch', 'split_support_on_one_sister_branch'), ('no_tree', 'species_tree_unavailable'),
    ('minimum', 'insufficient_collinear_donor_species'), ('fusion', 'competing_fusion'),
    ('self', 'missing_short_consecutive_pair'),
])
def test_native_fallback_requires_independent_unopposed_anchor(flanked_native_pair, case, cause):
    f = flanked_native_pair
    if case == 'no_anchor':
        f.search.positions['near']['i'] = ('i', 'c', '-', 320, 600)
    elif case == 'anchor_near_tie':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'near', 'copy', 95))
    elif case == 'same_branch':
        f.panel['sister_clades']['target'] = [[['near', 'far']], [['third']]]
    elif case == 'no_tree':
        del f.panel['sister_clades']
    elif case == 'minimum':
        f.params['min_support'] = 3
        f.hits.extend(f.hits[:2])
    elif case == 'fusion':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'third', 'fused'))
    elif case == 'self':
        for row in f.hits[:2]:
            row[1]['donor'] = 'target'
    record = f.evaluate()
    assert record['reason'] == 'insufficient_collinear_donor_species'
    assert record['fallback']['reason'] == cause
    assert {r['species'] for r in record['support']} <= {'near'}


def test_native_fallback_does_not_change_accession_or_existing_votes(flanked_native_pair):
    f = flanked_native_pair
    accession = f.evaluate(accession_keys={'pair'})
    assert 'fallback' not in accession and accession['reason'] == 'insufficient_collinear_donor_species'
    assert [r['species'] for r in accession['support']] == ['near']
    # The existing short route accepts this nonconsecutive, moderately paired hit.
    f.search.positions['far']['x'] = ('x', 'd', '-', 1000, 1300)
    f.hits[2][1].update(identity=.46, coverage=.66)
    old = f.evaluate()
    assert old['reason'] == 'supported_split' and 'fallback' not in old
    assert {s['species'] for s in old['support']} == {'near', 'far'}
    assert not f.calls


def test_existing_three_species_extended_route_precedes_fallback(flanked_native_pair):
    f = flanked_native_pair
    del f.search.positions['far']['insertion']
    f.search.positions['third'] = f.search.positions['far']
    f.blocks['third'] = f.blocks['far']
    f.hits.extend(f.alignment(p, 'third', q) for p, q in zip(f.candidate['proteins'], 'xy', strict=True))
    record = f.evaluate()
    assert record['reason'] == 'supported_split' and 'fallback' not in record
    assert record['syntenic_adjacent_pairs'] == ['far', 'third']
    assert {row['species'] for row in record['support']} == {'near', 'far', 'third'}


def test_native_fallback_keeps_minimal_parameter_contract(flanked_native_pair):
    f = flanked_native_pair
    f.params.clear()
    f.params.update(min_support=2, max_interval=200_000)
    record = f.evaluate()
    assert record['reason'] == 'supported_split'
    assert record['paired_protein_donors'] == ['far', 'near']
    f.hits[3][1]['identity'] = .49
    assert f.evaluate()['fallback']['excluded_donors']['far'] == 'insufficient_full_length_homology'
    f.search.flanking_blocks = None
    del f.candidate['source_span']
    assert f.evaluate()['reason'] == 'insufficient_collinear_donor_species'


def test_donor_copy_also_matching_a_different_target_cannot_rescue_split(flanked_native_pair):
    f = flanked_native_pair
    first = dict(f.candidate, owner='first')
    other = dict(f.candidate, owner='second', proteins=('W' * 100, 'V' * 100))
    f.hits.append(f.alignment(other['proteins'][1], 'far', 'y'))
    decisions = f.search.fission_support('target', {1: first, 2: other}, f.params)
    assert decisions[1]['reason'] == 'insufficient_collinear_donor_species'
    assert decisions[1]['fallback']['excluded_donors']['far'] == 'rival_matching_locus'


@pytest.mark.parametrize('conflict', [
    'splice', 'both_paths', 'extended', 'anchor', 'complement', 'opposition', 'excluded_fusion',
    'accession', 'unassessed', 'second_variant', 'native_rival', 'transcript',
])
def test_unsupported_partition_exception_cannot_hide_competition(conflict):
    first = dict(seqid='chr', strand='+', start=10, end=400, cds=[[10, 400, 0]])
    second = dict(seqid='chr', strand='+', start=500, end=890, cds=[[500, 890, 0]])
    native = dict(owner='g', bridge=[390, 500], paths=(first, second))
    variant = dict(second, cds=[[500, 600, 0], [630, 890, 2]])
    projected = dict(native, paths=(first, variant), projection_paths=[{'cds_sha256': x} for x in ('a', 'b')])
    failed = dict(reason='insufficient_collinear_donor_species', support=[], fusion_annotation_support=[])
    proposals = {1: native, 2: projected}
    decisions = {1: dict(reason='supported_split', fallback={}), 2: failed}
    edits = []
    if conflict == 'splice':
        projected['bridge'] = [391, 500]
    elif conflict == 'both_paths':
        projected['paths'] = (dict(first, cds=[[10, 160, 0], [190, 400, 0]]), variant)
    elif conflict == 'extended':
        failed['support_exclusions'] = {'unconfirmed_extended_pair': 1}
    elif conflict in ('anchor', 'complement'):
        failed['fallback'] = {'anchor_species' if conflict == 'anchor' else 'complementary_species': ['d']}
    elif conflict == 'opposition':
        failed['fusion_annotation_support'] = [{'donor': 'd'}]
    elif conflict == 'excluded_fusion':
        failed['off_locus_fusion_donors'] = ['d']
    elif conflict == 'accession':
        failed['accession_rna_support'] = ['d']
    elif conflict == 'unassessed':
        del decisions[2]
    elif conflict == 'second_variant':
        proposals[3], decisions[3] = projected.copy(), failed.copy()
    elif conflict == 'native_rival':
        del projected['projection_paths']
    elif conflict == 'transcript':
        edits.append(dict(checked=first, models=[{'source_gene_id': 'g'}]))
    refinement._hold_competing_fallbacks(proposals, decisions, edits)
    assert decisions[1]['reason'] == ('competing_model_edit' if edits else 'competing_splits')
    assert failed['reason'] == 'insufficient_collinear_donor_species'


def test_fallback_does_not_retire_transcript_repair():
    path = dict(seqid='c', strand='+', start=0, end=90, cds=[[0, 90, 0]])
    second = dict(path, start=100, end=190, cds=[[100, 190, 0]])
    proposals = {1: dict(owner='x', paths=(path, second))}
    edits = [dict(checked=path, models=[dict(source_gene_id='x')])]
    decisions = {1: {'reason': 'supported_split', 'fallback': {}}}
    refinement._hold_competing_fallbacks(proposals, decisions, edits)
    assert decisions[1]['reason'] == 'competing_model_edit'


@pytest.mark.parametrize('both_new', [True, False])
def test_overlapping_fallback_never_blocks_existing_split(both_new):
    def path(start):
        return dict(seqid='c', strand='+', start=start, end=start+90, cds=[[start, start+90, 0]])
    proposals = {1: dict(owner='x', paths=(path(0), path(100))), 2: dict(owner='y', paths=(path(180), path(300)))}
    decisions = {1: {'reason': 'supported_split', 'fallback': {}}, 2: {'reason': 'supported_split'}}
    if both_new:
        decisions[2]['fallback'] = {}
    refinement._hold_competing_fallbacks(proposals, decisions)
    assert decisions[1]['reason'] == 'overlapping_splits'
    assert decisions[2]['reason'] == ('overlapping_splits' if both_new else 'supported_split')


def test_complete_orf_behind_partial_label_and_in_frame_splice():
    splits = refinement.refinement_native_splits
    quality = dict(valid_orf=False, usable=True, has_start=True, has_stop=True, annotated_partial=True)
    assert splits.complete_source_orf({'quality': quality})
    for key, value in [('usable', False), ('translation_offset', 1), ('incomplete_codon', True)]:
        assert not splits.complete_source_orf({'quality': {**quality, key: value}})
    for strand, blocks in [('+', [[0, 2, 0], [10, 20, 1]]), ('-', [[10, 12, 0], [0, 10, 1]])]:
        path = {'strand': strand, 'cds': blocks}
        assert splits._in_frame_codons({'blocks': blocks}, path, 3) == {0, 1, 2}
        assert splits._in_frame_codons({'blocks': blocks[:1]}, path, 3) == set()
    assert splits.bridges_paired({'left': {0, 1, 2}, 'right': {6, 7, 8}}, set(range(9)))
    assert not splits.bridges_paired({'left': {0, 1, 2}, 'right': {6, 7, 8}}, {0, 1, 2, 6, 7, 8})


@pytest.mark.parametrize('case', ['alone', 'owner', 'coding', 'transcript', 'split', 'opposite'])
def test_native_join_cannot_escape_an_edit_on_the_projected_insertion(case):
    proposal = dict(candidate_id='projected', seqid='c', strand='+', cds=[[0, 102, 0], [180, 270, 0]],
                    owner_overlap=[{'gene_id': 'a'}, {'gene_id': 'b'}])
    review = dict(proposal, candidate_id='native', cds=[[0, 90, 0], [180, 270, 0]],
                  fallback={'donor_shift': {'proposal': proposal}, 'reason': 'supported_merge'})
    candidates = {1: {'review': proposal}, 2: {'review': review, 'verification_only': True}}
    bridge = review, refinement.repair_coordinates(review)
    other = dict(candidate_id='edit', seqid='c', strand='-' if case == 'opposite' else '+',
                 cds=[[300, 330, 0]] if case == 'owner' else [[90, 102, 0]],
                 owner_overlap=[{'gene_id': 'a' if case == 'owner' else 'z'}])
    path = refinement.repair_coordinates(other)
    transcripts = [dict(checked=path, models=[dict(source_gene_id='z')])] if case == 'transcript' else []
    splits = [dict(owner='z', paths=[path], source_span=path)] if case == 'split' else []
    edits = [other] if case in ('owner', 'coding', 'opposite') else []
    accepted = list(refinement._uncontested_bridges(
        [bridge], candidates, edits, splits, {'z': {'blocks': path['cds']}}, transcripts))
    if case in ('alone', 'opposite'):
        assert accepted == [bridge]
    else:
        assert not accepted and review['fallback']['reason'] == 'competing_model_edit'


@pytest.mark.parametrize('case', ['alone', 'old_only', 'new_only', 'owner', 'opposite', 'transcript', 'split', 'id'])
def test_junction_slide_conflict_discards_only_the_verifier(case):
    def model(identifier, blocks, owners):
        review = dict(candidate_id=identifier, seqid='c', strand='+', cds=blocks,
                      owner_overlap=[{'gene_id': g} for g in owners])
        return dict(review=review, checked=refinement.repair_coordinates(review), windows=dict.fromkeys(owners))

    projected = model('original', [[0, 90, 0], [180, 270, 0]], ['a', 'b'])
    alternative = model('alternative', [[0, 92, 0], [182, 270, 1]], ['a', 'b'])
    projected['slide_shape'] = 'alt'
    alternative['verification_only'] = True
    candidates = {'join': projected, 'alt': alternative}
    blocks = [[180, 182, 0]] if case == 'old_only' else [[90, 92, 0]]
    other = model('other', [[300, 330, 0]], ['a']) if case == 'owner' else model('other', blocks, ['z'])
    if case == 'opposite':
        other['review']['strand'] = '-'
    edits = [other['review']] if case in ('owner', 'old_only', 'new_only', 'opposite') else []
    path = other['checked']
    transcripts = [dict(checked=path, models=[dict(source_gene_id='z')])] if case == 'transcript' else []
    splits = [dict(owner='z', paths=[path], source_span=path)] if case == 'split' else []
    selected = {'alternative': {}} if case == 'id' else {}
    refinement._hold_contested_slides(candidates, edits, splits, {'z': {'blocks': blocks}}, transcripts, selected)
    assert candidates['join'] is projected
    assert ('alt' in candidates) == ('slide_shape' in projected) == (case in ('alone', 'opposite'))


def test_junction_slide_verifier_cannot_claim_an_unrelated_donor_copy():
    splits = refinement.refinement_native_splits
    other = dict(review={'owner_overlap': [{'gene_id': 'x'}, {'gene_id': 'y'}]})
    proposal = dict(review={'owner_overlap': [{'gene_id': 'a'}, {'gene_id': 'b'}]})
    verifier = dict(proposal, verification_only=True, junction_slide={})
    hits = {'other': {'d': {'query': 'q'}}, 'verifier': {'d': {'query': 'q'}}}
    candidates = dict(other=other, proposal=proposal, verifier=verifier)
    assert not splits._shared_merge_hits(candidates, hits, {})
    hits['proposal'] = hits['verifier']
    assert splits._shared_merge_hits(candidates, hits, {}) == {('d', 'q')}


@pytest.mark.parametrize('strand', ['+', '-'])
def test_source_shift_requires_one_explicit_in_frame_loss(strand):
    def block(start, end, phase=0):
        return [start, end, phase] if strand == '+' else [500-end, 500-start, phase]
    source = dict(source_gene_id='one', source_transcript_id='one.t', quality={},
                  blocks=[block(0, 90), block(150, 240), block(300, 390)])
    def check(first, second=240, phase=0, sources=(source,)):
        path = dict(strand=strand, cds=[block(0, first), block(150, second, phase), block(300, 390)])
        return refinement.refinement_native_splits.source_donor_shift(path, sources)
    assert check(90) is None
    assert check(102)['added_bases'] == 12
    for change in (check(87), check(94), check(102, phase=1)):
        assert change['reason'] == 'unsafe_source_donor_shift'
    assert check(102, 246)['reason'] == 'ambiguous_source_junction'
    assert check(102, sources=[source, dict(source, blocks=[block(0, 102), *source['blocks'][1:]])])[
        'reason'] == 'ambiguous_source_junction'


@pytest.mark.parametrize('strand', ['+', '-'])
def test_compound_shift_distinguishes_two_sites_from_two_assignments(strand):
    def block(a, b):
        return [a, b, 0] if strand == '+' else [900-b, 900-a, 0]
    a = dict(source_gene_id='a', source_transcript_id='a.t', quality={},
             blocks=[block(0, 90), block(150, 240), block(300, 390)])
    b = dict(a, source_gene_id='b', source_transcript_id='b.t', blocks=[block(600, 810)])
    path = dict(strand=strand, cds=[block(0, 102), block(150, 246), block(300, 381), *b['blocks']])
    shift = refinement.refinement_native_splits.source_donor_shift
    assert [c['junction_index'] for c in shift(path, [a, b])['compound']] == [0, 1]
    b['blocks'] = [block(150, 246), block(300, 390)]
    assert shift(path, [a, b]) == {'reason': 'ambiguous_source_junction'}


def test_collinear_split_copies_and_lost_source_residues_veto_join(tmp_path, monkeypatch):
    n = refinement.refinement_native_splits
    search = n.DonorSearch({'donors': {'target': ['d1', 'd2']}},
                           None, tmp_path/'diamond', 1)
    keep = set(range(40))
    candidates = {'join': {'source_fragments': [('a', 'A'*40, keep), ('b', 'B'*40, keep)]}}
    separate = False
    def alignments(*args, **kwargs):
        for frag, offset, alternative in [('A'*40, 0, 'x'), ('B'*40, 40, 'y')]:
            for donor in ('d1', 'd2'):
                yield frag, {'donor': donor, 'query': 'joined', 'identity': 1., 'query_coverage': 1.,
                             'coverage': .5, 'subject_start': offset, 'subject_end': offset+40}, '40', 0, 80
            if separate:
                yield frag, {'donor': 'd1', 'query': alternative, 'identity': 1., 'query_coverage': 1.,
                             'coverage': 1., 'bitscore': 100., 'subject_start': 0, 'subject_end': 40}, '40', 0, 40
    monkeypatch.setattr(search, 'alignments', alignments)
    monkeypatch.setattr(search, '_positions', lambda donor: {'x': ('x','chr','+',0,40), 'y': ('y','chr','+',50,90)})
    def supported():
        best = {'join': {donor: {'query': 'joined'} for donor in ('d1','d2')}}
        search._check_source_architecture('target', candidates, best, ())
        return set(best['join'])
    assert supported() == {'d1','d2'}
    keep.difference_update(range(8))
    assert not supported()
    keep.update(range(8))
    separate = True
    assert not supported()


def test_distant_syntenic_fusion_checks_minimal_support_and_rna():
    decide = refinement.refinement_native_splits.fission_decision
    tree = [[['a']], [['b']], [['c']], [['d']]]
    fused = {'d': {'within_syntenic_flanks': True}}
    assert decide(tree, {'a': {}, 'b': {}}, fused, 2)['reason'] == 'syntenic_fusion_with_minimal_split_support'
    assert decide(tree, {'a': {}, 'b': {}, 'c': {}}, fused, 2)['reason'] == 'supported_split'
    fused['d']['syntenic_rna_witnesses'] = 2
    assert decide(tree, {'a': {}, 'b': {}, 'c': {}}, fused, 2)['reason'] == 'syntenic_donor_fusion_supported_by_rna'


def test_internal_gap_requires_witness_for_each_new_splice(monkeypatch):
    original = {'seqid': 'chr', 'strand': '+', 'blocks': [[0,30,0], [100,130,0], [200,230,0]]}
    checked = {'seqid': 'chr', 'strand': '+', 'cds': [[0,30,0], [60,75,0], [100,130,0], [200,230,0]]}
    candidates = {'owner': [({'kind':'coding_path','candidate_id':'new','basis':'conserved_internal_gap_with_target_rna'}, checked)]}
    sites, whole = {}, {}
    def counts(*args, bridge_witnesses):
        for site in bridge_witnesses:
            bridge_witnesses[site].update(dict.fromkeys(range(sites.get(site[2:],0))))
        return whole
    monkeypatch.setattr(refinement,'native_rna_counts',counts)
    def held():
        return refinement.terminal_rna_conflicts(candidates, {'owner':(original,original)}, {}, 'target',None,None,None)
    assert held() == {'new'}
    sites.update({(130,200):2,(30,60):2,(75,100):1})
    assert held() == {'new'}
    sites[75,100] = 2
    assert not held()
    sites[30,100] = 2
    assert held() == {'new'}
    sites.clear()
    whole[refinement.rna_candidate_key({**checked, 'blocks': checked['cds']}, 'target')] = 2
    assert not held()
    whole[refinement.rna_candidate_key(original, 'target')] = 1
    assert held() == {'new'}


def test_anchored_accession_requires_unique_neighbors_and_no_competing_transcript(tmp_path):
    rna = refinement.refinement_accession_rna
    left, right, first, second, old = [letter * 70 for letter in 'ACDEK']
    pep, bed, mapping = (tmp_path / name for name in ('target.fa', 'target.bed', 'target.map'))
    pep.write_text(f'>left\n{left}\n>middle\n{old}\n>right\n{right}\n')
    bed.write_text('one\t0\t210\tleft\t0\t+\none\t300\t750\tmiddle\t0\t+\none\t900\t1110\tright\t0\t+\n')
    mapping.write_text('locus_id\tjcvi_id\tstatus\nsource\tmiddle\tselected\n')
    panel = {k: {'target': str(v)} for k, v in [('proteins', pep), ('positions', bed), ('id_maps', mapping)]}
    other, gtf = tmp_path/'other.fa', tmp_path/'other.gtf'
    entry = dict(protein=other, gtf=gtf, rna_sources=['reads'], evidence_accession='other', target_accession='ref')
    models = [('l', left, 1), ('a', first, 301), ('b', second, 601), ('r', right, 901)]
    def exon(g, t, start):
        return f'chr\treads\texon\t{start}\t{start+209}\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}";\n'
    other.write_text(''.join(f'>{g}\n{p}\n' for g,p,_ in models))
    initial = ''.join(exon(g,g,x) for g,_,x in models)
    gtf.write_text(initial)
    queries = {'split': {'owners':['source'], 'old':(old,), 'new':(first,second)}}
    def support():
        return rna.anchored_support([entry], queries, panel, 'target')
    assert support()['split'][0]['accession_flanks'] == ['l','r']
    gtf.write_text(initial + exon('both','spanning',301) + exon('both','spanning',601))
    assert support() == {}
    gtf.write_text(initial)
    pep.write_text(pep.read_text() + f'>another_left\n{left}\n')
    assert support() == {}


@pytest.mark.parametrize('rival,expected', [('outside',True), ('inside',False), (None,False)])
def test_competing_joins_require_every_alternative_to_project_off_locus(rival, expected):
    import types
    shapes, automatic, published = {}, [], []
    for i in (0,1):
        checked = {'seqid':'chr', 'strand':'+', 'cds':[[0,150+i*3,0]], 'start':0, 'end':150+i*3}
        hits = [{'donor':d, 'query':str(i), 'coverage':1., 'identity':1.} for d in ('a','b','c')]
        row = {**checked, 'candidate_id':str(i), 'owner_overlap':[{'gene_id':g} for g in ('l','r')], 'support':hits}
        shapes[refinement.coding_shape(row)] = {'source_fragments':True}
        automatic.append((row,checked))
        published.append(row)
    search = types.SimpleNamespace(flanking_blocks=True,
                                   relative_locus=lambda t,d,span,qs: 'inside' if qs=={'0'} else rival)
    params = {'max_interval':100000,'minimum_coverage':.8,'minimum_identity':.5,'minimum_broad_coverage':.9}
    selected = refinement.distinguish_projected_joins(automatic,shapes,published,search,'target',params)
    assert bool(selected) == expected
    if expected:
        assert selected[frozenset(('l','r'))] == {refinement.coding_shape(published[0])}


@pytest.mark.parametrize('case', [
    'edge_limits', 'minus_target', 'other_target', 'rival', 'wrong_copy', 'unplaced', 'missing_middle',
    'two_blocks', 'different_proteins', 'swapped', 'unbounded_target', 'unbounded_donor', 'nearer_flank',
    'ambiguous_flank', 'duplicate_bed', 'duplicate_query', 'ambiguous_map', 'source_orientation', 'source_order',
])
def test_internal_anchors_link_every_original_to_one_gene_in_one_block(tmp_path, case):
    n = refinement.refinement_native_splits
    # The middle source uses an exact receipted locus-to-BED mapping.
    bed = ['c\t0\t100\tl\t0\t+', 'c\t500100\t500200\tt_a\t0\t+',
           'c\t500300\t500400\tt_tx\t0\t+', 'c\t500500\t500600\tt_c\t0\t+',
           'c\t1000600\t1000700\tr\t0\t+']
    mapping = ['locus_id\tjcvi_id\tstatus', 'b\tt_tx\tselected']
    if case == 'ambiguous_map':
        mapping.append('b\tt_other\tselected')
    if case == 'duplicate_bed':
        bed.insert(0, 'other\t100\t200\tt_a\t0\t+')
    target = n.read_positions(bed, mapping)
    donor_bed = ['d\t0\t100\tx\t0\t+', 'd\t200\t1000\tq\t0\t-', 'd\t1000100\t1000200\ty\t0\t+',
                 'd\t1100\t1300\tcopy\t0\t-']
    if case == 'duplicate_query':
        donor_bed.insert(0, 'elsewhere\t200\t1000\tq\t0\t-')
    donor = n.read_positions(donor_bed)
    span = dict(seqid='c', strand='+', start=500100, end=500600)
    block = [('l', 'y'), ('t_a', 'q'), ('t_tx', 'q'), ('t_c', 'q'), ('r', 'x')]
    blocks, owners = [block], ['a', 'b', 'c']
    if case == 'minus_target':
        span['strand'] = '-'
        for t in ('t_a', 't_tx', 't_c'):
            target[t] = (*target[t][:2], '-', *target[t][3:])
        donor['q'] = ('q', 'd', '+', 200, 1000)
        owners.reverse()
    elif case == 'other_target':
        blocks.append([('another', 'q')])
    elif case == 'rival':
        block.append(('t_tx', 'copy'))
    elif case == 'wrong_copy':
        owners[1] = 'tx.2'
    elif case == 'unplaced':
        del target['t_tx']
    elif case == 'missing_middle':
        block.pop(2)
    elif case == 'two_blocks':
        blocks.append([block[0], block.pop(2), block[-1]])
    elif case == 'different_proteins':
        block[2] = ('t_tx', 'copy')
    elif case == 'swapped':
        block[0], block[-1] = ('l', 'x'), ('r', 'y')
    elif case == 'unbounded_target':
        target['l'] = ('l', 'c', '+', 0, 99)
    elif case == 'unbounded_donor':
        donor['x'] = ('x', 'd', '+', 0, 99)
    elif case in ('nearer_flank', 'ambiguous_flank'):
        target['near'] = ('near', 'c', '+', 0, 100 if case == 'ambiguous_flank' else 200)
        donor['inner'] = ('inner', 'd', '+', 800, 900)
        block.append(('near', 'inner'))
    elif case == 'source_orientation':
        target['t_c'] = ('t_c', 'c', '-', 500500, 500600)
    elif case == 'source_order':
        owners.reverse()
    calls = []
    def load(s, d):
        calls.append((s, d))
        return iter(blocks), target
    search = n.DonorSearch({}, None, tmp_path, 1, flanking_blocks=load)
    search.positions['donor'] = donor
    evidence, reason = search._internal_anchors('t', 'donor', span, owners, ['q'])
    assert bool(evidence) == (case in ('edge_limits', 'minus_target'))
    assert bool(evidence) != bool(reason)
    if evidence:
        assert evidence['outer_anchors'] == [['l', 'y'], ['r', 'x']]
        assert evidence['donor_interval'][:3] == ['d', 100, 1000100]
        assert search.relative_locus('t', 'donor', span, ['q']) == 'inside'
    assert calls == [('t', 'donor')]


def test_outer_flanks_ignore_internal_anchor_and_preserve_inversion():
    n = refinement.refinement_native_splits
    target = {str(i):(str(i),'one','+',i*100,i*100+20) for i in range(3)}
    donor = {str(i):(str(i),'two','-',i*200,i*200+30) for i in range(3)}
    blocks = [[('0','2'),('1','1'),('2','0')]]
    index = n.outer_anchor_blocks(blocks, target, donor)
    query = dict(seqid='one',strand='+',start=95,end=135)
    assert n.outer_regions(index, query, 1000) == {('two',30,400,'-')}
    assert not n.outer_regions(index, query, 10)


def test_transcript_pairing_shared_cds_and_ambiguous_paths(monkeypatch):
    tx = refinement.transcript_repairs_module
    def model(tid, blocks):
        return dict(seqid='chr', strand='+', source_transcript_id=tid, blocks=blocks,
                    quality={'usable':True})
    a = model('a', [[0,60,0],[100,160,0],[200,260,0]])
    b = model('b', [[100,160,0],[200,260,0]])
    copy = {**a,'source_transcript_id':'copy'}
    path = dict(seqid='chr',strand='+',cds=[[0,69,0],[100,160,0],[200,260,0]])
    from unittest.mock import Mock
    compare = Mock(wraps=tx.coding_overlap)
    monkeypatch.setattr(tx, 'coding_overlap', compare)
    assert [m['source_transcript_id'] for m in tx.TranscriptPaths([b,a,copy]).match(path)] == ['a','copy']
    assert compare.call_count == 2
    assert tx.TranscriptPaths([a,{**copy,'quality':{'usable':True,'annotated_exception':True}}]).match(path) is None
    assert tx.TranscriptPaths([a]).match({**path,'cds':a['blocks']}) is None
    left = model('left', [[0,60,0],[100,160,0]])
    right = model('right', [[100,160,0],[200,260,0]])
    assert tx.TranscriptPaths([left,right]).match({**path,'cds':a['blocks']}) is None


def test_transcript_addition_and_representative_are_independent(monkeypatch):
    g = refinement
    old = dict(seqid='chr',strand='+',blocks=[[0,60,0]],cds='ATG'+'AAA'*18+'TAA',
               source_gene_id='g',source_transcript_id='t',candidate_id='old',protein='M'+'K'*18,origin='original',
               quality={'valid_orf':True,'usable':True})
    alt = {**old,'source_transcript_id':'s','candidate_id':'other'}
    gene = {'gene_id':'target_g','candidates':[old,alt]}
    def suggestion(i):
        seq='ATG'+'AAA'*(20+i)+'TAA'
        end=len(seq)
        ck=dict(seqid='chr',strand='+',start=0,end=end,cds=[[0,end,0]],sequence=seq)
        row=dict(seqid='chr',strand='+',candidate_id=str(i),cds=ck['cds'],kind='coding_path',
                 support=[dict(donor=d,syntenic_locus='g') for d in ('a','b')])
        return g.coding_shape(ck),dict(checked=ck,review=row,models=[old],protein='M'+'K'*(20+i))
    def run(chosen,ids,old_rna=False):
        proposed=dict(suggestion(i) for i in ids)
        evidence={('transcript',str(i)):[{'evidence_accession':'another'}] for i in ids}
        selected={'target_g':{'candidate_id':chosen,'status':'original'}}
        published, audit, repaired = {}, [], {}
        g.publish_transcript_repairs(proposed,evidence,'target',1,dict(min_support=2, min_cds_nt=0),None,{},None,
                                     {g.rna_candidate_key(old,'target'):int(old_rna)}, {'g':gene},
                                     selected,repaired,audit,published,g.rescue.OwnershipIndex([]))
        return [v['representative'] for v in audit],selected['target_g']['candidate_id'],set(published)
    assert run('old',[1]) == ([True],'1',{'1.t1'})
    assert run('other',[1]) == ([False],'other',{'1.t1'})
    assert run('old',[1],True) == ([False],'old',{'1.t1'})
    assert run('old',[1,2]) == ([False,False],'old',{'1.t1','2.t1'})


def test_previously_withheld_prediction_keeps_its_transcript_id():
    g = refinement
    source = dict(origin='original',candidate_id='old',source_transcript_id='mRNA',source_gene_id='g',
                  seqid='chr',strand='+',blocks=[[0,60,0]],cds='ATG'+'AAA'*18+'TAA',protein='M'+'K'*18,
                  quality={'valid_orf':True,'usable':True})
    seq = 'ATG'+'AAA'*28+'TAA'
    checked = dict(seqid='chr',strand='+',cds=[[0,len(seq),0]],start=0,end=len(seq),sequence=seq)
    predicted = {**source,'origin':'predicted','candidate_id':'p','source_transcript_id':'p.t1',
                 'cds':seq,'blocks':checked['cds'],'protein':'M'+'K'*28}
    gene = {'gene_id':'target_g','candidates':[source,predicted]}
    shape = g.coding_shape(checked)
    assert g.reusable_transcript_prediction(gene,shape,'p') == (False,None)
    assert g.reusable_transcript_prediction(gene,shape,'old') == (True,predicted)
    row = dict(checked,candidate_id='frozen',kind='coding_path',
               support=[dict(donor=d,syntenic_locus='g') for d in ('d1','d2')])
    item = dict(checked=checked,review=row,models=[source],protein=predicted['protein'],prediction=predicted)
    selected = {'target_g':dict(candidate_id='old',status='ambiguous_correspondence')}
    repaired, audit, added = {}, [], {}
    g.publish_transcript_repairs({shape:item},{('transcript','frozen'):[{'evidence_accession':'a'}]},
                                 'target',1,dict(min_support=2, min_cds_nt=0),None,{},None,{}, {'g':gene},
                                 selected,repaired,audit,added,g.rescue.OwnershipIndex([]))
    assert selected['target_g']['candidate_id'] == 'p'
    assert set(added) == {'p.t1'} and audit[0]['rescue_or_native_candidate_id'] == 'frozen'


def test_donor_scores_for_representative_switch_use_same_target_proteins():
    from types import SimpleNamespace
    search = SimpleNamespace(_proteins=lambda d: [('p', 'M'+'K'*110)])
    old = {'protein':'M'+'K'*60,'cds':'A'*186}
    new = {'protein':'M'+'K'*110,'cds':'A'*336}
    support = [dict(donor=d,query='p',syntenic_locus='g') for d in ('a','b')]
    params = dict(min_support=2, min_margin=.10)
    check = refinement.better_transcript_representatives
    assert check({'new':(new,old,support)},search,params) == {'new'}
    assert not check({'new':(new,old,support[:1])},search,params)
    assert not check({'new':(new,new,support)},search,params)


def test_rescue_projection_uses_individual_cds_at_multi_isoform_locus():
    r = refinement.rescue
    one = 'chr\ts\t'
    gff = [one+x+'\n' for x in (
        'gene\t1\t2100\t.\t+\t.\tID=g', 'mRNA\t1\t300\t.\t+\t.\tID=short;Parent=g',
        'mRNA\t1\t2100\t.\t+\t.\tID=long;Parent=g',
        'CDS\t1\t90\t.\t+\t0\tParent=short,long', 'CDS\t201\t290\t.\t+\t0\tParent=short',
        'CDS\t1001\t2000\t.\t+\t0\tParent=long')]
    ownership = r.OwnershipIndex(r.original_ownership(gff,r.attributes))
    path = dict(seqid='chr',strand='+',start=0,end=299,cds=[[0,90,0],[200,299,0]])
    geo,exact = r.model_repair_geometry(path,ownership)
    assert not exact and geo == [dict(gene_id='g',cds_bases=180,overlap_bases=180)]


def test_boundary_modes_cannot_reuse_each_others_effective_stage(tmp_path):
    inputs, edges, _ = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    implementation = refinement.implementation()
    assert 'refinement_protein_boundaries.py' in implementation
    assert 'refinement_reverse_search.py' in implementation
    for mode in ('default', 'anchored', 'boundary', 'default'):
        effective = refinement.finalize(root, value, protein_boundary_mode=mode)
        key = json.loads((effective / 'receipt.json').read_text())['key']
        assert key.get('protein_boundary_mode') == (None if mode == 'default' else mode)
        assert all(refinement.inspect_stages(root, value, protein_boundary_mode=mode).values())
        other = 'boundary' if mode == 'anchored' else 'anchored'
        assert not refinement.inspect_stages(root, value, protein_boundary_mode=other)['effective']
    with pytest.raises(ValueError, match='protein_boundary_mode'):
        refinement.finalize(root, value, protein_boundary_mode='enabled')


@pytest.mark.parametrize('mode', ['default', 'anchored', 'boundary', 'combined'])
def test_protein_boundaries_batch_real_diamond_and_retain_publication_guards(tmp_path, monkeypatch, mode):
    n = refinement.refinement_native_splits
    fixture = import_module('test_projected_refinement')
    coding = import_module('test_gene_model_refinement_runtime').coding
    donors = ['a', 'b'] if mode == 'combined' else ['a', 'b', 'c']
    panel = dict(donors={'target': donors}, executable={'path': 'diamond'}, proteins={},
                 sister_clades={'target': [[[d]] for d in donors]})
    original, native, fasta, blocks, target = [], {}, [], [], {}
    positions = {d: {} for d in donors}
    dna = ''
    owners = ['anchored', 'dispersed', 'held', 'short']
    if mode == 'combined':
        owners.append('relocated')
    for i, owner in enumerate(owners):
        # The terminal Asp does not align to the following Met in the fused source.
        tail = 'GATTAA' if owner in ('short', 'relocated') else 'GTTTAA'
        first = ('ATG' if owner == 'held' else '') + coding(104+i, 160)[:-3] + tail
        second = coding(204+i, 158)
        dna += 'C' * 1000
        a = [len(dna), len(dna)+len(first), 0]
        dna += first + 'AC' * 70 + 'AG' + second
        b = [len(dna)-len(second), len(dna), 0]
        original.append(fixture.source_model(owner, [[a[0], a[1]-6, 0], b], first[:-6]+second, '+'))
        x, y = owner + '_x', owner + '_y'
        native[owner] = []
        for q, block, seq in [(x, a, first), (y, b, second)]:
            native[owner].append(dict(seqid='c', strand='+', start=block[0], end=block[1], cds=[block],
                                      native_gene_id=q, native_transcript_id=q + '.1'))
            fasta.append('>' + q + '\n' + str(fixture.Seq(seq).translate())[:-1] + '\n')
        for d in donors:
            positions[d][x] = x, owner, '+', 500, 1000
            positions[d][y] = y, owner + '_other', '-', 200, 700
        if owner == 'relocated':
            positions['a'][y] = y, owner, '+', 1100, 1600
        if owner == 'anchored':
            target.update(l=('l', 'c', '+', a[0]-400, a[0]-200), r=('r', 'c', '+', b[1]+100, b[1]+200))
            positions['a'].update(lo=('lo', owner, '+', 0, 400), hi=('hi', owner, '+', 18000, 18400),
                                  extra=('extra', owner, '-', 2000, 2400))
            positions['a'][y] = y, owner, '+', 16000, 16500
            blocks.append([('l', 'lo', 100), ('r', 'hi', 100)])
        if owner == 'short':
            target.update(u=('u', 'c', '+', a[0]-400, a[0]-200), v=('v', 'c', '+', b[1]+100, b[1]+200))
            positions['a'].update(low=('low', owner, '+', 0, 400), high=('high', owner, '+', 12000, 12400))
            for d in donors:
                start = 11000 if d == 'a' else 120000
                positions[d][y] = y, owner, '+', start, start+500
            blocks.append([('u', 'low', 100), ('v', 'high', 100)])
    blocks = n.scored_anchor_blocks(*_anchor_data(*blocks))
    for donor in donors:
        path = tmp_path / (donor + '.fa')
        path.write_text(''.join(fasta))
        panel['proteins'][donor] = str(path)
    # A third locus has a competing split for the same owner. It must stay held.
    native['held'].append(dict(native['held'][0], native_gene_id='alt', native_transcript_id='alt.1',
                               start=native['held'][0]['start'] + 3, cds=[[native['held'][0]['start']+3,
                                                                         native['held'][0]['end'], 0]]))
    loci = [dict(gene_id=m['source_gene_id'], candidates=[m]) for m in original]
    monkeypatch.setattr(refinement, 'iter_loci', lambda *_: iter(loci))
    monkeypatch.setattr(n, 'iter_loci', lambda *_: iter(loci))
    calls, run = [], n.run

    def measure(command, directory, label, *args):
        calls.append(label)
        return run(command, directory, label, *args)

    monkeypatch.setattr(n, 'run', measure)
    options = dict(protein_boundary_mode=mode)
    if mode == 'combined':
        from types import SimpleNamespace

        from workflow.tests.test_protein_evidence import evidence

        def protein_search(proteins):
            return {p: evidence(p, p) if len(p) < 200 else evidence() for p in proteins}

        options = dict(protein_evidence=SimpleNamespace(search=protein_search))
    search = n.DonorSearch(panel, 'synthetic', tmp_path / 'search', 1, **options,
                           flanking_blocks=lambda s, d: (blocks, target) if d == 'a' else None)
    search.positions = positions
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in original}
    request = dict(sources={'target': dict(gff='unused', genetic_code=1)}, parameters=refinement.DEFAULTS)
    decisions = []
    genes, _, _, _, audit = refinement._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, genome=fixture.Genome(dna),
        ownership=fixture.ownership(original), fission_groups=native, fission_decisions=decisions)
    assert calls == ['makedb', 'blastp'] + ([] if mode == 'default' else ['reverse_makedb', 'reverse_blastp'])
    expected = {'default': set(), 'anchored': {'anchored'}, 'boundary': {'anchored', 'dispersed'},
                'combined': {'dispersed', 'short', 'relocated'}}[mode]
    assert {r['source_gene_id'] for r in audit} == expected
    assert len(genes) == 2 * len(expected)
    json.dumps(decisions)
    for row in decisions:
        owner = row['source_gene_id']
        if owner in expected:
            basis = 'oriongeno_and_anchored_protein_boundaries' if owner == 'anchored' else 'oriongeno_and_protein_boundaries'
            if mode == 'combined':
                basis = refinement.protein_policy.SPLIT_BASIS
                assert row['protein_evidence']['reason'] == 'concordant_split'
                assert len(row['support']) == 2
            previous = 'missing_short_consecutive_pair'
            if owner == 'relocated':
                basis = n.boundaries.FIXED_DONOR
                previous = 'missing_flanked_pair'
                assert row['fallback']['support_groups'] == [['a'], ['b']]
                assert [p['species'] for p in row['support']] == ['a', 'b']
                assert row['support'][1]['gap_bases'] is None
                assert row['target_rna_status'] == 'unavailable'
            if owner == 'short':
                basis = n.boundaries.SHORT_PAIR
                previous = 'missing_flanked_pair'
                assert row['fallback']['anchor_species'] == ['a']
                assert row['fallback']['support_groups'] == [['a'], ['b']]
                assert [p['pair_role'] for p in row['support']] == ['anchor', 'corroboration']
                assert row['support'][0]['outer_anchors'] == [['u', 'low'], ['v', 'high']]
                assert row['target_rna_status'] == 'unavailable'
            assert row['reason'] == 'split_applied' and row['basis'] == basis
            assert row['fallback']['original_fallback']['reason'] == previous
            assert row['fallback']['inside_species'] == (['a'] if owner in ('anchored', 'short') else [])
            for pair in row['support']:
                assert pair['first']['terminal_alignment']['end'] == 'C'
                assert pair['second']['terminal_alignment']['end'] == 'N'
                assert pair['first']['reverse_hit']['source_gene_id'] == pair['second']['reverse_hit']['source_gene_id'] == owner
            published, = [f for f in audit if f['source_gene_id'] == owner]
            assert all(selected[m['gene_id']]['reason'] == basis for m in published['models'])
        elif owner == 'held' and mode in ('boundary', 'combined'):
            assert row['reason'] == 'competing_splits'
        elif owner == 'short':
            assert row['fallback']['reason'] == 'missing_flanked_pair'
            assert 'protein_boundary' not in row['fallback']
        else:
            assert row['fallback']['reason'] == 'missing_short_consecutive_pair'
            assert ('protein_boundary' in row['fallback']) == (mode != 'default')


@pytest.mark.parametrize(('case', 'reason'), [
    ('tie', 'ambiguous_protein_hit'), ('near_tie', 'ambiguous_protein_hit'),
    ('coverage', 'insufficient_full_length_homology'), ('identity', 'insufficient_full_length_homology'),
    ('subject_offset', 'unverified_first_terminus'), ('no_bounds', 'unverified_second_terminus'),
    ('gap', 'unverified_second_terminus'), ('duplicate', 'ambiguous_protein_hit'),
    ('outside', 'off_locus_pair'), ('ambiguous', 'ambiguous_flanks'), ('repeated', 'ambiguous_flanks'),
    ('assigned', 'ambiguous_flanks'), ('discordant', 'ambiguous_flanks'),
    ('same_owner', 'unresolved_or_overlapping_loci'),
    ('missing_position', 'unresolved_or_overlapping_loci'), ('reverse', 'missing_reverse_hit'),
    ('projection', 'off_locus_projection'), ('other_path', 'conflicting_projection_query'),
    ('start', 'noncanonical_start_codon'), ('fusion', 'competing_fusion'),
    ('accession', None), ('ordinary', None), ('not_native', None),
])
def test_boundary_recount_failure_preserves_existing_split_record(flanked_native_pair, monkeypatch, case, reason):
    f = flanked_native_pair
    f.search.protein_boundary_mode = 'boundary'
    f.search.positions['near']['y'] = ('y', 'other', '+', 200, 500)
    for q in ('low', 'high'):
        locus, chrom, _, a, b = f.search.positions['far'][q]
        if q != 'low' or case != 'discordant':
            f.search.positions['far'][q] = (locus, chrom, '-', a, b)
    f.candidate.update(owner='g', genetic_code=1, paths=[
        dict(sequence='ATG', native_gene_id=q, native_transcript_id=q + '.t', seqid='chr', strand='+',
             cds=[[i, i+300, 0]]) for i, q in enumerate('xy')])
    for _, h, _, _, _ in f.hits:
        h['bounds'] = (0, 100, 100, 0, 100, 100)
    sequences = dict(zip('xy', f.candidate['proteins'], strict=True))
    monkeypatch.setattr(f.search, '_proteins', lambda _: sequences.items())
    claims = {}
    if case in ('tie', 'near_tie'):
        f.hits.append(f.alignment(sequences['x'], 'near', 'rival', 100 if case == 'tie' else 95,
                                  coverage=1. if case == 'tie' else .2))
    elif case == 'coverage':
        f.hits[0][1]['coverage'] = .89
    elif case == 'identity':
        f.params['minimum_identity'] = .85
        f.hits[0][1]['identity'] = .84
    elif case == 'subject_offset':
        sequences['x'] += 'M'
        f.hits[0][1]['bounds'] = (0, 100, 100, 0, 100, 101)
    elif case == 'no_bounds':
        del f.hits[1][1]['bounds']
    elif case == 'gap':
        protein, hit, _, start, length = f.hits[1]
        f.hits[1] = protein, hit, '5K--K94', start, length
    elif case == 'duplicate':
        f.search.subjects = [('near', 'y'), ('near', 'y')]
    elif case in ('outside', 'ambiguous'):
        f.blocks['near'] = [[('l', 'lo'), ('r', 'hi')]]
        chrom = 'elsewhere' if case == 'outside' else 'c'
        f.search.positions['near'].update(lo=('lo', chrom, '+', 0, 5), hi=('hi', chrom, '+', 1000, 1100))
    elif case == 'repeated':
        f.blocks['far'] *= 2
    elif case == 'assigned':
        f.blocks['near'] = [[('r', 'x')]]
    elif case == 'same_owner':
        f.search.positions['near']['y'] = ('x', 'other', '+', 200, 500)
    elif case == 'missing_position':
        del f.search.positions['near']['y']
    elif case == 'projection':
        claims['near', 'x'] = 'off_locus_projection'
    elif case == 'other_path':
        claims['near', 'y'] = ('chr', '+', ((42, 342, 0),))
    elif case == 'start':
        f.candidate['paths'][0]['sequence'] = 'TTG'
    elif case == 'fusion':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'third', 'fused'))
    elif case == 'ordinary':
        f.search.positions['near']['y'] = ('y', 'c', '+', 320, 620)
        f.search.positions['far']['x'] = ('x', 'd', '-', 900, 1200)
    elif case == 'not_native':
        del f.candidate['paths'][0]['native_gene_id']
    result = f.evaluate(accession_keys={'pair'} if case == 'accession' else (), boundary_claims=claims)
    if case == 'ordinary':
        assert result['reason'] == 'supported_split' and 'fallback' not in result
        return
    assert result['reason'] == 'insufficient_collinear_donor_species' and 'basis' not in result
    if case == 'accession':
        assert 'fallback' not in result
    elif case in ('start', 'fusion', 'not_native'):
        assert 'protein_boundary' not in result['fallback']
        assert result['fallback']['reason'] == (reason or 'missing_short_consecutive_pair')
    else:
        audit = result['fallback']['protein_boundary']
        assert audit['excluded_donors']['far' if case in ('repeated', 'discordant') else 'near'] == reason
        assert audit['reason'] != 'supported_split'


def test_combined_reference_stop_handling(flanked_native_pair, monkeypatch):
    search = flanked_native_pair.search
    search.panel['proteins'] = {'near': 'panel.fa'}
    rows = [('x', 'x', 'MKKKPL*')]
    monkeypatch.setattr(refinement.refinement_native_splits, 'fasta_records', lambda _: iter(rows))
    assert list(search._proteins('near')) == [('x', 'MKKKPL*')]
    search.protein_evidence = object()
    assert list(search._proteins('near')) == [('x', 'MKKKPL')]
    for sequence in ('MKK*KPL', 'MKKKPL**'):
        rows[0] = ('x', 'x', sequence)
        with pytest.raises(ValueError, match='Invalid donor protein'):
            list(search._proteins('near'))


def _combined_panel(f, monkeypatch, case='clean'):
    from types import SimpleNamespace

    from workflow.tests.test_protein_evidence import evidence

    f.blocks.clear()
    f.search.positions['near']['y'] = ('y', 'other', '+', 200, 500)
    f.candidate.update(owner='g', genetic_code=1, paths=[
        dict(sequence='ATG', native_gene_id=q, native_transcript_id=q + '.t', seqid='chr', strand='+',
             cds=[[i, i+300, 0]]) for i, q in enumerate('xy')])
    a, b = f.candidate['proteins']
    fusion = f.candidate['source_protein']
    scores = {a: evidence('A', 'X'), b: evidence('A' if case == 'same_root' else 'B', None if case == 'hog_only' else 'Y'),
              fusion: evidence('F' if case in ('strong_panel', 'fusion_hog') else None)}
    if case == 'partial_te':
        scores[b]['swissprot']['partial_te_homology'] = True
    calls = []

    def search(proteins):
        calls.append(set(proteins))
        return scores

    f.search.protein_evidence = SimpleNamespace(search=search)
    f.search.db = 'catalog'
    n = refinement.refinement_native_splits
    monkeypatch.setattr(n, 'iter_loci', lambda *_: iter(()))
    monkeypatch.setattr(f.search, '_proteins', lambda _: [('x', a), ('y', b)])
    reverse = {(d, q): dict(bitscore=120, other_locus_bitscore=118 if case == 'reverse_rival' else None,
                            identity=1., donor_coverage=1., source_gene_id='g', target_locus='target_g',
                            target_interval=interval)
               for d in ('near', 'far') for q, interval in [('x', [0, 100]), ('y', [100, 200])]}
    monkeypatch.setattr(n.boundaries, 'reverse_search', lambda *args: reverse)
    for _, hit, _, _, _ in f.hits:
        hit['bounds'] = (0, 100, 100, 0, 100, 100)
    return calls


@pytest.mark.parametrize('case', [
    'clean', 'inside_far', 'absent_anchor', 'no_loader', 'bad_replay', 'partial', 'off_locus', 'wrong_order',
    'different_chromosome', 'different_strand', 'intervening', 'missing_position', 'one_group', 'unplaced_group',
    'reused_group', 'minimum', 'rival', 'projection', 'third_conflict', 'unverified_first', 'unverified_second',
    'low_coverage', 'reverse_rival', 'spanning', 'fusion_hog', 'partial_te', 'same_root', 'noncanonical', 'accession',
    'ordinary', 'complementary',
])
def test_short_pair_combined_recount(flanked_native_pair, monkeypatch, case):
    f = flanked_native_pair
    calls = _combined_panel(f, monkeypatch, case)
    n = refinement.refinement_native_splits
    near, far = (f.search.positions[d] for d in ('near', 'far'))
    near.update(y=('y', 'c', '+', 10310, 10610), lo=('lo', 'c', '+', 0, 5), hi=('hi', 'c', '+', 11000, 11100))
    blocks, raw = _anchor_data([('l', 'lo', 100), ('r', 'hi', 100)])
    f.blocks['near'] = n.scored_anchor_blocks(blocks, None if case == 'bad_replay' else raw)
    claims = {}
    if case == 'absent_anchor':
        f.blocks.clear()
    elif case == 'no_loader':
        f.search.flanking_blocks = None
    elif case == 'partial':
        near['hi'] = ('hi', 'c', '+', 10500, 10600)
    elif case == 'off_locus':
        near.update(lo=('lo', 'other', '+', 0, 5), hi=('hi', 'other', '+', 11000, 11100))
    elif case == 'intervening':
        near['extra'] = ('extra', 'c', '-', 500, 800)
    elif case == 'missing_position':
        del far['x']
    elif case == 'wrong_order':
        far['y'] = ('y', 'd', '-', 101500, 101800)
    elif case == 'different_chromosome':
        far['y'] = ('y', 'other', '-', 200, 500)
    elif case == 'different_strand':
        far['y'] = ('y', 'd', '+', 200, 500)
    elif case in ('inside_far', 'complementary'):
        # An inverted, clean interval. Only the longer gap misses the existing 100 kb gate.
        f.target.update(u=('u', 'chr', '-', 10, 20), v=('v', 'chr', '-', 2300, 2400))
        f.blocks['far'] = n.scored_anchor_blocks(*_anchor_data([('u', 'high', 100), ('v', 'low', 100)]))
        if case == 'inside_far':
            far['x'] = ('x', 'd', '-', 100501, 100801)
    elif case == 'one_group':
        f.panel['sister_clades']['target'] = [[['near', 'far']]]
    elif case == 'unplaced_group':
        f.panel['sister_clades']['target'] = [[['far']]]
    elif case == 'reused_group':
        f.panel['sister_clades']['target'].append([['near']])
    elif case == 'minimum':
        f.params['min_support'] = 3
    elif case == 'rival':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'far', 'copy', 95, coverage=.2))
    elif case == 'projection':
        claims['near', 'y'] = 'conflicting_projection_query'
    elif case == 'third_conflict':
        f.search.positions['third'] = dict(near)
        f.hits.append(f.alignment(f.candidate['proteins'][0], 'third', 'x'))
        claims['third', 'x'] = 'off_locus_projection'
    elif case.startswith('unverified'):
        del f.hits[0 if case == 'unverified_first' else 3][1]['bounds']
    elif case == 'low_coverage':
        f.hits[3][1]['coverage'] = .899
    elif case == 'spanning':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'third', 'fused'))
    elif case == 'noncanonical':
        f.candidate['paths'][1]['sequence'] = 'TTG'
    elif case == 'ordinary':
        far['x'] = ('x', 'd', '-', 1000, 1300)
    result = f.evaluate(boundary_claims=claims, accession_keys={'pair'} if case == 'accession' else ())
    assert len(calls) == 1
    json.dumps(result)
    if case in ('clean', 'inside_far'):
        assert result['basis'] == n.boundaries.SHORT_PAIR and result['reason'] == 'supported_split'
        assert result['fallback']['original_fallback']['reason'] == 'missing_flanked_pair'
        assert result['fallback']['inside_species'] == (['far', 'near'] if case == 'inside_far' else ['near'])
        assert result['fallback']['excluded_donors'] == {'third': 'missing_paired_protein_hit'}
        assert set(f.calls) == {('target', 'near'), ('target', 'far')} and len(f.calls) == 2
    elif case == 'ordinary':
        assert result['reason'] == 'supported_split' and 'fallback' not in result
    elif case == 'complementary':
        assert result['basis'] == 'oriongeno_and_flanked_donor_pairs'
    else:
        assert result['reason'] != 'supported_split' and 'basis' not in result
        if case == 'accession':
            assert 'fallback' not in result
        elif case in ('noncanonical', 'spanning', 'fusion_hog', 'partial_te', 'same_root'):
            assert 'protein_boundary' not in result['fallback']
        elif case == 'no_loader':
            assert result['fallback']['protein_boundary']['reason'] == 'missing_flank_verification'
        elif case in ('bad_replay', 'absent_anchor', 'third_conflict'):
            excluded = result['fallback']['protein_boundary']['excluded_donors']
            assert {'bad_replay': 'unverified_flank_comparison', 'absent_anchor': 'missing_verified_short_pair',
                    'third_conflict': 'conflicting_unpaired_hit'}[case] in excluded.values()


@pytest.mark.parametrize('scope', ['full', 'decision'])
@pytest.mark.parametrize('case', ['clean', 'fusion_hog', 'same_root', 'hog_only', 'off_locus', 'rival',
                                  'projection', 'strong_panel', 'spanning_donor', 'reverse_rival',
                                  'third_weak', 'third_terminus', 'third_flanks', 'third_unpaired',
                                  'third_flanks_rival', 'third_flanks_projection', 'third_weak_rival',
                                  'third_terminus_projection', 'third_assigned', 'third_internal',
                                  'third_off_locus', 'third_unpaired_rival', 'third_missing_reverse'])
def test_combined_policy_uses_terminal_reciprocal_pairs_and_preserves_panel(flanked_native_pair, monkeypatch, case, scope):
    f = flanked_native_pair
    calls = _combined_panel(f, monkeypatch, case)
    f.search.protein_evidence.search_scope = scope
    a, b = f.candidate['proteins']
    fusion = f.candidate['source_protein']
    claims = {}
    if case == 'strong_panel':
        for donor in ('near', 'far'):
            f.search.positions[donor].update(x=('x', 'c', '+', 10, 310), y=('y', 'c', '+', 500, 800))
    if case == 'off_locus':
        f.blocks['near'] = [[('l', 'lo'), ('r', 'hi')]]
        f.search.positions['near'].update(lo=('lo', 'elsewhere', '+', 0, 5), hi=('hi', 'elsewhere', '+', 1000, 1100))
    if case == 'rival':
        f.hits.append(f.alignment(a, 'near', 'rival', 95, coverage=.2))
    if case == 'projection':
        claims['near', 'x'] = 'off_locus_projection'
    if case == 'spanning_donor':
        f.hits.append(f.alignment(fusion, 'third', 'fused'))
    if case.startswith('third_'):
        positions = f.search.positions['third'] = dict(x=('x', 'c', '+', 10, 310), y=('y', 'c', '+', 12000, 12300))
        for protein, query in [(a, 'x'), (b, 'y')]:
            if query == 'y' and case.startswith('third_unpaired'):
                continue
            extra = f.alignment(protein, 'third', query)
            extra[1]['bounds'] = (0, 100, 100, 0, 100, 100)
            if query == 'x' and case.startswith('third_weak'):
                extra[1]['coverage'] = .89
            if query == 'x' and case.startswith('third_terminus'):
                del extra[1]['bounds']
            f.hits.append(extra)
        if case.startswith(('third_flanks', 'third_unpaired')) or case == 'third_off_locus':
            # Two disagreeing outer intervals, neither assigning a query.
            positions.update(lo=('lo', 'other', '+', 0, 5), hi=('hi', 'other', '+', 13000, 13100),
                             low=('low', 'c', '+', 0, 5), high=('high', 'c', '+', 13000, 13100))
            f.blocks['third'] = [[('l', 'lo'), ('r', 'hi')]]
            if case != 'third_off_locus':
                f.blocks['third'].append([('l', 'low'), ('r', 'high')])
        if case.endswith('_rival'):
            f.hits.append(f.alignment(a if case == 'third_unpaired_rival' else b, 'third', 'copy', 95, coverage=.2))
        if case.endswith('_projection'):
            claims['third', 'y'] = 'conflicting_projection_query'
        if case == 'third_assigned':
            f.blocks['third'] = [[('r', 'y')]]
        if case == 'third_internal':
            f.target['g'] = ('g', 'chr', '+', 1000, 2000)
            f.blocks['third'] = [[('g', 'another_copy')]]
    result = f.evaluate(boundary_claims=claims)
    assert calls == [{a, b, fusion}]
    abstentions = {'third_weak': 'insufficient_full_length_homology', 'third_terminus': 'unverified_first_terminus',
                   'third_flanks': 'ambiguous_flanks', 'third_unpaired': 'missing_paired_protein_hit'}
    conflicts = {'third_flanks_rival': 'ambiguous_protein_hit', 'third_weak_rival': 'ambiguous_protein_hit',
                 'third_flanks_projection': 'conflicting_projection_query', 'third_terminus_projection': 'conflicting_projection_query',
                 'third_assigned': 'rival_target_assignment', 'third_internal': 'rival_target_assignment',
                 'third_unpaired_rival': 'conflicting_unpaired_hit', 'third_off_locus': 'off_locus_pair',
                 'third_missing_reverse': 'missing_reverse_hit'}
    assert (result['reason'] == 'supported_split') == (case in ('clean', 'strong_panel') or case in abstentions)
    if case in conflicts:
        audit = result['fallback']['protein_boundary']
        assert audit['excluded_donors']['third'] == conflicts[case]
        assert audit['reason'] == 'conflicting_panel_evidence'
    if case == 'clean' or case in abstentions:
        assert result['basis'] == refinement.protein_policy.SPLIT_BASIS
        assert {r['species'] for r in result['support']} == {'near', 'far'}
        assert all(r['first']['terminal_alignment'] and r['second']['reverse_hit'] for r in result['support'])
        if case in abstentions:
            assert result['fallback']['excluded_donors']['third'] == abstentions[case]
    if case == 'strong_panel':
        assert 'panel_split_vs_fusion' in result['protein_evidence']['conflicts']
        assert 'fallback' not in result


@pytest.mark.parametrize('case', [
    'ambiguous', 'inside_lifted', 'inside_multiple', 'two_blocks', 'rival_target', 'extra_donor', 'missing_edge',
    'repeated', 'remote_source', 'source_alias', 'unplaced_alias', 'donor_alias', 'same_gene', 'other_internal',
    'malformed', 'bad_replay', 'wrong_order', 'outside', 'second_copy', 'second_claim', 'one_group', 'minimum',
    'default', 'anchored', 'boundary',
])
def test_combined_same_source_pair_only_abstains(flanked_native_pair, monkeypatch, case):
    f = flanked_native_pair
    n = refinement.refinement_native_splits
    _combined_panel(f, monkeypatch)
    f.target.update(target_g=('g', 'chr', '+', 1000, 2000), other=('other', 'remote', '+', 0, 50))
    positions = f.search.positions['third'] = dict(
        x=('x', 'c', '+', 10, 310), y=('y', 'c', '+', 12000, 12300),
        lo=('lo', 'c', '+', 0, 5), hi=('hi', 'c', '+', 13000, 13100),
        low=('low', 'elsewhere', '+', 0, 5), high=('high', 'elsewhere', '+', 13000, 13100),
        z=('z', 'c', '+', 11000, 11300))
    for protein, query in zip(f.candidate['proteins'], 'xy', strict=True):
        hit = f.alignment(protein, 'third', query)
        hit[1]['bounds'] = (0, 100, 100, 0, 100, 100)
        f.hits.append(hit)
    local = [('l', 'lo', 100), ('target_g', 'x', 100), ('target_g', 'y', '80L'), ('r', 'hi', 100)]
    other = [('l', 'low', 100), ('r', 'high', 100)]
    blocks = [local, other]
    claims = {}
    if case in ('inside_lifted', 'default', 'anchored', 'boundary', 'second_claim'):
        blocks = [local]
    if case == 'ambiguous':
        local[2] = ('target_g', 'y', 80)
    elif case == 'inside_multiple':
        positions.update(low=('low', 'c', '+', 5, 10), high=('high', 'c', '+', 12600, 12700))
    elif case == 'two_blocks':
        other.insert(1, local.pop(2))
        positions['y'] = ('y', 'elsewhere', '+', 12000, 12300)
    elif case == 'rival_target':
        f.target['another'] = ('another', 'remote', '+', 100, 150)
        blocks.append([('other', 'z', 100), ('another', 'y', 100)])
    elif case == 'extra_donor':
        blocks.append([('target_g', 'z', 100)])
    elif case == 'missing_edge':
        local.pop(2)
    elif case == 'repeated':
        blocks.append([local[1]])
    elif case == 'remote_source':
        f.target['target_g'] = ('g', 'chr', '+', 3000, 4000)
    elif case == 'source_alias':
        f.target['g'] = f.target['target_g']
    elif case == 'unplaced_alias':
        f.target['target_g'] = ('target_g', 'chr', '+', 1000, 2000)
        blocks.append([('g', 'z', 100)])
    elif case == 'donor_alias':
        positions['low'] = ('x', *positions['low'][1:])
    elif case == 'same_gene':
        positions['y'] = ('x', *positions['y'][1:])
    elif case == 'other_internal':
        f.target['other'] = ('other', 'chr', '+', 1100, 1200)
        local.insert(2, ('other', 'z', 100))
    elif case == 'malformed':
        f.target['target_g'] = ('g', 'chr', '+', 1800, 1500)
    elif case == 'wrong_order':
        positions.update(x=('x', 'c', '+', 12000, 12300), y=('y', 'c', '+', 10, 310))
    elif case == 'outside':
        positions['y'] = ('y', 'remote', '+', 10, 310)
    elif case == 'second_copy':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'third', 'rival', 95, coverage=.2))
    elif case == 'second_claim':
        claims['third', 'y'] = 'conflicting_projection_query'
    elif case == 'one_group':
        f.panel['sister_clades']['target'] = [[['near', 'far'], ['third']]]
    elif case == 'minimum':
        f.params['min_support'] = 3
    elif case in ('default', 'anchored', 'boundary'):
        f.search.protein_evidence = None
        f.search.protein_boundary_mode = case
    links, raw = _anchor_data(*blocks, swap=True)
    if case == 'bad_replay':
        raw = raw.replace(b'80L', b'80LL')
    f.blocks['third'] = n.scored_anchor_blocks(links, raw, swap=True)
    result = f.evaluate(boundary_claims=claims)
    assert hasattr(f.search.outer_blocks['third'], 'pair_sources') == (
        case not in ('default', 'anchored', 'boundary', 'bad_replay'))
    supported = case in ('ambiguous', 'inside_lifted', 'inside_multiple', 'two_blocks')
    assert (result['reason'] == 'supported_split') == supported
    if case == 'default':
        assert 'protein_boundary' not in result['fallback']
        return
    audit = result['fallback'] if supported else result['fallback']['protein_boundary']
    pair = audit['checked_pairs']['third']
    excluded = audit['excluded_donors']['third']
    if case in ('anchored', 'boundary'):
        assert excluded == 'lifted_source_assignment'
        assert 'same_source_links' not in pair
    elif supported or case in ('minimum', 'one_group'):
        assert excluded == 'ambiguous_flanks'
        assert pair['same_source_links'] == [['target_g', 'x'], ['target_g', 'y']]
        assert pair['relative_locus'] == ('inside' if case.startswith('inside_') else 'ambiguous')
        assert 'reverse_hit' not in pair['first'] and 'pair_role' not in pair
        if supported:
            assert result['basis'] == refinement.protein_policy.SPLIT_BASIS
            assert {vote['species'] for vote in result['support']} == {'near', 'far'}
            # Reusing the comparison for a different second hit must not
            # reuse the previous pair's abstention.
            f.hits[-1][1]['query'] = 'z'
            changed = f.evaluate()['fallback']['protein_boundary']
            assert changed['excluded_donors']['third'] == 'rival_target_assignment'
            assert f.calls.count(('target', 'third')) == 1
        else:
            assert audit['reason'] == 'insufficient_independent_reciprocal_pairs'
    else:
        assert audit['reason'] == 'conflicting_panel_evidence'
        assert excluded == {'second_copy': 'ambiguous_protein_hit', 'second_claim': 'conflicting_projection_query',
                            'same_gene': 'unresolved_or_overlapping_loci', 'source_alias': 'unresolved_source_anchor',
                            'unplaced_alias': 'unresolved_source_anchor', 'outside': 'off_locus_pair'}.get(
                                case, 'rival_target_assignment')


@pytest.fixture
def fixed_split(flanked_native_pair, monkeypatch):
    from types import SimpleNamespace

    from Bio.Seq import Seq

    from workflow.tests.test_protein_evidence import evidence

    f = flanked_native_pair
    n = refinement.refinement_native_splits
    first, second = 'ATG' + 'AAA'*98 + 'GATTAA', 'ATG' + 'TTT'*99 + 'TAA'
    f.dna = 'C'*1000 + first + 'GT' + 'AC'*70 + 'AG' + second
    start = len(f.dna) - len(second)
    paths = [{'seqid': 'c', 'strand': '+', 'start': i, 'end': i+len(dna), 'cds': [[i, i+len(dna), 0]],
              'sequence': dna, 'native_gene_id': q, 'native_transcript_id': q+'.1'}
             for i, q, dna in [(1000, 'x', first), (start, 'y', second)]]
    a, b = [str(Seq(dna).translate())[:-1] for dna in (first, second)]
    fusion = a[:-1] + b
    f.candidate.update(owner='g', genetic_code=1, paths=paths, proteins=(a, b), source_protein=fusion,
                       source_span={'seqid': 'c', 'strand': '+', 'start': 1000, 'end': len(f.dna)},
                       source_windows=(set(range(99)), set(range(99, 199))), target_locus='target_g')
    f.blocks.clear()
    f.hits.clear()
    f.reverse, f.batches, f.subjects = {}, [], {}
    f.scores = {a: evidence('A', 'X'), b: evidence('B', 'Y'), fusion: evidence()}
    f.search.protein_evidence = SimpleNamespace(search=lambda proteins: {p: f.scores[p] for p in proteins})
    f.search.db = 'catalog'
    f.search.positions['far']['y'] = ('y', 'other', '+', 200, 500)
    for donor in ('near', 'far'):
        for query, protein, interval in [('x', a, [0, 99]), ('y', b, [99, 199])]:
            hit = f.alignment(protein, donor, query)
            hit[1]['bounds'] = (0, 100, 100, 0, 100, 100)
            f.hits.append(hit)
            f.subjects[donor, query] = protein
            f.reverse[donor, query] = {'bitscore': 120, 'identity': .70, 'donor_coverage': .80,
                                       'other_locus_bitscore': None, 'source_gene_id': 'g',
                                       'target_locus': 'target_g', 'target_interval': interval}

    def reverse(queries, loci, *args):
        f.batches.append((dict(queries), list(loci)))
        return {key: f.reverse[key] for key in queries if key in f.reverse}

    monkeypatch.setattr(n, 'iter_loci', lambda db, species: iter(['original', 'rival', 'partial']))
    monkeypatch.setattr(f.search, '_proteins', lambda d: [(q, p) for (s, q), p in f.subjects.items() if s == d])
    monkeypatch.setattr(n.boundaries, 'reverse_search', reverse)
    return f


@pytest.mark.parametrize('case', ['no_loader', 'off_locus', 'antisense', 'other_anchor', 'offset', 'more_support',
                                  'single_branch', 'held_complement', 'weak_third', 'reverse_floor'])
def test_fixed_donor_split_handles_position_only_disagreement(fixed_split, case):
    f = fixed_split
    near, far = (f.search.positions[d] for d in ('near', 'far'))
    if case == 'no_loader':
        f.search.flanking_blocks = None
    elif case == 'off_locus':
        f.target.update(l=('l', 'c', '+', 20, 120), r=('r', 'c', '+', 2100, 2200))
        far.update(lo=('lo', 'remote', '+', 0, 50), hi=('hi', 'remote', '+', 500, 550))
        f.blocks['far'] = [[('l', 'lo'), ('r', 'hi')]]
    elif case == 'antisense':
        far['y'] = ('y', 'd', '+', 200, 500)
    elif case == 'other_anchor':
        f.target['remote'] = ('remote', 'other', '+', 0, 50)
        f.blocks['far'] = [[('remote', 'x')]]
    elif case == 'offset':
        a, b = f.candidate['proteins']
        f.subjects['far', 'x'] = a[:94] + 'V' + a[95:]
        f.hits[2][1].update(bounds=(0, 95, 100, 0, 95, 100), coverage=.95, identity=.50)
        f.hits[2] = a, f.hits[2][1], '94KV', 0, 100
        f.hits[3][1].update(bounds=(5, 100, 100, 5, 100, 100), coverage=.95)
        f.hits[3] = b, f.hits[3][1], '95', 5, 100
    elif case == 'reverse_floor':
        f.params['minimum_lower_coverage_identity'] = .50
        f.reverse['near', 'y'].update(target_interval=[119, 199], identity=.50)
    elif case in ('more_support', 'single_branch', 'held_complement', 'weak_third'):
        f.search.positions['third'] = dict(near if case in ('single_branch', 'held_complement') else far)
        if case == 'held_complement':
            f.target.update(l=('l', 'c', '+', 20, 120), r=('r', 'c', '+', 2100, 2200))
            f.search.positions['third'].update(lo=('lo', 'c', '+', 0, 5), hi=('hi', 'c', '+', 11000, 11100),
                                               intervening=('i', 'c', '-', 400, 600))
            f.blocks['third'] = [[('l', 'lo'), ('r', 'hi')]]
        f.panel['sister_clades']['target'] = [[['third', 'near']], [['far']]]
        for p, hit, trace, start, length in f.hits[:2]:
            q = hit['query']
            f.hits.append((p, dict(hit, donor='third'), trace, start, length))
            f.subjects['third', q] = p
            f.reverse['third', q] = dict(f.reverse['near', q])
        if case == 'weak_third':
            f.hits[-1][1]['coverage'] = .89
        elif case == 'more_support':
            f.params['min_support'] = 3
    record = f.evaluate()
    assert record['reason'] == 'supported_split'
    assert record['basis'] == refinement.refinement_protein_boundaries.FIXED_DONOR
    one_branch = case in ('single_branch', 'held_complement')
    assert record['fallback']['original_reason'] == ('split_support_on_one_sister_branch' if one_branch
                                                      else 'insufficient_collinear_donor_species')
    if case == 'held_complement':
        assert record['fallback']['original_fallback']['reason'] == 'split_support_on_one_sister_branch'
    pairs = {pair['species']: pair for pair in record['support']}
    assert set(pairs) == ({'near', 'far', 'third'} if one_branch or case == 'more_support' else {'near', 'far'})
    assert record['split_support_groups'] == record['fallback']['support_groups'] == [sorted(pairs.keys()-{'far'}), ['far']]
    assert f.batches == [({k: p for k, p in f.subjects.items() if k[0] in pairs}, ['original', 'rival', 'partial'])]
    assert pairs['far']['gap_bases'] is None
    if case == 'off_locus':
        assert pairs['far']['relative_locus'] == 'outside'
    if case == 'other_anchor':
        assert pairs['far']['anchored_queries'] == ['x']
    if case == 'offset':
        proof = pairs['far']['first']['terminal_alignment']
        assert proof['query_offset'] == 5 and proof['query_residues'] != proof['donor_residues']
        assert pairs['far']['second']['terminal_alignment']['donor_offset'] == 5
    if case == 'reverse_floor':
        assert record['support'][0]['species'] == 'far'  # stronger than the nearby pair
        assert pairs['near']['second']['source_window_coverage'] == .80
    if case == 'no_loader':
        assert record['support'][0]['species'] == 'near'  # same protein support
    json.dumps(record)


@pytest.mark.parametrize('case', [
    'near_tie', 'exact_tie', 'two_groups', 'dominant_group', 'weak_third', 'unpaired', 'duplicate',
    'same_gene', 'other_half_claim', 'runner_claim', 'shared_runner', 'reverse_tie', 'fusion', 'te',
])
def test_fixed_donor_forward_copy_abstention(fixed_split, case):
    f = fixed_split
    f.search.flanking_blocks = None
    donors = ['near', 'far', 'third', 'tied']
    f.panel['donors']['target'] = donors
    f.panel['sister_clades']['target'] = [[[d]] for d in donors]
    for donor in donors[2:]:
        f.search.positions[donor] = dict(f.search.positions['far'])
        for p, hit, trace, start, length in f.hits[:2]:
            q = hit['query']
            f.hits.append((p, dict(hit, donor=donor), trace, start, length))
            f.subjects[donor, q] = p
            f.reverse[donor, q] = dict(f.reverse['far', q])
    a, b = f.candidate['proteins']
    f.hits.append(f.alignment(a, 'tied', 'copy', 100 if case == 'exact_tie' else 95))
    f.subjects['tied', 'copy'] = a
    f.search.positions['tied']['copy'] = ('copy', 'other', '+', 900, 1200)
    claims, proposals = {}, {'pair': f.candidate}
    if case == 'two_groups':
        f.panel['sister_clades']['target'] = [[['near']], [['far', 'third']]]
    elif case == 'dominant_group':
        f.params['min_support'] = 3
    elif case == 'weak_third':
        f.hits[5][1]['coverage'] = .89
    elif case == 'unpaired':
        del f.hits[7]
    elif case == 'duplicate':
        f.search.subjects = [('tied', 'x')] * 2
    elif case == 'same_gene':
        f.search.positions['tied']['y'] = ('x', 'other', '+', 200, 500)
    elif case == 'other_half_claim':
        claims['tied', 'y'] = 'conflicting_projection_query'
    elif case == 'runner_claim':
        f.hits.append(f.alignment(a, 'tied', 'another', 96))
        claims['tied', 'copy'] = 'off_locus_projection'
    elif case == 'shared_runner':
        other, mate = 'M' + 'V' * 99, 'M' + 'L' * 99
        f.hits.append(f.alignment(other, 'tied', 'copy'))
        f.scores[other], f.scores[mate] = f.scores[a], f.scores[b]
        proposals['other'] = dict(f.candidate, owner='other', proteins=(other, mate), paths=[])
    elif case == 'reverse_tie':
        f.reverse['third', 'x']['other_locus_bitscore'] = 114
    elif case == 'fusion':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'tied', 'fusion'))
    elif case == 'te':
        f.scores[b]['swissprot']['partial_te_homology'] = True
    result = f.search.fission_support('target', proposals, f.params, boundary_claims=claims)['pair']
    if case in ('near_tie', 'exact_tie'):
        assert result['basis'] == refinement.refinement_protein_boundaries.FIXED_DONOR
        assert {p['species'] for p in result['support']} == set(donors[:3])
        audit = result['fallback']
        assert audit['forward_copy_ties'] == {'tied': [['copy', 'x'], ['y']]}
        assert audit['votes_without_largest_group'] == 2
        assert audit['forward_groups'] == audit['support_groups'] == [[d] for d in donors[:3]]
        assert len(f.batches) == 1 and {d for d, _ in f.batches[0][0]} == set(donors[:3])
    else:
        assert result['reason'] != 'supported_split' and 'basis' not in result
        assert len(f.batches) == int(case == 'reverse_tie')


def test_fixed_donor_batch_limits_queries_and_preserves_previous_success(fixed_split):
    from workflow.tests.test_protein_evidence import evidence

    f = fixed_split
    candidates = {'first': f.candidate, 'same_queries': dict(f.candidate)}
    expected = dict(f.subjects)
    for owner, codons, residues in [('old', ('GTT', 'GCT'), 'VA'), ('incomplete', ('GAA', 'CAT'), 'EH')]:
        proteins = tuple('M' + aa*99 for aa in residues)
        fusion = proteins[0][:-1] + proteins[1]
        paths = [dict(p, sequence='ATG' + codon*99 + 'TAA')
                 for p, codon in zip(f.candidate['paths'], codons, strict=True)]
        candidates[owner] = dict(f.candidate, owner=owner, target_locus=owner, paths=paths,
                                 proteins=proteins, source_protein=fusion)
        f.scores[fusion] = evidence()
        for i, (protein, query) in enumerate(zip(proteins, 'xy', strict=True)):
            f.scores[protein] = evidence(query, query)
            for d in ('near', 'far'):
                identifier = owner + query
                hit = f.alignment(protein, d, identifier)
                hit[1]['bounds'] = (0, 100, 100, 0, 100, 100)
                if owner == 'incomplete' and d == 'far' and i == 1:
                    hit[1]['coverage'] = .85
                f.hits.append(hit)
                f.search.positions[d][identifier] = (identifier, identifier, '+', 10, 310)
                f.subjects[d, identifier] = protein
                if owner == 'old':
                    expected[d, identifier] = protein
                    f.reverse[d, identifier] = dict(f.reverse[d, query], source_gene_id=owner, target_locus=owner,
                                                    donor_coverage=1.)
    result = f.search.fission_support('target', candidates, f.params)
    assert f.batches == [(expected, ['original', 'rival', 'partial'])]
    assert result['old']['basis'] == refinement.protein_policy.SPLIT_BASIS
    for key in ('first', 'same_queries'):
        assert result[key]['basis'] == refinement.refinement_protein_boundaries.FIXED_DONOR
    assert result['incomplete']['reason'] == 'insufficient_collinear_donor_species'
    assert 'reverse_hit' not in result['incomplete']['fallback']['fixed_donor']['checked_pairs']['near']['first']


def test_fixed_donor_off_locus_fusion_is_still_a_veto(fixed_split):
    f = fixed_split
    f.panel['sister_clades']['target'] = [[['near', 'third']], [['far']]]
    f.search.positions['third'] = dict(f.search.positions['near'])
    for p, hit, trace, start, length in f.hits[:2]:
        f.hits.append((p, dict(hit, donor='third'), trace, start, length))
        f.subjects['third', hit['query']] = p
    f.target.update(l=('l', 'c', '+', 20, 120), r=('r', 'c', '+', 2100, 2200))
    f.search.positions['far'].update(lo=('lo', 'd', '+', 0, 50), hi=('hi', 'd', '+', 500, 550),
                                     fusion=('fusion', 'other', '+', 700, 1300))
    f.blocks['far'] = [[('l', 'lo'), ('r', 'hi')]]
    f.hits.append(f.alignment(f.candidate['source_protein'], 'far', 'fusion'))
    result = f.evaluate()
    assert result['off_locus_fusion_donors'] == ['far'] and not result['fusion_annotation_support']
    assert result['reason'] == 'split_support_on_one_sister_branch'
    assert result['fallback']['reason'] == 'competing_fusion' and not f.batches


@pytest.mark.parametrize('case,reason', [
    ('outside', None), ('weak_copy', 'ambiguous_protein_hit'), ('projection', 'conflicting_projection_query'),
    ('reverse_copy', 'ambiguous_reverse_target'), ('same_gene', 'unresolved_or_same_donor_gene'),
])
def test_fixed_donor_position_cannot_mask_a_third_donor_conflict(fixed_split, case, reason):
    f = fixed_split
    f.target.update(l=('l', 'c', '+', 20, 120), r=('r', 'c', '+', 2100, 2200))
    pos = f.search.positions['third'] = dict(f.search.positions['far'])
    pos.update(lo=('lo', 'elsewhere', '+', 10, 20), hi=('hi', 'elsewhere', '+', 200, 300))
    f.blocks['third'] = [[('l', 'lo'), ('r', 'hi')]]
    for protein, hit, trace, start, length in f.hits[:2]:
        q = hit['query']
        f.hits.append((protein, dict(hit, donor='third'), trace, start, length))
        f.subjects['third', q] = protein
        f.reverse['third', q] = dict(f.reverse['near', q])
    claims = {}
    if case == 'weak_copy':
        f.hits[-2][1]['coverage'] = .85
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'third', 'copy', 95, coverage=.2))
    elif case == 'projection':
        claims['third', 'y'] = 'off_locus_projection'
    elif case == 'reverse_copy':
        f.reverse['third', 'y']['other_locus_bitscore'] = 114
    elif case == 'same_gene':
        pos['x'] = ('y', *pos['x'][1:])
    result = f.evaluate(boundary_claims=claims)
    if reason:
        assert result['reason'] == 'insufficient_collinear_donor_species'
        audit = result['fallback']['fixed_donor']
        assert audit['excluded_donors']['third'] == reason
        assert 'pair_role' not in audit['checked_pairs'].get('third', {})
        assert len(f.batches) == int(case == 'reverse_copy')
    else:
        assert result['basis'] == refinement.refinement_protein_boundaries.FIXED_DONOR
        assert {p['species'] for p in result['support']} == {'near', 'far', 'third'}
        assert result['fallback']['checked_pairs']['third']['relative_locus'] == 'outside'


@pytest.mark.parametrize('case', [
    'minimum', 'one_group', 'repeated_group', 'unknown_group', 'same_gene', 'duplicate', 'near_tie', 'shared',
    'strict_identity', 'strict_paired', 'offset', 'trace', 'missing_hit', 'projection', 'unpaired_copy',
    'missing_stop', 'noncanonical', 'projected', 'fusion', 'te', 'no_hog', 'no_swiss', 'busco', 'windows', 'disabled',
])
def test_fixed_donor_split_does_not_search_ineligible_pairs(fixed_split, case):
    f = fixed_split
    f.search.flanking_blocks = None
    a, b = f.candidate['proteins']
    claims = {}
    candidates = {'pair': f.candidate}
    if case == 'minimum':
        f.params['min_support'] = 3
    elif case == 'one_group':
        f.panel['sister_clades']['target'] = [[['near', 'far']]]
    elif case == 'repeated_group':
        f.panel['sister_clades']['target'].append([['near']])
    elif case == 'unknown_group':
        f.panel['sister_clades']['target'] = [[['near']]]
    elif case == 'same_gene':
        f.search.positions['far']['x'] = ('y', 'd', '-', 200, 500)
    elif case == 'duplicate':
        f.search.subjects = [('far', 'x')]*2
    elif case == 'near_tie':
        f.hits.insert(0, f.alignment(b, 'near', 'copy', 95, coverage=.2))
    elif case == 'shared':
        candidates['other'] = dict(f.candidate, owner='other')
    elif case == 'strict_identity':
        f.params['minimum_identity'] = .65
        f.hits[1][1]['identity'] = .64
    elif case == 'strict_paired':
        f.params['minimum_coverage'] = .95
        f.hits[0][1]['bounds'] = (6, 100, 100, 6, 100, 100)
        f.hits[0] = a, f.hits[0][1], '94', 6, 100
    elif case == 'offset':
        f.hits[0][1]['bounds'] = (0, 94, 100, 0, 94, 100)
        f.hits[0] = a, f.hits[0][1], '94', 0, 100
    elif case == 'trace':
        f.subjects['far', 'y'] = 'V' + b[1:]
    elif case == 'missing_hit':
        f.hits.pop()
    elif case == 'projection':
        claims['far', 'x'] = refinement.coding_shape(f.candidate['paths'][0])
    elif case == 'unpaired_copy':
        f.hits.extend([f.alignment(b, 'third', 'z'), f.alignment(b, 'third', 'rival', 95, coverage=.1)])
    elif case in ('missing_stop', 'noncanonical'):
        path = f.candidate['paths'][0]
        path['sequence'] = path['sequence'][:-3] if case == 'missing_stop' else 'TTG' + path['sequence'][3:]
    elif case == 'projected':
        f.candidate['paths'][1]['projection_queries'] = {}
    elif case == 'fusion':
        f.hits.append(f.alignment(f.candidate['source_protein'], 'third', 'fusion'))
    elif case == 'te':
        f.scores[b]['swissprot']['partial_te_homology'] = True
    elif case == 'no_hog':
        f.scores[a]['omamer']['intact'] = False
    elif case == 'no_swiss':
        f.scores[b]['swissprot']['strong'] = None
    elif case == 'busco':
        f.candidate['split_busco'] = {'reason': 'lower_product_score'}
    elif case == 'windows':
        f.candidate['source_windows'][0].add(99)
    elif case == 'disabled':
        f.search.protein_evidence = None
    decisions = f.search.fission_support('target', candidates, f.params, boundary_claims=claims)
    assert not f.batches
    assert all(r['reason'] == 'insufficient_collinear_donor_species' and 'basis' not in r for r in decisions.values())


@pytest.mark.parametrize('case,reason', [
    ('rival', 'ambiguous_reverse_target'), ('other', 'different_reverse_target'), ('missing', 'missing_reverse_hit'),
    ('window', 'insufficient_reverse_homology'), ('identity', 'insufficient_reverse_homology'),
    ('profile', 'insufficient_reverse_homology'), ('coverage', 'insufficient_reverse_homology'),
    ('overlap', 'incompatible_reverse_pair'), ('outside', 'incompatible_reverse_pair'),
    ('other_locus', 'incompatible_reverse_pair'),
])
def test_fixed_donor_reverse_veto_keeps_original_reason(fixed_split, case, reason):
    f = fixed_split
    hit = f.reverse['far', 'y']
    if case == 'missing':
        del f.reverse['far', 'y']
    elif case == 'profile':
        f.params['minimum_coverage'] = .81
    else:
        hit.update({'rival': {'other_locus_bitscore': 114}, 'other': {'source_gene_id': 'other'},
                    'window': {'target_interval': [120, 199]}, 'identity': {'identity': .49},
                    'coverage': {'donor_coverage': .799}, 'overlap': {'target_interval': [98, 199]},
                    'outside': {'target_interval': [99, 200]}, 'other_locus': {'target_locus': 'other'}}[case])
    record = f.evaluate()
    assert len(f.batches) == 1
    assert record['reason'] == 'insufficient_collinear_donor_species' and 'basis' not in record
    audit = record['fallback']['fixed_donor']
    assert audit['excluded_donors']['far'] == reason and audit['reason'] == 'conflicting_panel_evidence'
    assert 'pair_role' not in audit['checked_pairs']['far']


@pytest.mark.parametrize('scope', ['full', 'decision'])
@pytest.mark.parametrize('case,reason', [
    ('valid', 'split_applied'), ('internal_gene', 'conflicting_source_ownership'),
    ('rna', 'possible_target_fusion_one_rna_witness'), ('junction', 'possible_target_fusion_replicated_junction'),
    ('short_cds', 'short_complete_cds'), ('competing', 'competing_splits'),
])
def test_fixed_donor_publication_and_vetoes(tmp_path, fixed_split, monkeypatch, case, reason, scope):
    from contextlib import nullcontext

    fixture = import_module('test_projected_refinement')
    f = fixed_split
    f.search.protein_evidence.search_scope = scope
    paths = f.candidate['paths']
    first, second = paths
    original = fixture.source_model('g', [[1000, first['end']-6, 0], second['cds'][0]],
                                    first['sequence'][:-6]+second['sequence'], '+')
    monkeypatch.setattr(refinement, 'iter_loci', lambda *_: [{'gene_id': 'target_g', 'candidates': [original]}])
    features = [{'gene_id': 'g', 'seqid': 'c', 'strand': '+', 'start': 1000, 'end': len(f.dna),
                 'cds': [block[:2] for block in original['blocks']]}]
    if case == 'internal_gene':
        features.append({'gene_id': 'other', 'seqid': 'c', 'strand': '+', 'start': 1340, 'end': 1400, 'cds': [[1340, 1400]]})
    if case == 'short_cds':
        f.params['min_cds_nt'] = 304
    if case == 'competing':
        f.dna = f.dna[:997] + 'ATG' + f.dna[1000:]
        paths.append(dict(first, native_gene_id='alt', native_transcript_id='alt.1', start=997,
                          cds=[[997, first['end'], 0]], sequence='ATG' + first['sequence']))
        f.scores['M'+f.candidate['proteins'][0]] = f.scores[original['protein']]
    # Exercise the public entry point with the parsed OrionGeno paths and catalog ownership.
    gff = tmp_path / 'target.gff'
    gff.write_text('##gff-version 3\n')
    monkeypatch.setattr(refinement.rescue, 'original_ownership', lambda *_: features)
    monkeypatch.setattr(refinement, 'indexed_genome', lambda _: nullcontext(fixture.Genome(f.dna)))
    monkeypatch.setattr(refinement.annevo_gene_models, 'read_paths', lambda *a, **kw: paths)
    request = {'sources': {'target': {'gff': str(gff), 'genome': 'target.fa', 'genetic_code': 1}},
               'parameters': f.params, 'oriongeno': {'predictions': {'target': {'gff': 'native.gff'}}},
               'native_split_panel': f.panel}
    counts = {refinement.rna_candidate_key(original, 'target'): 1} if case == 'rna' else {}
    if case == 'junction':
        request['rna_bams'] = {'target': ['target.bam']}

        def evidence_rows(*args, bridge_witnesses, **kwargs):
            bridge_witnesses['c', '+', first['end']-6, second['start']].update(a=1, b=1)
            return []

        monkeypatch.setattr(refinement.refinement_rna, 'evidence_rows', evidence_rows)
    decisions, selected = [], {'target_g': {'candidate_id': original['candidate_id']}}
    genes, repaired, merges, repairs, audit = refinement.prepare_reviewed_models(
        request, 'target', None, selected, donor_search=f.search, fission_decisions=decisions, rna_counts=counts)
    decision, = [row for row in decisions if row['oriongeno_transcripts'] == ['x.1', 'y.1']]
    assert not (repaired or merges or repairs)
    assert decision['reason'] == reason and decision['basis'] == refinement.refinement_protein_boundaries.FIXED_DONOR
    assert len(f.batches) == 1 and len(f.batches[0][0]) == 4
    json.dumps(decisions)
    if case == 'valid':
        assert len(genes) == 2 and len(audit) == 1 and len(selected) == 3
        assert audit[0]['basis'] == decision['basis'] and audit[0]['replaced_gene_id'] == 'target_g'
        assert decision['target_rna_status'] == 'unavailable'
        assert [g['candidates'][0]['cds'] for g in genes] == [first['sequence'], second['sequence']]
        assert all(selected[g['gene_id']]['reason'] == decision['basis'] for g in genes)
    else:
        assert not genes and not audit and list(selected) == ['target_g']


@pytest.mark.parametrize('scope', ['full', 'decision'])
@pytest.mark.parametrize('case', [
    'native', 'outside', 'missing_bed', 'ordinary', 'independent', 'strict', 'prior', 'weak_extra', 'held',
    'disabled', 'one_group', 'minimum', 'weak', 'tie', 'duplicate', 'junction', 'missing_part',
    'overlap', 'separate', 'projection', 'shared', 'te', 'no_swiss', 'no_hog', 'conflict',
    'rna', 'intervening', 'protected', 'competing', 'unsafe_start', 'short',
    'tied_recount', 'tied_discordant', 'tied_prior', 'tied_discordant_prior', 'tied_te', 'tied_rna', 'tied_ambiguous',
])
def test_sequence_merge_from_nomination_to_adoption(tmp_path, monkeypatch, case, scope):
    from contextlib import nullcontext
    from types import SimpleNamespace

    from Bio.Seq import Seq

    from workflow.tests import test_projected_refinement as fixture
    from workflow.tests.test_protein_evidence import evidence

    # The last two codons and stop of the first annotation are in the intron.
    left = ('TTG' if case == 'unsafe_start' else 'ATG') + 'GCT' * 119
    gap = 'GTTGTTTAA' + 'C' * (0 if case == 'short' else 90) + 'AG'
    right = 'ATG' + 'CAA' * 109 + 'TAA'
    dna = left + gap + right
    blocks = [[0, len(left), 0], [len(left + gap), len(dna), 0]]
    sources = [fixture.source_model('a', [[0, 369, 0]], dna[:369], '+'),
               fixture.source_model('b', [blocks[1]], right, '+')]
    if case == 'protected':
        sources[0]['quality']['annotated_exception'] = 'protected'
    gff = tmp_path / 'source.gff'
    gff.write_text(''.join(
        f'c\ts\tgene\t{x+1}\t{y}\t.\t+\t.\tID={g}\n'
        f'c\ts\tmRNA\t{x+1}\t{y}\t.\t+\t.\tID={g}.t;Parent={g}\n'
        f'c\ts\tCDS\t{x+1}\t{y}\t.\t+\t0\tParent={g}.t\n'
        for g, x, y in [('a', 0, 369), ('b', *blocks[1][:2])])
        + ('c\ts\tgene\t380\t390\t.\t+\t.\tID=other\n' if case == 'intervening' else ''))
    joined = str(Seq(left + right).translate())[:-1]
    first, second = (m['protein'] for m in sources)
    search = fixture.setup_search(tmp_path, case)
    donors = search.panel['donors']['target']
    donors.extend(['d3', 'd4'])
    search.panel['sister_clades']['target'] = [[donors]] if case == 'one_group' else [[donors[:2]], [donors[2:]]]
    if case == 'independent':
        donors.append('d5')
        search.panel['sister_clades']['target'].append([['d5']])
    voters = donors[2:] if case == 'independent' else donors[:3]
    tied = case.startswith('tied_')
    prior = case in ('prior', 'tied_prior', 'tied_discordant_prior')
    if tied:
        donors.append('d5')
        search.panel['sister_clades']['target'] = [[[d]] for d in donors]
        voters = donors[1:]
    for donor in donors:
        search.positions[donor] = {} if case == 'missing_bed' else dict(search.positions['d1'])
    if case == 'duplicate':
        search.subjects = [('d3', 'xy')] * 2
    if not prior and case not in ('native', 'missing_bed', 'strict'):
        monkeypatch.setattr(search, 'relative_locus', lambda *_: 'outside')
    request = {'sources': {'target': {'gff': str(gff), 'genome': 'target.fa', 'genetic_code': 1}},
               'parameters': {**refinement.DEFAULTS, 'min_support': {'minimum': 4, 'held': 3}.get(case, 2)},
               'native_split_panel': search.panel}
    if case in ('native', 'competing', 'intervening', 'protected'):
        request['oriongeno'] = {'predictions': {'target': {'gff': 'native.gff'}}}
        paths = [{'native_gene_id': 'n', 'native_transcript_id': 'n.1', 'seqid': 'c', 'strand': '+',
                  'start': 0, 'end': len(dna), 'cds': blocks}]
        if case == 'competing':
            paths.append(dict(paths[0], native_transcript_id='n.2', cds=[[0, 363, 0], blocks[1]]))
        monkeypatch.setattr(refinement.annevo_gene_models, 'read_paths', lambda *a, **kw: paths)
    else:
        projected = donors[:3] if case == 'tied_ambiguous' else donors[:2]
        models = [fixture.projection('xy', d, blocks, '+', left + right, ['a', 'b']) for d in projected]
        if prior or case in ('ordinary', 'independent'):
            for model in models:
                model['search'] = 'genome_fallback'
        if case in ('projection', 'tied_ambiguous'):
            models[0]['evidence']['ambiguous_projection'] = True
        rows = refinement.rescue.split_model_candidates(models, fixture.ownership(sources), 'target')
        request['automatic_split_merges'] = {'target': rows}
        if case == 'shared':
            request['projected_fissions'] = {'target': [dict(rows[0], source_gene_id='other', cds=[blocks[0]])]}

    monkeypatch.setattr(refinement, 'indexed_genome', lambda _: nullcontext(fixture.Genome(dna)))
    monkeypatch.setattr(refinement, 'iter_loci', lambda *_: [
        {'gene_id': m['source_gene_id'], 'candidates': [m]} for m in sources])
    batches, comparisons = [], []

    def compare(proteins):
        comparisons.append(set(proteins))
        values = {p: evidence() for p in comparisons[-1]}
        values[joined] = evidence(None if case == 'no_hog' else 'F', None if case == 'no_swiss' else 'X')
        if case in ('te', 'tied_te'):
            values[first]['swissprot']['partial_te_homology'] = True
        if case == 'conflict':
            values[first], values[second] = evidence('A', 'Y'), evidence('B', 'Z')
        return values

    if case != 'disabled':
        search.protein_evidence = SimpleNamespace(search=compare, search_scope=scope)

    def search_once(proteins):
        batches.append(tuple(proteins))
        return batches[-1]

    def alignments(species, queries, *, batch, subject_intervals=False, **kwargs):
        assert batch is batches[0]
        for d in donors if tied or case == 'weak_extra' else voters:
            if joined in queries:
                hit = fixture.hit(joined, d, 'xy')
                if (case, d) in (('weak_extra', 'd4'), ('weak', 'd3')):
                    hit[1]['identity'] = .49
                if case == 'junction' and d == 'd3':
                    hit = (*hit[:2], '119A-110', *hit[3:])
                yield hit
                if tied and d == 'd1':
                    rival = fixture.hit(joined, d, 'copy')
                    rival[1]['bitscore'] = 95
                    yield rival
                if case == 'tie':
                    rival = fixture.hit(joined, d, 'rival')
                    rival[1].update(bitscore=95, coverage=.40)
                    yield rival
            if first not in queries:
                continue
            hit = fixture.hit(first, d, 'xy', 0, len(joined))
            hit[1].update(subject_end=120, query_coverage=120 / len(first))
            yield (*hit[:2], '120', *hit[3:])
            if case != 'missing_part' or d != 'd3':
                yield fixture.hit(second, d, 'xy', 110 if case == 'overlap' else 120, len(joined))
            if case in ('tied_discordant', 'tied_discordant_prior') and d == 'd1':
                yield (first, dict(hit[1], query='copy', bitscore=110), '120', *hit[3:])
                yield fixture.hit(second, d, 'copy', 120, len(joined))
        if case == 'separate' and subject_intervals:
            yield fixture.hit(first, 'd4', 'x')
            yield fixture.hit(second, 'd4', 'y')

    monkeypatch.setattr(search, 'search', search_once)
    monkeypatch.setattr(search, 'alignments', alignments)
    counts = {refinement.rna_candidate_key(sources[0], 'target'): 1} if case in ('rna', 'tied_rna') else {}
    selected = {m['source_gene_id']: {'candidate_id': m['candidate_id']} for m in sources}
    decisions = []
    genes, _, merges, _, _ = refinement.prepare_reviewed_models(
        request, 'target', None, selected, donor_search=search, merge_decisions=decisions, rna_counts=counts)
    json.dumps([decisions, merges])
    assert len(batches) <= 1 and len(comparisons) <= 1
    if prior or case in ('native', 'outside', 'missing_bed', 'ordinary', 'independent', 'strict', 'weak_extra',
                         'held', 'tied_recount', 'tied_discordant'):
        assert len(genes) == len(merges) == 1 and genes[0]['candidates'][0]['cds'] == left + right
        assert set(merges[0]['replaced_gene_ids']) == {'a', 'b'}
        assert decisions[0]['reason'] == 'merge_applied'
        if prior:
            assert merges[0]['basis'] == 'conserved_coding_bridge_and_complementary_fragments'
            assert 'sequence_merge' not in decisions[0] and 'fallback' not in decisions[0]
        else:
            assert merges[0]['basis'] == refinement.refinement_native_splits.SEQUENCE_MERGE_POLICY['route']
            assert {v['donor'] for v in merges[0]['support']} == set(voters)
            assert len(merges[0]['support_groups']) == (4 if tied else 2)
            assert comparisons == [set(batches[0])] == [{joined, first, second}]
            if tied:
                audit = decisions[0]['fallback']
                assert audit['forward_copy_ties'] == {'d1': ['copy', 'xy']}
                assert audit.get('concordant_fusion_copies', {}) == (
                    {'d1': ['copy', 'xy']} if case == 'tied_discordant' else {})
                assert audit['reliable_projection_donors'] == ['d2']
                assert audit['votes_without_largest_group'] == 3
                assert all(h['relative_locus'] == 'outside' for h in merges[0]['support'])
    else:
        assert not genes and not merges and set(selected) == {'a', 'b'}
        if case == 'tied_rna':
            assert decisions[0]['reason'] == 'original_fragment_supported_by_rna'
        if case == 'tied_te':
            assert decisions[0]['sequence_merge']['reason'] == 'missing_concordant_fusion_evidence'
        if case == 'tied_ambiguous':
            assert decisions[0]['sequence_merge']['reason'] == 'ambiguous_donor_assignment'


def _merge_copy_rows(case, proposals, voters, tied):
    joined = proposals['join']['protein']
    (_, first, _), (_, second, _) = proposals['join']['source_fragments']
    rows = []

    def add(protein, donor, copy_id, score, *, offset=0, size=200, identity=100, trace=None):
        n = len(protein)
        rows.append((protein, (donor, copy_id), (identity, 1, n, n, offset+1, offset+n, size, score, trace or n)))

    for d in voters + tied:
        weak = case == 'weak_tied_projection' and d in tied
        add(joined, d, 'main', 200, identity=49 if weak else 100,
            trace='99A-100' if d == 'd4' and case == 'lost_junction' else None)
        add(first, d, 'main', 100, identity=79 if d == 'd4' and case == 'strict_profile' else 100)
        if d != 'd0' or case != 'missing_part':
            add(second, d, 'main', 100, offset=90 if d == 'd0' and case == 'overlap' else 100)
        if d not in tied:
            continue
        if case in ('below_tie', 'fragment_only'):
            add(joined, d, 'alt', 189)
            if case == 'fragment_only':
                add(first, d, 'alt', 95)
            continue
        add(joined, d, 'alt', 200 if case == 'exact' else 195, identity=49 if weak or case == 'weak_copy' else 100)
        add(joined, d, 'extra', {'better_raw': 210, 'displaced': 220}.get(case, 190), identity=49)
        add(joined, d, 'stale', 186, identity=49)
        if case == 'weak_copy':
            continue
        add(first, d, 'alt', 100 if case == 'exact' else 97)
        if case != 'missing_part':
            add(second, d, 'alt', {'exact': 100, 'discordant_best': 101}.get(case, 97),
                offset=90 if case == 'copy_overlap' else 100)
    if case == 'third_fragment':
        add(second, 'd0', 'unrelated', 95, identity=49)
    if case == 'opposing':
        add(first, 'd0', 'x', 80, size=100)
        add(second, 'd0', 'y', 80, size=100)
    if case in ('shared_bridge', 'shared_fragment'):
        other = 'M' + 'V' * 199
        rival = proposals['other'] = {'protein': other, 'windows': {'x': set(range(200))},
                                      'review': {'owner_overlap': [{'gene_id': 'x'}]}}
        add(other, 'd0', 'different', 200)
        if case == 'shared_fragment':
            other = other[:100]
            rival['source_fragments'] = [('x', other, set(range(100)))]
            add(other, 'd0', 'different', 100)
        add(other, 'd0', 'extra', 95 if case == 'shared_fragment' else 190, identity=49)
    return rows


def _recount_in_both_orders(tmp_path, case, proposals, panel, params, rows):
    from unittest.mock import patch

    splits = refinement.refinement_native_splits
    subjects = sorted({key for _, key, _ in rows})
    if case in ('third_duplicate', 'other_donor'):
        subjects = sorted(subjects + [('d0', 'extra') if case == 'third_duplicate' else ('d4', 'main')])
    if case == 'fragment_duplicate':
        subjects = sorted(subjects + [('fragment', 'alt')])
    batch = tuple(dict.fromkeys(splits.merge_query_proteins(proposals)))
    table = ['\t'.join(map(str, [f'q{batch.index(p)}', f's{subjects.index(key)}', *fields])) + '\n'
             for p, key, fields in rows]
    orders = [(table, proposals), (reversed(table), proposals)]
    if len(proposals) > 1:
        reverse = dict(reversed(proposals.items()))
        orders.extend([(table, reverse), (reversed(table), reverse)])
    results = []
    for order, shapes in orders:
        search = splits.DonorSearch(panel, None, tmp_path, 1)
        search.subjects, search._queries = subjects, batch
        search.positions = {d: {} for d in panel['donors']['target']}
        if case == 'third_bed':
            search.positions['d0'] = splits.read_positions(['c\t1\t500\textra\t.\t+\n'] * 2)
        (tmp_path / 'hits.tsv').write_text(''.join(order))
        candidates = copy.deepcopy(shapes)
        with patch.object(search, 'alignments', wraps=search.alignments) as reads:
            support = search.support('target', candidates, params, batch=batch)
        assert [call.kwargs.get('subject_intervals', False) for call in reads.call_args_list] == [False, True]
        assert all(call.kwargs['batch'] is batch for call in reads.call_args_list)
        record = candidates['join']['decision']
        results.append((record, support))
    for result in results[1:]:
        assert json.dumps(results[0], sort_keys=True) == json.dumps(result, sort_keys=True)
    return results[0]


@pytest.mark.parametrize(('case', 'expected'), [
    ('near', 'supported_merge'), ('exact', 'supported_merge'), ('multiple', 'supported_merge'),
    ('higher_pass', 'supported_merge'), ('below_tie', 'supported_merge'), ('weak_copy', 'supported_merge'),
    ('two_groups', 'insufficient_independent_merge_support'),
    ('dominant', 'insufficient_independent_merge_support'),
    ('higher', 'insufficient_independent_merge_support'),
    ('overlapping_groups', 'insufficient_independent_merge_support'),
    ('unplaced_vote', 'insufficient_independent_merge_support'),
    ('strict_profile', 'insufficient_independent_merge_support'),
    ('lost_junction', 'insufficient_independent_merge_support'),
    ('only_tied_projections', 'missing_verified_join'), ('weak_tied_projection', 'missing_verified_join'),
    ('ambiguous_projection', 'conflicting_projection_query'), ('opposing', 'separate_donor_homologues'),
    ('third_claim', 'conflicting_projection_query'), ('mismatch', 'conflicting_projection_query'),
    ('third_duplicate', 'ambiguous_protein_hit'), ('third_bed', 'ambiguous_protein_hit'),
    ('shared_bridge', 'ambiguous_protein_hit'), ('shared_fragment', 'ambiguous_protein_hit'),
    ('better_raw', 'ambiguous_protein_hit'), ('displaced', 'ambiguous_protein_hit'),
    ('other_donor', 'ambiguous_protein_hit'),
    ('fragment_only', 'rival_fragment_assignment'), ('third_fragment', 'rival_fragment_assignment'),
    ('discordant_best', 'rival_fragment_assignment'), ('missing_part', 'insufficient_paired_homology'),
    ('overlap', 'overlapping_or_unordered_fragments'), ('copy_overlap', 'overlapping_or_unordered_fragments'),
])
def test_sequence_merge_copy_abstention(tmp_path, case, expected):
    # The third copy fails QC but still competes on the original agreement route.
    audit, tied = _check_copy_abstention(tmp_path, case, expected, _merge_copy_rows)
    assert 'concordant_fusion_copies' not in audit
    if expected == 'supported_merge' and case != 'below_tie':
        assert audit['forward_copy_ties'] == {d: ['alt', 'extra', 'main'] for d in tied}


def _sequence_merge_fixture(case):
    from workflow.tests.test_protein_evidence import evidence

    splits = refinement.refinement_native_splits
    first, second = 'M' + 'A' * 99, 'M' + 'K' * 99
    joined = first + second
    cds = [[0, 300, 0], [400, 703, 0]]
    originals = [{'source_gene_id': gene, 'source_transcript_id': gene + '.1', 'blocks': [block],
                  'quality': {'valid_orf': True, 'has_start': True, 'has_stop': True}}
                 for gene, block in zip('ab', ([0, 303, 0], cds[1]), strict=True)]
    path = {'seqid': 'c', 'strand': '+', 'cds': cds}
    review = {**path, 'owner_overlap': [{'gene_id': g} for g in 'ab'], 'oriongeno_transcripts': ['native.1']}
    fusion = evidence('F' if case != 'no_hog' else None, 'X' if case != 'no_swiss' else None)
    products = [evidence('A', 'Y'), evidence('B', 'Z')] if case == 'separate_products' else [evidence(), evidence()]
    if case == 'te':
        products[0]['swissprot']['partial_te_homology'] = True
    decision = {'reason': 'merge_not_applied', 'protein_evidence': splits.protein_policy.architecture(fusion, products)}
    candidate = {'protein': joined, 'sequence_only': True, 'review': review, 'decision': decision,
                 'checked': path, 'protect_rna_paths': originals, 'sequence_claims': {},
                 'windows': {'a': set(range(100)), 'b': set(range(100, 200))},
                 'source_fragments': [('a', first, set(range(100))), ('b', second, set(range(100)))]}
    proposals = {'join': candidate}
    params = {**refinement.DEFAULTS, 'min_support': 4 if case in ('higher', 'higher_pass') else 2}
    voters = ['d1', 'd2', 'd3', 'd4', 'd5']
    tied = ['d0', 'd6'] if case in ('multiple', 'only_tied_projections') else ['d0']
    groups = [voters[:2], voters[2:4], voters[4:]]
    if case == 'dominant':
        groups = [voters[:3], voters[3:4], voters[4:]]
    elif case == 'higher_pass':
        groups = [[d] for d in voters]
    elif case == 'two_groups':
        voters.append('d6')
        groups = [voters[:3], voters[3:]]
    elif case == 'below_tie':
        groups = [voters[:3], voters[3:] + tied]
    elif case == 'overlapping_groups':
        groups.append(['d1'])
    elif case == 'unplaced_vote':
        groups = [[d] for d in voters[:-1]]
    if case == 'strict_profile':
        params['minimum_identity'] = .8
    if case == 'bridge_profile':
        params['minimum_coverage'] = .96
    if case in ('only_tied_projections', 'weak_tied_projection', 'mismatch', 'ambiguous_projection'):
        review['oriongeno_transcripts'] = []
        review['projection_support'] = [{'donor': d, 'query': 'alt' if case == 'mismatch' else 'main',
                                         'coverage': 1., 'identity': 1.,
                                         'ambiguous_projection': case == 'ambiguous_projection'}
                                        for d in tied + ['unpaired']]
    if case == 'third_claim':
        candidate['sequence_claims']['d0', 'extra'] = 'conflicting_projection_query'

    donors = voters + tied + ['unpaired']
    levels = [[group] for group in groups] + ([[tied]] if case != 'below_tie' else [])
    panel = {'donors': {'target': donors}, 'sister_clades': {'target': levels}}
    return proposals, panel, params, voters, tied, groups


def _check_copy_abstention(tmp_path, case, expected, make_rows):
    proposals, panel, params, voters, tied, groups = _sequence_merge_fixture(case)
    rows = make_rows(case, proposals, voters, tied)
    record, support = _recount_in_both_orders(tmp_path, case, proposals, panel, params, rows)
    if expected == 'supported_merge':
        audit = record['fallback']
        assert audit['reason'] == expected
        if case == 'below_tie':
            assert 'forward_copy_ties' not in audit and len(support['join']) == 6
        else:
            assert [h['donor'] for h in support['join']] == audit['protein_donors'] == voters
            assert audit['support_groups'] == groups
            assert audit['votes_without_largest_group'] == (4 if case == 'higher_pass' else 3)
            assert audit['excluded_donors'] == {d: 'ambiguous_protein_hit' for d in tied}
    else:
        assert 'join' not in support and 'fallback' not in record
        audit = record['sequence_merge']
        if audit['reason'] == 'conflicting_donor_assignments':
            assert audit['excluded_donors']['d4' if case == 'other_donor' else 'd0'] == expected
        else:
            assert audit['reason'] == expected
        if expected == 'insufficient_independent_merge_support':
            assert audit['minimum_groups'] == 3 and set(tied).isdisjoint(audit['protein_donors'])
            remaining = {'higher': 3, 'two_groups': 3, 'overlapping_groups': 3, 'unplaced_vote': 4}
            assert audit['votes_without_largest_group'] == remaining.get(case, 2)
        if case == 'only_tied_projections':
            assert audit['reliable_projection_donors'] == ['unpaired']
    return audit, tied


def _rival_merge_query(proposals, *, fragment):
    protein = 'M' + 'V' * 199
    other = proposals['other'] = {'protein': protein, 'windows': {'x': set(range(200))},
                                  'review': {'owner_overlap': [{'gene_id': 'x'}]}}
    if fragment:
        protein = protein[:100]
        other['source_fragments'] = [('x', protein, set(range(100)))]
    return protein


def _merge_hit(protein, donor, query, score, *, offset=0, size=200, identity=100, trace=None):
    n = len(protein)
    return protein, (donor, query), (identity, 1, n, n, offset+1, offset+n, size, score, trace or n)


def _add_discordant_copies(rows, join, tied, case):
    joined = join['protein']
    (_, first, _), (_, second, _) = join['source_fragments']
    # By default each peptide has a different singleton winner. Only the
    # second peptide brings 'extra' into the union (189 < .95 * 200).
    scores = {'main': (200, 100, 100), 'alt': (190, 110, 100), 'extra': (189, 100, 110)}
    if case == 'two_copies':
        scores = {'main': (200, 100, 110), 'alt': (190, 110, 100)}
    if case == 'no_bridge_tie':
        scores['alt'] = (189, 110, 100)
    if case == 'equal_bridges':
        scores['alt'] = (200, 110, 100)
    if case in ('third_joined', 'weak_third_joined'):
        scores['main'] = (200, 100, 110)
        scores['extra'] = (190, 100, 100)
    if case in ('third_peptide', 'weak_third_peptide', 'no_disagreement'):
        scores['main'] = (200, 110 if case == 'no_disagreement' else 100, 110)
        scores['extra'] = (189, 100, 104.5)
    if case == 'displaced':
        scores['extra'] = (205, 100, 110)

    def add(donor, query, protein, score, **options):
        rows.append(_merge_hit(protein, donor, query, score, **options))

    for donor in tied:
        for query, (bridge, left, right) in scores.items():
            extra = query == 'extra'
            size = 223 if extra and case == 'short_bridge' else 200
            if not (extra and case == 'missing_bridge'):
                trace = {'junction': '99A-99-A1', 'window': 'A-1-A' * 11 + '178',
                         'bridge_profile': 'A-1-A' * 10 + '180'}.get(case) if extra else None
                weak = extra and case in ('weak_third_joined', 'displaced')
                add(donor, query, joined, bridge, size=size, trace=trace, identity=49 if weak else 100)
            if not (extra and case == 'missing_left'):
                add(donor, query, first, left, size=size, offset=100 if extra and case == 'reversed' else 0,
                    identity=79 if extra and case == 'strict_profile' else 100,
                    trace='A-1-A' * 11 + '78' if extra and case == 'weak_retained' else None)
            if case != 'missing_source' and not (case == 'missing_right' and query == 'alt'):
                offset = {'overlap': 90, 'reversed': 0}.get(case, 100) if extra else 100
                add(donor, query, second, right, size=size, offset=offset,
                    identity=49 if extra and case == 'weak_third_peptide' else 100)
        # Below every final cutoff, even when encountered first.
        add(donor, 'stale', joined, 185, identity=49)
        add(donor, 'stale', first, 104, identity=49)
        if case != 'missing_source':
            add(donor, 'stale', second, 104, identity=49)
    if case == 'opposing':
        add('d0', 'x', first, 80, size=100)
        add('d0', 'y', second, 80, size=100)


def _discordant_copy_rows(case, proposals, voters, tied):
    rows = _merge_copy_rows('near', proposals, voters, [])
    _add_discordant_copies(rows, proposals['join'], tied, case)
    if case in ('shared_bridge', 'shared_source'):
        rival = _rival_merge_query(proposals, fragment=case == 'shared_source')
        rows.append(_merge_hit(rival, 'd0', 'extra', 100, identity=49))
    return rows


def _merge_cases(outcomes):
    return [(case, expected) for expected, cases in outcomes.items() for case in cases]


@pytest.mark.parametrize(('case', 'expected'), _merge_cases({
    'supported_merge': ['two_copies', 'singletons', 'equal_bridges', 'third_joined', 'third_peptide', 'multiple'],
    'rival_fragment_assignment': [
        'no_disagreement', 'no_bridge_tie', 'weak_third_joined', 'weak_third_peptide',
        'missing_bridge', 'missing_source', 'missing_left', 'missing_right', 'weak_retained',
        'overlap', 'reversed', 'short_bridge', 'junction', 'window', 'bridge_profile', 'strict_profile',
    ],
    'ambiguous_protein_hit': ['displaced', 'third_duplicate', 'third_bed', 'shared_bridge', 'shared_source'],
    'conflicting_projection_query': ['mismatch', 'third_claim'],
    'separate_donor_homologues': ['opposing'],
    'missing_verified_join': ['only_tied_projections'],
    'missing_concordant_fusion_evidence': ['te', 'separate_products', 'no_hog', 'no_swiss'],
    'insufficient_independent_merge_support': ['two_groups', 'higher'],
}))
def test_sequence_merge_discordant_copy_abstention(tmp_path, case, expected):
    audit, tied = _check_copy_abstention(tmp_path, case, expected, _discordant_copy_rows)
    if expected == 'supported_merge':
        joined_ids = ['alt', 'extra', 'main'] if case == 'third_joined' else ['alt', 'main']
        assert audit['forward_copy_ties'] == {d: joined_ids for d in tied}
    if expected in ('supported_merge', 'missing_verified_join', 'insufficient_independent_merge_support'):
        copies = ['alt', 'main'] if case == 'two_copies' else ['alt', 'extra', 'main']
        assert audit['concordant_fusion_copies'] == {d: copies for d in tied}
        assert audit['minimum_groups'] == 3 and set(tied).isdisjoint(audit['protein_donors'])
        assert audit['reliable_projection_donors'] == (['unpaired'] if case == 'only_tied_projections' else [])
    else:
        assert 'concordant_fusion_copies' not in audit


def _project_merge(join, donors):
    join['review'].update(oriongeno_transcripts=[], projection_support=[
        {'donor': d, 'query': 'main', 'identity': 1., 'coverage': 1.} for d in donors])


def _add_copy(rows, join, donor, query, scores, *, weak=None):
    """Scores are for the join, first peptide and second peptide. None omits a hit."""
    (_, first, _), (_, second, _) = join['source_fragments']
    for protein, offset, score in zip((join['protein'], first, second), (0, 0, 100), scores, strict=True):
        if score is not None:
            identity = 49 if protein == weak else 100
            rows.append(_merge_hit(protein, donor, query, score, offset=offset, identity=identity))


def _mixed_merge_rows(case, proposals, voters, *, mixed=True):
    join = proposals['join']
    rows = _merge_copy_rows('near', proposals, voters, [])
    joined = join['protein']
    (_, first, _), (_, second, _) = join['source_fragments']
    # Eight discordant copies, two agreeing copies and two with a tie only
    # on the second peptide. The locality test can isolate that last donor.
    ambiguous = ['rank1', 'rank2', 'rank3', 'agree', 'fragment'] if mixed else ['fragment']
    if mixed:
        _add_discordant_copies(rows, join, ['rank1', 'rank2'], 'singletons')
        _add_discordant_copies(rows, join, ['rank3'], 'two_copies')
        _add_copy(rows, join, 'agree', 'main', (100, 100, 100))
        weak = {'weak_agree_bridge': joined, 'weak_agree_peptide': first}.get(case)
        _add_copy(rows, join, 'agree', 'alt', (95, 97, 98), weak=weak)
        if case in ('outside', 'weak_outside'):
            _add_copy(rows, join, 'agree', 'third', (94, 95, 91), weak=second if case == 'weak_outside' else None)

    absent = case == 'no_joined_hits'
    _add_copy(rows, join, 'fragment', 'main', (None if absent else 100, 100, 100))
    scores = (None if absent or case == 'missing_join' else 93.1, None if case == 'missing_first' else 90.8, 96.4)
    weak = {'weak_join': joined, 'weak_first': first, 'weak_second': second}.get(case)
    _add_copy(rows, join, 'fragment', 'alt', scores, weak=weak)
    if case == 'fragment_claim':
        join['sequence_claims']['fragment', 'alt'] = 'conflicting_projection_query'
    if case == 'fragment_shared':
        # The competing target has only raw, below-QC peptide claims.
        rival = _rival_merge_query(proposals, fragment=True)
        for query, score in [('different', 100), ('alt', 95)]:
            rows.append(_merge_hit(rival, 'fragment', query, score, identity=49))
    return rows, ambiguous


@pytest.mark.parametrize(('case', 'expected'), _merge_cases({
    'supported_merge': ['mixed', 'outside'],
    'rival_fragment_assignment': [
        'weak_agree_bridge', 'weak_agree_peptide', 'weak_outside', 'weak_join', 'missing_join',
        'no_joined_hits', 'missing_first', 'weak_first', 'weak_second',
    ],
    'conflicting_projection_query': ['fragment_claim'],
    'ambiguous_protein_hit': ['fragment_shared', 'fragment_duplicate'],
    'missing_verified_join': ['fragment_projection'],
    'insufficient_independent_merge_support': ['fragment_vote'],
}))
def test_sequence_merge_mixed_copy_abstention(tmp_path, case, expected):
    proposals, panel, params, voters, _, _ = _sequence_merge_fixture('near')
    voters.extend(['d6', 'd7'])
    rows, ambiguous = _mixed_merge_rows(case, proposals, voters)
    groups = [voters[:3], voters[3:5], voters[5:]]
    panel['donors']['target'] = voters + ambiguous
    panel['sister_clades']['target'] = [[group] for group in groups + [ambiguous]]
    params['min_support'] = 5 if case == 'fragment_vote' else 4
    projected = ambiguous + ['d1']
    if case == 'fragment_projection':
        panel['donors']['target'].append('unpaired')
        projected = ['fragment', 'unpaired']
    _project_merge(proposals['join'], projected)
    record, support = _recount_in_both_orders(tmp_path, case, proposals, panel, params, rows)
    if expected == 'supported_merge':
        audit = record['fallback']
        assert [h['donor'] for h in support['join']] == voters
        assert record['support'] == support['join']
    else:
        assert 'join' not in support and 'fallback' not in record
        audit = record['sequence_merge']
        if audit['reason'] == 'conflicting_donor_assignments':
            donor = 'agree' if case in ('weak_agree_bridge', 'weak_agree_peptide', 'weak_outside') else 'fragment'
            assert audit['excluded_donors'][donor] == expected
            assert 'concordant_fusion_copies' not in audit
            return
    assert audit['reason'] == expected
    assert audit['protein_donors'] == voters and audit['support_groups'] == groups
    assert audit['votes_without_largest_group'] == 4 and audit['minimum_groups'] == 3
    assert audit['reliable_projection_donors'] == (['unpaired'] if case == 'fragment_projection' else ['d1'])
    assert audit['excluded_donors'] == {d: 'ambiguous_protein_hit' for d in ambiguous}
    assert audit['forward_copy_ties'] == {d: ['alt', 'main'] for d in ambiguous if d != 'fragment'}
    copies = {d: ['alt', 'main'] for d in ambiguous}
    copies['rank1'] = copies['rank2'] = ['alt', 'extra', 'main']
    if case == 'outside':
        copies['agree'].append('third')
    assert audit['concordant_fusion_copies'] == copies


@pytest.mark.parametrize('projected', [False, True])
def test_sequence_merge_tie_and_different_winner_in_distinct_donors(tmp_path, projected):
    proposals, panel, params, voters, _, _ = _sequence_merge_fixture('multiple')
    # Only d6 has a raw joined tie. In d0 the three singleton winners
    # disagree, so checking for individual query ties cannot exclude its projection.
    rows = _merge_copy_rows('near', proposals, voters, [])
    join = proposals['join']
    for query in ('main', 'alt'):
        _add_copy(rows, join, 'd6', query, (200, 100, 100))
    _add_discordant_copies(rows, join, ['d0'], 'no_bridge_tie')
    if projected:
        _project_merge(join, ['d0', 'unpaired'])
    record, support = _recount_in_both_orders(tmp_path, 'multiple', proposals, panel, params, rows)
    if projected:
        assert 'join' not in support
        audit = record['sequence_merge']
        assert audit['reason'] == 'missing_verified_join' and audit['reliable_projection_donors'] == ['unpaired']
    else:
        assert [h['donor'] for h in support['join']] == voters
        audit = record['fallback']
    assert audit['forward_copy_ties'] == {'d6': ['alt', 'main']}
    assert audit['concordant_fusion_copies'] == {'d0': ['alt', 'extra', 'main'], 'd6': ['alt', 'main']}


@pytest.mark.parametrize('mixed', [False, True])
def test_sequence_merge_copy_proof_stays_local_to_join(tmp_path, mixed):
    proposals, panel, params, voters, _, _ = _sequence_merge_fixture('near')
    rows, ambiguous = _mixed_merge_rows('mixed', proposals, voters, mixed=mixed)
    panel['donors']['target'] = voters + ambiguous
    panel['sister_clades']['target'][-1] = [ambiguous]

    # An agreement-only join retains its original success despite a weak
    # secondary and an inactive target's raw peptide claim on that copy.
    legacy = proposals['legacy'] = copy.deepcopy(proposals['join'])
    legacy['protein'] = 'G' * 100 + 'H' * 100
    legacy['source_fragments'] = [('a', 'G' * 100, set(range(100))), ('b', 'H' * 100, set(range(100)))]
    rows.extend((p, (d, 'legacy-' + q), fields) for p, (d, q), fields in
                _merge_copy_rows('weak_copy', {'join': legacy}, voters, ['fragment']))
    rival = _rival_merge_query(proposals, fragment=True)
    rows.append(_merge_hit(rival, 'fragment', 'legacy-alt', 100, identity=49))
    record, support = _recount_in_both_orders(tmp_path, 'mixed', proposals, panel, params, rows)
    assert [h['donor'] for h in support['legacy']] == voters
    if mixed:
        assert [h['donor'] for h in support['join']] == voters
    else:
        # A lone peptide tie cannot borrow the joined tie of another candidate.
        assert 'join' not in support
        assert record['sequence_merge']['excluded_donors']['fragment'] == 'rival_fragment_assignment'


@pytest.mark.parametrize('dispersed', [True, False])
def test_decision_scope_preserves_projected_split_adoption(complementary_projection, dispersed):
    from types import SimpleNamespace

    from workflow.tests.test_protein_evidence import evidence

    f = complementary_projection
    if dispersed:
        f.search.positions['d1']['x'] = ('x', 'other', '+', 10, 370)
    batches = []

    def compare(proteins):
        batches.append(set(proteins))
        return {p: evidence('F', 'X') if p == f.original['protein'] else evidence() for p in batches[-1]}

    f.search.protein_evidence = SimpleNamespace(search=compare, search_scope='full')
    full, = f.evaluate()
    genes = f.genes
    assert bool(genes) != dispersed
    assert full.pop('protein_evidence')['reason'] == 'intact_fusion_support'
    f.search.protein_evidence.search_scope = 'decision'
    decision, = f.evaluate()
    skipped = decision.pop('protein_evidence')
    assert skipped['reason'] == 'not_searched' and skipped['intact_fusion_hog'] is None
    assert decision == full and f.genes == genes
    assert batches == [{f.original['protein'], *f.proteins}]


def test_decision_scope_merge_routes_and_audits():
    from types import SimpleNamespace

    from workflow.tests.test_protein_evidence import CDS, PROTEINS, evidence

    batches = []

    def compare(proteins):
        batches.append(set(proteins))
        return {p: evidence() for p in batches[-1]}

    def assess(scope, flags):
        review = dict(candidate_id='merge', seqid='c', strand='+', cds=[[0, len(CDS[0]), 0]],
                      owner_overlap=[dict(gene_id=g) for g in 'ab'], cds_sha256=hashlib.sha256(CDS[0].encode()).hexdigest())
        checked = dict(review, problems=[], sequence=CDS[0])
        shape = refinement.coding_shape(review)
        originals = {'a': {'protein': PROTEINS[1]}, 'b': {'protein': PROTEINS[2]}}
        native = {shape: dict(review=review, checked=checked, **flags)} if flags else {}
        automatic = [] if native else [(review, checked)]
        records, decisions = {}, []
        refinement.assess_protein_alternatives(
            SimpleNamespace(search=compare, search_scope=scope), 'target', 1, {}, None, originals,
            {}, native, automatic, [], records, decisions)
        assert decisions == [records[shape]] and decisions[0]['reason'] == 'merge_not_applied'
        if flags.get('sequence_only'):
            assert native[shape]['decision'] is records[shape]
        return decisions[0]['protein_evidence']

    full = assess('full', {})
    for flags in ({}, {'verification_only': True}, {'sequence_claims': {}},
                  {'decision': {}, 'sequence_claims': {}, 'donor_shift': {}}):
        assert assess('decision', flags)['reason'] == 'not_searched'
    assert batches == [set(PROTEINS[:3])]
    for flags in ({'sequence_only': True}, {'decision': {}, 'sequence_claims': {}},
                  {'decision': {}, 'sequence_claims': {}, 'slide_shape': 'verifier'}):
        assert assess('decision', flags) == full
    assert batches == [set(PROTEINS[:3])] * 4


def test_protein_evidence_only_invalidates_effective_stage(tmp_path):
    from types import SimpleNamespace

    inputs, edges, _ = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    original = refinement.finalize(root, value)
    assert 'protein_evidence' not in json.loads((original / 'receipt.json').read_text())['key']
    session = SimpleNamespace(contract={'schema': 1}, check=lambda: None)
    panel = {'native_split_panel': {'donors': {'target': ['near', 'far']}}}
    assert refinement.effective_policy_key(panel, 'default', None) == {}
    assert refinement.effective_policy_key({}, 'default', session) == {'protein_evidence': session.contract}
    policy = refinement.effective_policy_key(panel, 'default', session)
    assert policy['short_pair_policy'] == {'route': refinement.refinement_protein_boundaries.SHORT_PAIR,
                                          'minimum_identity': .70, 'minimum_coverage': .90, 'exact_terminal_residues': 6}
    assert policy['protein_evidence'] == session.contract == {'schema': 1}
    assert policy['sequence_merge_policy'] == refinement.refinement_native_splits.SEQUENCE_MERGE_POLICY
    assert policy['sequence_merge_policy']['forward_tie_minimum_groups'] == 3
    assert policy['sequence_merge_policy']['withhold_largest_group'] is True
    assert policy['sequence_merge_policy']['discordant_top_ids'] == 'require_fusion_on_all_raw_near_best_copies'
    assert policy['sequence_merge_policy']['copy_proof_scope'] == 'all_ambiguous_donors_with_joined_tie_in_candidate'
    assert policy['fixed_donor_split_policy'] == {
        'route': refinement.refinement_protein_boundaries.FIXED_DONOR, 'minimum_groups': 2, 'minimum_identity': .50,
        'minimum_paired_coverage': .90, 'terminal_fraction': .05, 'terminal_limit': 10,
        'minimum_reverse_coverage': .80, 'minimum_window_coverage': .80,
        'forward_tie_minimum_groups': 3, 'withhold_largest_group': True}
    enabled = refinement.finalize(root, value, protein_evidence=session)
    assert json.loads((enabled / 'receipt.json').read_text())['key']['protein_evidence'] == session.contract
    assert all(refinement.inspect_stages(root, value, protein_evidence=session).values())
    session.contract = {'schema': 2}
    for option in (session, None):
        stages = refinement.inspect_stages(root, value, protein_evidence=option)
        assert [name for name, valid in stages.items() if not valid] == ['effective']
    session.contract = {'schema': 1, 'search_scope': 'decision'}
    refinement.finalize(root, value, protein_evidence=session)
    session.contract = {'schema': 1, 'search_scope': 'full'}
    stages = refinement.inspect_stages(root, value, protein_evidence=session)
    assert [name for name, valid in stages.items() if not valid] == ['effective']


@pytest.mark.parametrize('scope', ['full', 'decision'])
@pytest.mark.parametrize('case', [
    'flank_orientation', 'cross_block', 'reuse', 'no_busco', 'already_accepted', 'synonymous', 'noncanonical',
    'empty_window', 'cross_chr_touch', 'cross_chr_no_busco', 'cross_chr_wrong_strand', 'cross_chr_off_locus',
    'cross_chr_tied_bounds', 'cross_chr_internal', 'cross_chr_unexamined', 'cross_chr_bad_raw', 'cross_chr_projection',
    'cross_chr_rival', 'cross_chr_one_branch', 'cross_chr_low_coverage',
    'rival', 'third_partner', 'duplicate', 'unverified', 'bad_raw', 'internal', 'unlinked_internal', 'internal_gff', 'alias',
    'off_locus', 'wrong_order', 'wrong_strand', 'projection', 'copy', 'fusion', 'one_branch', 'minimum',
    'missing_reverse', 'fusion_hog', 'hog_only', 'te', 'competing', 'length', 'lower_score',
])
def test_busco_only_resolves_exclusive_peripheral_ambiguity(tmp_path, flanked_native_pair, monkeypatch, case, scope):
    from workflow.tests.test_refinement_split_busco import paired_files, pin

    f = flanked_native_pair
    n = refinement.refinement_native_splits
    busco = refinement.refinement_split_busco
    fixture = import_module('test_projected_refinement')
    first = 'ATGATG' + 'AAA' * 98 + 'GTTTAA'
    second = ('TTG' if case == 'noncanonical' else 'ATG') + 'TTT' * 99 + 'TAA'
    fused = first[:-6] + second
    genome = 'C' * 1000 + first + 'AC' * 70 + 'AG' + second
    a, b = [1000, 1000 + len(first), 0], [len(genome) - len(second), len(genome), 0]
    original = fixture.source_model('g', [[1000, a[1]-6, 0], b], fused, '+')
    loci = [dict(gene_id='target_g', candidates=[original])]
    monkeypatch.setattr(refinement, 'iter_loci', lambda *_: iter(loci))
    paths = [dict(seqid='c', strand='+', start=block[0], end=block[1], cds=[block],
                  native_gene_id=q, native_transcript_id=q + '.1') for q, block in [('x', a), ('y', b)]]
    if case == 'competing':
        paths.append(dict(paths[0], start=1003, cds=[[1003, a[1], 0]], native_gene_id='alt', native_transcript_id='alt.1'))
    other = dict(source_gene_id='other', strand='+', blocks=[[1340, 1400, 0]])
    ownership = fixture.ownership([original, other] if case == 'internal_gff' else [original])
    _, groups = n.native_paths_by_ownership(paths, ownership, include_merges=False)
    f.candidate.update(proteins=[str(fixture.Seq(s).translate())[:-1] for s in (first, second)],
                       source_protein=original['protein'])
    f.hits.clear()
    _combined_panel(f, monkeypatch, case)
    f.search.protein_evidence.search_scope = scope
    if case == 'te':
        scores = f.search.protein_evidence.search(f.candidate['proteins'])
        scores[original['protein']]['swissprot']['group'] = 'both'
    if case == 'competing':
        from workflow.tests.test_protein_evidence import evidence

        scores = f.search.protein_evidence.search(f.candidate['proteins'])
        scores[f.candidate['proteins'][0][1:]] = evidence()
    for donor in ('near', 'far', 'third'):
        for p, q in zip(f.candidate['proteins'], 'xy', strict=True):
            hit = f.alignment(p, donor, q)
            hit[1]['bounds'] = (0, len(p), len(p), 0, len(p), len(p))
            f.hits.append(hit)
    f.target.update(l=('l', 'c', '-', 20, 120), r=('r', 'c', '+', 2100, 2200),
                    target_g=('g', 'c', '+', 1000, len(genome)))
    pos = f.search.positions['third'] = dict(
        x=('x', 'd', '+', 10, 310), y=('y', 'd', '+', 12000, 12300),
        lo=('lo', 'd', '+', 0, 5), hi=('hi', 'd', '+', 13000, 13100),
        z=('z', 'd', '+', 11000, 11300))
    local = [('l', 'lo', 100), ('target_g', 'x', 100), ('target_g', 'y', '80L'), ('r', 'hi', 100)]
    blocks = [local]
    if case == 'cross_block':
        blocks.append([local[0], local.pop(2), local[-1]])
    if case.startswith('cross_chr') or case == 'empty_window':
        # The third chromosome brackets the target without assigning either product.
        pos.update(low=('low', 'f', '+', 0, 5), high=('high', 'f', '+', 14000, 14100))
        empty = [('l', 'low', 100), ('r', 'high', 100)]
        blocks.append(empty)
    if case.startswith('cross_chr'):
        # An inverted block independently brackets y. Its bounds do not apply to x.
        pos.update(y=('y', 'e', '-', 12000, 12300), lo2=('lo2', 'e', '-', 10, 20),
                   hi2=('hi2', 'e', '-', 13000, 13100))
        other_block = [('l', 'hi2', 100), local.pop(2), ('r', 'lo2', 100)]
        blocks.append(other_block)
        if case == 'cross_chr_wrong_strand':
            pos['y'] = ('y', 'e', '+', 12000, 12300)
        if case == 'cross_chr_off_locus':
            # y fits the unrelated empty window but lies outside its own.
            pos.update(lo2=('lo2', 'e', '-', 12400, 12500), low=('low', 'e', '-', 14000, 14100),
                       high=('high', 'e', '-', 0, 5))
        if case == 'cross_chr_tied_bounds':
            pos['lo3'] = ('lo3', 'e', '-', 12400, 12500)
            other_block.append(('r', 'lo3', 100))
        if case in ('cross_chr_internal', 'cross_chr_unexamined'):
            f.target['other'] = ('other', 'c', '+', 1340, 1400)
            if case == 'cross_chr_internal':
                pos['internal'] = ('internal', 'f', '+', 500, 800)
                empty.insert(1, ('other', 'internal', 100))
            else:
                blocks.append([('other', 'missing', 100)])
    if case in ('already_accepted', 'reuse'):
        f.target['l'] = ('l', 'c', '+', 20, 120)
    if case == 'reuse':
        f.target['u'] = ('u', 'c', '+', 0, 10)
        pos.update(up=('up', 'remote', '+', 0, 10), left=('left', 'remote', '+', 50, 80))
        blocks.append([('u', 'up', 100), ('l', 'left', 100)])
    if case in ('rival', 'cross_chr_rival'):
        blocks.append([('remote', 'y', 100)])
    if case == 'third_partner':
        blocks.append([('target_g', 'z', 100)])
    if case == 'duplicate':
        blocks.append([local[1]])
    if case in ('internal', 'unlinked_internal'):
        f.target['other'] = ('other', 'c', '+', 1100, 1200)
        if case == 'internal':
            local.insert(2, ('other', 'z', 100))
    if case == 'alias':
        f.target['g'] = f.target['target_g']
    if case == 'off_locus':
        pos['y'] = ('y', 'other', '+', 12000, 12300)
    if case == 'wrong_order':
        pos.update(x=('x', 'd', '+', 12000, 12300), y=('y', 'd', '+', 10, 310))
    if case == 'wrong_strand':
        pos['y'] = ('y', 'd', '-', 12000, 12300)
    if case == 'copy':
        f.hits.append(f.alignment(f.candidate['proteins'][1], 'third', 'z', 95, coverage=.2))
    if case in ('projection', 'cross_chr_projection'):
        monkeypatch.setattr(n, 'merge_projection_claims', lambda *a, **kw: {('third', 'y'): 'conflicting_projection_query'})
    if case == 'fusion':
        f.hits.append(f.alignment(original['protein'], 'third', 'fused'))
    if case in ('one_branch', 'cross_chr_one_branch'):
        f.panel['sister_clades']['target'] = [[['near', 'far'], ['third']]]
    if case == 'minimum':
        f.params['min_support'] = 3
    if case == 'missing_reverse':
        monkeypatch.setattr(n.boundaries, 'reverse_search', lambda *a, **kw: {})
    if case == 'length':
        f.params['min_cds_nt'] = len(first)
    links, raw = _anchor_data(*blocks, swap=True)
    if case in ('bad_raw', 'cross_chr_bad_raw'):
        raw = raw.replace(b'80L', b'80LL')
    f.blocks['third'] = n.scored_anchor_blocks(links, raw, swap=True)
    if case == 'unverified':
        f.blocks['third'] = list(f.blocks['third'])
    if case not in ('no_busco', 'cross_chr_no_busco'):
        product = first.replace('AAA', 'AAG', 1) if case == 'synonymous' else first
        regions = {'cross_chr_touch': ('0-302', '303-602'),
                   'cross_chr_low_coverage': ('0-2', '300-602')}.get(case, ('0-299', '300-602'))
        config = paired_files(tmp_path, species='target', owner='g', source='target_g', dna=fused,
                              products=(product, second), regions=regions)
        if case == 'lower_score':
            after = tmp_path / 'after.tsv'
            after.write_text(after.read_text().replace('\t44\t', '\t40\t'))
            pin(config, json.loads(config.read_text()))
        f.search.split_busco = busco.SplitBusco(config)
    selected = {'target_g': {'candidate_id': original['candidate_id']}}
    request = dict(sources={'target': dict(gff='unused', genetic_code=1)}, parameters=f.params)
    decisions = []
    genes, _, _, _, audit = refinement._prepare_reviewed_models(
        request, 'target', None, selected, donor_search=f.search, genome=fixture.Genome(genome),
        ownership=ownership, fission_groups=groups, fission_decisions=decisions)
    record, = [row for row in decisions if row['oriongeno_transcripts'] == ['x.1', 'y.1']]
    json.dumps(decisions)
    if case in ('no_busco', 'cross_chr_no_busco'):
        assert 'split_busco' not in record
        assert record['fallback']['protein_boundary']['excluded_donors']['third'] == 'rival_target_assignment'
    else:
        assert record['split_busco']['reason'] == {'synonymous': 'ordered_product_cds_mismatch',
                                                  'cross_chr_low_coverage': 'insufficient_source_marker_coverage',
                                                  'lower_score': 'lower_product_score'}.get(case, busco.SUPPORTED)
    if case in ('flank_orientation', 'cross_block', 'reuse', 'already_accepted', 'empty_window', 'cross_chr_touch'):
        assert record['reason'] == 'split_applied' and len(genes) == 2 and len(audit) == 1
        basis = refinement.protein_policy.SPLIT_BASIS if case == 'already_accepted' else busco.BASIS
        assert record['basis'] == audit[0]['basis'] == basis
        assert all(selected[g['gene_id']]['reason'] == basis for g in genes)
        assert {p['species'] for p in record['support']} == {'near', 'far'}
        assert all(p['first']['terminal_alignment'] and p['second']['reverse_hit'] for p in record['support'])
        fallback = record['fallback']
        assert fallback['excluded_donors'] == {'third': 'ambiguous_flanks'}
        pair = fallback['checked_pairs']['third']
        assert pair['same_source_links'] == [['target_g', 'x'], ['target_g', 'y']]
        assert 'pair_role' not in pair and 'reverse_hit' not in pair['second']
        if case != 'already_accepted':
            assert pair['busco_original_exclusion'] == 'rival_target_assignment'
        if case == 'cross_chr_touch':
            assert record['split_busco']['terminal_touch']['source_codon'] == 100
            assert pair['gap_bases'] is None and pair['relative_locus'] == 'ambiguous'
    else:
        assert not genes and not audit and record['reason'] != 'split_applied'
        if case == 'noncanonical':
            assert record['fallback']['reason'] == 'noncanonical_start_codon'
        if case == 'te':
            assert record['protein_evidence']['reason'] == 'te_support'
        if case == 'internal_gff':
            assert record['reason'] == 'conflicting_source_ownership'
        if case in ('projection', 'cross_chr_projection', 'copy'):
            assert record['fallback']['protein_boundary']['excluded_donors']['third'] == (
                'ambiguous_protein_hit' if case == 'copy' else 'conflicting_projection_query')
        elif case == 'cross_chr_one_branch':
            assert record['fallback']['protein_boundary']['reason'] == 'insufficient_independent_reciprocal_pairs'
        elif case.startswith('cross_chr'):
            assert record['fallback']['protein_boundary']['excluded_donors']['third'] == 'rival_target_assignment'
        if case in ('length', 'competing'):
            assert record['reason'] == ('short_complete_cds' if case == 'length' else 'competing_splits')


def test_split_busco_effective_receipt_and_cli(tmp_path, monkeypatch, capsys):
    from types import SimpleNamespace

    from workflow.tests.test_refinement_split_busco import paired_files

    inputs, edges, _ = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    config = paired_files(tmp_path, species='Species_target')
    value = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    session = SimpleNamespace(contract={'schema': 1}, check=lambda: None, counts={})
    monkeypatch.setattr(refinement.protein_policy, 'ProteinEvidence', lambda *args, **kwargs: session)
    parser = refinement.parser()

    def invoke(command, options):
        args = parser.parse_args([command, '--output', str(root), *options])
        with refinement.invocation_context():
            refinement._main(args)
        return capsys.readouterr().out

    protein = ['--protein-evidence', 'pins.json']
    paired = ['--split-busco', str(config)]
    with pytest.raises(ValueError, match='requires --protein-evidence'):
        invoke('run', paired)
    invoke('run', protein + paired)
    effective = root / 'effective' / 'receipt.json'
    key = json.loads(effective.read_text())['key']
    assert key['split_busco']['config_sha256'] == refinement.digest(config)
    assert key['protein_evidence'] == session.contract
    for command in ('status', 'qc'):
        assert all(json.loads(invoke(command, protein + paired))['stages'].values())
    assert not json.loads(invoke('status', protein))['stages']['effective']
    with pytest.raises(ValueError, match='effective'):
        invoke('qc', protein)
    config.write_text(config.read_text() + '\n')
    stages = json.loads(invoke('status', protein + paired))['stages']
    assert [k for k, v in stages.items() if not v] == ['effective']
    invoke('finalize', protein + paired)
    updated = json.loads(effective.read_text())['key']
    assert updated['dependencies'] == key['dependencies'] and updated['split_busco'] != key['split_busco']
    assert not refinement.inspect_stages(root, value, protein_evidence=session)['effective']
    previous = effective.read_bytes()
    hash_outputs = refinement.rescue.hash_outputs

    def mutate_after_hash(directory, **kwargs):
        hashes = hash_outputs(directory, **kwargs)
        if (directory / 'inputs.tsv').is_file():
            config.write_text(config.read_text() + '\n')
        return hashes

    config.write_text(config.read_text() + '\n')
    with monkeypatch.context() as patch:
        patch.setattr(refinement.rescue, 'hash_outputs', mutate_after_hash)
        with pytest.raises(OSError, match='changed'):
            invoke('finalize', protein + paired)
    assert effective.read_bytes() == previous
    (tmp_path / 'before.tsv').write_text('stale')
    for command in ('run', 'finalize', 'status', 'qc'):
        with pytest.raises(ValueError, match='hash mismatch'):
            invoke(command, protein + paired)


def test_analysis_gff_prunes_orphan_descendants_and_retains_other_owners():
    # The first block is removed entirely by the admission offset. Its
    # descendant precedes its parent, requiring transitive loss propagation.
    selected = ("##gff-version 3\n"
                "chr1\ts\tgene\t1\t20\t.\t+\t.\tID=g\n"
                "chr1\ts\tmRNA\t1\t20\t.\t+\t.\tID=t;Parent=g\n"
                "chr1\ts\tCDS\t1\t1\t.\t+\t1\tID=lost;Parent=t\n"
                "chr1\ts\tCDS\t12\t20\t.\t+\t0\tID=live;Parent=t\n"
                "chr1\ts\tmatch_part\t1\t1\t.\t+\t.\tID=grand;Parent=child\n"
                "chr1\ts\tmatch\t1\t1\t.\t+\t.\tID=child;Parent=lost\n"
                "chr1\ts\tmatch\t12\t15\t.\t+\t.\tID=kept;Parent=live,grand\n")
    candidate = dict(source_transcript_id='t', quality={'usable': True}, protein='MKK',
                     seqid='chr1', strand='+', blocks=[[11, 20, 0]])
    actual = refinement.analysis_gff_rows(selected, iter([candidate]))
    assert actual == ''.join(line.replace('live,grand', 'live') for line in selected.splitlines(True)
                             if not any('ID=' + lost in line for lost in ('lost', 'child', 'grand')))


@pytest.mark.parametrize('failed_role', ['species_genome', 'species_gff'])
def test_parallel_final_output_waits_for_writers_and_propagates_errors(tmp_path, monkeypatch, failed_role):
    inputs, edges, _ = tiny_inputs(tmp_path)
    root = tmp_path / 'run'
    plan = refinement.plan(root, inputs=inputs, edges=edges, mode='off')
    copy_file = refinement.copy_final_file
    write = refinement._write_gff

    def fail_copy(source, dest):
        if dest.parent.name == failed_role:
            raise OSError('failed genome writer')
        copy_file(source, dest)

    def fail_gff(path, text):
        if path.parent.name == failed_role:
            raise OSError('failed GFF writer')
        write(path, text)

    with monkeypatch.context() as patch:
        patch.setattr(refinement, 'copy_final_file', fail_copy)
        patch.setattr(refinement, '_write_gff', fail_gff)
        with pytest.raises(OSError, match='failed .* writer'):
            refinement.finalize(root, plan, cpus=3)
    assert not (root / 'effective' / 'receipt.json').exists()
    result = refinement.finalize(root, plan, cpus=3)
    files = json.loads((result / 'receipt.json').read_bytes())['files']
    assert all(hashlib.sha256((result / k).read_bytes()).hexdigest() == digest for k, digest in files.items())
