"""Strand, GFF phase and translation controls on verified CDS intervals."""

from copy import deepcopy

import pytest
from Bio.Seq import Seq

from workflow.support import refinement_split_exons as pilot
from workflow.tests.test_refinement_split_exons import models


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('gap', [1, 2, 3, 4])
def test_splice_needs_two_distinct_dinucleotides(strand, gap):
    source, products, bridge = models(strand)
    donors = deepcopy(products)
    donors[0]['cds'][1] = [400+gap, 439+gap, 0] if strand == '+' else [1561-gap, 1600-gap, 0]
    result = pilot.score_split_exons(source, products, bridge, donors)
    first = result['first']
    assert first['matched'] is first['junction_conserved'] is (gap == 4)
    assert first['reason'] == ('invalid_splice' if gap < 4 else 'conserved_terminal_exon')
    assert result['second']['matched']


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('remainder', [0, 1, 2])
def test_complete_residues_exclude_stop_and_shared_codon(strand, remainder):
    source, products, bridge = models(strand, remainder)
    donors = models('-' if strand == '+' else '+', remainder)[1]
    score = pilot.score_split_exons(source, products, bridge, donors)
    for part, bounds in [('first', [100 + bool(remainder), 112]), ('second', [0, 12])]:
        row = score[part]
        assert row['matched'] and row['phase'] == -remainder % 3
        assert row['junction_conserved'] and row['ungapped_context']
        assert row['novel_interval'] == row['donor_interval'] == bounds
        assert row['aligned_residues'] == row['identical_residues'] == bounds[1]-bounds[0]
        assert row['identical_context'] == 6 + bool(remainder)


@pytest.mark.parametrize('remainder', [0, 1, 2])
def test_homologous_cuts_survive_unequal_ends_without_strict_match(remainder):
    source, products, bridge = models('-', remainder)
    a, b = models('+', remainder)[1]
    a['protein'] = a['protein'][:-2]
    a['cds'][-1][1] -= 6
    b['protein'] = 'MPQ' + b['protein'][1:]
    b['cds'][0][0] -= 6
    result = pilot.score_split_exons(source, products, bridge, [a, b])
    for part, mapped in [('first', 10 - bool(remainder)), ('second', 12)]:
        row = result[part]
        assert row['junction_conserved'] and row['ungapped_context']
        assert row['aligned_residues'] == row['identical_residues'] == mapped
        assert not row['matched'] and row['reason'] == 'junction_position_mismatch'


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('remainder', [0, 1, 2])
def test_context_free_alternative_source_and_donor_starts(strand, remainder):
    source, products, bridge = models(strand, remainder)
    donors = deepcopy(products)
    # The source starts one codon upstream of the first native ATG.
    if strand == '+':
        source['cds'][0][0] -= 3
    else:
        source['cds'][0][1] += 3
    source['protein'] = str(Seq('TTG').translate(table=1)) + source['protein']
    donors[1].update(genetic_code=11, protein=str(Seq('GTG').translate(table=11)) + donors[1]['protein'][1:])
    rows = pilot.score_split_exons(source, products, bridge, donors)
    assert all(row['matched'] and row['junction_conserved'] for row in rows.values())
    assert rows['second']['aligned_residues'] == 12 and rows['second']['identical_residues'] == 11

    donors[1]['genetic_code'] = 1  # GTG is not an initiator in this code.
    rows = pilot.score_split_exons(source, products, bridge, donors)
    assert rows['first']['matched'] and not rows['second']['matched']
    assert rows['second']['reason'] == 'invalid_protein_or_start'


@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('code', [1, 11])
def test_standard_code_native_start_veto_preserves_measurements(strand, code):
    source, products, bridge = models(strand)
    source['genetic_code'] = code
    products[1]['protein'] = str(Seq('TTG').translate(table=code)) + products[1]['protein'][1:]
    donors = [dict(p, genetic_code=code) for p in products]
    row = pilot.score_split_exons(source, products, bridge, donors)['second']
    assert row['junction_conserved'] and row['identical_residues'] == 12
    assert row['matched'] is (code == 11)
    assert row['reason'] == ('noncanonical_start_codon' if code == 1 else 'conserved_terminal_exon')
