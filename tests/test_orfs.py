"""mitoweaver.orfs: ORFs of the mt graph called on graph windows, and the reads behind each (0.9.20; codex review fixes:
position-rule spelling, node coordinates, structure vs homology read support, search bounds)."""
import os
import shutil
import subprocess

import pytest

from mitoweaver import orfs as O
from mitoweaver.graph import spell


def _gfa(tmp_path, nodes, links, name='g.gfa'):
    p = tmp_path / name
    p.write_text(''.join(f'S\t{n}\t{s}\n' for n, s in nodes.items()) +
                 ''.join(f'L\t{a}\t{oa}\t{b}\t{ob}\t{ov}M\n' for a, oa, b, ob, ov in links))
    return str(p)


def _orf(codons, stop='TAA'):
    return 'ATG' + 'GCT' * codons + stop


def test_orf_length_threshold_and_the_three_stops():
    assert [len(p) for *_, p in O.orfs(_orf(68))] == []                  # 69 codons (ATG + 68): below 70
    assert [len(p) for *_, p in O.orfs(_orf(69))] == [70]
    assert [len(p) for *_, p in O.orfs(_orf(70))] == [71]
    for stop in ('TAA', 'TAG', 'TGA'):
        assert [(s, len(p)) for _, _, s, p in O.orfs('CC' + _orf(70, stop) + 'GG')] == [('+', 71)]
    assert list(O.orfs(_orf(80)[:-3] + 'GCC')) == []                       # no stop: not an ORF
    p = next(O.orfs('ATG' + 'GCT' * 40 + 'NNN' + 'GCT' * 40 + 'TAA'))[3]
    assert p[41] == 'X' and len(p) == 82                                   # N is read through as X


def test_internal_atg_is_not_a_separate_orf():
    seq = 'ATG' + 'GCT' * 10 + 'ATG' + 'GCT' * 80 + 'TAA'
    assert [len(p) for *_, p in O.orfs(seq)] == [92]


def test_both_strands_and_minimum_length():
    seq = 'CC' + _orf(75) + 'GG'
    assert [(a, b, s) for a, b, s, _ in O.orfs(seq)] == [(2, 2 + 231, '+')]
    assert [(a, b, s) for a, b, s, _ in O.orfs(O.rc(seq))] == [(2, 2 + 231, '-')]


def test_kd_max_is_the_best_19_residue_mean():
    assert O.kd_max('A' * 30) == 1.8
    assert O.kd_max('R' * 10 + 'I' * 19 + 'R' * 10) == 4.5
    assert O.kd_max('A' * 5) != O.kd_max('A' * 5)


def test_a_node_shorter_than_its_overlap_is_placed_by_position(tmp_path):
    """codex review: x+ -> y+ (overlap 3) -> z+ (overlap 1) spells AAAACCCGTTT (graph.spell), not AAAACCCGTTTT"""
    seq, links = O.read_gfa(_gfa(tmp_path, dict(x='AAAACCCGT', y='CG', z='GTTT'),
                                 [('x', '+', 'y', '+', 3), ('y', '+', 'z', '+', 1)]))
    w = O.windows(seq, links)
    text, pcs = w['x+>y+>z+']
    assert text == spell(['AAAACCCGT', 'CG', 'GTTT'], [3, 1]) == 'AAAACCCGTTT'
    assert [(n, ts, te) for n, _, ts, te, _ in pcs] == [('x', 0, 9), ('y', 6, 8), ('z', 7, 11)]


@pytest.mark.parametrize('oa,ob', [('+', '+'), ('+', '-'), ('-', '+'), ('-', '-')])
def test_an_orf_across_a_link_is_found_in_every_orientation(tmp_path, oa, ob):
    left, right = 'CCC' + 'ATG' + 'GCT' * 40, 'GCT' * 40 + 'TAA' + 'CCC'
    a = left if oa == '+' else O.rc(left)
    b = right if ob == '+' else O.rc(right)
    rows = O.call(_gfa(tmp_path, dict(m1=a, m2=b), [('m1', oa, 'm2', ob, 0)]))
    assert [r['nt'] for r in rows] == ['ATG' + 'GCT' * 80 + 'TAA']
    r = rows[0]
    assert r['spans_link'] == 1 and r['link_junctions'] in ('123-123', '120-120')
    assert {c.split(':')[0][:-1] for c in r['node_coords'].split(';')} == {'m1', 'm2'}


def test_overlap_and_junction_interval_in_orf_coordinates(tmp_path):
    shared = 'GCTGCTGCTG'                                  # 10 bp overlap
    m1 = 'CC' + 'ATG' + 'GCT' * 40 + shared
    m2 = shared + 'CT' + 'GCT' * 40 + 'TAA' + 'GG'
    rows = O.call(_gfa(tmp_path, dict(m1=m1, m2=m2), [('m1', '+', 'm2', '+', 10)]))
    r = next(x for x in rows if x['spans_link'])
    assert r['nt'] == 'ATG' + 'GCT' * 40 + shared + 'CT' + 'GCT' * 40 + 'TAA'
    assert O.parse_junctions(r['link_junctions']) == [(123, 133)]           # the overlap, in ORF coordinates
    assert r['node_coords'] == f'm1+:2-{len(m1)};m2+:0-{len(m2) - 2}'


def test_reverse_orientation_node_coordinates(tmp_path):
    orf = _orf(75)
    node = O.rc('GG' + orf + 'CC')                          # the ORF on the minus strand of m1
    rows = O.call(_gfa(tmp_path, dict(m1=node), []))
    assert rows[0]['strand'] == '-' and rows[0]['node_coords'] == f'm1+:2-{2 + len(orf)}'


def test_circle_origin_does_not_hide_an_orf(tmp_path):
    """an ORF across the origin of a one-node circle is found, and rotating the origin gives the same ORFs"""
    body = 'GG' + _orf(120) + 'GGAATTCC' * 40
    cut = 100
    circ_a = body
    circ_b = body[cut:] + body[:cut]                      # the ORF now crosses the self-link
    a = {r['nt'] for r in O.call(_gfa(tmp_path, dict(m1=circ_a), [('m1', '+', 'm1', '+', 0)], 'a.gfa'))}
    b = {r['nt'] for r in O.call(_gfa(tmp_path, dict(m1=circ_b), [('m1', '+', 'm1', '+', 0)], 'b.gfa'))}
    assert _orf(120) in a and _orf(120) in b


def test_search_bounds_are_counted(tmp_path):
    # a chain of 20 short nodes: paths stop at the depth limit before W bp
    nodes = {f'n{i}': 'ACGTAGCTAG' for i in range(20)}
    links = [(f'n{i}', '+', f'n{i + 1}', '+', 0) for i in range(19)]
    stats = {}
    seq, lk = O.read_gfa(_gfa(tmp_path, nodes, links))
    O.windows(seq, lk, stats=stats)
    assert stats['paths_cut_at_depth'] > 0
    # many branches: the path cap is hit
    nodes = dict(a='A' * 50, **{f'b{i}': 'C' * 5 + str(i % 4).translate(str.maketrans('0123', 'ACGT')) for i in range(10)})
    nodes.update({f'c{i}': 'G' * 6 for i in range(10)})
    links = [('a', '+', f'b{i}', '+', 0) for i in range(10)] + [(f'b{i}', '+', f'c{j}', '+', 0) for i in range(10) for j in range(10)]
    seq, lk = O.read_gfa(_gfa(tmp_path, nodes, links, 'h.gfa'))
    stats = {}
    O.windows(seq, lk, max_paths=20, stats=stats)
    assert stats['starts_path_capped'] >= 1


def _paf(read, orf, L, ts, te, cigar, m=None):
    al = te - ts
    return f'{read}\t9000\t0\t{al}\t+\t{orf}\t{L}\t{ts}\t{te}\t{m or al}\t{al}\t60\tcg:Z:{cigar}'


def test_structure_support_needs_the_whole_orf_aligned_without_big_indels():
    L = 1503
    paf = [_paf('exact', 'O1', L, 0, L, f'{L}M'),
           _paf('del60', 'O1', L, 0, L, '700M60D743M'),       # the normal variant lacking 60 bp (codex review)
           _paf('del5', 'O1', L, 0, L, '700M5D798M'),          # a small indel is a sequencing error
           _paf('short', 'O1', L, 0, 1300, '1300M')]           # 86 %
    hom, struct = O.read_hits(paf)
    assert hom['O1'] == {'exact', 'del60', 'del5'}
    assert struct['O1'] == {'exact', 'del5'}


def test_structure_support_needs_the_link_crossed():
    L = 300
    junction = {'O1': [(150, 160)]}
    paf = [_paf('across', 'O1', L, 0, L, '300M'),
           _paf('gap_at_link', 'O1', L, 0, L, '140M12D148M'),   # an indel at the link: another combination
           _paf('ins_far', 'O1', L, 0, L, '40M12I260M')]
    _, struct = O.read_hits(paf, junction)
    assert struct['O1'] == {'across'}


def test_read_support_counts_structure_reads_of_source_mt():
    rows = [dict(orf='O1'), dict(orf='O2')]
    sources = {f'm{i}': 'mt' for i in range(1000)}
    sources.update(n1='nuclear_flank', n2='nuclear_flank')
    struct = {'O1': {f'm{i}' for i in range(12)} | {'n1'}, 'O2': {'m1', 'm2', 'n1', 'n2'}}
    hom = {'O1': struct['O1'] | {'m900'}, 'O2': struct['O2']}
    assert O.support(rows, hom, struct, sources) == 1000
    r = rows[0]
    assert (r['reads_homologous'], r['reads_structure'], r['mt_reads_structure']) == (14, 13, 12)
    assert r['dose_per_1000_mt'] == 12.0 and r['read_supported'] == 1 and r['other_source_reads'] == 'nuclear_flank:1'
    assert rows[1]['read_supported'] == 0


@pytest.mark.skipif(not shutil.which('minimap2'), reason='minimap2 not on PATH')
def test_real_minimap2_deletion_variant_is_homologous_not_structure(tmp_path):
    import random
    random.seed(7)
    rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
    left, right = rnd(3000), rnd(3000)
    codons = ['GCT', 'GGA', 'CTG', 'AAG', 'TCC', 'CAG', 'GTT', 'ACC']
    orf = 'ATG' + ''.join(random.choice(codons) for _ in range(500)) + 'TAA'
    q = tmp_path / 'orfs.fa'
    q.write_text(f'>O1\n{orf}\n')
    variant = orf[:700] + orf[760:]
    reads = tmp_path / 'reads.fa'
    reads.write_text(''.join(f'>ok{i}\n{left + orf + right}\n' for i in range(3)) +
                     ''.join(f'>var{i}\n{left + variant + right}\n' for i in range(3)))
    hom, struct = O.read_hits(O.map_reads('minimap2', str(q), str(reads), 2, str(tmp_path / 'mm.log')))
    assert struct['O1'] == {'ok0', 'ok1', 'ok2'}
    assert {'var0', 'var1', 'var2'} <= hom['O1']                         # homologous, not this ORF


def test_map_reads_raises_on_minimap2_failure(tmp_path):
    fake = tmp_path / 'mm2'
    fake.write_text('#!/bin/sh\necho broken >&2\nexit 1\n')
    os.chmod(fake, 0o755)
    with pytest.raises(RuntimeError):
        list(O.map_reads(str(fake), 'q.fa', 'r.fa', 1, str(tmp_path / 'log')))
    assert 'broken' in (tmp_path / 'log').read_text()
