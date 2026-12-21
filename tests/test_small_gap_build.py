"""Small fixed-k gap graphs retain distinct-read and source-evidence requirements."""
import csv
import json
import math
import random
import shlex
import subprocess

import pytest

from mitoweaver import extend, graph, reference
from test_read_identity import native_builder


@pytest.mark.parametrize('n', [1, 2, 3, 48, 56, 99])
def test_small_fixed_k_matches_reference_without_inventing_support(native_builder, tmp_path, n):
    seq = ''.join(random.Random(729).choices('ACGT', k=2400))
    reads, build = tmp_path / 'reads.fa', tmp_path / 'build'
    reads.write_text(''.join(f'>r{i}\n{seq if i % 2 == 0 else graph.rc(seq)}\n' for i in range(n)))
    result = subprocess.run([str(native_builder), '--reads', str(reads), '--out', str(build), '--k', '21', '--lossless'],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    g, paths = graph.load(build)
    res = reference.run(build, audit=True)
    assert paths == {r: [None if p is None else (f'u{p[0]}', p[1]) for p in path] for r, path in res['reads'].items()}
    with open(build / 'lossless' / 'node_states.tsv') as f:
        nodes = [(int(r['length']), list(map(int, r['states'].split(',')))) for r in csv.DictReader(f, delimiter='\t')]
    assert nodes == list(zip(res['lens'], res['nodes']))
    if n < reference.MIN_READS:
        assert not g.seq and not nodes and all(not p for p in paths.values())
    else:
        assert g.seq and all(paths.values())
        for name in ['unitig_landmarks.tsv', 'arcs.tsv']:
            with open(build / name) as f:
                support = {int(r['reads']) for r in csv.DictReader(f, delimiter='\t')}
            assert support == {n}  # reverse reads remain independent original IDs


@pytest.mark.parametrize('n', [0, 1, 99])
def test_auto_k_keeps_its_100_read_requirement(native_builder, tmp_path, n):
    reads = tmp_path / 'reads.fa'
    reads.write_text(''.join(f'>r{i}\nACGT\n' for i in range(n)))
    result = subprocess.run([str(native_builder), '--reads', str(reads), '--out', str(tmp_path / 'build')],
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert ('at least one read' if n == 0 else 'automatic k selection needs at least 100 reads') in result.stderr


@pytest.mark.parametrize('data,error', [('', 'at least one read'), ('>x\nACGT\n>x\nACGT\n', 'duplicate read ID')])
def test_fixed_k_still_rejects_empty_or_duplicate_inputs(native_builder, tmp_path, data, error):
    reads = tmp_path / 'reads.fa'; reads.write_text(data)
    result = subprocess.run([str(native_builder), '--reads', str(reads), '--out', str(tmp_path / 'build'), '--k', '21'],
                            capture_output=True, text=True)
    assert result.returncode == 2 and error in result.stderr


@pytest.mark.parametrize('left', [10, 100])
def test_coordinate_tails_do_not_prove_500_explained_bases(left):
    intervals = [(500 - left, 500), (1500, 1600), (2000, 2100)]
    e = extend._gap_evidence(2500, intervals)
    assert e['large_gaps'] == 1 and e['gap_start'] == 500 and e['gap_end'] == 1500
    assert e['left_good_bp'] == left and e['right_good_bp'] == 200
    assert not e['accepted'] and e['reason'] == 'insufficient_explained_flank'
    r = extend._gap_evidence(2500, [(2500 - b, 2500 - a) for a, b in intervals])
    assert not r['accepted'] and r['left_good_bp'] == 200 and r['right_good_bp'] == left


def test_actual_flank_union_neither_double_counts_nor_requires_contiguity():
    e = extend._gap_evidence(2200, [(0, 300), (200, 499), (1500, 2200)])
    assert e['left_good_bp'] == 499 and not e['accepted']
    e = extend._gap_evidence(2350, [(0, 250), (400, 650), (1700, 1950), (2100, 2350)])
    assert e['accepted'] and e['left_good_bp'] == e['right_good_bp'] == 500
    assert (e['gap_start'], e['gap_end']) == (650, 1700)
    e = extend._gap_evidence(2000, [(-100, 600), (1600, 2200)])
    assert e['right_good_bp'] == 400 and not e['accepted']  # clip to the actual read


@pytest.mark.parametrize('depth', [None, 0, -1, math.nan, math.inf, -math.inf])
def test_unknown_or_invalid_nuclear_depth_never_launches_mapping(tmp_path, monkeypatch, depth):
    monkeypatch.setattr(extend.source, '_paf', lambda *a: pytest.fail('invalid depth must not map'))
    accepted, rows, info = extend.new_sequence('missing.fa', set(), 'mt', 'pt', 'nuc', depth,
                                              str(tmp_path), 'missing-builder', 51, 'missing-mapper', 1)
    assert not accepted and not rows and info['status'] == 'skipped'
    assert info['reason'] == ('unknown_nuclear_depth' if depth is None else 'invalid_nuclear_depth')


@pytest.fixture
def gap_case(tmp_path, monkeypatch):
    sequence = ''.join(random.Random(765).choices('ACGT', k=3600))
    reads = tmp_path / 'reads.fa'
    def write_reads(n=48, replacement=None):
        seq = replacement or sequence
        reads.write_text(''.join(f'>r{i}\n{seq if i % 2 == 0 else graph.rc(seq)}\n' for i in range(n)))
        return {f'r{i}' for i in range(n)}
    case = dict(reads=reads, sequence=sequence, keep=write_reads(), write_reads=write_reads,
                copies=0, pt=False, mt=False, cover_calls=0, node_depth=48, intervals=[(0, 600), (3000, 3600)])
    def paf(cmd):
        return [dict(q=r, good=case['intervals']) for r in sorted(case['keep'])]
    def copies(fa, *args):
        return {n: case['copies'] for n, s in extend.source._fasta(fa)}
    def cover(fa, ref, *args):
        case['cover_calls'] += 1
        return {n: set(range(len(s))) if case[ref] else set() for n, s in extend.source._fasta(fa)}
    monkeypatch.setattr(extend.source, '_paf', paf)
    monkeypatch.setattr(extend, '_copies', copies)
    monkeypatch.setattr(extend, '_good_cover', cover)
    monkeypatch.setattr(extend, '_node_depth', lambda nodes, reads, mm, th, lengths: {n: case['node_depth'] for n in lengths})
    def run(binary, depth=20, k=21):
        return extend.new_sequence(str(reads), case['keep'], 'mt', 'pt', 'nuc', depth,
                                   str(tmp_path / 'extension'), str(binary), k, 'fake-mapper', 1)
    case['run'] = run
    return case


def test_48_read_extension_reaches_builder_and_keeps_all_source_exclusions(native_builder, gap_case):
    accepted, rows, info = gap_case['run'](native_builder)
    assert accepted and rows and info['one_gap_reads'] == 48 and info['status'] == 'completed'
    assert all(r['accepted'] and r['reads'] == 48 and r['reason'] == 'accepted' for r in rows)
    with open(info['gap_read_ledger']) as f:
        evidence = list(csv.DictReader(f, delimiter='\t'))
    assert len(evidence) == 48 and all(r['left_good_bp'] == r['right_good_bp'] == '600' for r in evidence)
    gap_case.update(copies=2, pt=True, mt=True)
    accepted, rows, info = gap_case['run'](native_builder)
    assert not accepted and info['build_cache_status'] == 'reused'
    assert all(r['nuclear_bound'] == extend.nuclear_bound(60) and
               r['join_bound'] == extend.nuclear_bound(60 * r['span_fraction']) and
               {'depth_within_nuclear_copies', 'plastid_explained', 'already_mt_explained'} <= set(r['reason'].split(';'))
               for r in rows)


def test_gap_support_floor_and_true_flanks_precede_construction(native_builder, gap_case):
    # 48 one-gap reads of 3.6 kb: copies at depth D give D x span_fraction(MIN_NEW) reads joining even the shortest gap
    accepted, rows, info = gap_case['run'](native_builder, depth=200)
    assert not accepted and not rows and info['reason'] == 'insufficient_possible_source_support'
    assert 48 <= extend.nuclear_bound(200 * info['gate_span_fraction'])
    gap_case['intervals'] = [(500, 600), (3000, 3600)]
    accepted, rows, info = gap_case['run'](native_builder)
    assert not accepted and not rows and info['one_gap_reads'] == 0
    assert gap_case['cover_calls'] == 0


def test_empty_supported_graph_does_not_map_empty_fasta(native_builder, gap_case):
    gap_case['keep'] = gap_case['write_reads'](2)
    accepted, rows, info = gap_case['run'](native_builder, depth=0.01)        # 2 reads > nuclear_bound(0.01) = 1
    assert not accepted and not rows and info['reason'] == 'empty_supported_graph'
    assert gap_case['cover_calls'] == 0


def test_local_gap_input_does_not_silently_merge_duplicate_read_ids(native_builder, gap_case):
    with open(gap_case['reads'], 'a') as f:
        f.write('>r0\n' + gap_case['sequence'] + '\n')
    with pytest.raises(ValueError, match='duplicate read ID'):
        gap_case['run'](native_builder)


def test_gap_cache_matches_exact_content_k_binary_and_complete_products(native_builder, gap_case, tmp_path, monkeypatch):
    # A tiny executable wrapper makes changing binary content safe and still runs real native builds.
    binary = tmp_path / 'build-wrapper'
    binary.write_text('#!/bin/sh\nexec ' + shlex.quote(str(native_builder)) + ' "$@"\n')
    binary.chmod(0o755)
    original_run, launches = subprocess.run, []
    def run(cmd, **kw):
        launches.append(cmd)
        return original_run(cmd, **kw)
    monkeypatch.setattr(extend.subprocess, 'run', run)
    assert gap_case['run'](binary)[2]['build_cache_status'] == 'rebuilt'
    assert gap_case['run'](binary)[2]['build_cache_status'] == 'reused'
    assert len(launches) == 1
    seq = gap_case['sequence']
    changed = seq[:1200] + next(c for c in 'ACGT' if c != seq[1200]) + seq[1201:]
    gap_case['keep'] = gap_case['write_reads'](replacement=changed)
    assert gap_case['run'](binary)[2]['build_cache_status'] == 'rebuilt'
    assert gap_case['run'](binary, k=23)[2]['build_cache_status'] == 'rebuilt'
    with open(binary, 'a') as f:
        f.write('# binary content changed\n')
    assert gap_case['run'](binary, k=23)[2]['build_cache_status'] == 'rebuilt'
    with open(tmp_path / 'extension/build/lossless/graph.gfa', 'a') as f:
        f.write('H\tVN:Z:1.0\n')
    assert gap_case['run'](binary, k=23)[2]['build_cache_status'] == 'rebuilt'
    assert len(launches) == 5
    key = tmp_path / 'extension/gap_build.json'
    key.write_text('[]')
    assert gap_case['run'](binary, k=23)[2]['build_cache_status'] == 'rebuilt'
    assert len(launches) == 6
    prior = key.read_bytes()
    def failed(*a, **kw):
        raise subprocess.CalledProcessError(2, a[0])
    monkeypatch.setattr(extend.subprocess, 'run', failed)
    with pytest.raises(subprocess.CalledProcessError):
        gap_case['run'](binary, k=25)
    assert key.read_bytes() == prior  # a failed rebuild never certifies old products as current


def test_a_node_already_in_the_reference_is_not_added_again(native_builder, gap_case, tmp_path, monkeypatch):
    # library A / library B: minimap2 missed a 113 / 166 bp node already added, and the next round added it again
    accepted, rows, info = gap_case['run'](native_builder)
    assert accepted
    monkeypatch.chdir(tmp_path)
    with open('mt', 'w') as f:
        for n, q in accepted.items():
            f.write(f'>extend1_{n}\n{q[::-1].translate(str.maketrans("ACGT", "TGCA"))}\n')
    accepted, rows, info = gap_case['run'](native_builder)
    assert not accepted and all('already_mt_explained' in r['reason'] for r in rows)


def test_counts_above_c_but_within_c_plus_1_copies_are_not_told_apart(native_builder, gap_case):
    # library C: an 8 kb mt stretch at 2.3 x D with 1 nuclear copy: a merged second copy would give as much
    gap_case.update(copies=1, node_depth=48)
    accepted, rows, info = gap_case['run'](native_builder, depth=20)   # bound(20) = 35 < 48 <= bound(40) = 61
    assert not accepted and all(r['reason'] == 'nuclear_or_minor_mt' for r in rows)
    accepted, rows, info = gap_case['run'](native_builder, depth=10)   # 48 > bound(20) = 35
    assert accepted


def test_a_node_no_read_aligns_to_is_judged_by_its_joining_reads(native_builder, gap_case, monkeypatch):
    # minimap2 gives no alignment to a node of <= ~250 bp; its depth is unmeasured, not 0
    monkeypatch.setattr(extend, '_node_depth', lambda nodes, reads, mm, th, lengths: {n: None for n in lengths})
    accepted, rows, info = gap_case['run'](native_builder)
    assert accepted and all(r['depth'] == 'NA' for r in rows)


def test_a_long_node_is_judged_by_the_reads_that_can_span_it():
    # fewer reads span a longer node: joining reads are held against copies x D x span_fraction, not copies x D
    lengths = [15000] * 100
    assert extend.span_fraction(1000, lengths) == (15000 - 2000) / 15000
    assert extend.span_fraction(20000, lengths) == 0.0
    span = extend.span_fraction(7361, [17000] * 100)          # ~0.51
    row = dict(node='u', reads='40', depth='215', nuclear_copies='0', reason='accepted', accepted='True',
               span_fraction=str(span))
    assert extend.nuclear_bound(26.5) >= 40 > extend.nuclear_bound(26.5 * span)   # unscaled it would be held back
    assert extend.accepted_at(dict(status='completed', one_gap_reads=500), [row], 26.5) == {'u'}
    assert extend.depth_at_bound(10, 0) == float('inf')
