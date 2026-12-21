"""Bubble witnesses, observations and projections have separate, reproducible ledgers."""
import csv
import gzip
import json
import random
import shutil
import subprocess

import pytest

from mitoweaver import bubbles, graph, reference
from test_read_identity import native_builder


@pytest.fixture(scope='module')
def audited_build(native_builder, tmp_path_factory):
    root = tmp_path_factory.mktemp('bubble_audit')
    major = ''.join(random.Random(772).choices('ACGT', k=6000))
    weak = major[:2999] + next(c for c in 'ACGT' if c != major[2999]) + major[3000:]
    with open(root / 'reads.fa', 'w') as f:
        for i in range(120):
            sequence = weak if i < 50 else major
            if i % 2:
                sequence = graph.rc(sequence)
            read = f'm123_movie/{i % 50}/{i * 10}_{i * 10 + 6000}' if i != 119 else 'unrecognized-read'
            f.write(f'>{read}\n{sequence}\n')
    build = root / 'build'
    proc = subprocess.run([str(native_builder), '--reads', str(root / 'reads.fa'), '--out', str(build),
                           '--k', '21', '--no-hpc', '--lossless'], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return root, build


def test_native_and_reference_audit_are_byte_identical(audited_build):
    root, build = audited_build
    result = reference.run(build, audit=True)
    assert len(result['bubbles']) == 1 and len(result['carries']) == 50
    out = root / 'reference'; out.mkdir()
    reference.write_bubble_audit(result, out)
    for name in ['bubble_events.tsv', 'bubble_carries.tsv']:
        assert (out / name).read_bytes() == (build / 'lossless' / name).read_bytes()
    _, native_paths = graph.load(build)
    assert native_paths == {read: [None if n is None else (f'u{n[0]}', n[1]) for n in path]
                            for read, path in result['reads'].items()}
    # Requesting a trace must not change carry decisions or the resulting paths.
    assert result['reads'] == reference.run(build)['reads']


def test_observed_support_direction_zmw_conflicts_and_sequence(audited_build):
    root, build = audited_build
    destination = root / 'audit'
    summary = bubbles.export(build, destination)
    assert summary['events'] == summary['events_carried'] == 1
    assert summary['carry_spans'] == summary['changed_spans'] == summary['carried_read_ids'] == 50
    assert not summary['sequence_phase_evidence']
    b, = [json.loads(line) for line in (destination / 'events.jsonl').read_text().splitlines()]
    for feature in ['weak_first', 'weak_anchored', 'weak_exact']:
        assert {k: v for k, v in b['observed'][feature].items() if k != 'support_group'} == {'total': 50, '+': 25, '-': 25, 'both': 0}
    for feature in ['major_first', 'major_anchored', 'major_exact']:
        assert {k: v for k, v in b['observed'][feature].items() if k != 'support_group'} == {'total': 70, '+': 35, '-': 35, 'both': 0}
        assert b['zmw']['unknown_read_ids'][feature] == 1
        assert b['zmw']['support'][feature] == 50
    assert b['zmw']['conflicts'] == dict(first=50, anchored=50, exact=50)
    diff = b['sequence_difference']
    assert diff['status'] == 'available' and diff['weak_minus_major_bp'] == 0
    assert len(diff['weak_middle']) == len(diff['major_middle']) == 1
    assert not diff['identical']
    with open(destination / 'reads.tsv') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    names = {r['read_index']: r['read'] for r in rows}
    with gzip.open(destination / 'support_reads.tsv.gz', 'rt') as f:
        memberships = list(csv.DictReader(f, delimiter='\t'))
    with open(destination / 'support_groups.tsv') as f:
        sets = {r['support_group']: r['observation_set'] for r in csv.DictReader(f, delimiter='\t')}
    weak = {names[r['read_index']] for r in memberships if r['observation_set'] == sets[b['observed']['weak_exact']['support_group']]}
    major = {names[r['read_index']] for r in memberships if r['observation_set'] == sets[b['observed']['major_exact']['support_group']]}
    assert summary['support_groups'] == 6 and summary['observation_sets'] == 2
    assert len(memberships) == 120  # same exact membership across three definitions is stored once
    with open(destination / 'carries.tsv') as f:
        carried = {r['read'] for r in csv.DictReader(f, delimiter='\t')}
    assert len(carried) == 50 and carried == weak
    assert not carried & major  # projected major support is never observed major support
    unknown = [r for r in rows if r['zmw_status'] == 'unknown']
    assert unknown and all(r['read'] == 'unrecognized-read' and r['zmw'] == 'unknown' for r in unknown)
    schema = json.loads((destination / 'schema.json').read_text())
    assert set(bubbles.READ_FIELDS) == set(schema['read_fields'])
    assert set(bubbles.MEMBERSHIP_FIELDS) == set(schema['membership_fields'])
    assert set(summary) - {'directory'} == set(schema['summary_fields'])


def test_duplicate_observed_read_ids_reject_the_entire_audit(audited_build, tmp_path):
    _, build = audited_build
    copied = tmp_path / 'build'
    shutil.copytree(build, copied)
    paths = copied / 'read_paths.tsv'
    with open(paths, 'a') as f:
        f.write(paths.read_text().splitlines(keepends=True)[1])
    with pytest.raises(SystemExit, match='duplicate read ID'):
        bubbles.export(copied, tmp_path / 'audit')
    assert not (tmp_path / 'audit' / 'summary.json').exists()


def test_carry_trace_has_original_intervals_and_is_strand_symmetric():
    a = dict(event_id='a', fork=0, weak=2, merge=6, heavy=[4])
    b = dict(event_id='b', fork=6, weak=8, merge=12, heavy=[10])
    fwd = {(0, 2): [a], (6, 8): [b]}
    rev = {7: [a], 13: [b]}
    states = [0, 2, 6, 8, 12]
    lengths = {i: 50 for i in range(7)}
    trace = []
    assert reference.carry(states, fwd, rev, lengths, trace=trace) == [0, 4, 6, 10, 12]
    assert trace == [dict(event_id='a', direction='+', start=0, end=3, changed=1),
                     dict(event_id='b', direction='+', start=2, end=5, changed=1)]
    trace = []
    reverse = [x ^ 1 for x in reversed(states)]
    assert reference.carry(reverse, fwd, rev, lengths, trace=trace) == [13, 11, 7, 5, 1]
    assert trace == [dict(event_id='b', direction='-', start=0, end=3, changed=1),
                     dict(event_id='a', direction='-', start=2, end=5, changed=1)]


def test_observed_wh_hw_never_become_observed_hh():
    a = dict(event_id='a', fork=0, weak=2, merge=6, heavy=[4], weak_path=[0, 2, 6], major_path=[0, 4, 6])
    b = dict(event_id='b', fork=8, weak=10, merge=14, heavy=[12], weak_path=[8, 10, 14], major_path=[8, 12, 14])
    lengths = {i: 50 for i in range(8)}
    wh, hw = [0, 2, 6, 8, 12, 14], [0, 4, 6, 8, 10, 14]
    fwd, rev = {(0, 2): [a], (8, 10): [b]}, {7: [a], 15: [b]}
    observed = [wh] * 44 + [hw] * 27
    assert sum(p == [0, 4, 6, 8, 12, 14] for p in observed) == 0
    projected = [reference.carry(p, fwd, rev, lengths) for p in observed]
    assert all(p == [0, 4, 6, 8, 12, 14] for p in projected)
    assert bubbles._anchored(wh, 0, 1, a, lengths) == a['weak_path']
    assert bubbles._anchored(hw, 0, 1, a, lengths) == a['major_path']
    assert sum(bubbles._anchored(p, 0, 1, a, lengths) == a['weak_path'] for p in observed) == 44


def test_unknown_sequence_does_not_fabricate_an_allele():
    lengths = {0: 3, 1: 3}
    arc = {(0, 2): dict(ov=2, gap=0, ext='.')}
    metadata, sequence = bubbles._witness_sequence([0, 2], lengths, {0: 'AAC'}, arc)
    assert metadata['status'] == 'unknown' and sequence is None
    metadata, sequence = bubbles._witness_sequence([0, 2], lengths, {0: 'AAC', 2: 'TTG'}, arc)
    assert metadata['reason'] == 'inconsistent_representative_overlap' and sequence is None
    assert bubbles._sequence_difference(None, 'ACG')['status'] == 'unknown'


def test_shared_edges_and_anchor_containment_are_reported_as_relations():
    outer = dict(event_id='outer', fork=0, merge=10, weak_path=[0, 2, 4, 6, 8, 10], major_path=[0, 12, 10])
    inner = dict(event_id='inner', fork=2, merge=8, weak_path=[2, 4, 6, 8], major_path=[2, 14, 8])
    adjacent = dict(event_id='adjacent', fork=10, merge=20, weak_path=[10, 16, 20], major_path=[10, 18, 20])
    arcs = {(a, b): dict(arc_id=f'{a}-{b}') for e in [outer, inner, adjacent]
            for key in ['weak_path', 'major_path'] for a, b in zip(e[key], e[key][1:])}
    relations = list(bubbles._relations([outer, inner, adjacent], arcs))
    assert any(r['kind'] == 'shared_arc' and r['event_ids'] == ['inner', 'outer'] for r in relations)
    assert any(r['kind'] == 'anchors_inside_witness' and 'inner' in r['inner_event_ids']
               and dict(event_id='outer', branch='weak') in r['outer_witnesses'] and r['self_pairs_excluded'] for r in relations)
    assert any(r['kind'] == 'shared_anchor' and r['event_ids'] == ['adjacent', 'outer'] for r in relations)


@pytest.mark.parametrize('read,wanted', [('m00001_200101_010101/12345/0_22755', 'm00001_200101_010101/12345'),
                                      ('m00002_200102_020202/67890/ccs', 'm00002_200102_020202/67890'),
                                      ('ordinary/123/0_10', None), ('m123/abc/ccs', None), ('unknown', None)])
def test_zmw_recognition_is_explicit(read, wanted):
    assert bubbles._zmw(read) == wanted
