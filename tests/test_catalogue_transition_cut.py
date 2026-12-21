import collections
import copy

import pytest

from mitoweaver import catalogue_contexts as contexts, catalogue_diagnostics as diagnostics
from mitoweaver import catalogue_transition_cut as cut, catalogue_transition_use as reuse, catalogue_witness as witness
from mitoweaver.graph import flip
from test_catalogue_witness import _cat, _observed, _coverage, _cells


def _fixture(edges=None, ring=None, walk=None):
    a, b = ('m1', '+'), ('m2', '+')
    cat = _cat(edges or [(a, b), (b, flip(b)), (flip(a), a)])
    ring = ring or [a, b, flip(b), flip(a)]
    walk = walk or ((0, 'f'), (1, 'f'), (1, 'r'), (0, 'r'))
    observed, keys = _observed(cat, [ring])
    paths = {'r#0': ring + ring}
    coverage = _coverage(cat, observed, keys)
    graph = contexts.explain(cat, coverage, paths, set(paths))
    witness.search(cat, coverage, observed, keys)
    index = {row['cell_id']: (group, row) for group in coverage['groups'] for row in group['cells']}
    targets = {cell: index[diagnostics.cell_info(cell)['cell_id']] for cells in observed.values() for cell in cells}
    result = witness._evidence(cat, walk, keys, targets, require_excess=False, allow_reuse=True)
    assert result and result[0]['repeated_transitions']
    positives = {cell: result[0] for cell in result[1]}
    coverage['transition_use_search'] = dict(single_use=dict(status='incomplete_budget', complete=False, states_examined=7))
    return cat, coverage, graph, targets, positives, observed, keys, paths


def _replay(graph, coverage, certificates):
    origins = {row['origin_id']: row for row in graph['origins']}
    cases = {case['case_id']: case for group in coverage['transition_cut_graphs'] for case in group['cases']}
    for certificate in certificates.values():
        for proof in certificate['cases']:
            case = cases[proof['case_id']]; removed = set(case['removed_arc_ids'])
            adj = {row['state']: set() for row in graph['states']}
            for arc in graph['arcs']:
                if arc['arc_id'] not in removed:
                    adj[arc['source']].add(arc['target'])
            reach = {}
            for start in adj:
                seen, pending = set(), list(adj[start])
                while pending:
                    state = pending.pop()
                    if state not in seen:
                        seen.add(state); pending.extend(adj[state] - seen)
                reach[start] = seen
            expected = {oid for oid in proof['all_origin_ids'] if origins[oid]['source']['kind'] == 'transition'
                        and origins[oid]['source']['arc_id'] in removed}
            assert set(proof['removed_origin_ids']) == expected
            assert set(proof['active_origin_ids']) == set(proof['all_origin_ids']) - expected
            assert proof['all_origin_ids']
            for oid in proof['active_origin_ids']:
                footprint = origins[oid]['states']
                assert not all(b in reach[a] for a in footprint for b in footprint)


def test_bidirectional_cut_requires_both_cases_same_key_positive_and_preserves_old_search():
    cat, coverage, graph, targets, positives, *_ = _fixture()
    old_search = copy.deepcopy(coverage['transition_use_search']['single_use'])
    old_graph, old_cat = copy.deepcopy(graph), copy.deepcopy((cat.trans, cat.cap, cat.enumerate()))
    certificates = cut.certify(graph, coverage, targets, positives)
    assert set(certificates) == set(targets)
    assert len(coverage['transition_cut_graphs']) == 1
    assert coverage['transition_use_search']['single_use'] == old_search
    assert graph == old_graph and (cat.trans, cat.cap, cat.enumerate()) == old_cat
    for proof in certificates.values():
        assert proof['physical_transition'] == ['m1T', 'm2H'] and len(proof['cases']) == 2
        assert proof['witness_id'] in {record['witness_id'] for record in positives.values()}
    _replay(graph, coverage, certificates)


def test_alternative_single_use_cycle_prevents_a_cut_despite_a_repeated_positive():
    a, b = ('m1', '+'), ('m2', '+')
    _, coverage, graph, targets, positives, *_ = _fixture(edges=[(a, b), (b, flip(b)), (flip(a), a), (b, a)])
    targets = {cell: row for cell, row in targets.items() if cell[:2] == ('J', 'Z1')}
    assert targets
    assert not cut.certify(graph, coverage, targets, positives)


def test_same_direction_reuse_is_allowed_in_a_relaxation_and_does_not_prove_a_bound():
    a, b = ('m1', '+'), ('m2', '+')
    _, coverage, graph, targets, positives, *_ = _fixture(edges=[(a, b), (b, a)], ring=[a, b],
                                                        walk=((0, 'f'), (1, 'f'), (0, 'f'), (1, 'f')))
    assert not cut.certify(graph, coverage, targets, positives)


def test_self_end_one_arc_and_more_than_two_arcs_are_explicitly_skipped():
    a = ('m1', '+')
    _, coverage, graph, targets, positives, *_ = _fixture(edges=[(a, flip(a)), (flip(a), a)], ring=[a, flip(a)],
                                                        walk=((0, 'f'), (0, 'r'), (0, 'f'), (0, 'r')))
    assert not cut.certify(graph, coverage, targets, positives)
    assert all(row['arcs'] == 1 for row in coverage['transition_use_search']['directional_cut']['skipped_keys'])
    _, coverage, graph, targets, positives, *_ = _fixture()
    arc = copy.deepcopy(next(row for row in graph['arcs'] if row['transition_key'] == ['m1T', 'm2H']))
    arc['arc_id'] = 'extra_owner'
    for option in arc['options']:
        option['origin_ids'] = []
    graph['arcs'].append(arc)
    assert not cut.certify(graph, coverage, targets, positives)
    assert coverage['transition_use_search']['directional_cut']['skipped_keys'][0]['arcs'] == 3


@pytest.mark.parametrize('damage', ['empty_footprint', 'unknown_source', 'bad_arc', 'bad_option', 'missing_state',
                                   'duplicate_arc', 'no_origins', 'partial_missing_origin', 'wrong_backlink',
                                   'missing_backlink', 'incomplete_external', 'truncated'])
def test_missing_or_guarded_evidence_never_becomes_a_negative_proof(damage):
    _, coverage, graph, targets, positives, *_ = _fixture()
    origin = graph['origins'][0]
    if damage == 'empty_footprint': origin['states'] = []
    elif damage == 'unknown_source': origin['source']['kind'] = 'unknown'
    elif damage == 'bad_arc': origin['source']['arc_id'] = 'missing'
    elif damage == 'bad_option': origin['source']['option_id'] = 'missing'
    elif damage == 'missing_state': origin['states'] = ['missing']
    elif damage == 'duplicate_arc': graph['arcs'].append(graph['arcs'][0])
    elif damage == 'no_origins': graph['origins'] = []
    elif damage == 'partial_missing_origin': graph['origins'].pop()
    elif damage == 'wrong_backlink': graph['states'][0]['origin_ids'] = [origin['origin_id']]
    elif damage == 'missing_backlink':
        arc = next(arc for arc in graph['arcs'] if arc['arc_id'] == origin['source']['arc_id'])
        next(option for option in arc['options'] if option['option_id'] == origin['source']['option_id'])['origin_ids'] = []
    elif damage == 'incomplete_external': graph['completeness_guards'] = [{'code': 'incomplete_external_structural_footprint'}]
    elif damage == 'truncated': coverage['summary']['catalogue_status'] = 'truncated'
    assert not cut.certify(graph, coverage, targets, positives)
    assert not coverage['transition_cut_certificates']


def test_a_different_repeated_key_or_a_continuation_cannot_supply_same_key_evidence():
    _, coverage, graph, targets, positives, *_ = _fixture()
    positives = copy.deepcopy(positives)
    for row in positives.values():
        row['repeated_transitions'] = [dict(ends=['otherH', 'otherT'], uses=2)]
    assert not cut.certify(graph, coverage, targets, positives)
    _, coverage, graph, targets, positives, *_ = _fixture()
    for arc in graph['arcs']:
        if arc['transition_key'] == ['m1T', 'm2H']:
            arc.update(continuation=True, transition_key=None)
    assert not cut.certify(graph, coverage, targets, positives)


def test_integration_adds_cut_after_incomplete_search_without_falsifying_its_completion(monkeypatch):
    cat, coverage, graph, targets, positives, observed, keys, paths = _fixture()
    monkeypatch.setattr(reuse, 'certify_single_use', lambda *args: dict(status='incomplete_budget', complete=False,
                                                                      states_examined=7, matched_cell_ids=[]))
    reuse.search(cat, coverage, observed, keys, paths, set(paths), graph)
    assert coverage['transition_use_search']['single_use']['status'] == 'incomplete_budget'
    assert not coverage['transition_use_search']['single_use']['complete']
    assert coverage['summary']['transition_cut_bound_cells'] == coverage['summary']['transition_reuse_bound_cells'] > 0
    for row in _cells(coverage).values():
        if row.get('transition_reuse', {}).get('proven'):
            assert row['transition_reuse']['certificate_kind'] == 'directional_cut'
            assert row['transition_reuse']['physical_transition'] == ['m1T', 'm2H']


def test_same_canonical_nodes_second_trace_cannot_overwrite_the_persisted_same_key_witness(monkeypatch):
    cat, coverage, graph, targets, _, _, keys, paths = _fixture()
    first = ((0, 'f'), (1, 'f'), (1, 'r'), (0, 'r'))
    second = first[1:] + first[:1]
    assert first != second and cat.expand(first)[0] != cat.expand(second)[0]
    assert witness._canonical(cat.expand(first)[0]) == witness._canonical(cat.expand(second)[0])
    dummy = ('J', 'never_made', frozenset(['noneH', 'noneT']))
    all_targets = dict(targets, **{})
    all_targets[dummy] = ({'group_id': 'unused'}, {'cell_id': 'unused', 'read_ids': ['r']})
    monkeypatch.setattr(reuse, '_fragments', lambda *args: iter([(('seed', '+'),), (('seed', '-'),)]))
    monkeypatch.setattr(reuse, '_seed', lambda c, fragment: (first + first[:1]) if fragment[0][1] == '+' else second + second[:1])
    found, meta = reuse.counterexamples(cat, paths, set(paths), all_targets, keys)
    assert meta['concrete_candidates_examined'] == 2 and set(found) == set(targets)
    assert len({id(record) for record in found.values()}) == 1
    persistent = {record['witness_id']: record for record in found.values()}
    assert len(persistent) == 1
    certificates = cut.certify(graph, coverage, targets, found)
    assert set(certificates) == set(targets)
    for proof in certificates.values():
        record = persistent[proof['witness_id']]
        assert record['segment_walk'] == [{'segment': i, 'orientation': o} for i, o in first]
        repeated = {tuple(row['ends']) for row in record['repeated_transitions']}
        assert tuple(proof['physical_transition']) in repeated
