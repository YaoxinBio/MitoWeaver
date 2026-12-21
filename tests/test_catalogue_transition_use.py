import copy
from types import SimpleNamespace

from mitoweaver import catalogue_contexts as contexts, catalogue_transition_use as reuse, catalogue_witness as witness
from mitoweaver import catalogue_diagnostics as diagnostics, shares
from mitoweaver.graph import flip
from test_catalogue_witness import _cat, _observed, _coverage, _cells
from test_catalogue_variants import _fixture, _path, _reads, _two_loci


def _targets(observed):
    return {cell: (dict(group_id=diagnostics.group_info(cell[:2])['group_id']),
                   dict(diagnostics.cell_info(cell), read_ids=sorted(reads)))
            for group in observed.values() for cell, reads in group.items()}


def test_negative_certificate_includes_cap_within_targets_which_c_witness_skips():
    a, b, c = [(f'm{i}', '+') for i in range(1, 4)]
    cat = _cat([(a, b), (b, c), (c, a)])
    observed, keys = _observed(cat, [[a, b, c]])
    targets = _targets(observed)
    walk = ((0, 'f'), (1, 'f'), (2, 'f'))
    assert witness._evidence(cat, walk, keys, targets) is None
    result = reuse.certify_single_use(cat, targets, keys)
    assert result['complete'] and not result['cap_filter_used']
    assert set(result['matched_cell_ids']) == {row['cell_id'] for _, row in targets.values()}
    assert result['concrete_candidates_examined'] == 2 and result['unique_concrete_circuits'] == 1


def test_negative_search_includes_nondefault_region_and_external_allele_options(monkeypatch):
    paths = _reads((_path(1, 3, 4, 5, 2, 1), 20), (_path(1, 3, 6, 5, 2, 1), 10))
    cat = _fixture(monkeypatch, paths, [(_path(1), 'unique', []), (_path(2), 'unique', []),
                   (_path(3, 4, 5), 'repeat', []), (_path(6), 'bubble', _path(4))],
                   [dict(id='R1', members=['m3', 'm4', 'm5'])])
    observed, keys = shares.group_reads(paths, set(paths), cat.member_of, cat.zl, cat.forks)
    result = reuse.certify_single_use(cat, _targets(observed), keys)
    assert result['complete'] and result['concrete_candidates_examined'] == 4 and result['unique_concrete_circuits'] == 2
    assert set(result['matched_cell_ids']) == {row['cell_id'] for _, row in _targets(observed).values()}
    cat, paths = _two_loci(monkeypatch)
    cat.zl[frozenset([('m1', 'T'), ('m6', 'H')])] = 'ZA'
    cat.zl[frozenset([('m3', 'T'), ('m7', 'H')])] = 'ZB'
    observed, keys = shares.group_reads(paths, set(paths), cat.member_of, cat.zl, cat.forks)
    result = reuse.certify_single_use(cat, _targets(observed), keys)
    assert result['complete'] and result['concrete_candidates_examined'] == 8 and result['unique_concrete_circuits'] == 4
    assert set(result['matched_cell_ids']) == {row['cell_id'] for _, row in _targets(observed).values()}


def test_legacy_directional_representatives_are_both_searched_and_support_ledger_agrees():
    from test_catalogue_contexts import _put_inner
    a, b, r, s = _path(1, 2, 3, 4)
    cat = _cat([(a, b), (b, a)])
    _put_inner(cat, a, b, [s]); _put_inner(cat, a, b, [r])
    # Same outside pair has two tied full ways; each direction's lexicographic max can choose another way.
    cat.trans['m2', 'H']['m1', 'T']['inner'] = (flip(s),)
    target = ('J', 'R1', frozenset(['m1T>m4H', 'm2H>m4T']))
    observed = {target[:2]: {target: {'r'}}}
    targets = _targets(observed)
    canonical = next(iter(cat.enumerate()[0]))
    assert not shares._passages(cat.expand(canonical)[0], cat.member_of, cat.zl, cat.forks, set())[target]
    result = reuse.certify_single_use(cat, targets, set())
    assert result['complete'] and result['matched_cell_ids'] == [diagnostics.cell_info(target)['cell_id']]
    assert len(result['structural_circuits']) == 1 and len(result['oriented_structural_circuits']) == 2
    assert result['unique_concrete_circuits'] == 2
    coverage = diagnostics.explain(cat, diagnostics.measure(observed, [], 1))
    paths = {'r#0': [a, s, b], 's#0': [a, r, b]}
    graph = contexts.explain(cat, coverage, paths, set(paths))
    pair = next(row for row in graph['complete_context_support']['contexts'] if row['ends'] == ['m1T', 'm2H'])
    assert {tuple(o['inner']): o['represented_directions'] for o in pair['options']} == {
        ('m3+',): ['forward'], ('m4+',): ['reverse']}
    assert all(option['represented'] and not option['rejection_reasons'] for option in pair['options'])


def test_repeated_physical_key_in_reverse_needs_both_certificates_and_does_not_change_candidates():
    a, b = ('m1', '+'), ('m2', '+')
    cat = _cat([(a, b), (b, flip(b)), (flip(a), a)])
    ring = [a, b, flip(b), flip(a)]
    paths = {'r#0': ring + ring}
    observed, keys = _observed(cat, [ring])
    coverage = _coverage(cat, observed, keys)
    graph = contexts.explain(cat, coverage, paths, set(paths))
    witness.search(cat, coverage, observed, keys)
    before = copy.deepcopy((cat.cap, cat.trans, cat.enumerate()))
    reuse.search(cat, coverage, observed, keys, paths, set(paths), graph)
    assert coverage['summary']['transition_reuse_bound_cells'] > 0
    assert coverage['transition_use_search']['single_use']['complete']
    assert not coverage['transition_use_search']['single_use']['matched_cell_ids']
    assert all(w['repeated_transitions'] == [dict(ends=['m1T', 'm2H'], uses=2)]
               for w in coverage['transition_reuse_witnesses'])
    assert (cat.cap, cat.trans, cat.enumerate()) == before
    for record in _cells(coverage).values():
        if record.get('transition_reuse', {}).get('proven'):
            assert record['blocking_reasons'][0]['code'] == 'single_use_transition_bound'


def test_negative_budget_and_continuation_cycle_are_never_complete():
    a, b = ('m1', '+'), ('m2', '+')
    cat = _cat([(a, b), (b, a)])
    observed, keys = _observed(cat, [[a, b]])
    assert reuse.certify_single_use(cat, {}, keys)['status'] == 'no_targets'
    assert reuse.certify_single_use(cat, _targets(observed), keys, budget=0)['status'] == 'incomplete_budget'
    for values in cat.trans.values():
        for transition in values.values():
            transition['continuation'] = True
    result = reuse.certify_single_use(cat, _targets(observed), keys)
    assert result['status'] == 'incomplete_continuation_cycle' and not result['complete']


def test_partial_concrete_expansion_cannot_be_a_negative_certificate():
    a = ('m1', '+'); cat = _cat([(a, a)])
    observed, keys = _observed(cat, [[a]])
    cat.variant_plan = SimpleNamespace()
    def failed(walk):
        yield (*cat.expand(walk), [])
        raise ValueError('unresolved external occurrence')
    cat.concrete_options = failed
    result = reuse.certify_single_use(cat, _targets(observed), keys)
    assert result['status'] == 'incomplete_concrete_expansion' and not result['complete']


def test_unresolved_d2_domain_or_truncated_catalogue_retains_only_nonproven_counterexample():
    a, b = ('m1', '+'), ('m2', '+')
    for truncated in (False, True):
        cat = _cat([(a, b), (b, flip(b)), (flip(a), a)])
        ring = [a, b, flip(b), flip(a)]; paths = {'r#0': ring + ring}
        observed, keys = _observed(cat, [ring]); coverage = _coverage(cat, observed, keys, truncated)
        graph = contexts.explain(cat, coverage, paths, set(paths))
        if not truncated:
            graph['completeness_guards'].append({'code': 'incomplete_external_structural_footprint'})
        witness.search(cat, coverage, observed, keys)
        reuse.search(cat, coverage, observed, keys, paths, set(paths), graph)
        assert coverage['summary']['transition_reuse_bound_cells'] == 0
        assert coverage['transition_reuse_witnesses']
        assert any(row.get('transition_reuse', {}).get('status') == 'counterexample_only' for row in _cells(coverage).values())


def test_counterexample_alone_is_not_a_necessary_transition_reuse_bound(monkeypatch):
    a, b = ('m1', '+'), ('m2', '+')
    cat = _cat([(a, b), (b, a)])
    paths = {'r#0': [a, b, a, b]}
    observed, keys = _observed(cat, [[a, b]])
    # Force an uncovered diagnostic fixture while keeping a real cap-within witness in the allowed model.
    coverage = diagnostics.explain(cat, diagnostics.measure(observed, [], 1))
    graph = contexts.explain(cat, coverage, paths, set(paths))
    witness.search(cat, coverage, observed, keys)
    targets = _targets(observed)
    result = witness._evidence(cat, ((0, 'f'), (1, 'f'), (0, 'f'), (1, 'f')), keys,
                               targets, require_excess=False, allow_reuse=True)
    assert result and result[0]['repeated_transitions']
    monkeypatch.setattr(reuse, 'counterexamples', lambda *args: ({cell: result[0] for cell in targets}, {'status': 'found'}))
    reuse.search(cat, coverage, observed, keys, paths, set(paths), graph)
    assert coverage['transition_use_search']['single_use']['complete']
    assert coverage['summary']['transition_reuse_bound_cells'] == 0
