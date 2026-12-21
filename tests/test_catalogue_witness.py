"""Witnesses relax visits only and certify the original, ordered observed cells."""
import collections
import copy

from mitoweaver import catalogue, catalogue_diagnostics as diagnostics, catalogue_witness as witness, shares
from mitoweaver.graph import UFG, flip
from mitoweaver.junctions import _end_in, _end_out


def _cat(edges, continuation=(), cap=1):
    """An explicit segment fixture; edge supports, physical reverse links and observable events are real."""
    cat = catalogue.Catalogue.__new__(catalogue.Catalogue)
    nodes = sorted({n for edge in edges for n, _ in edge})
    cat.g = UFG({n: 'ACGT' * 30 for n in nodes}, {edge: dict(ov=0, reads=10) for edge in edges})
    cat.segments = [dict(nodes=[(n, '+')], a=(n, 'H'), b=(n, 'T')) for n in nodes]
    cat.cap = {i: cap for i in range(len(nodes))}
    cat.seg_of_end = {segment[side]: (i, side) for i, segment in enumerate(cat.segments) for side in ('a', 'b')}
    cat.trans = collections.defaultdict(dict)
    cat.zl, cat.member_of, cat.forks = {}, {}, {}
    for i, (a, b) in enumerate(edges):
        ends = (a[0], _end_out(a)), (b[0], _end_in(b))
        key = frozenset(ends)
        unit = f'Z{i + 1}'
        cat.zl[key] = unit
        for x, y in (ends, ends[::-1]):
            cat.trans[x][y] = dict(reads=10, inner=(), unit=None if key in continuation else unit,
                                   minor=False, continuation=key in continuation)
    return cat


def _observed(cat, rings):
    paths = {f'r{i}#0': ring + ring for i, ring in enumerate(rings)}
    _, keys = shares.group_reads(paths, set(paths), cat.member_of, cat.zl, cat.forks)
    cells = {cell for ring in rings for cell in shares._passages(ring, cat.member_of, cat.zl, cat.forks, keys)}
    observed = collections.defaultdict(dict)
    for cell in cells:
        observed[cell[:2]][cell] = {'r'}
    return observed, keys


def _coverage(cat, observed, keys, truncated=False):
    walks, cut = cat.enumerate()
    assert not cut
    counts = [shares._passages(cat.expand(walk)[0], cat.member_of, cat.zl, cat.forks, keys) for walk in walks]
    return diagnostics.explain(cat, diagnostics.measure(observed, counts, min_group=1, truncated=truncated))


def _cells(coverage):
    return {row['cell_id']: row for group in coverage['groups'] for row in group['cells']}


def _hub():
    h, a, b, c = [(f'm{i}', '+') for i in range(1, 5)]
    cat = _cat([(h, a), (a, h), (h, b), (b, h), (h, c), (c, h)])
    return cat, [h, a, h, b, h, c], [h, b, h, a, h, c]


def test_ordered_histories_both_get_witnesses_without_changing_the_catalogue():
    cat, forward, other = _hub()
    observed, keys = _observed(cat, [forward, other])
    first = shares._passages(forward, cat.member_of, cat.zl, cat.forks, keys)
    second = shares._passages(other, cat.member_of, cat.zl, cat.forks, keys)
    assert first.keys() - second.keys() and second.keys() - first.keys()
    coverage = _coverage(cat, observed, keys)
    before = copy.deepcopy((cat.segments, cat.cap, cat.trans, cat.enumerate(), coverage['summary']))
    witness.search(cat, coverage, observed, keys)
    assert coverage['visit_bound_search']['status'] == 'targets_satisfied'
    assert (cat.segments, cat.cap, cat.trans, cat.enumerate()) == before[:4]
    for field, value in before[4].items():
        if field != 'blocking_reason_cell_counts':
            assert coverage['summary'][field] == value
    records = _cells(coverage)
    for unique in (first.keys() - second.keys(), second.keys() - first.keys()):
        assert any(records[diagnostics.cell_info(cell)['cell_id']].get('witness_search', {}).get('status') == 'witness_found'
                   for cell in unique)
    for proof in coverage['visit_bound_witnesses']:
        walk = tuple((item['segment'], item['orientation']) for item in proof['segment_walk'])
        made = shares._passages(cat.expand(walk)[0], cat.member_of, cat.zl, cat.forks, keys)
        ids = {diagnostics.cell_info(cell)['cell_id'] for cell in made}
        assert all(target['cell_id'] in ids for target in proof['target_cells'])
        real = [frozenset(t['ends']) for t in proof['transitions'] if not t['continuation']]
        assert len(real) == len(set(real)) and proof['exceeded_segments']
        assert proof['segment_visits'][0]['visits'] > proof['segment_visits'][0]['cap']


def test_witness_targets_are_invariant_to_ring_rotation_and_reverse():
    cat, ring, _ = _hub()
    reverse = [flip(node) for node in reversed(ring)]
    base, keys = _observed(cat, [ring])
    for path in (ring[3:] + ring[:3], reverse, reverse[2:] + reverse[:2]):
        observed, new_keys = _observed(cat, [path])
        assert observed == base
        coverage = _coverage(cat, observed, new_keys)
        witness.search(cat, coverage, observed, new_keys)
        assert coverage['visit_bound_search']['status'] == 'targets_satisfied'
        assert coverage['summary']['visit_bound_cells'] > 0


def test_real_transition_cannot_be_reused_even_in_reverse():
    h, a = ('m1', '+'), ('m2', '+')
    cat = _cat([(h, a), (a, flip(a)), (flip(h), h)])
    ring = [h, a, flip(a), flip(h)]
    observed, keys = _observed(cat, [ring])
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys)
    assert coverage['summary']['visit_bound_cells'] == 0
    assert any(row.get('witness_search', {}).get('status') == 'exhaustive_no_witness' for row in _cells(coverage).values())
    targets = {cell: ({'group_id': 'g'}, {'cell_id': diagnostics.cell_info(cell)['cell_id']})
               for cells in observed.values() for cell in cells}
    assert witness._evidence(cat, ((0, 'f'), (1, 'f'), (1, 'r'), (0, 'r')), keys, targets) is None


def test_opposite_orientations_share_one_segment_visit_cap():
    h, a, b = [(f'm{i}', '+') for i in range(1, 4)]
    cat = _cat([(h, a), (a, flip(h)), (flip(h), b), (b, h)])
    observed, keys = _observed(cat, [[h, a, flip(h), b]])
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys)
    assert coverage['summary']['visit_bound_cells'] > 0
    for proof in coverage['visit_bound_witnesses']:
        hub = next(part for part in proof['segment_visits'] if part['segment'] == 0)
        assert hub['visits'] == 2 and hub['cap'] == 1 and hub['forward'] == hub['reverse'] == 1


def test_three_pieces_each_visited_once_do_not_exceed_their_inherited_caps():
    nodes = [(f'm{i}', '+') for i in range(1, 4)]
    edges = list(zip(nodes, nodes[1:] + nodes[:1]))
    continuations = {frozenset([(a[0], 'T'), (b[0], 'H')]) for a, b in edges[:2]}
    cat = _cat(edges, continuation=continuations)
    observed, keys = _observed(cat, [nodes])
    # A complete catalogue covers this ring. The verifier must also reject its visits as a cap counterexample.
    walk = tuple((i, 'f') for i in range(3))
    targets = {cell: ({'group_id': 'g'}, {'cell_id': 'c'}) for cells in observed.values() for cell in cells}
    assert witness._evidence(cat, walk, keys, targets) is None
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys)
    assert coverage['visit_bound_search']['status'] == 'no_targets'
    assert coverage['summary']['visit_bound_cells'] == 0


def test_continuation_only_cycle_terminates_as_incomplete_not_a_cap_proof():
    nodes = [('m1', '+'), ('m2', '+')]
    edges = [(nodes[0], nodes[1]), (nodes[1], nodes[0])]
    cat = _cat(edges, continuation={frozenset([(a[0], 'T'), (b[0], 'H')]) for a, b in edges})
    observed, keys = _observed(cat, [nodes + nodes])
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys, state_budget=50)
    assert coverage['visit_bound_search']['continuation_loop_guards'] > 0
    assert coverage['visit_bound_search']['states_examined'] < 50
    assert coverage['summary']['visit_bound_cells'] == 0
    assert 'search_incomplete' in coverage['summary']['witness_search_cell_status_counts']


def test_budget_and_truncated_catalogue_are_explicit_per_cell():
    cat, ring, _ = _hub()
    observed, keys = _observed(cat, [ring])
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys, state_budget=0)
    assert coverage['visit_bound_search']['states_examined'] == 0
    assert set(coverage['summary']['witness_search_cell_status_counts']) == {'not_searched_budget'}
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys, state_budget=1)
    assert set(coverage['summary']['witness_search_cell_status_counts']) == {'search_incomplete'}
    coverage = _coverage(cat, observed, keys, truncated=True)
    witness.search(cat, coverage, observed, keys)
    assert coverage['visit_bound_search']['states_examined'] == 0
    assert set(coverage['summary']['witness_search_cell_status_counts']) == {'not_searched_truncated_catalogue'}


def test_budget_exhaustion_preserves_already_certified_witnesses():
    cat, first, second = _hub()
    observed, keys = _observed(cat, [first, second])
    coverage = _coverage(cat, observed, keys)
    witness.search(cat, coverage, observed, keys, state_budget=5)
    statuses = coverage['summary']['witness_search_cell_status_counts']
    assert statuses['witness_found'] > 0 and statuses['search_incomplete'] > 0
    assert coverage['visit_bound_search']['status'] == 'search_incomplete'
    assert len(coverage['visit_bound_witnesses']) > 0
