import csv
import json
from types import SimpleNamespace

from mitoweaver import catalogue, catalogue_diagnostics as diagnostics, shares
from mitoweaver.graph import UFG, flip


def _junction(ports=('m1H', 'm2T'), unit='Z1'):
    return ('J', unit, frozenset(ports))


def _cat(cyclic=True, excluded=None):
    segment = dict(nodes=[('m1', '+'), ('m2', '+')], a=('m1', 'H'), b=('m2', 'T'))
    trans = {('m2', 'T'): {('m1', 'H'): dict(inner=(), reads=10)}} if cyclic else {}
    return SimpleNamespace(segments=[segment], trans=trans, excluded_node_kinds=excluded or {})


def test_ids_include_the_full_route_but_ignore_input_order_and_support_counts():
    first = ('L', ('R1', 'm1T>m2H', (('m3', '+'),), 'm4H>m5T', 'R2'))
    second = ('L', ('R1', 'm1T>m2H', (('m3', '+'), ('m8', '-'), ('m3', '+')), 'm4H>m5T', 'R2'))
    a, b = diagnostics.group_info(first), diagnostics.group_info(second)
    assert a['group'] == b['group'] and a['group_id'] != b['group_id']
    assert b['route'] == ['m3+', 'm8-', 'm3+']
    assert diagnostics.cell_info(_junction(('m2T', 'm1H'))) == diagnostics.cell_info(_junction())
    assert diagnostics.group_info(first)['group_id'] == a['group_id']


def test_read_sets_and_ids_are_invariant_to_read_reverse_and_piece_order():
    path = [(f'm{i}', '+') for i in range(1, 6)]
    member_of = {'m2': 'R1', 'm4': 'R2'}
    forward = {'r#0': path, 'r#1': path, 's#0': path}
    backward = {key: [flip(node) for node in reversed(value)] for key, value in reversed(list(forward.items()))}
    old, keys = shares.group_reads(forward, set(forward), member_of, {}, {})
    new, new_keys = shares.group_reads(backward, set(backward), member_of, {}, {})
    assert old == new and keys == new_keys
    assert all(reads == {'r', 's'} for cells in old.values() for reads in cells.values())
    counts, _ = shares.groups(forward, set(forward), member_of, {}, {})
    assert all(n == 2 for cells in counts.values() for n in cells.values())


def test_group_coverage_does_not_claim_coverage_of_observed_cells():
    observed = _junction()
    invented = _junction(('m1H', 'm9T'))
    coverage = diagnostics.measure({observed[:2]: {observed: {f'r{i}' for i in range(12)}}},
                                   [{invented: 1}], min_group=10)
    summary = coverage['summary']
    assert summary['coverage_groups_covered'] == 1 and summary['coverage_groups_not_seen'] == 0
    assert summary['unpassed_observed_cells'] == 1 and summary['unpassed_observed_unique_reads'] == 12
    assert coverage['groups'][0]['cells'][0]['status'] == 'unpassed'


def test_unique_reads_are_not_the_sum_of_multiple_observed_cell_supports():
    first, second = _junction(), _junction(('m1H', 'm3T'))
    observed = {first[:2]: {first: {'a', 'b'}, second: {'b', 'c'}}}
    coverage = diagnostics.measure(observed, [], min_group=4)
    group = coverage['groups'][0]
    assert group['reads'] == 4 and group['unique_reads'] == 3
    assert coverage['summary']['unpassed_observed_cell_support'] == 4
    assert coverage['summary']['unpassed_observed_unique_reads'] == 3
    assert coverage['summary']['catalogue_status'] == 'empty'
    assert diagnostics.measure(observed, [], min_group=5)['summary']['coverage_groups_total'] == 0


def test_truncation_gives_not_seen_counts_without_claiming_definitive_unpassed():
    first, second = _junction(), _junction(('m1H', 'm3T'), unit='Z2')
    observed = {first[:2]: {first: {'r'}}, second[:2]: {second: {'s'}}}
    coverage = diagnostics.measure(observed, [{first: 2}], min_group=1, truncated=True)
    summary = coverage['summary']
    assert summary['catalogue_status'] == 'truncated' and summary['coverage_status'] == 'partial'
    assert summary['coverage_groups_not_seen'] == summary['coverage_observed_cells_not_seen'] == 1
    assert summary['unpassed_observed_cells'] is None and summary['unpassed_observed_unique_reads'] is None
    missing = next(g for g in coverage['groups'] if g['units'] == ['Z2'])
    assert missing['status'] == missing['cells'][0]['status'] == 'not_seen_in_truncated_catalogue'


def test_coverage_streams_a_large_truncated_catalogue_without_a_model_matrix():
    cell = _junction()
    coverage = diagnostics.measure({cell[:2]: {cell: {'r'}}}, ({cell: 1} for _ in range(200000)),
                                   min_group=1, truncated=True)
    assert coverage['catalogue_circuits'] == 200000
    row = coverage['groups'][0]['cells'][0]
    assert row['catalogue_circuits'] == 200000 and row['example_circuit'] == 'C1'


def test_exclusion_requires_a_node_in_the_exact_route_or_ports_not_a_nearby_variant():
    cell = _junction()
    coverage = diagnostics.measure({cell[:2]: {cell: {'r'}}}, [], min_group=1)
    diagnostics.explain(_cat(excluded={'m3': 'bubble'}), coverage)
    assert coverage['groups'][0]['cells'][0]['blocking_reasons'][0]['code'] == 'unknown'
    key = ('R1', 'm1H', (('m3', '+'),), 'm2T', 'R2')
    cell = ('L', key, ('m1H', 'm2T'))
    coverage = diagnostics.measure({cell[:2]: {cell: {'r'}}}, [], min_group=1)
    diagnostics.explain(_cat(excluded={'m3': 'bubble'}), coverage)
    reasons = coverage['groups'][0]['cells'][0]['blocking_reasons']
    assert reasons == [dict(code='variant_excluded', proven=True, required_node='m3', chain_kind='bubble',
                            evidence='required by the exact route or event ports, absent from all allowed segment/transition paths')]


def test_acyclic_allowed_path_graph_is_a_proof_with_exported_components():
    cell = _junction()
    coverage = diagnostics.measure({cell[:2]: {cell: {'r'}}}, [], min_group=1)
    diagnostics.explain(_cat(cyclic=False), coverage)
    components = {c['component_id']: c for c in coverage['transition_graph']['components']}
    reasons = coverage['groups'][0]['cells'][0]['blocking_reasons']
    assert {r['code'] for r in reasons} == {'no_closed_walk_in_transition_graph'}
    assert all(not components[cid]['cyclic'] for r in reasons for cid in r['component_ids'])


def test_empty_catalogue_exports_observations_without_running_the_optimizer(tmp_path, monkeypatch):
    nodes = [(f'm{i}', '+') for i in range(1, 4)]
    g = UFG({n: 'ACGT' for n, _ in nodes}, {(a, b): dict(ov=0, reads=10) for a, b in zip(nodes, nodes[1:])})
    paths = {f'r{i}#0': nodes for i in range(10)}
    def unexpected(*args):
        raise AssertionError('empty catalogue must not fit shares')
    monkeypatch.setattr(shares, 'run', unexpected)
    summary = catalogue.build(g, paths, set(paths), [dict(id='R1', members=['m2'])], [], [], str(tmp_path) + '/')
    assert summary['circuits'] == 0 and summary['catalogue_status'] == 'empty'
    assert summary['share_skipped'] == 'no circuits' and summary['share_groups_unpassed'] == 1
    assert summary['unpassed_observed_cells'] == 1
    data = json.loads((tmp_path / 'catalogue_coverage.json').read_text())
    group = data['groups'][0]
    assert group['unique_reads'] == 10 and group['group_id'] == summary['share_unpassed_groups'][0]['group_id']
    row = next(csv.DictReader(open(tmp_path / 'catalogue_cells.tsv'), delimiter='\t'))
    assert len(json.loads(row['read_ids'])) == 10
    assert row['group_id'] == group['group_id'] and row['status'] == 'unpassed'
