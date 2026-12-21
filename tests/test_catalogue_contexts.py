"""Origin ownership is stricter than physical-node connectivity, never stricter than actual candidates."""
import copy
import hashlib
import json
from types import SimpleNamespace

from mitoweaver import catalogue_contexts as contexts, catalogue_diagnostics as diagnostics, shares
from mitoweaver.graph import flip
from test_catalogue_witness import _cat
from test_catalogue_variants import _fixture, _path, _reads, _two_loci


def _put_inner(cat, a, b, inner, unit='R1'):
    left, right = (a[0], 'T'), (b[0], 'H')
    for ea, eb, nodes in ((left, right, inner), (right, left, [flip(n) for n in reversed(inner)])):
        cat.trans[ea][eb].update(inner=tuple(nodes), unit=unit)
    for node, _ in inner:
        cat.g.seq[node] = 'AAAA'; cat.member_of[node] = unit
    for x, y in zip([a] + inner, inner + [b]):
        cat.g.add_link(x, y, dict(ov=0, reads=10))


def _coverage(cat, cells, paths=None):
    observed = {}
    for cell in cells:
        observed.setdefault(cell[:2], {})[cell] = {'r'}
    coverage = diagnostics.explain(cat, diagnostics.measure(observed, [], min_group=1))
    graph = contexts.explain(cat, coverage, paths or {}, set(paths or {}))
    return coverage, graph


def test_exact_context_crosses_scc_even_when_the_same_member_node_is_cyclic():
    a, b, c, d, r = _path(1, 2, 3, 4, 5)
    cat = _cat([(a, b), (b, a), (c, d), (d, c), (b, c)])
    _put_inner(cat, a, b, [r]); _put_inner(cat, b, c, [r])
    target = ('J', 'R1', frozenset(['m2T>m5H', 'm3H>m5T']))
    coverage, graph = _coverage(cat, [target])
    row = coverage['groups'][0]['cells'][0]
    assert [r['code'] for r in row['blocking_reasons']] == ['required_junction_not_on_structural_cycle']
    event = row['context_evidence'][0]
    assert event['inventory_complete'] and len(event['origin_ids']) == 2 and not event['any_cyclic_origin']
    # Independently recompute reachability from persisted arcs, not the supplied SCC booleans.
    adj = {state['state']: set() for state in graph['states']}
    for arc in graph['arcs']:
        adj[arc['source']].add(arc['target'])
    for origin in [o for o in graph['origins'] if o['origin_id'] in event['origin_ids']]:
        source, target = origin['states']; reached, pending = set(), [target]
        while pending:
            state = pending.pop()
            if state not in reached:
                reached.add(state); pending.extend(adj[state] - reached)
        assert source not in reached


def test_all_nonrepresentative_inners_and_both_directions_are_inventory_origins():
    a, b, r, s = _path(1, 2, 3, 4)
    cat = _cat([(a, b), (b, a)])
    _put_inner(cat, a, b, [r])
    cat.member_of[s[0]] = 'R1'; cat.g.seq[s[0]] = 'A'
    for ea, eb, inners in ((('m1', 'T'), ('m2', 'H'), [(r,), (s,)]),
                           (('m2', 'H'), ('m1', 'T'), [(flip(r),), (flip(s),)])):
        cat.trans[ea][eb]['options'] = [dict(inner=inner, reads=3, option_id=f'{ea}:{i}') for i, inner in enumerate(inners)]
    target = ('J', 'R1', frozenset(['m1T>m4H', 'm2H>m4T']))
    coverage, _ = _coverage(cat, [target])
    event = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert len(event['origin_ids']) == 2 and event['any_cyclic_origin']
    assert not coverage['context_proofs']


def test_one_cyclic_origin_among_multiple_owners_prevents_a_proof():
    a, b, c, d = _path(1, 2, 3, 4)
    cat = _cat([(a, b), (b, a), (c, d)])
    # Identical physical event appears in two internal segments, only one owning state is cyclic.
    cat.segments[0]['nodes'] = [a, b]
    cat.segments[2]['nodes'] = [a, b]
    target = ('J', 'Z1', frozenset(['m1T', 'm2H']))
    coverage, _ = _coverage(cat, [target])
    event = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert len(event['origin_ids']) >= 4 and event['any_cyclic_origin']
    assert not coverage['context_proofs']


def test_external_allele_edges_and_circular_cuts_are_included(monkeypatch):
    cat, paths = _two_loci(monkeypatch)
    key = frozenset([('m1', 'T'), ('m6', 'H')]); cat.zl[key] = 'ZA'
    target = ('J', 'ZA', frozenset(['m1T', 'm6H']))
    coverage, graph = _coverage(cat, [target], paths)
    evidence = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert len(evidence['origin_ids']) == 2 and evidence['any_cyclic_origin']
    assert all(o['source']['kind'] == 'external_allele' for o in graph['origins'] if o['origin_id'] in evidence['origin_ids'])
    assert not coverage['context_proofs']


def test_ambiguous_external_owners_do_not_turn_alternatives_into_joint_dependencies(monkeypatch):
    cat, paths = _two_loci(monkeypatch)
    cat.zl[frozenset([('m1', 'T'), ('m6', 'H')])] = 'ZA'
    # A deliberately ambiguous input boundary: one oriented major node has two structural owners.
    cat.segments.append(dict(nodes=[('m2', '+')], a=('ghost', 'H'), b=('ghost', 'T')))
    cat.cap[len(cat.segments) - 1] = 1
    target = ('J', 'ZA', frozenset(['m1T', 'm6H']))
    coverage, graph = _coverage(cat, [target], paths)
    record = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert not record['inventory_complete'] and not coverage['context_proofs']
    assert any(guard['code'] == 'incomplete_external_structural_footprint' for guard in graph['completeness_guards'])


def test_external_replacement_of_region_outside_endpoint_disables_absence_proof():
    a, b, c, minor, r = _path(1, 2, 3, 4, 5)
    cat = _cat([(a, b), (b, c), (c, a)])
    _put_inner(cat, b, c, [r])
    cat.variant_plan = SimpleNamespace(external=[((a, b, c), [((a, minor, c), {'locus_id': 'V1'})])], regions=set())
    target = ('J', 'R1', frozenset(['m4T>m5H', 'm3H>m5T']))
    coverage, graph = _coverage(cat, [target])
    event = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert not event['inventory_complete'] and not coverage['context_proofs']
    assert any(g['code'] == 'incomplete_external_region_boundary' for g in graph['completeness_guards'])


def test_original_region_member_in_segment_or_full_allele_is_guarded():
    a, b, c = _path(1, 2, 3)
    cat = _cat([(a, b), (b, c), (c, a)])
    cat.member_of['m1'] = 'R1'
    cat.variant_plan = SimpleNamespace(external=[((a, b, c), [((a, ('m9', '+'), c), {'locus_id': 'V1'})])], regions=set())
    coverage, graph = _coverage(cat, [('J', 'R1', frozenset(['new', 'ports']))])
    assert not coverage['context_proofs']
    assert {g['code'] for g in graph['completeness_guards']} >= {'non_atomic_region_boundary', 'incomplete_external_region_boundary'}


def test_context_union_and_option_support_stay_separate_including_zero_queries(monkeypatch):
    paths = _reads((_path(1, 3, 4, 5, 2, 1), 8), (_path(1, 3, 6, 5, 2, 1), 1),
                   (_path(1, 3, 6), 2), (_path(6, 5, 2), 2))
    cat = _fixture(monkeypatch, paths, [(_path(1), 'unique', []), (_path(2), 'unique', []),
                   (_path(3, 4, 5), 'repeat', []), (_path(6), 'bubble', _path(4))],
                   [dict(id='R1', members=['m3', 'm4', 'm5'])])
    target = ('J', 'R1', frozenset(['m1T>m3H', 'm6H>m3T']))
    before = copy.deepcopy((cat.trans, cat.cap))
    coverage, graph = _coverage(cat, [target], paths)
    event = coverage['groups'][0]['cells'][0]['context_evidence'][0]
    assert not event['origin_ids'] and event['complete_support']['reads'] == 1
    pair = next(row for row in graph['complete_context_support']['contexts'] if row['ends'] == ['m1T', 'm2H'])
    assert pair['context_reads'] == 9 and sorted(o['reads'] for o in pair['options']) == [1, 8]
    low = next(o for o in pair['options'] if o['reads'] == 1)
    assert low['rejection_reasons'] == ['complete_option_below_MIN_PAIR']
    assert any(row['context_reads'] == 0 for row in graph['complete_context_support']['contexts'])
    assert (cat.trans, cat.cap) == before


def test_serialized_graph_identity_is_exact_and_reference_written_after_success(tmp_path):
    a = ('m1', '+'); cat = _cat([(a, a)])
    coverage, graph = _coverage(cat, [('J', 'Z1', frozenset(['m1T', 'm1H']))])
    contexts.write(graph, coverage, str(tmp_path))
    payload = (tmp_path / contexts.GRAPH_FILE).read_bytes()
    assert coverage['context_graph_evidence'] == dict(sha256=hashlib.sha256(payload).hexdigest(), bytes=len(payload), schema_version=1)
    assert json.loads(payload) == graph
    assert not list(tmp_path.glob('*.tmp'))
    assert not coverage['context_proofs']
