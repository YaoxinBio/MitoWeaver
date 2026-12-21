import collections
import copy
import json

import pytest

from mitoweaver import catalogue, catalogue_diagnostics as diagnostics, shares
from mitoweaver.graph import UFG, flip
from mitoweaver.junctions import _end_in, _end_out


def _path(*numbers):
    return [(f'm{i}', '+') for i in numbers]


def _reads(*supported):
    paths = {}
    for nodes, count in supported:
        for _ in range(count):
            paths[f'r{len(paths)}#0'] = nodes
    return paths


def _fixture(monkeypatch, paths, chains, regions=(), longs=()):
    support = collections.defaultdict(set)
    links = {}
    for read, path in paths.items():
        for a, b in zip(path, path[1:]):
            key = frozenset([(a[0], _end_out(a)), (b[0], _end_in(b))])
            support[key].add(read.rsplit('#', 1)[0]); links[a, b] = key
    g = UFG({n: 'A' * (100 + int(n[1:])) for path in paths.values() for n, _ in path},
            {edge: dict(ov=0, reads=len(support[key])) for edge, key in links.items()})
    nb, snb = collections.defaultdict(dict), collections.defaultdict(set)
    excluded = {n for chain in chains if chain[1] in ('bubble', 'rare', 'tip') for n, _ in chain[0]}
    for a, b in g.links:
        ea, eb = (a[0], _end_out(a)), (b[0], _end_in(b))
        nb[ea][eb] = len(support[frozenset([ea, eb])])
        if nb[ea][eb] >= 3 and a[0] not in excluded and b[0] not in excluded:
            snb[ea].add(eb)
    data = [dict(nodes=nodes, kind=kind, major=major, a=(nodes[0][0], _end_in(nodes[0])),
                 b=(nodes[-1][0], _end_out(nodes[-1])), bp=sum(g.length(n) for n, _ in nodes), span=20)
            for nodes, kind, major in chains]
    monkeypatch.setattr(catalogue, 'structure', lambda *args: (copy.deepcopy(nb), copy.deepcopy(snb), copy.deepcopy(data)))
    cat = catalogue.Catalogue(g, paths, set(paths), list(regions), [], list(longs))
    return cat


def _two_loci(monkeypatch, reverse_reads=False):
    major = _path(1, 2, 3, 4, 5, 1)
    paths = _reads((major, 30), (_path(1, 6, 3, 4, 5, 1), 10), (_path(1, 2, 3, 7, 5, 1), 10))
    if reverse_reads:
        paths = {key: [flip(node) for node in reversed(path)] for key, path in reversed(list(paths.items()))}
    chains = [(major[:-1], 'unique', []), (_path(6), 'bubble', _path(2)), (_path(7), 'bubble', _path(4))]
    return _fixture(monkeypatch, paths, chains), paths


def test_two_independent_external_loci_are_four_concrete_paths_of_one_structure(monkeypatch, tmp_path):
    cat, paths = _two_loci(monkeypatch)
    rows, truncated = cat.concrete_rows()
    assert not truncated and len(rows) == 4 and len({row['structural_key'] for row in rows}) == 1
    assert {tuple(sorted(n for n, _ in row['nodes'] if n in ('m2', 'm4', 'm6', 'm7'))) for row in rows} == \
        {('m2', 'm4'), ('m2', 'm7'), ('m4', 'm6'), ('m6', 'm7')}
    assert all(not row['compound'] and row['layer'] == 0 for row in rows)
    assert all((a, b) in cat.g.links for row in rows for a, b in zip(row['nodes'], row['nodes'][1:] + row['nodes'][:1]))
    result = catalogue.build(cat.g, paths, set(paths), [], [], [], str(tmp_path) + '/')
    assert result['structural_circuits'] == 1 and result['concrete_circuits'] == result['circuits'] == 4
    assert result['structural_by_layer'] == {'0': 1} and result['concrete_by_layer'] == {'0': 4}
    assert result['share_reference_prior_mode'] == 'uniform_structures_observation_classes'
    assert result['variant_representation_status'] == 'represented'
    ledger = json.loads((tmp_path / 'catalogue_variants.json').read_text())
    assert len(ledger['loci']) == 2 and all(locus['minor_spanning_reads'] == 10 for locus in ledger['loci'])


def test_external_lifting_handles_reverse_and_circular_start_inside_the_major_path(monkeypatch):
    cat, _ = _two_loci(monkeypatch, reverse_reads=True)
    nodes = _path(2, 3, 4, 5, 1)
    from mitoweaver.catalogue_witness import _canonical
    expected = {_canonical(row['nodes']) for row in cat.concrete_rows()[0]}
    for oriented in (nodes, [flip(node) for node in reversed(nodes)]):
        for start in range(len(oriented)):
            values = cat.variant_plan.lift(oriented[start:] + oriented[:start])
            assert {_canonical(path) for path, _ in values} == expected


def test_external_choice_position_indexes_actual_output_after_unequal_length_replacements(monkeypatch):
    main = _path(1, 2, 3, 4, 5, 1)
    paths = _reads((main, 20), (_path(1, 6, 7, 3, 4, 5, 1), 10), (_path(1, 2, 3, 8, 5, 1), 10))
    cat = _fixture(monkeypatch, paths, [(main[:-1], 'unique', []),
                          (_path(6, 7), 'bubble', _path(2)), (_path(8), 'bubble', _path(4))])
    loci = {row['locus_id']: [(node[:-1], node[-1]) for node in row['minor']] for row in cat.variant_plan.loci}
    for oriented in (main[:-1], [flip(node) for node in reversed(main[:-1])]):
        for start in range(len(oriented)):
            for nodes, choices in cat.variant_plan.lift(oriented[start:] + oriented[:start]):
                for choice in choices:
                    expected = loci[choice['locus_id']]
                    if choice['orientation'] == 'r':
                        expected = [flip(node) for node in reversed(expected)]
                    position = choice['position']
                    assert nodes[position:position + len(expected)] == expected
    assert 'emitted concrete node_walk' in cat.variant_plan.ledger()['choice_position_scope']


def test_region_options_preserve_observed_events_union_reads_and_low_support_pair_evidence(monkeypatch):
    main, minor, low = _path(1, 3, 4, 5, 2, 1), _path(1, 3, 6, 5, 2, 1), _path(1, 3, 7, 5, 2, 1)
    paths = _reads((main, 20), (minor, 10), (low, 2))
    paths.update({'shared#0': main, 'shared#1': minor})
    chains = [(_path(1), 'unique', []), (_path(2), 'unique', []), (_path(3, 4, 5), 'repeat', []),
              (_path(7), 'repeat', []), (_path(6), 'bubble', _path(4))]
    region = dict(id='R1', members=['m3', 'm4', 'm5', 'm7'])
    cat = _fixture(monkeypatch, paths, chains, [region])
    assert 'm6' not in cat.member_of and cat.structural_member_of['m6'] == 'R1'
    t = cat.trans['m1', 'T']['m2', 'H']
    assert t['reads'] == 33 and len(t['options']) == 2
    assert sorted(option['reads'] for option in t['options']) == [11, 21]
    record = cat.variant_plan.contexts[0]
    assert record['reads'] == 33 and sum(option['reads'] for option in record['options']) == 34
    rejected = next(option for option in record['options'] if not option['admitted'])
    assert rejected['reads'] == 2 and rejected['reason'] == 'insufficient_complete_path_support'
    rows, cut = cat.concrete_rows()
    assert not cut and len(rows) == 2 and len({row['structural_key'] for row in rows}) == 1
    observed, keys = shares.group_reads(paths, set(paths), cat.member_of, cat.zl, cat.forks)
    made = [shares._passages(row['nodes'], cat.member_of, cat.zl, cat.forks, keys) for row in rows]
    coverage = diagnostics.measure(observed, made, shares.MIN_GROUP)
    assert coverage['summary']['unpassed_observed_cells'] == 0
    assert all(cap == 1 for cap in cat.cap.values())
    relaxed = diagnostics._transition_graph(cat)[0]
    assert ('m6', '+') in relaxed and ('m7', '+') not in relaxed


def test_region_variant_outlet_exposes_an_internal_outside_chain_port(monkeypatch):
    main = _path(1, 3, 4, 5, 2, 7, 8, 1)
    minor = _path(1, 3, 6, 5, 2, 7, 8, 1)
    outlet = _path(7, 6, 5, 2, 7)
    paths = _reads((main, 20), (minor, 10), (outlet, 3))
    chains = [(_path(1), 'unique', []), (_path(2), 'unique', []), (_path(7, 8), 'unique', []),
              (_path(3, 4, 5), 'repeat', []), (_path(6), 'bubble', _path(4))]
    cat = _fixture(monkeypatch, paths, chains, [dict(id='R1', members=['m3', 'm4', 'm5'])])
    assert ('m7', 'T') in cat.seg_of_end
    assert cat.trans['m7', 'T']['m8', 'H']['continuation']
    assert cat.trans['m7', 'T']['m2', 'H']['reads'] == 3
    assert all(cap == 1 for cap in cat.cap.values())
    assert any(set(row['nodes']) == set(_path(7, 6, 5, 2)) for row in cat.concrete_rows()[0])
    assert any(item['eligible'] and item['reads'] == 3 for item in cat.variant_plan.loci[0]['extra_exits'])


def test_external_supported_outlet_is_unresolved_even_when_old_trans_would_omit_it(monkeypatch):
    major = _path(1, 2, 3, 4, 1)
    paths = _reads((major, 20), (_path(1, 5, 3, 4, 1), 10), (_path(5, 4), 3))
    cat = _fixture(monkeypatch, paths, [(major[:-1], 'unique', []), (_path(5), 'bubble', _path(2))])
    row = cat.variant_plan.loci[0]
    assert row['status'] == 'unresolved' and row['reason'] == 'external_eligible_or_unknown_outlet'
    assert any(exit['eligible'] for exit in row['extra_exits'])
    assert len(cat.concrete_rows()[0]) == 1 and 'm5' in cat.excluded_node_kinds
    assert row['minor_spanning_reads'] == 10 and len(row['flank_support']) == 4


def test_external_tip_outlet_is_retained_as_evidence_without_disqualifying_the_main_allele(monkeypatch):
    major = _path(1, 2, 3, 4, 1)
    paths = _reads((major, 20), (_path(1, 5, 3, 4, 1), 10), (_path(5, 6), 3))
    cat = _fixture(monkeypatch, paths, [(major[:-1], 'unique', []), (_path(5), 'bubble', _path(2)),
                                       (_path(6), 'tip', [])])
    row = cat.variant_plan.loci[0]
    assert row['status'] == 'represented' and row['minor_spanning_reads'] == 10
    assert row['extra_exits'][0]['reads'] == 3 and not row['extra_exits'][0]['eligible']
    assert len(cat.concrete_rows()[0]) == 2


def test_local_flank_support_cannot_invent_an_unseen_full_external_allele(monkeypatch):
    major = _path(1, 2, 3, 4, 1)
    paths = _reads((major, 20), (_path(1, 5), 3), (_path(5, 3), 3))
    cat = _fixture(monkeypatch, paths, [(major[:-1], 'unique', []), (_path(5), 'bubble', _path(2))])
    row = cat.variant_plan.loci[0]
    assert row['minor_spanning_reads'] == 0 and row['reason'] == 'insufficient_complete_allele_support'
    assert [item['reads'] for item in row['flank_support'] if item['allele'] == 'minor'] == [3, 3]
    assert len(cat.concrete_rows()[0]) == 1


def test_overlapping_or_cross_region_owners_remain_explicitly_unresolved(monkeypatch):
    main = _path(1, 2, 3, 4, 1)
    paths = _reads((main, 20), (_path(1, 5, 4, 1), 10), (_path(1, 2, 6, 4, 1), 10))
    chains = [(main[:-1], 'unique', []), (_path(5), 'bubble', _path(2, 3)), (_path(6), 'bubble', _path(3))]
    cat = _fixture(monkeypatch, paths, chains)
    assert len(cat.variant_plan.loci) == 2
    assert all(row['reason'] == 'overlapping_locus_ownership' for row in cat.variant_plan.loci)
    assert len(cat.concrete_rows()[0]) == 1
    chains = [(_path(1), 'unique', []), (_path(4), 'unique', []), (_path(2, 3), 'repeat', []),
              (_path(5), 'bubble', _path(2, 3))]
    paths = _reads((main, 20), (_path(1, 5, 4, 1), 10))
    cat = _fixture(monkeypatch, paths, chains, [dict(id='R1', members=['m2']), dict(id='R2', members=['m3'])])
    row = cat.variant_plan.loci[0]
    assert row['reason'] == 'cross_region_or_conflicting_structural_ownership' and row['minor_spanning_reads'] == 10


def test_region_and_direct_context_collision_is_recorded_not_overwritten(monkeypatch):
    main, minor = _path(1, 3, 4, 5, 2, 1), _path(1, 3, 6, 5, 2, 1)
    paths = _reads((main, 20), (minor, 10), (_path(1, 2, 1), 3))
    chains = [(_path(1), 'unique', []), (_path(2), 'unique', []), (_path(3, 4, 5), 'repeat', []),
              (_path(6), 'bubble', _path(4))]
    cat = _fixture(monkeypatch, paths, chains, [dict(id='R1', members=['m3', 'm4', 'm5'])])
    kept = cat.trans['m1', 'T']['m2', 'H']
    assert kept['unit'] == 'R1' and kept['reads'] == 20 and kept['inner'] == tuple(_path(3, 4, 5))
    assert 'options' not in kept and len(cat.concrete_rows()[0]) == 1
    assert cat.trans['m2', 'H']['m1', 'T']['inner'] == tuple(flip(node) for node in reversed(_path(3, 4, 5)))
    assert cat.variant_plan.contexts[0]['status'] == 'ambiguous_context_ownership'
    conflict = cat.variant_plan.context_conflicts[0]
    assert conflict['baseline_legacy_ambiguous'] and conflict['baseline_choice']['reads'] == 20
    assert sorted(owner['reads'] for owner in conflict['proposed_owners']) == [3, 30]
    assert cat.variant_plan.summary()['variant_representation_status'] == 'partial'


def test_adjacent_loci_cannot_replace_each_others_anchors(monkeypatch):
    main = _path(1, 2, 3, 4, 1)
    paths = _reads((main, 20), (_path(1, 5, 3, 4, 1), 10), (_path(1, 2, 6, 4, 1), 10))
    chains = [(main[:-1], 'unique', []), (_path(5), 'bubble', _path(2)), (_path(6), 'bubble', _path(3))]
    cat = _fixture(monkeypatch, paths, chains)
    # Interiors are disjoint, but the unsupported 5->6 adjacency must never be synthesized.
    assert all(row['status'] == 'unresolved' and row['reason'] == 'dependent_locus_anchors'
               for row in cat.variant_plan.loci)
    assert all(row['ownership_dependencies'][0]['replaced_anchors'] == ['m2', 'm3']
               for row in cat.variant_plan.loci)
    rows, cut = cat.concrete_rows()
    assert not cut and len(rows) == 1 and set(rows[0]['nodes']) == set(main[:-1])
    assert cat.variant_plan.summary()['variant_representation_status'] == 'partial'


def test_concrete_output_rechecks_graph_adjacency_before_annotation_or_fasta(monkeypatch):
    cat, _ = _two_loci(monkeypatch)
    # An invalid option escaped a future ownership/expansion change. Fail the invariant explicitly,
    # rather than silently dropping it or spelling a sequence using the old zero-overlap fallback.
    monkeypatch.setattr(cat, 'concrete_options', lambda walk: iter([(_path(1, 6, 7, 5), [], [])]))
    monkeypatch.setattr(cat, 'annotate', lambda *args, **kwargs: pytest.fail('invalid path was annotated'))
    with pytest.raises(ValueError, match=r'missing physical graph edges: m6\+->m7\+'):
        cat.concrete_rows()


def test_repeated_structural_stem_keeps_compound_and_complete_stem_labels(monkeypatch):
    paths = _reads((_path(1, 3, 4, 5, 1), 40), (_path(2, 3, 4, 5, 2), 40),
                   (_path(1, 3, 6, 5, 1), 10), (_path(2, 3, 6, 5, 2), 10))
    chains = [(_path(1), 'unique', []), (_path(2), 'unique', []), (_path(3, 4, 5), 'repeat', []),
              (_path(6), 'bubble', _path(4))]
    longs = [dict(id='L1', fork=('m3', 'H'), stem=('m5', 'T')),
             dict(id='L2', fork=('m5', 'T'), stem=('m3', 'H'))]
    cat = _fixture(monkeypatch, paths, chains, longs=longs)
    rows, cut = cat.concrete_rows()
    assert not cut and len(rows) == 8 and len({row['structural_key'] for row in rows}) == 3
    assert sum(row['compound'] for row in rows) == 4
    assert all(row['long_stems'] == ['L1', 'L2'] for row in rows)
    assert max(cat.cap.values()) == 2


def test_final_concrete_limit_is_lazy_deterministic_and_skips_fitting(monkeypatch, tmp_path):
    # 24 independent loci would produce 16 million rows; only three may be consumed.
    count = 24
    major = _path(*range(1, 2 * count + 2))
    paths = _reads((major + major[:1], 20))
    chains = [(major, 'unique', [])]
    for i in range(count):
        variant = 2 * count + 2 + i
        allele = list(major); allele[2 * i + 1] = (f'm{variant}', '+')
        for k in range(3):
            paths[f'v{i}_{k}#0'] = allele + allele[:1]
        chains.append((_path(variant), 'bubble', major[2 * i + 1:2 * i + 2]))
    cat = _fixture(monkeypatch, paths, chains)
    monkeypatch.setattr(catalogue, 'MAX_CIRCUITS', 3)
    rows, cut = cat.concrete_rows()
    assert cut and len(rows) == 3 and len({row['structural_key'] for row in rows}) == 1
    monkeypatch.setattr(shares, 'run', lambda *args: (_ for _ in ()).throw(AssertionError('truncated catalogue must not fit')))
    result = catalogue.build(cat.g, paths, set(paths), [], [], [], str(tmp_path) + '/')
    assert result['truncated'] and result['circuit_count_status'] == 'seen_in_truncated_catalogue'
    assert result['concrete_circuits'] == 3 and result['structural_circuits'] == 1
    again = catalogue.Catalogue(cat.g, dict(reversed(list(paths.items()))), set(paths), [], [], []).concrete_rows()[0]
    assert [row['nodes'] for row in rows] == [row['nodes'] for row in again]
