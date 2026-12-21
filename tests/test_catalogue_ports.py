"""Supported links to internal structural-chain ends must enter the bounded circuit catalogue."""
import collections

import pytest

from mitoweaver import catalogue, junctions
from mitoweaver.graph import UFG, flip


def _graph_and_paths(edges, reverse_reads=False):
    g = UFG({m[0]: 'A' * (100 + int(m[0][1:])) for edge in edges for m in edge},
            {edge: dict(ov=7, reads=n) for edge, n in edges.items()})
    paths = {}
    for (a, b), n in edges.items():
        for _ in range(n):
            paths[f'r{len(paths)}#0'] = [flip(b), flip(a)] if reverse_reads else [a, b]
    return g, paths


def _catalogue(edges, reverse_reads=False):
    g, paths = _graph_and_paths(edges, reverse_reads)
    regions, longs, _, _, _ = junctions.repeat_regions(g, paths, set(paths))
    zero = junctions.zero_length(g, paths, set(paths), regions)
    return catalogue.Catalogue(g, paths, set(paths), regions, zero, longs), paths, regions, zero, longs


def _canon_nodes(nodes):
    fwd = tuple(nodes)
    rev = tuple(flip(m) for m in reversed(nodes))
    return min(w[k:] + w[:k] for w in (fwd, rev) for k in range(len(w)))


def _rows(cat):
    walks, truncated = cat.enumerate()
    assert not truncated
    return {_canon_nodes(cat.expand(w)[0]): cat.annotate(w) for w in walks}


def _assert_old_rows_preserved(old, new):
    assert old.keys() <= new.keys()
    for nodes, row in old.items():
        for key in ('bp', 'layer', 'compound', 'long_stems', 'passages', 'phased', 'zero',
                    'zero_expected', 'contradicted', 'untestable'):
            assert new[nodes][key] == row[key], (nodes, key)


RING = [('m1', '+'), ('m2', '-'), ('m3', '+'), ('m4', '-'), ('m5', '+'), ('m6', '-')]
RING_EDGES = {edge: 500 for edge in zip(RING, RING[1:] + RING[:1])}


@pytest.mark.parametrize('reverse_reads', [False, True])
def test_internal_direct_link_is_exposed_without_splitting_every_structural_edge(reverse_reads):
    base = _catalogue(RING_EDGES)[0]
    edges = RING_EDGES | {(RING[2], RING[4]): 3}
    cat = _catalogue(edges, reverse_reads)[0]
    old, new = _rows(base), _rows(cat)
    _assert_old_rows_preserved(old, new)
    assert len(base.segments) == 1 and len(cat.segments) == 3
    assert len(new) == 2
    assert _canon_nodes(RING[:3] + RING[4:]) in new
    rare = cat.trans[('m3', 'T')][('m5', 'H')]
    assert rare['reads'] == 3 and rare['minor'] and not rare.get('continuation')
    seams = {frozenset([a, b]) for a, nbrs in cat.trans.items() for b, t in nbrs.items() if t.get('continuation')}
    assert len(seams) == 2
    assert all(not t['minor'] and t['unit'] is None for nbrs in cat.trans.values()
               for t in nbrs.values() if t.get('continuation'))


def test_two_internal_links_cut_only_the_required_boundaries():
    cat = _catalogue(RING_EDGES | {(RING[2], RING[4]): 3, (RING[3], RING[5]): 3})[0]
    rows = _rows(cat)
    assert len(cat.segments) == 4
    assert {_canon_nodes(RING), _canon_nodes(RING[:3] + RING[4:]),
            _canon_nodes(RING[:4] + RING[5:])} == set(rows)
    assert sorted(row['layer'] for row in rows.values()) == [0, 1, 1]


def test_subthreshold_links_and_links_to_excluded_nodes_do_not_cut_chains():
    base = _catalogue(RING_EDGES)[0]
    for extra in ({(RING[2], RING[4]): 2},
                  {(RING[2], ('m7', '+')): 3, (('m7', '+'), RING[4]): 3}):
        cat = _catalogue(RING_EDGES | extra)[0]
        assert cat.segments == base.segments
        assert _rows(cat) == _rows(base)


def _long_repeat_edges(chord=False):
    a, b = ('m1', '+'), ('m2', '+')
    r, s, t = ('m4', '+'), ('m5', '-'), ('m6', '+')
    edges = {(a, r): 100, (b, r): 100, (r, s): 200, (s, t): 200, (t, a): 100, (t, b): 100}
    if chord:
        edges[s, a] = 3
    return edges


def test_split_repeat_keeps_old_compound_walks_and_visit_bounds():
    base = _catalogue(_long_repeat_edges())[0]
    cat = _catalogue(_long_repeat_edges(chord=True))[0]
    old, new = _rows(base), _rows(cat)
    assert len(old) == 3 and len(new) == 5
    _assert_old_rows_preserved(old, new)
    assert [cat.cap[i] for i, c in enumerate(cat.segments) if any(m[0] == 'm4' for m in c['nodes'])] == [2]
    assert [cat.cap[i] for i, c in enumerate(cat.segments) if any(m[0] == 'm6' for m in c['nodes'])] == [2]
    assert any(row['compound'] and row['layer'] == 0 for row in new.values())
    for walk in cat.enumerate()[0]:
        _, transitions = cat.expand(walk)
        actual = collections.Counter(frozenset([a, b]) for a, b, t in transitions if not t.get('continuation'))
        assert max(actual.values()) == 1
        assert all(n <= cat.cap[i] for i, n in collections.Counter(i for i, _ in walk).items())
    master = next(w for w in cat.enumerate()[0] if cat.annotate(w)['compound'] and cat.annotate(w)['layer'] == 0)
    seams = [frozenset([a, b]) for a, b, t in cat.expand(master)[1] if t.get('continuation')]
    assert len(seams) == 2 and len(set(seams)) == 1


def test_real_new_support_recomputes_minor_status_and_caps_at_original_chain_ends():
    a, b, r, s = [(f'm{i}', '+') for i in range(1, 5)]
    edges = {(a, r): 20, (a, s): 80, (b, r): 100, (b, s): 100, (r, a): 120, (s, b): 180}
    base = _catalogue(edges)[0]
    cat = _catalogue(edges | {(a, b): 3})[0]
    before, after = _rows(base), _rows(cat)
    assert len(before) == len(after) == 6
    assert all(cap == 2 for cap in base.cap.values())
    # The new a -> b reads raise aT's real load from 100 to 103, so the 20-read a -> r edge becomes minor.
    assert not base.trans[('m1', 'T')][('m3', 'H')]['minor']
    assert cat.trans[('m1', 'T')][('m3', 'H')]['minor']
    for i, segment in enumerate(cat.segments):
        assert cat.cap[i] == (1 if segment['nodes'][0][0] in ('m1', 'm3') else 2)
    # The r-a chain's true cap drops to one; s-b keeps two even though its artificial cuts each have one exit.
    lost = before.keys() - after.keys()
    assert len(lost) == 2 and all(sum(m[0] == 'm1' for m in nodes) == 2 for nodes in lost)
    assert len(after.keys() - before.keys()) == 2
    assert after[_canon_nodes([a, r])]['layer'] == 1
    assert after[_canon_nodes([a, s, b, s, b, r])]['compound']
    assert all(not t['minor'] for neighbours in cat.trans.values() for t in neighbours.values() if t.get('continuation'))


def test_full_stem_labels_require_contiguous_traversal_and_survive_rotation_and_reverse():
    cat = _catalogue(_long_repeat_edges(chord=True))[0]
    for walk in cat.enumerate()[0]:
        annotation = cat.annotate(walk)
        full = any(m[0] == 'm6' for m in annotation['nodes'])
        assert annotation['long_stems'] == (['L1', 'L2'] if full else [])
        reverse = tuple((i, 'r' if o == 'f' else 'f') for i, o in reversed(walk))
        for oriented in (walk, reverse):
            for start in range(len(oriented)):
                rotated = oriented[start:] + oriented[:start]
                row = cat.annotate(rotated)
                assert row['long_stems'] == annotation['long_stems']
                assert row['bp'] == annotation['bp']
                assert row['layer'] == annotation['layer']
                assert row['compound'] == annotation['compound']


def test_visiting_all_stem_pieces_separately_does_not_count_as_a_full_stem():
    edges = _long_repeat_edges() | {(('m5', '-'), ('m2', '+')): 3, (('m2', '+'), ('m6', '+')): 3}
    cat = _catalogue(edges)[0]
    interrupted = _canon_nodes([('m1', '+'), ('m4', '+'), ('m5', '-'), ('m2', '+'), ('m6', '+')])
    row = _rows(cat)[interrupted]
    assert row['long_stems'] == [] and row['layer'] == 2
    assert not row['compound']


def test_artificial_continuations_are_not_reported_as_new_transitions(tmp_path, monkeypatch):
    cat, paths, regions, zero, longs = _catalogue(_long_repeat_edges(chord=True))
    from mitoweaver import shares
    monkeypatch.setattr(shares, 'run', lambda cat, rows, paths, mt: dict(reference=[None] * len(rows)))
    summary = catalogue.build(cat.g, paths, set(paths), regions, zero, longs, str(tmp_path) + '/')
    assert summary['circuits'] == 5 and summary['segments'] == 4
    assert summary['transitions_major'] == 4 and summary['transitions_minor'] == 1


def test_a_layer_bound_lists_exactly_the_circuits_of_those_layers():
    cat = _catalogue(RING_EDGES | {(RING[2], RING[4]): 3, (RING[3], RING[5]): 3})[0]
    full = {w: cat.annotate(w)['layer'] for w in cat.enumerate()[0]}
    for bound in range(3):
        walks, truncated = cat.enumerate(max_layer=bound)
        assert not truncated and walks == {w for w, layer in full.items() if layer <= bound}


@pytest.mark.parametrize('limit, through, layers', [(4, None, [0, 1, 1]), (3, 0, [0]), (2, 0, [0]), (1, -1, [0])])
def test_past_the_limit_the_catalogue_keeps_the_complete_low_layers(monkeypatch, limit, through, layers):
    """msh1 mutants: 200,000 circuits in search order held no layer-0 circuit; the listing is now complete through
    the highest layer that fits (-1: layer 0 alone does not fit and stays a truncated listing)."""
    monkeypatch.setattr(catalogue, 'MAX_CIRCUITS', limit)
    cat = _catalogue(RING_EDGES | {(RING[2], RING[4]): 3, (RING[3], RING[5]): 3})[0]
    rows, truncated, got = cat.layered_rows()
    assert truncated == (through is not None) and got == through
    assert sorted(r['layer'] for r in rows) == layers
