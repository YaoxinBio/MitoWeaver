"""Verify passage prefiltering against an exhaustive event-pair oracle, not another filter."""
import collections
import itertools
import random

from mitoweaver import graph, junctions, linkage, shares


def exhaustive(nodes, member_of, zero, forks, keys):
    ring = nodes + nodes
    events = linkage.events(ring, member_of, zero, forks)
    result = collections.Counter(('J', e[0], frozenset(e[1:3])) for e in events if e[3] < len(nodes))
    for a, b in itertools.combinations(events, 2):
        if not (a[3] < len(nodes) and b[3] < a[3] + len(nodes) and b[3] >= a[4] and a[0] != b[0]):
            continue
        route = tuple(ring[a[4] + 1:b[3]])
        alternatives = [((a[0], a[2], route, b[1], b[0]), (a[1], b[2])),
                        ((b[0], b[1], linkage._flip_path(route), a[2], a[0]), (b[2], a[1]))]
        key, cell = min(alternatives)
        if key in keys:
            result['L', key, cell] += 1
    return result


def test_exact_counters_for_random_ordered_routes_reverse_rings_and_overlap_events():
    rng = random.Random(12093)
    for _ in range(100):
        nodes = [(f'm{rng.randrange(12)}', rng.choice('+-')) for _ in range(rng.randrange(3, 45))]
        member = {f'm{i}': 'R' + str(rng.randrange(4)) for i in range(7)}
        zero = {}
        for a, b in zip(nodes, nodes[1:] + nodes[:1]):
            if rng.random() < .4:
                zero[frozenset(((a[0], junctions._end_out(a)), (b[0], junctions._end_in(b))))] = 'Z' + str(rng.randrange(4))
        forks = {'L' + str(i): ('m' + str(i), rng.choice('HT')) for i in range(4)}
        ring = nodes + nodes
        paths = {f'r{i}#0': ring[i:i + len(nodes)] for i in range(min(5, len(nodes)))}
        _, observed_keys = shares.group_reads(paths, set(paths), member, zero, forks)
        limited = shares._StrataKeys(key for i, key in enumerate(sorted(observed_keys)) if i % 2)
        for keys in (observed_keys, limited, set()):
            for walk in (nodes, nodes[2:] + nodes[:2], [graph.flip(node) for node in reversed(nodes)]):
                assert shares._passages(walk, member, zero, forks, keys) == exhaustive(walk, member, zero, forks, keys)


def test_no_irrelevant_route_is_spelled_for_unmatched_unit_port_metadata(monkeypatch):
    nodes = [('m1', '+'), ('m2', '+'), ('m3', '+'), ('m4', '+')]
    zero = {frozenset((('m1', 'T'), ('m2', 'H'))): 'Z1',
            frozenset((('m3', 'T'), ('m4', 'H'))): 'Z2'}
    keys = shares._StrataKeys([('Z1', 'absent', (), 'absent', 'Z2')])
    expected = exhaustive(nodes, {}, zero, {}, keys)
    monkeypatch.setattr(linkage, '_flip_path', lambda *a: (_ for _ in ()).throw(AssertionError('irrelevant route')))
    assert shares._passages(nodes, {}, zero, {}, keys) == expected
