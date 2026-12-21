"""Why an observed route does not close: the cheapest return and what the reads say about its steps (0.9.17)."""
import types

from mitoweaver.catalogue_closure import Closure
from mitoweaver.graph import UFG

P = lambda n: (n, '+')


def _closure(links, reads, trans=()):
    """links: oriented-node edges; reads: {path tuple: count}; trans: admitted (end, end) pairs"""
    names = {m[0] for edge in links for m in edge}
    g = UFG({n: 'A' * 500 for n in names}, {edge: dict(ov=0, reads=0) for edge in links})
    paths, i = {}, 0
    for path, n in reads.items():
        for _ in range(n):
            paths[f'r{i}#0'] = list(path); i += 1
    t = {}
    for a, b in trans:
        t.setdefault(a, {})[b] = dict(reads=99); t.setdefault(b, {})[a] = dict(reads=99)
    cat = types.SimpleNamespace(g=g, member_of={'R': 'R1'}, trans=t, segments=[], cap={},
                                excluded_node_kinds={})
    return Closure(cat, paths, set(paths))


# x1 -> R -> x2 and y1 -> R -> y2 cross one repeat R; the route x2 -> y1 needs y1 -R- x2 to come back.
LINKS = [(P('x1'), P('R')), (P('R'), P('x2')), (P('y1'), P('R')), (P('R'), P('y2')), (P('x2'), P('y1'))]
ROUTE = ['x2+', 'y1+']


def test_a_return_the_reads_measured_and_did_not_see_is_absent():
    c = _closure(LINKS, {(P('x1'), P('R'), P('x2')): 50, (P('y1'), P('R'), P('y2')): 50, (P('x2'), P('y1')): 40},
                 trans=[(('x2', 'T'), ('y1', 'H'))])
    why = c.explain(ROUTE)
    assert why['closure_block'] == 'absent'
    assert why['closure_detail'] == 'absent R1 y1T~x2H 0/12.5'


def test_a_repeat_no_read_spans_leaves_the_return_untested():
    c = _closure(LINKS, {(P('x2'), P('y1')): 40}, trans=[(('x2', 'T'), ('y1', 'H'))])
    assert c.explain(ROUTE)['closure_block'] == 'untested'


def test_a_dead_end_has_no_return_in_graph():
    c = _closure([(P('a'), P('b'))], {(P('a'), P('b')): 10}, trans=[(('a', 'T'), ('b', 'H'))])
    assert c.explain(['a+', 'b+'])['closure_block'] == 'no_return'


def test_an_admitted_return_is_a_rule_limit():
    links = [(P('a'), P('b')), (P('b'), P('a'))]
    c = _closure(links, {(P('a'), P('b')): 10, (P('b'), P('a')): 10},
                 trans=[(('a', 'T'), ('b', 'H')), (('b', 'T'), ('a', 'H'))])
    why = c.explain(['a+', 'b+'])
    assert why['closure_block'] == 'bound' and why['return_route'] == '.'


def test_an_untested_return_is_preferred_to_one_needing_an_absent_step():
    # two ways back from y1: through R (y1T~x2H measured, 0 reads) or the direct link y1 -> x2 (no reads at its ends)
    links = LINKS + [(P('y1'), P('z')), (P('z'), P('x2'))]
    c = _closure(links, {(P('x1'), P('R'), P('x2')): 50, (P('y1'), P('R'), P('y2')): 50, (P('x2'), P('y1')): 40},
                 trans=[(('x2', 'T'), ('y1', 'H'))])
    why = c.explain(ROUTE)
    assert why['return_route'] == 'z+'


def test_a_zero_is_absent_only_when_poisson_rejects_the_reads_seen():
    from mitoweaver.catalogue_closure import _seen_too_few
    assert _seen_too_few(0, 4.7) and not _seen_too_few(0, 4.5)
    assert not _seen_too_few(2, 4.8)            # P(X <= 2 | 4.8) = 0.14
    assert _seen_too_few(2, 8.5)


def test_a_return_walking_a_single_copy_node_twice_is_not_a_plain_rule_limit():
    # route a -> b; the only way back folds through c: b c d c- ... a (c single copy, cT~dH walked both ways)
    links = [(P('a'), P('b')), (P('b'), P('c')), (P('c'), P('d')), (P('d'), ('d', '-')), (('c', '-'), P('a'))]
    reads = {(P('a'), P('b')): 10, (P('b'), P('c')): 10, (P('c'), P('d')): 10, (P('d'), ('d', '-')): 10,
             (('c', '-'), P('a')): 10}
    trans = [(('a', 'T'), ('b', 'H')), (('b', 'T'), ('c', 'H')), (('c', 'T'), ('d', 'H')), (('d', 'T'), ('d', 'T')),
             (('c', 'H'), ('a', 'H'))]
    c = _closure(links, reads, trans)
    c.cap_of = {'c': 1}
    why = c.explain(['a+', 'b+'])
    assert why['closure_block'] == 'reuse', why
    assert 'c' in why['closure_detail']
