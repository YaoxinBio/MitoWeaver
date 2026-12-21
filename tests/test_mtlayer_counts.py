"""mtlayer.split counts each original read once per node and per link (0.9.17)."""
from mitoweaver import mtlayer
from mitoweaver.graph import UFG


def test_a_read_counts_once_per_link_however_often_it_passes():
    a, b = ('u0', '+'), ('u1', '+')
    g = UFG({'u0': 'A' * 200, 'u1': 'C' * 200}, {(a, b): dict(ov=0), (b, a): dict(ov=0)})
    paths = {'r1': [a, b, a, b], 'r2#0': [a, b], 'r2#1': [a, b], 'r3': [a, b], 'r4': [b, a]}
    source = {'r1': 'mt', 'r2': 'mt', 'r3': 'mt', 'r4': 'mt'}
    mt, cov, level, node_n, link_n, nuclear = mtlayer.split(g, paths, source, 1000)
    assert link_n[mtlayer.link_key(a, b)]['mt'] == 3       # r1 (twice around), r2 (two pieces), r3
    assert link_n[mtlayer.link_key(b, a)]['mt'] == 2       # r1, r4
    assert node_n['u0']['mt'] == 4
