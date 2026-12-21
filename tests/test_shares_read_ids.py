"""Junction and linkage votes count each original read once per cell."""
import collections

import pytest

from mitoweaver import linkage, shares


@pytest.mark.parametrize('kind', ['region', 'zero', 'fork'])
def test_junction_cells_count_original_reads_across_pieces_and_orientations(kind):
    member_of, zero, forks = {}, {}, {}
    if kind == 'region':
        path = [('a', '+'), ('repeat', '+'), ('b', '+')]
        member_of = {'repeat': 'R1'}
        unit, ports = 'R1', ('aT>repeatH', 'bH>repeatT')
    elif kind == 'zero':
        path = [('a', '+'), ('b', '+')]
        zero = {frozenset([('a', 'T'), ('b', 'H')]): 'Z1'}
        unit, ports = 'Z1', ('aT', 'bH')
    else:
        path = [('a', '+'), ('b', '+')]
        forks = {'L1': ('a', 'T')}
        unit, ports = 'L1', ('aT', 'bH>aT')
    paths = {'read#raw#0': path + path, 'read#raw#1': list(linkage._flip_path(path)),
             'read#other#0': path, 'excluded#0': path}
    obs, strata = shares.groups(paths, set(paths) - {'excluded#0'}, member_of, zero, forks)
    cell = ('J', unit, frozenset(ports))
    assert obs == {('J', unit): collections.Counter({cell: 2})}
    assert not strata


def test_one_original_read_can_support_different_junction_cells():
    a = [('a', '+'), ('repeat', '+'), ('b', '+')]
    b = [('a', '+'), ('repeat', '+'), ('c', '+')]
    paths = {'read#0': a + b, 'read#1': list(linkage._flip_path(a)), 'read#2': b}
    obs, _ = shares.groups(paths, set(paths), {'repeat': 'R1'}, {}, {})
    assert obs == {('J', 'R1'): collections.Counter({
        ('J', 'R1', frozenset(['aT>repeatH', 'bH>repeatT'])): 1,
        ('J', 'R1', frozenset(['aT>repeatH', 'cH>repeatT'])): 1,
    })}


def test_linkage_cells_keep_one_original_read_per_cell_across_pieces():
    path = [('a', '+'), ('r', '+'), ('b', '+'), ('s', '+'), ('c', '+')]
    other = path[:-1] + [('d', '+')]
    paths = {'read#0': path, 'read#1': list(linkage._flip_path(path)), 'read#2': other}
    obs, strata = shares.groups(paths, set(paths), {'r': 'R1', 's': 'R2'}, {}, {})
    key = ('R1', 'bH>rT', (('b', '+'),), 'bT>sH', 'R2')
    assert strata == {key}
    assert obs[('L', key)] == {
        ('L', key, ('aT>rH', 'cH>sT')): 1,
        ('L', key, ('aT>rH', 'dH>sT')): 1,
    }


def test_groups_exclude_pieces_outside_the_mt_read_set():
    path = [('a', '+'), ('r', '+'), ('b', '+')]
    assert shares.groups({'read#0': path}, set(), {'r': 'R1'}, {}, {}) == ({}, set())
