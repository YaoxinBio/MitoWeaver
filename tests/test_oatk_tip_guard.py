"""C-level regression for the vendored Oatk protected-tip competitor predicate."""
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

import pytest


@pytest.fixture(scope='module')
def tip_binary(tmp_path_factory):
    root = Path(__file__).resolve().parents[1]
    src = root / 'third_party/oatk/src'
    compiler = shlex.split(os.environ.get('CC', 'cc'))
    if not src.is_dir() or not compiler or not shutil.which(compiler[0]):
        pytest.skip('requires the vendored Oatk source and a C compiler')
    binary = tmp_path_factory.mktemp('oatk_tip') / 'tip'
    command = compiler + ['-O1', '-std=gnu11', '-I' + str(src),
                          str(root / 'tests/oatk_tip_harness.c'), str(src / 'graph.c'),
                          str(src / 'misc.c'), str(src / 'kalloc.c'), '-lm', '-o', str(binary)]
    run = subprocess.run(command, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return binary


def _fixture(length=1000, coverage=100, other_length=100, other_coverage=100, deleted=False):
    # Two tips enter a long terminal node. The longer/stronger tip is protected;
    # after removing the small tip the joined chain exceeds the unchanged cutoff.
    nodes = {0: (length, coverage), 1: (20000, 100), 2: (other_length, other_coverage)}
    links = [(0, 2, 0), (4, 2, 0)]
    if deleted:
        nodes[3] = (20000, 100)
        links.append((6, 2, 0))
    return nodes, links


def _run(binary, tmp_path, nodes, links, protect=1, deleted=None):
    count = max(nodes) + 1
    arcs = {}
    for a, b, overlap in links:
        arcs[a, b] = arcs[b ^ 1, a ^ 1] = overlap
    path = tmp_path / 'graph.tsv'
    with path.open('w') as out:
        out.write(f'{count} {len(arcs)}\n')
        for i in range(count):
            length, coverage = nodes.get(i, (0, 0))
            out.write(f'{i} {length} {coverage} {int(i not in nodes)}\n')
        for (a, b), overlap in sorted(arcs.items()):
            out.write(f'{a} {b} {overlap} 100\n')
    args = [str(binary), str(path), str(protect)]
    if deleted is not None:
        args += [str(i) for i in deleted]
    return set(json.loads(subprocess.check_output(args, text=True)))


def _renumber(nodes, links, target, reverse):
    def node(i):
        return target if i == 0 else 0 if i == target else i
    def end(i):
        return 2 * node(i >> 1) + ((i & 1) ^ reverse)
    return ({node(i): value for i, value in nodes.items()},
            [(end(a), end(b), overlap) for a, b, overlap in links], end)


@pytest.mark.parametrize('target', [0, 1, 37])
@pytest.mark.parametrize('reverse', [0, 1])
def test_protection_does_not_depend_on_oriented_node_id(tip_binary, tmp_path, target, reverse):
    nodes, links, _ = _renumber(*_fixture(), target, reverse)
    assert target not in _run(tip_binary, tmp_path, nodes, links)


@pytest.mark.parametrize('target', [0, 1, 37])
@pytest.mark.parametrize('reverse', [0, 1])
def test_short_tip_deletion_does_not_depend_on_oriented_node_id(tip_binary, tmp_path, target, reverse):
    nodes, links, _ = _renumber(*_fixture(length=50), target, reverse)
    assert target in _run(tip_binary, tmp_path, nodes, links)


@pytest.mark.parametrize('target', [0, 1, 37])
@pytest.mark.parametrize('reverse', [0, 1])
def test_deleted_branch_cannot_defeat_protection(tip_binary, tmp_path, target, reverse):
    nodes, links, end = _renumber(*_fixture(deleted=True), target, reverse)
    assert target not in _run(tip_binary, tmp_path, nodes, links, deleted=(end(3), end(7)))


@pytest.mark.parametrize('kwargs,protect,removed', [
    ({'length': 50}, 1, True),                 # a genuinely shorter tip
    ({'coverage': 1, 'other_coverage': 20}, 1, True),  # 2 * weighted length == competitor
    ({'coverage': 2, 'other_coverage': 20}, 1, False),
    ({'length': 100}, 1, True),                # equal lengths still satisfy <=
    ({'length': 10000, 'other_length': 11000}, 1, True),
    ({'length': 10001, 'other_length': 11000}, 1, False),
    ({}, 0, True),                            # caller can still disable protection
])
def test_existing_deletion_thresholds_are_preserved(tip_binary, tmp_path, kwargs, protect, removed):
    assert (0 in _run(tip_binary, tmp_path, *_fixture(**kwargs), protect=protect)) == removed


def test_the_last_node_of_a_multi_node_tip_excludes_its_reverse(tip_binary, tmp_path):
    nodes = {0: (600, 100), 3: (500, 100), 1: (20000, 100), 2: (100, 100)}
    deleted = _run(tip_binary, tmp_path, nodes, [(0, 6, 0), (6, 2, 0), (4, 2, 0)])
    assert not ({0, 3} & deleted)


def test_cycle_is_not_a_tip(tip_binary, tmp_path):
    assert not _run(tip_binary, tmp_path, {0: (1000, 100)}, [(0, 0, 0)])
