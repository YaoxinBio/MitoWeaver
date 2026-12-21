"""Bubble length eligibility uses the selected graph witnesses, not search-distance proxies."""
import csv
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

import pytest

from mitoweaver import bubbles, reference as R


def diamond(first_gap=0, heavy_length=550, weak_length=550, first_overlap=0,
            last_overlap=0, anchor_length=3000, flip=False, both_first_overlap=0):
    lens = [anchor_length, heavy_length, weak_length, anchor_length]
    edges = [(0, 2, 100, first_overlap or both_first_overlap, 0), (2, 6, 100, last_overlap, 0),
             (0, 4, 60, both_first_overlap, first_gap), (4, 6, 60, 0, 0)]
    arcs = [dict(s=a ^ flip, t=b ^ flip, reads=n, ov=ov, gap=gap, arc_id=f'a{i}')
            for i, (a, b, n, ov, gap) in enumerate(edges)]
    return lens, arcs


def run_graph(lens, arcs):
    g = R.Graph(arcs)
    for a in R.skip_arcs(g, arcs):
        g.remove(a['s'], a['t'])
    events = []
    result = R.simplify(g, list(range(2 * len(lens))), dict(enumerate(lens)), events)
    return g, events, result


def span(path, lens, arcs):
    g = R.Graph(arcs)
    return lens[path[0] >> 1] + sum(lens[b >> 1] + g.arc(a, b)['gap'] - g.arc(a, b)['ov']
                                   for a, b in zip(path, path[1:]))


@pytest.mark.parametrize('difference,popped', [(99, True), (100, True), (101, False), (250, False)])
@pytest.mark.parametrize('flip', [False, True])
def test_first_edge_difference_uses_complete_witness_at_boundary(difference, popped, flip):
    lens, arcs = diamond(first_gap=difference, flip=flip)
    _, events, result = run_graph(lens, arcs)
    assert bool(events) == popped
    assert result[-1]['bulge_arcs'] == int(popped)
    if events:
        b, = events
        assert abs(b['weak_span_bp'] - b['major_span_bp']) == difference
        for kind in ['weak', 'major']:
            assert b[kind + '_span_bp'] == span(b[kind + '_path'], lens, arcs)
    # Both forward branch-to-merge bounded searches see 550 bp: the omitted edge
    # alone made the old 250 bp counterexample pass its <=100 rule.
    assert lens[1] == lens[2] == 550


def test_first_edge_can_compensate_an_old_reach_difference_above_100():
    lens, arcs = diamond(heavy_length=800, first_overlap=250)
    _, events, _ = run_graph(lens, arcs)
    b, = events
    assert abs(b['weak_reach_bp'] - b['major_reach_bp']) == 250
    assert b['weak_span_bp'] == b['major_span_bp'] == 6550


def test_internal_negative_step_is_not_silently_clamped_in_path_length():
    lens, arcs = diamond(heavy_length=50, weak_length=50, last_overlap=300)
    # Search distances 0 vs50 would pass the old predicate; signed full spans
    # are5750 vs6050. Adding only the first edge to clamped distances still fails.
    assert max(0, lens[1] - 300) == 0 and lens[2] == 50
    assert span([0, 2, 6], lens, arcs) == 5750
    assert span([0, 4, 6], lens, arcs) == 6050
    _, events, result = run_graph(lens, arcs)
    assert not events and result[-1]['bulge_arcs'] == 0


def test_common_long_anchors_do_not_change_the_search_limit_or_difference():
    lens, arcs = diamond(first_gap=100, anchor_length=10000)
    _, events, _ = run_graph(lens, arcs)
    b, = events
    assert b['weak_reach_bp'] == b['major_reach_bp'] == 550
    assert b['weak_span_bp'] == 20650 and b['major_span_bp'] == 20550


def test_nonpositive_coordinate_witness_is_ineligible_and_counted():
    lens, arcs = diamond(anchor_length=100, both_first_overlap=900)
    _, events, result = run_graph(lens, arcs)
    assert not events and result[-1]['bubble_invalid_coordinate_candidates'] > 0


def test_signed_offsets_keep_zero_cost_search_cycle_finite_and_do_not_recurse():
    class G:
        def arc(self, tail, head):
            return dict(ov=107, gap=0)
    out = {(0, '+'): [(0, '-', 5, 0, 1)], (0, '-'): [(0, '+', 5, 1, 0)]}
    prev, steps = {}, {}
    dist = R.reach(G(), out, [105], (0, '+'), 3000, prev=prev, steps=steps)
    assert dist == {(0, '+'): 0, (0, '-'): 0}
    assert R._selected_offsets((0, '+'), prev, steps) == {(0, '+'): 0, (0, '-'): -2}
    # A reach tree can exceed Python's recursion limit; accumulation is iterative.
    prev = {i: i - 1 for i in reversed(range(1, 5000))}
    assert R._selected_offsets(0, prev, {i: -2 for i in prev})[4999] == -9998


@pytest.fixture(scope='module')
def graph_harness(tmp_path_factory):
    source = Path(__file__).resolve().parents[1] / 'native/mw_build.cpp'
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    if not source.is_file() or not compiler or shutil.which(compiler[0]) is None:
        pytest.skip('native source and C++ compiler are required for direct synthetic graph parity')
    root = tmp_path_factory.mktemp('bubble_span_harness')
    harness = root / 'graph.cpp'
    harness.write_text('#define main mw_build_cli_main\n#include ' + json.dumps(str(source)) + '\n#undef main\n' + r'''
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    std::ifstream input(argv[1]); size_t nv, ne; input >> nv >> ne;
    std::vector<Vertex> vertices(nv);
    for (Vertex &v : vertices) { size_t len; input >> len; v.sequence.assign(len, 'A'); v.reads = v.coverage = 100; }
    std::vector<Arc> arcs(ne);
    for (Arc &a : arcs) {
        input >> a.from >> a.to >> a.reads >> a.overlap_forward >> a.gap_forward; a.coverage = a.reads;
        long right = static_cast<long>(vertices[a.to >> 1].sequence.size()) - a.overlap_forward + a.gap_forward;
        long left = static_cast<long>(vertices[a.from >> 1].sequence.size()) - a.overlap_forward + a.gap_forward;
        a.extension_forward.assign(std::max(0L, right), 'A'); a.extension_reverse.assign(std::max(0L, left), 'T');
    }
    return lossless_stage(std::string(argv[2]) + "/", vertices, arcs, {}, {}, 3);
}
''')
    binary = root / 'graph'
    flags = shlex.split(os.environ.get('CXXFLAGS', '-O1 -Wall -Wextra'))
    libs = ['-lstdc++fs'] if sys.platform == 'linux' else []
    p = subprocess.run(compiler + flags + ['-std=c++17', '-DMW_VERSION="test"', str(harness), '-o', str(binary), '-pthread'] + libs,
                       capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, p.stderr
    return binary


@pytest.mark.parametrize('options', [dict(first_gap=99), dict(first_gap=100), dict(first_gap=101), dict(first_gap=250),
                                    dict(heavy_length=800, first_overlap=250),
                                    dict(heavy_length=50, weak_length=50, last_overlap=300),
                                    dict(first_gap=100, anchor_length=10000), dict(first_gap=100, flip=True),
                                    dict(anchor_length=100, both_first_overlap=900)])
def test_cpp_reference_complete_span_predicate_and_ledger_match(graph_harness, tmp_path, options):
    lens, arcs = diamond(**options)
    inp = tmp_path / 'graph.txt'; build = tmp_path / 'build'; build.mkdir()
    inp.write_text(f'{len(lens)} {len(arcs)}\n' + ' '.join(map(str, lens)) + '\n' +
                   ''.join(' '.join(str(a[k]) for k in ['s', 't', 'reads', 'ov', 'gap']) + '\n' for a in arcs))
    proc = subprocess.run([str(graph_harness), str(inp), str(build)], capture_output=True, text=True, timeout=20)
    assert proc.returncode == 0, proc.stderr
    (build / 'unitig_landmarks.tsv').write_text('unitig\trank\tvertex\tpos_start\tpos_end\tcount\treads\torient\tlength\n' +
        ''.join(f'n{i}\t0\t{i}\t0\t{length}\t100\t100\t0\t{length}\n' for i, length in enumerate(lens)))
    (build / 'unitigs.fa').write_text(''.join(f'>n{i}\n' + 'A' * length + '\n' for i, length in enumerate(lens)))
    with open(build / 'arcs.tsv', 'w') as f:
        fields = ['arc_id', 'from_unitig', 'from_rank', 'from_dir', 'to_unitig', 'to_rank', 'to_dir', 'reads', 'ov', 'gap', 'ext']
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n'); w.writeheader()
        for a in arcs:
            w.writerow(dict(arc_id=a['arc_id'], from_unitig=f'n{a["s"] >> 1}', from_rank=0, from_dir='-' if a['s'] & 1 else '+',
                            to_unitig=f'n{a["t"] >> 1}', to_rank=0, to_dir='-' if a['t'] & 1 else '+',
                            reads=a['reads'], ov=a['ov'], gap=a['gap'], ext='A' * a['gap'] or '.'))
    (build / 'read_paths.tsv').write_text('read\tpath\n')
    result = R.run(build, audit=True)
    out = tmp_path / 'reference'; out.mkdir(); R.write_bubble_audit(result, out)
    for name in ['bubble_events.tsv', 'bubble_carries.tsv']:
        assert (out / name).read_bytes() == (build / 'lossless' / name).read_bytes()
    actual = json.loads((build / 'lossless/summary.json').read_text())
    assert actual['bubble_invalid_coordinate_candidates'] == result['counts']['bubble_invalid_coordinate_candidates']
    with open(build / 'lossless/node_states.tsv') as f:
        nodes = [(int(r['length']), list(map(int, r['states'].split(',')))) for r in csv.DictReader(f, delimiter='\t')]
    assert nodes == list(zip(result['lens'], result['nodes']))
    bubbles.export(build, tmp_path / 'audit')  # independently recomputes each full witness span from raw arcs
