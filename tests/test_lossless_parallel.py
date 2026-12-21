"""Ordered parallel searches must preserve every output byte of the serial oracle."""
import json
import os
from pathlib import Path
import random
import shlex
import subprocess
import sys

import pytest

PRODUCTS = ('graph.gfa', 'node_states.tsv', 'read_nodes.tsv', 'bubble_events.tsv',
            'bubble_carries.tsv', 'summary.json')
HARNESS = r'''
#define main mitoweaver_cli_main
#include SOURCE
#undef main
int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ifstream in(argv[1]); size_t nv, ne, nr; in >> nv >> ne >> nr;
    std::vector<Vertex> vertices(nv);
    for (Vertex &v : vertices) { size_t n; in >> n; v.sequence.assign(n, 'A'); v.reads = v.coverage = 100; }
    std::vector<Arc> arcs(ne);
    for (Arc &a : arcs) {
        in >> a.from >> a.to >> a.reads >> a.overlap_forward >> a.gap_forward; a.coverage = a.reads;
        long r = static_cast<long>(vertices[a.to >> 1].sequence.size()) - a.overlap_forward + a.gap_forward;
        long l = static_cast<long>(vertices[a.from >> 1].sequence.size()) - a.overlap_forward + a.gap_forward;
        a.extension_forward.assign(std::max(0L,r), 'A'); a.extension_reverse.assign(std::max(0L,l), 'T');
    }
    std::vector<std::vector<uint64_t>> reads(nr); std::vector<std::string> names;
    for (size_t i = 0; i < nr; ++i) {
        size_t n; in >> n; reads[i].resize(n);
        for (auto &st : reads[i]) in >> st;
        names.push_back("r" + std::to_string(i));
    }
#ifdef LEGACY
    return lossless_stage(std::string(argv[2])+"/", vertices, arcs, reads, names, 3);
#else
    return lossless_stage(std::string(argv[2])+"/", vertices, arcs, reads, names, 3, std::stoi(argv[3]));
#endif
}
'''


@pytest.fixture(scope='module')
def parallel_harnesses(tmp_path_factory):
    root = tmp_path_factory.mktemp('parallel_harness')
    sources = {'parallel': Path(__file__).resolve().parents[1]/'native/mw_build.cpp'}
    if os.environ.get('MW_BASELINE_CPP'):
        sources['legacy'] = Path(os.environ['MW_BASELINE_CPP'])
    binaries = {}
    for label, source in sources.items():
        inp = root/(label+'.cpp')
        inp.write_text(HARNESS.replace('SOURCE', json.dumps(str(source))))
        exe = root/label
        flags = shlex.split(os.environ.get('CXXFLAGS', '-O2'))
        command = shlex.split(os.environ.get('CXX', 'c++')) + flags + ['-std=c++17', '-pthread',
                   '-DMW_VERSION="parity-test"', str(inp), '-o', str(exe)]
        if label == 'legacy': command += ['-DLEGACY']
        if sys.platform == 'linux': command += ['-lstdc++fs']
        p = subprocess.run(command, capture_output=True, text=True, timeout=180)
        assert p.returncode == 0, p.stderr
        binaries[label] = exe
    return binaries


def write_graph(path, lengths, arcs, reads=()):
    path.write_text(f'{len(lengths)} {len(arcs)} {len(reads)}\n' + ' '.join(map(str,lengths))+'\n' +
                   ''.join(' '.join(map(str,edge))+'\n' for edge in arcs) +
                   ''.join(str(len(read))+' '+' '.join(map(str,read))+'\n' for read in reads))


def compare_case(binaries, tmp_path, lengths, arcs, reads=()):
    inp = tmp_path/'case.txt'; write_graph(inp, lengths, arcs, reads)
    outputs = []
    runs = [('parallel', 1), ('parallel', 2), ('parallel', 8), ('parallel', 8)]
    if 'legacy' in binaries: runs.insert(0, ('legacy', 1))
    for i, (label, threads) in enumerate(runs):
        out = tmp_path/str(i); out.mkdir()
        p = subprocess.run([str(binaries[label]), str(inp), str(out), str(threads)],
                           capture_output=True, text=True, timeout=30)
        assert p.returncode == 0, p.stderr
        outputs.append({f:(out/'lossless'/f).read_bytes() for f in PRODUCTS})
    for output in outputs[1:]:
        assert output == outputs[0]


@pytest.mark.parametrize('seed', range(36))
def test_random_graphs_byte_identical(parallel_harnesses, tmp_path, seed):
    rng = random.Random(seed)
    n = 18 + seed % 17
    lengths = [rng.choice([50, 550, 1050, 3000]) for _ in range(n)]
    edges = {}
    for _ in range(n * 3):
        s, t = rng.randrange(n*2), rng.randrange(n*2)
        key = min((s,t), (t^1,s^1))
        if key in edges: continue
        edges[key] = (*key, rng.choice([2,3,5,20,60,100]), rng.choice([0,30,100,500]), rng.choice([0,10,100]))
    arcs = list(edges.values())
    reads = [[e[0],e[1]] for e in arcs] + [[], [0], [0,0]]
    compare_case(parallel_harnesses, tmp_path, lengths, arcs, reads)


@pytest.mark.parametrize('gap', [0,99,100,101,250])
@pytest.mark.parametrize('flip', [0,1])
def test_nested_forks_carry_and_boundary(parallel_harnesses, tmp_path, gap, flip):
    lengths=[3000,550,550,550,3000,550,550,3000]
    arcs=[(0,2,100,0,0),(0,4,60,0,gap),(0,6,55,0,0),
          (2,8,100,0,0),(4,8,60,0,0),(6,8,55,0,0),
          (8,10,100,0,0),(8,12,60,0,0),(10,14,100,0,0),(12,14,60,0,0)]
    arcs=[(s^flip,t^flip,n,o,g) for s,t,n,o,g in arcs]
    reads=[[s^flip for s in r] for r in [[0,2,8,10,14],[0,4,8,12,14],[0,6,8,10,14]]]
    reads += [[s^1 for s in reversed(r)] for r in reads]
    compare_case(parallel_harnesses,tmp_path,lengths,arcs,reads)


def test_empty_graph(parallel_harnesses,tmp_path):
    compare_case(parallel_harnesses,tmp_path,[],[],[[]])
