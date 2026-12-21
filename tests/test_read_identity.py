"""One nonempty read ID names one input record in native counts and Python path tables."""
import csv
import json
import os
from pathlib import Path
import random
import shlex
import shutil
import subprocess
import sys

import pytest

from mitoweaver import graph, reference


@pytest.fixture(scope='module')
def native_builder(tmp_path_factory):
    supplied = os.environ.get('MW_BUILD_TEST_BINARY')
    if supplied:
        assert Path(supplied).is_file(), supplied
        return Path(supplied)
    source = Path(__file__).resolve().parents[1] / 'native' / 'mw_build.cpp'
    if not source.is_file():               # conda's test bundle has the installed binary, not native sources
        installed = shutil.which('mw-build')
        if installed:
            return Path(installed)
        pytest.skip('native sources or an installed mw-build are required')
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    if not compiler or shutil.which(compiler[0]) is None:
        pytest.skip('a C++ compiler is required for native read-ID checks')
    binary = tmp_path_factory.mktemp('read_identity_native') / 'mw-build'
    flags = shlex.split(os.environ.get('CXXFLAGS', '-O1 -Wall -Wextra'))
    libraries = ['-lstdc++fs'] if sys.platform == 'linux' else []
    result = subprocess.run(compiler + flags + ['-std=c++17', '-DMW_VERSION="test"',
                             str(source), '-o', str(binary), '-pthread'] + libraries,
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    return binary


def _run(binary, reads, out, options):
    return subprocess.run([str(binary), '--reads', str(reads), '--out', str(out)]
                          + list(map(str, options)), capture_output=True, text=True, timeout=45)


@pytest.fixture(scope='module')
def native_graph(native_builder, tmp_path_factory):
    root = tmp_path_factory.mktemp('read_identity_graph')
    seq = ''.join(random.Random(29).choices('ACGT', k=2400))
    reads = root / 'reads.fa'
    names = ['read', '"quoted"', 'quoted'] + [f'r{i}' for i in range(3, 100)]
    reads.write_text(''.join(f'>{name} description\n{seq}\n' for name in names))
    out = root / 'build'
    result = _run(native_builder, reads, out, ['--k', 21, '--no-hpc', '--lossless'])
    assert result.returncode == 0, result.stderr
    return dict(root=root, reads=reads, out=out, seq=seq, names=names)


def _options(mode, sample):
    if mode.startswith('thread'):
        opts = ['--thread', sample['out'], '--threads', 2]
    elif mode == 'recruit':
        opts = ['--recruit', '--bait', f"mt={sample['reads']}", '--k', 21, '--threads', 2]
    else:
        opts = ['--lossless'] if mode == 'lossless' else []
    if mode.endswith('ledger'):
        opts.append('--evidence-ledger')
    return opts


@pytest.mark.parametrize('mode', ['build', 'lossless', 'build-ledger', 'thread', 'thread-ledger', 'recruit'])
@pytest.mark.parametrize('bad_id', ['duplicate-identical', 'duplicate-conflicting', 'empty', 'blank', 'empty-crlf'])
def test_native_rejects_invalid_read_ids(native_builder, native_graph, tmp_path, mode, bad_id):
    """Check before sampling/counting, including reads that would never hit the bait/graph."""
    seq = native_graph['seq']
    if bad_id.startswith('duplicate'):
        other = seq if bad_id == 'duplicate-identical' else 'N' * len(seq)
        text = f'>r0 first description\n{seq}\n>r0 second description\n{other}\n'
        error = 'duplicate read ID: r0'
    else:
        header = {'empty': '>\n', 'blank': '> \t\n', 'empty-crlf': '>\r\n'}[bad_id]
        text = header + 'NNNN\n'
        error = 'empty read ID'
    reads = tmp_path / 'bad.fa'
    reads.write_bytes(text.encode())
    out = tmp_path / 'out'
    result = _run(native_builder, reads, out, _options(mode, native_graph))
    assert result.returncode == 2
    assert error in result.stderr
    for product in ['build.json', 'read_paths.tsv', 'lossless/read_nodes.tsv', 'thread_summary.json',
                    'recruit.json', 'hits.tsv', 'recruited.fa', 'recruited.ids', 'occurrences.bin']:
        assert not (out / product).exists(), product


@pytest.mark.parametrize('mode', ['thread', 'thread-ledger', 'recruit'])
def test_native_rejects_duplicate_across_read_batches(native_builder, native_graph, tmp_path, mode):
    """No graph/bait hits, and the repeated ID is in the next 20,000-record batch."""
    reads = tmp_path / 'batches.fa'
    reads.write_text(''.join(f'>r{i}\nN\n' for i in range(20000)) + '>r0\nN\n')
    out = tmp_path / 'out'
    result = _run(native_builder, reads, out, _options(mode, native_graph))
    assert result.returncode == 2
    assert 'duplicate read ID: r0' in result.stderr
    assert not (out / 'thread_summary.json').exists()
    assert not (out / 'recruit.json').exists()
    assert not (out / 'hits.tsv').exists()
    assert not (out / 'occurrences.bin').exists()


def test_distinct_ids_with_identical_sequences_keep_all_votes(native_graph):
    """Sequence equality is not read identity; even the literal ID 'read' must survive loading."""
    out, names = native_graph['out'], native_graph['names']
    assert json.loads((out / 'build.json').read_text())['n_reads'] == len(names)
    for table in ['unitig_landmarks.tsv', 'arcs.tsv']:
        with open(out / table) as f:
            counts = [int(row['reads']) for row in csv.DictReader(f, delimiter='\t')]
        assert counts and set(counts) == {len(names)}
    _, native_paths = graph.load(out)
    expected = reference.run(out)
    reference_paths = {r: [None if x is None else (f'u{x[0]}', x[1]) for x in p]
                       for r, p in expected['reads'].items()}
    assert list(native_paths) == names
    assert native_paths == reference_paths


@pytest.mark.parametrize('ledger', [False, True])
def test_thread_keeps_unique_read_ids(native_builder, native_graph, tmp_path, ledger):
    mode = 'thread-ledger' if ledger else 'thread'
    out = tmp_path / 'out'
    result = _run(native_builder, native_graph['reads'], out, _options(mode, native_graph))
    assert result.returncode == 0, result.stderr
    assert json.loads((out / 'thread_summary.json').read_text())['n_reads'] == 100
    with open(out / 'read_paths.tsv') as f:
        assert [row['read'] for row in csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE)] == native_graph['names']


def test_recruit_keeps_bait_contig_name_scopes_separate(native_builder, native_graph, tmp_path):
    """The read and two distinct bait files may all use the same identifier."""
    reads = tmp_path / 'reads.fa'
    reads.write_text(f">shared\r\n{native_graph['seq']}\r\n")
    bait1, bait2 = tmp_path / 'bait1.fa', tmp_path / 'bait2.fa'
    bait1.write_text(reads.read_text())
    bait2.write_text(reads.read_text())
    out = tmp_path / 'out'
    result = _run(native_builder, reads, out,
                  ['--recruit', '--bait', f'mt={bait1}', '--bait', f'pt={bait2}', '--k', 21])
    assert result.returncode == 0, result.stderr
    meta = json.loads((out / 'recruit.json').read_text())
    assert meta['n_reads'] == meta['recruited'] == meta['recruited_by_more_than_one_bait'] == 1
    assert (out / 'recruited.ids').read_text() == 'shared\n'


@pytest.mark.parametrize('loader', [graph.load, reference.run])
@pytest.mark.parametrize('rows,error', [
    ('r0\t.\nr0\t.\n', 'duplicate read ID: r0'),
    ('read\t.\nread\t.\n', 'duplicate read ID: read'),
    ('\t.\n', 'empty read ID'),
    ('r0\t.\n \t.\n', 'empty read ID'),
])
def test_python_rejects_invalid_ids_in_old_builds(tmp_path, loader, rows, error):
    """Never silently overwrite duplicate paths or lose a data row named 'read'."""
    (tmp_path / 'unitig_landmarks.tsv').write_text('unitig\trank\tvertex\torient\tlength\n')
    (tmp_path / 'arcs.tsv').write_text('from_unitig\tfrom_rank\tfrom_dir\tto_unitig\tto_rank\tto_dir\treads\tov\tgap\n')
    (tmp_path / 'read_paths.tsv').write_text('read\tpath\n' + rows)
    (tmp_path / 'lossless').mkdir()
    (tmp_path / 'lossless' / 'graph.gfa').write_text('H\tVN:Z:1.0\n')
    (tmp_path / 'lossless' / 'read_nodes.tsv').write_text('read\tpath\n' + rows)
    with pytest.raises(SystemExit, match=error):
        loader(tmp_path)
