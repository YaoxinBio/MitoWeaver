"""Check the bundled C sources and exercise the file and pipe readers."""
import os
from pathlib import Path
import shlex
import subprocess
import sys

import pytest


SRC = Path(__file__).resolve().parents[1] / 'third_party/oatk/src'
CC = shlex.split(os.environ.get('CC', 'cc'))
INCLUDES = ['-I' + str(Path(sys.prefix) / 'include')]


def test_oatk_compiler_diagnostics():
    flags = ['-Werror=format', '-Werror=deprecated-declarations']
    if 'clang' in subprocess.check_output(CC + ['--version'], text=True).lower():
        flags += ['-Werror=absolute-value', '-Werror=sometimes-uninitialized']
    sources = sorted(str(f) for f in SRC.glob('*.c'))
    subprocess.run(CC + INCLUDES + flags + ['-fsyntax-only'] + sources, check=True)


@pytest.fixture(scope='module')
def reader(tmp_path_factory):
    binary = tmp_path_factory.mktemp('oatk_reader') / 'reader'
    subprocess.run(CC + ['-D_KO_MAIN', str(SRC / 'kopen.c'), '-o', str(binary)], check=True)
    return binary


@pytest.mark.parametrize('cmd', ['<printf sample', '<printf "%s" sample'])
def test_pipe_input(reader, cmd):
    assert subprocess.check_output([reader, cmd], timeout=10) == b'sample'


def test_pipe_preserves_multiple_arguments_with_repeated_whitespace(reader):
    # A plain command takes the direct spawn path, without shell punctuation.
    result = subprocess.check_output([reader, '<  echo   first\t   second  '], timeout=10)
    assert result == b'first second\n'


def test_pipe_and_file_are_distinct(reader, tmp_path):
    path = tmp_path / 'file with spaces'
    path.write_bytes(b'file input')
    assert subprocess.check_output([reader, path], timeout=10) == path.read_bytes()
    for cmd in ['<', '<  ', '<missing_oatk_test_program']:
        result = subprocess.run([reader, cmd], timeout=10, capture_output=True)
        assert result.returncode == 1 and not result.stdout


@pytest.fixture(scope='module')
def converter(tmp_path_factory):
    binary = tmp_path_factory.mktemp('oatk_path') / 'path_to_fasta'
    lib = str(Path(sys.prefix) / 'lib')
    sources = ['path_to_fasta.c', 'path.c', 'graph.c', 'hmmannot.c', 'misc.c', 'kalloc.c', 'kopen.c']
    subprocess.run(CC + INCLUDES + [str(SRC / f) for f in sources] +
                   ['-o', str(binary), '-L' + lib, '-Wl,-rpath,' + lib, '-lm', '-lz', '-lpthread'],
                   check=True)
    return binary


@pytest.mark.parametrize('record', ['S', 'S\tu1', 'S\tu1\t', 'S\t\tACGT'])
def test_malformed_segment_fails_cleanly(converter, tmp_path, record):
    graph = tmp_path / 'bad.gfa'
    graph.write_text(record + '\n')
    result = subprocess.run([converter, graph, 'u1+'], capture_output=True, timeout=10)
    assert result.returncode == 1 and b'failed to parse GFA file: S-line at line 1' in result.stderr
    assert not result.stdout


def test_valid_segment_output(converter, tmp_path):
    graph = tmp_path / 'valid.gfa'
    graph.write_text('S\tu1\tACGT\tLN:i:4\tKC:i:12\n')
    output = subprocess.check_output([converter, graph, 'u1+'], timeout=10)
    assert output == b'>ctg000001l\tlength=4 wlength=12.0 nv=1 circular=false path=u1+\nACGT\n'
