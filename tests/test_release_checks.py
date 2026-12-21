"""Regression tests for command failures, incomplete runs and input handling."""
import gzip
import json
from pathlib import Path
import subprocess
from types import SimpleNamespace

import pytest

from mitoweaver import candidate_qc, cli, compare, polish, samples, source, tools


@pytest.mark.parametrize('status, stage, graph, expected', [
    ('candidate_inflation', 'done', {}, 'candidate_inflation'),
    (None, 'done', {'mt_reads': 6000}, 'done'),
    ('done', 'done', {'mt_reads': 0}, 'done'),
    (None, 'failed', {}, 'failed'),
    ('running', 'done', {}, 'running'),
])
def test_sample_check(tmp_path, status, stage, graph, expected):
    record = {'stages': {'recruit': {'status': stage}}, 'results': {'mt_graph': graph}}
    if status:
        record['status'] = status
    if expected in ('candidate_inflation', 'done'):
        record['results']['candidate_qc'] = dict(status='candidate_inflation', mt_signal_weak=True)
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(record))
    row = samples.row(tmp_path)
    assert row['status'] == expected
    assert ('< 3000 mt reads' in row['check']) == (graph.get('mt_reads') == 0)
    if expected in ('candidate_inflation', 'done'):
        assert 'candidate_inflation' in row['check'] and 'mt_signal_weak' in row['check']
        assert ('override' in row['check']) == (expected == 'done')
    else:
        assert expected in row['check']


def test_override_warning_describes_continuation():
    result = candidate_qc.evaluate(100, 100)
    assert 'Stopped' in candidate_qc.message(result)
    msg = candidate_qc.message(result, continuing=True)
    assert 'Stopped' not in msg and 'Continuing' in msg


@pytest.mark.parametrize('cmd', ['compare', 'samples'])
def test_help_and_required_arguments(cmd, capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main([cmd, '-h'])
    assert exc.value.code == 0 and 'usage:' in capsys.readouterr().out
    with pytest.raises(SystemExit) as exc:
        cli.main([cmd])
    assert exc.value.code == 2 and 'usage:' in capsys.readouterr().err


def executable(path, script):
    path.write_text('#!/bin/sh\n' + script + '\n')
    path.chmod(0o755)
    return str(path)


@pytest.mark.parametrize('mode', [[], ['--states']])
def test_compare_failure_keeps_previous_files(tmp_path, monkeypatch, capsys, mode):
    work = tmp_path / 'with spaces'
    work.mkdir()
    (work / 'mt_graph.gfa').write_text('S\tn1\tACGT\n')
    (work / 'ends_a.fa').write_text('original')
    result = work / 'comparison.tsv'
    result.write_text('previous')
    before = set(work.iterdir())
    monkeypatch.setenv('PATH', str(tmp_path))
    executable(tmp_path / 'blastn', 'echo tool-error >&2\nexit 7')
    with pytest.raises(SystemExit) as exc:
        cli.main(['compare', *mode, str(work), str(work), str(result)])
    assert exc.value.code == 1 and 'blastn failed with exit code 7' in capsys.readouterr().err
    assert result.read_text() == 'previous' and (work / 'ends_a.fa').read_text() == 'original'
    assert set(work.iterdir()) == before
    executable(tmp_path / 'blastn', 'test -s "$2" && test -s "$4"')
    assert compare.end_map(work, work, work) == {}
    assert set(work.iterdir()) == before


@pytest.mark.parametrize('mapper, sorter', [(8, 0), (0, 9)])
def test_polish_propagates_pipeline_errors(tmp_path, mapper, sorter):
    mm = executable(tmp_path / 'mock mapper', f'exit {mapper}')
    sam = executable(tmp_path / 'mock samtools', f'cat >/dev/null\nexit {sorter}')
    with pytest.raises(subprocess.CalledProcessError) as exc:
        polish.polish(SimpleNamespace(seq={'a': 'ACGT'}), 'sample reads.fa', tmp_path, mm, sam)
    assert exc.value.returncode == (mapper or sorter)


@pytest.mark.parametrize('compressed', [True, False])
def test_candidate_input_and_cleanup(tmp_path, compressed):
    reads = tmp_path / 'reads.fa'
    data = b'>a\r\nACG\r\nA\r\n>b\r\nTT\r\n'
    original = gzip.compress(data) if compressed else data
    reads.write_bytes(original)
    assert candidate_qc.fasta_bases(reads) == (2, 6)
    with pytest.raises(RuntimeError):
        with tools.builder_input(reads, tmp_path) as path:
            assert Path(path).read_bytes() == data
            raise RuntimeError('stop')
    assert list(tmp_path.iterdir()) == [reads] and reads.read_bytes() == original


def test_no_empty_unmatched_probe(tmp_path, monkeypatch):
    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>c\nACGT\n')
    monkeypatch.setattr(source, 'NUC_MIN_OTHER', 1)
    monkeypatch.setattr(source, '_paf', lambda cmd: [])
    monkeypatch.setattr(source, 'core_gene_loci', lambda *args: pytest.fail('no intervals to scan'))
    kept, table, missed = source.eligible_nuclear(str(assembly), [], str(tmp_path / 'out.fa'), core_db='db')
    assert kept == 1 and len(table[0]) == 10 and not missed
    assert not (tmp_path / 'out.fa.unmatched.fa').exists()


def test_candidate_stop_reaches_samples_from_real_run(tmp_path):
    from mitoweaver import run
    fasta = tmp_path / 'assembly.fa'
    fasta.write_text('>c\nACGT\n')
    reads = tmp_path / 'reads.fa.gz'
    reads.write_bytes(gzip.compress(b'>r\r\nACGT\r\n'))
    out = tmp_path / 'output'
    with pytest.raises(SystemExit, match='candidate_inflation'):
        run.main(['--reads', str(reads), '--mt', str(fasta), '--pt', str(fasta),
                  '-g', str(fasta), '-o', str(out), '--max-candidate-gb', '0.000000002'])
    row = samples.row(out)
    assert row['status'] == 'candidate_inflation'
    assert 'candidate_inflation' in row['check'] and '< 3000 mt reads' not in row['check']


def test_documented_summary_columns():
    from mitoweaver import tools
    doc = (Path(tools.HERE) / 'COLUMNS.md').read_text().split('## samples.tsv\n', 1)[1]
    assert all(f'`{name}`' in doc for name in samples.COLUMNS)
