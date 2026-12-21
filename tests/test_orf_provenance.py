"""A failed/replaced ORF stage must never expose its retained historical table to chimeric."""
import json
import os

import pytest

from mitoweaver import chimeric, orfs, orf_provenance as P
from mitoweaver.run import Run


def _fixture(tmp_path, rows=True):
    (tmp_path / 'work').mkdir()
    (tmp_path / 'mt_graph.gfa').write_text('S\tm1\tATGGCTTAA\n')
    (tmp_path / 'reads.tsv').write_text('read\tsource\nr1\tmt\n')
    reads = str(tmp_path / 'work' / 'candidates.fa')
    with open(reads, 'w') as f:
        f.write('>r1\nATGGCTTAA\n')
    row = dict.fromkeys(orfs.COLUMNS, '.')
    row.update(orf='O1', nt='ATGGCTTAA', protein='MA', read_supported=1)
    expected = P.inputs(tmp_path, reads)
    key = dict(inputs=expected, code='fixture')

    def produce():
        orfs.write([row] if rows else [], str(tmp_path / 'orfs.tsv'))
        return dict(orfs=int(rows), read_supported=int(rows), candidate_reads=reads)

    def stage():
        return P.run_checked(tmp_path, reads, produce, expected)

    run = Run(str(tmp_path) + '/', dict(sample='test'))
    result = run.stage('orfs', stage, key=key, cached=True,
                       outputs=[str(tmp_path / 'orfs.tsv')], independent=True,
                       validate=lambda saved: P.reusable(tmp_path, saved, expected))
    run.doc['results']['orfs'] = result
    run.write()
    return reads, expected, key, stage


@pytest.mark.parametrize('rows', [True, False])
def test_complete_orf_provenance_accepts_populated_and_empty_tables(tmp_path, rows):
    reads, *_ = _fixture(tmp_path, rows)
    assert P.require_verified(tmp_path) == reads


def test_failed_stage_keeps_old_table_but_chimeric_refuses_it(tmp_path, monkeypatch, capsys):
    _, _, key, _ = _fixture(tmp_path)
    original = (tmp_path / 'orfs.tsv').read_bytes()
    run = Run(str(tmp_path) + '/', dict(sample='test'))

    def fail():
        raise RuntimeError('forced ORF failure after an earlier successful run')

    with pytest.raises(RuntimeError, match='forced ORF failure'):
        run.stage('orfs', fail, key=key)
    assert (tmp_path / 'orfs.tsv').read_bytes() == original
    assert json.loads((tmp_path / 'mitoweaver.json').read_text())['stages']['orfs']['status'] == 'failed'
    refs = tmp_path / 'references.txt'
    refs.write_text(str(tmp_path) + '\n')
    monkeypatch.setattr(chimeric.shutil, 'which', lambda exe: exe)
    with pytest.raises(SystemExit) as exc:
        chimeric.main(['-r', str(refs), str(tmp_path)])
    assert exc.value.code == 2
    assert 'ORF stage is failed, not done' in capsys.readouterr().err
    assert (tmp_path / 'orfs.tsv').read_bytes() == original


@pytest.mark.parametrize('filename', ['mt_graph.gfa', 'reads.tsv', 'work/candidates.fa'])
def test_changed_input_content_rejected_even_with_unchanged_size_and_mtime(tmp_path, filename):
    _fixture(tmp_path)
    path = tmp_path / filename
    stat = path.stat()
    data = path.read_bytes()
    path.write_bytes(data.replace(b'mt', b'nu') if filename == 'reads.tsv' else data.replace(b'GCT', b'GCC'))
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert path.stat().st_size == stat.st_size
    with pytest.raises(P.ProvenanceError, match='current graph/source/candidate reads differ'):
        P.require_verified(tmp_path)


def test_mutated_output_is_rejected_and_not_reused_by_stage_cache(tmp_path):
    _, expected, key, stage = _fixture(tmp_path)
    path = tmp_path / 'orfs.tsv'
    path.write_text(path.read_text().replace('ATGGCTTAA', 'ATGGCCTAA'))
    with pytest.raises(P.ProvenanceError, match='differs from the completed ORF stage'):
        P.require_verified(tmp_path)
    run = Run(str(tmp_path) + '/', dict(sample='test'))
    result = run.stage('orfs', stage, key=key, cached=True, outputs=[str(path)],
                       validate=lambda saved: P.reusable(tmp_path, saved, expected))
    assert not run.doc['stages']['orfs'].get('reused')
    run.doc['results']['orfs'] = result
    run.write()
    assert P.require_verified(tmp_path)
    assert 'ATGGCTTAA' in path.read_text()


@pytest.mark.parametrize('change,match', [
    ('legacy', 'no supported content provenance'),
    ('running', 'ORF stage is running'),
    ('missing', 'ORF stage is missing'),
    ('key', 'stage key and input provenance do not match'),
    ('result', 'stage and reported result provenance do not match'),
])
def test_missing_or_inconsistent_completion_provenance_is_rejected(tmp_path, change, match):
    _fixture(tmp_path)
    path = tmp_path / 'mitoweaver.json'
    doc = json.loads(path.read_text())
    if change == 'legacy':
        doc['stages']['orfs']['result'].pop('provenance')
    elif change == 'running':
        doc['stages']['orfs']['status'] = 'running'
    elif change == 'missing':
        doc.pop('stages')
    elif change == 'key':
        doc['stages']['orfs']['key'] = '{}'
    else:
        doc['results']['orfs'] = None
    path.write_text(json.dumps(doc))
    with pytest.raises(P.ProvenanceError, match=match):
        P.require_verified(tmp_path)


def test_inputs_changed_during_orf_execution_cannot_publish_provenance(tmp_path):
    reads, expected, _, _ = _fixture(tmp_path)
    result = json.loads((tmp_path / 'mitoweaver.json').read_text())['results']['orfs']

    def produce():
        with open(reads, 'a') as f:
            f.write('>new\nATGGCTTAA\n')
        return result

    with pytest.raises(P.ProvenanceError, match='inputs changed while the stage was running'):
        P.run_checked(tmp_path, reads, produce, expected)


def test_truncated_table_cannot_publish_completed_provenance(tmp_path):
    reads, expected, _, _ = _fixture(tmp_path)
    result = json.loads((tmp_path / 'mitoweaver.json').read_text())['results']['orfs']

    def produce():
        (tmp_path / 'orfs.tsv').write_text('\t'.join(orfs.COLUMNS) + '\nO1\t')
        return result

    with pytest.raises(P.ProvenanceError, match='incomplete row'):
        P.run_checked(tmp_path, reads, produce, expected)


def test_reference_reads_follow_recorded_input_instead_of_retained_work_file(tmp_path):
    reads, *_ = _fixture(tmp_path)
    actual = tmp_path / 'external_candidates.fa'
    actual.write_text('>external\nATGGCCTAA\n')
    path = tmp_path / 'mitoweaver.json'
    doc = json.loads(path.read_text())
    doc['results']['orfs']['candidate_reads'] = str(actual)
    path.write_text(json.dumps(doc))
    assert os.path.isfile(reads)
    assert chimeric._candidates(tmp_path) == str(actual)
    # A missing recorded input is unchecked; it must not silently use the old work file.
    doc['results']['orfs']['candidate_reads'] = str(tmp_path / 'missing.fa')
    path.write_text(json.dumps(doc))
    assert chimeric._candidates(tmp_path) is None


@pytest.mark.parametrize('field,value', [
    ('stages', None), ('stages', []), ('orfs', None), ('orfs', []), ('orfs', 'done'), ('results', []),
])
def test_malformed_completion_record_fails_closed(tmp_path, field, value):
    _fixture(tmp_path)
    path = tmp_path / 'mitoweaver.json'
    doc = json.loads(path.read_text())
    if field == 'orfs':
        doc['stages']['orfs'] = value
    else:
        doc[field] = value
    path.write_text(json.dumps(doc))
    with pytest.raises(P.ProvenanceError, match='cannot verify ORF table'):
        P.require_verified(tmp_path)


@pytest.mark.parametrize('value', [1, [], {}, None, ''])
def test_malformed_candidate_path_cannot_be_a_file_descriptor_or_use_stale_fallback(tmp_path, value):
    _, expected, _, _ = _fixture(tmp_path)
    path = tmp_path / 'mitoweaver.json'
    doc = json.loads(path.read_text())
    result = doc['stages']['orfs']['result']
    result['candidate_reads'] = value
    result['provenance']['inputs']['candidate_reads']['path'] = value
    doc['results']['orfs'] = result
    path.write_text(json.dumps(doc))
    assert P.reusable(tmp_path, result, expected) is False
    with pytest.raises(P.ProvenanceError, match='candidate-read provenance is inconsistent'):
        P.require_verified(tmp_path)
    assert chimeric._candidates(tmp_path) is None


@pytest.mark.parametrize('value', [None, [], 'done'])
def test_malformed_cached_stage_is_rebuilt(tmp_path, value):
    _, expected, key, stage = _fixture(tmp_path)
    path = tmp_path / 'mitoweaver.json'
    doc = json.loads(path.read_text())
    doc['stages']['orfs'] = value
    path.write_text(json.dumps(doc))
    run = Run(str(tmp_path) + '/', dict(sample='test'))
    run.stage('orfs', stage, key=key, cached=True, outputs=[str(tmp_path / 'orfs.tsv')],
              validate=lambda saved: P.reusable(tmp_path, saved, expected))
    assert run.doc['stages']['orfs']['status'] == 'done'
    assert not run.doc['stages']['orfs'].get('reused')
