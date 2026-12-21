"""Attempt-level provenance prevents stale assembly outputs from bypassing new bait rules."""
import json
from pathlib import Path

import pytest

from mitoweaver import baits, oatk, tools
from test_mitoweaver import _fake_oatk, _oatk_db


@pytest.fixture
def attempt(tmp_path):
    db = _oatk_db(tmp_path)
    binary = _fake_oatk(tmp_path, '1.0-ufg+' + tools.OATK_REVISION)
    arguments = dict(tool=oatk.identity(binary), raw=str(tmp_path / 'reads.fa'),
                     prefix=str(tmp_path / 'out' / 'S'), threads=1, nhmmscan=str(tmp_path / 'nhmmscan'),
                     dbs=[str(Path(db) / f'angiosperm_{kind}.fam') for kind in ('mito', 'pltd')], k=1001, c=5)
    return arguments


def _calls(tmp_path):
    return (tmp_path / 'cf.txt').read_text().splitlines()


def test_content_matched_attempt_reuses_assembly_and_records_raw_contract(tmp_path, attempt):
    first = oatk._attempt(**attempt)
    before = Path(first['mt']).stat().st_mtime_ns
    second = oatk._attempt(**attempt)
    assert not first['reused'] and second['reused']
    assert _calls(tmp_path) == ['5'] and Path(second['mt']).stat().st_mtime_ns == before
    saved = json.loads(Path(first['provenance_file']).read_text())
    assert saved['inputs']['raw']['path'] == attempt['raw']
    assert 'metadata-preserving' in saved['raw_identity_contract']
    assert saved['outputs']['.mito.gfa'] == baits.sha256(attempt['prefix'] + '.mito.gfa')


@pytest.mark.parametrize('changed', ['raw', 'k', 'c', 'binary', 'scanner', 'profile', 'pressed_profile', 'output', 'manifest'])
def test_changed_inputs_and_poisoned_outputs_are_not_silently_reused(tmp_path, attempt, changed):
    oatk._attempt(**attempt)
    if changed == 'raw':
        with open(attempt['raw'], 'a') as f:
            f.write('A\n')
    elif changed in ('k', 'c'):
        attempt[changed] = 301 if changed == 'k' else 3
    elif changed in ('binary', 'scanner'):
        path = attempt['tool']['path'] if changed == 'binary' else attempt['nhmmscan']
        with open(path, 'a') as f:
            f.write('\n# identity changed\n')
    elif changed == 'profile':
        with open(attempt['dbs'][0], 'a') as f:
            f.write('# changed profile\n')
    elif changed == 'pressed_profile':
        Path(attempt['dbs'][0] + '.h3m').write_bytes(b'changed effective model')
    elif changed == 'output':
        with open(attempt['prefix'] + '.annot_mito.txt', 'a') as f:
            f.write('# output was changed\n')
    else:
        Path(attempt['prefix'] + '.attempt.json').write_text('[]\n')
    current = oatk._attempt(**attempt)
    assert not current['reused'] and len(_calls(tmp_path)) == 2
    assert oatk._attempt(**attempt)['reused']


def test_legacy_contigs_without_provenance_are_rebuilt(tmp_path, attempt):
    first = oatk._attempt(**attempt)
    Path(first['provenance_file']).unlink()
    assert not oatk._attempt(**attempt)['reused']
    assert len(_calls(tmp_path)) == 2


def test_failed_rerun_leaves_previous_artifacts_and_manifest_untouched(tmp_path, attempt):
    first = oatk._attempt(**attempt)
    watched = [first['provenance_file'], first['mt'], first['pt'], attempt['prefix'] + '.annot_mito.txt',
               str(Path(attempt['prefix']).parent / 'oatk.log')]
    before = {name: Path(name).read_bytes() for name in watched}
    Path(attempt['tool']['path']).write_text('#!/bin/sh\necho "intentional failed rerun"\nexit 4\n')
    with pytest.raises(RuntimeError, match='previous artifacts were not reused'):
        oatk._attempt(**attempt)
    assert all(Path(name).read_bytes() == data for name, data in before.items())
    assert 'intentional failed rerun' in Path(attempt['prefix'] + '.failed.log').read_text()


def test_negative_rerun_cannot_inherit_previous_mito_contigs(tmp_path, attempt):
    first = oatk._attempt(**attempt)
    _fake_oatk(tmp_path, '1.0-ufg+' + tools.OATK_REVISION, {5: 0})
    empty = oatk._attempt(**attempt)
    assert empty['mt'] is None and empty['core_genes'] == 0
    assert not Path(first['mt']).exists()
    assert empty['provenance']['status'] == 'no_mitochondrial_bait'
    assert oatk._attempt(**attempt)['reused']


def test_supplement_preparation_runs_again_without_reassembling_matches(tmp_path, attempt, monkeypatch):
    arguments = [attempt['raw'], str(Path(attempt['prefix']).parent), 'S', 1, attempt['tool']['path'],
                 attempt['nhmmscan'], str(Path(attempt['dbs'][0]).parent)]
    mt, _, first = oatk.run(*arguments)
    original = baits.prepare
    called = []
    def changed(*args, **kw):
        called.append(True)
        result, summary = original(*args, **kw)
        return result, dict(summary, supplementation_rule_test_marker=True)
    monkeypatch.setattr(baits, 'prepare', changed)
    again, _, second = oatk.run(*arguments)
    assert called == [True] and _calls(tmp_path) == ['5'] and mt == again
    assert second['supplementation_rule_test_marker'] and second['attempts'][0]['reused']


def test_input_mutation_during_assembly_cannot_publish_matching_provenance(tmp_path, attempt, monkeypatch):
    run = oatk.subprocess.run
    def changed(*args, **kwargs):
        result = run(*args, **kwargs)
        with open(attempt['raw'], 'a') as f:
            f.write('A\n')
        return result
    monkeypatch.setattr(oatk.subprocess, 'run', changed)
    with pytest.raises(RuntimeError, match='inputs changed during assembly'):
        oatk._attempt(**attempt)
    assert not Path(attempt['prefix'] + '.attempt.json').exists()
    assert not Path(attempt['prefix'] + '.mito.ctg.fasta').exists()
