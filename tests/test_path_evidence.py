import hashlib
import json
import shutil

import pytest

from mitoweaver import evidence, reference, report


def _build(tmp_path):
    build = tmp_path / 'work' / 'build'
    (build / 'lossless').mkdir(parents=True)
    (build / 'read_paths.tsv').write_text('read\tpath\tread_coords\n'
                                          'r1\tn0+:0-0;n1+:0-0;n3+:0-0\t0-3;3-6;6-9\n'
                                          'r2\t.\t.\n')
    (build / 'unitig_landmarks.tsv').write_text(
        'unitig\trank\tvertex\torient\tlength\n' +
        ''.join(f'n{i}\t0\t{i}\t0\t3\n' for i in range(4)))
    (build / 'arcs.tsv').write_text('from_unitig\tfrom_rank\tfrom_dir\tto_unitig\tto_rank\tto_dir\treads\tov\tgap\n')
    (build / 'unitigs.fa').write_text('>n0\nAAA\n>n1\nCCC\n>n2\nGGG\n>n3\nTTT\n')
    (build / 'build.json').write_text('{"k": 51, "min_count": 3}\n')
    # r1 observed the weak vertex 1; carrying replaced it with the heavier vertex 2.
    (build / 'lossless' / 'read_nodes.tsv').write_text('read\tpath\nr1\tu0+\nr2\t.\n')
    (build / 'lossless' / 'node_states.tsv').write_text('node\tlength\tstates\nu0\t9\t0,4,6\n')
    (build / 'lossless' / 'graph.gfa').write_text('H\tVN:Z:1.0\nS\tu0\tAAAGGGTTT\tLN:i:9\n')
    (build / 'lossless' / 'summary.json').write_text('{"nodes": 1}\n')
    return build


def test_paths_and_decoding_survive_removal_of_work(tmp_path):
    build = _build(tmp_path)
    destination = tmp_path / 'evidence'
    original = {relative: (build / source).read_bytes() for relative, source in evidence.FILES.items()}
    result = evidence.export(build, destination)
    shutil.rmtree(tmp_path / 'work')
    manifest = json.loads((destination / 'manifest.json').read_text())
    for relative, content in original.items():
        assert (destination / relative).read_bytes() == content
        assert manifest['files'][relative] == dict(bytes=len(content), sha256=hashlib.sha256(content).hexdigest())
    ust, _, _ = reference.load(destination / 'observed')
    observed = dict(reference.read_state_paths(destination / 'observed', ust))
    assert observed == {'r1': [0, 2, 6], 'r2': []}
    carried_states = (destination / 'carried/node_states.tsv').read_text().splitlines()[1].split('\t')[2]
    assert carried_states == '0,4,6'         # never rewrite the raw observation to agree with the projection
    assert manifest['carried']['sequence_phase_evidence'] is False
    assert result['observed'] != result['carried']


def test_missing_source_leaves_previous_bundle_intact(tmp_path):
    build = _build(tmp_path)
    destination = tmp_path / 'evidence'
    evidence.export(build, destination)
    before = {p.relative_to(destination): p.read_bytes() for p in destination.rglob('*') if p.is_file()}
    (build / 'read_paths.tsv').write_text('changed, incomplete build\n')
    (build / 'arcs.tsv').unlink()
    with pytest.raises(FileNotFoundError, match='arcs.tsv'):
        evidence.export(build, destination)
    assert before == {p.relative_to(destination): p.read_bytes() for p in destination.rglob('*') if p.is_file()}


def test_copy_failure_does_not_publish_mixed_evidence(tmp_path, monkeypatch):
    build = _build(tmp_path)
    destination = tmp_path / 'evidence'
    evidence.export(build, destination)
    old_manifest = (destination / 'manifest.json').read_bytes()
    old_paths = (destination / 'observed/read_paths.tsv').read_bytes()
    (build / 'read_paths.tsv').write_text('read\tpath\tread_coords\nr1\t.\t.\n')
    copy = shutil.copyfile

    def fail_on_arcs(src, dst):
        if src.name == 'arcs.tsv':
            raise OSError('copy interrupted')
        return copy(src, dst)

    monkeypatch.setattr(evidence.shutil, 'copyfile', fail_on_arcs)
    with pytest.raises(OSError, match='copy interrupted'):
        evidence.export(build, destination)
    assert (destination / 'manifest.json').read_bytes() == old_manifest
    assert (destination / 'observed/read_paths.tsv').read_bytes() == old_paths


def test_refresh_updates_paths_and_checksums(tmp_path):
    build = _build(tmp_path)
    destination = tmp_path / 'evidence'
    evidence.export(build, destination)
    revised = b'read\tpath\tread_coords\nr1\t.\t.\n'
    (build / 'read_paths.tsv').write_bytes(revised)
    evidence.export(build, destination)
    manifest = json.loads((destination / 'manifest.json').read_text())
    assert (destination / 'observed/read_paths.tsv').read_bytes() == revised
    assert manifest['files']['observed/read_paths.tsv']['sha256'] == hashlib.sha256(revised).hexdigest()


def test_report_distinguishes_observations_from_carried_phase(tmp_path):
    doc = dict(sample='S', mitoweaver=dict(version='0.9.14'), results=dict(path_evidence=dict(directory='evidence/')))
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert 'evidence/observed/read_paths.tsv' in text
    assert 'evidence/carried/read_nodes.tsv' in text
    assert 'must not be used to infer observed sequence-allele support or phase' in text
    assert 'Retain `evidence/`' in text


def test_old_report_does_not_claim_an_export_exists(tmp_path):
    doc = dict(sample='S', mitoweaver=dict(version='0.9.13'), results={})
    report.write(str(tmp_path) + '/', doc)
    assert '| evidence/ |' not in (tmp_path / 'README.md').read_text()


def test_bubble_audit_and_raw_carry_survive_work_removal_with_checksums(tmp_path):
    build = _build(tmp_path)
    audit = tmp_path / 'work/bubble_audit'
    audit.mkdir()
    for name in evidence.BUBBLE_AUDIT_FILES:
        (audit / name).write_bytes(('retained ' + name).encode())
    for name in ('bubble_events.tsv', 'bubble_carries.tsv'):
        (build / 'lossless' / name).write_text('raw ' + name)
    destination = tmp_path / 'evidence'
    result = evidence.export(build, destination, bubble_audit=audit)
    manifest = json.loads((destination / 'manifest.json').read_text())
    assert manifest['schema'] == 'mitoweaver-path-evidence-2' and result['files'] == 21
    assert manifest['bubbles']['sequence_phase_evidence'] is False
    shutil.rmtree(tmp_path / 'work')
    for relative, info in manifest['files'].items():
        data = (destination / relative).read_bytes()
        assert info == dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
    assert (destination / 'bubbles/raw_carries.tsv').read_text() == 'raw bubble_carries.tsv'
