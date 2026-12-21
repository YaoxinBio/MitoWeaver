import json
import os

import pytest

from mitoweaver import oatk, report, samples
from mitoweaver.run import _content_key, _path_key


def _doc(circuits=1, truncated=False):
    return dict(sample='S', mitoweaver=dict(version='0.9.14'), stages={}, warnings=[],
                results=dict(reads=dict(mt=9000), mt_graph=dict(mt_reads=9000),
                             circuits=dict(circuits=circuits, by_layer={}, compound=0, contradicted=0,
                                           transitions_major=0, transitions_minor=0, truncated=truncated,
                                           max_circuits=200000, share_fit=None, share_groups_unpassed=0,
                                           share_skipped='catalogue truncated' if truncated else
                                           'no circuits' if not circuits else None,
                                           catalogue_status='truncated' if truncated else
                                           'empty' if not circuits else 'complete')))


def test_zero_circuits_are_reported_as_empty_not_truncated(tmp_path):
    doc = _doc(circuits=0)
    doc['results']['circuits'].update(coverage_status='complete', unpassed_observed_cells=2,
                                     unpassed_observed_unique_reads=10, unpassed_observed_cell_support=20)
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert '**Catalogue status: empty**' in text
    assert 'share_ref is not estimated: no circuits' in text
    assert 'catalogue is truncated' not in text
    assert '**2 observed cells are not covered**' in text and '10 distinct original reads' in text
    assert 'not proof' in text


def test_truncated_coverage_has_no_definitive_unpassed_cell_count(tmp_path):
    doc = _doc(truncated=True)
    doc['results']['circuits'].update(coverage_status='partial', coverage_observed_cells_covered=3,
                                     coverage_observed_cells_not_seen=4, unpassed_observed_cells=None)
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert '**Catalogue coverage is partial**' in text
    assert 'not established unpassed cells' in text
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    row = samples.row(tmp_path)
    assert row['catalogue_status'] == 'truncated' and row['unpassed_observed_cells'] == '.'


def _core():
    rows = [dict(gene=gene, sequence_status='present', structure_status='connected', nodes=['m1'],
                 best_hit_model_fraction=.7) for gene in oatk.CORE]
    return dict(status='done', core_genes_of=24, present=24, partial=0, not_detected=[], dead_end=[],
                genes=rows, catalogue_status='complete')


def test_final_graph_diagnostics_replace_bait_only_check_without_hiding_dead_ends(tmp_path):
    doc = _doc()
    doc['warnings'] = ["Oatk's mt contigs carry 23 of 24 core mt genes (missing ccmB)"]
    doc['results']['core_genes'] = core = _core()
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    assert samples.row(tmp_path)['check'] == 'ok'
    core['dead_end'] = ['ccmB']
    next(g for g in core['genes'] if g['gene'] == 'ccmB')['structure_status'] = 'dead-end'
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    assert 'core-profile evidence on dead-end nodes: ccmB' in samples.row(tmp_path)['check']
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert '| ccmB | present | dead-end |' in text
    assert 'does not repair a structural gap' in text
    assert 'not thresholds certifying a complete CDS' in text


def test_annotation_support_cache_tracks_path_content_and_original_ids():
    paths = {'r1#0': [('m1', '+'), ('m2', '+')], 'r2#0': [('m1', '+')]}
    assert _path_key(paths, set(paths)) == _path_key(dict(reversed(list(paths.items()))), set(paths))
    key = _path_key(paths, set(paths))
    paths['r1#0'][-1] = ('m2', '-')
    assert _path_key(paths, set(paths)) != key


def test_generated_graph_cache_detects_same_size_and_mtime_content_change(tmp_path):
    graph = tmp_path / 'graph.gfa'
    graph.write_text('S\tm1\tACGT\n')
    times, before = graph.stat(), _content_key(graph)
    graph.write_text('S\tm1\tTGCA\n')
    os.utime(graph, ns=(times.st_atime_ns, times.st_mtime_ns))
    assert graph.stat().st_size == times.st_size and graph.stat().st_mtime_ns == times.st_mtime_ns
    assert _content_key(graph) != before


def test_pipeline_freezes_primary_nuclear_eligibility_and_rechecks_oatk_manifests(tmp_path, monkeypatch):
    from mitoweaver import run
    files = {}
    for name in ('raw', 'reads', 'nuclear', 'primary_mt', 'primary_pt', 'combined_mt'):
        path = tmp_path / (name + '.fa')
        path.write_text('>' + name + '\nACGT\n')
        files[name] = str(path)
    calls, eligibility = [], []
    def fake_oatk(*args, **kwargs):
        calls.append(kwargs['evidence_dir'])
        return files['combined_mt'], files['primary_pt'], dict(
            primary_mt=files['primary_mt'], primary_pt=files['primary_pt'], core_genes=24, core_genes_of=24,
            c_factor=5)
    class StopAtClassification(Exception):
        pass
    def capture(nuclear, organelles, *args):
        eligibility.append(organelles)
        raise StopAtClassification()
    monkeypatch.setattr(run.oatk, 'run', fake_oatk)
    monkeypatch.setattr(run.source, 'eligible_nuclear', capture)
    monkeypatch.setattr(run, '_programs', lambda a: dict(nhmmscan='fake', minimap2='fake', samtools='fake'))
    monkeypatch.setattr(run, '_profiles', lambda *a: 'fake-profiles')
    monkeypatch.setattr(run, '_code', lambda *a, **k: 'fake-code')
    monkeypatch.setattr(run, '_revision', lambda: 'test')
    out = tmp_path / 'out'
    args = ['-i', files['raw'], '--reads', files['reads'], '-g', files['nuclear'],
            '--nuclear-depth', '10', '-o', str(out)]
    for _ in range(2):
        with pytest.raises(StopAtClassification):
            run.main(args)
    assert len(calls) == 2   # done top-level stage cannot bypass attempt/output hash verification on resume
    assert eligibility == [[files['primary_mt'], files['primary_pt']]] * 2
    source_key = json.loads(json.loads((out / 'mitoweaver.json').read_text())['stages']['source']['key'])
    assert source_key['mt'] == _content_key(files['combined_mt'])
    assert source_key['eligibility_mt'] == _content_key(files['primary_mt'])


@pytest.mark.parametrize('value', ['0', '-1', 'nan', 'inf'])
def test_invalid_explicit_depth_is_rejected_before_any_pipeline_stage(tmp_path, value, capsys):
    from mitoweaver import run
    with pytest.raises(SystemExit) as error:
        run.main(['-g', 'nonexistent.fa', '-o', str(tmp_path), '--nuclear-depth=' + value])
    assert error.value.code == 2
    assert '--nuclear-depth must be finite and positive' in capsys.readouterr().err


@pytest.mark.parametrize('truncated', [False, True])
def test_report_counts_structures_separately_from_concrete_allele_paths(tmp_path, truncated):
    doc = _doc(circuits=4, truncated=truncated)
    doc['results']['circuits'].update(structural_circuits=1, structural_by_layer={'0': 1}, by_layer={'0': 4},
                                     structural_catalogue_file='catalogue_structures.tsv',
                                     variant_representation_status='represented')
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert '1 layer-0 structural closed walks' in text
    assert '4 layer-0 concrete sequence paths' in text
    assert ('incomplete counts seen so far' in text) == truncated
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    row = samples.row(tmp_path)
    assert row['layer0_structures'] == 1 and row['layer0_circuits'] == 4


@pytest.mark.parametrize('stage,products', [
    ('core_genes', ['core_genes.json', 'core_gene_scan/queries.fa']),
    ('bubble_audit', ['bubble_audit/events.jsonl', 'bubble_audit/schema.json']),
])
def test_missing_diagnostic_output_rebuilds_even_when_prior_stages_were_reused(tmp_path, stage, products):
    from mitoweaver.run import Run
    outputs = [tmp_path / name for name in products]
    calls = []
    def produce():
        calls.append(stage)
        for path in outputs:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('verified output')
        return dict(generation=len(calls))
    for missing, expected in [(False, 1), (False, 1), (True, 2)]:
        if missing:
            outputs[-1].unlink()
        current = Run(str(tmp_path) + '/', {})
        current.stage('unchanged_input', lambda: None, key='input', cached=True)
        result = current.stage(stage, produce, key='same-code-and-inputs', cached=True, outputs=outputs)
        assert result == dict(generation=expected)
        assert all(path.is_file() for path in outputs)
    assert calls == [stage, stage]


def test_truncated_segment_report_does_not_claim_absence_from_closed_walks(tmp_path):
    doc = _doc(truncated=True)
    doc['results']['circuits']['segments_off_layer0'] = [
        dict(nodes='m1+', bp=100, in_higher_layer=True),
        dict(nodes='m2+', bp=100, in_higher_layer=False),
    ]
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert 'not been seen on any enumerated circuit: m2+' in text
    assert 'unenumerated walks may still cover these segments or put them on layer 0' in text
    assert 'every closed walk through them needs' not in text
    assert 'lie on no circuit at all' not in text


def test_skipped_catalogue_does_not_report_stale_circuit_file(tmp_path):
    doc = _doc()
    del doc['results']['circuits']
    (tmp_path / 'circuits.tsv').write_text('circuit\tlayer\tbp\tuntestable\nC_old\t0\t123\t1\n')
    report.write(str(tmp_path) + '/', doc)
    assert 'C_old' not in (tmp_path / 'README.md').read_text()
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    row = samples.row(tmp_path)
    assert row['catalogue_status'] == 'not_run' and row['layer0_lengths_kb'] == '.'


@pytest.mark.parametrize('through', [0, 2])
def test_a_catalogue_past_the_limit_reports_its_complete_layers(tmp_path, through):
    doc = _doc(circuits=4, truncated=True)
    doc['results']['circuits'].update(structural_circuits=1, structural_by_layer={'0': 1}, by_layer={'0': 4},
                                     structural_catalogue_file='catalogue_structures.tsv', complete_through_layer=through,
                                     variant_representation_status='represented')
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert f'complete for layers 0..{through}' in text and 'incomplete counts seen so far' not in text
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    assert f'complete through layer {through}' in samples.row(tmp_path)['check']


def test_reads_table_writes_the_reclassified_source(tmp_path):
    from mitoweaver import report
    (tmp_path / 'src.tsv').write_text('read\tsource\tnuc_only_bp\tshared_bp\tmt_edits_kb\tnuc_edits_kb\n'
                                      'r1\tmt\t0\t5000\t0.1\t0.1\nr2\tmt\t0\t5000\t0.1\t0.1\n')
    report.reads_table(str(tmp_path / 'src.tsv'), str(tmp_path / 'reads.tsv'), None, {'r2': 'nuclear_numt'})
    rows = [l.split('\t')[:2] for l in (tmp_path / 'reads.tsv').read_text().splitlines()[1:]]
    assert rows == [['r1', 'mt'], ['r2', 'nuclear_numt']]
