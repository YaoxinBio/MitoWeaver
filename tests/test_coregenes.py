"""Homology evidence must not silently become gene-completeness or molecule claims."""
import json
from pathlib import Path
import subprocess

import pytest

from mitoweaver import coregenes, oatk
from mitoweaver.graph import UFG


def _graph(edges=(), lengths=None):
    lengths = lengths or {'m1': 100}
    return UFG({n: ('ACGT' * (length // 4 + 1))[:length] for n, length in lengths.items()},
               {edge: dict(ov=0, reads=3) for edge in edges})


def _table(tmp_path, rows):
    path = tmp_path / 'hits.tbl'
    # HMMER: target, accession, query, accession, model/query/envelope coordinates,
    # model length, strand, E-value, score, bias, description.
    path.write_text('\n'.join(' '.join(map(str, row)) for row in rows) + '\n')
    return path


def _hit(query, hf=10, ht=70, af=20, at=80, ef=18, et=82, model=100, strand='+', e=1e-30, gene='ccmB'):
    return [gene, '-', query, '-', hf, ht, af, at, ef, et, model, strand, e, 100, 0, '-']


def _rows(hits, model=100):
    return {r['gene']: r for r in coregenes.summarise(hits, dict.fromkeys(oatk.CORE, model))}


def test_profile_denominator_is_read_from_database_without_a_fraction_cutoff(tmp_path):
    path = tmp_path / 'db.fam'
    path.write_text(''.join(f'NAME {gene}\nLENG 100\n//\n' for gene in oatk.CORE))
    assert coregenes.profile_lengths(path) == dict.fromkeys(oatk.CORE, 100)
    g = _graph()
    records, _ = coregenes.queries(g, 100)
    hits = coregenes.parse_hits(_table(tmp_path, [_hit('N_m1', hf=40, ht=60, at=40, et=42)]), records, g)
    row = _rows(hits)['ccmB']
    assert row['sequence_status'] == 'present' and row['best_hit_model_fraction'] == .21
    assert row['completeness'] == hits[0]['completeness'] == 'not_established'
    assert row['structure_status'] == row['status'] == 'dead-end'


@pytest.mark.parametrize('row', [
    _hit('N_m1', hf=40, ht=80, af=1, at=41, ef=1, et=43),
    _hit('N_m1', hf=40, ht=80, af=100, at=60, ef=100, et=58, strand='-'),
    _hit('N_m1', hf=1, ht=60, af=41, at=100, ef=39, et=100),
    _hit('N_m1', hf=1, ht=60, af=60, at=1, ef=62, et=1, strand='-'),
])
def test_model_truncation_at_either_oriented_query_boundary_is_partial(tmp_path, row):
    g = _graph()
    records, _ = coregenes.queries(g, 100)
    hits = coregenes.parse_hits(_table(tmp_path, [row]), records, g)
    assert hits[0]['boundary_truncated']
    assert _rows(hits)['ccmB']['sequence_status'] == 'partial'


def test_disconnected_partial_hits_do_not_add_up_to_a_complete_locus(tmp_path):
    g = _graph(lengths={'m1': 50, 'm2': 50})
    records, _ = coregenes.queries(g, 100)
    hits = coregenes.parse_hits(_table(tmp_path, [
        _hit('N_m1', hf=1, ht=50, af=1, at=50, ef=1, et=50),
        _hit('N_m2', hf=51, ht=100, af=1, at=50, ef=1, et=50),
    ]), records, g)
    row = _rows(hits)['ccmB']
    assert row['sequence_status'] == 'partial'
    assert row['model_intervals'] == [(1, 50), (51, 100)]
    assert row['completeness'] == 'not_established'


def test_weak_hits_are_retained_for_audit_but_not_counted_as_detected(tmp_path):
    g = _graph()
    records, _ = coregenes.queries(g, 100)
    hits = coregenes.parse_hits(_table(tmp_path, [_hit('N_m1', e=1e-5)]), records, g)
    assert len(hits) == 1 and not hits[0]['credible']
    assert _rows(hits)['ccmB']['sequence_status'] == 'not_detected'
    assert _rows(hits)['ccmB']['hits'] == []


def test_three_node_hit_requires_whole_walk_support_not_independent_edges(tmp_path):
    a, b, c = [('m1', '+'), ('m2', '+'), ('m3', '+')]
    g = _graph([(a, b), (b, c)], {'m1': 40, 'm2': 40, 'm3': 40})
    window = coregenes._window(g, (a, b, c), 0, 100)
    table = _table(tmp_path, [_hit('Q', af=20, at=100, ef=18, et=102)])
    independent = {f'a{i}#0': [a, b] for i in range(3)} | {f'b{i}#0': [b, c] for i in range(3)}
    hit = coregenes.parse_hits(table, {'Q': window}, g, independent)[0]
    assert hit['whole_walk_reads'] == 0 and hit['sequence_status'] == 'partial'
    assert hit['evidence'] == 'graph_candidate'
    duplicates = {'r0#0': [a, b, c], 'r0#1': [a, b, c], 'r1#0': [a, b, c]}
    assert coregenes.parse_hits(table, {'Q': window}, g, duplicates)[0]['whole_walk_reads'] == 2
    supported = {f'r{i}#0': [a, b, c] for i in range(3)}
    hit = coregenes.parse_hits(table, {'Q': window}, g, supported)[0]
    assert hit['whole_walk_reads'] == 3 and hit['sequence_status'] == 'present'
    assert hit['evidence'] == 'read_supported_graph_walk'
    assert hit['completeness'] == 'not_established'


def test_read_windows_follow_observed_contexts_without_enumerating_branch_combinations():
    a, b, c, d = [(f'm{i}', '+') for i in range(1, 5)]
    g = _graph([(a, b), (b, c), (b, d)], {f'm{i}': 40 for i in range(1, 5)})
    records, _ = coregenes.queries(g, 100, {'read#0': [a, b, c]})
    windows = [r['walk'] for r in records.values() if r['kind'] == 'window']
    assert [a, b, c] in windows
    assert [a, b, d] not in windows


def test_reverse_node_mapping_keeps_forward_node_coordinates(tmp_path):
    a, b = ('m1', '-'), ('m2', '+')
    g = _graph([(a, b)], {'m1': 40, 'm2': 30})
    g.links[a, b]['ov'] = 7
    window = coregenes._window(g, (a, b), 0, 20)
    hits = coregenes.parse_hits(_table(tmp_path, [_hit('Q', af=5, at=35, ef=3, et=37)]), {'Q': window}, g)
    assert hits[0]['locations'] == [dict(node='m1', start=0, end=16, strand='-'),
                                     dict(node='m2', start=7, end=22, strand='+')]


def test_inexact_graph_overlap_cannot_be_upgraded_by_carried_path_support(tmp_path):
    a, b = ('m1', '+'), ('m2', '+')
    g = UFG({'m1': 'A' * 40, 'm2': 'C' * 40}, {(a, b): dict(ov=5, reads=3)})
    window = coregenes._window(g, (a, b), 0, 100)
    hits = coregenes.parse_hits(_table(tmp_path, [_hit('Q', af=10, at=65, ef=8, et=67)]), {'Q': window}, g,
                               {f'r{i}#0': [a, b] for i in range(3)})
    assert hits[0]['whole_walk_reads'] == 3 and not hits[0]['join_exact']
    assert hits[0]['evidence'] == 'graph_candidate'


def test_unmappable_overlap_is_reported_instead_of_silently_spelled():
    a, b = ('m1', '+'), ('m2', '-')
    g = UFG({'m1': 'A' * 40, 'm2': 'T' * 40}, {(a, b): dict(ov=42, reads=3)})
    records, skipped = coregenes.queries(g, 100)
    assert len(records) == 2 and skipped == [[a, b]]


def test_circuit_coverage_decodes_json_walks_and_matches_the_circular_cut(tmp_path):
    a, b, c = [('m1', '+'), ('m2', '+'), ('m3', '+')]
    doc = dict(genes=[dict(gene='ccmB', hits=['H1'])],
               hits=[dict(id='H1', gene='ccmB', walk=[c, a])], catalogue_status='not_assessed')
    (tmp_path / 'core_genes.json').write_text(json.dumps(doc))
    table = tmp_path / 'circuits.tsv'
    table.write_text('circuit\tlayer\tnode_walk\nC1\t2\tm1+,m2+,m3+\n')
    summary = coregenes.add_circuits(tmp_path, table, truncated=True)
    assert summary['catalogue_status'] == 'truncated'
    assert summary['genes'][0]['circuit_coverage'] == dict(layer0='not_seen', higher_layer='seen',
                                                        scope='enumerated_catalogue_only')
    result = json.loads((tmp_path / 'core_genes.json').read_text())
    assert result['hits'][0]['circuit_coverage'] == dict(layer0=0, higher_layer=1, examples=['C1'])


def test_empty_and_truncated_catalogues_only_report_seen_coverage(tmp_path):
    doc = dict(genes=[dict(gene='ccmB', hits=['H1'])],
               hits=[dict(id='H1', gene='ccmB', walk=[('m1', '+')])])
    (tmp_path / 'core_genes.json').write_text(json.dumps(doc))
    table = tmp_path / 'circuits.tsv'
    table.write_text('circuit\tlayer\tnode_walk\n')
    empty = coregenes.add_circuits(tmp_path, table)
    assert empty['catalogue_status'] == 'empty'
    assert empty['genes'][0]['circuit_coverage'] == dict(layer0='not_seen', higher_layer='not_seen',
                                                      scope='enumerated_catalogue_only')
    assert coregenes.add_circuits(tmp_path, table, truncated=True)['catalogue_status'] == 'truncated'


def test_no_circuits_resume_republishes_cached_scan_without_stale_coverage(tmp_path):
    from mitoweaver.run import Run
    doc = dict(genes=[dict(gene='ccmB', hits=['H1'], sequence_status='present')],
               hits=[dict(id='H1', gene='ccmB', walk=[('m1', '+')])], catalogue_status='not_assessed')
    calls = []
    def scan():
        calls.append('scan')
        return coregenes._write(tmp_path, doc)
    table = tmp_path / 'circuits.tsv'
    table.write_text('circuit\tlayer\tnode_walk\nC1\t0\tm1+\n')
    first = Run(str(tmp_path) + '/', {})
    outputs = [tmp_path / name for name in ('core_genes.json', 'core_genes.tsv', 'core_gene_hits.tsv')]
    first.stage('core_genes', scan, key='same-graph', cached=True, outputs=outputs)
    coregenes.add_circuits(tmp_path, table)
    second = Run(str(tmp_path) + '/', {})
    second.stage('core_genes', scan, key='same-graph', cached=True, outputs=outputs)
    assert second.doc['stages']['core_genes']['reused']
    result = second.stage('core_gene_circuits', lambda: coregenes.clear_circuits(tmp_path))
    saved = json.loads((tmp_path / 'core_genes.json').read_text())
    assert calls == ['scan']
    assert result['catalogue_status'] == saved['catalogue_status'] == 'not_assessed'
    assert result['genes'] == saved['genes']
    assert all(row['circuit_coverage'] == 'not_assessed' for row in saved['hits'] + saved['genes'])
    assert 'catalogue_scope' not in saved
    assert coregenes.add_circuits(tmp_path, table)['catalogue_status'] == 'complete'


def test_scan_failure_preserves_previous_evidence_and_success_publishes_query_maps(tmp_path, monkeypatch):
    db = tmp_path / 'db'
    db.mkdir()
    (db / 'angiosperm_mito.fam').write_text(''.join(f'NAME {gene}\nLENG 100\n//\n' for gene in oatk.CORE))
    monkeypatch.setattr(coregenes.shutil, 'which', lambda _: '/mock/nhmmscan')
    def scan(command, check, stderr):
        Path(command[command.index('--tblout') + 1]).write_text(' '.join(map(str, _hit('N_m1'))) + '\n')
        Path(command[command.index('-o') + 1]).write_text('mock scanner log\n')
        return subprocess.CompletedProcess(command, 0)
    monkeypatch.setattr(coregenes.subprocess, 'run', scan)
    out = tmp_path / 'out'
    result = coregenes.run(_graph(), out, db_dir=db)
    assert result['detected'] == result['present'] == 1 and result['core_genes_of'] == 24
    assert result['completeness'] == 'not_established'
    before = {name: (out / name).read_bytes() for name in result['file_sha256']}
    before['core_genes.json'] = (out / 'core_genes.json').read_bytes()
    maps = json.loads((out / 'core_gene_scan/query_maps.json').read_text())
    assert maps['N_m1']['blocks'][0]['start'] == 0
    def fail(command, check, stderr):
        stderr.write('simulated scanner failure\n')
        raise subprocess.CalledProcessError(1, command)
    monkeypatch.setattr(coregenes.subprocess, 'run', fail)
    with pytest.raises(RuntimeError, match='simulated scanner failure'):
        coregenes.run(_graph(lengths={'m1': 200}), out, db_dir=db)
    assert all((out / name).read_bytes() == value for name, value in before.items())
