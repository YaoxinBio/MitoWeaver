"""Sample-local bait provenance, novelty and source boundaries."""
import json
from pathlib import Path

import pytest

from mitoweaver import baits, graph


def _hit(gene, node, start=1, end=100, e=1e-30):
    return f'{gene} - {node} - {start} {end} 1 {end-start+1} 1 {end-start+1} 100 + {e} 100 0 -\n'


def _attempt(tmp, factor, nodes, hits, mito=None, pltd=(), path=('u1',)):
    prefix = tmp / f'c{factor}' / 'S'
    prefix.parent.mkdir()
    mito = list(nodes) if mito is None else mito
    def gfa(which, kept):
        Path(str(prefix) + which).write_text(''.join(f'S\t{n}\t{nodes[n]}\tSC:f:20\n' for n in kept))
    gfa('.utg.final.gfa', nodes)
    gfa('.mito.gfa', mito)
    gfa('.pltd.gfa', pltd)
    Path(str(prefix) + '.annot_mito.txt').write_text(''.join(hits))
    mt = str(prefix) + '.mito.ctg.fasta'
    Path(mt).write_text(f'>ctg path={",".join(n + "+" for n in path)}\n' + ''.join(nodes[n] for n in path) + '\n')
    Path(str(prefix) + '.pltd.ctg.fasta').write_text('>pt\nACGT\n')
    return dict(c_factor=factor, prefix=str(prefix), mt=mt, pt=str(prefix) + '.pltd.ctg.fasta')


def _ledger(out):
    return json.loads((out / 'bait_candidates.json').read_text())


def test_adds_whole_short_core_node_without_replacing_primary(tmp_path):
    attempt = _attempt(tmp_path, 5, {'u1': 'A' * 100, 'u2': 'C' * 100},
                       [_hit('atp1', 'u1'), _hit('ccmB', 'u2')])
    out = tmp_path / 'out'
    mt, report = baits.prepare([attempt], attempt, out)
    assert report['primary_mt'] == attempt['mt'] and mt != attempt['mt']
    assert Path(mt).read_bytes().startswith(Path(attempt['mt']).read_bytes())
    assert report['supplemental_nodes'] == 1 and report['supplemental_bp'] == 100
    assert report['selected_bait_core_gene_names'] == ['atp1']
    assert report['supplemental_core_gene_names'] == ['ccmB']
    row = next(r for r in _ledger(out)['candidates'] if r['node'] == 'u2')
    assert row['status'] == 'accepted' and row['new_model_intervals'] == {'ccmB': [[1, 100]]}
    assert ('\n' + 'C' * 100 + '\n') in (out / 'supplemental_baits.fa').read_text()


def test_model_interval_novelty_is_not_just_gene_name_union(tmp_path):
    attempt = _attempt(tmp_path, 5, {'u1': 'A' * 100, 'u2': 'C' * 100},
                       [_hit('ccmB', 'u1', end=50), _hit('ccmB', 'u2', start=40)])
    out = tmp_path / 'out'
    _, report = baits.prepare([attempt], attempt, out)
    row = next(r for r in _ledger(out)['candidates'] if r['node'] == 'u2')
    assert row['new_model_intervals'] == {'ccmB': [[51, 100]]}
    assert report['supplemental_nodes'] == 1


def test_homology_does_not_admit_plastid_other_unitig_or_weak_hits(tmp_path):
    nodes = {'u1': 'A' * 100, 'u2': 'C' * 100, 'u3': 'AC' * 50, 'u4': 'AG' * 50, 'u5': 'AT' * 50}
    attempt = _attempt(tmp_path, 5, nodes, [_hit('atp1', 'u1'), _hit('ccmB', 'u2'), _hit('ccmC', 'u3'),
                                          _hit('nad9', 'u4', e=1e-5), _hit('atp1', 'u5')],
                       mito=['u1', 'u2', 'u4', 'u5'], pltd=['u2'])
    out = tmp_path / 'out'
    mt, report = baits.prepare([attempt], attempt, out)
    rows = {r['node']: r for r in _ledger(out)['candidates']}
    assert rows['u2']['reason'] == 'ambiguous_plastid_membership'
    assert rows['u3']['reason'] == 'outside_attempt_mito_graph'
    assert rows['u4']['reason'] == 'no_credible_core_hit'
    assert rows['u5']['reason'] == 'no_new_model_interval'
    assert report['supplemental_nodes'] == 0 and mt == attempt['mt']


def test_same_node_id_in_different_attempts_is_not_a_shared_coordinate_system(tmp_path):
    primary = _attempt(tmp_path, 5, {'u1': 'A' * 100}, [_hit('atp1', 'u1')])
    other = _attempt(tmp_path, 3, {'u1': 'C' * 100}, [_hit('ccmB', 'u1')])
    out = tmp_path / 'out'
    _, report = baits.prepare([primary, other], primary, out)
    row = next(r for r in _ledger(out)['candidates'] if r['attempt_id'] == 'c3')
    assert row['status'] == 'accepted' and not row['in_selected_path']
    assert report['supplemental_core_gene_names'] == ['ccmB']


def test_reverse_complement_duplicates_keep_all_provenance_once(tmp_path):
    primary = _attempt(tmp_path, 5, {'u1': 'A' * 100, 'u2': 'C' * 100},
                       [_hit('atp1', 'u1'), _hit('ccmB', 'u2')])
    other = _attempt(tmp_path, 3, {'u7': graph.rc('C' * 100)}, [_hit('ccmB', 'u7')], path=('u7',))
    out = tmp_path / 'out'
    _, report = baits.prepare([primary, other], primary, out)
    rows = {r['candidate']: r for r in _ledger(out)['candidates']}
    assert report['supplemental_nodes'] == 1
    assert rows['c3:u7']['status'] == 'deduplicated' and rows['c3:u7']['duplicate_of'] == 'c5:u2'
    assert rows['c3:u7']['sequence_sha256'] == rows['c5:u2']['sequence_sha256']


@pytest.mark.parametrize('damage', ['missing_plastid', 'different_sequence', 'wrong_coordinates', 'missing_path'])
def test_incomplete_or_inconsistent_artifacts_cannot_create_new_bait(tmp_path, damage):
    attempt = _attempt(tmp_path, 5, {'u1': 'A' * 100, 'u2': 'C' * 100},
                       [_hit('atp1', 'u1'), _hit('ccmB', 'u2')])
    if damage == 'missing_plastid':
        Path(attempt['prefix'] + '.pltd.gfa').unlink()
    elif damage == 'different_sequence':
        Path(attempt['prefix'] + '.mito.gfa').write_text('S\tu1\t' + 'T' * 100 + '\n')
    elif damage == 'wrong_coordinates':
        Path(attempt['prefix'] + '.annot_mito.txt').write_text(_hit('ccmB', 'u2').replace('1 100 1 100 100 +', '1 101 1 101 100 +'))
    else:
        Path(attempt['mt']).write_text('>ctg\n' + 'A' * 100 + '\n')
    mt, report = baits.prepare([attempt], attempt, tmp_path / 'out')
    assert mt == attempt['mt'] and report['status'] == 'unavailable'
    assert report['selected_bait_core_genes'] is None and report['supplemental_nodes'] == 0
    assert _ledger(tmp_path / 'out')['attempts'][0]['status'] == 'unavailable'


def test_identical_outputs_keep_mtime_and_no_supplement_keeps_primary_path(tmp_path):
    attempt = _attempt(tmp_path, 5, {'u1': 'A' * 100}, [_hit('atp1', 'u1')])
    out = tmp_path / 'out'
    first, _ = baits.prepare([attempt], attempt, out)
    watched = [Path(attempt['mt']), out / 'bait_candidates.json', out / 'bait_candidates.tsv', out / 'supplemental_baits.fa']
    before = [p.stat().st_mtime_ns for p in watched]
    second, _ = baits.prepare([attempt], attempt, out)
    assert first == second == attempt['mt']
    assert [p.stat().st_mtime_ns for p in watched] == before


def test_unavailable_unselected_attempt_does_not_invalidate_proven_selected_bait(tmp_path):
    primary = _attempt(tmp_path, 5, {'u1': 'A' * 100}, [_hit('atp1', 'u1')])
    other = dict(c_factor=3, prefix=str(tmp_path / 'absent' / 'S'), mt=None, pt=None)
    mt, report = baits.prepare([primary, other], primary, tmp_path / 'out')
    assert report['status'] == 'partial' and report['unavailable_attempts'] == ['c3']
    assert report['selected_bait_core_genes'] == 1 and mt == primary['mt']


def test_model_coordinate_system_mismatch_across_attempts_is_unavailable(tmp_path):
    primary = _attempt(tmp_path, 5, {'u1': 'A' * 100}, [_hit('ccmB', 'u1', end=50)])
    other = _attempt(tmp_path, 3, {'u1': 'C' * 100},
                     [_hit('ccmB', 'u1').replace('100 + 1e-30', '200 + 1e-30')])
    mt, report = baits.prepare([primary, other], primary, tmp_path / 'out')
    assert report['status'] == 'unavailable' and report['supplemental_nodes'] == 0 and mt == primary['mt']
    assert all(a['status'] == 'unavailable' for a in _ledger(tmp_path / 'out')['attempts'])
