"""The depth-based rules re-evaluated at every estimate of the nuclear depth (0.9.17)."""
import os

from mitoweaver import depth_sensitivity, extend, numt_sites


def _row(node, reads, copies, reason, depth=None):
    return dict(node=node, reads=str(reads), depth=str(reads if depth is None else depth), nuclear_copies=str(copies),
                reason=reason, accepted=str(reason == 'accepted'))


ROWS = [_row('n1', 90, 1, 'accepted'), _row('n2', 40, 1, 'depth_within_nuclear_copies'),
        _row('n3', 90, 2, 'depth_within_nuclear_copies'), _row('n4', 500, 1, 'plastid_explained'),
        _row('n5', 300, 1, 'depth_within_nuclear_copies', depth=10)]
INFO = dict(round=1, status='completed', one_gap_reads=120, reason='accepted_nodes')


def test_new_sequence_acceptance_is_exact_at_every_depth():
    # both counts above nuclear_bound((c + 1) x D): n1 for D <= 31.8, n2 <= 11.6, n3 (2 copies, 3 assumed) <= 21.2;
    # n4 never (plastid); n5 has many joining reads but a per-base depth of 10 (<= 1.48); the round runs for D <= 89
    assert extend.accepted_at(INFO, ROWS, 25) == {'n1'}
    assert extend.accepted_at(INFO, ROWS, 10) == {'n1', 'n2', 'n3'}
    assert extend.accepted_at(INFO, ROWS, 1.4) == {'n1', 'n2', 'n3', 'n5'}
    assert extend.accepted_at(INFO, ROWS, 40) == set()
    m = extend.depth_margin(INFO, ROWS, 25)
    assert m['low'] == extend.depth_at_bound(90, 3) and m['high'] == extend.depth_at_bound(90, 2)


def test_a_round_that_did_not_run_is_unevaluated_below_its_gate():
    info = dict(round=1, status='skipped', reason='insufficient_possible_source_support', one_gap_reads=12)
    assert extend.accepted_at(info, [], 20) == set()
    assert extend.accepted_at(info, [], 3) is None                 # 12 > nuclear_bound(3): it would run
    assert extend.depth_margin(info, [], 20)['unevaluated_below'] == extend.depth_at_bound(12, 1)


def test_cap_threshold_is_where_the_cap_reaches_the_carriers():
    for n, c in ((10, 1), (100, 2), (5, 3)):
        t = numt_sites.cap_threshold(n, c)
        assert numt_sites._cap(c, t) < n <= numt_sites._cap(c, t * 1.01)
    assert numt_sites._cap(1, 59.04) == extend.nuclear_bound(2 * 59.04) >= 96     # library A: a NUMT locus at 1.63 x D
    sites = {('mt', 5): dict(ref='A', alt={'G': {'N1'}}), ('mt', 9): dict(ref='C', alt={'T': {'N1'}})}
    carriers = {(('mt', 5), 'G'): set(range(10)), (('mt', 9), 'T'): set(range(30))}
    lo, hi = numt_sites.cap_margin(sites, carriers, 6)
    assert lo == numt_sites.cap_threshold(10, 1) and hi == numt_sites.cap_threshold(30, 1)


def test_evaluate_rebuilds_a_first_round_only_where_it_would_run(tmp_path):
    info = dict(round=1, status='skipped', reason='insufficient_possible_source_support', one_gap_reads=30)
    calls = []
    def rerun(label, d):
        calls.append((label, d)); return {'n9': 'A' * 300}
    numt = dict(sites=6, sites_kept=4, mt_reads_numt_strong=7, cap_margin=dict(low=3.0, high=None),
                by_depth={'hifiasm_kmer_peak': dict(sites_kept=4, mt_reads_numt_strong=7, reads_changed=0)})
    summ, table = depth_sensitivity.evaluate(28.0, {'assembly': 28.0, 'hifiasm_kmer_peak': 7.0}, [info], str(tmp_path),
                                             numt, {}, rerun)
    assert calls == [('hifiasm_kmer_peak', 7.0)]
    assert summ['sensitive'] == ['new_sequence_round1']
    assert summ['decisions_hold_for'] == dict(low=round(extend.depth_at_bound(30, 1), 2), high=None)
    assert {r['decision']: r['outcome'] for r in table}['numt_sites'] == 'same'


def test_excl_shares_are_the_pairings_tsv_shares(tmp_path):
    import csv
    from mitoweaver import junctions
    pa, pb, pc, pd = ('r', 'H', 'a', 'T'), ('r', 'T', 'b', 'H'), ('r', 'H', 'c', 'T'), ('r', 'T', 'd', 'H')
    walks = {'R1': {(pa, pb): ({'1', '2', '3', '4'}, {'1', '2', '3', '4'}), (pc, pd): ({'5', '6'}, {'5', '6'})}}
    regions = [dict(id='R1', bp=900, members=['r'], ports=[])]
    totals = {'R1': dict(definite_reads=6, possible_reads=0, rare_reads=0)}
    typed = {'1', '5'}
    out = str(tmp_path) + '/'
    junctions.write(out, regions, walks, [], [], [], [], [], totals, numt_typed=typed, links={})
    rows = {(r['unit'], r['port_a'], r['port_b']): float(r['mt_share_excl_numt_typed'])
            for r in csv.DictReader(open(out + 'pairings.tsv'), delimiter='\t')}
    shares = junctions.excl_shares(regions, walks, [], [], {}, typed)
    assert rows.keys() == shares.keys()
    assert all(abs(rows[k] - shares[k]) < 5e-4 for k in rows)


def test_a_round_after_a_changed_round_is_unevaluated(tmp_path):
    # Round 3 was judged from D's table although round 2 had already changed at the estimate
    for k, rows in ((1, [_row('a', 90, 1, 'accepted')]), (2, [_row('b', 40, 1, 'depth_within_nuclear_copies')]),
                    (3, [_row('c', 90, 1, 'accepted')])):
        os.makedirs(tmp_path / f'extend{k}')
        with open(tmp_path / f'extend{k}' / 'new_sequence.tsv', 'w') as f:
            f.write('node\treads\tdepth\tnuclear_copies\treason\taccepted\n')
            for r in rows:
                f.write('\t'.join(r[c] for c in ('node', 'reads', 'depth', 'nuclear_copies', 'reason', 'accepted')) + '\n')
    rounds = [dict(INFO, round=k) for k in (1, 2, 3)]
    _, table = depth_sensitivity.evaluate(40.0, {'assembly': 40.0, 'peak': 8.0}, rounds, str(tmp_path), {}, {})
    got = {r['decision']: r['outcome'] for r in table}
    assert got['new_sequence_round1'] == 'same' and got['new_sequence_round2'] == 'changed'
    assert got['new_sequence_round3'] == 'unevaluated'


def test_a_failed_rebuild_is_reported_not_raised(tmp_path):
    info = dict(round=1, status='skipped', reason='insufficient_possible_source_support', one_gap_reads=30)
    def rerun(label, d):
        raise OSError('mw-build missing')
    _, table = depth_sensitivity.evaluate(28.0, {'assembly': 28.0, 'peak': 7.0}, [info], str(tmp_path), {}, {}, rerun)
    assert table[0]['outcome'] == 'unevaluated' and 'mw-build missing' in table[0]['detail']


def test_nuclear_bound_matches_the_poisson_quantile():
    # values checked against scipy.stats.poisson, including exp(-expected) underflow past 745
    for expected, k in ((10, 21), (40, 61), (85, 115), (100, 132), (745, 831), (750, 836), (1e4, 10310)):
        assert extend.nuclear_bound(expected) == k


def test_node_depth_counts_identical_reads_and_marks_unaligned_nodes(monkeypatch):
    hits = [dict(t='a', ts=0, te=1000, nm=0, alen=1000)] * 3 + [dict(t='a', ts=0, te=1000, nm=50, alen=1000)]
    monkeypatch.setattr(extend.source, '_paf', lambda cmd: iter(hits))
    depth = extend._node_depth('n.fa', 'r.fa', 'mm', 1, {'a': 1000, 'b': 150})
    assert depth == {'a': 3, 'b': None}           # the 95 % alignment does not count; b has no alignment at all
