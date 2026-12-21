"""Topology-only repeat regions, long branches, chain-level copy targets, recruitment, fork/stem depth."""
import os
import numpy as np
import pytest

from mitoweaver import depth, junctions, projection, recruit
from mitoweaver.graph import UFG

rng = np.random.default_rng(1)
NAME = {c: f'm{i + 1}' for i, c in enumerate(['A', 'B', 'C', 'R', 'S', 'X', 'Y', 'Q', 'U1', 'U2', 'N', 'Z', 'A1', 'A2', 'P'])}   # node names are m<int>
BACK = {v: k for k, v in NAME.items()}


def seq(n):
    return ''.join(rng.choice(list('ACGT'), n))


def graph(lengths, links):
    return UFG({NAME[n]: seq(L) for n, L in lengths.items()},
               {((NAME[a], ao), (NAME[b], bo)): dict(ov=0, reads=r) for a, ao, b, bo, r in links})


def fwd(*nodes):
    return [(NAME[n], '+') for n in nodes]


def paths_from(spec):
    out, k = {}, 0
    for nodes, n in spec:
        for _ in range(n):
            out[f'r{k}#0'] = fwd(*nodes); k += 1
    return out


def repeat_with_y(spanned):
    """R: 2x2 repeat (in A, C; out S, B). S: stem of a Y forking to X and Y. A rare 3-read link R->Q (a tip).
    Z (a second, smaller repeat: in X, Y, B; out A, C) closes the circles: a chain with a free end is a tip."""
    g = graph(dict(A=5000, C=5000, R=500, B=5000, S=20000, X=5000, Y=5000, Q=5000, Z=300),
              [('A', '+', 'R', '+', 60), ('C', '+', 'R', '+', 60), ('R', '+', 'S', '+', 60), ('R', '+', 'B', '+', 60),
               ('S', '+', 'X', '+', 30), ('S', '+', 'Y', '+', 30), ('R', '+', 'Q', '+', 3),
               ('X', '+', 'Z', '+', 20), ('Y', '+', 'Z', '+', 20), ('B', '+', 'Z', '+', 40), ('Z', '+', 'A', '+', 40),
               ('Z', '+', 'C', '+', 40)])
    spec = [(('A', 'R', 'B'), 30), (('C', 'R', 'B'), 30), (('R', 'Q'), 3),
            (('X', 'Z', 'A'), 20), (('Y', 'Z', 'C'), 20), (('B', 'Z', 'A'), 20), (('B', 'Z', 'C'), 20)]
    if spanned:
        spec += [(('A', 'R', 'S', 'X'), 15), (('C', 'R', 'S', 'Y'), 15), (('A', 'R', 'S', 'Y'), 15), (('C', 'R', 'S', 'X'), 15)]
    else:
        spec += [(('A', 'R', 'S'), 30), (('C', 'R', 'S'), 30), (('S', 'X'), 30), (('S', 'Y'), 30)]
    p = paths_from(spec)
    return g, p, set(p)


def test_chain_kinds_and_rare_link_ignored():
    g, p, mt = repeat_with_y(spanned=False)
    nb, snb, chs = junctions.structure(g, p, mt)
    kind = {tuple(BACK[m[0]] for m in c['nodes']): c['kind'] for c in chs}
    assert kind[('R',)] == 'repeat'              # 2 in x 2 out; the 3-read R->Q link (2.4 % at R) makes Q a tip
    assert kind[('S',)] == 'Y'
    assert kind[('A',)] == 'unique' and kind[('Z',)] == 'repeat' and kind[('Q',)] == 'tip'


def test_unspanned_y_is_a_long_branch():
    g, p, mt = repeat_with_y(spanned=False)
    regions, longs, tips, _, _ = junctions.repeat_regions(g, p, mt)
    assert [[BACK[n] for n in r['members']] for r in regions] == [['R'], ['Z']]
    assert [[BACK[m[0]] for m in t['nodes']] for t in tips] == [['Q']]
    (lb,) = longs
    assert [BACK[m[0]] for m in lb['nodes']] == ['S'] and lb['span'] == 0
    assert lb['fork'] == (NAME['S'], 'T') and lb['stem'] == (NAME['S'], 'H')
    assert {BACK[o[0]] for o, _ in lb['shares']} == {'X', 'Y'}
    assert lb['stem_into'] == [((NAME['R'], 'T'), 'R1')]


def test_spanned_y_joins_the_repeat_region():
    g, p, mt = repeat_with_y(spanned=True)
    regions, longs, _, _, _ = junctions.repeat_regions(g, p, mt)
    assert longs == []
    r = regions[0]
    assert sorted(BACK[n] for n in r['members']) == ['R', 'S']
    walks = junctions.region_walks(g, regions, p, mt)
    pairs = {tuple(sorted((BACK[a[2]], BACK[b[2]]))): len(v[1]) for (a, b), v in walks['R1'].items()}
    assert pairs[('A', 'X')] == 15 and pairs[('B', 'C')] == 30


def test_copy_target_is_set_per_chain():
    """U1 (short, on a depth peak, 1.8x) and U2 (long, 1.0x) form one chain: one copy target for both."""
    g = graph(dict(A=5000, R=300, B=5000, U1=300, U2=20000),
              [('A', '+', 'R', '+', 50), ('R', '+', 'B', '+', 50), ('B', '+', 'R', '+', 50), ('R', '+', 'U1', '+', 50),
               ('U1', '+', 'U2', '+', 50), ('U2', '+', 'A', '+', 50)])
    cov = {NAME[k]: v for k, v in dict(A=1.0, R=2.0, B=1.0, U1=1.8, U2=1.0).items()}
    res = projection.solve(g, cov)
    u1, u2, r = NAME['U1'], NAME['U2'], NAME['R']
    assert res['level'][u1][0] == res['level'][u2][0]
    assert res['target'][u1] == 1.0
    assert res['copies'][r] == 2 and res['copies'][u1] == 1


def test_recruit_keeps_mt_the_plastid_cannot_explain():
    assert recruit._uncovered([(0, 6000)], [(5000, 12000)]) == 5000
    assert recruit._uncovered([(0, 6000)], [(0, 7000)]) == 0
    assert recruit._uncovered([(0, 1000), (2000, 3000)], [(500, 2500)]) == 1000


@pytest.mark.parametrize('orient, end, expect', [('+', 'H', 1.0), ('+', 'T', 3.0), ('-', 'H', 3.0), ('-', 'T', 1.0)])
def test_end_depth_follows_orientation(orient, end, expect):
    g = graph(dict(N=10000), [])
    n = NAME['N']
    proj = dict(walks=[[(n, orient)]], copies={n: 1})
    d = np.concatenate([np.full(5000, 10.0), np.full(5000, 30.0)])   # low at the piece start, high at its end
    assert depth.end_depth(g, proj, [d], 10.0, (n, end)) == pytest.approx(expect)


def test_state_of_a_2x2_repeat_keeps_its_rare_recombinant_cells():
    from mitoweaver import states
    pairs = {('a>R', 'b>R'): 800, ('c>R', 'd>R'): 750, ('a>R', 'd>R'): 2, ('c>R', 'b>R'): 1}
    rows, tot = states.summarise(pairs)
    whole = rows[0]
    assert whole['component'] == 0 and whole['reads'] == 1553 and whole['table'].shape == (2, 2)
    assert whole['odds_ratio'] > 1000 and whole['cramers_v'] > 0.99
    assert whole['major_share'] == pytest.approx(1550 / 1553)
    assert [r['component'] for r in rows] == [0, 1, 2] and tot['rare_reads'] == 0   # two locked passages


def test_a_one_read_port_does_not_widen_the_table():
    from mitoweaver import states
    pairs = {('a', 'b'): 800, ('c', 'd'): 750, ('a', 'd'): 2, ('c', 'b'): 1, ('x', 'b'): 1}
    rows, tot = states.summarise(pairs)
    assert rows[0]['table'].shape == (2, 2) and tot['rare_reads'] == 1 and rows[0]['cramers_v'] > 0.99


def test_state_of_a_freely_mixing_repeat():
    from mitoweaver import states
    pairs = {(a, b): 100 for a in ('a', 'c', 'e') for b in ('b', 'd')}
    rows, _ = states.summarise(pairs)
    assert len(rows) == 1 and rows[0]['table'].shape == (3, 2)
    assert rows[0]['cramers_v'] == pytest.approx(0, abs=1e-9) and rows[0]['v_hi'] < 0.15
    assert rows[0]['odds_ratio'] is None


def test_possible_reads_enter_and_end_inside():
    g, p, mt = repeat_with_y(spanned=True)
    regions, _, _, _, _ = junctions.repeat_regions(g, p, mt)
    extra = paths_from([(('A', 'R'), 7), (('R', 'B'), 4)])
    p2 = {**p, **{f'x{k}': v for k, v in extra.items()}}
    part = junctions.region_partial(g, regions, p2, set(p2))
    names = {k.split('>')[0][:-1]: len(v) for k, v in part['R1'].items()}
    assert names == {NAME['A']: 7, NAME['B']: 4, NAME['Q']: 3}      # the 3 rare R->Q reads also start inside


def test_a_repeat_too_short_to_be_a_node_is_a_zero_length_junction():
    """U2 -> S3 -> U3 with S3 flipped in some reads (>= 2 % at every end, so the links are structural): the ends
    {U2.T, U3.H} x {S3.H, S3.T} are all linked."""
    g = graph(dict(A=20000, S=15000, B=20000),
              [('A', '+', 'S', '+', 300), ('S', '+', 'B', '+', 290), ('A', '+', 'S', '-', 10), ('S', '-', 'B', '+', 12),
               ('B', '+', 'A', '+', 300)])
    p = paths_from([(('A', 'S', 'B'), 290), (('A', 'S'), 10), (('B', 'A'), 300)])
    for k in range(10):
        p[f'f{k}#0'] = [(NAME['A'], '+'), (NAME['S'], '-')]
    for k in range(12):
        p[f'g{k}#0'] = [(NAME['S'], '-'), (NAME['B'], '+')]
    (z,) = junctions.zero_length(g, p, set(p), [])
    assert len(z['ends']) == 4
    cells = sorted(len(v[1]) for v in z['pairs'].values())
    assert cells == [10, 12, 290, 300]
    from mitoweaver import states
    rows, _ = states.summarise(states.zero_pairs(z))
    assert rows[0]['table'].shape == (2, 2) and rows[0]['odds_ratio'] > 100


def test_a_repeat_node_is_not_a_zero_length_junction():
    g, p, mt = repeat_with_y(spanned=True)
    regions, _, _, _, _ = junctions.repeat_regions(g, p, mt)
    assert junctions.zero_length(g, p, mt, regions) == []
    assert junctions.zero_length(g, p, mt, []) == []           # 1 x n at a repeat node's end, never 2 x 2


def _two_repeats(linked):
    """R1 (ports a, b | c) and R2 (ports c | x, y) joined by C: which of a/b a read came from and which of x/y it
    goes to are linked (a->x, b->y) or independent."""
    g = graph(dict(A=5000, B=5000, R=300, C=4000, S=300, X=5000, Y=5000),
              [('A', '+', 'R', '+', 100), ('B', '+', 'R', '+', 100), ('R', '+', 'C', '+', 200),
               ('C', '+', 'S', '+', 200), ('S', '+', 'X', '+', 100), ('S', '+', 'Y', '+', 100)])
    spec = ([(('A', 'R', 'C', 'S', 'X'), 50), (('B', 'R', 'C', 'S', 'Y'), 50)] if linked else
            [(('A', 'R', 'C', 'S', 'X'), 25), (('A', 'R', 'C', 'S', 'Y'), 25), (('B', 'R', 'C', 'S', 'X'), 25), (('B', 'R', 'C', 'S', 'Y'), 25)])
    p = paths_from(spec)
    regions = [dict(id='R1', members=[NAME['R']]), dict(id='R2', members=[NAME['S']])]
    from mitoweaver import linkage
    return linkage.summarise(linkage.pairs(p, set(p), {NAME['R']: 'R1', NAME['S']: 'R2'}, {}, {}), g)


def test_linkage_is_found_when_the_far_choices_go_together():
    (row,) = _two_repeats(linked=True)
    assert row['testable'] and row['reads'] == 100 and row['cramers_v'] > 0.9 and row['chi2_p'] < 1e-10


def test_no_linkage_when_the_far_choices_are_independent():
    (row,) = _two_repeats(linked=False)
    assert row['testable'] and row['cramers_v'] == pytest.approx(0, abs=1e-9) and row['chi2_p'] > 0.5


def test_catalogue_of_a_direct_repeat_is_the_master_and_its_two_subcircles():
    """A -R- B -R- (circle): parental A>R>B, B>R>A; recombinant A>R>A, B>R>B (rare) close the two subcircles."""
    from mitoweaver import catalogue
    g = graph(dict(A=20000, R=500, B=15000),
              [('A', '+', 'R', '+', 120), ('B', '+', 'R', '+', 120), ('R', '+', 'B', '+', 115), ('R', '+', 'A', '+', 115)])
    p = paths_from([(('A', 'R', 'B'), 100), (('B', 'R', 'A'), 100), (('A', 'R', 'A'), 10), (('B', 'R', 'B'), 10)])
    regions, longs, _, _, _ = junctions.repeat_regions(g, p, set(p))
    assert [[BACK[n] for n in r['members']] for r in regions] == [['R']]
    cat = catalogue.Catalogue(g, p, set(p), regions, [], longs)
    walks, truncated = cat.enumerate()
    rows = sorted((cat.annotate(w) for w in walks), key=lambda r: (r['layer'], -r['bp']))
    assert not truncated and len(rows) == 3
    assert [r['layer'] for r in rows] == [0, 1, 1]
    assert {frozenset(BACK[m[0]] for m in r['nodes']) for r in rows} == {frozenset('ARB'), frozenset('AR'), frozenset('BR')}
    assert rows[0]['bp'] > rows[1]['bp'] > rows[2]['bp']


def test_share_reference_reproduces_the_junction_shares():
    """master (0.6) + both subcircles (0.2 each) of a direct repeat. The catalogue also has the legal compound
    walks (master + subcircle A or B in one lap, A or B twice), sums of the others in this model; whatever the
    reference puts on them, the mixture must reproduce the pairing shares the reads show."""
    import numpy as np
    from mitoweaver import catalogue, shares
    g = graph(dict(A=20000, R=500, B=15000),
              [('A', '+', 'R', '+', 120), ('B', '+', 'R', '+', 120), ('R', '+', 'B', '+', 115), ('R', '+', 'A', '+', 115)])
    p = paths_from([(('A', 'R', 'B'), 300), (('B', 'R', 'A'), 300), (('A', 'R', 'A'), 100), (('B', 'R', 'B'), 100)])
    regions, longs, _, _, _ = junctions.repeat_regions(g, p, set(p))
    cat = catalogue.Catalogue(g, p, set(p), regions, [], longs)
    walks, _ = cat.enumerate()
    rows = [cat.annotate(w) for w in walks]
    sh = shares.run(cat, rows, p, set(p))
    assert sh['fit'] == 1 and len(rows) == 6 and sum(r['compound'] for r in rows) == 3
    assert abs(sum(sh['reference']) - 1) < 1e-9
    obs, keys = shares.groups(p, set(p), cat.member_of, cat.zl, cat.forks)
    M = shares._Model([shares._passages(r['nodes'], cat.member_of, cat.zl, cat.forks, keys) for r in rows], obs)
    x = np.array(sh['reference'])
    assert np.abs((M.Kp @ x) / (M.KG @ x)[M.gi] - M.f).max() < 0.01


def _two_nodes():
    """u0 (3 states, 0-3000 bp) -> u1 (3 states, 0-3000 bp); spans per state along each node"""
    from mitoweaver import reference
    spans = [[(0, 1000), (1000, 2000), (2000, 3000)]] * 2
    where = {}
    for i in (0, 1):
        for j in range(3):
            st = (i * 3 + j) << 1
            where[st] = (i, '+', j); where[st ^ 1] = (i, '-', j)
    heads, tails, lens = [set(), {(0, '+')}], [{(1, '+')}, set()], [3000, 3000]
    return reference, where, spans, heads, tails, lens


def test_a_read_leaving_a_node_from_its_middle_breaks_the_path():
    """u0 -> u1 is a link, but a read that leaves u0 at 1 kb (a chimeric join whose k-mers are too rare to be
    landmarks) did not pass u0: its path breaks, it does not claim the whole node."""
    reference, where, spans, heads, tails, lens = _two_nodes()
    through = [0, 2, 4, 6, 8, 10]                            # u0 states 0,1,2 then u1 states 0,1,2
    chimera = [0, 6, 8]                                      # u0 state 0 (ends at 1 kb), then u1
    dropout = [0, 2, 6, 10]                                  # u0 misses its last landmark (1 kb), u1 its middle one
    backward = [4, 0]                                        # jumps back inside u0
    path = lambda s: reference.read_path(s, where, spans, heads, tails, lens)
    assert path(through) == [(0, '+'), (1, '+')]
    assert path(chimera) == [(0, '+'), None, (1, '+')]
    assert path(dropout) == [(0, '+'), (1, '+')]
    assert path(backward) == [(0, '+'), None, (0, '+')]


def test_a_path_break_is_loaded_as_none(tmp_path):
    from mitoweaver import graph as G
    d = tmp_path / 'lossless'; d.mkdir()
    (d / 'graph.gfa').write_text('H\tVN:Z:1.0\nS\tu0\tACGT\tRV:i:1\nS\tu1\tACGT\tRV:i:1\nL\tu0\t+\tu1\t+\t0M\tRC:i:3\n')
    (d / 'read_nodes.tsv').write_text('read\tpath\nr1\tu0+|u1+,u0-\nr2\t.\n')
    _, paths = G.load(str(tmp_path))
    assert paths == {'r1': [('u0', '+'), None, ('u1', '+'), ('u0', '-')], 'r2': []}


def test_shares_cannot_explain_a_junction_away_by_never_passing_it():
    """circuit b is the only one passing junction Y, whose reads (50:50 over q, r) it cannot reproduce (it
    makes q only). The mixture x_a = 1 meets every cross-multiplied share at Y with 0 = 0: without the
    passage floor the fit would be 1. It must widen until Y's shares allow b."""
    from mitoweaver import shares
    K = [{('J', 'X', 'p'): 1}, {('J', 'X', 'p'): 1, ('J', 'Y', 'q'): 1}]
    obs = {('J', 'X'): {('J', 'X', 'p'): 100}, ('J', 'Y'): {('J', 'Y', 'q'): 50, ('J', 'Y', 'r'): 50}}
    sh = shares.solve(K, obs)
    assert sh['fit'] == 8 and sh['groups_unpassed'] == 0
    assert abs(sum(sh['reference']) - 1) < 1e-6 and sh['reference'][1] > 0      # a reference is still given
    sh = shares.solve(K[:1], obs)
    assert sh['fit'] == 1 and sh['groups_unpassed'] == 1


def test_share_reference_splits_indistinguishable_circuits_evenly():
    """two circuits the reads cannot tell apart get equal reference shares, not a solver's vertex (1, 0)"""
    from mitoweaver import shares
    K = [{('J', 'X', 'p'): 1}, {('J', 'X', 'p'): 1}, {('J', 'X', 'q'): 1}]
    obs = {('J', 'X'): {('J', 'X', 'p'): 80, ('J', 'X', 'q'): 20}}
    sh = shares.solve(K, obs)
    assert abs(sh['reference'][0] - sh['reference'][1]) < 1e-6
    assert abs(sh['reference'][0] + sh['reference'][1] - 0.8) < 0.01


def _fake_oatk(tmp_path, version, genes_at=None):
    """a stand-in for the pinned fork: records its arguments and environment, writes contigs, Oatk's annotation of
    the unitigs they walk and a log. genes_at: {C factor: number of core mt genes found} (default: all 24);
    0 = no mt contigs (Oatk's pathfinder finds no mt segment)"""
    from mitoweaver import oatk
    for name in ('reads.fa', 'r.fa'):
        if not (tmp_path / name).exists():
            (tmp_path / name).write_text('>r1\n' + 'ACGT' * 100 + '\n')
    scanner = tmp_path / 'nhmmscan'
    scanner.write_text('#!/bin/sh\necho "fixture nhmmscan"\n')
    scanner.chmod(0o755)
    genes_at = genes_at or {}
    cases = ''.join(f'  {c}) n={n};;\n' for c, n in genes_at.items())
    core = ' '.join(oatk.CORE)
    exe = tmp_path / 'oatk'
    exe.write_text(f'''#!/bin/bash
if [ "$1" = "--version" ]; then echo "{version}"; exit 0; fi
echo "$@" > {tmp_path}/args.txt; echo "$OATK_C_FACTOR" >> {tmp_path}/cf.txt
while [ $# -gt 0 ]; do [ "$1" = "-o" ] && p=$2; shift; done
n=24
case "$OATK_C_FACTOR" in
{cases}esac
echo "[M::sr_db_stat] kmer peak_het: 11; kmer peak_hom: 23; kmer peak_rep: 0"
echo "[M::run_syncasm] set minimum kmer coverage as $((OATK_C_FACTOR * 23)) (OATK_C_FACTOR $OATK_C_FACTOR x kmer peak_hom 23; peak_het 11 ignored)"
printf ">pt1\\nACGT\\n" > $p.pltd.ctg.fasta
printf "S\\tu1\\t{'ACGT' * 100}\\tSC:f:20\\nS\\tu2\\t{'TGCA' * 100}\\tSC:f:20\\nS\\tu3\\tACGT\\tSC:f:100\\n" > $p.utg.final.gfa
printf "S\\tu1\\t{'ACGT' * 100}\\tSC:f:20\\nS\\tu2\\t{'TGCA' * 100}\\tSC:f:20\\n" > $p.mito.gfa
printf "S\\tu3\\tACGT\\tSC:f:100\\n" > $p.pltd.gfa
if [ $n -eq 0 ]; then echo "[E::pathfinder] no mitochondrial segments found in annotation; mitochondrial bait is empty"; exit 1; fi
printf ">mt1 length=400 path=u1+\\n{'ACGT' * 100}\\n>mt2 length=400 path=u2-\\n{'TGCA' * 100}\\n" > $p.mito.ctg.fasta
echo "# target name" > $p.annot_mito.txt
i=0; for g in {core}; do i=$((i + 1)); [ $i -le $n ] && echo "$g - u1 - 1 100 1 300 1 300 100 + 1e-30 100.0 0.0 -" >> $p.annot_mito.txt; done
exit 0
''')
    exe.chmod(0o755)
    return str(exe)


def _oatk_db(tmp_path):
    db = tmp_path / 'db'; db.mkdir(exist_ok=True)
    for kind in ('mito', 'pltd'):
        (db / f'angiosperm_{kind}.fam').write_text('HMMER3/f [fixture]\nNAME fixture\nLENG 100\n//\n')
    return str(db)


def test_oatk_runs_inside_mitoweaver_with_automatic_threshold(tmp_path):
    from mitoweaver import oatk
    from mitoweaver import tools
    rev = tools.OATK_REVISION
    db = _oatk_db(tmp_path)
    exe = _fake_oatk(tmp_path, f'1.0-ufg+{rev}')
    mt, pt, rep = oatk.run(str(tmp_path / 'reads.fa'), str(tmp_path / 'out'), 'S', 4, exe, str(tmp_path / 'nhmmscan'), db)
    args = (tmp_path / 'args.txt').read_text().split()
    assert args[args.index('-k') + 1] == '1001' and args[args.index('-c') + 1] == '0'   # threshold left to the fork
    assert (tmp_path / 'cf.txt').read_text().split() == ['5']                           # all core genes at 5 x: done
    assert rep['c'] == 115 and rep['kmer_peak_hom'] == 23 and rep['mito_contigs'] == 2 and rep['pltd_contigs'] == 1
    assert rep['core_genes'] == 24 and rep['c_factor'] == 5 and len(rep['attempts']) == 1
    (tmp_path / 'args.txt').unlink()
    oatk.run(str(tmp_path / 'reads.fa'), str(tmp_path / 'out'), 'S', 4, exe, str(tmp_path / 'nhmmscan'), db)  # matched provenance
    assert not (tmp_path / 'args.txt').exists()
    with pytest.raises(SystemExit):
        oatk.run(str(tmp_path / 'reads.fa'), str(tmp_path / 'out2'), 'S', 4, _fake_oatk(tmp_path, '1.0'), str(tmp_path / 'nhmmscan'), db)
    exe = _fake_oatk(tmp_path, f'1.0-ufg+{rev}')                                              # corrected CLR: k 301
    _, _, rep = oatk.run(str(tmp_path / 'reads.fa'), str(tmp_path / 'out3'), 'S', 4, exe, str(tmp_path / 'nhmmscan'), db, read_type='clr')
    args = (tmp_path / 'args.txt').read_text().split()
    assert args[args.index('-k') + 1] == '301' and rep['k'] == 301 and rep['read_type'] == 'clr'


def test_oatk_lowers_its_floor_only_for_more_core_mt_genes(tmp_path):
    """a library with little organelle DNA (Arabidopsis case R: 17 kb mt contig at 5 x the nuclear peak): 3 x finds
    every core gene and is kept; a lower factor that finds no more genes is not taken (fewer nuclear k-mers)"""
    from mitoweaver import oatk, tools
    db, v = _oatk_db(tmp_path), f'1.0-ufg+{tools.OATK_REVISION}'
    mt, pt, rep = oatk.run(str(tmp_path / 'r.fa'), str(tmp_path / 'a'), 'S', 4, _fake_oatk(tmp_path, v, {5: 1, 3: 24}), str(tmp_path / 'nhmmscan'), db)
    assert rep['c_factor'] == 3 and rep['core_genes'] == 24 and mt == str(tmp_path / 'a' / 'c3' / 'S.mito.ctg.fasta')
    assert [x['c_factor'] for x in rep['attempts']] == [5, 3]
    (tmp_path / 'cf.txt').unlink()
    mt, _, rep = oatk.run(str(tmp_path / 'r.fa'), str(tmp_path / 'b'), 'S', 4, _fake_oatk(tmp_path, v, {5: 18, 3: 18, 2: 18}), str(tmp_path / 'nhmmscan'), db)
    assert rep['c_factor'] == 5 and rep['core_genes'] == 18 and len(rep['core_missing']) == 6
    assert (tmp_path / 'cf.txt').read_text().split() == ['5', '3', '2']


def test_oatk_without_any_mt_says_so(tmp_path):
    """wild rice case C (mt ~2 x the nuclear copy number): no mt at any floor stops the run with a reason"""
    from mitoweaver import oatk, tools
    exe = _fake_oatk(tmp_path, f'1.0-ufg+{tools.OATK_REVISION}', {5: 0, 3: 0, 2: 0})
    with pytest.raises(SystemExit, match='too little mt sequence'):
        oatk.run(str(tmp_path / 'r.fa'), str(tmp_path / 'a'), 'S', 4, exe, str(tmp_path / 'nhmmscan'), _oatk_db(tmp_path))


def test_local_identity_keeps_low_quality_reads_and_rejects_distant_copies():
    """random substitutions along 10 kb: a 99.5 % read (low-quality HiFi) stays explained, 98 % does not reach
    the 90 % an mt read needs (closer copies are left to the nuclear side)"""
    from mitoweaver import source
    r = np.random.default_rng(3)
    def frac(identity):
        pos = np.nonzero(r.random(10000) < 1 - identity)[0]
        cs, last = '', 0
        for x in pos:
            cs += (f':{x - last}' if x > last else '') + '*ag'; last = x + 1
        cs += f':{10000 - last}' if last < 10000 else ''
        return sum(b - a for a, b in source._good(cs, 0, 10000, '+')) / 10000
    assert frac(0.999) > 0.99 and frac(0.995) > 0.99 and frac(0.98) < source.MT_EXPLAINED


def test_only_locally_identical_stretches_explain_a_read():
    """a NUMT read aligned end to end through a divergent middle: only its identical ends are explained"""
    from mitoweaver import source
    cs = ':2000' + '*ag:3' * 250 + ':2000'                     # 1000 bp at 75 % identity between two exact pieces
    assert source._good(cs, 0, 5000, '+') == [(0, 2004), (2993, 5000)]      # a window may hold 1 edit
    assert source._good(cs, 0, 5000, '-') == [(2996, 5000), (0, 2007)]      # minus strand: read coordinates
    assert source._good(':1000', 5, 1005, '+') == [(5, 1005)]
    assert source._good(':300-ttt:300', 0, 600, '+') == [(0, 600)]              # one deletion: >= 99 %


def test_nuclear_depth_is_raw_bases_over_the_assembly(tmp_path):
    from mitoweaver import extend
    fa = tmp_path / 'nuc.fa'
    fa.write_text('>c1\n' + 'A' * 600 + '\n>c2\n' + 'C' * 400 + '\n')
    assert extend.nuclear_depth(50_000, str(fa)) == 50.0
    assert extend.nuclear_depth(None, str(fa)) is None
    assert extend.nuclear_depth(50_000, str(fa), organelle_bases=20_000) == 30.0   # organelle bases are not nuclear


def test_bulge_search_ends_on_a_node_shorter_than_its_overlap():
    """a palindromic repeat node linked to its own reverse with an overlap longer than itself: the step would be
    negative, a negative cycle; the search must still end (case N: mw-build ran for hours at +1.8 GB/min)"""
    from mitoweaver import reference as R
    class G:
        def arc(self, tail, head): return dict(ov=107, gap=0)
    out = {(0, '+'): [(0, '-', 5, 't', 'h')], (0, '-'): [(0, '+', 5, 't', 'h')]}
    dist = R.reach(G(), out, [105], (0, '+'), 3000)
    assert dist == {(0, '+'): 0, (0, '-'): 0}


def _graph_stage(vlen, arcs):
    """the reference graph stage on landmark arcs (s, t, reads, overlap): skip arcs out, then simplify"""
    from mitoweaver import reference as R
    arcs = [dict(s=s, t=t, reads=n, ov=ov, gap=0) for s, t, n, ov in arcs]
    g = R.Graph(arcs)
    skips = R.skip_arcs(g, arcs)
    for a in skips:
        g.remove(a['s'], a['t'])
    R.simplify(g, sorted((v << 1) | o for v in vlen for o in (0, 1)), vlen)
    return g, skips


def _run(vs, n):
    return [(x << 1, y << 1, n, 30) for x, y in zip(vs, vs[1:])]


def test_a_tandem_repeat_keeps_its_entry_and_exit():
    """a 65-bp tandem unit L (a self-loop, ~5 copies per read) between two single-copy runs A and B: the self-loop
    is no detour and no bubble branch, so A->L and L->B stay (Maxeza: the exit was removed as a skip arc and the
    entry as a bulge, and 163 reads broke there)"""
    A, B, L = range(0, 20), range(21, 41), 20
    arcs = _run(A, 150) + [(A[-1] << 1, L << 1, 162, 30), (L << 1, L << 1, 186, 32), (L << 1, B[0] << 1, 162, 30)] \
        + _run(B, 150) + [(B[-1] << 1, A[0] << 1, 150, 30)]
    g, skips = _graph_stage({v: 3000 for v in range(41)} | {L: 65}, arcs)
    assert not skips
    assert g.arc(A[-1] << 1, L << 1) and g.arc(L << 1, B[0] << 1) and g.arc(L << 1, L << 1)


def test_an_inverted_repeat_hairpin_is_not_a_bubble():
    """a short inverted repeat I around a 1-kb body B (X - I - B - I' - Y, one circle): from the end of I the reads
    go into B (141) or, at the inverted copy, into B reversed (139). Two branches into one node are an inverted
    repeat, not a bubble (Maxeza m32: the 139-read arc was removed and m32 became a dead end)"""
    X, I, B, Y = range(10, 20), (1, 2), range(3, 7), range(20, 30)
    arcs = _run(X, 150) + [(X[-1] << 1, I[0] << 1, 150, 65), (I[0] << 1, I[1] << 1, 150, 65),
                           (I[1] << 1, B[0] << 1, 141, 30), (B[-1] << 1, (I[1] << 1) | 1, 139, 30),
                           ((I[0] << 1) | 1, Y[0] << 1, 150, 65)] + _run(B, 141) + _run(Y, 150) \
        + [(Y[-1] << 1, X[0] << 1, 150, 30)]
    g, _ = _graph_stage({v: 3000 for v in (*X, *Y)} | {v: 77 for v in I} | {v: 250 for v in B}, arcs)
    assert g.arc(B[-1] << 1, (I[1] << 1) | 1) and g.arc(I[1] << 1, B[0] << 1)


def test_extension_accepts_nothing_without_the_nuclear_depth(tmp_path):
    """without the nuclear depth a NUMT cannot be told from mt sequence: nothing joins the mt reference"""
    from mitoweaver import extend
    reads = tmp_path / 'r.fa'; reads.write_text('>r1\nACGT\n')
    acc, rows, info = extend.new_sequence(str(reads), {'r1'}, 'mt.fa', 'pt.fa', 'nuc.fa', None, str(tmp_path / 'x'),
                                          'mw-build', 51, 'minimap2', 1)
    assert acc == {} and rows == [] and 'nuclear depth unknown' in info['skipped'] and (tmp_path / 'x').is_dir()


def test_a_bubble_is_a_variant_not_a_junction():
    """a direct repeat R (A2-R-B-R-A1) with two alleles P (100 reads) / Q (20) inside the single-copy arc A1..A2:
    a circle passes A1 once, so P and Q are alternatives. Q is listed as a variant; A1-P-A2 is one chain and A1,
    A2 are not forks (before: both flanks looked like repeat / Y ends)."""
    g = graph(dict(A1=6000, P=500, Q=400, A2=6000, R=800, B=9000),
              [('R', '+', 'A1', '+', 0), ('A1', '+', 'P', '+', 0), ('A1', '+', 'Q', '+', 0), ('P', '+', 'A2', '+', 0),
               ('Q', '+', 'A2', '+', 0), ('A2', '+', 'R', '+', 0), ('R', '+', 'B', '+', 0), ('B', '+', 'R', '+', 0)])
    p = paths_from([(('A1', 'P', 'A2'), 100), (('A1', 'Q', 'A2'), 20), (('A2', 'R', 'B'), 60), (('B', 'R', 'A1'), 60),
                    (('A2', 'R', 'A1'), 15), (('B', 'R', 'B'), 15)])
    nb, snb, chs = junctions.structure(g, p, set(p))
    kind = {tuple(BACK[m[0]] for m in c['nodes']): c['kind'] for c in chs}
    assert kind[('Q',)] == 'bubble' and kind[('A1', 'P', 'A2')] == 'unique' and kind[('R',)] == 'repeat'
    regions, longs, tips, variants, _ = junctions.repeat_regions(g, p, set(p))
    assert [[BACK[n] for n in r['members']] for r in regions] == [['R']] and longs == [] and tips == []
    (v,) = variants
    assert [BACK[m[0]] for m in v['nodes']] == ['Q'] and v['reads'] == 20


def test_a_rare_node_between_major_ends_does_not_fork_them():
    """X carries 4 reads from A to B beside a 200-read A-B link (2 % at both ends is 4.08): X is rare, A-B one chain"""
    g = graph(dict(A=8000, B=8000, X=300), [('A', '+', 'B', '+', 0), ('B', '+', 'A', '+', 0), ('A', '+', 'X', '+', 0),
                                            ('X', '+', 'B', '+', 0)])
    p = paths_from([(('A', 'B'), 200), (('B', 'A'), 200), (('A', 'X', 'B'), 4)])
    regions, longs, tips, variants, _ = junctions.repeat_regions(g, p, set(p))
    assert regions == [] and longs == [] and variants == []
    assert [(t['kind'], [BACK[m[0]] for m in t['nodes']]) for t in tips] == [('rare', ['X'])]


def test_a_repeat_no_read_spans_is_two_long_branches_and_circuits_still_pass_it():
    """a 30 kb direct repeat R (A-R-B-R) no read spans: its pairing is not measured. It is two long branches
    (one per forking end), not a region nobody can cross; the catalogue walks it: A-R, B-R and the master
    A-R-B-R, which is compound (the two subcircles, not told apart)."""
    from mitoweaver import catalogue
    g = graph(dict(A=20000, R=30000, B=15000),
              [('A', '+', 'R', '+', 0), ('R', '+', 'B', '+', 0), ('B', '+', 'R', '+', 0), ('R', '+', 'A', '+', 0)])
    p = paths_from([(('A', 'R'), 50), (('R', 'B'), 50), (('B', 'R'), 50), (('R', 'A'), 50)])
    regions, longs, tips, variants, _ = junctions.repeat_regions(g, p, set(p))
    assert regions == [] and [b['kind'] for b in longs] == ['repeat', 'repeat']
    assert {b['fork'] for b in longs} == {(NAME['R'], 'H'), (NAME['R'], 'T')}
    cat = catalogue.Catalogue(g, p, set(p), regions, [], longs)
    walks, _ = cat.enumerate()
    rows = sorted((cat.annotate(w) for w in walks), key=lambda r: r['bp'])
    assert [sorted({BACK[m[0]] for m in r['nodes']}) for r in rows] == [['B', 'R'], ['A', 'R'], ['A', 'B', 'R']]
    assert [r['compound'] for r in rows] == [False, False, True] and all(r['long_stems'] for r in rows)


def test_a_dead_end_hanging_from_two_nodes_is_a_tip_not_a_long_branch():
    """case N m6: a 126 bp node linked at one end to two major nodes, nothing at the other. It is a tip; the
    ends it hangs from are not forks (the circle A-B stays one chain)."""
    g = graph(dict(A=8000, B=8000, X=126), [('A', '+', 'B', '+', 0), ('B', '+', 'A', '+', 0), ('A', '+', 'X', '+', 0),
                                            ('B', '-', 'X', '+', 0)])
    p = paths_from([(('A', 'B'), 200), (('B', 'A'), 200), (('A', 'X'), 30)])
    p.update({f'y{k}#0': [(NAME['B'], '-'), (NAME['X'], '+')] for k in range(30)})
    regions, longs, tips, variants, _ = junctions.repeat_regions(g, p, set(p))
    assert regions == [] and longs == []
    assert [(t['kind'], [BACK[m[0]] for m in t['nodes']]) for t in tips] == [('tip', ['X'])]


def test_a_piece_shorter_than_its_overlap_is_spelled_by_position():
    """y (2 bp) sits inside x's last 3 bases; z overlaps y by 1, i.e. starts at x[7], not at the text's end"""
    from mitoweaver.graph import spell
    assert spell(['AAAACCCGT', 'CG', 'GTTT'], [3, 1]) == 'AAAACCCGTTT'
    assert spell(['ACGTAC', 'ACGG'], [2, 2], circular=True) == 'ACGTACG'[:6 + 4 - 2 - 2]


def test_a_cached_stage_is_reused_only_with_the_same_key_and_nothing_redone_before_it(tmp_path):
    import json
    from mitoweaver.run import Run
    out = str(tmp_path) + '/'
    calls = []
    def stage(name, value):
        return lambda: calls.append(name) or dict(value=value)
    v = dict(mitoweaver=dict(version='x', revision='r1'))
    R = Run(out, v)
    R.stage('a', stage('a', 1), key=1, cached=True); R.stage('b', stage('b', 2), key=2, cached=True)
    R = Run(out, v)
    assert R.stage('a', stage('a', 9), key=1, cached=True) == dict(value=1)                 # reused
    assert R.stage('b', stage('b', 9), key=2, cached=True) == dict(value=2)
    R = Run(out, v)
    R.stage('a', stage('a', 3), key='changed', cached=True)                                 # rerun ...
    assert R.stage('b', stage('b', 4), key=2, cached=True) == dict(value=4)                # ... and all after it
    R = Run(out, v)
    with pytest.raises(ZeroDivisionError):
        R.stage('c', lambda: 1 / 0)
    doc = json.load(open(out + 'mitoweaver.json'))
    assert doc['stages']['c']['status'] == 'failed' and 'ZeroDivisionError' in doc['stages']['c']['error']
    assert calls == ['a', 'b', 'a', 'b']


def test_readme_answers_the_three_questions(tmp_path):
    from mitoweaver import report
    out = str(tmp_path) + '/'
    (tmp_path / 'junctions.tsv').write_text(
        'unit\tkind\tbp\tnodes\tports\tspanning_reads\tpartial_reads\tstatus\tdetail\n'
        'R1\trepeat_region\t7322\tm1,m2\tm3H>m1T,m4H>m1T,m5T>m2H,m6T>m2H\t400\t900\tresolved\trare_reads=3\n'
        'L1\tlong_stem\t59793\tm7+\tm8H>m7T,m9H>m7T\t2\t.\tpairing_not_measured\tstem_kind=Y;fork=m7T;stem=m7H\n'
        'J1\trare_link\t0\t.\tm3T,m9H\t4\t.\tbelow_structural_share\tshare_a=0.004;share_b=0.003\n')
    (tmp_path / 'states.tsv').write_text('unit\tcomponent\tmajor_share\tcramers_v\nR1\t0\t0.990\t0.980\n')
    (tmp_path / 'circuits.tsv').write_text('circuit\tbp\tlayer\tcompound\tlong_stems\tshare_ref\tjunction_passages\n'
                                           'C1\t359000\t0\t0\tL1\t0.6\t4\nC2\t300000\t1\t1\tL1\t0.1\t4\n')
    doc = dict(sample='S', mitoweaver=dict(version='2.0.0', revision='abc'), warnings=['something to know'],
               results=dict(mt_graph=dict(nodes=45, bp=359252, links=61, mt_reads=18619),
                            reads=dict(mt=18619, unexplained=911),
                            junctions=dict(repeat_regions=1, zero_length=0, long_stems=1),
                            circuits=dict(circuits=2, by_layer={'0': 1, '1': 1}, compound=1, truncated=False,
                                          max_circuits=200000, contradicted=0, share_fit=16,
                                          share_unpassed_groups=[dict(group='R1', reads=12)],
                                          segments_off_layer0=[dict(nodes='m9+', bp=7130, in_higher_layer=True),
                                                               dict(nodes='m64+', bp=120, in_higher_layer=False)])))
    report.write(out, doc)
    text = (tmp_path / 'README.md').read_text()
    assert 'both targets and references' in text and 'work/candidates.fa' in text and '--reads' in text
    assert '1 layer-0 circuits' in text and '2 circuits in all' in text and '| C1 | 359.0 kb |' in text   # which
    assert 'fit 16' in text and 'reference value only' in text and 'the whole molecule is not' in text      # how sure
    assert 'seen only on higher-layer circuits' in text and 'not been seen on any enumerated circuit: m64+' in text
    assert 'R1 (12 cell votes)' in text
    assert '**L1** long stem (Y, 59.8 kb, fork m7T)' in text and 'more reads end inside (900)' in text              # unresolved
    assert '1 rare links (>= 3 reads' in text and 'J1 (m3T,m9H, 4 reads)' in text and 'something to know' in text and (tmp_path / 'COLUMNS.md').exists()


def test_the_catalogue_does_not_depend_on_the_order_of_its_segments():
    """a compound circuit whose doubled segment has the lowest index used to be missed (the walk closed at its start
    and stopped): library A listed 137 or 138 circuits depending on segment order. Every order must give the same set."""
    import itertools
    from mitoweaver import catalogue
    g = graph(dict(A=20000, R=30000, B=15000, C=9000),
              [('A', '+', 'R', '+', 0), ('R', '+', 'B', '+', 0), ('B', '+', 'R', '+', 0), ('R', '+', 'A', '+', 0),
               ('R', '+', 'C', '+', 0), ('C', '+', 'R', '+', 0)])
    p = paths_from([(('A', 'R'), 50), (('R', 'B'), 50), (('B', 'R'), 50), (('R', 'A'), 50), (('R', 'C'), 50), (('C', 'R'), 50)])
    regions, longs, _, _, _ = junctions.repeat_regions(g, p, set(p))
    base = catalogue.Catalogue(g, p, set(p), regions, [], longs)
    def names(cat, walks):
        return sorted(tuple(sorted(BACK[m[0]] for m in cat.annotate(w)['nodes'])) for w in walks)
    want = None
    for perm in itertools.permutations(range(len(base.segments))):
        cat = catalogue.Catalogue(g, p, set(p), regions, [], longs)
        segs = [base.segments[i] for i in perm]
        cat.segments = segs
        cat.seg_of_end = {}
        for i, c in enumerate(segs):
            cat.seg_of_end[c['a']] = (i, 'a'); cat.seg_of_end[c['b']] = (i, 'b')
        cat.cap = {k: base.cap[i] for k, i in enumerate(perm)}
        cat.stem_of = {k: base.stem_of[i] for k, i in enumerate(perm) if i in base.stem_of}
        got = names(cat, cat.enumerate()[0])
        want = want or got
        assert got == want
    assert any(n.count('R') > 1 for n in want)                   # compound walks through the long repeat are listed


def test_samples_table_flags_what_to_check(tmp_path, capsys):
    import json
    from mitoweaver import samples
    ok, bad = tmp_path / 'ok', tmp_path / 'bad'
    ok.mkdir(); bad.mkdir()
    base = dict(sample='A', mitoweaver=dict(version='2'), stages=dict(source=dict(status='done', result=dict(extension=[])),
                                                                circuits=dict(status='done')),
                results=dict(reads=dict(mt=9000, unexplained=10), mt_graph=dict(mt_reads=9000, bp=350000, nodes=40, links=50),
                             junctions=dict(repeat_regions=8), circuits=dict(circuits=20, by_layer={'0': 5},
                                                                             share_groups_unpassed=0)),
                warnings=['3 of 50 links have no exact overlap after polishing'])
    (ok / 'mitoweaver.json').write_text(json.dumps(base))
    (ok / 'circuits.tsv').write_text('circuit\tbp\tlayer\nC1\t350000\t0\nC2\t200000\t1\n')
    b = json.loads(json.dumps(base)); b['sample'] = 'B'
    b['stages']['circuits'] = dict(status='failed', error='x')
    b['results']['reads'] = dict(mt=2000, unexplained=900)
    b['results']['mt_graph']['mt_reads'] = 2000
    b['warnings'].append('nuclear depth unknown (give --raw or --nuclear-depth): no mt sequence is added from the reads')
    (bad / 'mitoweaver.json').write_text(json.dumps(b))
    samples.main([str(ok), str(bad), str(tmp_path / 'none')])
    rows = capsys.readouterr().out.strip().split('\n')
    head = rows[0].split('\t')
    r = [dict(zip(head, x.split('\t'))) for x in rows[1:]]
    assert r[0]['check'] == 'ok' and r[0]['layer0_lengths_kb'] == '350.0' and r[0]['layer0_circuits'] == '5'
    assert r[1]['status'] == 'failed' and 'stage circuits failed' in r[1]['check'] and 'nuclear depth unknown' in r[1]['check']
    assert '< 3000 mt reads' in r[1]['check'] and '> 5% unexplained reads' in r[1]['check']
    assert r[2]['status'] == 'no mitoweaver.json'


def test_mitoweaver_assemble_makes_the_nuclear_assembly_with_hifiasm(tmp_path):
    """mw assemble: hifiasm primary contigs become NAME.asm.fa with assembly.json beside it"""
    import json, subprocess
    from mitoweaver import cli
    exe = tmp_path / 'hifiasm'
    exe.write_text('#!/bin/sh\nif [ "$1" = "--version" ]; then echo 0.25.0-fake; exit 0; fi\n'
                   'while [ $# -gt 0 ]; do case $1 in -o) p=$2; shift;; esac; shift; done\n'
                   'printf "S\\tptg1\\tACGTACGTAC\\tLN:i:10\\nS\\tptg2\\tACG\\tLN:i:3\\nA\\tptg1\\t0\\t+\\tr\\t0\\t10\\n" > $p.bp.p_ctg.gfa\n')
    exe.chmod(0o755)
    out = tmp_path / 'S1_asm'
    (tmp_path / 'reads.fa').write_text('>r\nACGT\n')
    cli.main(['assemble', '-i', str(tmp_path / 'reads.fa'), '-o', str(out), '-s', 'S1', '--hifiasm', str(exe)])
    assert (out / 'S1.asm.fa').read_text() == '>ptg1\nACGTACGTAC\n>ptg2\nACG\n'
    info = json.load(open(out / 'assembly.json'))
    assert info['contigs'] == 2 and info['bp'] == 13 and info['n50'] == 10 and info['version'] == '0.25.0-fake'
    bad = tmp_path / 'bad'
    bad.write_text('#!/bin/sh\nexit 3\n'); bad.chmod(0o755)
    with pytest.raises(subprocess.CalledProcessError):
        cli.main(['assemble', '-i', str(tmp_path / 'reads.fa'), '-o', str(tmp_path / 'b'), '--hifiasm', str(bad)])


def test_the_pinned_oatk_revision_is_the_vendored_one():
    from mitoweaver import tools
    f = os.path.join(os.path.dirname(__file__), '..', 'third_party', 'oatk', 'REVISION')
    assert tools.OATK_REVISION == open(f).read().strip()


def test_cli_dispatches_and_names_the_sample_after_the_output(tmp_path, capsys):
    from mitoweaver import cli
    with pytest.raises(SystemExit):
        cli.main(['--version'])
    assert capsys.readouterr().out.startswith('mw ')
    assert cli.main([]) == 1
    with pytest.raises(SystemExit):                       # -g is required
        cli.main(['-i', 'reads.fq', '-o', str(tmp_path / 'S1')])
    reads = tmp_path / 'r.fq'; reads.write_text('@r\nACGT\n+\nIIII\n')
    with pytest.raises(SystemExit):                       # a missing -g file stops the run before anything starts
        cli.main(['-i', str(reads), '-g', str(tmp_path / 'missing.fa'), '-o', str(tmp_path / 'S2')])
    assert not (tmp_path / 'S2').exists()


def test_stage_keys_follow_program_content_not_install_path(tmp_path):
    """the same Oatk binary and profiles installed in another environment keep the stage key (0.9.2 -> 0.9.4: the
    key held the binary's path and time, and every refreshed sample ran Oatk and the recruit again)"""
    from mitoweaver import run
    for env in ('a', 'b'):
        (tmp_path / env / 'db').mkdir(parents=True)
        (tmp_path / env / 'mw-oatk').write_bytes(b'binary')
        for f in ('angiosperm_mito.fam', 'angiosperm_pltd.fam'):
            (tmp_path / env / 'db' / f).write_text('profile')
    key = lambda env: (run._code(programs=[str(tmp_path / env / 'mw-oatk')]),
                       run._profiles(str(tmp_path / env / 'db'), 'angiosperm'))
    assert key('a') == key('b')
    (tmp_path / 'b' / 'db' / 'angiosperm_mito.fam').write_text('other profile')
    assert key('a') != key('b')


def test_projection_leaves_a_side_branch_as_its_own_piece():
    """a short branch hung on one link of a circle, forking inside (Arabidopsis case L: 504 bp on one link): the
    linear projection writes it as a piece of its own. Before, every component had to be crossed twice by links, which
    made the solve infeasible there and, on this graph, wrote the fork node 4 times at a coverage of 1"""
    import random
    from mitoweaver import graph, projection
    random.seed(1)
    seq = {n: ''.join(random.choice('ACGT') for _ in range(L)) for n, L in dict(m1=20000, m2=20000, m3=100, m4=100, m5=100).items()}
    links = [('m1', '+', 'm2', '+'), ('m2', '+', 'm1', '+'), ('m1', '+', 'm3', '+'), ('m3', '+', 'm4', '+'), ('m3', '+', 'm5', '+')]
    g = graph.UFG(seq, {((a, oa), (b, ob)): dict(ov=0, reads=10) for a, oa, b, ob in links})
    p = projection.solve(g, {n: 1.0 for n in seq}, linear=True)
    assert set(p['copies'].values()) == {1} and len(p['pieces']) == 2


def _stage(arcs, vlen, ov=30):
    """the reference graph stage on landmark arcs (s_vertex, t_vertex, reads) on the '+' strand, ov 30: returns the
    rule 5 + 6 read path function (vertex list -> node path with None at breaks), the node of a vertex, and counts"""
    from mitoweaver import reference as R
    arcs = [dict(s=a << 1 if a >= 0 else ((-a) << 1) | 1, t=b << 1 if b >= 0 else ((-b) << 1) | 1, reads=n, ov=ov, gap=0)
            for a, b, n in arcs]                                    # a negative vertex: its reverse strand
    g = R.Graph(arcs)
    for a in R.skip_arcs(g, arcs):
        g.remove(a['s'], a['t'])
    bubbles = []
    nodes, where, lens, heads, tails, label, counts = R.simplify(g, sorted((v << 1) | o for v in vlen for o in (0, 1)),
                                                               vlen, bubbles)
    spans = R.state_spans(g, nodes, vlen)
    fwd, rev = R.carry_index(bubbles, where, g, heads, tails)
    def path(states, carry=True):
        st = R.carry(states, fwd, rev, vlen, where, heads, tails, spans, lens) if carry else states
        return R.read_path(st, where, spans, heads, tails, lens)
    node = lambda v, o=0: where[(v << 1) | o][:2] if ((v << 1) | o) in where else None
    return path, node, counts, bubbles


# bubble fixture: A (0-2) -> H (3, 96 reads) / W (4, 4 reads) -> M (5-7); W also -> X (8, 4 reads)
_BUBBLE = [(0, 1, 100), (1, 2, 100), (2, 3, 96), (3, 5, 96), (2, 4, 4), (4, 5, 4), (5, 6, 100), (6, 7, 100)]
_BVLEN = {0: 3000, 1: 3000, 2: 3000, 3: 1500, 4: 1450, 5: 3000, 6: 3000, 7: 3000}
_rc = lambda states: [s ^ 1 for s in reversed(states)]


def test_rule6_carries_a_read_that_rejoins_along_its_own_bubbles_heavier_branch():
    """a read A,W,M took the popped weaker branch W and rejoined at M: it is carried along H (0.9.8: it broke);
    the same read the other way round gets the reverse path (both strands pick the same stretch)"""
    path, node, counts, bubbles = _stage(_BUBBLE, _BVLEN)
    assert counts['bulge_arcs'] == 1 and len(bubbles) == 1
    read = [0 << 1, 1 << 1, 2 << 1, 4 << 1, 5 << 1, 6 << 1]
    assert None in path(read, carry=False)
    fwd = path(read)
    assert None not in fwd and node(4) not in fwd and node(3) in fwd
    flip = lambda m: (m[0], '-' if m[1] == '+' else '+')
    assert path(_rc(read)) == [flip(m) for m in reversed(fwd)]


def test_rule6_leaves_a_read_that_does_not_rejoin_as_it_was():
    """nothing is lost when a read does not reach the bubble's rejoin: it ends on W, or runs past the length limit"""
    path, node, counts, bubbles = _stage(_BUBBLE, _BVLEN)
    ends_on_w = [0 << 1, 1 << 1, 2 << 1, 4 << 1]
    assert path(ends_on_w) == path(ends_on_w, carry=False)
    too_long = [0 << 1, 1 << 1, 2 << 1] + [4 << 1] * 3 + [5 << 1]     # 3 x 1,450 bp of W landmarks > BULGE_REACH
    assert path(too_long) == path(too_long, carry=False)


def test_rule6_never_carries_a_read_through_a_repeat_it_did_not_take():
    """codex review: A -> H / W -> M popped; H -> R -> X and W -> X. A read A,W,X leaves by W but never reaches M:
    it must not be written A,H,R,X (a passage through R that no read made); it stays as in 0.9.8"""
    arcs = [(0, 1, 100), (1, 2, 100), (2, 3, 100), (2, 4, 10), (3, 5, 100), (4, 5, 10), (3, 9, 100), (4, 8, 10),
            (9, 8, 100), (9, 10, 100), (11, 9, 100), (5, 6, 100), (8, 12, 100)]
    vlen = {v: 5000 for v in range(13)} | {3: 1000, 4: 1000, 9: 1000}
    path, node, counts, bubbles = _stage(arcs, vlen)
    read = [0 << 1, 1 << 1, 2 << 1, 4 << 1, 8 << 1]
    assert path(read) == path(read, carry=False) and node(9) not in path(read)


def test_skip_rule_keeps_a_heavy_arc_beside_a_light_way_round():
    """s -> t with 400 reads beside s -> x -> t with 5 reads is a route of its own, not a landmark dropout; a 5-read
    s -> t beside a 400-read s -> x -> t is a dropout and goes"""
    from mitoweaver import reference as R
    heavy = [dict(s=0, t=4, reads=400, ov=30, gap=0), dict(s=0, t=2, reads=5, ov=30, gap=0), dict(s=2, t=4, reads=5, ov=30, gap=0)]
    light = [dict(s=0, t=4, reads=5, ov=30, gap=0), dict(s=0, t=2, reads=400, ov=30, gap=0), dict(s=2, t=4, reads=400, ov=30, gap=0)]
    assert R.skip_arcs(R.Graph(heavy), heavy) == []
    assert [(a['s'], a['t']) for a in R.skip_arcs(R.Graph(light), light)] == [(0, 4)]


def test_a_junction_arm_is_no_bubble_for_a_light_side_path():
    """case P: a 677-read arm leaving a two-copy repeat was popped as a bubble because a 4-read side path reached the
    heavier branch. A branch rejoins only along links carrying half its reads"""
    arcs = [(0, 1, 100), (1, 2, 777), (2, 3, 777), (1, 4, 677), (4, 5, 677), (4, 6, 4), (6, 3, 4), (3, 7, 777), (5, 8, 677)]
    vlen = {v: 5000 for v in range(9)} | {2: 100, 4: 100, 6: 60}
    path, node, counts, bubbles = _stage(arcs, vlen)
    popped = {(b['fork'] >> 1, b['weak'] >> 1) for b in bubbles}
    assert (1, 4) not in popped and (2, 4) not in popped            # the arm stays
    assert popped <= {(3, 6), (4, 6)}                               # only the 4-read side path may go
    assert None not in path([0 << 1, 1 << 1, 4 << 1, 5 << 1, 8 << 1])


def test_rule6_drops_overlapping_candidates_on_both_strands():
    """codex round 2: bubbles A->H/W->M and B->J/V->N whose stretches cross in a read A,W,B,V,M,N: carried either way
    they gave different paths and lost B; overlapping candidates are now both left, the read stays as it was"""
    names = 'A H W B V M J N P Q Z'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('P', 'A', 100), ('A', 'H', 100), ('A', 'W', 10), ('H', 'M', 100), ('W', 'B', 10),
            ('Q', 'B', 100), ('B', 'V', 10), ('B', 'J', 100), ('V', 'M', 10), ('M', 'N', 100), ('J', 'N', 100), ('N', 'Z', 200)]]
    vlen = dict(zip(range(11), [200, 600, 200, 200, 200, 200, 400, 200, 5000, 5000, 5000]))
    path, node, counts, bubbles = _stage(arcs, vlen)
    read = [v[x] << 1 for x in 'A W B V M N'.split()]
    flip = lambda m: m if m is None else (m[0], '-' if m[1] == '+' else '+')
    assert path(read) == path(read, carry=False)
    assert path(_rc(read)) == [flip(m) for m in reversed(path(read))]


def test_rule6_does_not_carry_through_a_repeat_on_the_heavier_branch():
    """codex round 2: the recorded heavier branch H,R passes a repeat R (two ways in, two out): a read A,W,M would get
    a passage through R it never made; such a bubble is not used"""
    names = 'A H R M W Q Y'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('A', 'H', 100), ('H', 'R', 100), ('R', 'M', 100), ('A', 'W', 10), ('W', 'M', 10),
            ('Q', 'R', 100), ('R', 'Y', 100)]]
    vlen = {i: 5000 for i in range(7)} | {v['H']: 750, v['R']: 750, v['W']: 1500}
    path, node, counts, bubbles = _stage(arcs, vlen)
    read = [v[x] << 1 for x in 'A W M'.split()]
    assert path(read) == path(read, carry=False) and node(v['R']) not in path(read)


def test_a_bubble_needs_its_reads_to_get_through_the_nodes_on_its_way():
    """codex round 2: W,X compact into one node whose inner arc W->X has 4 reads; the 677-read branch F->W cannot
    rejoin through it (half its reads needed) and stays"""
    names = 'F H W X M'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('F', 'H', 1000), ('F', 'W', 677), ('H', 'M', 1000), ('W', 'X', 4), ('X', 'M', 677)]]
    vlen = {v['F']: 5000, v['M']: 5000, v['H']: 1000, v['W']: 500, v['X']: 500}
    path, node, counts, bubbles = _stage(arcs, vlen)
    assert not any(b['weak'] == v['W'] << 1 for b in bubbles)


def test_a_popped_arc_is_never_taken_as_the_heavier_branch():
    """codex round 2: A->H (20), A->M (20), H->M (10), H self-loop: the arc popped first must not serve as the heavier
    branch of a later pop at the same place (M was cut off from A)"""
    arcs = [(0, 1, 20), (0, 2, 20), (1, 2, 10), (1, 1, 100)]
    vlen = {0: 5000, 1: 100, 2: 5000}
    path, node, counts, bubbles = _stage(arcs, vlen)
    assert None not in path([0 << 1, 1 << 1, 2 << 1]) or None not in path([0 << 1, 2 << 1])


def test_rule6_is_symmetric_for_a_weaker_branch_of_no_landmark():
    """codex round 2: weak == merge (the weaker branch is the direct arc into the merge): both strands carry"""
    from mitoweaver import reference as R
    b = dict(fork=0, weak=4, merge=4, heavy=[2], weak_reads=20, major_reads=30)
    fwd = {(0, 4): [b]}
    rev = {5: [b]}
    vlen = {0: 5000, 1: 1500, 2: 5000}
    read = [0, 4]
    assert R.carry(read, fwd, rev, vlen) == [0, 2, 4]
    assert R.carry(_rc(read), fwd, rev, vlen) == _rc([0, 2, 4])


def test_rule6_takes_the_outer_of_two_nested_bubbles_on_both_strands():
    """Review round 2: an inner bubble B->J/V->M inside the weaker branch X of an outer one A->H/X->M sharing its merge
    M; forward picked the outer stretch, reverse the inner one (case M: 475 reads). The nested candidate is
    dropped, the outer one used, on both strands"""
    names = 'P A H X B J V M Z'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('P', 'A', 110), ('A', 'H', 100), ('H', 'M', 100), ('A', 'X', 10), ('X', 'B', 10),
            ('B', 'J', 6), ('J', 'M', 6), ('B', 'V', 4), ('V', 'M', 4), ('M', 'Z', 110)]]
    vlen = {i: 5000 for i in range(9)} | {v[x]: 200 for x in 'X B J V'.split()} | {v['H']: 540}
    path, node, counts, bubbles = _stage(arcs, vlen)
    assert len(bubbles) == 2                                 # both popped
    read = [v[x] << 1 for x in 'P A X B V M Z'.split()]
    flip = lambda m: m if m is None else (m[0], '-' if m[1] == '+' else '+')
    fwd = path(read)
    assert path(_rc(read)) == [flip(m) for m in reversed(fwd)]
    assert None not in fwd and node(v['X']) not in fwd and node(v['H']) in fwd   # along the outer heavier branch


def test_rule6_two_bubbles_end_to_end_in_one_read():
    """Review round 3: the merge of one bubble is the fork of the next (A->H/W->M, M->J/V->N); a read through both weaker
    branches gets both carried, the shared state written once (the C++ copy used an inverted range there: a crash under
    libstdc++)"""
    from mitoweaver import reference as R
    b1 = dict(fork=0, weak=2, merge=6, heavy=[4], weak_reads=10, major_reads=100)
    b2 = dict(fork=6, weak=8, merge=12, heavy=[10], weak_reads=10, major_reads=100)
    fwd = {(0, 2): [b1], (6, 8): [b2]}
    rev = {7: [b1], 13: [b2]}
    vlen = {v: 500 for v in range(8)}
    read = [0, 2, 6, 8, 12]
    assert R.carry(read, fwd, rev, vlen) == [0, 4, 6, 10, 12]
    assert R.carry(_rc(read), fwd, rev, vlen) == _rc([0, 4, 6, 10, 12])



def test_rule6_heavier_branch_may_not_run_through_the_merge_node_the_other_way():
    """codex round 3: heavy = H, M-, X (it passes the merge node M backwards, a junction) before entering M; the
    fork/merge exemption let it through and a read A,W,M got a passage M- no read made. Refused now"""
    names = 'Z A H W M X Q Y'.split()          # Z pads vertex 0 so every real vertex can be negated
    v = {x: i for i, x in enumerate(names)}
    V = lambda x: -v[x[:-1]] if x.endswith('-') else v[x]
    arcs = [(V(a), V(b), n) for a, b, n in [('A', 'H', 100), ('H', 'M-', 100), ('M-', 'X', 100), ('X', 'M', 100),
            ('A', 'W', 10), ('W', 'M', 10), ('Q', 'M-', 100), ('M-', 'Y', 100)]]
    vlen = {i: 5000 for i in range(8)} | {v['H']: 300, v['W']: 1100, v['M']: 500, v['X']: 300}
    path, node, counts, bubbles = _stage(arcs, vlen, ov=0)
    read = [v[x] << 1 for x in 'A W M'.split()]
    assert path(read) == path(read, carry=False)


def test_rule6_never_deletes_an_observation_of_a_junction_on_the_weaker_stretch():
    """codex round 3: outer bubble A->H/W->M holds a surviving repeat B (in W, Q; out J, Y, V) on its weaker stretch;
    carrying A,W,B,V,M along H deleted the read's passage W->B->J/V. A candidate whose stretch holds a landmark on a
    node with more than one way in or out is not carried"""
    names = 'A H W B V M J P Q Z Y'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('P', 'A', 100), ('A', 'H', 100), ('A', 'W', 10), ('H', 'M', 100), ('W', 'B', 10),
            ('Q', 'B', 100), ('B', 'V', 10), ('B', 'J', 100), ('B', 'Y', 90), ('V', 'M', 10), ('J', 'M', 100), ('M', 'Z', 200)]]
    vlen = {i: 5000 for i in range(11)} | {v['A']: 200, v['H']: 1900, v['W']: 1500, v['B']: 200, v['V']: 200, v['M']: 200, v['J']: 200}
    path, node, counts, bubbles = _stage(arcs, vlen, ov=0)
    read = [v[x] << 1 for x in 'A W B V M'.split()]
    assert node(v['B']) in path(read)


def test_rule6_never_deletes_a_passage_that_rule5_fills_in():
    """codex round 4: the read A,W,U,V,M misses the landmark of the repeat R between U and V; rule 5 fills R in and the
    passage U->R->V counts. The stretch's own rule-5 walk passes a junction, so it is not carried"""
    names = 'A H W U R V M Q Y P Z S'.split()
    v = {x: i for i, x in enumerate(names)}
    arcs = [(v[a], v[b], n) for a, b, n in [('P', 'A', 100), ('A', 'H', 100), ('A', 'W', 10), ('W', 'U', 10), ('U', 'R', 10),
            ('R', 'V', 10), ('V', 'M', 10), ('H', 'M', 100), ('Q', 'R', 100), ('R', 'Y', 100), ('M', 'Z', 200), ('S', 'W', 100),
            ('Z', 'P', 100), ('Z', 'S', 9), ('Y', 'Q', 100), ('U', 'V', 3)]]
    vlen = {i: 5000 for i in range(12)} | {v[x]: 200 for x in 'A U R V M'.split()} | {v['H']: 1700, v['W']: 1100}
    path, node, counts, bubbles = _stage(arcs, vlen, ov=0)
    read = [v[x] << 1 for x in 'A W U V M'.split()]
    assert path(read) == path(read, carry=False) and node(v['R']) in path(read)


def test_oatk_reruns_a_failed_attempt_made_by_another_oatk_build(tmp_path):
    """a sample where an older Oatk build found no mt (case H: the pooled last histogram bin read as the peak) is rerun
    by the current build instead of taking the old failure as final"""
    from mitoweaver import oatk, tools
    v = f'1.0-ufg+{tools.OATK_REVISION}'
    db = _oatk_db(tmp_path)
    out = tmp_path / 'a'; out.mkdir()
    (out / 'oatk.log').write_text('[M::main] Version: 1.0-ufg+older\\n[E::pathfinder] no mitochondrial segments found in annotation\\n')
    mt, pt, rep = oatk.run(str(tmp_path / 'r.fa'), str(out), 'S', 4, _fake_oatk(tmp_path, v), str(tmp_path / 'nhmmscan'), db)
    assert rep['core_genes'] == 24 and (tmp_path / 'cf.txt').read_text().split() == ['5']


def test_a_fully_keyed_stage_is_reused_after_an_earlier_stage_was_redone(tmp_path):
    """the recruit's key names every input (reads, contigs, code, minimap2): after the Oatk stage reran but kept its
    contigs, the recruit is reused if its output exists; without the output, or with another key, it reruns"""
    from mitoweaver.run import Run
    out = str(tmp_path) + '/'
    cand = tmp_path / 'candidates.fa'
    calls = []
    stage = lambda name, value: (lambda: calls.append(name) or dict(value=value))
    v = dict(mitoweaver=dict(version='x', revision='r1'))
    R = Run(out, v)
    R.stage('oatk', stage('oatk', 1), key='oatk-1', cached=True)
    cand.write_text('>r\nA\n')
    R.stage('recruit', stage('recruit', 2), key='rec', cached=True, outputs=[str(cand)])
    R = Run(out, v)
    R.stage('oatk', stage('oatk', 1), key='oatk-2', cached=True)                            # new Oatk build: reruns
    assert R.stage('recruit', stage('recruit', 9), key='rec', cached=True, outputs=[str(cand)]) == dict(value=2)
    assert R.stage('source', stage('source', 3), key='src', cached=True) == dict(value=3)   # the cascade still holds
    cand.unlink()
    R = Run(out, v)
    R.stage('oatk', stage('oatk', 1), key='oatk-3', cached=True)
    assert R.stage('recruit', stage('recruit', 5), key='rec', cached=True, outputs=[str(cand)]) == dict(value=5)
    assert calls == ['oatk', 'recruit', 'oatk', 'source', 'oatk', 'recruit']


def test_inputs_may_be_gzip_compressed(tmp_path):
    """a nuclear assembly given as .fna.gz (O. malampuzhaensis, O. minuta, Y476) was read as text and stopped the run;
    every FASTA MitoWeaver reads itself is opened by its first two bytes, whatever its name"""
    import gzip
    from mitoweaver import source, graph
    plain, packed = tmp_path / 'a.fa', tmp_path / 'b.fna.gz'
    plain.write_text('>c1 x\nACGT\nAC\n>c2\nGG\n')
    with gzip.open(packed, 'wt') as f:
        f.write('>c1 x\nACGT\nAC\n>c2\nGG\n')
    odd = tmp_path / 'c.fa'                                   # compressed under a plain name
    odd.write_bytes(packed.read_bytes())
    for p in (plain, packed, odd):
        assert list(source._fasta(str(p))) == [('c1', 'ACGTAC'), ('c2', 'GG')]
        assert graph.read_lengths(str(p)) == {'c1': 6, 'c2': 2}


def test_no_reference_share_over_a_truncated_catalogue(tmp_path, monkeypatch):
    """msh1 mutant case M reached MAX_CIRCUITS (200,000) and spent > 4 h fitting shares over them: a truncated
    catalogue gets no share fit (share_ref '.', share_skipped says why); a complete one still does"""
    from mitoweaver import catalogue, shares
    g = graph(dict(A=20000, R=500, B=15000),
              [('A', '+', 'R', '+', 120), ('B', '+', 'R', '+', 120), ('R', '+', 'B', '+', 115), ('R', '+', 'A', '+', 115)])
    p = paths_from([(('A', 'R', 'B'), 100), (('B', 'R', 'A'), 100), (('A', 'R', 'A'), 10), (('B', 'R', 'B'), 10)])
    regions, longs, _, _, _ = junctions.repeat_regions(g, p, set(p))
    called = []
    real = shares.run
    monkeypatch.setattr(shares, 'run', lambda *a, **k: called.append(1) or real(*a, **k))
    full = catalogue.build(g, p, set(p), regions, [], longs, str(tmp_path) + '/')
    assert not full['truncated'] and called and full['share_skipped'] is None
    monkeypatch.setattr(catalogue, 'MAX_CIRCUITS', 2)
    called.clear()
    cut = catalogue.build(g, p, set(p), regions, [], longs, str(tmp_path) + '/')
    assert cut['truncated'] and not called and cut['share_skipped'] == 'catalogue truncated'
    assert all(l.split('\t')[5] == '.' for l in open(tmp_path / 'circuits.tsv').read().splitlines()[1:])


def test_a_bubble_search_stops_after_reach_nodes(monkeypatch):
    """a nuclear tangle (organelle-poor wild rice case B: every bubble search visited ~200,000 nodes, the graph stage
    ran > 13 h) is cut off: the search discovers at most REACH_NODES nodes; mt graphs never come near it (max 2,153)"""
    from mitoweaver import reference as R
    monkeypatch.setattr(R, 'REACH_NODES', 5)
    n = 40                                                     # a chain fanning out: every node reachable, 0-length steps
    out = {(i, o): [] for i in range(n) for o in '+-'}
    for i in range(n - 1):
        out[(i, '+')].append((i + 1, '+', 10, i, i + 1))
    class G:
        def arc(self, t, h): return dict(ov=100, gap=0)
    dist = R.reach(G(), out, [50] * n, (0, '+'), 3000)
    assert len(dist) == 5


def test_hifiasm_kmer_peaks_are_read_from_its_log(tmp_path):
    from mitoweaver.assemble import kmer_peaks
    log = tmp_path / 'hifiasm.log'
    log.write_text('[M::ha_ft_gen] peak_hom: 58; peak_het: -1\n[M::ha_pt_gen] peak_hom: 62; peak_het: 30\n')
    assert kmer_peaks(str(log)) == (62, 30)
    log.write_text('[M::ha_pt_gen] peak_hom: 22; peak_het: -1\n')
    assert kmer_peaks(str(log)) == (22, None)
    assert kmer_peaks(str(tmp_path / 'missing.log')) is None


def test_a_kmer_peak_needs_a_valley_before_it(tmp_path):
    # case D: the histogram falls from coverage 4 on; hifiasm named a bump at 58 its peak
    from mitoweaver.assemble import kmer_peaks
    def log(counts, peak):
        lines = [f'[M::ha_hist_line] {k:5d}: ***** {n}' for k, n in sorted(counts.items())]
        return '\n'.join(lines + [f'[M::ha_analyze_count] peak_hom: {peak}; peak_het: -1']) + '\n'
    falling = {k: 1000000 // k for k in range(2, 120)}
    falling[58] = falling[57] + 5
    (tmp_path / 'a.log').write_text(log(falling, 58))
    assert kmer_peaks(str(tmp_path / 'a.log')) is None
    peaked = {k: 1000000 // k + (500000 if 18 <= k <= 26 else 0) for k in range(2, 60)}
    peaked[22] += 100000
    (tmp_path / 'b.log').write_text(log(peaked, 22))
    assert kmer_peaks(str(tmp_path / 'b.log')) == (22, None)


def test_contig_read_depth_is_the_length_weighted_median(tmp_path):
    from mitoweaver.assemble import contig_read_depth
    gfa = tmp_path / 'x.bp.p_ctg.noseq.gfa'
    gfa.write_text('S\tc1\t*\tLN:i:1000000\trd:i:8\n'          # haplotigs of a heterozygous genome
                   'S\tc2\t*\tLN:i:800000\trd:i:8\n'
                   'S\tc3\t*\tLN:i:500000\trd:i:16\n'          # a collapsed homozygous stretch
                   'S\tc4\t*\tLN:i:20000\trd:i:900\n'          # a repeat
                   'S\tc5\t*\tLN:i:3000000\trd:i:0\n'          # nothing overlaps it: left out
                   'A\tc1\t0\t+\tr1\t0\t20000\tid:i:1\tHG:A:a\n')
    assert contig_read_depth(str(gfa)) == 8 + 1.5       # hifiasm's rd misses the read itself and is truncated
    assert contig_read_depth(str(tmp_path / 'missing.gfa')) is None


def test_the_kmer_peak_is_judged_on_the_histogram_printed_with_it(tmp_path):
    # hifiasm prints a histogram and peaks per counting pass; the last peak goes with the last histogram
    from mitoweaver.assemble import kmer_peaks
    def block(counts, peak):
        return [f'[M::ha_hist_line] {k:5d}: ***** {n}' for k, n in sorted(counts.items())] + \
               [f'[M::ha_analyze_count] peak_hom: {peak}; peak_het: -1']
    raw = {k: 1000000 // k for k in range(2, 80)}                       # first pass: no peak at 30
    corrected = {k: (900000 if k == 30 else 100000 // k) for k in range(2, 80)}
    (tmp_path / 'a.log').write_text('\n'.join(block(raw, 3) + block(corrected, 30)) + '\n')
    assert kmer_peaks(str(tmp_path / 'a.log')) == (30, None)
    (tmp_path / 'b.log').write_text('\n'.join(block({k: 10 for k in range(2, 20)}, 40)) + '\n')
    assert kmer_peaks(str(tmp_path / 'b.log')) is None                 # the peak is not in its histogram
