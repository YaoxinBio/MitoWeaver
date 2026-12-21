"""mitoweaver.numt_sites: NUMT allele typing of reads (an audit label, 0.9.17)."""
from mitoweaver import numt_sites as N


def test_observe_reads_bases_at_target_positions():
    cs = ':5*ag:3-tt:4+cc:2'                       # target: 5 =, 1 X, 3 =, 2 D, 4 =, (I), 2 =
    assert N.observe(cs, 100, [100, 105, 107, 109, 110, 112, 116]) == \
        {100: '=', 105: 'G', 107: '=', 109: '-', 110: '-', 112: '=', 116: '='}
    subs, edits = N.differences(cs, 100)
    assert subs == {105: ('A', 'G')} and edits == [105, 109, 110, 115]


def test_pieces_split_at_long_indels():
    cs = ':3000-' + 'a' * 60 + ':2500*ct:10'
    assert N.pieces(cs, 0) == [(0, 3000, ':3000', 0, 3000), (3060, 3060 + 2511, ':2500*ct:10', 3000, 3000 + 2511)]
    # codex review: a 10 kb insertion between two pieces moves the second piece 10 kb along the nuclear contig
    ins = ':3000+' + 'a' * 10000 + ':3000'
    assert [(a, b) for *_, a, b in N.pieces(ins, 0)] == [(0, 3000), (13000, 16000)]


def test_homopolymer_context_is_detected():
    # codex review: a true mt read with +A and -G in 'AAAAA CCCCC GGGGG' aligned as two substitutions
    assert N._homopolymer('TTAAAAACCCCCGGGGGTT', 7)
    assert not N._homopolymer('ACGTACGTAC', 4)


def _setup():
    k1, k2, k3 = ('mt', 100), ('mt', 300), ('mt', 500)
    sites = {k1: dict(ref='A', alt={'G': {'X'}}), k2: dict(ref='C', alt={'T': {'X', 'Y'}}),
             k3: dict(ref='G', alt={'A': {'Y'}})}
    kept = {(k1, 'G'): {'X'}, (k2, 'T'): {'X', 'Y'}, (k3, 'A'): {'Y'}}
    return k1, k2, k3, sites, kept


def test_any_numt_meeting_strong_is_reported():
    k1, k2, k3, sites, kept = _setup()
    # X: alt at k1, k2 (strong); Y: alt at k2, ref at k3 (mixed) -> strong via X (codex: best-score pick hid X)
    label, n, *_ = N.call({k1: {'G'}, k2: {'T'}, k3: {'G'}}, sites, kept)
    assert label == 'numt_strong' and n == 'X'


def test_other_bases_and_conflicts_are_not_ignored():
    k1, k2, k3, sites, kept = _setup()
    assert N.call({k1: {'G'}, k2: {'G'}}, sites, kept)[0] == 'mixed'          # other base at X's second site
    assert N.call({k1: {'G'}, k2: {'T', 'C'}}, sites, kept)[0] == 'mixed'     # the read's two alignments disagree
    assert N.call({k1: {'A'}, k2: {'C'}}, sites, kept)[0] == 'mt_sites'
    assert N.call({}, sites, kept)[0] == 'no_sites'


def test_alleles_an_mt_haplotype_shares_are_dropped():
    k1, k2, k3, sites, kept0 = _setup()
    sites = {k1: dict(ref='A', alt={'G': {'X'}}), k2: dict(ref='C', alt={'T': {'X'}})}
    # 10 reads carry G at k1 but the mt allele at X's other site k2: an mt haplotype, not the NUMT
    obs = {f'h{i}': {k1: {'G'}, k2: {'C'}} for i in range(10)}
    obs.update({f'n{i}': {k1: {'G'}, k2: {'T'}} for i in range(5)})
    kept, dropped, _ = N.validate(sites, obs, depth=30)
    assert (k1, 'G') not in kept and dropped['shared_with_mt_haplotype'] >= 1


def test_link_reads_collects_mt_reads_per_link():
    from mitoweaver import junctions
    from mitoweaver.graph import UFG
    a, b, c = ('u0', '+'), ('u1', '+'), ('u2', '+')
    g = UFG({n: 'A' * 200 for n in ('u0', 'u1', 'u2')}, {(a, b): dict(ov=0), (a, c): dict(ov=0)})
    paths = {'r1#0': [a, b], 'r1#1': [a, b], 'r2': [a, c], 'n1': [a, c]}
    links = junctions.link_reads(g, paths, {'r1#0', 'r1#1', 'r2'})
    assert links[frozenset([('u0', 'T'), ('u1', 'H')])] == {'r1'}
    assert links[frozenset([('u0', 'T'), ('u2', 'H')])] == {'r2'}          # n1 is not an mt read


def test_numt_walks_name_the_pairings_they_copy(tmp_path):
    from mitoweaver import junctions
    from mitoweaver.graph import UFG
    tsv = tmp_path / 'numts.tsv'
    tsv.write_text('numt\tcontig\tstart\tend\tbp\tmt_bp\tidentity\tlongest_exact_bp\tmt_nodes\treads_left_edge\treads_right_edge\tflags\n'
                   'U1\tc\t0\t1\t1\t1\t1\t1\tm3+,m5+,m13+\t20\t30\t.\n'
                   'U2\tc\t0\t1\t1\t1\t1\t1\tm11-,m4+\t20\t28\t.\n')
    regions = [dict(id='R1', members=['m5'], bp=1500)]
    fork = ('m4', 'H')
    longs = [dict(id='L1', fork=fork, shares=[(('m14', 'H'), 25), (('m12', 'T'), 302)])]
    # m14 is too short for the NUMT walk: m11- -> m14+ ... the graph path is m11- > m14- > m4+ here
    g = UFG({'m11': 'A' * 2000, 'm14': 'C' * 66, 'm4': 'G' * 2000},
            {(('m11', '-'), ('m14', '-')): dict(ov=0), (('m14', '-'), ('m4', '+')): dict(ov=0)})
    cells = junctions.numt_copies(str(tsv), regions, [], longs, [15000] * 10, g, nuclear_depth=24.0)
    c, e = cells[('R1', frozenset(['m3T>m5H', 'm13H>m5T']))]
    assert c == 1 and abs(e - 24 * (15000 - 1500) / 15000) < 1e-9
    assert cells[('L1', frozenset(['m14H', 'm4H']))] == (1, 24.0)


def test_other_nuclear_copies_do_not_count_against_an_allele():
    k1, k2 = ('mt', 100), ('mt', 300)
    sites = {k1: dict(ref='A', alt={'G': {'X'}}), k2: dict(ref='C', alt={'T': {'X'}})}
    # 10 carriers of G at k1 show the mt allele at k2: nuclear reads (a second copy the assembly lacks) keep the site,
    # mt reads (a minor mt haplotype) drop it
    obs = {f'h{i}': {k1: {'G'}, k2: {'C'}} for i in range(10)}
    obs.update({f'n{i}': {k1: {'G'}, k2: {'T'}} for i in range(5)})
    nuclear = {r: 'nuclear_flank' for r in obs}
    kept, _, _ = N.validate(sites, obs, 30, nuclear)
    assert (k1, 'G') in kept
    mt = dict(nuclear, **{f'h{i}': 'mt' for i in range(10)})
    kept, _, _ = N.validate(sites, obs, 30, mt)
    assert (k1, 'G') not in kept


def test_a_numt_strong_read_going_on_in_mt_sequence_stays_mt():
    # A NUMT read cannot go on in mt sequence past the NUMT; an mt haplotype sharing the alleles does
    from mitoweaver.numt_sites import nuclear_numt
    rows = [dict(read='within', shared_bp='9800', nuc_only_bp='150'),
            dict(read='beyond', shared_bp='6000', nuc_only_bp='0'),
            dict(read='not_strong', shared_bp='100', nuc_only_bp='0')]
    lengths = {'within': 10000, 'beyond': 12000, 'not_strong': 10000}
    assert nuclear_numt({'within', 'beyond'}, rows, lengths) == ['within']
