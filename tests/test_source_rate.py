"""source._rate counts the edits an alignment places on the counted bases (0.9.17), not its NM spread by length."""
import numpy as np

from mitoweaver import source


def test_edit_positions_follow_the_cs_string_on_both_strands():
    cs = ':5*ag:3+tt:2-ccc:4'                     # 5 =, 1 X, 3 =, 2 I, 2 =, 3 D, 4 =: 17 read bases
    e = source._edits(cs, 100, 117, '+')
    assert e.tolist() == [105, 109, 110, 112, 112, 112]       # NM = 1 + 2 + 3: the deletion sits on the base before it
    r = source._edits(cs, 100, 117, '-')
    assert r.tolist() == sorted(116 - (x - 100) for x in e.tolist())
    assert source._edits('-aa:10', 0, 10, '+').tolist() == [0, 0]  # a deletion before the first base: on that base


def _aln(qs, qe, edits):
    edits = np.array(sorted(edits), np.int64)
    return (qs, qe, len(edits), 1 - len(edits) / (qe - qs), [(qs, qe)], edits)


def test_edits_outside_the_counted_bases_do_not_count():
    a = _aln(0, 1000, range(900, 920))            # 20 edits, all past the shared bases
    assert source._rate([a], set(range(500))) == 0.0
    b = _aln(0, 1000, range(100, 120))            # the same 20 edits on the shared bases: 40 per kb, not 20
    assert source._rate([b], set(range(500))) == 40.0


def test_the_most_identical_alignment_takes_each_base_first():
    best = _aln(0, 400, [10])                     # 1 edit in 400 bp
    other = _aln(0, 1000, list(range(0, 400, 4)) + [700])   # 101 edits; its first 400 bp are taken by `best`
    assert source._rate([other, best], set(range(1000))) == (1 + 1) / 1000 * 1000


def test_equal_mt_and_nuclear_matches_are_not_nuclear_evidence():
    """case D: shared bases are mt-good windows; the mt alignment's dense stretch lies outside them."""
    shared = set(range(0, 10000))
    mt = _aln(0, 12000, list(range(0, 10000, 333)) + list(range(10000, 10100, 2)))   # 31 on shared, 50 beyond
    nu = _aln(0, 10000, range(0, 10000, 345))                                          # 29 on shared
    mr, nr = source._rate([mt], shared), source._rate([nu], shared)
    assert abs(mr - nr) < source.DELTA                  # a proportional NM gave mt 6.75 per kb: 'nuclear_haplotype'
