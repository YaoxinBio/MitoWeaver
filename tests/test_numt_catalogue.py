"""mitoweaver.numt_catalogue: NUMTs of the whole assembly with read support at both boundaries (0.9.20; codex review fixes:
CIGAR-checked boundary support, read-ID dedup, per-segment divergence, young NUMTs on short contigs, gzip input)."""
import gzip
import random
import shutil

import pytest

from mitoweaver import numt_catalogue as N


def _org(contig, qs, qe, target, de, cigar=None, clen=500000):
    cigar = cigar or f'{qe - qs}M'
    return f'{contig}\t{clen}\t{qs}\t{qe}\t+\t{target}\t900000\t0\t{qe - qs}\t{qe - qs}\t{qe - qs}\t60\tde:f:{de}\tcg:Z:{cigar}'


def test_alignments_are_cut_at_long_indels():
    assert N.pieces(0, 150, '+', '100M60D50M') == [(0, 100), (100, 150)]
    assert N.pieces(1000, 1200, '+', '100M60I40M') == [(1000, 1100), (1160, 1200)]
    assert N.pieces(1000, 1200, '-', '100M60I40M') == [(1100, 1200), (1000, 1040)]
    assert N.pieces(0, 150, '+', '100M10D50M') == [(0, 150)]


def test_best_segments_keep_their_own_divergence():
    """codex review: a 1 kb exact piece next to a 2 kb piece at 4 % is not one 3 kb exact block"""
    assert N.best_segments([(0, 1000, 0.0), (1000, 3000, 0.04)]) == [(0, 1000, 0.0), (1000, 3000, 0.04)]
    assert N.best_segments([(0, 2000, 0.04), (1000, 1500, 0.01)]) == [(0, 1000, 0.04), (1000, 1500, 0.01),
                                                                      (1500, 2000, 0.04)]


def test_plastid_subtraction_is_per_segment():
    paf = [_org('c1', 10000, 11000, 'mt|m3', 0.0), _org('c1', 11000, 13000, 'mt|m4', 0.04),
           _org('c1', 11500, 12500, 'pt|p1', 0.02)]          # better than the 4 % mt piece only
    blk = sorted((a, b, k, round(d, 3)) for a, b, k, d in N.blocks(paf)['c1'])
    assert blk == [(10000, 11000, 'mt', 0.0), (11000, 11500, 'mt', 0.04), (11500, 12500, 'pt', 0.02),
                   (12500, 13000, 'mt', 0.04)]
    row = N.call(N.blocks(paf), dict(c1=500000))[0]
    assert row['mt_bp'] == 2000 and row['mt_blocks'] == 2 and row['identity_to_mt'] == round(1 - (1000 * 0 + 1000 * 0.04) / 2000, 4)


def test_plastid_explained_bases_leave_the_mt_blocks():
    paf = [_org('c1', 10000, 14000, 'mt|m3', 0.01), _org('c1', 12000, 13000, 'pt|ptg1', 0.005),
           _org('c1', 20000, 20200, 'mt|m4', 0.01)]
    blk = N.blocks(paf)['c1']
    assert sorted((a, b, k) for a, b, k, _ in blk) == [(10000, 12000, 'mt'), (12000, 13000, 'pt'), (13000, 14000, 'mt')]


def test_numts_merge_within_5kb_and_contigs_are_classed():
    paf = [_org('chr1', 100000, 103000, 'mt|m1', 0.02), _org('chr1', 106000, 107000, 'mt|m2', 0.02),
           _org('chr1', 300000, 300600, 'mt|m5', 0.01),
           _org('mtc', 0, 200000, 'mt|m1', 0.0), _org('short', 0, 50000, 'mt|m1', 0.003, clen=120000),
           _org('young', 40000, 41000, 'mt|m2', 0.0, clen=90000)]
    rows = N.call(N.blocks(paf), dict(chr1=500000, mtc=210000, short=120000, young=90000))
    got = {(r['contig'], r['start'], r['end']): r for r in rows}
    assert got[('chr1', 100000, 107000)]['mt_bp'] == 4000 and got[('chr1', 100000, 107000)]['contig_class'] == 'nuclear'
    assert got[('mtc', 0, 200000)]['contig_class'] == 'organelle_contig'
    assert got[('short', 0, 50000)]['contig_class'] == 'short_nuclear_contig'
    # codex review: a 90 kb contig, 1 kb exact NUMT, 89 kb nuclear: not an organelle molecule
    assert got[('young', 40000, 41000)]['contig_class'] == 'short_nuclear_contig'
    # all organelle sequence, slightly diverged (library A example contig: 48.9 kb, 99.98 %): an organelle molecule
    only = N.call(N.blocks([_org('m344', 0, 48874, 'mt|m3', 0.0002, clen=48874)]), dict(m344=48874))
    assert only[0]['contig_class'] == 'organelle_contig'
    assert rows[0]['numt'] == 'C1' and rows[0]['contig'] == 'mtc'


def _read(name, contig, ts, te, de=0.002, mapq=60, primary=True, cigar=None):
    cg = cigar or f'{te - ts}M'
    return (f'{name}\t20000\t0\t{te - ts}\t+\t{contig}\t500000\t{ts}\t{te}\t{te - ts}\t{te - ts}\t{mapq}\t'
            f'tp:A:{"P" if primary else "S"}\tde:f:{de}\tcg:Z:{cg}')


def _rows():
    return [dict(contig='chr1', start=100000, end=107000, contig_length=500000, contig_class='nuclear'),
            dict(contig='chr1', start=300000, end=300600, contig_length=500000, contig_class='nuclear'),
            dict(contig='chr2', start=500, end=4000, contig_length=500000, contig_class='nuclear')]


def test_boundary_support_classes_and_thresholds():
    rows = _rows()
    paf = [_read('a', 'chr1', 95000, 102000), _read('b', 'chr1', 98000, 101500),
           _read('c', 'chr1', 106000, 109000), _read('d', 'chr1', 105500, 112000),
           _read('e', 'chr1', 98000, 101500, de=0.03),                         # > 1 % (HiFi), <= 5 % (CLR)
           _read('f', 'chr1', 98000, 101500, mapq=19), _read('f2', 'chr1', 98000, 101500, mapq=20, de=0.0101),
           _read('s', 'chr1', 98000, 101500, primary=False),                    # a secondary never counts
           _read('g', 'chr1', 298000, 302000), _read('h', 'chr1', 298500, 301700),
           _read('i', 'chr2', 3000, 9000), _read('j', 'chr2', 2500, 9000)]
    N.support(rows, paf, N.MAXDE['hifi'])
    assert (rows[0]['reads_left_boundary'], rows[0]['reads_right_boundary'], rows[0]['support_class']) == (2, 2, 'both')
    assert rows[1]['reads_whole'] == 2 and rows[1]['support_class'] == 'both'
    assert rows[2]['support_class'] == 'contig_end_one_side'
    N.support(rows, paf, N.MAXDE['clr'])
    assert rows[0]['reads_left_boundary'] == 4                                  # + e and f2 (mapq 20 is enough)


def test_an_empty_site_read_supports_nothing():
    """codex review: 5000M1000D5000M skips a 1 kb NUMT; de stays tiny (gap-compressed) but it is no support"""
    rows = [dict(contig='chr1', start=100000, end=101000, contig_length=500000, contig_class='nuclear')]
    paf = [_read(f'e{k}', 'chr1', 95000, 106000, de=0.0001, cigar='5000M1000D5000M') for k in range(3)]
    N.support(rows, paf, N.MAXDE['hifi'])
    assert (rows[0]['reads_left_boundary'], rows[0]['reads_right_boundary'], rows[0]['reads_whole']) == (0, 0, 0)
    assert rows[0]['support_class'] == 'none'
    # a large indel near the boundary also disqualifies it
    paf = [_read('x', 'chr1', 98000, 102500, cigar='1800M200D2500M')]
    N.support(rows, paf, N.MAXDE['hifi'])
    assert rows[0]['reads_left_boundary'] == 0


def test_one_read_counts_once():
    rows = [dict(contig='chr1', start=100000, end=107000, contig_length=500000, contig_class='nuclear')]
    paf = [_read('a', 'chr1', 95000, 102000)] * 3 + [_read('c', 'chr1', 106000, 109000)] * 2
    N.support(rows, paf, N.MAXDE['hifi'])
    assert (rows[0]['reads_left_boundary'], rows[0]['reads_right_boundary'], rows[0]['support_class']) == (1, 1, 'none')


def test_an_organelle_like_contig_with_reads_across_both_boundaries_is_undetermined():
    rows = [dict(contig='c9', start=2000, end=60000, contig_length=64000, contig_class='organelle_contig')]
    paf = [_read(f'l{k}', 'c9', 0, 4000) for k in range(2)] + [_read(f'r{k}', 'c9', 58000, 63500) for k in range(2)]
    N.support(rows, paf, N.MAXDE['hifi'])
    assert rows[0]['contig_class'] == 'undetermined_contig'


def test_flanks_mask_organelle_bases_and_grow_past_them():
    seq = 'A' * 30000 + 'C' * 5000 + 'G' * 2000 + 'T' * 30000
    left, right = N.flanks(dict(start=35000, end=37000), seq, [(30000, 35000), (35000, 37000)])
    assert 20000 <= len(left) - left.count('N') <= 20001 and left.endswith('N' * 5000)
    assert right == 'T' * 20000


def test_gzip_assembly_is_read(tmp_path):
    p = tmp_path / 'asm.fna.gz'
    with gzip.open(p, 'wt') as f:
        f.write('>c1 desc\nACGT\nAC\n>c2\nGG\n')
    assert dict(N._fasta(str(p))) == dict(c1='ACGTAC', c2='GG')
    assert N._lengths(str(p)) == dict(c1=6, c2=2)
    assert dict(N._fasta(str(p), need={'c2'})) == dict(c2='GG')


@pytest.mark.skipif(not shutil.which('minimap2'), reason='minimap2 not on PATH')
def test_real_minimap2_empty_site_reads_do_not_support_a_numt(tmp_path):
    import subprocess
    random.seed(3)
    rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
    left, numt, right = rnd(8000), rnd(1000), rnd(8000)
    asm = tmp_path / 'asm.fa'
    asm.write_text(f'>chr1\n{left + numt + right}\n')
    reads = tmp_path / 'reads.fa'
    reads.write_text(''.join(f'>empty{k}\n{left[-5000:] + right[:5000]}\n' for k in range(3)))
    paf = subprocess.run(['minimap2', '-c', '-x', 'map-hifi', '--secondary=no', str(asm), str(reads)],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    rows = [dict(contig='chr1', start=8000, end=9000, contig_length=17000, contig_class='nuclear')]
    N.support(rows, paf, N.MAXDE['hifi'])
    assert rows[0]['support_class'] == 'none' and rows[0]['reads_whole'] == 0
    reads.write_text(''.join(f'>full{k}\n{left[-5000:] + numt + right[:5000]}\n' for k in range(3)))
    paf = subprocess.run(['minimap2', '-c', '-x', 'map-hifi', '--secondary=no', str(asm), str(reads)],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    N.support(rows, paf, N.MAXDE['hifi'])
    assert rows[0]['support_class'] == 'both' and rows[0]['reads_whole'] == 3


def test_cohort_files_are_cache_outputs():
    assert set(N.OUTPUTS) == {'numt_catalogue.tsv', 'cohort/numt_flanks.fa', 'cohort/numt_seq.fa'}
