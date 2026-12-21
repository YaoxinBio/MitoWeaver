"""Organelle molecules an assembler kept as their own contigs are not nuclear, even when a NUMT matches them (0.9.19)."""
import gzip
import os
import random
import shutil
import subprocess

import pytest

from mitoweaver import source

pytestmark = pytest.mark.skipif(shutil.which('minimap2') is None, reason='minimap2 not installed')


def _seq(n, rng):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def test_an_organelle_contig_is_set_aside_although_a_numt_matches_it_too(tmp_path):
    # msh1 case J: a 121 kb circular mt contig (a rearranged molecule) counted as nuclear: aligning the mt contigs
    # to the assembly, their long colinear chain on the chromosome NUMT hid the rearranged contig's shorter chains;
    # the organelle contig here holds 90 kb of other sequence (< NUC_MIN_OTHER)
    rng = random.Random(7)
    mt = _seq(30000, rng)
    chrom = _seq(150000, rng) + mt + _seq(150000, rng)                 # a colinear NUMT
    a, b, c = mt[:10000], mt[10000:20000], mt[20000:]
    org_contig = c + a + b + _seq(90000, rng)                           # a rearranged mt molecule: shorter chains
    (tmp_path / 'mt.fa').write_text(f'>mt\n{mt}\n')
    (tmp_path / 'asm.fa').write_text(f'>chr\n{chrom}\n>orgctg\n{org_contig}\n')
    kept, table, missed = source.eligible_nuclear(str(tmp_path / 'asm.fa'), [str(tmp_path / 'mt.fa')],
                                                  str(tmp_path / 'elig.fa'), 'minimap2', 2)
    rows = {n: (frac, ok) for n, _, frac, ok, *_ in table}
    assert not missed
    assert rows['chr'][1] and not rows['orgctg'][1]
    assert rows['orgctg'][0] > 0.2 and kept == 1


# ---- 0.9.23: a mitochondrial contig that an incomplete organelle assembly missed is not nuclear
PROFILES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'third_party', 'oatkdb',
                        'angiosperm_mito.fam.gz')
needs_hmmer = pytest.mark.skipif(not all(shutil.which(t) for t in ('nhmmscan', 'hmmpress', 'hmmfetch', 'hmmemit'))
                                 or not os.path.exists(PROFILES), reason='HMMER or the mito profiles are not available')


@pytest.fixture(scope='module')
def core(tmp_path_factory):
    """The pressed profile database and the consensus of six core genes, each emitted from its own profile."""
    d = tmp_path_factory.mktemp('profiles')
    db = d / 'angiosperm_mito.fam'
    with gzip.open(PROFILES, 'rb') as i, open(db, 'wb') as o:
        shutil.copyfileobj(i, o)
    subprocess.run(['hmmpress', str(db)], check=True, capture_output=True)
    genes = {}
    for g in ('cox1', 'cox2', 'cox3', 'cob', 'atp1', 'nad5'):
        one = subprocess.run(['hmmfetch', str(db), g], check=True, capture_output=True, text=True).stdout
        (d / f'{g}.hmm').write_text(one)
        fa = subprocess.run(['hmmemit', '-c', str(d / f'{g}.hmm')], check=True, capture_output=True, text=True).stdout
        genes[g] = ''.join(fa.splitlines()[1:]).upper()
    return str(db), genes


def _with_genes(genes, total, rng):
    """A random sequence of `total` bp with the given gene sequences spread along it."""
    gap = (total - sum(map(len, genes))) // (len(genes) + 1)
    return ''.join(_seq(gap, rng) + g for g in genes) + _seq(total - sum(map(len, genes)) - gap * len(genes), rng)


def _run(tmp_path, mt, contigs, db):
    (tmp_path / 'mt.fa').write_text(f'>mt\n{mt}\n')
    (tmp_path / 'asm.fa').write_text(''.join(f'>{n}\n{s}\n' for n, s in contigs.items()))
    kept, table, missed = source.eligible_nuclear(str(tmp_path / 'asm.fa'), [str(tmp_path / 'mt.fa')],
                                                  str(tmp_path / 'elig.fa'), 'minimap2', 2, db, 'nhmmscan')
    return kept, {r[0]: r for r in table}, missed


@needs_hmmer
def test_a_mitochondrial_contig_missed_by_an_incomplete_organelle_assembly_goes_to_the_mt_side(tmp_path, core):
    # the organelle assembly returned 60 kb and lacks six core genes; the nuclear assembly holds a contig with those
    # 60 kb and 110 kb more of the mitochondrial genome, the six genes among it: > 100 kb 'not organelle', so it used
    # to pass as nuclear
    db, genes = core
    rng = random.Random(11)
    mt = _seq(60000, rng)
    rest = _with_genes(list(genes.values()), 110000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(chr=_seq(300000, rng), mtctg=mt + rest), db)
    assert rows['chr'][3] and rows['chr'][4] == 'nuclear'
    assert not rows['mtctg'][3] and rows['mtctg'][4] == 'mitochondrial_missed_by_organelle_assembly'
    assert set(rows['mtctg'][5].split(',')) == set(genes)        # loci, each named by its best profile
    # to the mt side goes what the organelle contigs lack (with a margin), not a second copy of what they have
    assert list(missed) == ['mtctg'] and kept == 1
    added = ''.join(missed['mtctg'].values())
    assert rest in added and len(added) < len(rest) + 2 * source.MT_ADD_MARGIN + 1000
    assert set(rows['mtctg'][9].split(',')) == set(genes)        # all six are absent from the organelle contigs
    eligible = dict(source._fasta(str(tmp_path / 'elig.fa')))
    assert set(eligible) == {'chr'}


@needs_hmmer
def test_a_nuclear_contig_with_a_large_numt_stays_nuclear(tmp_path, core):
    # the same shape (60 kb organelle-like, 110 kb other) but the other part is nuclear: no core gene there.
    # The organelle assembly is complete here (it has the genes), so the NUMT's copies are matched, not 'unmatched'
    db, genes = core
    rng = random.Random(12)
    mt = _with_genes(list(genes.values()), 60000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(chr=_seq(300000, rng), numtctg=mt + _seq(110000, rng)), db)
    assert rows['numtctg'][3] and rows['numtctg'][4] == 'nuclear' and rows['numtctg'][5] == '.'
    assert not missed and kept == 2


@needs_hmmer
def test_without_profiles_the_rule_is_the_previous_one(tmp_path, core):
    # no core_db: nothing is scanned, the contig passes as before (and run.py warns)
    _, genes = core
    rng = random.Random(11)
    mt = _seq(60000, rng)
    rest = _with_genes(list(genes.values()), 110000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(chr=_seq(300000, rng), mtctg=mt + rest), None)
    assert rows['mtctg'][3] and not missed and kept == 2


@needs_hmmer
def test_a_few_core_genes_in_the_unmatched_part_do_not_make_a_contig_mitochondrial(tmp_path, core):
    # nuclear contigs carry old NUMTs with a core gene or two that no organelle contig matches; and a 590 kb nuclear
    # contig of a sample with an incomplete organelle assembly carried eight, thinly (1.4 per 100 kb): both stay nuclear
    db, genes = core
    rng = random.Random(13)
    mt = _seq(60000, rng)
    two = _with_genes([genes['cox1'], genes['cob']], 200000, rng)                  # < MT_TYPE_MIN_GENES
    thin = _with_genes(list(genes.values()), 500000, rng)                           # 6 loci, 1.2 per 100 kb
    kept, rows, missed = _run(tmp_path, mt, dict(two=two, thin=thin), db)
    assert rows['two'][3] and rows['two'][4] == 'nuclear' and set(rows['two'][5].split(',')) == {'cox1', 'cob'}
    assert rows['thin'][3] and rows['thin'][4] == 'nuclear' and set(rows['thin'][5].split(',')) == set(genes)
    assert not missed and kept == 2


@needs_hmmer
def test_one_locus_that_hits_several_profiles_counts_once(tmp_path, core):
    # nad5 also hits the nad4 and nad2 profiles, atp1 also atp9: two loci are two genes, not five
    db, genes = core
    rng = random.Random(15)
    mt = _seq(60000, rng)
    rest = _with_genes([genes['nad5'], genes['atp1']], 110000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(c=mt + rest), db)
    assert rows['c'][3] and rows['c'][4] == 'nuclear' and set(rows['c'][5].split(',')) == {'nad5', 'atp1'}
    assert not missed


@needs_hmmer
def test_a_numt_of_the_missing_region_with_its_chromosome_stays_nuclear(tmp_path, core):
    # the organelle assembly is incomplete and the nuclear contig carries a NUMT of the part it lacks, six genes
    # dense in 110 kb, beside 150 kb of chromosome with nothing mitochondrial: nuclear, and reported as such
    db, genes = core
    rng = random.Random(16)
    mt = _seq(60000, rng)
    numt = mt + _with_genes(list(genes.values()), 110000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(c=numt + _seq(150000, rng), d=_seq(20000, rng) + numt), db)
    assert rows['c'][3] and rows['c'][4] == 'nuclear_with_mitochondrial_core_genes' and rows['c'][8] >= 150000 - 5000
    # 20 kb of other sequence at an end is within what a mitochondrial contig shows: moved
    assert not rows['d'][3] and rows['d'][4] == 'mitochondrial_missed_by_organelle_assembly'
    assert list(missed) == ['d'] and kept == 1


def _diverged(s, rate, rng):
    return ''.join(rng.choice([b for b in 'ACGT' if b != c]) if rng.random() < rate else c for c in s)


@needs_hmmer
def test_a_diverged_copy_beside_a_complete_organelle_assembly_stays_nuclear(tmp_path, core):
    # the organelle contigs carry the six genes; the contig carries them again, 8 % diverged (no asm5 match, still
    # profile hits), dense, with short ends: not a contig the organelle assembly missed, an old copy. It stays nuclear
    db, genes = core
    rng = random.Random(17)
    mt = _with_genes(list(genes.values()), 60000, rng)
    old = _with_genes([_diverged(g, 0.08, rng) for g in genes.values()], 110000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(c=mt[:30000] + old), db)
    assert rows['c'][3] and rows['c'][4] == 'nuclear_with_diverged_mitochondrial_copy', rows['c']
    assert len(rows['c'][5].split(',')) >= source.MT_TYPE_MIN_GENES and rows['c'][9] == '.'
    assert not missed and kept == 1


@needs_hmmer
def test_a_chromosome_sized_contig_is_not_examined(tmp_path, core):
    # >= MT_TYPE_MAX_BP: not scanned at all, whatever it carries
    db, genes = core
    rng = random.Random(14)
    mt = _seq(60000, rng)
    chrom = _with_genes(list(genes.values()), 1_000_000, rng)
    kept, rows, missed = _run(tmp_path, mt, dict(chr=chrom), db)
    assert rows['chr'][3] and rows['chr'][4] == 'nuclear' and rows['chr'][5] == '.' and not missed
