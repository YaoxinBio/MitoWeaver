"""Fail fast when recruitment pulled in far more sequence than a mitochondrion can explain.

Recruitment maps all reads to the sample's Oatk contigs. When a library carries little mt DNA, Oatk may only
assemble at a low k-mer coverage floor; in a large, repeat-rich nuclear genome (barley, ~80 % repeats) high-copy
nuclear repeats then sit above that floor, enter the bait, and recruitment returns a large share of the nuclear
genome. The graph stages that follow scale super-linearly with the candidate set (three barley samples ran > 26 h
in the background evidence graph and never finished).

Rule (candidate_inflation), evaluated after recruitment and the nuclear depth estimate, before any graph:
  primary   M = candidate bases / nuclear depth (Mb of candidate sequence per 1 x nuclear coverage) > MAX_MB_PER_X.
            M removes the nuclear genome size from the candidate share (share ~ M / genome size), so one threshold
            serves species whose nuclear genomes differ 30-fold.
  fallback  when the nuclear depth is unknown: candidate bases / input bases > MAX_FRACTION.
  optional  absolute cap on candidate bases (off by default).
Basis (2026-10-07; 741 finished samples of MitoWeaver 0.9.19/0.9.20: rice 349 HiFi + 30 CLR, Arabidopsis 148, tomato
58, barley 52, potato 80, sorghum 2, maize 2; per-sample mitoweaver.json recruit result and results.reads.nuclear_depth):
  M by species: median 3.9-23.4 Mb, 95th percentile 7.8-59.8 Mb; largest finished sample 126.5 Mb (a tetraploid
  potato, low per-copy depth); the three stalled barley 341, 493, 877 Mb (at the barley median depth 9.5).
  MAX_MB_PER_X = 200 is 1.6 x the largest finished sample and 0.59 x the smallest stalled one.
  Input share by species: median 0.27 % (barley) to 2.34 % (Arabidopsis); largest finished 5.47 % (Arabidopsis,
  135 Mb genome); stalled barley 8.1-20.8 %. The share is only a fallback because it scales with genome size.
  The rule flags no finished sample except rice case A (M 101.8 Mb is below 200: not flagged by M; by the share
  fallback 17.9 % it would be), which was already excluded from the cohort for nuclear repeats in its mt graph.

mt_signal_weak (a flag, not a stop): Oatk assembled the mt only at its lowest coverage floor. Normal samples were
assembled this way and finished; one stalled barley was assembled at 3 x. The flag is reported beside the rule.

python -m mitoweaver.candidate_qc --candidates CANDIDATES.fa [--raw-bases N] [--nuclear-depth D] [thresholds]
"""
import argparse
import json
import sys

from .tools import open_text

MAX_MB_PER_X = 200.0
MAX_FRACTION = 0.06
MAX_BASES = None


def fasta_bases(path):
    """(records, bases) of a FASTA file, streamed."""
    n = b = 0
    with open_text(path) as f:
        for line in f:
            if line.startswith('>'):
                n += 1
            else:
                b += len(line.strip())
    return n, b


def evaluate(candidate_bases, raw_bases, candidate_reads=None, raw_reads=None, max_fraction=MAX_FRACTION,
             max_bases=MAX_BASES, nuclear_depth=None, max_mb_per_x=MAX_MB_PER_X):
    """-> dict: status 'pass' | 'candidate_inflation' | 'not_evaluated', the measured values, the rule used and the
    thresholds. With a nuclear depth the per-coverage rule decides; otherwise the share of the input bases."""
    out = dict(candidate_bases=candidate_bases, raw_bases=raw_bases, candidate_reads=candidate_reads,
               raw_reads=raw_reads, nuclear_depth=nuclear_depth, max_mb_per_x=max_mb_per_x,
               max_fraction=max_fraction, max_bases=max_bases, reasons=[])
    out['fraction'] = round(candidate_bases / raw_bases, 6) if raw_bases else None
    if raw_reads and candidate_reads is not None:
        out['read_fraction'] = round(candidate_reads / raw_reads, 6)
    if nuclear_depth:
        mb = candidate_bases / nuclear_depth / 1e6
        out.update(mb_per_x=round(mb, 3), rule='mb_per_x')
        if max_mb_per_x is not None and mb > max_mb_per_x:
            out['reasons'].append(f'{mb:.1f} Mb of candidate sequence per 1 x nuclear coverage (> {max_mb_per_x:g})')
    elif raw_bases:
        out.update(mb_per_x=None, rule='fraction')
        if max_fraction is not None and out['fraction'] > max_fraction:
            out['reasons'].append(f"candidate bases are {out['fraction']:.4f} of the input bases (> {max_fraction:g})")
    else:
        out.update(mb_per_x=None, rule=None)
    if max_bases is not None and candidate_bases > max_bases:
        out['reasons'].append(f'candidate bases {candidate_bases} > {max_bases}')
    if out['reasons']:
        out['status'] = 'candidate_inflation'
    else:
        out['status'] = 'pass' if out['rule'] or max_bases is not None else 'not_evaluated'
    return out


def message(res, c_factor=None, continuing=False):
    action = ('Continuing with --allow-candidate-inflation.' if continuing else
              'Stopped before graph building. Use --allow-candidate-inflation to continue.')
    weak = f'; Oatk assembled the mt only at {c_factor} x the nuclear peak (mt_signal_weak)' if c_factor else ''
    return (f"candidate_inflation: {'; '.join(res['reasons'])}{weak}. Recruitment took far more sequence than a "
            f"mitochondrion explains, most likely nuclear repeats that entered the bait when the mt signal is weak; "
            f"graph building may not finish. {action} Thresholds: --max-candidate-mb-per-x, "
            f"--max-candidate-fraction, --max-candidate-gb")


def main(argv=None):
    p = argparse.ArgumentParser(prog='mitoweaver.candidate_qc', description=__doc__.splitlines()[0])
    p.add_argument('--candidates', required=True)
    p.add_argument('--raw-bases', type=int)
    p.add_argument('--raw-reads', type=int)
    p.add_argument('--nuclear-depth', type=float)
    p.add_argument('--max-mb-per-x', type=float, default=MAX_MB_PER_X)
    p.add_argument('--max-fraction', type=float, default=MAX_FRACTION)
    p.add_argument('--max-gb', type=float)
    a = p.parse_args(argv)
    n, b = fasta_bases(a.candidates)
    res = evaluate(b, a.raw_bases, n, a.raw_reads, a.max_fraction, int(a.max_gb * 1e9) if a.max_gb else None,
                   a.nuclear_depth, a.max_mb_per_x)
    print(json.dumps(res, indent=1))
    return 1 if res['status'] == 'candidate_inflation' else 0


if __name__ == '__main__':
    sys.exit(main())
