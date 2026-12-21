"""MitoWeaver: the mitochondrial genome structure of a plant sample from its HiFi reads.

  mw assemble -i reads.fq.gz -o ASM [-t 32]        the sample's own nuclear assembly (hifiasm), for -g
  mw -i reads.fq.gz -g genome.fa -o OUT [-t 32]    one sample (mw -h for every option)
  mw samples OUT1 OUT2 ... > samples.tsv           one line per sample, comparable numbers first
  mw compare [--states] OUT_A OUT_B table.tsv      two samples, node ends matched by sequence
  mw circuit OUT C12 [C40 ...] > circuits.fa       the sequence of any circuit
  mw chimeric -r REFS OUT1 [OUT2 ...] > chim.tsv   ORFs absent from a reference set of normal cytoplasms,
                                                     chimeric ones flagged, grouped into families
  mw --version
"""
import sys

from . import VERSION


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        print(__doc__.strip(), file=sys.stderr)
        return 1
    if argv[0] == 'assemble':
        from . import assemble
        return assemble.main(argv[1:])
    if argv[0] == 'samples':
        from . import samples
        return samples.main(argv[1:])
    if argv[0] == 'compare':
        from . import compare
        return compare.main(argv[1:])
    if argv[0] == 'circuit':
        from . import catalogue
        return catalogue.main(argv[1:])
    if argv[0] == 'chimeric':
        from . import chimeric
        return chimeric.main(argv[1:])
    from . import run
    return run.main(argv)


if __name__ == '__main__':
    sys.exit(main())
