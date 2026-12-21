"""Compare two samples' junctions by port identity (sequence), never by node numbers.

A node end is represented by its terminal <= W bp read inward; an end of sample B corresponds to the end
of sample A whose terminal sequence it matches (>= 98 % identity, both alignments starting within SLACK bp
of the end). Branching node ends (mt reads per link, mt_graph.gfa) and repeat ports (pairings.tsv) are then
compared exit by exit.
mw compare RUN_A RUN_B OUT_TSV             branching node ends
mw compare --states RUN_A RUN_B OUT_TSV    repeat states
"""
import argparse
import collections
import csv
import os
import subprocess
import tempfile
from .graph import UFG, read_gfa, rc

W, SLACK, MIN_ID = 1000, 150, 98.0


def _end_fasta(run, path):
    seq, _, _ = read_gfa(os.path.join(run, 'mt_graph.gfa'))
    with open(path, 'w') as f:
        for n, s in seq.items():
            w = min(W, len(s))
            f.write(f'>{n}|H\n{s[:w]}\n>{n}|T\n{rc(s[-w:])}\n')


def end_map(run_a, run_b, work):
    with tempfile.TemporaryDirectory(dir=work) as temp:
        fa, fb = os.path.join(temp, 'ends_a.fa'), os.path.join(temp, 'ends_b.fa')
        _end_fasta(run_a, fa)
        _end_fasta(run_b, fb)
        out = subprocess.run(['blastn', '-query', fb, '-subject', fa, '-outfmt',
                              '6 qseqid sseqid pident length qlen slen qstart sstart send',
                              '-evalue', '1e-20', '-dust', 'no'],
                             check=True, stdout=subprocess.PIPE, text=True).stdout
    best = {}
    for line in out.splitlines():
        q, s, pid, ln, ql, sl, qs, ss, se = line.split()
        if float(pid) < MIN_ID or int(se) < int(ss) or int(qs) > SLACK or int(ss) > SLACK:
            continue
        if int(ln) < 0.8 * min(int(ql), int(sl)):
            continue
        if q not in best or int(ln) > best[q][0]:
            best[q] = (int(ln), s)
    return {q: s for q, (_, s) in best.items()}


def _branches(run):
    """{'mN|E': {'mM|E': mt reads}} for every node end with >= 2 linked ends (link read counts of mt_graph.gfa)"""
    from .junctions import link_neighbours
    seq, links, _ = read_gfa(os.path.join(run, 'mt_graph.gfa'), link_tag='EC')
    d = {}
    for (n, e), v in link_neighbours(UFG(seq, links)).items():
        if len(v) >= 2:
            d[f'{n}|{e}'] = {f'{m}|{em}': c for (m, em), c in v.items()}
    return d


def compare(run_a, run_b, out_tsv):
    work = os.path.dirname(os.path.abspath(out_tsv))
    b2a = end_map(run_a, run_b, work)
    A, B = _branches(run_a), _branches(run_b)
    rows = []
    for k, exits_b in B.items():
        ka = b2a.get(k)
        if ka is None:
            continue
        mapped = collections.Counter()
        for x, c in exits_b.items():
            mapped[b2a.get(x, 'unmatched:' + x)] += c
        ea = A.get(ka, {})
        ta, tb = sum(ea.values()) or 1, sum(mapped.values()) or 1
        for x in sorted(set(ea) | set(mapped), key=lambda x: -ea.get(x, 0)):
            rows.append((ka, k, x, ea.get(x, 0), mapped.get(x, 0), ea.get(x, 0) / ta, mapped.get(x, 0) / tb))
    with open(out_tsv, 'w') as f:
        f.write('end_a\tend_b\texit_a\tmt_reads_a\tmt_reads_b\tshare_a\tshare_b\n')
        for r in rows:
            f.write('\t'.join(map(str, r[:5])) + f'\t{r[5]:.3f}\t{r[6]:.3f}\n')
    ends_a = {k for k in A if sorted(A[k].values(), reverse=True)[1:2] and sorted(A[k].values(), reverse=True)[1] >= 30}
    matched = {r[0] for r in rows}
    diffs = collections.defaultdict(float)
    for r in rows:
        if r[0] in ends_a:
            diffs[r[0]] = max(diffs[r[0]], abs(r[5] - r[6]))
    return dict(major_ends_a=len(ends_a), matched=len(ends_a & matched),
                max_share_diff=round(max(diffs.values()) if diffs else 0, 3),
                ends_diff_over_5pct=sorted(k for k, v in diffs.items() if v > 0.05))


def compare_states(run_a, run_b, out_tsv):
    """repeat units of B matched to A by their ports' outside ends (sequence), whole-unit states side by side:
    reads, major share, Cramer's V, odds ratio, and the largest per-pairing share difference."""
    from . import states
    work = os.path.dirname(os.path.abspath(out_tsv))
    b2a = end_map(run_a, run_b, work)
    def outside(port):                                   # 'mYE>mXE' (region) or 'mXE' (zero-length) -> 'mY|E'
        end = port.split('>')[0]
        return end[:-1] + '|' + end[-1]
    table = lambda run, name: list(csv.DictReader(open(os.path.join(run, name)), delimiter='\t'))
    A, B = states.load_pairs(os.path.join(run_a, 'pairings.tsv')), states.load_pairs(os.path.join(run_b, 'pairings.tsv'))
    SA = {r['unit']: r for r in table(run_a, 'states.tsv') if r['component'] == '0'}
    SB = {r['unit']: r for r in table(run_b, 'states.tsv') if r['component'] == '0'}
    BPA = {r['unit']: r['bp'] for r in table(run_a, 'junctions.tsv')}
    BPB = {r['unit']: r['bp'] for r in table(run_b, 'junctions.tsv')}
    rows, used = [], set()
    for rb, pb in B.items():
        tb = collections.Counter()
        for (x, y), n in pb.items():
            tb[tuple(sorted(b2a.get(outside(p), '?' + outside(p)) for p in (x, y)))] += n
        best, shared = None, 0
        for ra, pa in A.items():
            ta = {tuple(sorted(outside(p) for p in k)) for k in pa}
            k = len({p for key in ta for p in key} & {p for key in tb for p in key})
            if k > shared:
                best, shared = ra, k
        if best is None:
            rows.append((rb, '.', 0, None, None)); continue
        used.add(best)
        ta = collections.Counter()
        for (x, y), n in A[best].items():
            ta[tuple(sorted(outside(p) for p in (x, y)))] += n
        na, nb = sum(ta.values()) or 1, sum(tb.values()) or 1
        diff = max(abs(ta.get(k, 0) / na - tb.get(k, 0) / nb) for k in set(ta) | set(tb))
        ports_b = {p for key in tb for p in key}
        rows.append((rb, best, shared, diff, sum(1 for p in ports_b if p.startswith('?'))))
    fmt = lambda x: '.' if x is None else (f'{x:.3f}' if isinstance(x, float) else str(x))
    cols = ('reads', 'major_share', 'cramers_v', 'odds_ratio')
    with open(out_tsv, 'w') as f:
        f.write('unit_b\tunit_a\tshared_ports\tunmatched_ports_b\tbp_a\tbp_b\t' +
                '\t'.join(f'{c}_{s}' for c in cols for s in 'ab') + '\tmax_pairing_share_diff\n')
        for rb, ra, k, diff, unm in rows:
            a, b = SA.get(ra, {}), SB.get(rb, {})
            f.write(f"{rb}\t{ra}\t{k}\t{fmt(unm)}\t{BPA.get(ra, '.')}\t{BPB.get(rb, '.')}\t" +
                    '\t'.join(f"{a.get(c, '.')}\t{b.get(c, '.')}" for c in cols) + f'\t{fmt(diff)}\n')
        for ra in sorted(set(A) - used):
            a = SA.get(ra, {})
            f.write(f".\t{ra}\t0\t.\t{BPA.get(ra, '.')}\t.\t" + '\t'.join(f"{a.get(c, '.')}\t." for c in cols) + '\t.\n')
    return dict(units_b=len(B), matched=sum(1 for r in rows if r[1] != '.'), units_a_unmatched=sorted(set(A) - used))


def main(argv=None):
    parser = argparse.ArgumentParser(prog='mw compare', description=__doc__.splitlines()[0])
    parser.add_argument('--states', action='store_true', help='compare repeat states')
    for arg in ('RUN_A', 'RUN_B', 'OUT_TSV'):
        parser.add_argument(arg)
    args = parser.parse_args(argv)
    try:
        operation = compare_states if args.states else compare
        print(operation(args.RUN_A, args.RUN_B, args.OUT_TSV))
    except subprocess.CalledProcessError as exc:
        parser.exit(1, f'mw compare: {exc.cmd[0]} failed with exit code {exc.returncode}\n')
    except OSError as exc:
        parser.exit(1, f'mw compare: {exc}\n')


if __name__ == '__main__':
    main()
