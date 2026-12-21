"""Automatic QC of the final mt graph's origin and completeness, and the minor-detection power of each junction
(0.9.20). It flags; it never drops or changes data. A flagged run keeps every graph, count and observation, and its
results are marked provisional until the source of the flagged sequence is resolved. That means reclassifying the
reads and rebuilding the graph, not deleting rows of a table.

Nuclear-homology rules use numt_catalogue.tsv (NUMTs outside organelle contigs):
  N80   NUMT loci (pieces >= 300 bp at >= 80 % identity to the sample's own mt, merged within 5 kb);
  F5    the fraction of them at identity_to_mt <= 0.95; F5_bp is the same fraction weighted by mt bases, so many
        short hits cannot dominate.
A graph that took in nuclear repeats (TE copies) gains thousands of old, diverged 'NUMTs' at once. Rice references:
the flagged cases case A (3,605 NUMTs, 82 % >= 5 % divergent, 268 kb graph), case B (2,592, 94 %, 87 kb) and case C
(254, 85 %, 291 kb); unflagged case S (980, 3 %, 395 kb) and library A (69, 350 kb).
  strong_nuclear    N80 >= 1000 and F5 >= 0.80
  moderate_nuclear  (N80 >= 500 and F5 >= 0.50) or (N80 >= 200 and F5 >= 0.80)
  short_graph       graph < 300 kb (severe < 250 kb): a completeness alert. Thresholds are for rice
                    (mt 350-500 kb); for other species pass --graph-min-kb.
  joint             moderate_nuclear and short_graph -> strong.
status: provisional (strong), review (moderate or a short graph), pass, or unknown (no catalogue). The thresholds are
initial values set to catch order-of-magnitude anomalies, not a measured specificity. High divergence alone does not
prove a false NUMT, and a short graph alone does not prove contamination. The second moderate rule (N80 >= 200,
F5 >= 0.80) was added for case C, whose count alone is below 500; it was set with the rice examples in view.

Minor detection power: per junction unit, from its spanning mt reads N (junctions.tsv spanning_reads), the smallest
minor share f with P(Binomial(N, f) >= 3) >= 0.95. This assumes independent molecules and no nuclear background:
5 % needs ~124 spanning reads, 1 % ~628. NUMT background (pairings.tsv expected_numt_reads) raises the need.
"""
import csv
import os

from scipy.stats import binom

STRONG_N, STRONG_F = 1000, 0.80
MODERATE = ((500, 0.50), (200, 0.80))
GRAPH_KB, GRAPH_SEVERE_KB = 300, 250
MIN_READS, POWER = 3, 0.95


def min_detectable(n, k=MIN_READS, power=POWER):
    """smallest share f with P(Binomial(n, f) >= k) >= power (None when n < k)"""
    if not n or n < k:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if binom.sf(k - 1, n, mid) >= power:
            hi = mid
        else:
            lo = mid
    return hi


def rules(n80, f5, graph_bp, graph_min_kb=GRAPH_KB, graph_severe_kb=GRAPH_SEVERE_KB):
    """-> (status, [triggered rule names])"""
    if n80 is None:
        return 'unknown', []
    hit = []
    strong = n80 >= STRONG_N and f5 >= STRONG_F
    moderate = any(n80 >= n and f5 >= f for n, f in MODERATE)
    if strong:
        hit.append('strong_nuclear')
    elif moderate:
        hit.append('moderate_nuclear')
    short = graph_bp is not None and graph_bp < graph_min_kb * 1000
    if short:
        hit.append('severe_short_graph' if graph_bp < graph_severe_kb * 1000 else 'short_graph')
    if moderate and not strong and short:
        hit.append('joint_moderate_and_short')
        strong = True
    return ('provisional' if strong else 'review' if hit else 'pass'), hit


def catalogue_numbers(path):
    if not path or not os.path.exists(path):
        return None
    rows = [r for r in csv.DictReader(open(path), delimiter='\t') if r['contig_class'] != 'organelle_contig']
    div = [r for r in rows if float(r['identity_to_mt']) <= 0.95]
    bp = sum(int(r['mt_bp']) for r in rows)
    return dict(n80=len(rows), f5=round(len(div) / len(rows), 4) if rows else 0.0,
                f5_bp=round(sum(int(r['mt_bp']) for r in div) / bp, 4) if bp else 0.0, numt_mt_bp=bp)


def evaluate(catalogue_tsv, graph_bp, graph_min_kb=GRAPH_KB):
    c = catalogue_numbers(catalogue_tsv)
    status, hit = rules(c['n80'] if c else None, c['f5'] if c else None, graph_bp, graph_min_kb,
                        min(GRAPH_SEVERE_KB, graph_min_kb))
    return dict(status=status, rules=hit, graph_bp=graph_bp, graph_min_kb=graph_min_kb, **(c or {}))


def add_detection_power(junctions_tsv):
    """append (or refresh) junctions.tsv's min_detectable_minor (plain tab splitting: no field is re-quoted);
    -> units without the power to see a 5 % minor"""
    lines = open(junctions_tsv).read().splitlines()
    if len(lines) < 2:
        return 0
    head = lines[0].split('\t')
    keep = [i for i, c in enumerate(head) if c != 'min_detectable_minor']
    span = head.index('spanning_reads') if 'spanning_reads' in head else None
    out, weak = ['\t'.join([head[i] for i in keep] + ['min_detectable_minor'])], 0
    for line in lines[1:]:
        f = line.split('\t')
        try:
            n = int(f[span]) if span is not None else 0
        except (ValueError, IndexError):
            n = 0
        m = min_detectable(n)
        weak += m is None or m > 0.05
        out.append('\t'.join([f[i] for i in keep if i < len(f)] + ['NA' if m is None else f'{m:.4f}']))
    with open(junctions_tsv + '.tmp', 'w') as o:
        o.write('\n'.join(out) + '\n')
    os.replace(junctions_tsv + '.tmp', junctions_tsv)
    return weak
