"""Depth landscape: mt reads aligned to the projection, depth along it in bins.

Single-copy DNA does not have one depth: in rice it drifts smoothly between ~0.6x and ~1.6x of the median,
reproducibly between libraries of one variety and differently between varieties, with the maxima at the
long-branch forks. This module measures it.
Depth = alignments with MAPQ >= MIN_MAPQ (primary and supplementary; a read split across projection joins
it does not follow still counts on both sides). Bins lie inside one node visit; a bin is single-copy when that
node is written once and the bin keeps EDGE bp from the node's ends. `relative` = depth / median depth of the
single-copy bins. Multi-copy bins are reported but their depth is split between copies by the aligner.
"""
import collections
import subprocess
import numpy as np
from .graph import flip

BIN, EDGE, MIN_MAPQ, END_BP = 1000, 250, 20, 2000


def visit_intervals(mt, walks):
    """[(piece, node, orient, start, end)] of every node visit in the projection pieces."""
    ov = {}
    for (x, y), i in mt.links.items():
        ov[(x, y)] = i['ov']; ov[(flip(y), flip(x))] = i['ov']
    out = []
    for p, w in enumerate(walks):
        pos = 0
        for k, m in enumerate(w):
            s = pos if k == 0 else pos - ov[(w[k - 1], m)]
            e = s + mt.length(m[0])
            out.append((p, m[0], m[1], s, e)); pos = e
    return out


def measure(proj_fa, reads_fa, minimap2='minimap2', threads=8, log='/dev/null'):
    """per-piece depth arrays (index = piece order in projection.fa)."""
    names, lens = [], []
    for line in open(proj_fa):
        if line.startswith('>'):
            names.append(line[1:].split()[0]); lens.append(int(line.split('length=')[1].split()[0]))
    diff = {n: np.zeros(L + 1, np.int64) for n, L in zip(names, lens)}
    p = subprocess.Popen(f'{minimap2} -t {threads} -cx map-hifi --secondary=no {proj_fa} {reads_fa}', shell=True,
                         stdout=subprocess.PIPE, stderr=open(log, 'w'), text=True)
    for line in p.stdout:
        f = line.split('\t')
        if int(f[11]) >= MIN_MAPQ:
            diff[f[5]][int(f[7])] += 1; diff[f[5]][int(f[8])] -= 1
    if p.wait():
        raise RuntimeError(f'minimap2 failed ({p.returncode}), see {log}')
    return [np.cumsum(diff[n])[:L] for n, L in zip(names, lens)]


def profile(mt, proj, depth):
    """bins along the projection + the median depth of single-copy bins."""
    rows = []
    for piece, n, o, s, e in visit_intervals(mt, proj['walks']):
        single = proj['copies'][n] == 1
        a0, b0 = (s + EDGE, e - EDGE) if single else (s, e)
        for a in range(a0, b0, BIN):
            b = min(b0, a + BIN)
            if b - a < BIN // 2:
                continue
            off = a - s if o == '+' else e - b                 # offset in the node's own orientation
            rows.append(dict(piece=piece, start=a, end=b, node=n, orient=o, node_offset=off,
                             copies=proj['copies'][n], single=single and b - a == BIN,
                             depth=float(depth[piece][a:b].mean())))
    med = float(np.median([r['depth'] for r in rows if r['single']])) if rows else 1.0
    for r in rows:
        r['relative'] = r['depth'] / med if med else 0.0
    return rows, med


def end_depth(mt, proj, depth, med, end):
    """relative depth over the END_BP next to a node end ('H'/'T'), None unless that node is written once."""
    n, e = end
    if proj['copies'].get(n) != 1:
        return None
    for piece, m, o, s, t in visit_intervals(mt, proj['walks']):
        if m != n:
            continue
        w = min(END_BP, (t - s) // 2)
        at_start = (e == 'H') == (o == '+')
        a, b = (s + EDGE, s + EDGE + w) if at_start else (t - EDGE - w, t - EDGE)
        return float(depth[piece][a:b].mean()) / med if med and b > a else None
    return None


def write(rows, path):
    """depth along the projection in 1 kb bins (the single-copy median is in mitoweaver.json)"""
    with open(path, 'w') as f:
        f.write('piece\tstart\tend\tnode\torient\tnode_offset\tcopies\tsingle_copy_bin\tdepth\trelative\n')
        for r in rows:
            f.write(f"{r['piece'] + 1}\t{r['start']}\t{r['end']}\t{r['node']}\t{r['orient']}\t{r['node_offset']}\t"
                    f"{r['copies']}\t{int(r['single'])}\t{r['depth']:.1f}\t{r['relative']:.3f}\n")


def summary(rows):
    s = [r['relative'] for r in rows if r['single']]
    if not s:
        return {}
    q = np.percentile(s, [5, 50, 95])
    return dict(single_copy_bins=len(s), p05=round(float(q[0]), 3), p95=round(float(q[2]), 3),
                min=round(min(s), 3), max=round(max(s), 3))
