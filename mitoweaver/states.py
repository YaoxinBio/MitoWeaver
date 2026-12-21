"""Repeat states: each repeat region's read table (entry port x exit port) summarised without a reference.

Ports are the links leaving a region (written `outside end > member end`, e.g. m6T>m1T). A read that crosses
the region votes once for its (entry, exit) pair (junctions.region_walks). Without a reference there is no
"parental" pairing, so the state is described by quantities that need none:
  major ports  ports carrying >= MAJOR of the region's reads and >= 3 reads. Tables use major ports only; reads
               through a rare port are the region's `rare_reads` (a 1-read port would otherwise widen the
               table and deflate Cramer's V, whose scale depends on the table's shape).
  sides        every major port is put on one of two sides by a maximum-weight spanning forest of the pairings
               (strongest pairings decide first); reads pairing two ports of one side are `same_side_reads`.
  component 0  the whole region over its major ports, every pairing between them (rare recombinant cells
               of a short repeat included).
  component k  (only when the major pairings, >= MAJOR of the region's reads and >= 3 reads, fall into
               more than one group) each group on its own, e.g. a passage that never mixes next to a
               sub-table that mixes freely. Components k >= 1 are parts of component 0: do not add them to it.
  major_share  share of the component's reads on its best set of pairings using every port at most once
               (maximum-weight matching; greedy until v2.0.1).
  cramers_v    association between entry and exit, bias-corrected (0 = every entry leads to every exit in proportion,
               i.e. fully mixed; 1 = each entry has its own exit), with a 95 % interval from resampling
               the table's reads (multinomial, BOOT draws, fixed seed).
  odds_ratio   2 x 2 components only: (n11 n22) / (n12 n21) with the largest cell as n11, +0.5 in every
               cell, 95 % Woolf interval. 1 = no association.
  possible     reads that enter the component through one of its ports and end inside (their exit is unknown);
               each read once.
"""
import collections
import math
import numpy as np
from scipy.optimize import linear_sum_assignment

MAJOR = 0.01
BOOT = 200


def port_name(p):
    """(member, end, outside, outside end) -> 'mYE>mXE' (outside end > member end), as in pairings.tsv"""
    return f'{p[2]}{p[3]}>{p[0]}{p[1]}'


def pair_counts(walks_region):
    """junctions.region_walks()[region] -> {(port_a, port_b): mt reads}"""
    return {(port_name(a), port_name(b)): len(v[1]) for (a, b), v in walks_region.items() if len(v[1])}


def _sides(ports, pairs):
    """two sides from a maximum-weight spanning forest (Kruskal on pair reads)"""
    parent = {p: p for p in ports}
    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]; u = parent[u]
        return u
    adj = collections.defaultdict(list)
    for (a, b), n in sorted(pairs.items(), key=lambda kv: -kv[1]):
        if a != b and a in parent and b in parent and find(a) != find(b):
            parent[find(a)] = find(b); adj[a].append(b); adj[b].append(a)
    side = {}
    for start in sorted(ports):
        if start in side:
            continue
        side[start], queue = 0, [start]
        while queue:
            u = queue.pop()
            for v in adj[u]:
                if v not in side:
                    side[v] = 1 - side[u]; queue.append(v)
    return side


def components(pairs):
    total = sum(pairs.values()) or 1
    cut = max(3, MAJOR * total)
    adj = collections.defaultdict(set)
    for (a, b), n in pairs.items():
        if a != b and n >= cut:
            adj[a].add(b); adj[b].add(a)
    seen, comps = set(), []
    for start in sorted(adj):
        if start in seen:
            continue
        side, queue, ok = {start: 0}, [start], True
        seen.add(start)
        while queue:
            u = queue.pop()
            for v in adj[u]:
                if v not in side:
                    side[v] = 1 - side[u]; seen.add(v); queue.append(v)
                elif side[v] == side[u]:
                    ok = False
        comps.append(dict(ports=set(side), side=side, bipartite=ok))
    return comps


def _cramers_v(t):
    """bias-corrected Cramer's V (Bergsma 2013): plain V is inflated in finite samples, most near 0."""
    n = t.sum()
    r, c = t.shape
    if n <= 1 or min(r, c) < 2:
        return None
    e = np.outer(t.sum(1), t.sum(0)) / n
    with np.errstate(divide='ignore', invalid='ignore'):
        chi2 = np.nansum(np.where(e > 0, (t - e) ** 2 / e, 0.0))
    phi2 = max(0.0, chi2 / n - (r - 1) * (c - 1) / (n - 1))
    rc, cc = r - (r - 1) ** 2 / (n - 1), c - (c - 1) ** 2 / (n - 1)
    d = min(rc - 1, cc - 1)
    return math.sqrt(phi2 / d) if d > 0 else None


def _major_share(t):
    """share of the reads on the best set of pairings that uses every port at most once (maximum-weight
    matching; a greedy pick of the largest cell is not optimal: [[224, 157], [244, 240]] -> 0.464, not 0.536)"""
    n = t.sum()
    if not n or not t.size:
        return None
    i, j = linear_sum_assignment(t, maximize=True)
    return float(t[i, j].sum() / n)


def _row(k, ports, side, pairs, possible, rng, bipartite=True):
    a = sorted(p for p in ports if side[p] == 0)
    b = sorted(p for p in ports if side[p] == 1)
    t = np.zeros((len(a), len(b)), int)
    same = 0
    for (x, y), n in pairs.items():
        if x not in ports or y not in ports:
            continue
        if x in a and y in b:
            t[a.index(x), b.index(y)] += n
        elif y in a and x in b:
            t[a.index(y), b.index(x)] += n
        else:
            same += n
    n = int(t.sum())
    row = dict(component=k, ports_a=a, ports_b=b, bipartite=bipartite, reads=n, same_side_reads=same,
               possible=len(set().union(*(possible.get(p, set()) for p in ports))), major_share=_major_share(t),
               cramers_v=None, v_lo=None, v_hi=None, odds_ratio=None, or_lo=None, or_hi=None, table=t)
    if n and min(t.shape) >= 2:
        row['cramers_v'] = _cramers_v(t)
        boot = [_cramers_v(rng.multinomial(n, (t / n).ravel()).reshape(t.shape)) for _ in range(BOOT)]
        boot = [v for v in boot if v is not None]
        if boot:
            row['v_lo'], row['v_hi'] = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    if t.shape == (2, 2):
        i0, j0 = np.unravel_index(np.argmax(t), t.shape)
        n11, n12, n21, n22 = (t[i0, j0] + .5, t[i0, 1 - j0] + .5, t[1 - i0, j0] + .5, t[1 - i0, 1 - j0] + .5)
        lor = math.log(n11 * n22 / (n12 * n21))
        se = math.sqrt(1 / n11 + 1 / n12 + 1 / n21 + 1 / n22)
        row['odds_ratio'], row['or_lo'], row['or_hi'] = math.exp(lor), math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se)
    return row


def summarise(pairs, possible=None, seed=0):
    """pairs {(port, port): reads} of one region -> (rows, region totals); row 0 is the whole region."""
    possible = possible or {}
    rng = np.random.default_rng(seed)
    total = sum(pairs.values())
    load = collections.Counter()
    for (a, b), n in pairs.items():
        load[a] += n
        if b != a:
            load[b] += n
    ports = {p for p, n in load.items() if n >= max(3, MAJOR * total)}
    major = {k: n for k, n in pairs.items() if k[0] in ports and k[1] in ports}
    rows = [_row(0, ports, _sides(ports, major), major, possible, rng)]
    comps = components(major)
    if len(comps) > 1:
        for i, c in enumerate(comps):
            sub = {k: n for k, n in major.items() if k[0] in c['ports'] and k[1] in c['ports']}
            rows.append(_row(i + 1, c['ports'], c['side'], sub, possible, rng, c['bipartite']))
    return rows, dict(definite_reads=total, rare_reads=total - sum(major.values()),
                      possible_reads=len(set().union(*possible.values())) if possible else 0)


def zero_pairs(z):
    """junctions.zero_length() entry -> {(port, port): mt reads}; a port is a node end ('mXE'), as in pairings.tsv"""
    return {(f'{a[0]}{a[1]}', f'{b[0]}{b[1]}'): len(v[1]) for (a, b), v in z['pairs'].items() if len(v[1])}


def write(path, units, summaries):
    """states.tsv: one row per (unit, component); columns in COLUMNS.md"""
    fmt = lambda x, d=3: '.' if x is None else (f'{x:.{d}f}' if isinstance(x, float) else str(x))
    with open(path, 'w') as f:
        f.write('unit\tcomponent\tbipartite\tside_a_ports\tside_b_ports\treads\tsame_side_reads\tpartial_reads'
                '\tmajor_share\tcramers_v\tv_lo\tv_hi\todds_ratio\tor_lo\tor_hi\tcells\n')
        for u in units:
            rows, _ = summaries[u]
            for c in rows:
                t = c['table']
                cells = ','.join(f'{c["ports_a"][i]}|{c["ports_b"][j]}:{t[i, j]}' for i in range(t.shape[0]) for j in range(t.shape[1]))
                f.write(f"{u}\t{c['component']}\t{int(c['bipartite'])}\t{','.join(c['ports_a'])}\t{','.join(c['ports_b'])}\t"
                        f"{c['reads']}\t{c['same_side_reads']}\t{c['possible']}\t{fmt(c['major_share'])}\t{fmt(c['cramers_v'])}\t"
                        f"{fmt(c['v_lo'])}\t{fmt(c['v_hi'])}\t{fmt(c['odds_ratio'], 2)}\t{fmt(c['or_lo'], 2)}\t"
                        f"{fmt(c['or_hi'], 2)}\t{cells}\n")


def load_pairs(pairings_tsv):
    """pairings.tsv -> {unit: {(port_a, port_b): mt reads}} (repeat regions and zero-length junctions)"""
    out = collections.defaultdict(dict)
    for line in open(pairings_tsv):
        f = line.rstrip('\n').split('\t')
        if f[0] != 'unit' and f[2] != '.':
            out[f[0]][(f[1], f[2])] = int(f[3])
    return out
