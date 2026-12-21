"""Linkage between junctions: are the choices at two junctions one read spans independent?

Units: repeat regions (R*), zero-length junctions (Z*), long-branch forks (L*). Along each mt read path every
passage through a unit is an event with the port it came in by and the port it left by (a region: the links
before and after its run of member nodes; a Z or a fork: the link crossed, fork port = the branch).
Any two events of different units on one read, U then V, are joined by the nodes between them (junctions
passed on the way are part of that route, with the ports they used). A stratum is
(U, U's port toward V, the nodes between, V's port toward U, V): reads in one stratum took the same route
between the two junctions, so which ports they can use at the far sides is not forced by the graph there.
Within a stratum the question is whether U's far port (where the read came from) and V's far port (where it
went) are associated. A read and its reverse complement are the same event pair (canonical orientation);
one vote per read per stratum.
Per stratum: reads, the far-port table, bias-corrected Cramer's V with a resampled 95 % interval (states.BOOT draws),
chi-square p (df = (r-1)(c-1)), odds ratio with Woolf interval for 2 x 2. A stratum is testable when both far
sides have >= 2 ports with >= MIN_CELL reads each.
"""
import collections
import math
import numpy as np
from scipy.stats import chi2 as chi2_dist

from .graph import flip
from .junctions import _end_in, _end_out
from . import states

MIN_CELL = 3
MIN_READS = 10


def _port(outside, inside, entering):
    """'mXE>mYE' (outside end > inside end) for a link crossed into (entering) or out of a unit"""
    if entering:
        return f'{outside[0]}{_end_out(outside)}>{inside[0]}{_end_in(inside)}'
    return f'{outside[0]}{_end_in(outside)}>{inside[0]}{_end_out(inside)}'


def events(path, member_of, z_links, forks):
    """[(unit, far_in, near_out, i_first, i_last)] in read order; i_* index the path nodes the unit spans
    (a Z or fork event spans the two nodes of its link)."""
    ev, x = [], 0
    while x < len(path):
        rid = member_of.get(path[x][0])
        if rid is None:
            x += 1; continue
        y = x
        while y + 1 < len(path) and member_of.get(path[y + 1][0]) == rid:
            y += 1
        if x > 0 and y + 1 < len(path):
            ev.append((rid, _port(path[x - 1], path[x], True), _port(path[y + 1], path[y], False), x, y))
        x = y + 1
    for i in range(len(path) - 1):
        a, b = path[i], path[i + 1]
        ea, eb = (a[0], _end_out(a)), (b[0], _end_in(b))
        k = frozenset([ea, eb])
        if k in z_links:
            zid = z_links[k]
            ev.append((zid, f'{ea[0]}{ea[1]}', f'{eb[0]}{eb[1]}', i, i + 1))       # Z port: the node end
        for fid, fork in forks.items():                  # fork port: branch end > fork end; the stem side: the fork end
            if eb == fork:                               # branch -> stem
                ev.append((fid, f'{ea[0]}{ea[1]}>{eb[0]}{eb[1]}', f'{eb[0]}{eb[1]}', i, i + 1))
            elif ea == fork:                             # stem -> branch
                ev.append((fid, f'{ea[0]}{ea[1]}', f'{eb[0]}{eb[1]}>{ea[0]}{ea[1]}', i, i + 1))
    ev.sort(key=lambda e: (e[3], e[4]))
    return ev


def _flip_path(nodes):
    return tuple(flip(m) for m in reversed(nodes))


def pairs(paths, mt_reads, member_of, z_links, forks):
    """{stratum: {(far_u, far_v): set(reads)}}"""
    out = collections.defaultdict(lambda: collections.defaultdict(set))
    for r, p in paths.items():
        if r not in mt_reads:
            continue
        rd = r.rsplit('#', 1)[0]
        ev = events(p, member_of, z_links, forks)
        for i, e1 in enumerate(ev):
            for e2 in ev[i + 1:]:
                if e1[0] == e2[0] or e2[3] < e1[4]:
                    continue
                route = tuple(p[e1[4] + 1:e2[3]])
                fwd = (e1[0], e1[2], route, e2[1], e2[0])
                rev = (e2[0], e2[1], _flip_path(route), e1[2], e1[0])
                if fwd <= rev:
                    out[fwd][(e1[1], e2[2])].add(rd)
                else:
                    out[rev][(e2[2], e1[1])].add(rd)
    return out


def _test(t):
    t = t[t.sum(1) > 0][:, t.sum(0) > 0]              # a row or column the cell filter emptied carries nothing
    n = t.sum()
    row = dict(reads=int(n), cramers_v=None, v_lo=None, v_hi=None, chi2_p=None, odds_ratio=None, or_lo=None, or_hi=None)
    if min(t.shape) < 2:
        return row
    e = np.outer(t.sum(1), t.sum(0)) / n
    chi2 = float(np.sum((t - e) ** 2 / e))
    row['chi2_p'] = float(chi2_dist.sf(chi2, (t.shape[0] - 1) * (t.shape[1] - 1)))
    row['cramers_v'] = states._cramers_v(t)
    rng = np.random.default_rng(0)
    boot = [states._cramers_v(rng.multinomial(int(n), (t / n).ravel()).reshape(t.shape)) for _ in range(states.BOOT)]
    boot = [v for v in boot if v is not None]
    if boot:
        row['v_lo'], row['v_hi'] = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    if t.shape == (2, 2):
        n11, n12, n21, n22 = (t[0, 0] + .5, t[0, 1] + .5, t[1, 0] + .5, t[1, 1] + .5)
        lor = math.log(n11 * n22 / (n12 * n21)); se = math.sqrt(1 / n11 + 1 / n12 + 1 / n21 + 1 / n22)
        row['odds_ratio'], row['or_lo'], row['or_hi'] = math.exp(lor), math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se)
    return row


def summarise(strata, g):
    rows = []
    for key, cells in strata.items():
        u, near_u, route, near_v, v = key
        counts = {k: len(s) for k, s in cells.items()}
        n = sum(counts.values())
        a_load, b_load = collections.Counter(), collections.Counter()
        for (a, b), c in counts.items():
            a_load[a] += c; b_load[b] += c
        A = sorted(a for a, c in a_load.items() if c >= MIN_CELL)
        B = sorted(b for b, c in b_load.items() if c >= MIN_CELL)
        t = np.array([[counts.get((a, b), 0) for b in B] for a in A], int).reshape(len(A), len(B))
        row = dict(unit_a=u, unit_b=v, near_a=near_u, near_b=near_v, route=route,
                   route_bp=sum(g.length(m[0]) for m in route), all_reads=n, ports_a=A, ports_b=B, table=t,
                   testable=n >= MIN_READS and len(A) >= 2 and len(B) >= 2)
        row.update(_test(t) if row['testable'] else dict(reads=int(t.sum()), cramers_v=None, v_lo=None, v_hi=None,
                                                          chi2_p=None, odds_ratio=None, or_lo=None, or_hi=None))
        rows.append(row)
    rows.sort(key=lambda r: (not r['testable'], -r['all_reads']))
    return rows


def write(path, rows):
    """linkage.tsv: one row per stratum; columns in COLUMNS.md"""
    fmt = lambda x, d=3: '.' if x is None else (f'{x:.{d}f}' if isinstance(x, float) else str(x))
    sci = lambda x: '.' if x is None else f'{x:.2e}'
    with open(path, 'w') as f:
        f.write('unit_a\tunit_b\tnear_a\troute\troute_bp\tnear_b\tall_reads\ttestable\tfar_ports_a\tfar_ports_b\treads'
                '\tcramers_v\tv_lo\tv_hi\tchi2_p\todds_ratio\tor_lo\tor_hi\tcells\n')
        for r in rows:
            t = r['table']
            cells = ','.join(f"{r['ports_a'][i]}|{r['ports_b'][j]}:{t[i, j]}" for i in range(t.shape[0]) for j in range(t.shape[1]))
            route = ','.join(m[0] + m[1] for m in r['route']) or '-'
            f.write(f"{r['unit_a']}\t{r['unit_b']}\t{r['near_a']}\t{route}\t{r['route_bp']}\t{r['near_b']}\t{r['all_reads']}\t"
                    f"{int(r['testable'])}\t{','.join(r['ports_a'])}\t{','.join(r['ports_b'])}\t{r['reads']}\t"
                    f"{fmt(r['cramers_v'])}\t{fmt(r['v_lo'])}\t{fmt(r['v_hi'])}\t{sci(r['chi2_p'])}\t"
                    f"{fmt(r['odds_ratio'])}\t{fmt(r['or_lo'])}\t{fmt(r['or_hi'])}\t{cells}\n")


def run(g, paths, mt_reads, regions, zero, long_branches, out_path):
    member_of = {n: r['id'] for r in regions for n in r['members']}
    z_links = {frozenset(k): z['id'] for z in zero for k in z['pairs']}
    forks = {b['id']: b['fork'] for b in long_branches}
    rows = summarise(pairs(paths, mt_reads, member_of, z_links, forks), g)
    write(out_path, rows)
    test = [r for r in rows if r['testable']]
    return dict(strata=len(rows), testable=len(test),
                linked_v_over_0_1=sum(1 for r in test if r['v_lo'] is not None and r['v_lo'] > 0.1))
