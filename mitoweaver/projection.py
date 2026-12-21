"""Linear projection: one sequence containing every mt-layer node, each written `copies` times.

A coordinate system, not a molecule. Copy targets are set per chain (junctions.chains: nodes joined where
both facing ends have one structural neighbour), not per node: a chain has no branch inside, so all its nodes
carry the same copies, and single-copy depth drifts smoothly along the genome (0.6-1.6x in rice, reproducible
between libraries) so a short node on a depth peak must not look duplicated. Chain coverage = length-weighted
mean of its nodes; target t = max(1, floor(chain_cov + 1 - ROUND_UP_AT)): more than one copy for coverage only
when clearly near a larger integer (>= 1.75 -> 2); fractional excess is a population property, reported.
Integer copies c_n >= 1 as close as possible to the targets (minimise sum L_n * |c_n - t_n|, so a node goes
above its target only when the graph forces it) subject to: at every node end the links used add up to c_n;
one start end and one stop end are allowed (linear); only mt-layer links; the used links connected
(cut constraints added lazily; linear: every component of the used links holds a piece start or stop, or is
entered and left by links). An Euler path through the chosen multiplicities spells the sequence.
Needs scipy >= 1.9 (scipy.optimize.milp).
"""
import collections
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from .graph import flip, rc, spell
from .junctions import chains, link_neighbours

MAX_COPIES = 10
ROUND_UP_AT = 0.75         # fraction above an integer from which coverage counts as one more copy
MIN_PROJ_COV = 0.20        # nodes below this per-copy coverage are rare branches, listed, not projected
PIECE_COST = 20000         # objective cost of one more linear piece (~ writing 20 kb once more)
MAX_PIECES = 20


def _ends(x, y):
    return (x[0], 'T' if x[1] == '+' else 'H'), (y[0], 'H' if y[1] == '+' else 'T')


def components(mt):
    parent = {n: n for n in mt.seq}
    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]; u = parent[u]
        return u
    for (x, y) in mt.links:
        parent[find(x[0])] = find(y[0])
    comp = collections.defaultdict(set)
    for n in mt.seq:
        comp[find(n)].add(n)
    return sorted(comp.values(), key=lambda c: -sum(mt.length(n) for n in c))


def solve(mt, cov, linear=True):
    """Projection of the bulk (coverage >= MIN_PROJ_COV) of the largest connected component.
    Rare nodes and other components are returned separately. Linear: as few pieces as the graph allows."""
    rare = sorted((n for n in mt.seq if cov[n] < MIN_PROJ_COV), key=lambda n: int(n[1:]))
    from .graph import UFG
    bulk = UFG({n: s for n, s in mt.seq.items() if n not in rare},
               {(x, y): i for (x, y), i in mt.links.items() if x[0] not in rare and y[0] not in rare})
    comps = components(bulk)
    main, unplaced = comps[0], comps[1:]
    mt = bulk
    names = sorted(main, key=lambda n: int(n[1:]))
    links, seen = [], set()
    for (x, y), info in sorted(mt.links.items()):
        if x[0] not in main or (flip(y), flip(x)) in seen:
            continue
        seen.add((x, y)); links.append((x, y, info['ov']))
    N, E = len(names), len(links)
    _, chs = chains(mt, link_neighbours(mt))
    level = {}                                          # node -> (chain id, chain coverage)
    for i, c in enumerate(chs):
        L = sum(mt.length(m[0]) for m in c['nodes'])
        cc = sum(cov[m[0]] * mt.length(m[0]) for m in c['nodes']) / L
        for m in c['nodes']:
            level[m[0]] = (i + 1, cc)
    target = {n: float(max(1, int(np.floor(level[n][1] + 1 - ROUND_UP_AT)))) for n in names}
    idx = {n: i for i, n in enumerate(names)}
    SO = 2 * N + E
    nv = SO + (4 * N + 1 if linear else 0)
    PV = nv - 1
    c = np.zeros(nv)
    for n in names:
        c[N + E + idx[n]] = len(mt.seq[n])
    integ = np.concatenate([np.ones(N + E), np.zeros(N)] + ([np.ones(4 * N + 1)] if linear else []))
    lb = np.concatenate([np.ones(N), np.zeros(E), np.zeros(N)] + ([np.zeros(4 * N), [1]] if linear else []))
    ub = np.concatenate([np.full(N, MAX_COPIES), np.full(E, MAX_COPIES), np.full(N, np.inf)] + ([np.ones(4 * N), [MAX_PIECES]] if linear else []))
    rows, lo, hi = [], [], []
    for n in names:
        for j, end in enumerate('HT'):
            r = np.zeros(nv); r[idx[n]] = -1
            for k, (x, y, ov) in enumerate(links):
                e1, e2 = _ends(x, y)
                r[N + k] += (e1 == (n, end)) + (e2 == (n, end))
            if linear:
                r[SO + 2 * idx[n] + j] = 1; r[SO + 2 * N + 2 * idx[n] + j] = 1
            rows.append(r); lo.append(0); hi.append(0)
        r = np.zeros(nv); r[idx[n]] = 1; r[N + E + idx[n]] = -1; rows.append(r); lo.append(-np.inf); hi.append(target[n])
        r = np.zeros(nv); r[idx[n]] = 1; r[N + E + idx[n]] = 1; rows.append(r); lo.append(target[n]); hi.append(np.inf)
    if linear:
        c[PV] = PIECE_COST
        for off in (SO, SO + 2 * N):                   # as many starts and stops as pieces
            r = np.zeros(nv); r[off:off + 2 * N] = 1; r[PV] = -1; rows.append(r); lo.append(0); hi.append(0)
    cuts = 0
    while True:
        res = milp(c, integrality=integ, bounds=Bounds(lb, ub), constraints=LinearConstraint(np.array(rows), lo, hi),
                   options={'time_limit': 600})
        if res.x is None:
            raise RuntimeError(f'copy-number solve failed: {res.message}')
        copies = {n: int(round(res.x[idx[n]])) for n in names}
        x_e = [int(round(v)) for v in res.x[N:N + E]]
        parent = {n: n for n in names}
        def find(u):
            while parent[u] != u:
                parent[u] = parent[parent[u]]; u = parent[u]
            return u
        for k, (x, y, ov) in enumerate(links):
            if x_e[k]:
                parent[find(x[0])] = find(y[0])
        comps = collections.defaultdict(set)
        for n in names:
            comps[find(n)].add(n)
        def ends_used(K):                              # piece starts / stops at the ends of K's nodes
            return sum(res.x[off + 2 * idx[n] + j] for n in K for j in range(2) for off in (SO, SO + 2 * N)) \
                if linear else 0
        # linear: a component holding a piece start or stop is joined to the rest through the pieces' virtual
        # end (it is a piece of its own); only a closed one must be entered and left by links. Asking a 504 bp side
        # branch hung on one link (Arabidopsis case L) to be crossed twice made the problem infeasible.
        closed = [K for K in comps.values() if ends_used(K) < 0.5]
        if len(comps) == 1 or (linear and not closed):
            break
        for K in (closed if linear else comps.values()):
            r = np.zeros(nv)
            for k, (x, y, ov) in enumerate(links):
                if (x[0] in K) != (y[0] in K):
                    r[N + k] = 1
            if linear:                                 # crossed twice, or holding a piece end
                for n in K:
                    for j in range(2):
                        r[SO + 2 * idx[n] + j] = 2; r[SO + 2 * N + 2 * idx[n] + j] = 2
            rows.append(r); lo.append(2); hi.append(np.inf); cuts += 1
    # Euler trails: node ends are vertices; a node pass is a P edge (H<->T, copies[n] of them), a used link
    # is an L edge; P and L must alternate at every node end. Starts / stops are L edges to a virtual vertex V,
    # so one alternating Euler circuit through V exists; cutting it at V gives the pieces.
    V = ('*V*', '')
    edges, at = [], collections.defaultdict(list)          # edge: [u, v, type, used]
    def add_edge(u, v, t):
        edges.append([u, v, t, False]); at[(u, t)].append(len(edges) - 1)
        if v != u:
            at[(v, t)].append(len(edges) - 1)
    for n in names:
        for _ in range(copies[n]):
            add_edge((n, 'H'), (n, 'T'), 'P')
    for k, (x, y, ov) in enumerate(links):
        e1, e2 = _ends(x, y)
        for _ in range(x_e[k]):
            add_edge(e1, e2, 'L')
    if linear:
        for n in names:
            for j, end in enumerate('HT'):
                for off in (SO, SO + 2 * N):
                    if res.x[off + 2 * idx[n] + j] > 0.5:
                        add_edge(V, (n, end), 'L')
    ptr = collections.defaultdict(int)
    def next_edge(u, t):
        lst = at[(u, t)]
        while ptr[(u, t)] < len(lst) and edges[lst[ptr[(u, t)]]][3]:
            ptr[(u, t)] += 1
        return lst[ptr[(u, t)]] if ptr[(u, t)] < len(lst) else None
    start = V if linear else (names[0], 'H')
    stack, circuit = [(start, 'L' if linear else 'P')], []
    while stack:
        u, t = stack[-1]
        e = next_edge(u, t)
        if e is None:
            circuit.append(stack.pop())
            continue
        edges[e][3] = True
        a_, b_ = edges[e][0], edges[e][1]
        w = b_ if a_ == u else a_
        nt = 'L' if w == V else ('P' if t == 'L' else 'L')
        stack.append((w, nt))
    circuit.reverse()
    assert all(e[3] for e in edges), 'Euler circuit did not use every edge'
    # rebuild passes from the alternating sequence: P steps are (n,H)->(n,T) ('+') or (n,T)->(n,H) ('-')
    pieces, cur, t = [], [], ('L' if linear else 'P')
    for i in range(len(circuit) - 1):
        (u, tu), (v, tv) = circuit[i], circuit[i + 1]
        step = tu                                          # type of the edge taken from u to v
        if u == V or v == V:
            if cur:
                pieces.append(cur); cur = []
            continue
        if step == 'P':
            cur.append((u[0], '+' if u[1] == 'H' else '-'))
    if cur:
        pieces.append(cur)
    for pc in pieces:                                      # every junction must be a real link
        for x, y in zip(pc, pc[1:]):
            assert (x, y) in mt.links or (flip(y), flip(x)) in mt.links, f'invalid junction {x}->{y}'
    walk = pieces[0]
    closed = (not linear) and walk[0] == walk[-1]
    if closed:
        walk = walk[:-1]; pieces[0] = walk
    ovl = {}
    for x, y, ov in links:
        ovl[(x, y)] = ov; ovl[(flip(y), flip(x))] = ov
    seqs = [spell([mt.oriented(m) for m in pc], [ovl[(u, v)] for u, v in zip(pc, pc[1:])] +
                  ([ovl[(walk[-1], walk[0])]] if closed and k == 0 else []), circular=closed and k == 0)
            for k, pc in enumerate(pieces)]
    visits = collections.Counter(n for pc in pieces for n, _ in pc)
    assert all(visits[n] == copies[n] for n in names), 'walk does not match copy numbers'
    return dict(sequence=seqs[0] if len(seqs) == 1 else None, pieces=seqs, walks=pieces, walk=pieces[0],
                copies=copies, target=target, level=level, cov=cov, closed=closed, cuts=cuts, objective=res.fun,
                unplaced=[sorted(c, key=lambda n: int(n[1:])) for c in unplaced], rare=rare)


def write(result, prefix, name):
    with open(prefix + 'projection.fa', 'w') as f:
        for i, (sq, w) in enumerate(zip(result['pieces'], result['walks'])):
            tag = f'{name}_projection' + (f'_piece{i + 1}' if len(result['pieces']) > 1 else '')
            f.write(f">{tag} length={len(sq)} circular={str(result['closed']).lower()} "
                    f"note=coordinate_projection_not_a_molecule path={','.join(n + o for n, o in w)}\n{sq}\n")
    with open(prefix + 'projection.tsv', 'w') as f:
        f.write('node\tstatus\tcoverage\tcopy_group\tgroup_coverage\tcopies\tcopies_by\tfractional_excess\n')
        for n in sorted(result['copies'], key=lambda x: int(x[1:])):
            c, v, t, (ci, cc) = result['copies'][n], result['cov'][n], result['target'][n], result['level'][n]
            f.write(f"{n}\tplaced\t{v:.3f}\tG{ci}\t{cc:.3f}\t{c}\t{'topology' if c > t else 'coverage'}\t{max(0.0, cc - c):.3f}\n")
        for n in result['rare']:
            f.write(f"{n}\trare_branch\t{result['cov'][n]:.3f}\t.\t.\t0\t.\t.\n")
        for i, c in enumerate(result['unplaced']):
            for n in c:
                f.write(f"{n}\tunplaced_{i + 1}\t{result['cov'][n]:.3f}\t.\t.\t0\t.\t.\n")
