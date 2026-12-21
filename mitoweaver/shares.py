"""Molar shares of the catalogue's circuits: a reference value and how well the circuits fit the reads.

Model: the sample is a mixture of the catalogue's circuits with molar shares x_c >= 0, sum 1. A read crossing a
junction passage is equally likely at every passage of that junction, so for every group of read counts
  junction   a region / zero-length junction / long-branch fork: its pairings (entry port, exit port)
  linkage    a linkage stratum (linkage.pairs): its far-port cells
the expected share of cell p in group G is  sum_c x_c k_c(p) / sum_c x_c k_c(G),  k_c = how often circuit c
makes that passage (or passage pair). Each observed share f_p is allowed f_p +- Z * sqrt(max(f(1-f), 1/n) / n);
cross-multiplied this is linear in x. Groups with < MIN_GROUP reads are not used. Every group that is used must
also be passed by the mixture (sum_c x_c k_c(G) >= PRESENT): cross-multiplied shares are met trivially by a
mixture that never passes the junction, and the reads there must not be explained away that way. Groups no
circuit passes at all cannot be modelled; they are counted (groups_unpassed).
  reference  one value per circuit, for every sample: the maximum likelihood of all the counts (multinomial
             per group) over every mixture, with a small entropy term that only decides along directions the
             reads leave flat (so it is the product of junction shares when the junctions are independent).
             Softmax parameters, L-BFGS, from a uniform and REF_STARTS - 1 seeded random starts (the likelihood
             of shares is not concave), best kept: what the circuits make of the reads; how far the circuits are
             from the reads is the fit.
  fit        how well circuits explain the reads: the smallest of x1, x2, x4, ... MAX_WIDEN tolerance at which
             some mixture meets every constraint (1 = within the reads' own sampling error; None = not even at
             MAX_WIDEN). Reported, never a gate.
No interval and no 'large circles first' mixture (v1.9.9): the catalogue lists compound circuits (a master circle
and a subcircle walked in one lap), which are sums of smaller circuits in this model, so every minimum is 0 and the
longest mixture always sits on compound walks (all 1,164 circuits of six samples: share_lo 0; large_first put 0
on layer 0). Neither carried information.
  Only circuits: molecules that are not circuits of the catalogue are not part of the model.
"""
import collections
import copy
import hashlib
import json
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize

from . import linkage

Z = 2.0
MIN_GROUP = 10
MAX_WIDEN = 64
PRESENT = 1e-6             # 'passed at all' (a numerical floor, not an abundance)
EPS_ENTROPY = 1.0          # nats; decides only where the likelihood is flat (it is ~ reads elsewhere)
REF_STARTS = 4


class _StrataKeys(frozenset):
    """Immutable full keys plus an exact cheap prefilter shared by all circuits in a run."""
    def __new__(cls, values):
        obj = super().__new__(cls, values)
        obj.allowed = {(u, near_u, v, near_v, len(route)) for u, near_u, route, near_v, v in obj}
        obj.max_route = max((len(key[2]) for key in obj), default=0)
        return obj


def _passages(nodes, member_of, zl, forks, strata_keys):
    """junction passages and linkage-stratum passage pairs of one circuit (walked around once)"""
    lap = len(nodes)
    ring = nodes + nodes
    ev2 = linkage.events(ring, member_of, zl, forks)
    k = collections.Counter()
    for u, far_in, near_out, a, b in ev2:
        if a < lap:
            k[('J', u, frozenset([far_in, near_out]))] += 1
    if not strata_keys:
        return k
    strata_keys = strata_keys if isinstance(strata_keys, _StrataKeys) else _StrataKeys(strata_keys)
    for i, e1 in enumerate(ev2):
        if e1[3] >= lap:
            break
        for j in range(i + 1, len(ev2)):
            e2 = ev2[j]
            route_length = max(0, e2[3] - e1[4] - 1)
            # events are ordered by first position; longer routes cannot match any recorded stratum.
            if e2[3] >= e1[3] + lap or route_length > strata_keys.max_route:
                break
            if e1[0] == e2[0] or e2[3] < e1[4]:
                continue
            # Distinct unit names decide tuple ordering before any port/route field is compared.
            if e1[0] < e2[0]:
                if (e1[0], e1[2], e2[0], e2[1], route_length) not in strata_keys.allowed:
                    continue
                key = (e1[0], e1[2], tuple(ring[e1[4] + 1:e2[3]]), e2[1], e2[0])
                cell = e1[1], e2[2]
            else:
                if (e2[0], e2[1], e1[0], e1[2], route_length) not in strata_keys.allowed:
                    continue
                key = (e2[0], e2[1], linkage._flip_path(ring[e1[4] + 1:e2[3]]), e1[2], e1[0])
                cell = e2[2], e1[1]
            if key in strata_keys:
                k[('L', key, cell)] += 1
    return k


def group_reads(paths, mt_reads, member_of, zl, forks):
    """{group: {cell: set(original read IDs)}}; preserve the evidence behind every cell count."""
    g = collections.defaultdict(dict)
    junction_reads = collections.defaultdict(set)
    for r, p in paths.items():
        if r not in mt_reads:
            continue
        rd = r.rsplit('#', 1)[0]
        for u, far_in, near_out, a, b in linkage.events(p, member_of, zl, forks):
            junction_reads[('J', u, frozenset([far_in, near_out]))].add(rd)
    for cell, reads in junction_reads.items():
        g[cell[:2]][cell] = reads
    strata = linkage.pairs(paths, mt_reads, member_of, zl, forks)
    for key, cells in strata.items():
        for cell, reads in cells.items():
            g[('L', key)][('L', key, cell)] = reads
    return g, _StrataKeys(strata)


def groups(paths, mt_reads, member_of, zl, forks):
    """{group: {cell: reads}}: one original read per cell, across all its path pieces."""
    observed, keys = group_reads(paths, mt_reads, member_of, zl, forks)
    return {g: collections.Counter({cell: len(reads) for cell, reads in cells.items()})
            for g, cells in observed.items()}, keys


def _name(g):
    """a read-count group as a reader sees it: 'R1' (a unit's pairings) or 'R1~Z2 (m3T>m5H ... m9H>m8T)' (linkage)"""
    if g[0] == 'J':
        return g[1]
    u1, near1, route, near2, u2 = g[1]
    return f'{u1}~{u2} ({near1} ... {near2})'


def _key(c):
    """a sort key independent of hash order (frozensets inside cells)"""
    if isinstance(c, (frozenset, set)):
        return ('s',) + tuple(sorted(map(_key, c)))
    if isinstance(c, tuple):
        return ('t',) + tuple(map(_key, c))
    return ('v', repr(c))


class _Model:
    """the used groups as sparse matrices over the circuits: one row per member cell (observed, or made by some
    circuit) of every used group some circuit passes, and one row per such group (its passages kG)"""
    def __init__(self, K, obs):
        self.n = n = len(K)
        made = collections.defaultdict(set)
        for kc in K:
            for c in kc:
                made[(c[0], c[1])].add(c)
        used = [(g, cells) for g, cells in obs.items() if sum(cells.values()) >= MIN_GROUP]
        self.used = len(used)
        member = {g: sorted(set(cells) | made.get(g, set()), key=_key) for g, cells in used}   # fixed order: same sums
        cell_ix = {}
        for g, _ in used:
            for c in member[g]:
                cell_ix.setdefault(c, len(cell_ix))
        r, j, v = [], [], []
        for ci, kc in enumerate(K):
            for c, k in kc.items():
                if c in cell_ix:
                    r.append(cell_ix[c]); j.append(ci); v.append(k)
        C = sparse.csr_matrix((v, (r, j)), shape=(len(cell_ix), n))
        rows, gi, f, N, cnt, G = [], [], [], [], [], []
        self.unpassed_groups = []
        for g, cells in used:
            kG = C[[cell_ix[c] for c in member[g]]].sum(axis=0).A1
            if not kG.any():                                      # no circuit passes it: listed, not modelled
                from .catalogue_diagnostics import group_info
                self.unpassed_groups.append(dict(group_info(g), reads=sum(cells.values())))
                continue
            Ng = sum(cells.values())
            for c in member[g]:
                rows.append(cell_ix[c]); gi.append(len(G)); cnt.append(cells.get(c, 0))
                f.append(cells.get(c, 0) / Ng); N.append(Ng)
            G.append(kG)
        self.unpassed = self.used - len(G)
        self.Kp = C[rows] if rows else sparse.csr_matrix((0, n))
        self.KG = sparse.csr_matrix(np.array(G).reshape(len(G), n))
        self.gi, self.f, self.N, self.cnt = np.array(gi, int), np.array(f), np.array(N, float), np.array(cnt, float)
        self.KGc = self.KG[self.gi] if len(self.gi) else sparse.csr_matrix((0, n))   # each cell's group row
        self.base = Z * np.sqrt(np.maximum(self.f * (1 - self.f), 1.0 / self.N) / self.N) if len(self.f) else self.f

    def rows(self, widen):
        """A x <= b: observed shares within widen x the tolerance, and every used group passed"""
        d = widen * self.base
        A = sparse.vstack([-self.KG, self.Kp - sparse.diags(self.f + d) @ self.KGc,
                           sparse.diags(self.f - d) @ self.KGc - self.Kp]).tocsr()
        b = np.r_[np.full(self.KG.shape[0], -PRESENT), np.zeros(2 * self.Kp.shape[0])]
        return A, b


def _likelihood(M):
    """-loglik(x) and its gradient over the used groups some circuit passes (multinomial per group)"""
    o = M.cnt > 0
    Kp, gi, cnt = M.Kp[o], M.gi[o], M.cnt[o]
    def f(x):
        a = np.maximum(Kp @ x, 1e-12)
        b = np.maximum(M.KG @ x, 1e-12)[gi]
        v = -float(np.sum(cnt * (np.log(a) - np.log(b))))
        wb = np.bincount(gi, cnt / b, minlength=M.KG.shape[0])
        return v, -(Kp.T @ (cnt / a) - M.KG.T @ wb)
    return f


def _objective(M, prior=None):
    nll = _likelihood(M)
    log_prior = np.log(prior) if prior is not None else 0.0
    def f(x):
        v, g = nll(x)
        xc = np.clip(x, 1e-300, None)
        log_ratio = np.log(xc) - log_prior
        return v + EPS_ENTROPY * float(np.sum(xc * log_ratio)), g + EPS_ENTROPY * (log_ratio + 1)
    return f


def reference(K, obs, starts=REF_STARTS, seed=0, M=None, prior=None):
    """maximum likelihood (+ entropy tie-break) over the whole simplex: softmax parameters, L-BFGS, best start"""
    M = M or _Model(K, obs)
    n = M.n
    f = _objective(M, prior)
    def obj(z):
        z = z - z.max(); e = np.exp(z); x = e / e.sum()
        v, g = f(x)
        return v, x * (g - x.dot(g))
    rng, best = np.random.default_rng(seed), None
    for s in range(starts):
        x0 = (np.full(n, 1.0 / n) if prior is None else np.array(prior)) if s == 0 else rng.dirichlet(np.ones(n))
        r = minimize(obj, np.log(x0), jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=1e-9, ftol=1e-15))
        if best is None or r.fun < best.fun:
            best = r
    z = best.x - best.x.max(); x = np.exp(z)
    return [float(v) for v in x / x.sum()]


def _feasible(M, widen):
    """is there a mixture meeting every used share within widen x its sampling tolerance?"""
    A, b = M.rows(widen)
    kw = dict(A_eq=np.ones((1, M.n)), b_eq=[1.0], bounds=(0, 1), method='highs')
    if A.shape[0]:
        kw.update(A_ub=A, b_ub=b)
    return linprog(np.zeros(M.n), **kw).status == 0


def _column_signatures(M):
    """Exact sparse integer Kp + KG columns, including modelled zero cells and passage multiplicity.

    Zero entries are implicit, with the same complete row universe for every column. No scaling,
    rounding or dense matrix is used. Column equality is tested on tuples, never on a hash alone.
    """
    columns = []
    for matrix in (M.Kp, M.KG):
        matrix = matrix.tocsc(copy=True)
        matrix.sum_duplicates(); matrix.eliminate_zeros(); matrix.sort_indices()
        if not np.all(np.isfinite(matrix.data)) or np.any(matrix.data != np.floor(matrix.data)):
            raise ValueError('passage counts must be finite integers for allele-class equivalence')
        columns.append([tuple((int(matrix.indices[k]), int(matrix.data[k]))
                              for k in range(matrix.indptr[j], matrix.indptr[j + 1])) for j in range(M.n)])
    return list(zip(*columns))


def _class_model(M, structural_keys):
    """Collapse only observationally identical rows within one structure; retain the full likelihood.

    Each structure has equal prior mass, each of its distinct exact columns has equal conditional
    mass, and concrete duplicates split their class mass. Optimizing class totals is algebraically
    identical to joint concrete KL optimization, while also making optimizer starts copy-invariant.
    """
    signatures = _column_signatures(M)
    groups = collections.defaultdict(list)
    for i, (key, signature) in enumerate(zip(structural_keys, signatures)):
        groups[key, signature].append(i)
    classes = sorted(groups)
    per_structure = collections.Counter(key for key, _ in classes)
    mass = np.array([1.0 / (len(per_structure) * per_structure[key]) for key, _ in classes])
    members = [groups[key] for key in classes]
    representatives = [ids[0] for ids in members]
    reduced = copy.copy(M)
    reduced.n = len(classes)
    reduced.Kp, reduced.KG, reduced.KGc = [matrix[:, representatives].tocsr()
                                          for matrix in (M.Kp, M.KG, M.KGc)]
    for matrix in (reduced.Kp, reduced.KG, reduced.KGc):
        matrix.sum_duplicates(); matrix.eliminate_zeros(); matrix.sort_indices()
    ids = ['E_' + hashlib.sha256(json.dumps([key, signature], separators=(',', ':')).encode()).hexdigest()[:24]
           for key, signature in classes]
    return reduced, members, mass, ids, per_structure


def solve(K, obs, structural_keys=None):
    """K: per-circuit Counters of passage cells; obs: {group: {cell: reads}} -> reference, fit"""
    M = _Model(K, obs)
    out = dict(fit=None, reference=[None] * len(K), groups_used=M.used, groups_unpassed=M.unpassed,
               unpassed=sorted(M.unpassed_groups, key=lambda x: -x['reads']))
    if not K:
        return out
    if structural_keys is not None and (len(structural_keys) != len(K) or
                                        any(not isinstance(key, str) or not key for key in structural_keys)):
        raise ValueError('one nonempty structural key is required per concrete circuit')
    fit = next((w for w in (1, 2, 4, 8, 16, 32, MAX_WIDEN) if _feasible(M, w)), None)
    expanded = structural_keys is not None and len(set(structural_keys)) < len(K)
    if expanded:
        reduced, members, mass, ids, per_structure = _class_model(M, structural_keys)
        totals = reference(K, obs, M=reduced, prior=mass)
        result, prior, classes = [None] * len(K), [None] * len(K), [None] * len(K)
        for j, rows in enumerate(members):
            for i in rows:
                result[i], prior[i], classes[i] = totals[j] / len(rows), float(mass[j] / len(rows)), ids[j]
        sizes = collections.Counter(classes)
        class_size = [sizes[c] for c in classes]
        class_count = [per_structure[key] for key in structural_keys]
        mode = 'uniform_structures_observation_classes'
    else:
        # Keep the original solver and initializations exactly when no structural context was expanded.
        result, prior = reference(K, obs, M=M), [1.0 / len(K)] * len(K)
        classes, class_size, class_count = [None] * len(K), [1] * len(K), [1] * len(K)
        mode = 'legacy_uniform_circuits'
    structural = collections.defaultdict(float)
    for key, value in zip(structural_keys or [], result):
        structural[key] += value
    return dict(out, fit=fit, reference=result, reference_prior=prior, reference_class=classes,
                reference_class_size=class_size, reference_structure_classes=class_count,
                structural_reference=[dict(structural_key=key, share_ref=value) for key, value in sorted(structural.items())],
                reference_prior_mode=mode)


def run(cat, rows_catalogue, paths, mt_reads):
    """shares for the circuits of a catalogue.Catalogue (rows as built by catalogue.build, in order)"""
    obs, keys = groups(paths, mt_reads, cat.member_of, cat.zl, cat.forks)
    K = [_passages(r['nodes'], cat.member_of, cat.zl, cat.forks, keys) for r in rows_catalogue]
    structural_keys = [row.get('structural_key') for row in rows_catalogue]
    present = [key is not None for key in structural_keys]
    if any(present) and not all(present):
        raise ValueError('partially missing structural keys cannot select a legacy circuit prior')
    return solve(K, obs, structural_keys=structural_keys if any(present) else None)
