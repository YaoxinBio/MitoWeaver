"""Why an observed local route does not close: the cheapest way back through the whole mt graph.

The catalogue only walks admitted transitions (>= MIN_PAIR reads, represented). For a route no circuit passes, this
searches the mt graph (every link, every pairing of every repeat region, excluded tip/rare/bubble nodes) from the
route's last node back to its first and reports each step of the best return the catalogue does not admit, with
what the reads say about it:
  absent        n < MIN_PAIR reads take the step, and P(<= n) < 1 % under random joining of the reads at its two
                ends (Poisson, expected (la - n)(lb - n) / 2T in a region spanned by T reads): absent at the share
                random joining would give; a rarer state (share below ~4.6 / T) could still give no read.
  untested      fewer than MIN_PAIR reads, but too few reads at its ends for a zero to mean anything (a repeat
                longer than the reads, none span it; or a rare port): neither seen nor excluded.
  excluded      the step enters a node left out of the catalogue's structure (tip, rare, bubble allele).
  unrepresented >= MIN_PAIR reads, but the catalogue holds no such transition (ambiguous ownership).
The search minimises absent steps first, then all non-admitted steps, then steps, so a return blocked only by
untested steps wins over one that needs an absent step. It keeps out the single-copy nodes the route walks (cap-1
segments): a return through them uses one copy twice, which no read shows. A second search allows that reuse;
reuse_alternative gives its class when it needs fewer absent or non-admitted steps.
closure_block per cell (codes; COLUMNS.md):
  absent        every return needs an absent step
  untested      the best return needs an untested step (no absent one): closure undetermined
  excluded      ... an excluded node;  unrepresented: ... an unrepresented step
  reuse         every step admitted, but the return walks a single-copy node or a transition twice
  bound         every step admitted, nothing reused: the catalogue bounds block it (blocking_reasons)
  route_reuse   a return exists only through single-copy nodes the route walks
  no_return     no walk back in the mt graph;  not_analysed: a one-node route or one ending in a repeat region
closure_detail: the return's non-admitted steps, 'class unit ends reads/expected' ('; '), and 'twice <reused>'.
reuse_alternative: the code of the best return when the route's single-copy nodes may be walked again ('.' when it is
no cheaper).
A diagnosis of the data, not a gate: nothing here enters the catalogue or the shares.
"""
import collections
import heapq
import math

from .catalogue import MIN_PAIR, _region_paths
from .junctions import _end_in, _end_out

ORDER = ('absent', 'untested', 'excluded', 'unrepresented')
P_ABSENT = 0.01


def _seen_too_few(n, expected):
    """P(X <= n | Poisson(expected)) < P_ABSENT: n (< MIN_PAIR) reads where random joining expects 'expected'"""
    term = total = math.exp(-expected)
    for k in range(1, n + 1):
        term *= expected / k
        total += term
    return total < P_ABSENT


def _tok(t):
    return (t[:-1], t[-1])


def _fmt(m):
    return m[0] + m[1]


class Closure:
    def __init__(self, cat, paths, mt_reads):
        g = cat.g
        self.cat, self.g = cat, g
        self.member_of = cat.member_of
        self.lr = collections.defaultdict(set)
        for r, p in paths.items():
            if r in mt_reads:
                for a, b in zip(p, p[1:]):
                    if (a, b) in g.links:
                        self.lr[frozenset([(a[0], _end_out(a)), (b[0], _end_in(b))])].add(r.rsplit('#', 1)[0])
        self.load = collections.Counter()
        for pair, reads in self.lr.items():
            for e in pair:
                self.load[e] += len(reads)
        self.out = collections.defaultdict(list)
        for x, y in g.links:
            self.out[x].append(y)
        inner = _region_paths(paths, mt_reads, self.member_of)
        self.pair_reads = {(rid, a, b): set().union(*ways.values()) for (rid, a, b), ways in inner.items()}
        self.ports = collections.defaultdict(set)
        for x, y in g.links:                               # the outside node end facing the region
            if y[0] in self.member_of and x[0] not in self.member_of:
                self.ports[self.member_of[y[0]]].add((x[0], _end_out(x)))
            if x[0] in self.member_of and y[0] not in self.member_of:
                self.ports[self.member_of[x[0]]].add((y[0], _end_in(y)))
        self.port_load = collections.Counter()
        self.span = collections.defaultdict(set)
        for (rid, a, b), reads in self.pair_reads.items():
            self.port_load[rid, a] += len(reads)            # both orientations stored: each read counts once per port
            self.span[rid].update(reads)
        self.within = set()
        for s in cat.segments:
            for x, y in zip(s['nodes'], s['nodes'][1:]):
                self.within.add((x, y)); self.within.add(((y[0], '-' if y[1] == '+' else '+'),
                                                          (x[0], '-' if x[1] == '+' else '+')))
        self.cap_of = {}
        for i, s in enumerate(cat.segments):
            for m in s['nodes']:
                self.cap_of[m[0]] = cat.cap.get(i, 1)
        self.kinds = getattr(cat, 'excluded_node_kinds', {})

    def _admitted(self, ea, eb):
        return eb in self.cat.trans.get(ea, {})

    def _step_class(self, reads, la, lb, admitted, node):
        """a direct link: its ends' other reads joined at random"""
        expected = la * lb / (la + lb) if la + lb else 0.0
        if admitted:
            return None, expected
        if reads < MIN_PAIR:
            return ('absent' if _seen_too_few(reads, expected) else 'untested'), expected
        return ('excluded' if node in self.kinds else 'unrepresented'), expected

    def steps(self, x):
        """(next oriented node, step record) from oriented node x"""
        ea = (x[0], _end_out(x))
        seen_regions = set()
        for y in self.out[x]:
            rid = self.member_of.get(y[0])
            if rid is None:
                eb = (y[0], _end_in(y))
                if (x, y) in self.within:
                    yield y, None
                    continue
                n = len(self.lr[frozenset([ea, eb])])
                cls, exp = self._step_class(n, self.load[ea] - n, self.load[eb] - n,
                                            self._admitted(ea, eb), y[0])
                if cls in ('excluded', 'unrepresented') and x[0] in self.kinds and n >= MIN_PAIR:
                    cls = None                              # along or out of an excluded chain: counted once, on entry
                yield y, dict(kind='link', step=f'{ea[0]}{ea[1]}~{eb[0]}{eb[1]}', reads=n, cls=cls, expected=exp)
            elif rid not in seen_regions:
                seen_regions.add(rid)
                la, total = self.port_load[rid, ea], len(self.span[rid])
                for eb in sorted(self.ports[rid]):
                    n = len(self.pair_reads.get((rid, ea, eb), ()))
                    lb = self.port_load[rid, eb]
                    # the region's spanning reads joined at random: 2 port ends per read
                    exp = (la - n) * (lb - n) / (2 * total) if total else 0.0
                    cls = (None if self._admitted(ea, eb) else
                           ('absent' if _seen_too_few(n, exp) else 'untested') if n < MIN_PAIR else
                           'excluded' if eb[0] in self.kinds else 'unrepresented')
                    z = (eb[0], '+' if eb[1] == 'H' else '-')
                    yield z, dict(kind='pairing', unit=rid, step=f'{ea[0]}{ea[1]}~{eb[0]}{eb[1]}', reads=n,
                                  cls=cls, expected=exp, region_spanning_reads=total)

    def search(self, start, target, banned):
        """cheapest walk from oriented node start (leaving it) to entering oriented node target"""
        best = {start: (0, 0, 0)}
        prev = {}
        heap = [((0, 0, 0), 0, start)]
        tie = 0
        while heap:
            cost, _, x = heapq.heappop(heap)
            if cost > best.get(x, cost):
                continue
            if x == target and x != start:
                break
            for y, rec in self.steps(x):
                if y == start or (y[0] in banned and y != target):
                    continue
                c = (cost[0] + (rec is not None and rec['cls'] == 'absent'),
                     cost[1] + (rec is not None and rec['cls'] is not None), cost[2] + 1)
                if c < best.get(y, (10 ** 9,)):
                    best[y] = c; prev[y] = (x, rec)
                    tie += 1
                    heapq.heappush(heap, (c, tie, y))
        if target not in prev:
            return None
        walk, x = [], target
        while x != start or not walk:
            p, rec = prev[x]
            walk.append((x, rec))
            x = p
            if len(walk) > 100000:
                return None
        return list(reversed(walk))

    def _reuse(self, start, walk):
        """single-copy node names and transitions (undirected end pairs) the return itself walks twice"""
        seq = [start] + [m for m, _ in walk]
        names = collections.Counter(m[0] for m in seq[1:-1] if self.cap_of.get(m[0]) == 1)
        steps = collections.Counter(frozenset([(x[0], _end_out(x)), (y[0], _end_in(y))]) for x, y in zip(seq, seq[1:]))
        return sorted(n for n, k in names.items() if k > 1) + \
            sorted('~'.join(sorted(e[0] + e[1] for e in k)) for k, c in steps.items() if c > 1)

    def _classify(self, start, walk):
        blocks = [rec for _, rec in walk if rec is not None and rec['cls'] is not None]
        classes = {b['cls'] for b in blocks}
        reuse = self._reuse(start, walk)
        block = ('absent' if 'absent' in classes else 'untested' if 'untested' in classes else
                 'excluded' if 'excluded' in classes else 'unrepresented' if 'unrepresented' in classes else
                 'reuse' if reuse else 'bound')
        parts = [f"{b['cls']} {b.get('unit', 'link')} {b['step']} {b['reads']}" +
                 (f"/{b['expected']:.1f}" if b['cls'] in ('absent', 'untested') else '')
                 for b in sorted(blocks, key=lambda b: ORDER.index(b['cls']))]
        if reuse:
            parts.append('twice ' + ','.join(reuse))
        detail = '; '.join(parts) or '.'
        cost = (sum(b['cls'] == 'absent' for b in blocks), len(blocks))
        return block, detail, cost, ' '.join(_fmt(m) for m, _ in walk[:-1]) or '.'

    def explain(self, route_tokens):
        route = [_tok(t) for t in route_tokens]
        if len(route) < 2 or any(m[0] in self.member_of for m in (route[0], route[-1])):
            return dict(closure_block='not_analysed', closure_detail='.', return_route='.', reuse_alternative='.')
        single = {m[0] for m in route if self.cap_of.get(m[0]) == 1}
        walk = self.search(route[-1], route[0], single)
        alt = self.search(route[-1], route[0], set()) if single else None
        alt = self._classify(route[-1], alt) if alt is not None else None
        if walk is None:
            if alt is None:
                return dict(closure_block='no_return', closure_detail='.', return_route='.', reuse_alternative='.')
            return dict(closure_block='route_reuse', reuse_alternative=alt[0], return_route=alt[3], closure_detail=alt[1])
        block, detail, cost, back = self._classify(route[-1], walk)
        better = alt is not None and alt[2] < cost
        return dict(closure_block=block, closure_detail=detail, return_route=back,
                    reuse_alternative=alt[0] if better else '.')
