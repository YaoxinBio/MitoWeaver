"""Reference implementation of the lossless UFG graph stage (the specification for native/mw_build.cpp).

Input: a mw-build directory (unitig_landmarks.tsv, arcs.tsv, unitigs.fa, read_paths.tsv). Vertices and
arcs are the builder's landmark graph; everything below is deterministic, every tie is broken by a fixed
order (ascending state / node index), so the native implementation can be checked for exact equality.
The raw builder accepts nonempty, unique-ID input of any size when k is explicitly fixed; automatic k
selection still needs at least 100 reads. Its unchanged distinct-read min_count gate (default 3) may leave
small inputs with a valid empty graph. This reference starts from those extracted landmark files, so it
does not resample raw reads or choose k, and applies the same graph rules even when no landmark survives.

Rules (no abundance share decides topology; an arc is removed only for a way round that carries its reads):
  1. topology arcs  : arcs supported by >= MIN_READS distinct reads (the vertex gate)
  2. skip arcs      : s->t is a skip when t is reachable from s through other topology arcs within
                      SKIP_DEPTH landmark steps (a landmark missed in some reads); removed together. The
                      steps pass only through landmarks other than s and t (a tandem's self-loop is no detour),
                      each along an arc with >= SKIP_JOIN x the reads of s->t: a dropout has few reads beside
                      the way round; an arc heavier than some step of the way round is a route of its own (ties:
                      a skip) (rice case P: 2,424
                      read breaks at arcs of up to 476 reads skipped by ways round of a few reads)
  3. compaction     : merge 1-out -> 1-in chains only
  4. tips           : a dead-end node <= TIP_BP whose attachment point branches
     bulges         : a weaker branch that reaches a node also reached from the heaviest branch of the same
                      end within BULGE_REACH bp (measured to the START of that node) with a path length
                      difference <= BULGE_DIFF on the complete selected fork-to-merge signed coordinate spans
                      (including both first edges, separately from clamped search distance), each branch along arcs with >= BULGE_JOIN of its own first arc's
                      reads (the reads rejoin; a 677-read junction arm of a 118 bp two-copy repeat had been
                      popped for a 4-read side path in case P); its first arc is removed and the bubble kept
                      (fork, weaker head, rejoin, the heavier branch's states) for rule 6. Branches and paths never go back
                      through the node they start from, and two branches into one node are not a bubble:
                      those are a tandem repeat's self-loop and an inverted repeat's hairpin, not errors
     orphans        : isolated pieces <= TIP_BP left by the above
     repeat 3-4 until nothing changes
  5. read paths     : a read's landmark states, node by node. A read continues from one node into the next only
                      if it leaves the first within FILL_LIMIT bp of its exit end, enters the next within
                      FILL_LIMIT bp of its entry end, and the two are adjacent or joined by a graph path of
                      <= FILL_LIMIT bp (landmark dropouts, filled in); inside a node it must move forward by
                      <= FILL_LIMIT bp per state. Anything else (e.g. a chimeric join from the middle of a node,
                      whose own k-mers are too rare to be landmarks) breaks the path: pieces are written
                      separated by '|', never joined.
  6. bubbles        : before rule 5, a stretch of a read's states that leaves a popped bubble's fork by its
                      weaker branch and reaches that bubble's rejoin within BULGE_REACH bp of landmarks,
                      holding neither anchor, is replaced by the heavier branch's states (read the other way:
                      rejoin^1 ... weaker^1, fork^1, by their reverse). Anything else is left as it is: a read
                      is carried only along its own bubble's heavier branch, never elsewhere, and loses nothing
                      when it does not match. Rice case P: breaks 68.5 -> 10.9 per 1000 reads. A second mt haplotype
                      is an unverified hypothesis; these carried paths do not establish sequence phase or origin.
State s = vertex << 1 | orientation; an arc s->t implies t^1 -> s^1.
"""
import collections
import csv
import heapq
import json
import os

MIN_READS = 3
SKIP_DEPTH = 12
TIP_BP = 1000
BULGE_REACH = 3000
BULGE_DIFF = 100
SKIP_JOIN = 1.0            # a skip arc's way round must carry >= this x its reads at every step
REACH_NODES = 5000         # a bubble search stops discovering nodes after this many: a nuclear tangle, not a bubble
BULGE_JOIN = 0.5           # a branch rejoins only along links carrying >= this share of its own reads
FILL_LIMIT = 1000


def load(build):
    ust = collections.defaultdict(dict)
    vlen = {}
    for r in csv.DictReader(open(os.path.join(build, 'unitig_landmarks.tsv')), delimiter='\t'):
        if not r.get('length'):
            raise ValueError('reference graph validation requires landmark length metadata; rebuild this older graph')
        st = (int(r['vertex']) << 1) | int(r['orient'])
        ust[r['unitig']][int(r['rank'])] = st
        vlen[int(r['vertex'])] = int(r['length'])   # not pos_end - pos_start: a vertex reaching back past its unitig's start is clipped at 0
    arcs = []
    for r in csv.DictReader(open(os.path.join(build, 'arcs.tsv')), delimiter='\t'):
        a = ust[r['from_unitig']][int(r['from_rank'])] ^ (r['from_dir'] == '-')
        b = ust[r['to_unitig']][int(r['to_rank'])] ^ (r['to_dir'] == '-')
        arcs.append(dict(s=a, t=b, reads=int(r['reads']), ov=int(r['ov']), gap=int(r['gap']),
                         arc_id=r.get('arc_id', 'unknown')))
    return ust, vlen, arcs


class Graph:
    def __init__(self, arcs):
        self.out = collections.defaultdict(dict)
        for a in arcs:
            self.out[a['s']][a['t']] = a
            self.out[a['t'] ^ 1][a['s'] ^ 1] = a

    def remove(self, s, t):
        self.out[s].pop(t, None)
        self.out[t ^ 1].pop(s ^ 1, None)

    def succ(self, s):
        return sorted(self.out.get(s, {}))

    def arc(self, s, t):
        return self.out.get(s, {}).get(t)

    def pred(self, t):
        return sorted(s ^ 1 for s in self.out.get(t ^ 1, {}))


def skip_arcs(g, arcs):
    out = []
    for a in arcs:
        s, t = a['s'], a['t']
        own = {s >> 1, t >> 1}                          # through other landmarks only: a way back into s or t
        need = SKIP_JOIN * a['reads']                   # the way round must carry the reads the arc would lose
        ok = lambda x, y: g.out[x][y]['reads'] >= need
        dist = {x: 1 for x in g.succ(s) if x >> 1 not in own and ok(s, x)}   # (a tandem's self-loop, a hairpin) skips nothing
        frontier = sorted(dist)
        found = False
        for depth in range(1, SKIP_DEPTH):
            if any(t in g.out.get(x, {}) and ok(x, t) for x in frontier):
                found = True
                break
            nxt = set()
            for x in frontier:
                for y in g.succ(x):
                    if y not in dist and y >> 1 not in own and ok(x, y):
                        dist[y] = depth + 1
                        nxt.add(y)
            if not nxt:
                break
            frontier = sorted(nxt)
        if found:
            out.append(a)
    return out


def compact(g, states, vlen):
    used, nodes = set(), []

    def chain(start):
        path, cur = [], start
        while (cur >> 1) not in used:
            used.add(cur >> 1)
            path.append(cur)
            succ = g.succ(cur)
            if len(succ) != 1:
                break
            nxt = succ[0]
            if len(g.pred(nxt)) != 1 or (nxt >> 1) in used:
                break
            cur = nxt
        return path

    for s in states:
        if (s >> 1) in used:
            continue
        preds = g.pred(s)
        if len(preds) != 1 or len(g.succ(preds[0])) != 1:
            nodes.append(chain(s))
    for s in states:
        if (s >> 1) not in used:
            nodes.append(chain(s))
    where = {}
    for i, p in enumerate(nodes):
        for j, st in enumerate(p):
            where[st] = (i, '+', j)
            where[st ^ 1] = (i, '-', j)
    lens = []
    for p in nodes:
        L = vlen[p[0] >> 1]
        for x, y in zip(p, p[1:]):
            a = g.arc(x, y)
            L += vlen[y >> 1] + a['gap'] - a['ov']
        lens.append(L)
    return nodes, where, lens


def node_ends(g, nodes, where):
    heads, tails = [], []
    for p in nodes:
        tails.append({where[x][:2] for x in g.succ(p[-1])})
        heads.append({where[x][:2] for x in g.pred(p[0])})
    return heads, tails


def node_out(g, nodes, where):
    out = {}
    for i, p in enumerate(nodes):
        for o, tail in (('+', p[-1]), ('-', p[0] ^ 1)):
            lst = []
            for x in g.succ(tail):
                j, oj, _ = where[x]
                lst.append((j, oj, g.arc(tail, x)['reads'], tail, x))
            out[(i, o)] = lst
    return out


def reach(g, out, lens, start, limit, avoid=None, min_reads=0, prev=None, inner=None, steps=None):
    """bp to the START of the oriented nodes reachable from start within limit, along arcs with >= min_reads reads,
    passing only through nodes whose own inner arcs (inner: node -> fewest reads on an arc inside it) carry as many"""
    dist, pq = {start: 0}, [(0, start)]
    while pq:
        d, x = heapq.heappop(pq)
        if d > dist.get(x, 1 << 60):
            continue
        if inner is not None and inner[x[0]] < min_reads:
            continue                                        # the reads do not get through this node
        for j, oj, rd, tail, head in out[x]:
            a = g.arc(tail, head)
            if a is None or rd < min_reads:
                continue
            step = lens[x[0]] - a['ov'] + a['gap']
            nd = d + max(0, step)                            # >= 0: a node shorter than its overlap (e.g. a
                                                            # palindromic repeat linked to its own reverse) makes a
                                                            # negative cycle and the search never ends (case N)
            if (j, oj) not in dist and len(dist) >= REACH_NODES:
                continue                                    # a tangle, not a bubble
            if j != avoid and nd <= limit and nd < dist.get((j, oj), 1 << 60):
                dist[(j, oj)] = nd
                if prev is not None:
                    prev[(j, oj)] = x
                if steps is not None:
                    steps[(j, oj)] = step
                heapq.heappush(pq, (nd, (j, oj)))
    return dist


def _selected_offsets(start, prev, steps):
    """Signed start-to-start offsets on the final predecessor tree; each tree edge is summed once."""
    offsets = {start: 0}
    for node in prev:
        path, at = [], node
        while at not in offsets:
            path.append(at)
            at = prev[at]
        for at in reversed(path):
            offsets[at] = offsets[prev[at]] + steps[at]
    return offsets


def drop_node(g, p, label, tag):
    for st in p:
        label[st >> 1] = tag
        for x in g.succ(st):
            g.remove(st, x)
        for x in g.pred(st):
            g.remove(x, st)


def _oriented_states(nodes, m):
    return list(nodes[m[0]]) if m[1] == '+' else [x ^ 1 for x in reversed(nodes[m[0]])]


def simplify(g, states, vlen, bubbles=None):
    """bubbles (a list, filled when given): per popped weaker branch, dict(fork, weak, merge, heavy, weak_reads,
    major_reads): the fork state it leaves, its first state, the first state of the node where it rejoins the heavier
    branch, and the heavier branch's states from the fork to that node (rule 6)"""
    label, counts = {}, collections.Counter(bubble_invalid_coordinate_candidates=0)
    while True:
        live = [s for s in states if (s >> 1) not in label]
        nodes, where, lens = compact(g, live, vlen)
        heads, tails = node_ends(g, nodes, where)
        out = node_out(g, nodes, where)
        inner = [min((g.arc(x, y)['reads'] for x, y in zip(p, p[1:])), default=1 << 60) for p in nodes]
        changed = False
        for i, p in enumerate(nodes):
            h, t = heads[i], tails[i]
            if lens[i] > TIP_BP or bool(h) == bool(t):
                continue
            attach = t if not h else h
            if len(attach) != 1:
                continue
            (j, o), = attach
            side = (j, '-' if o == '+' else '+') if not h else (j, o)
            if len(out[side]) >= 2:
                drop_node(g, p, label, 'tip'); counts['tip_nodes'] += 1
                changed = True
        if changed:
            continue
        for end in sorted(out):
            nb = [x for x in out[end] if x[0] != end[0] and g.arc(x[3], x[4]) is not None]  # a branch back into its own node (a tandem's self-loop,
            if len(nb) < 2:                                 # an inverted repeat's hairpin) is no bubble branch
                continue
            nb = sorted(nb, key=lambda x: (-x[2], x[0], x[1]))
            major = nb[0]
            prev_m, steps_m = {}, {}
            dm = reach(g, out, lens, (major[0], major[1]), BULGE_REACH, end[0], BULGE_JOIN * major[2], prev_m, inner, steps_m)
            signed_m = _selected_offsets((major[0], major[1]), prev_m, steps_m)
            first_m = g.arc(major[3], major[4])
            prefix_m = vlen[major[3] >> 1] + first_m['gap'] - first_m['ov']
            for j, oj, reads, tail, head in nb[1:]:
                if g.arc(tail, head) is None or j == major[0]:   # one node both ways round: an inverted repeat
                    continue
                prev_b, steps_b = {}, {}
                db = reach(g, out, lens, (j, oj), BULGE_REACH, end[0], BULGE_JOIN * reads, prev_b, inner, steps_b)
                signed_b = _selected_offsets((j, oj), prev_b, steps_b)
                first_b = g.arc(tail, head)
                prefix_b = vlen[tail >> 1] + first_b['gap'] - first_b['ov']
                joins = []
                for m in db:
                    if m not in dm:
                        continue
                    merge = nodes[m[0]][0] if m[1] == '+' else nodes[m[0]][-1] ^ 1
                    weak_span = prefix_b + signed_b[m] + vlen[merge >> 1]
                    major_span = prefix_m + signed_m[m] + vlen[merge >> 1]
                    if min(weak_span, major_span) <= 0:
                        counts['bubble_invalid_coordinate_candidates'] += 1
                    elif abs(weak_span - major_span) <= BULGE_DIFF:
                        joins.append((db[m], m, weak_span, major_span))
                joins.sort(key=lambda x: x[:2])
                if joins:
                    if bubbles is not None:
                        m = joins[0][1]                        # the nearest rejoin (ties: node order)
                        path, x = [], m
                        while x != (major[0], major[1]):
                            x = prev_m[x]
                            path.append(x)
                        heavy = [st for y in reversed(path) for st in _oriented_states(nodes, y)]
                        path, x = [], m
                        while x != (j, oj):
                            x = prev_b[x]
                            path.append(x)
                        weak_path = [st for y in reversed(path) for st in _oriented_states(nodes, y)]
                        merge = _oriented_states(nodes, m)[0]
                        bubbles.append(dict(fork=tail, weak=head, merge=_oriented_states(nodes, m)[0], heavy=heavy,
                                            weak_reads=reads, major_reads=major[2], event_id=f'b{len(bubbles)}',
                                            weak_arc=g.arc(tail, head).get('arc_id', 'unknown'),
                                            major_arc=g.arc(major[3], major[4]).get('arc_id', 'unknown'),
                                            weak_reach_bp=db[m], major_reach_bp=dm[m],
                                            weak_span_bp=joins[0][2], major_span_bp=joins[0][3],
                                            weak_path=[tail] + weak_path + [merge], major_path=[tail] + heavy + [merge]))
                    g.remove(tail, head); counts['bulge_arcs'] += 1
                    changed = True
        if changed:
            continue
        for i, p in enumerate(nodes):
            if not heads[i] and not tails[i] and lens[i] <= TIP_BP:
                drop_node(g, p, label, 'orphan'); counts['orphan_nodes'] += 1
                changed = True
        if not changed:
            return nodes, where, lens, heads, tails, label, counts


def state_spans(g, nodes, vlen):
    """[start, end) of every state of a node along the node ('+' orientation)"""
    out = []
    for p in nodes:
        sp, pos = [(0, vlen[p[0] >> 1])], vlen[p[0] >> 1]
        for x, y in zip(p, p[1:]):
            a = g.arc(x, y)
            s = pos + a['gap'] - a['ov']
            pos = s + vlen[y >> 1]
            sp.append((s, pos))
        out.append(sp)
    return out


def fill_between(cur, nxt, heads, tails, lens, limit=FILL_LIMIT):
    """nodes strictly between cur and nxt ([] if adjacent), or None if they are not joined within limit bp"""
    flip = lambda m: (m[0], '-' if m[1] == '+' else '+')

    def succ(m):
        i, o = m
        return sorted(tails[i] if o == '+' else {flip(x) for x in heads[i]})
    if nxt in succ(cur):
        return []
    if nxt == cur:                                          # re-entering the node: only by a direct link
        return None
    prev, dist, pq, found = {cur: None}, {cur: 0}, [(0, cur)], False
    while pq:
        d, x = heapq.heappop(pq)
        if d > dist[x]:
            continue
        if x == nxt:
            found = True
            break
        for y in succ(x):
            nd = d + (lens[y[0]] if y != nxt else 0)
            if nd <= limit and nd < dist.get(y, 1 << 60):
                dist[y] = nd
                prev[y] = x
                heapq.heappush(pq, (nd, y))
    if not found:
        return None
    path, x = [], prev[nxt]
    while x != cur:
        path.append(x)
        x = prev[x]
    return path[::-1]


def read_path(states, where, spans, heads, tails, lens, limit=FILL_LIMIT):
    """node path of one read; None marks a break (see rule 5)"""
    out, cur, last = [], None, None
    for st in states:
        if st not in where:
            continue
        i, o, j = where[st]
        s, e = spans[i][j]
        if o == '-':
            s, e = lens[i] - e, lens[i] - s
        m = (i, o)
        if cur == m and last[0] <= s <= last[1] + limit:
            last = (s, e)
            continue
        mid = None
        if cur is not None and lens[cur[0]] - last[1] <= limit and s <= limit:
            mid = fill_between(cur, m, heads, tails, lens, limit)
        if cur is not None:
            if mid is None:
                out.append(None)
            else:
                out.extend(mid)
        out.append(m)
        cur, last = m, (s, e)
    return out


def carry_index(bubbles, where, g, heads, tails):
    """rule 6 lookups: (fork, weak) -> bubbles for reads taking a weaker branch forward; merge^1 -> bubbles for reads
    coming the other way. A bubble is used only if fork, heavier branch and merge are still one chain of arcs in the
    final graph, and every node of the heavier branch other than the fork's and the merge's has one way in and one way
    out (a repeat on the heavier branch would get a passage no read made)."""
    fwd, rev = collections.defaultdict(list), collections.defaultdict(list)
    for b in bubbles:
        b['carry_eligible'] = False
        chain = [b['fork']] + b['heavy'] + [b['merge']]
        if not all(x in where for x in chain) or any(g.arc(x, y) is None for x, y in zip(chain, chain[1:])):
            continue
        # the fork's node only as the chain's leading run, the merge's only as its trailing run (same direction, moving
        # forward); every other node: one way in and one way out
        pos = [where[x] for x in chain]
        on = lambda a, b: a[:2] == b[:2] and (b[2] > a[2] if a[1] == '+' else b[2] < a[2])   # same node, forward
        k, n = 1, len(chain)
        while k < n and pos[k][:2] == pos[0][:2] and on(pos[k - 1], pos[k]):
            k += 1
        e = n - 1
        while e > k and pos[e - 1][:2] == pos[-1][:2] and on(pos[e - 1], pos[e]):
            e -= 1
        if pos[0][0] == pos[-1][0] and k < n:            # fork and merge on one node: one forward run only
            continue
        middle = pos[k:e]
        if any(p[0] in (pos[0][0], pos[-1][0]) or len(heads[p[0]]) != 1 or len(tails[p[0]]) != 1 for p in middle):
            continue
        fwd[(b['fork'], b['weak'])].append(b)
        rev[b['merge'] ^ 1].append(b)
        b['carry_eligible'] = True
    return fwd, rev


def carry(states, fwd, rev, vlen, where=None, heads=None, tails=None, spans=None, lens=None, trace=None):
    """rule 6 on a read's landmark states. A stretch that leaves a bubble's fork by its popped (weaker) branch and
    reaches the same bubble's merge within BULGE_REACH bp of landmarks between them, holding neither anchor (either
    strand), is a candidate to be replaced by fork + heavier branch + merge; read the other way (merge^1, ..., weak^1,
    fork^1: the same landmarks between), by the reverse. All candidates of the read are found first; one whose stretch
    holds a landmark on a junction of the final graph (ways in and out, more than one on some side), or whose own
    rule-5 walk passes one (a landmark dropout filled in between observed ones), is dropped (replacing it would delete a
    passage the read made; a dead-end stub left by a popped branch is none); of the
    rest, one nested in
    another is dropped (the outer bubble's weaker branch holds it), two that cross (overlap beyond a shared end, neither
    holding the other) are both dropped, and so are two on the same stretch: the choice does not depend on the
    direction of reading.
    Anything else is left as it is."""
    n, cands = len(states), []
    for i in range(n - 1):
        for b in fwd.get((states[i], states[i + 1]), ()):
            anchors = {b['fork'], b['fork'] ^ 1, b['merge'], b['merge'] ^ 1}
            bp, j = 0, i + 1
            while j < n and states[j] not in anchors and bp <= BULGE_REACH:
                bp += vlen[states[j] >> 1]
                j += 1
            if j < n and states[j] == b['merge'] and bp <= BULGE_REACH:
                cands.append((i, j, [states[i]] + b['heavy'] + [states[j]], b, '+'))
    for i in range(n - 1):
        for b in rev.get(states[i], ()):
            anchors = {b['fork'], b['fork'] ^ 1, b['merge'], b['merge'] ^ 1}
            exit_at = lambda j: states[j] == b['weak'] ^ 1 and states[j + 1] == b['fork'] ^ 1
            bp, j = 0, i + 1
            if b['weak'] == b['merge']:                      # a weaker branch of no landmark of its own
                j = i
            while j + 1 < n and not exit_at(j) and states[j] not in anchors and bp <= BULGE_REACH:
                bp += vlen[states[j] >> 1]
                j += 1
            inner = bp + (vlen[states[j] >> 1] if j > i else 0)
            if j + 1 < n and exit_at(j) and inner <= BULGE_REACH:
                cands.append((i, j + 1, [states[i]] + [x ^ 1 for x in reversed(b['heavy'])] + [states[j + 1]], b, '-'))
    def junction(i):                                     # ways in and out, more than one on some side: a passage
        h, t = len(heads[i]), len(tails[i])
        return h and t and (h > 1 or t > 1)
    def safe(c):                                         # replacing must not delete an observation of a junction:
        if where is None:                                # neither a landmark on one, nor one rule 5 fills in between
            return True
        if any(x in where and junction(where[x][0]) for x in states[c[0] + 1:c[1]]):
            return False
        if spans is None:
            return True
        walk = [m for m in read_path(states[c[0]:c[1] + 1], where, spans, heads, tails, lens) if m is not None]
        return not any(junction(m[0]) for m in walk[1:-1])
    cands = [c for c in cands if safe(c)]
    inside = lambda c, d: d[0] <= c[0] and c[1] <= d[1] and (d[0], d[1]) != (c[0], c[1])   # c nested in d
    cross = lambda c, d: d[0] < c[1] and c[0] < d[1] and not inside(c, d) and not inside(d, c)
    keep = [c for c in cands if not any(d is not c and (inside(c, d) or cross(c, d)) for d in cands)]
    if not keep:
        return list(states)
    out, pos = [], 0
    for i, j, rep, bubble, direction in sorted(keep, key=lambda c: c[:3]):
        if trace is not None:
            trace.append(dict(event_id=bubble.get('event_id', 'unknown'), direction=direction,
                              start=i, end=j + 1, changed=int(states[i:j + 1] != rep)))
        if i >= pos:
            out.extend(states[pos:i])
            out.extend(rep)
        else:                                            # starts on the previous stretch's last state (merge = fork)
            out.extend(rep[1:])
        pos = j + 1
    out.extend(states[pos:])
    return out


def read_state_paths(build, ust):
    """Read observed paths; one nonempty, unique ID per record, as required by the native builder."""
    seen = set()
    path = os.path.join(build, 'read_paths.tsv')
    for r in csv.DictReader(open(path), delimiter='\t', quoting=csv.QUOTE_NONE):
        read = r['read']
        if not read or not read.strip():
            raise SystemExit(f'empty read ID in {path}; read IDs must be nonempty and unique')
        if read in seen:
            raise SystemExit(f'duplicate read ID: {read} in {path}; rebuild from reads with unique IDs')
        seen.add(read)
        if r['path'] == '.':
            yield read, []
            continue
        states = []
        for run in r['path'].split(';'):
            head, ranges = run.split(':')
            uid, d = head[:-1], head[-1]
            for rg in ranges.split(','):
                a, b = map(int, rg.split('-'))
                step = 1 if b >= a else -1
                for rank in range(a, b + step, step):
                    st = ust[uid][rank]
                    states.append(st ^ 1 if d == '-' else st)
        yield read, states


def run(build, audit=False):
    """Graph stage: returns nodes (lists of states), lens, heads, tails, label, counts, and read node paths."""
    ust, vlen, arcs = load(build)
    meta = os.path.join(build, 'build.json')
    min_reads = json.load(open(meta)).get('min_count', MIN_READS) if os.path.exists(meta) else MIN_READS
    topo = [a for a in arcs if a['reads'] >= min_reads]
    g = Graph(topo)
    skips = skip_arcs(g, topo)
    for a in skips:
        g.remove(a['s'], a['t'])
    states = sorted((v << 1) | o for v in vlen for o in (0, 1))        # every vertex, both orientations
    bubbles = []
    nodes, where, lens, heads, tails, label, counts = simplify(g, states, vlen, bubbles)
    fwd, rev = carry_index(bubbles, where, g, heads, tails)
    counts['arcs'] = len(arcs); counts['topology_arcs'] = len(topo); counts['skip_arcs'] = len(skips)
    strong = [b for b in bubbles if b['weak_reads'] >= 50]
    counts['bubble_loci_high_support'] = len({min(b['fork'], b['fork'] ^ 1) for b in strong
                                              if b['weak_reads'] >= 0.2 * b['major_reads']})
    counts['bubble_max_share'] = round(max((b['weak_reads'] / b['major_reads'] for b in strong), default=0), 3)
    spans = state_spans(g, nodes, vlen)
    reads, carries = {}, []
    for read, sts in read_state_paths(build, ust):
        trace = [] if audit else None
        reads[read] = read_path(carry(sts, fwd, rev, vlen, where, heads, tails, spans, lens, trace), where, spans, heads, tails, lens)
        if audit:
            carries.extend(dict(t, read=read) for t in trace)
    if audit:
        count, changed, supporting = collections.Counter(), collections.Counter(), collections.defaultdict(set)
        for t in carries:
            count[t['event_id']] += 1; changed[t['event_id']] += t['changed']; supporting[t['event_id']].add(t['read'])
        for b in bubbles:
            b.update(carry_reads=len(supporting[b['event_id']]), carry_spans=count[b['event_id']], changed_spans=changed[b['event_id']])
    return dict(g=g, nodes=nodes, where=where, lens=lens, heads=heads, tails=tails, label=label,
                counts=counts, reads=reads, vlen=vlen, ust=ust, bubbles=bubbles, carries=carries)


BUBBLE_FIELDS = ['event_id', 'fork', 'weak', 'merge', 'weak_arc', 'major_arc', 'weak_reads', 'major_reads',
                 'weak_reach_bp', 'major_reach_bp', 'weak_span_bp', 'major_span_bp', 'weak_path', 'major_path', 'carry_eligible',
                 'carry_reads', 'carry_spans', 'changed_spans']
CARRY_FIELDS = ['event_id', 'read', 'direction', 'start', 'end', 'changed']


def write_bubble_audit(result, out):
    """Write the same deterministic event/actual-carry tables as native --lossless (requires audit=True)."""
    with open(os.path.join(out, 'bubble_events.tsv'), 'w') as f:
        w = csv.DictWriter(f, fieldnames=BUBBLE_FIELDS, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
        w.writeheader()
        for b in result['bubbles']:
            row = {k: b[k] for k in BUBBLE_FIELDS}
            for k in ['weak_path', 'major_path']:
                row[k] = ','.join(map(str, row[k]))
            row['carry_eligible'] = int(row['carry_eligible'])
            w.writerow(row)
    with open(os.path.join(out, 'bubble_carries.tsv'), 'w') as f:
        w = csv.DictWriter(f, fieldnames=CARRY_FIELDS, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
        w.writeheader(); w.writerows(result['carries'])


if __name__ == '__main__':
    import json, sys
    res = run(sys.argv[1], audit=True)
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    write_bubble_audit(res, out)
    with open(os.path.join(out, 'node_states.tsv'), 'w') as f:
        f.write('node\tlength\tstates\n')
        for i, p in enumerate(res['nodes']):
            f.write(f'u{i}\t{res["lens"][i]}\t{",".join(map(str, p))}\n')
    with open(os.path.join(out, 'read_nodes.tsv'), 'w') as f:
        f.write('read\tpath\n')
        for r, p in res['reads'].items():
            f.write(f'{r}\t{",".join("|" if m is None else f"u{m[0]}{m[1]}" for m in p).replace(",|,", "|") or "."}\n')
    json.dump(dict(res['counts']), open(os.path.join(out, 'summary.json'), 'w'), indent=1)
    print(json.dumps(dict(res['counts'])), 'nodes', len(res['nodes']),
          'junctions', sum(1 for h, t in zip(res['heads'], res['tails']) if len(h) >= 2 and len(t) >= 2))
