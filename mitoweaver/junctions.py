"""Junctions of the mt layer, counted per read. Topology only: coverage never decides a junction.

Structural link : a link carried by >= 3 mt reads and >= MINOR of the reads at both of its node ends. Rarer links
                  (rare junctions) are counted in every table and listed, they do not shape the regions. Both
                  ends, not either (v1.9.9): a node of a few reads between two major ends took 100 % of its own
                  thin end and made both major ends look forked (case N: 57 such links of 3-6 reads, 0.1-0.3 %
                  of the major end). A share, not a count, keeps the backbone the same at any depth; the 3-read
                  floor matters only where an end has < 150 reads.
Chain           : nodes joined end to end where both facing ends have exactly one structural neighbour.
                  A chain whose two outer ends both branch (>= 2 structural neighbours) is a repeat (the
                  owner's junction: >= 2 in x >= 2 out). A chain branching at one outer end only is a Y: its
                  other end (the stem) runs into a branching end elsewhere, i.e. some copies of a repeat
                  continue further than others (nested repeat).
Repeat region   : repeats and Y chains spanned by >= MIN_SPAN mt reads, joined through
                  structural links. Ports are all links leaving it. A read votes once for (port in, port out).
Zero-length     : a junction with no repeat node, the repeat being shorter than the graph resolves (~100 bp at
junction          k = 51; it sits in the link overlaps). Node ends are vertices, links are edges; a connected
                  set that splits into two sides with >= 2 ends on each is such a junction (a repeat node gives
                  1 x n here, never 2 x 2). Every read crossing one of its links votes for that link; ends of
                  repeat-region members are left out (their junction is the region).
Tip / rare      : a chain with one free end (dead end; cannot lie on a circle) / a node with no structural link
                  (carried by rare junctions only). Listed; their links do not shape the regions.
Bubble          : chains between the same two node ends (alleles of one stretch); the one with the most reads
                  stays structural, the others are listed as variants of it.
Long branch     : a Y or repeat chain fewer than MIN_SPAN reads span (tens of kb, longer than the reads), one per
                  forking end: the shares at that end are measured, which copy they pair with at the far end is
                  not. A long repeat is two long branches sharing their stem (v1.9.9; before, it stayed a region
                  whose pairings no read measured, so no circuit could pass it: case N, a 25.6 kb repeat, 1 read).
Branch points   : every node end with >= 2 neighbours; a read votes for the neighbour it takes.
Two counts everywhere: mt reads, all reads.
"""
import collections
from .graph import flip

MINOR = 0.02
MIN_SPAN = 10


def _end_in(m):            # the end by which a read enters oriented node m
    return 'H' if m[1] == '+' else 'T'


def _end_out(m):           # the end by which a read leaves oriented node m
    return 'T' if m[1] == '+' else 'H'


def _other(e):
    return (e[0], 'T' if e[1] == 'H' else 'H')


def link_neighbours(g):
    """node end -> {neighbour end: reads} from the link read counts stored on the graph (GFA EC tag)."""
    nb = collections.defaultdict(dict)
    for (x, y), info in g.links.items():
        e1, e2 = (x[0], _end_out(x)), (y[0], _end_in(y))
        nb[e1][e2] = info.get('reads') or 0; nb[e2][e1] = info.get('reads') or 0
    return nb


def _walk(g, snb):
    """chains: nodes joined end to end where both facing ends have exactly one structural neighbour"""
    deg = lambda e: len(snb[e])
    used, out = set(), []
    for n in sorted(g.seq, key=lambda x: int(x[1:])):
        if n in used:
            continue
        e, seen = (n, 'H'), {n}
        while deg(e) == 1:                                  # back up to the chain's first node
            (o,) = snb[e]
            if deg(o) != 1 or o[0] in seen:
                break
            seen.add(o[0]); e = _other(o)
        first, nodes = e, []
        while True:
            nodes.append((e[0], '+' if e[1] == 'H' else '-')); used.add(e[0])
            x = _other(e)
            if deg(x) != 1:
                break
            (o,) = snb[x]
            if deg(o) != 1 or o[0] in used:
                break
            e = o
        out.append(dict(nodes=nodes, a=first, b=_other(e), bp=sum(g.length(m[0]) for m in nodes)))
    return out


def chains(g, nb):
    """structural neighbours and chains from per-end neighbour read counts, after two clean-ups that are about
    sequence, not arrangement (repeated until neither applies; both stay counted in every table):
      rare    a node with no structural link at all: carried by rare junctions only (case N: 29 nodes of 60-1,000
              bp and 3-20 reads between major nodes).
      tip     a chain with one free outer end (no structural neighbour) cannot lie on a circle; its links stop
              counting as structure, so the end it hangs from is not taken for a fork (case N: five 73-126 bp
              dead ends had been reported as long branches and had made their neighbours look like repeats).
      bubble  chains running between the same two node ends of two different chains are alleles of one stretch
              when those ends meet nothing else and at least one of the two flank chains does not branch at its
              other end: a circle passes that flank once, so it carries one allele. (When both flanks branch
              at both ends they are repeats and the chains are arcs between them, all on the master circle.)
              Alleles are a heteroplasmic indel or substitution cluster, not a junction (between the two ends of
              one chain they are the arcs of a direct repeat, A-R-B-R, and stay). The allele with the most reads
              stays structural, the others become kind 'bubble' (case N: a 94 bp allele of 16 reads next to a
              588 bp one of 1,709 had turned the 11.9 kb single-copy flank into a 'repeat', the other a Y).
    """
    tot = {e: sum(v.values()) for e, v in nb.items()}
    snb = collections.defaultdict(set)
    for e1, v in nb.items():
        for e2, n in v.items():
            if n >= 3 and n >= MINOR * max(tot[e1], tot[e2]):
                snb[e1].add(e2)
    deg = lambda e: len(snb[e])
    cut = {n: 'rare' for n in g.seq if not snb[(n, 'H')] and not snb[(n, 'T')]}   # carried by rare junctions only
    major_of = {}                                        # minor allele's first node -> the major allele's nodes
    def drop(c, kind):
        for m in c['nodes']:
            cut[m[0]] = kind
        for e in (c['a'], c['b']):
            for o in list(snb[e]):
                snb[o].discard(e)
            snb[e].clear()
    while True:
        out = _walk(g, snb)
        dead = [c for c in out if (deg(c['a']) == 0) != (deg(c['b']) == 0) and c['nodes'][0][0] not in cut]
        for c in dead:
            drop(c, 'tip')
        chain_of = {m[0]: i for i, c in enumerate(out) for m in c['nodes']}
        def far(e):                                      # the other outer end of the chain that ends at e
            c = out[chain_of[e[0]]]
            return c['b'] if e == c['a'] else c['a']
        alleles = collections.defaultdict(list)
        for c in out:
            if c not in dead and deg(c['a']) == 1 and deg(c['b']) == 1:
                (x,), (y,) = snb[c['a']], snb[c['b']]
                if chain_of[x[0]] != chain_of[y[0]]:        # both ends of one chain: that chain is a repeat
                    alleles[frozenset([x, y])].append(c)
        minor = []
        for xy, cs in alleles.items():
            if len(cs) >= 2 and all(deg(e) == len(cs) for e in xy) and any(deg(far(e)) == 1 for e in xy):
                reads = lambda c: min(nb[c['a']].get(next(iter(snb[c['a']])), 0), nb[c['b']].get(next(iter(snb[c['b']])), 0))
                cs = sorted(cs, key=lambda c: (-reads(c), c['nodes'][0][0]))
                minor += cs[1:]
                for c in cs[1:]:
                    major_of[c['nodes'][0][0]] = cs[0]['nodes']
        for c in minor:
            drop(c, 'bubble')
        if not dead and not minor:
            break
    for c in out:
        a, b = c['a'], c['b']
        if c['nodes'][0][0] in major_of:
            c['major'] = major_of[c['nodes'][0][0]]
        c['kind'] = cut.get(c['nodes'][0][0]) or ('rare' if deg(a) == 0 and deg(b) == 0 else
                                                   'tip' if deg(a) == 0 or deg(b) == 0 else
                                                   'repeat' if deg(a) >= 2 and deg(b) >= 2 else
                                                   'Y' if deg(a) >= 2 or deg(b) >= 2 else 'unique')
    return snb, out


def structure(g, paths, mt_reads):
    """Structural neighbours of every node end, chains, and how many mt reads span each chain."""
    lr = collections.defaultdict(set)
    for r, p in paths.items():
        if r not in mt_reads:
            continue
        for a, b in zip(p, p[1:]):
            if (a, b) in g.links:
                lr[frozenset([(a[0], _end_out(a)), (b[0], _end_in(b))])].add(r.rsplit('#', 1)[0])
    nb = collections.defaultdict(dict)                      # node end -> {neighbour end: mt reads}
    for (x, y) in g.links:
        e1, e2 = (x[0], _end_out(x)), (y[0], _end_in(y))
        n = len(lr[frozenset([e1, e2])])
        nb[e1][e2] = n; nb[e2][e1] = n
    snb, chs = chains(g, nb)
    # reads spanning a chain: enter at one outer end, leave at the other
    idx = {}
    for i, c in enumerate(chs):
        for m in c['nodes']:
            idx[m[0]] = i
    span = collections.defaultdict(set)
    for r, p in paths.items():
        if r not in mt_reads:
            continue
        x = 0
        while x < len(p):
            i = idx.get(p[x][0]); y = x
            while y + 1 < len(p) and idx.get(p[y + 1][0]) == i:
                y += 1
            if x > 0 and y + 1 < len(p) and y - x + 1 == len(chs[i]['nodes']):
                span[i].add(r.rsplit('#', 1)[0])
            x = y + 1
    for i, c in enumerate(chs):
        c['span'] = len(span[i])
    return nb, snb, chs


def repeat_regions(g, paths, mt_reads):
    nb, snb, chains = structure(g, paths, mt_reads)
    of = {m[0]: i for i, c in enumerate(chains) for m in c['nodes']}
    inside = {i for i, c in enumerate(chains) if c['kind'] in ('repeat', 'Y') and c['span'] >= MIN_SPAN}
    parent = {i: i for i in inside}
    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]; u = parent[u]
        return u
    for i in inside:
        for e in (chains[i]['a'], chains[i]['b']):
            for o in snb[e]:
                j = of[o[0]]
                if j in inside:
                    parent[find(i)] = find(j)
    comp = collections.defaultdict(set)
    for i in inside:
        comp[find(i)].add(i)
    regions = []
    for cs in comp.values():
        members = {m[0] for i in cs for m in chains[i]['nodes']}
        ports = set()
        for n in members:
            for e in 'HT':
                for (m, em) in nb[(n, e)]:
                    if m not in members:
                        ports.add((n, e, m, em))
        if len({(m, em) for _, _, m, em in ports}) < 3:
            continue
        regions.append(dict(members=sorted(members, key=lambda x: int(x[1:])), ports=ports,
                            bp=sum(g.length(n) for n in members)))
    regions.sort(key=lambda r: -r['bp'])
    for i, r in enumerate(regions):
        r['id'] = f'R{i + 1}'
    member_of = {n: r['id'] for r in regions for n in r['members']}
    long_branches = []
    for i, c in enumerate(chains):
        if c['kind'] not in ('repeat', 'Y') or i in inside:
            continue
        for fork, stem in ((c['a'], c['b']), (c['b'], c['a'])):     # a long repeat forks at both ends
            if len(snb[fork]) < 2:
                continue
            long_branches.append(dict(nodes=c['nodes'], bp=c['bp'], span=c['span'], fork=fork, stem=stem, kind=c['kind'],
                                      shares=sorted(((o, nb[fork][o]) for o in nb[fork]), key=lambda x: -x[1]),
                                      stem_into=[(o, member_of.get(o[0], '.')) for o in sorted(snb[stem])]))
    long_branches.sort(key=lambda b: (-b['bp'], b['fork']))
    for i, b in enumerate(long_branches):
        b['id'] = f'L{i + 1}'
    tips = sorted((dict(nodes=c['nodes'], bp=c['bp'], kind=c['kind'],
                        attached=sorted(o for e in (c['a'], c['b']) for o in nb[e] if nb[e][o] > 0))
                   for c in chains if c['kind'] in ('tip', 'rare')), key=lambda t: -t['bp'])
    for i, t in enumerate(x for x in tips if x['kind'] == 'tip'):
        t['id'] = f'T{i + 1}'
    for i, t in enumerate(x for x in tips if x['kind'] == 'rare'):
        t['id'] = f'N{i + 1}'
    variants = []
    for c in chains:
        if c['kind'] == 'bubble':
            ends = [o for e in (c['a'], c['b']) for o in nb[e] if nb[e][o] > 0]
            variants.append(dict(nodes=c['nodes'], bp=c['bp'], between=sorted(ends), major=c.get('major', []),
                                 reads=min((nb[e][o] for e in (c['a'], c['b']) for o in nb[e] if nb[e][o] > 0), default=0)))
    variants.sort(key=lambda v: (v['between'], -v['reads']))
    for i, v in enumerate(variants):
        v['id'] = f'V{i + 1}'
    rare_links = []
    for e1, v in nb.items():
        for e2, n in v.items():
            if n >= 3 and e2 not in snb[e1] and (e1, e2) < (e2, e1) and \
                    chains[of[e1[0]]]['kind'] not in ('rare', 'tip', 'bubble') and chains[of[e2[0]]]['kind'] not in ('rare', 'tip', 'bubble'):
                tot1, tot2 = sum(nb[e1].values()), sum(nb[e2].values())
                rare_links.append(dict(ends=(e1, e2), reads=n, share_a=n / tot1, share_b=n / tot2))
    rare_links.sort(key=lambda r: (-r['reads'], r['ends']))
    for i, r in enumerate(rare_links):
        r['id'] = f'J{i + 1}'
    return regions, long_branches, tips, variants, rare_links


def region_walks(g, regions, paths, mt_reads):
    member_of = {n: r['id'] for r in regions for n in r['members']}
    port_of = collections.defaultdict(list)
    for r in regions:
        for (n, e, m, em) in r['ports']:
            port_of[(m, em)].append((r['id'], n, e))
    walks = collections.defaultdict(lambda: collections.defaultdict(lambda: [set(), set()]))
    for read, p in paths.items():
        is_mt = read in mt_reads
        rd = read.rsplit('#', 1)[0]                        # one vote per read, even when split in pieces
        def vote(rid, pin, pout):
            key = tuple(sorted([pin, pout]))
            walks[rid][key][0].add(rd)
            if is_mt:
                walks[rid][key][1].add(rd)
        for x in range(len(p) - 1):                       # dropout bypass between two ports of one region
            a, b = p[x], p[x + 1]
            if a[0] in member_of or b[0] in member_of:
                continue
            ra = {rid: (n, e) for rid, n, e in port_of.get((a[0], _end_out(a)), [])}
            rb = {rid: (n, e) for rid, n, e in port_of.get((b[0], _end_in(b)), [])}
            for rid in set(ra) & set(rb):
                if (a, b) in g.links:
                    continue
                vote(rid, (ra[rid][0], ra[rid][1], a[0], _end_out(a)), (rb[rid][0], rb[rid][1], b[0], _end_in(b)))
        x = 0
        while x < len(p):
            rid = member_of.get(p[x][0])
            if rid is None:
                x += 1; continue
            y = x
            while y + 1 < len(p) and member_of.get(p[y + 1][0]) == rid:
                y += 1
            if x > 0 and y + 1 < len(p):
                a, b, q, s = p[x - 1], p[x], p[y], p[y + 1]
                vote(rid, (b[0], _end_in(b), a[0], _end_out(a)), (q[0], _end_out(q), s[0], _end_in(s)))
            x = y + 1
    return walks


def zero_length(g, paths, mt_reads, regions):
    """[{id, ends, pairs {(end_a, end_b): [all reads, mt reads]}}] for junctions without a repeat node."""
    members = {n for r in regions for n in r['members']}
    adj = structure(g, paths, mt_reads)[1]              # structural links only: a 0.3 % link made library A's Z1
    adj = collections.defaultdict(set, {e: set(v) for e, v in adj.items() if v})
    seen, out = set(), []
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
        a = [e for e in side if side[e] == 0]; b = [e for e in side if side[e] == 1]
        if ok and len(a) >= 2 and len(b) >= 2 and not any(e[0] in members for e in side):
            out.append(set(side))
    counts = collections.defaultdict(lambda: [set(), set()])
    for r, p in paths.items():
        rd = r.rsplit('#', 1)[0]
        for x, y in zip(p, p[1:]):
            if (x, y) in g.links:
                k = frozenset([(x[0], _end_out(x)), (y[0], _end_in(y))])
                counts[k][0].add(rd)
                if r in mt_reads:
                    counts[k][1].add(rd)
    res = []
    for ends in out:
        pairs = {}
        for e1 in ends:
            for e2 in adj[e1]:
                k = tuple(sorted([e1, e2]))
                c = counts[frozenset(k)]
                pairs[k] = [c[0], c[1]]
        res.append(dict(ends=sorted(ends), pairs=pairs, reads=sum(len(v[1]) for v in pairs.values())))
    res.sort(key=lambda z: -z['reads'])
    for i, z in enumerate(res):
        z['id'] = f'Z{i + 1}'
    return res


def region_partial(g, regions, paths, mt_reads):
    """{region: {port name: mt reads that enter through that port and end inside the region}} (possible reads)"""
    member_of = {n: r['id'] for r in regions for n in r['members']}
    out = collections.defaultdict(lambda: collections.defaultdict(set))
    for read, p in paths.items():
        if read not in mt_reads:
            continue
        rd = read.rsplit('#', 1)[0]
        x = 0
        while x < len(p):
            rid = member_of.get(p[x][0])
            if rid is None:
                x += 1; continue
            y = x
            while y + 1 < len(p) and member_of.get(p[y + 1][0]) == rid:
                y += 1
            if x > 0 and y + 1 == len(p):                   # entered, ends inside
                a, b = p[x - 1], p[x]
                out[rid][f'{a[0]}{_end_out(a)}>{b[0]}{_end_in(b)}'].add(rd)
            elif x == 0 and y + 1 < len(p):                 # starts inside, leaves
                q, s_ = p[y], p[y + 1]
                out[rid][f'{s_[0]}{_end_in(s_)}>{q[0]}{_end_out(q)}'].add(rd)
            x = y + 1
    return out


def _end(e):
    return f'{e[0]}{e[1]}'


def _nodes(nodes):
    return ','.join(m[0] + m[1] for m in nodes)


def _kv(**kw):
    return ';'.join(f'{k}={v}' for k, v in kw.items() if v is not None and v != '') or '.'


def _fill_short(g, walk, max_bp=500):
    """a NUMT's mt-node walk skips nodes too short to align (sim6: a 66-bp node at the join no mt molecule has): between
    two walk nodes the graph does not link, the unique path through short nodes (<= max_bp in all) is put back"""
    if g is None or len(walk) < 2:
        return walk
    out = [walk[0]]
    for a, b in zip(walk, walk[1:]):
        if (a, b) not in g.links:
            found, stack = [], [(a, [], 0)]
            while stack and len(found) < 2:
                cur, inner, bp = stack.pop()
                for nxt in g.succ.get(cur, ()):
                    if nxt == b:
                        found.append(inner)
                    elif nxt not in inner and nxt[0] in g.seq and bp + g.length(nxt[0]) <= max_bp and len(inner) < 5:
                        stack.append((nxt, inner + [nxt], bp + g.length(nxt[0])))
            if len(found) == 1:
                out.extend(found[0])
        out.append(b)
    return out


def numt_copies(numts_tsv, regions, zero, long_branches, read_lengths, g=None, nuclear_depth=None):
    """Which pairings the sample's NUMTs copy, and how many reads they can give (an audit; numts.tsv from numt.py).

    A NUMT's mt_nodes walk that enters a repeat region at one port and leaves at another copies that pairing; two
    consecutive nodes of the walk copy a zero-length pairing or a long stem's fork link. Expected reads of one copy:
    the nuclear depth times the share of reads long enough to span the pairing (E[(L - w)+] / E[L], w = the region's
    length, L over the mt reads). Not the reads crossing the NUMT's edges: a NUMT beside a nuclear repeat draws the
    reads of every repeat copy there (case P: 380 edge reads per copy at a nuclear depth of 54). A copy the assembly
    collapses counts once, so the expectation is low there. -> {(unit, frozenset of its two ports): (copies, expected
    reads)}"""
    import csv, os
    if not numts_tsv or not os.path.exists(numts_tsv):
        return {}
    out_ = lambda m: 'T' if m[1] == '+' else 'H'
    in_ = lambda m: 'H' if m[1] == '+' else 'T'
    member_of = {n: r['id'] for r in regions for n in r['members']}
    bp_of = {r['id']: r['bp'] for r in regions}
    zero_of = {frozenset(k): z['id'] for z in zero for k in z['pairs']}
    fork_of = {frozenset([o, b['fork']]): b['id'] for b in long_branches for o, _ in b['shares']}
    L = sorted(read_lengths)
    mean = sum(L) / len(L) if L else 0
    span = lambda w: (sum(max(0, x - w) for x in L) / len(L) / mean) if mean else 0
    res = collections.defaultdict(lambda: [0, 0.0])
    for row in csv.DictReader(open(numts_tsv), delimiter='\t'):
        walk = _fill_short(g, [(t[:-1], t[-1]) for t in row['mt_nodes'].split(',') if t and t != '.'])
        depth = nuclear_depth or 0.0
        seen = set()
        for i in range(len(walk) - 1):
            a, b = walk[i], walk[i + 1]
            ends = frozenset([(a[0], out_(a)), (b[0], in_(b))])
            for key in ((zero_of.get(ends), ends), (fork_of.get(ends), ends)):
                if key[0] and key not in seen:
                    seen.add(key); res[(key[0], frozenset(f'{n}{e}' for n, e in ends))][0] += 1
                    res[(key[0], frozenset(f'{n}{e}' for n, e in ends))][1] += depth * span(0)
            rid = member_of.get(b[0])
            if a[0] in member_of or rid is None:
                continue
            j = i + 1
            while j < len(walk) and member_of.get(walk[j][0]) == rid:
                j += 1
            if j >= len(walk):
                continue
            pa = f'{a[0]}{out_(a)}>{walk[i + 1][0]}{in_(walk[i + 1])}'
            pb = f'{walk[j][0]}{in_(walk[j])}>{walk[j - 1][0]}{out_(walk[j - 1])}'
            key = (rid, frozenset([pa, pb]))
            if key not in seen:
                seen.add(key); res[key][0] += 1; res[key][1] += depth * span(bp_of[rid])
    return {k: (v[0], v[1]) for k, v in res.items()}


def link_reads(g, paths, mt_reads):
    """{frozenset of the two node ends a link joins: mt reads (original ids) that pass it}"""
    out = collections.defaultdict(set)
    for r, p in paths.items():
        if r not in mt_reads:
            continue
        rd = r.rsplit('#', 1)[0]
        for x, y in zip(p, p[1:]):
            if x and y and (x, y) in g.links:
                out[frozenset([(x[0], _end_out(x)), (y[0], _end_in(y))])].add(rd)
    return out


def excl_shares(regions, walks, zero, long_branches, links, typed):
    """{(unit, port_a, port_b): mt share without the reads in typed}, the cells and arithmetic of pairings.tsv
    mt_share_excl_numt_typed (depth sensitivity: the same shares under another nuclear depth's NUMT typing)"""
    out = {}
    def put(unit, cells):
        tot = sum(len(m - typed) for _, m in cells) or 1
        for key, m in cells:
            out[(unit,) + key] = len(m - typed) / tot
    for r in regions:
        put(r['id'], [((f'{pa[2]}{pa[3]}>{pa[0]}{pa[1]}', f'{pb[2]}{pb[3]}>{pb[0]}{pb[1]}'), set(mts))
                      for (pa, pb), (_, mts) in walks[r['id']].items()])
    for z in zero:
        put(z['id'], [((_end(e1), _end(e2)), set(mts)) for (e1, e2), (_, mts) in z['pairs'].items()])
    if links is not None:
        for b in long_branches:
            put(b['id'], [((f"{_end(o)}>{_end(b['fork'])}", '.'), links.get(frozenset([o, b['fork']]), set()))
                          for o, _ in b['shares']])
    return out


def write(out, regions, walks, zero, long_branches, tips, variants, rare_links, totals, numt_typed=frozenset(),
          links=None, numt_cells=None):
    """junctions.tsv (one row per unit) and pairings.tsv (one row per unit and pairing); columns in COLUMNS.md.
    totals: {region id: states.summarise totals} (spanning / rare / partial reads). numt_typed: mt reads carrying a
    NUMT's alleles (numt_sites.py); pairings.tsv gives each share also without them (a scenario, not a bound)."""
    f3 = lambda x: '.' if x is None else f'{x:.3f}'
    with open(out + 'junctions.tsv', 'w') as f:
        f.write('unit\tkind\tbp\tnodes\tports\tspanning_reads\tpartial_reads\tstatus\tdetail\n')
        row = lambda *x: f.write('\t'.join(map(str, x)) + '\n')
        for r in regions:
            t = totals[r['id']]
            ports = ','.join(sorted({f'{m}{em}>{n}{e}' for n, e, m, em in r['ports']}))
            row(r['id'], 'repeat_region', r['bp'], ','.join(r['members']), ports, t['definite_reads'], t['possible_reads'],
                'resolved', _kv(rare_reads=t['rare_reads']))
        for z in zero:
            ends = sorted({_end(e) for k in z['pairs'] for e in k})
            row(z['id'], 'zero_length', 0, '.', ','.join(ends), sum(len(v[1]) for v in z['pairs'].values()), '.', 'resolved', '.')
        for b in long_branches:
            row(b['id'], 'long_stem', b['bp'], _nodes(b['nodes']), ','.join(f'{_end(o)}>{_end(b["fork"])}' for o, _ in b['shares']),
                b['span'], '.', 'pairing_not_measured',
                _kv(stem_kind=b['kind'], fork=_end(b['fork']), stem=_end(b['stem']),
                    stem_into=','.join(_end(o) for o, _ in b['stem_into']) or None,
                    fork_depth=f3(b.get('fork_depth')) if b.get('fork_depth') is not None else None,
                    stem_depth=f3(b.get('stem_depth')) if b.get('stem_depth') is not None else None))
        for t in tips:
            row(t['id'], 'tip' if t['kind'] == 'tip' else 'rare_node', t['bp'], _nodes(t['nodes']),
                ','.join(_end(o) for o in t['attached']) or '.', '.', '.', 'off_circle', '.')
        for v in variants:
            row(v['id'], 'variant', v['bp'], _nodes(v['nodes']), ','.join(_end(o) for o in v['between']), v['reads'], '.',
                'minor_allele', _kv(major=_nodes(v['major'])))
        for j in rare_links:
            e1, e2 = j['ends']
            row(j['id'], 'rare_link', 0, '.', f'{_end(e1)},{_end(e2)}', j['reads'], '.', 'below_structural_share',
                _kv(share_a=f3(j['share_a']), share_b=f3(j['share_b'])))
    def cells(rows):
        tot = sum(len(v[1]) for _, v in rows) or 1
        tot_x = sum(len(v[1] - numt_typed) for _, v in rows) or 1
        return tot, tot_x, lambda mts: (f"\t{len(mts & numt_typed)}\t{len(mts - numt_typed)}\t"
                                        f"{len(mts - numt_typed) / tot_x:.3f}")
    with open(out + 'pairings.tsv', 'w') as f:
        f.write('unit\tport_a\tport_b\tmt_reads\tall_reads\tmt_share\tnumt_typed_reads\tmt_reads_excl_numt_typed'
                '\tmt_share_excl_numt_typed\tnumt_copies\texpected_numt_reads\n')
        nc = numt_cells or {}
        def copies(unit, a, b):
            c, e = nc.get((unit, frozenset([a, b])), (0, 0.0))
            return f'\t{c}\t{e:.1f}'
        for r in regions:
            rows = sorted(walks[r['id']].items(), key=lambda kv: (-len(kv[1][1]), kv[0]))
            tot, _, extra = cells(rows)
            for (pa, pb), (alls, mts) in rows:
                a_, b_ = f'{pa[2]}{pa[3]}>{pa[0]}{pa[1]}', f'{pb[2]}{pb[3]}>{pb[0]}{pb[1]}'
                f.write(f"{r['id']}\t{a_}\t{b_}\t{len(mts)}\t{len(alls)}\t{len(mts) / tot:.3f}{extra(mts)}{copies(r['id'], a_, b_)}\n")
        for z in zero:
            rows = sorted(z['pairs'].items(), key=lambda kv: (-len(kv[1][1]), kv[0]))
            tot, _, extra = cells(rows)
            for (e1, e2), (alls, mts) in rows:
                f.write(f"{z['id']}\t{_end(e1)}\t{_end(e2)}\t{len(mts)}\t{len(alls)}\t{len(mts) / tot:.3f}{extra(set(mts))}"
                        f"{copies(z['id'], _end(e1), _end(e2))}\n")
        for b in long_branches:
            tot = sum(n for _, n in b['shares']) or 1
            sets = {o: links.get(frozenset([o, b['fork']]), set()) for o, _ in b['shares']} if links is not None else None
            tot_x = sum(len(v - numt_typed) for v in sets.values()) or 1 if sets is not None else None
            for o, n in b['shares']:
                extra = (f"\t{len(sets[o] & numt_typed)}\t{len(sets[o] - numt_typed)}\t{len(sets[o] - numt_typed) / tot_x:.3f}"
                         if sets is not None else '\t.\t.\t.')
                f.write(f"{b['id']}\t{_end(o)}>{_end(b['fork'])}\t.\t{n}\t.\t{n / tot:.3f}{extra}"
                        f"{copies(b['id'], _end(o), _end(b['fork']))}\n")
