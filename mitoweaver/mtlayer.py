"""Split the evidence graph into the mt layer and the nuclear layer by the source of supporting reads.

Evidence graph = every node and link of the lossless UFG (built from all candidate reads).
mt layer       = nodes visited by >= MIN_MT mt reads and links traversed by >= MIN_MT mt reads.
nuclear layer  = remaining nodes / links with nuclear-read support (kept, labelled, not used downstream).
Nothing is deleted from the evidence graph; both counts are written for every element.
"""
import collections
from .graph import UFG, flip, path_coverage, rc, spell

MIN_MT = 3


def link_key(x, y):
    return min((x, y), (flip(y), flip(x)))


def split(g, paths, source, mean_read_len):
    node_n = collections.defaultdict(collections.Counter)
    link_n = collections.defaultdict(collections.Counter)
    nodes_of, links_of, kind = collections.defaultdict(set), collections.defaultdict(set), {}
    for r, p in paths.items():
        read = r.rsplit('#', 1)[0]                    # pieces of one read ('read#0', 'read#1') are one read
        k = source.get(r, source.get(read, 'unclassified'))
        kind[read] = 'mt' if k == 'mt' else ('nuclear' if k.startswith('nuclear') else 'other')
        nodes_of[read].update(m[0] for m in p if m)
        links_of[read].update(link_key(x, y) for x, y in zip(p, p[1:]) if x and y and (x, y) in g.links)
    # each read counts once per node and per link, however often it passes (a tandem repeat walked twice, pieces)
    for read, k in kind.items():
        for n in nodes_of[read]:
            node_n[n][k] += 1
        for key in links_of[read]:
            link_n[key][k] += 1
    mt_nodes = {n for n in g.seq if node_n[n]['mt'] >= MIN_MT}
    mt_links = {}
    for (x, y), info in g.links.items():
        key = link_key(x, y)
        if key != (x, y) or x[0] not in mt_nodes or y[0] not in mt_nodes:
            continue
        if link_n[key]['mt'] >= MIN_MT:
            mt_links[(x, y)] = dict(ov=info['ov'], reads=link_n[key]['mt'], all_reads=sum(link_n[key].values()))
    mt = UFG({n: g.seq[n] for n in mt_nodes}, mt_links)
    mt_reads = {r for r, k in source.items() if k == 'mt'}
    cov, level, _ = path_coverage(mt, {r: [m for m in p if m and m[0] in mt_nodes] for r, p in paths.items()},
                                  mean_read_len, reads=mt_reads)
    nuclear = dict(nodes={n: dict(node_n[n]) for n in g.seq if n not in mt_nodes and node_n[n]['nuclear']},
                   links={f'{x[0]}{x[1]}>{y[0]}{y[1]}': dict(link_n[link_key(x, y)])
                          for (x, y) in g.links if link_key(x, y) == (x, y) and (x, y) not in mt_links
                          and link_n[link_key(x, y)]['nuclear'] >= MIN_MT})
    return mt, cov, level, node_n, link_n, nuclear


def write_oatk_gfa(mt, cov, level, path):
    """Oatk-compatible GFA: S with KC/SC (per-copy coverage * level), L with EC = mt reads."""
    tags = {n: [f'KC:i:{int(cov[n] * level * mt.length(n))}', f'SC:f:{cov[n] * level:.1f}'] for n in mt.seq}
    mt.write_gfa(path, node_tags=tags, link_tag='EC')


def compact(g):
    """Merge 1-out -> 1-in chains of a layer (cuts left by removed branches). Returns the compacted UFG and
    a map old oriented node -> (new node, orientation)."""
    def unique_succ(x):
        s = g.succ[x]
        if len(s) != 1:
            return None
        y = next(iter(s))
        return y if len(g.pred(y)) == 1 and y[0] != x[0] else None
    used, chains = set(), []
    names = sorted(g.seq, key=lambda n: int(n[1:]))
    def chain(start):
        c, x = [start], start
        used.add(start[0])
        while True:
            y = unique_succ(x)
            if y is None or y[0] in used:
                return c
            c.append(y); used.add(y[0]); x = y
    for n in names:                                      # chain starts: no unique predecessor chain into them
        if n in used:
            continue
        for o in '+-':
            x = (n, o)
            p = g.pred(x)
            if len(p) != 1 or unique_succ(next(iter(p))) != x:
                chains.append(chain(x)); break
    for n in names:                                      # pure cycles
        if n not in used:
            chains.append(chain((n, '+')))
    seq, where = {}, {}
    for i, c in enumerate(chains):
        name = f'm{i + 1}'
        seq[name] = spell([g.oriented(x) for x in c], [g.links[(x, y)]['ov'] for x, y in zip(c, c[1:])])
        for x in c:
            where[x] = (name, '+'); where[flip(x)] = (name, '-')
    internal = set()
    for c in chains:
        for x, y in zip(c, c[1:]):
            internal.add((x, y)); internal.add((flip(y), flip(x)))
    links = {}
    for (x, y), info in g.links.items():
        if (x, y) in internal:
            continue                                     # internal to a merged chain (either strand)
        a, b = where[x], where[y]
        key = (a, b)
        if key in links or (flip(b), flip(a)) in links:
            continue
        links[key] = dict(info)
    return UFG(seq, links), where


def remap(paths, where):
    out = {}
    for r, p in paths.items():
        q = []
        for m in p:
            w = where.get(m)
            if w is None:
                if q and q[-1] is not None:
                    q.append(None)
                continue
            if not q or q[-1] != w:
                q.append(w)
        out[r] = q
    return out
