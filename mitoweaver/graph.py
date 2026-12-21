"""The lossless UFG written by `mw-build --lossless` (directory <build>/lossless/).

Nodes are chains of landmark states; `read_nodes.tsv` holds every read's node path with landmark
dropouts already filled; '|' marks where the read does not continue through the graph (a jump from the
middle of a node, e.g. a chimeric join): loaded as None. Oriented node = (name, '+'|'-'); a link (a, ao) -> (b, bo) implies
(b, flip(bo)) -> (a, flip(ao)).
"""
import collections
import csv
import os

FLIP = {'+': '-', '-': '+'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s):
    return s.translate(COMP)[::-1]


def flip(m):
    return (m[0], FLIP[m[1]])


def spell(pieces, overlaps, circular=False):
    """sequence of consecutive pieces, piece i overlapping piece i + 1 by overlaps[i] (for a circle the last
    overlap closes it). By position, not concatenation: a piece shorter than its overlap (a short palindromic
    node linked to its own reverse, case N m188: 105 bp, overlap 107) lies inside what is already spelled,
    and the next piece overlaps it, not the end of the text."""
    s, end = pieces[0], len(pieces[0])
    for p, ov in zip(pieces[1:], overlaps):
        start = end - ov
        end = start + len(p)
        if end > len(s):
            s += p[len(s) - start:]
    return s[:end - overlaps[-1]] if circular else s


class UFG:
    def __init__(self, seq, links, visits=None):
        self.seq = seq                                        # name -> sequence
        self.visits = visits or {}
        self.links = {}                                       # ((a,ao),(b,bo)) -> dict(ov, reads, **tags)
        self.succ = collections.defaultdict(set)
        for (x, y), info in links.items():
            self.add_link(x, y, info)

    def add_link(self, x, y, info):
        self.links[(x, y)] = info
        self.links[(flip(y), flip(x))] = info
        self.succ[x].add(y)
        self.succ[flip(y)].add(flip(x))

    def pred(self, m):
        return {flip(x) for x in self.succ[flip(m)]}

    def oriented(self, m):
        return self.seq[m[0]] if m[1] == '+' else rc(self.seq[m[0]])

    def length(self, name):
        return len(self.seq[name])

    def ends(self, name):
        """neighbour sets at the head ('H': entering '+') and tail ('T': leaving '+')."""
        return {'H': self.pred((name, '+')), 'T': self.succ[(name, '+')]}

    def write_gfa(self, path, node_tags=None, link_tag='RC'):
        node_tags = node_tags or {}
        with open(path, 'w') as f:
            f.write('H\tVN:Z:1.0\n')
            for n in sorted(self.seq, key=lambda x: int(x[1:])):
                extra = ''.join(f'\t{t}' for t in node_tags.get(n, []))
                f.write(f'S\t{n}\t{self.seq[n]}\tLN:i:{len(self.seq[n])}{extra}\n')
            done = set()
            for (x, y), info in sorted(self.links.items()):
                if (flip(y), flip(x)) in done:
                    continue
                done.add((x, y))
                f.write(f'L\t{x[0]}\t{x[1]}\t{y[0]}\t{y[1]}\t{info["ov"]}M\t{link_tag}:i:{info["reads"]}\n')


def read_gfa(path, link_tag=None):
    seq, links, tags = {}, {}, {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S':
            seq[f[1]] = f[2]
            tags[f[1]] = {t[:2]: t[5:] for t in f[3:]}
        elif f[0] == 'L':
            t = {x[:2]: int(x[5:]) for x in f[6:] if x[3] == 'i'}
            reads = t.get(link_tag) if link_tag else next(iter(t.values()), 0)
            links[((f[1], f[2]), (f[3], f[4]))] = dict(ov=int(f[5][:-1]), reads=reads, tags=t)
    return seq, links, tags


def load(build):
    """UFG + read node paths from a native lossless build."""
    d = os.path.join(build, 'lossless')
    seq, links, tags = read_gfa(os.path.join(d, 'graph.gfa'), link_tag='RC')
    visits = {n: int(t.get('RV', 0)) for n, t in tags.items()}
    g = UFG(seq, links, visits)
    paths = {}
    path = os.path.join(d, 'read_nodes.tsv')
    with open(path) as f:
        for row in csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE):
            r, p = row['read'], row['path']
            if not r or not r.strip():
                raise SystemExit(f'empty read ID in {path}; read IDs must be nonempty and unique')
            if r in paths:
                raise SystemExit(f'duplicate read ID: {r} in {path}; rebuild from reads with unique IDs')
            paths[r] = [] if p == '.' else [None if x == '|' else (x[:-1], x[-1])
                                             for x in p.replace('|', ',|,').split(',')]
    return g, paths


def read_lengths(fasta):
    from .tools import open_text
    L, n, cur = {}, None, 0
    for line in open_text(fasta):
        if line.startswith('>'):
            if n is not None:
                L[n] = cur
            n, cur = line[1:].split()[0], 0
        else:
            cur += len(line.strip())
    if n is not None:
        L[n] = cur
    return L


def path_coverage(g, paths, mean_read_len, reads=None):
    """reads visiting each node, normalised for node length (a read overlaps a node of length Ln with
    probability ~ (Ln + Lr)); returned in per-copy units (length-weighted median of nodes >= 5 kb = 1)."""
    visits = collections.Counter()
    for r, p in paths.items():
        if reads is not None and r not in reads:
            continue
        for n in {m[0] for m in p if m}:
            visits[n] += 1
    raw = {n: visits[n] * mean_read_len / (g.length(n) + mean_read_len) for n in g.seq}
    big = sorted((raw[n], g.length(n)) for n in g.seq if g.length(n) >= 5000)
    tot, acc, level = sum(l for _, l in big), 0, None
    for c, l in big:
        acc += l
        if 2 * acc >= tot:
            level = c
            break
    level = level or (max(raw.values()) if raw else 1.0)
    return {n: raw[n] / level for n in g.seq}, level, visits
