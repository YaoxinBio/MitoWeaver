"""Recruit candidate mt reads from all reads with the sample's own Oatk contigs (permissive).

All reads are mapped once to the sample's mitochondrial + plastid contigs. A read is recruited when at least
MIN_MT_BP of it aligns to the mt contigs and either its mt score is not below its plastid score (score = union
of aligned query bases minus edits, so split alignments across junctions absent from the linear contigs do not
count against a read) or at least MIN_MT_BP of its mt-aligned bases are not covered by any plastid alignment
(mt sequence the plastid cannot explain: e.g. mt joined to plastid-derived sequence the mt contigs lack; the
read's source is then decided by source.classify, not by the score contest). Partial hits are kept on purpose: reads that carry new sequence or new joins only
align in part. Nuclear reads are not removed here (that is source.classify's job).
python -m mitoweaver.recruit --reads ALL.fa[.gz|fq] --mt MITO.fa --pt PLTD.fa --out CANDIDATES.fa
"""
import argparse
import collections
import gzip
import hashlib
import os
import subprocess
import sys

MIN_MT_BP = 1000


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def _records(path):
    with _open(path) as f:
        first = f.readline()
        if not first:
            return
        if first.startswith('@'):
            line = first
            while line:
                name = line[1:].split()[0]; seq = f.readline().strip(); f.readline(); f.readline()
                yield name, seq
                line = f.readline()
        else:
            name, buf = first[1:].split()[0], []
            for line in f:
                if line.startswith('>'):
                    yield name, ''.join(buf)
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
            yield name, ''.join(buf)


def _union(intervals):
    """Sorted, disjoint half-open query intervals; each base occurs once."""
    merged = []
    for x, y in sorted(intervals):
        if y <= x:
            continue
        if merged and x <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(y, merged[-1][1]))
        else:
            merged.append((x, y))
    return merged


def _score(alns):
    """union of aligned query bases minus proportional edits (best alignments first)."""
    cov, s = [], 0.0          # also returns the chosen query intervals
    for qs, qe, nm in sorted(alns, key=lambda a: -(a[1] - a[0] - a[2])):
        new = qe - qs - sum(max(0, min(qe, y) - max(qs, x)) for x, y in cov)
        if new < 100:
            continue
        cov = _union([*cov, (qs, qe)])
        s += new - nm * new / (qe - qs)
    return s, sum(y - x for x, y in cov), cov


def _uncovered(a, b):
    """Number of bases in union(a) minus union(b), without double counting."""
    a, b = _union(a), _union(b)
    n = sum(y - x for x, y in a)
    i = j = 0
    while i < len(a) and j < len(b):
        x, y = a[i]
        u, v = b[j]
        n -= max(0, min(y, v) - max(x, u))
        if y <= v:
            i += 1
        else:
            j += 1
    return n


def recruit(reads, mt_fa, pt_fa, out_fa, minimap2='minimap2', threads=8):
    ref = out_fa + '.organelle_ref.fa'
    with open(ref, 'w') as o:
        for tag, f in (('mt', mt_fa), ('pt', pt_fa)):
            for n, s in _records(f):
                o.write(f'>{tag}|{n}\n{s}\n')
    per = collections.defaultdict(lambda: {'mt': [], 'pt': []})
    p = subprocess.Popen(f'{minimap2} -t {threads} -cx map-hifi -N 5 {ref} {reads}', shell=True,
                         stdout=subprocess.PIPE, stderr=open(out_fa + '.minimap2.log', 'w'), text=True)
    for line in p.stdout:
        f = line.split('\t')
        nm = next(int(x[5:]) for x in f[12:] if x.startswith('NM:i:'))
        per[f[0]][f[5].split('|', 1)[0]].append((int(f[2]), int(f[3]), nm))
    if p.wait():
        raise RuntimeError(f'minimap2 failed ({p.returncode}), see {out_fa}.minimap2.log')
    keep, stats = set(), collections.Counter()
    # organelle bases of the input: bases of each read an mt or plastid alignment covers (a NUMT read contributes only
    # its organelle-like part), to take out of the nuclear depth
    stats['organelle_bases'] = sum(sum(y - x for x, y in _union([(a, b) for a, b, _ in d['mt'] + d['pt']]))
                                   for d in per.values())
    with open(out_fa + '.recruit.tsv', 'w') as t:
        t.write('read\tmt_bp\tmt_score\tpt_bp\tpt_score\tmt_only_bp\trecruited\n')
        for r, d in per.items():
            ms, mb, mi = _score(d['mt']); ps, pb, _ = _score(d['pt'])
            mt_only = _uncovered(mi, [(a, b) for a, b, _ in d['pt']])
            ok = mb >= MIN_MT_BP and (ms >= ps or mt_only >= MIN_MT_BP)
            stats['recruited' if ok else ('plastid' if pb and ps > ms else 'too_little_mt')] += 1
            if ok and ms < ps:
                stats['recruited_mt_beyond_plastid'] += 1
            if ok:
                keep.add(r)
            t.write(f'{r}\t{mb}\t{ms:.0f}\t{pb}\t{ps:.0f}\t{mt_only}\t{int(ok)}\n')
    n, raw_reads, raw_bases, dup = 0, 0, 0, 0
    seen = {}
    with open(out_fa, 'w') as o:
        for name, seq in _records(reads):
            h = hashlib.blake2b(seq.encode(), digest_size=8).digest()
            if '#' in name:                    # 'read#k' names the k-th path piece of a read downstream
                raise ValueError(f'{reads}: read ID {name} contains "#", which MitoWeaver uses to number path pieces')
            if name in seen:                   # a record repeated in the input: one molecule, counted and written once
                if seen[name] != h:
                    raise ValueError(f'{reads}: read ID {name} occurs with two different sequences')
                dup += 1
                continue
            seen[name] = h
            raw_reads += 1; raw_bases += len(seq)
            if name in keep:
                o.write(f'>{name}\n{seq}\n'); n += 1
    stats['written'] = n
    stats['raw_reads'], stats['raw_bases'] = raw_reads, raw_bases        # for the nuclear depth (extend.py)
    stats['raw_duplicate_records'] = dup
    return dict(stats)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reads', required=True); ap.add_argument('--mt', required=True); ap.add_argument('--pt', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--minimap2', default='minimap2')
    a = ap.parse_args()
    print(recruit(a.reads, a.mt, a.pt, a.out, a.minimap2, a.threads))
