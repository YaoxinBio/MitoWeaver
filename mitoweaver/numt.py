"""NUMTs of the sample's own nuclear assembly, and the organelle contigs mixed into it (an assembly QC and the raw
material for where mt sequence went in the nucleus). Only the sample's own data: its mt graph, its assembly, its reads.

  NUMT locus   stretches of the (eligible) nuclear assembly that align to mt graph nodes (>= MIN_ALN bp, >= MIN_ID),
               merged within MERGE bp. Per locus: length, mt bases, the mt nodes it carries, identity to mt (young
               insertions are close to 100 %), the longest run with no difference from mt, and the reads anchoring it:
               candidate reads whose alignment to the assembly crosses a locus edge with >= FLANK bp on both sides
               (the NUMT and its chromosome are joined on one molecule).
  flags        unanchored: no read crosses either edge (the locus may not be nuclear, or is longer than reads on both
               sides). longest_exact_bp is reported, not flagged: runs of 5-6 kb with no difference from mt occur in
               library A's own, read-confirmed NUMTs (mutations are not uniform), so one sample cannot tell a young NUMT from
               one an assembly let mt sequence overwrite (the public Nipponbare reference: Chr12 NUMT 100 % mt over
               3-10 kb where library B's own assembly and reads carry its mutations); that needs the reads compared base by base.
  organelle contigs   contigs of the whole assembly with >= ORGANELLE of their length aligning to the organelle
               contigs (hifiasm assembles the abundant mt and pt reads too); they are not used as nuclear.
"""
import collections
import os
import re
import subprocess

MIN_ALN, MIN_ID, MERGE, FLANK, ORGANELLE = 500, 0.80, 5000, 1000, 0.5


def _longest_exact(cs):
    return max((int(x) for x in re.findall(r':(\d+)', cs)), default=0)


def annotate(nodes, nuclear_fa, reads_on_nuclear, contigs_tsv, out_tsv, minimap2='minimap2', threads=8, work=None):
    """nodes {name: seq} of the mt graph -> numts.tsv, summary"""
    work = work or os.path.dirname(out_tsv)
    q = os.path.join(work, 'mt_nodes.fa')
    with open(q, 'w') as o:
        for n, s in nodes.items():
            o.write(f'>{n}\n{s}\n')
    hits = collections.defaultdict(list)                 # contig -> [(ts, te, node, strand, matches, alen, exact)]
    out = subprocess.run(f'{minimap2} -t {threads} -cx asm20 --cs --secondary=yes -N 50 {nuclear_fa} {q}',
                         shell=True, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split('\t')
        m, al = int(f[9]), int(f[10])
        if al < MIN_ALN or m / al < MIN_ID:
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith('cs:Z:')), '')
        hits[f[5]].append((int(f[7]), int(f[8]), f[0], f[4], m, al, _longest_exact(cs)))
    anchors = collections.defaultdict(list)             # contig -> [(ts, te, read)]
    if reads_on_nuclear and os.path.exists(reads_on_nuclear):
        for line in open(reads_on_nuclear):
            f = line.rstrip('\n').split('\t')
            if f[0] != 'read':
                anchors[f[1]].append((int(f[2]), int(f[3]), f[0]))
    loci = []
    for c, hs in hits.items():
        hs.sort()
        cur = [hs[0]]
        for h in hs[1:]:
            if h[0] <= max(x[1] for x in cur) + MERGE:
                cur.append(h)
            else:
                loci.append((c, cur)); cur = [h]
        loci.append((c, cur))
    rows = []
    for c, hs in loci:
        s, e = min(h[0] for h in hs), max(h[1] for h in hs)
        mt_bp, last = 0, s
        for a, b, *_ in sorted(hs):
            a = max(a, last)
            if b > a:
                mt_bp += b - a; last = b
        ident = sum(h[4] for h in hs) / sum(h[5] for h in hs)
        exact = max(h[6] for h in hs)
        left = {r for ts, te, r in anchors.get(c, ()) if ts <= s - FLANK and te >= s + FLANK}
        right = {r for ts, te, r in anchors.get(c, ()) if ts <= e - FLANK and te >= e + FLANK}
        seen, walk = set(), []
        for h in sorted(hs):
            k = h[2] + h[3]
            if k not in seen:
                seen.add(k); walk.append(k)
        flags = ['unanchored'] if not left and not right else []
        rows.append(dict(contig=c, start=s, end=e, bp=e - s, mt_bp=mt_bp, identity=ident, longest_exact_bp=exact,
                         mt_nodes=','.join(walk), reads_left=len(left), reads_right=len(right), flags=','.join(flags) or '.'))
    rows.sort(key=lambda r: -r['bp'])
    with open(out_tsv, 'w') as f:
        f.write('numt\tcontig\tstart\tend\tbp\tmt_bp\tidentity\tlongest_exact_bp\tmt_nodes\treads_left_edge'
                '\treads_right_edge\tflags\n')
        for i, r in enumerate(rows):
            r['id'] = f'U{i + 1}'
            f.write(f"U{i + 1}\t{r['contig']}\t{r['start']}\t{r['end']}\t{r['bp']}\t{r['mt_bp']}\t{r['identity']:.4f}\t"
                    f"{r['longest_exact_bp']}\t{r['mt_nodes']}\t{r['reads_left']}\t{r['reads_right']}\t{r['flags']}\n")
    org = []
    if contigs_tsv and os.path.exists(contigs_tsv):
        for line in open(contigs_tsv):
            f = line.rstrip('\n').split('\t')
            if f[0] != 'contig' and float(f[2]) >= ORGANELLE:
                org.append((f[0], int(f[1])))
    return dict(numts=len(rows), numt_bp=sum(r['bp'] for r in rows), numt_mt_bp=sum(r['mt_bp'] for r in rows),
                anchored_both_edges=sum(1 for r in rows if r['reads_left'] and r['reads_right']),
                unanchored=sum(1 for r in rows if 'unanchored' in r['flags']),
                organelle_contigs=len(org), organelle_contig_bp=sum(b for _, b in org))
