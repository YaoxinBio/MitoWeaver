"""The NUMT catalogue of the sample's own nuclear assembly, with read support at both boundaries (0.9.20). This is
the per-sample part of the cohort NUMT pipeline. numts.tsv stays as it is: it is the per-node audit behind the
expected_numt_reads of pairings.tsv. numt_catalogue.tsv is the list to count, compare and place NUMTs with.

  blocks       The whole assembly (-g) is aligned to the sample's own mt (graph nodes + projection) and plastid with
               minimap2 asm20, secondaries kept (-N 100 -p 0.1). Every alignment is cut at indels >= GAP bp: one chain
               can bridge a rearranged NUMT and hide the alignments of the bridged part. Alignments >= BLOCK_MIN bp
               at >= BLOCK_IDT (1 - de) are used, and their pieces >= PIECE_MIN bp are kept.
               Overlapping pieces are resolved base by base: each base keeps the divergence of the best alignment
               covering it, and the divergence is never spread over a merged span.
               An mt base loses its place to a plastid alignment at least as good there: plastid sequence that reached
               the nucleus through the mt (MTPT -> NUPT).
  NUMT         mt stretches within MERGE bp are merged; a NUMT needs >= NUMT_MIN_MT mt bases. Its boundaries are the
               outermost mt-aligned bases. identity_to_mt is 1 - de (de: minimap2's gap-compressed divergence),
               length-weighted over its mt bases.
  contig_class nuclear: >= NUC_MIN_OTHER bp of the contig is not organelle (MitoWeaver's eligible-nuclear rule).
               organelle_contig: shorter, and either >= ORGANELLE_ONLY of it is organelle, or >= ORGANELLE of it
               is organelle and its mt pieces match the sample's mt within ORG_DE (an organelle molecule the
               assembler kept).
               short_nuclear_contig: shorter, but mostly not organelle or clearly diverged (a NUMT on a short contig
               of a fragmented assembly).
               undetermined_contig: would be organelle_contig, but reads cross both NUMT boundaries into non-organelle
               sequence, so it may be a young NUMT on a short contig.
  support      The sample's candidate reads on the whole assembly. A boundary is supported by a read (each read ID
               counted once) whose PRIMARY alignment (mapq >= MAPQ, de <= MAXDE: 1 % HiFi, 5 % corrected CLR) has
               aligned bases over >= ANCHOR_FRACTION of ANCHOR bp on each side of it along the CIGAR, and no indel
               >= GAP bp within ANCHOR bp of it. A read that skips >= half of the NUMT with one deletion is an
               empty-site read and supports neither boundary: de is gap-compressed, so a 1 kb deletion barely moves it.
               reads_whole: one such read aligned over start - ANCHOR .. end + ANCHOR with no indel >= GAP inside.
               depth_*_flank: reads whose alignment covers the point FLANK_DEPTH_AT bp outside each boundary with
               >= ANCHOR bp on both sides. These are candidate reads only, so this is a floor, not the nuclear depth.
               support_class:
                 both: >= 2 reads at each boundary;
                 contig_end_one_side: one boundary within ANCHOR of the contig end, so untestable, and the other
                   supported;
                 one_side;
                 none.
               A contig join that misplaced mt sequence into a nuclear contig has no read across it.
OUT/cohort/ keeps numt_flanks.fa and numt_seq.fa for cohort steps (insertion sites across assemblies, fossil
pairings): up to FLANK unmasked bases per side, organelle bases masked to N. Unlike work/, keep them.
"""
import bisect
import collections
import gzip
import os
import re
import subprocess

from .tools import open_text

GAP, BLOCK_MIN, BLOCK_IDT, PIECE_MIN = 50, 300, 0.80, 100
MERGE, NUMT_MIN_MT, NUC_MIN_OTHER, ORG_DE, ORGANELLE, ORGANELLE_ONLY = 5000, 500, 100000, 0.00005, 0.5, 0.95
FLANK, FLANK_MAXWIN, FLANK_MIN = 20000, 100000, 2000
ANCHOR, ANCHOR_FRACTION, MAPQ, FLANK_DEPTH_AT = 1000, 0.9, 20, 5000
MAXDE = dict(hifi=0.01, clr=0.05)


def _fasta(path, need=None):
    """records of a FASTA file, gzip-compressed or not; need: only these names"""
    name, buf = None, []
    with open_text(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None and (need is None or name in need):
                    yield name, ''.join(buf)
                name, buf = line[1:].split()[0], []
            elif need is None or name in need:
                buf.append(line.strip())
    if name is not None and (need is None or name in need):
        yield name, ''.join(buf)


def _lengths(path):
    """{contig: length} of a FASTA file without keeping the sequences"""
    out, name, n = {}, None, 0
    with open_text(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        out[name] = n
    return out


def pieces(qs, qe, strand, cigar, gap=GAP):
    """query intervals of one alignment cut at insertions / deletions >= gap bp"""
    out, pos, start = [], 0, 0
    for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar):
        n = int(n)
        if op in 'M=X':
            pos += n
        elif op == 'I':
            if n >= gap:
                out.append((start, pos))
                start = pos + n
            pos += n
        elif op == 'D' and n >= gap:
            out.append((start, pos))
            start = pos
    out.append((start, pos))
    return [(qs + a, qs + b) if strand == '+' else (qe - b, qe - a) for a, b in out if b > a]


def best_segments(iv):
    """(start, end, de) intervals -> non-overlapping (start, end, de): every base keeps the lowest de of the intervals
    covering it; neighbouring bases with the same de are one segment (a sweep with a heap: contigs of a contaminated
    graph carry thousands of alignments)"""
    import heapq
    iv = sorted((a, b, d) for a, b, d in iv if b > a)
    cuts = sorted({x for a, b, _ in iv for x in (a, b)})
    out, heap, k = [], [], 0
    for a, b in zip(cuts, cuts[1:]):
        while k < len(iv) and iv[k][0] <= a:
            heapq.heappush(heap, (iv[k][2], iv[k][1]))
            k += 1
        while heap and heap[0][1] <= a:                  # ended before this elementary segment
            heapq.heappop(heap)
        if not heap:
            continue
        d = heap[0][0]
        if out and out[-1][1] == a and out[-1][2] == d:
            out[-1] = (out[-1][0], b, d)
        else:
            out.append((a, b, d))
    return out


def subtract(iv, cuts):
    segs = [iv]
    for x, y in cuts:
        nxt = []
        for a, b in segs:
            if y <= a or x >= b:
                nxt.append((a, b))
                continue
            if x > a:
                nxt.append((a, x))
            if y < b:
                nxt.append((y, b))
        segs = nxt
    return segs


def union_len(iv):
    tot, last = 0, None
    for a, b in sorted(iv):
        a = a if last is None else max(a, last)
        if b > a:
            tot += b - a
            last = b
    return tot


def runs(segs):
    """touching or overlapping (start, end, ...) segments -> [(start, end)] contiguous runs"""
    out = []
    for s in sorted(segs):
        if out and s[0] <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], s[1]))
        else:
            out.append((s[0], s[1]))
    return out


def blocks(paf_lines):
    """organelle PAF (assembly contigs as query; targets mt|... / pt|...) -> {contig: [(start, end, kind, de)]};
    segments carry their own de, and contiguous runs of a kind are >= PIECE_MIN bp"""
    raw = collections.defaultdict(list)
    for line in paf_lines:
        f = line.rstrip('\n').split('\t')
        if len(f) < 12:
            continue
        tags = dict((x[:2], x[5:]) for x in f[12:])
        qs, qe = int(f[2]), int(f[3])
        de = float(tags.get('de', 'nan'))
        if qe - qs < BLOCK_MIN or not 1 - de >= BLOCK_IDT:
            continue
        for a, b in pieces(qs, qe, f[4], tags.get('cg', '')):
            if b - a >= PIECE_MIN:
                raw[f[0]].append((a, b, f[5][:2], de))
    out = collections.defaultdict(list)
    for c, pcs in raw.items():
        pt = best_segments([(x[0], x[1], x[3]) for x in pcs if x[2] == 'pt'])
        mt = []
        for qs, qe, de in best_segments([(x[0], x[1], x[3]) for x in pcs if x[2] == 'mt']):
            mt += [(a0, b0, de) for a0, b0 in subtract((qs, qe), [(x, y) for x, y, d2 in pt if d2 <= de + 0.001])]
        for kind, segs in (('pt', pt), ('mt', mt)):
            keep = [(a, b) for a, b in runs(segs) if b - a >= PIECE_MIN]
            out[c] += [(a, b, kind, d) for a, b, d in segs if any(x <= a and b <= y for x, y in keep)]
    return out


def call(blk, lengths):
    """{contig: blocks}, {contig: length} -> NUMT rows (no reads yet)"""
    rows = []
    for c in sorted(blk):
        L = lengths[c]
        org_bp = union_len([(x[0], x[1]) for x in blk[c]])
        nuclear = L - org_bp >= NUC_MIN_OTHER
        mt = sorted(x for x in blk[c] if x[2] == 'mt')
        cde = sum(x[3] * (x[1] - x[0]) for x in mt) / max(1, sum(x[1] - x[0] for x in mt))
        # organelle molecule: (almost) nothing but organelle sequence, or mostly organelle at organelle identity.
        # With per-segment divergence a hifiasm mt contig can sit just above ORG_DE (library A example contig: 48.9 kb, all
        # mt, 99.98 %); without a single non-organelle base it has nothing nuclear to show.
        cls = ('nuclear' if nuclear else
               'organelle_contig' if org_bp >= ORGANELLE_ONLY * L or (org_bp >= ORGANELLE * L and cde <= ORG_DE)
               else 'short_nuclear_contig')
        groups, cur = [], []
        for x in mt:
            if cur and x[0] - max(y[1] for y in cur) > MERGE:
                groups.append(cur)
                cur = []
            cur.append(x)
        if cur:
            groups.append(cur)
        for g in groups:
            mtbp = union_len([(x[0], x[1]) for x in g])
            if mtbp < NUMT_MIN_MT:
                continue
            st, en = min(x[0] for x in g), max(x[1] for x in g)
            de = sum(x[3] * (x[1] - x[0]) for x in g) / sum(x[1] - x[0] for x in g)
            ptbp = union_len([(max(st, x[0]), min(en, x[1])) for x in blk[c] if x[2] == 'pt' and x[1] > st and x[0] < en])
            rows.append(dict(contig=c, start=st, end=en, span_bp=en - st, mt_bp=mtbp, pt_bp=ptbp,
                             identity_to_mt=round(1 - de, 4), mt_blocks=len(runs(g)), contig_length=L, contig_class=cls))
    rows.sort(key=lambda r: (-r['mt_bp'], r['contig'], r['start']))
    for i, r in enumerate(rows):
        r['numt'] = f'C{i + 1}'
    return rows


def alignment(c):
    """one PAF record (split) -> (target start, [(t_start, t_end) aligned blocks], [(t_start, t_end) deletions >= GAP],
    [t positions of insertions >= GAP]) along its CIGAR, forward target coordinates"""
    cg = next((x[5:] for x in c[12:] if x.startswith('cg:Z:')), None)
    ts, te = int(c[7]), int(c[8])
    if cg is None:                                        # no CIGAR: the whole span as one block (cannot be checked)
        return [(ts, te)], [], []
    pos, aligned, dels, ins = ts, [], [], []
    for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cg):
        n = int(n)
        if op in 'M=X':
            aligned.append((pos, pos + n))
            pos += n
        elif op in 'DN':
            if n >= GAP:
                dels.append((pos, pos + n))
            pos += n
        elif op == 'I' and n >= GAP:
            ins.append(pos)
    return aligned, dels, ins


def _aligned(aligned, a, b):
    return sum(max(0, min(b, y) - max(a, x)) for x, y in aligned)


def _clean(dels, ins, a, b):
    return not any(x < b and y > a for x, y in dels) and not any(a <= p <= b for p in ins)


def support(rows, paf_lines, maxde):
    """candidate reads on the assembly (PAF with cg tags) -> the read columns of rows"""
    pts = collections.defaultdict(list)
    for i, r in enumerate(rows):
        s, e = r['start'], r['end']
        for p, k in ((s, 'L'), (e, 'R'), (s - FLANK_DEPTH_AT, 'FL'), (e + FLANK_DEPTH_AT, 'FR')):
            pts[r['contig']].append((p, i, k))
    for v in pts.values():
        v.sort()
    reads = [dict(L=set(), R=set(), FL=set(), FR=set(), whole=set()) for _ in rows]
    need = ANCHOR_FRACTION * ANCHOR
    for line in paf_lines:
        c = line.rstrip('\n').split('\t')
        if len(c) < 12 or 'tp:A:P' not in c[12:] or int(c[11]) < MAPQ or c[5] not in pts:
            continue
        de = next((float(x[5:]) for x in c[12:] if x.startswith('de:f:')), 0.0)
        if de > maxde:
            continue
        ts, te = int(c[7]), int(c[8])
        v = pts[c[5]]
        hit = v[bisect.bisect_left(v, (ts + ANCHOR, -1, '')):bisect.bisect_right(v, (te - ANCHOR, 1 << 62, 'z'))]
        if not hit:
            continue
        aligned, dels, ins = alignment(c)
        for p, i, kind in hit:
            r = rows[i]
            span = r['end'] - r['start']
            if kind in ('FL', 'FR'):
                reads[i][kind].add(c[0])
                continue
            if any(min(y, r['end']) - max(x, r['start']) >= 0.5 * span for x, y in dels):
                continue                                  # skips the NUMT: an empty-site read
            if _aligned(aligned, p - ANCHOR, p) < need or _aligned(aligned, p, p + ANCHOR) < need \
                    or not _clean(dels, ins, p - ANCHOR, p + ANCHOR):
                continue
            reads[i][kind].add(c[0])
            if kind == 'L' and ts <= r['start'] - ANCHOR and te >= r['end'] + ANCHOR and \
                    _clean(dels, ins, r['start'], r['end']) and \
                    _aligned(aligned, r['start'] - ANCHOR, r['end'] + ANCHOR) >= ANCHOR_FRACTION * (span + 2 * ANCHOR):
                reads[i]['whole'].add(c[0])
    for r, n in zip(rows, reads):
        nl, nr = len(n['L']), len(n['R'])
        ok_l, ok_r = nl >= 2, nr >= 2
        end_l, end_r = r['start'] < ANCHOR, r['contig_length'] - r['end'] < ANCHOR
        r.update(reads_left_boundary=nl, reads_right_boundary=nr, reads_whole=len(n['whole']),
                 depth_left_flank=len(n['FL']), depth_right_flank=len(n['FR']),
                 support_class='both' if ok_l and ok_r else 'contig_end_one_side' if (end_l and ok_r) or (end_r and ok_l)
                 else 'one_side' if ok_l or ok_r else 'none')
        if r['contig_class'] == 'organelle_contig' and r['support_class'] == 'both':
            r['contig_class'] = 'undetermined_contig'     # reads join it to non-organelle sequence on both sides
    return rows


def _masked(seq, off, org_iv):
    s = list(seq)
    for x, y in org_iv:
        for i in range(max(off, x) - off, min(off + len(seq), y) - off):
            s[i] = 'N'
    return ''.join(s)


def flanks(r, contig_seq, org_iv):
    """up to FLANK unmasked bases each side (the window grows over organelle blocks, at most FLANK_MAXWIN)"""
    st, en, L = r['start'], r['end'], len(contig_seq)

    def org(a0, b0):
        return union_len([(max(a0, x), min(b0, y)) for x, y in org_iv if y > a0 and x < b0])
    a0 = max(0, st - FLANK)
    while a0 > 0 and st - a0 - org(a0, st) < FLANK and st - a0 < FLANK_MAXWIN:
        a0 = max(0, st - FLANK - org(a0, st) - 1, st - FLANK_MAXWIN)
    b0 = min(L, en + FLANK)
    while b0 < L and b0 - en - org(en, b0) < FLANK and b0 - en < FLANK_MAXWIN:
        b0 = min(L, en + FLANK + org(en, b0) + 1, en + FLANK_MAXWIN)
    return _masked(contig_seq[a0:st], a0, org_iv), _masked(contig_seq[en:b0], en, org_iv)


COLUMNS = ['numt', 'contig', 'start', 'end', 'span_bp', 'mt_bp', 'pt_bp', 'identity_to_mt', 'mt_blocks', 'contig_length',
           'contig_class', 'reads_left_boundary', 'reads_right_boundary', 'reads_whole', 'depth_left_flank',
           'depth_right_flank', 'support_class', 'left_flank_bp', 'right_flank_bp']
OUTPUTS = ('numt_catalogue.tsv', 'cohort/numt_flanks.fa', 'cohort/numt_seq.fa')
NOT_ORGANELLE = ('nuclear', 'short_nuclear_contig', 'undetermined_contig')


def run(out, nuclear_fa, reads_fa, read_type='hifi', minimap2='minimap2', threads=8, work=None):
    """OUT/mt_graph.gfa, OUT/projection.fa, OUT/plastid.fa, the nuclear assembly (may be gzipped) and the candidate
    reads -> OUT/numt_catalogue.tsv, OUT/cohort/{numt_flanks.fa, numt_seq.fa};
    work/numt_catalogue/{organelle.paf, reads_on_assembly.paf.gz}"""
    work = work or os.path.join(out, 'work', 'numt_catalogue')
    os.makedirs(work, exist_ok=True)
    org = os.path.join(work, 'organelle.fa')
    with open(org, 'w') as o:
        for line in open(os.path.join(out, 'mt_graph.gfa')):
            f = line.split('\t')
            if f[0] == 'S':
                o.write(f'>mt|{f[1]}\n{f[2]}\n')
        for name in ('projection.fa', 'plastid.fa'):
            p = os.path.join(out, name)
            if os.path.exists(p):
                for n, s in _fasta(p):
                    o.write(f">{'mt|proj_' if name == 'projection.fa' else 'pt|'}{n}\n{s}\n")
    opaf = os.path.join(work, 'organelle.paf')
    with open(opaf + '.tmp', 'w') as o, open(os.path.join(work, 'organelle.minimap2.log'), 'w') as log:
        subprocess.run([minimap2, '-t', str(threads), '-cx', 'asm20', '--secondary=yes', '-N', '100', '-p', '0.1', org,
                        nuclear_fa], stdout=o, stderr=log, check=True)
    os.replace(opaf + '.tmp', opaf)
    blk = blocks(open(opaf))
    lengths = _lengths(nuclear_fa)
    rows = call(blk, {c: lengths[c] for c in blk})
    rpaf = os.path.join(work, 'reads_on_assembly.paf.gz')
    with open(os.path.join(work, 'reads.minimap2.log'), 'w') as log:
        p = subprocess.Popen([minimap2, '-c', '-x', 'map-hifi', '--secondary=no', '-t', str(threads), nuclear_fa, reads_fa],
                             stdout=subprocess.PIPE, stderr=log, text=True)
        with gzip.open(rpaf + '.tmp', 'wt') as z:
            def tee():
                for line in p.stdout:
                    z.write(line)
                    yield line
            support(rows, tee(), MAXDE[read_type])
        if p.wait():
            raise RuntimeError(f'minimap2 failed on {reads_fa} (NUMT boundary support; {log.name})')
    os.replace(rpaf + '.tmp', rpaf)
    cohort = os.path.join(out, 'cohort')
    os.makedirs(cohort, exist_ok=True)
    seq = dict(_fasta(nuclear_fa, need={r['contig'] for r in rows}))
    with open(os.path.join(cohort, 'numt_flanks.fa.tmp'), 'w') as fl, open(os.path.join(cohort, 'numt_seq.fa.tmp'), 'w') as nu:
        for r in rows:
            cs = seq[r['contig']]
            nu.write(f">{r['numt']} {r['contig']}:{r['start']}-{r['end']} {r['contig_class']}\n{cs[r['start']:r['end']]}\n")
            lf, rf = flanks(r, cs, [(x[0], x[1]) for x in blk[r['contig']]])
            r['left_flank_bp'], r['right_flank_bp'] = len(lf) - lf.count('N'), len(rf) - rf.count('N')
            if r['contig_class'] in NOT_ORGANELLE:
                for side, s in (('L', lf), ('R', rf)):
                    if len(s) - s.count('N') >= FLANK_MIN:
                        fl.write(f">{r['numt']}|{side}\n{s}\n")
    path = os.path.join(out, 'numt_catalogue.tsv')
    with open(path + '.tmp', 'w') as f:
        f.write('\t'.join(COLUMNS) + '\n')
        for r in rows:
            f.write('\t'.join(str(r[k]) for k in COLUMNS) + '\n')
    for name in ('numt_flanks.fa', 'numt_seq.fa'):
        os.replace(os.path.join(cohort, name + '.tmp'), os.path.join(cohort, name))
    os.replace(path + '.tmp', path)
    nuc = [r for r in rows if r['contig_class'] in NOT_ORGANELLE]
    sup = [r for r in nuc if r['support_class'] == 'both']
    div = [r for r in nuc if r['identity_to_mt'] <= 0.95]
    return dict(numts=len(nuc), numt_mt_bp=sum(r['mt_bp'] for r in nuc), supported_both_boundaries=len(sup),
                supported_mt_ge_2kb=sum(1 for r in sup if r['mt_bp'] >= 2000),
                diverged_5pct=len(div), diverged_5pct_mt_bp=sum(r['mt_bp'] for r in div),
                undetermined_contig=sum(1 for r in rows if r['contig_class'] == 'undetermined_contig'),
                on_organelle_contigs=sum(1 for r in rows if r['contig_class'] == 'organelle_contig'),
                max_divergence=MAXDE[read_type])
