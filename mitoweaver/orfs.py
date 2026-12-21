"""Open reading frames of the sample's mt graph and the reads behind each (0.9.21): raw material for chimeric / CMS-
like ORFs. Only the sample's own data: its final mt graph, its candidate reads and their sources (reads.tsv).

  windows      every node on its own, and for each oriented node u the last W bp of u followed by every path of
               successors (GFA links) until W bp past u (at most MAX_PATHS paths per start, DEPTH links deep).
               Successors are placed by position (graph.spell's rule: a node shorter than its overlap lies inside what
               is already spelled). Each window keeps which node interval every base comes from.
               The projection is one walk through the graph: it misses ORFs across links it does not take and can
               join pieces no read joins, so ORFs are called on the graph, never on projection.fa.
               The search is bounded. The run records starts whose path search hit MAX_PATHS and paths cut at DEPTH
               (mitoweaver.json results.orfs.search). An ORF longer than W, or one whose window was cut, can be missed:
               not finding an ORF does not show it is absent.
  ORFs         DNA ORFs: ATG .. standard stop, >= MIN_CODONS codons, both strands; per frame from the first ATG after
               a stop (internal ATGs are not reported separately; N becomes X). RNA editing is not modelled: plant mt
               editing can create starts (ACG -> AUG) and stops, so a mature protein can differ from the DNA ORF, and
               an ORF missing here can exist after editing. Deduplicated by sequence: single-node windows come first,
               so an ORF inside one node is reported there. spans_link: the reported copy crosses a link;
               any_copy_spans_link: some copy does.
  reads        Candidate reads are aligned to the ORFs with minimap2 -N 200 -p 0. A short ORF can overlap a much
               longer ORF on the same read; its support must not be removed by a secondary/primary score ratio.
               In the tested minimap2 versions, -p 0 also bypasses the -N secondary-selection cap. This does not
               disable minimizer, chaining or alignment-score heuristics, nor make the graph search exhaustive.
               reads_homologous: one alignment spans >= COVER of the ORF at >= IDT. A variant with a deletion counts,
               so this shows homology, not this ORF.
               reads_structure: along the CIGAR, aligned bases cover >= COVER of the ORF with no indel >= INDEL_MAX
               inside it, and every link the ORF crosses is aligned JUNCTION_ANCHOR bp past it on both sides.
               read_supported: >= MIN_MT structure reads of source mt and >= MIN_DOSE per 1,000 mt reads. This is an
               empirical screen for main-genome ORFs. The dose also depends on genome size, read length and ORF length.
               Reads of other sources are nuclear copies or unexplained; they are reported, never counted.
  kd_max       highest Kyte-Doolittle mean over 19 residues; > TM_KD is TM-like (CMS proteins are mostly
               membrane proteins).
Which ORFs are absent from a normal cytoplasm, chimeric, or form families is a cohort question (mw chimeric).
"""
import collections
import csv
import os
import re
import subprocess

W, MAX_PATHS, DEPTH = 1600, 200, 12
MIN_CODONS, COVER, IDT = 70, 0.95, 0.95
INDEL_MAX, JUNCTION_ANCHOR = 10, 30
MIN_MT, MIN_DOSE, TM_KD, KD_WINDOW = 5, 10.0, 1.6, 19

_BASES = 'TCAG'
_AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
         for k, c in enumerate(_BASES)}
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
FLIP = {'+': '-', '-': '+'}


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))


def orfs(seq, min_codons=MIN_CODONS):
    """-> (start, end, strand, protein): ATG..stop (stop included in start..end), coordinates on seq's forward strand"""
    seq = seq.upper()
    L = len(seq)
    for strand, s in (('+', seq), ('-', rc(seq))):
        for frame in range(3):
            start = None
            for j in range(frame, L - 2, 3):
                c = s[j:j + 3]
                if start is None and c == 'ATG':
                    start = j
                elif start is not None and CODON.get(c) == '*':
                    if (j - start) // 3 >= min_codons:
                        a, b = (start, j + 3) if strand == '+' else (L - j - 3, L - start)
                        yield a, b, strand, ''.join(CODON.get(s[k:k + 3], 'X') for k in range(start, j, 3))
                    start = None


def kd_max(protein, w=KD_WINDOW):
    if len(protein) < w:
        return float('nan')
    v = [KD.get(x, 0) for x in protein]
    run = sum(v[:w])
    best = run
    for k in range(w, len(v)):
        run += v[k] - v[k - w]
        best = max(best, run)
    return best / w


def read_gfa(path):
    """-> {node: seq}, {(node, orientation): [(next node, orientation, overlap)]} (each link also read backwards)"""
    seq, links = {}, collections.defaultdict(list)
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S':
            seq[f[1]] = f[2].upper()
        elif f[0] == 'L':
            ov = int(f[5][:-1]) if f[5].endswith('M') else 0
            links[(f[1], f[2])].append((f[3], f[4], ov))
            links[(f[3], FLIP[f[4]])].append((f[1], FLIP[f[2]], ov))
    return seq, links


def _oriented(seq, n, o):
    return seq[n] if o == '+' else rc(seq[n])


def windows(seq, links, w=W, max_paths=MAX_PATHS, depth=DEPTH, stats=None):
    """-> {walk: (text, pieces)}; walk is a node name (the node on its own) or u+>v->... (the last w bp of u, then
    successors up to w bp). pieces: [(node, orientation, text_start, text_end, offset in the oriented node)].
    Successors are placed by position, as graph.spell does: a node shorter than its overlap lies inside what is
    already spelled, and the next node overlaps it, not the end of the text. stats (dict): starts whose path search
    stopped at max_paths, and paths cut at depth links before w bp."""
    stats = {} if stats is None else stats
    stats.update(starts=0, starts_path_capped=0, paths_cut_at_depth=0)
    out = {n: (s, [(n, '+', 0, len(s), 0)]) for n, s in seq.items()}
    for (u, ou) in list(links):
        U = _oriented(seq, u, ou)
        text = U[-w:]
        stack = [(text, len(text), 0, f'{u}{ou}', 0, [(u, ou, 0, len(text), len(U) - len(text))])]
        done = 0
        stats['starts'] += 1
        while stack and done < max_paths:
            s, end, added, path, d, pcs = stack.pop()
            last = path.split('>')[-1]
            nxt = links.get((last[:-1], last[-1]), [])
            if added >= w or not nxt or d >= depth:
                if d >= depth and added < w and nxt:
                    stats['paths_cut_at_depth'] += 1
                if d:
                    out.setdefault(path, (s, pcs))
                    done += 1
                continue
            for b, ob, ov in nxt:
                P = _oriented(seq, b, ob)
                start = end - ov
                new_end = start + len(P)
                s2, added2 = s, added
                if new_end > len(s):
                    take = P[len(s) - start:][:w - added]
                    s2, added2 = s + take, added + len(take)
                piece = (b, ob, max(0, start), min(new_end, len(s2)), max(0, -start))
                stack.append((s2, new_end, added2, f'{path}>{b}{ob}', d + 1, pcs + [piece]))
        if stack:
            stats['starts_path_capped'] += 1
    return out


def _node_coords(seq, pcs, a, b):
    """the ORF's bases [a, b) of a window as node intervals (forward node coordinates, 0-based, end exclusive)"""
    out = []
    for n, o, ts, te, off in pcs:
        lo, hi = max(a, ts), min(b, te)
        if hi <= lo:
            continue
        q1, q2 = lo - ts + off, hi - ts + off
        L = len(seq[n])
        x, y = (q1, q2) if o == '+' else (L - q2, L - q1)
        out.append(f'{n}{o}:{x}-{y}')
    return ';'.join(out)


def _junctions(pcs, a, b, strand):
    """links an ORF [a, b) of a window crosses, as ORF-coordinate intervals (the overlap of the two nodes; a point
    for overlap 0): the stretch a read must cross to show this combination"""
    out = []
    for (_, _, ts0, te0, _), (_, _, ts1, te1, _) in zip(pcs, pcs[1:]):
        lo, hi = ts1, max(ts1, min(te0, te1))
        if te1 <= te0 or not (a < lo and hi < b):        # the next node adds nothing, or the link is outside the ORF
            continue
        out.append((lo - a, hi - a) if strand == '+' else (b - hi, b - lo))
    return sorted(out)


def call(gfa, stats=None):
    """ORFs of the mt graph, one per distinct sequence (the first window it is seen in; single-node windows first)"""
    seq, links = read_gfa(gfa)
    rows, by_nt = [], {}
    for walk, (s, pcs) in windows(seq, links, stats=stats).items():
        for a, b, strand, prot in orfs(s):
            nt = s[a:b] if strand == '+' else rc(s[a:b])
            across = int(not any(ts <= a and b <= te for _, _, ts, te, _ in pcs))
            if nt in by_nt:
                by_nt[nt]['any_copy_spans_link'] |= across
                continue
            k = kd_max(prot)
            r = dict(walk=walk, walk_start=a, walk_end=b, strand=strand, codons=len(prot),
                     kd_max=round(k, 2) if k == k else 'NA', tm_like=int(k == k and k > TM_KD),
                     spans_link=across, any_copy_spans_link=across, node_coords=_node_coords(seq, pcs, a, b),
                     link_junctions=';'.join(f'{x}-{y}' for x, y in _junctions(pcs, a, b, strand)) or '.',
                     nt=nt, protein=prot)
            by_nt[nt] = r
            rows.append(r)
    rows.sort(key=lambda r: (-r['codons'], r['walk'], r['walk_start']))
    for i, r in enumerate(rows):
        r['orf'] = f'O{i + 1}'
    return rows


def parse_junctions(text):
    return [] if text in ('', '.', None) else [tuple(int(v) for v in x.split('-')) for x in text.split(';')]


def _cigar(c):
    """target-coordinate aligned blocks and indels (>= 1 bp, with their lengths) of a PAF record with a cg tag"""
    cg = next((x[5:] for x in c[12:] if x.startswith('cg:Z:')), None)
    pos = int(c[7])
    if cg is None:
        return [(pos, int(c[8]))], []
    aligned, indels = [], []
    for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cg):
        n = int(n)
        if op in 'M=X':
            aligned.append((pos, pos + n))
            pos += n
        elif op in 'DN':
            indels.append((pos, pos + n, n))
            pos += n
        elif op == 'I':
            indels.append((pos, pos, n))
    return aligned, indels


def _aligned(aligned, a, b):
    return sum(max(0, min(b, y) - max(a, x)) for x, y in aligned)


def read_hits(paf_lines, junctions=None, cover=COVER, idt=IDT):
    """PAF (reads on ORFs, with cg tags) -> ({orf: reads homologous}, {orf: reads of the structure}).
    homologous: one alignment over >= cover of the ORF's span at >= idt (a near-identical variant counts: a deletion
    inside the span is still 'covered'). structure: aligned bases (along the CIGAR) cover >= cover of the ORF, no
    indel >= INDEL_MAX inside it, and each link the ORF crosses (junctions {orf: [(lo, hi)]}) is aligned over
    JUNCTION_ANCHOR bp on both sides of it with no such indel."""
    hom, struct = collections.defaultdict(set), collections.defaultdict(set)
    junctions = junctions or {}
    for line in paf_lines:
        c = line.rstrip('\n').split('\t')
        if len(c) < 12:
            continue
        L = int(c[6])
        if int(c[9]) < idt * int(c[10]):
            continue
        if int(c[8]) - int(c[7]) >= cover * L:
            hom[c[5]].add(c[0])
        aligned, indels = _cigar(c)
        if _aligned(aligned, 0, L) < cover * L or any(n >= INDEL_MAX and 0 < x < L for x, _, n in indels):
            continue
        ok = True
        for lo, hi in junctions.get(c[5], ()):
            a, b = max(0, lo - JUNCTION_ANCHOR), min(L, hi + JUNCTION_ANCHOR)
            if _aligned(aligned, a, b) < 0.9 * (b - a) or any(n >= INDEL_MAX and a <= x <= b for x, _, n in indels):
                ok = False
                break
        if ok:
            struct[c[5]].add(c[0])
    return hom, struct


def support(rows, hom, struct, sources):
    """adds the read columns to rows; sources {read: source} from reads.tsv"""
    mt_total = sum(1 for v in sources.values() if v == 'mt')
    for r in rows:
        by = collections.Counter(sources.get(x, 'not_candidate') for x in struct.get(r['orf'], ()))
        mt = by.pop('mt', 0)
        dose = 1000 * mt / mt_total if mt_total else 0.0
        r.update(reads_homologous=len(hom.get(r['orf'], ())), reads_structure=mt + sum(by.values()),
                 mt_reads_structure=mt, other_source_reads=','.join(f'{k}:{v}' for k, v in sorted(by.items())) or '.',
                 dose_per_1000_mt=round(dose, 2), read_supported=int(mt >= MIN_MT and dose >= MIN_DOSE))
    return mt_total


COLUMNS = ['orf', 'codons', 'kd_max', 'tm_like', 'spans_link', 'any_copy_spans_link', 'link_junctions', 'walk',
           'walk_start', 'walk_end', 'strand', 'node_coords', 'reads_homologous', 'reads_structure', 'mt_reads_structure',
           'other_source_reads', 'dose_per_1000_mt', 'read_supported', 'nt', 'protein']


def write(rows, path):
    with open(path + '.tmp', 'w') as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    os.replace(path + '.tmp', path)


def map_reads(minimap2, query, reads, threads, log):
    """Reads on ORFs without a secondary/primary score-ratio filter (-p 0).

    A longer, overlapping ORF can otherwise suppress a fully supported short ORF. Both target support and
    chimeric reference-read checks use this function. minimap2's mm_select_sub only applies the -N limit when
    pri_ratio > 0; the integration regression checks retention above 200 hits. Seeding, chaining and absolute
    alignment thresholds still limit sensitivity. Yields PAF; raises on failure (stderr kept in log).
    """
    with open(log, 'w') as lg:
        p = subprocess.Popen([minimap2, '-c', '-x', 'map-hifi', '-N', '200', '-p', '0', '-t', str(threads), query, reads],
                             stdout=subprocess.PIPE, stderr=lg, text=True)
        yield from p.stdout
        if p.wait():
            raise RuntimeError(f'minimap2 failed on {reads} (exit {p.returncode}; {log})')


def run(out, reads_fa, minimap2='minimap2', threads=8, work=None):
    """OUT/mt_graph.gfa, OUT/reads.tsv, candidate reads -> OUT/orfs.tsv, summary"""
    work = work or os.path.join(out, 'work', 'orfs')
    os.makedirs(work, exist_ok=True)
    stats = {}
    rows = call(os.path.join(out, 'mt_graph.gfa'), stats)
    q = os.path.join(work, 'orfs.fa')
    with open(q, 'w') as f:
        for r in rows:
            f.write(f">{r['orf']}\n{r['nt']}\n")
    sources = {r['read']: r['source'] for r in csv.DictReader(open(os.path.join(out, 'reads.tsv')), delimiter='\t')}
    hom, struct = {}, {}
    if rows:
        hom, struct = read_hits(map_reads(minimap2, q, reads_fa, threads, os.path.join(work, 'minimap2.log')),
                                {r['orf']: parse_junctions(r['link_junctions']) for r in rows})
    mt_total = support(rows, hom, struct, sources)
    write(rows, os.path.join(out, 'orfs.tsv'))
    sup = [r for r in rows if r['read_supported']]
    return dict(orfs=len(rows), spanning_links=sum(r['spans_link'] for r in rows), read_supported=len(sup),
                read_supported_spanning_links=sum(r['spans_link'] for r in sup),
                read_supported_tm_like=sum(r['tm_like'] for r in sup), mt_reads=mt_total,
                candidate_reads=os.path.abspath(reads_fa), search=dict(window_bp=W, max_paths=MAX_PATHS, depth=DEPTH, **stats))
