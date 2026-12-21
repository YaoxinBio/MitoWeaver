"""Which candidate reads carry the alleles of a NUMT of the sample's own nuclear assembly (an audit; no read changes
source here).

A near-identical NUMT (< 0.05 % from the mt sequence, below source.DELTA) makes reads the source score cannot tell
from mt reads (Nipponbare: a large chr12 NUMT; simulation sim6 at 0.02 %: 80 NUMT reads classified mt made a join no
mt molecule has, an 8 % minor state). Base differences between a NUMT and the mt reference are the evidence the
score cannot use: at such a site a read carries the NUMT allele or the mt allele, and sequencing errors seldom mimic
either.

Sites: the eligible nuclear contigs aligned to the mt reference (asm5, --cs), split at indels >= GAP bp (minimap2
bridges a NUMT's non-mt joins with one long indel); a piece of >= MIN_NUMT bp with edits <= 1 - IDENT is part of a
NUMT, and the pieces of one contig within MERGE bp of each other are one NUMT (its junction reads cover sites of
both pieces). Its substitutions are that NUMT's sites, except:
  - within END bp of a piece's end;
  - REF or ALT not ACGT;
  - in a homopolymer context (the site or its neighbours in a run of >= HP_RUN equal bases, on the mt reference or
    the NUMT) or within CLUSTER bp of another difference: a homopolymer length error can be written as two
    substitutions (codex review: a +A and a -G on a true mt read gave '*ca:4*gc', the NUMT's two alleles);
  - where the mt reference matches itself elsewhere (a repeat: a read may come from either copy);
  - whose NUMT-allele carriers exceed extend.nuclear_bound((c + 1) x D) (c = NUMTs sharing the allele, one more
    for a copy the assembly merged; D = nuclear depth; P(Poisson > carriers) < 0.001; until 0.9.17
    max(1.5 c D, c D + 3 sqrt(c D)), and the plain Poisson bound on c x D dropped 16 sites of single-copy NUMT
    loci at 1.4-1.6 x D in library A / library B): more carriers than
    nuclear copies give is an mt reference error or an mt variant;
  - whose NUMT-allele carriers of source mt show the mt allele at another site of the same NUMT (>= max(3, 10 %) of
    the carriers): an mt haplotype shares that allele with the NUMT (heteroplasmy; 2-3 % minor mt
    haplotypes were otherwise called NUMT). Nuclear-classified carriers are other nuclear copies, not counted.
Reads: primary and supplementary alignments to the mt reference (map-hifi, --cs; no secondary); every observation of a read
at a site is kept; a read whose observations at one site disagree is in conflict there.
Per read and NUMT: alt = sites with that NUMT's allele, ref = sites with the mt allele, other = other bases or
deletions, conflict. A read is
  numt_strong  some NUMT has alt >= 2, ref = other = conflict = 0
  numt_weak    some NUMT has alt = 1, ref = other = conflict = 0 (and none strong)
  mixed        a NUMT with alt >= 1 and ref, other or conflict > 0 (and none weak or strong)
  mt_sites     ref >= 1 at some NUMT's sites and alt = 0 at all
  no_sites     no site covered
Equal sequence cannot be told apart: an mt haplotype carrying a NUMT's alleles at every covered site types as NUMT
(codex review). Since 0.9.19 the pipeline makes a numt_strong read of source mt nuclear_numt (out of the mt graph)
when it lies within the NUMT (nuclear_numt(): < BEYOND bp outside the stretch it shares with the nuclear assembly); a
read going on in mt sequence stays mt. numt_weak reads stay mt (the pairings.tsv scenario column).
Depth sensitivity: the validity cap is the only use of D. run(depths=...) re-validates and re-calls the same
observations at each other estimate of D (no realignment), writes the reads whose call differs to
<prefix>depth_calls.tsv, and reports cap_margin: the D range over which the cap keeps the same alleles.
"""
import collections
import bisect
import re
import subprocess

MIN_NUMT, IDENT, GAP, MERGE, END = 2000, 0.99, 50, 5000, 50
HP_RUN, CLUSTER = 3, 10
REPEAT_MIN, REPEAT_IDENT = 100, 0.9
CS_OP = re.compile(r'([:*+\-~=])([0-9A-Za-z]+)')


def _paf(args):
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"{args[0]} failed ({p.returncode}): {p.stderr[-500:]}")
    for line in p.stdout.splitlines():
        f = line.split('\t')
        tags = {x[:2]: x[5:] for x in f[12:]}
        yield dict(q=f[0], qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], tl=int(f[6]), ts=int(f[7]),
                   te=int(f[8]), match=int(f[9]), alen=int(f[10]), cs=tags.get('cs'), tp=tags.get('tp'))


def _ops(cs):
    for op, val in CS_OP.findall(cs):
        if op in '=~':
            raise ValueError(f'unsupported cs operation {op}: use the short cs form of a genomic alignment')
        yield op, val


def pieces(cs, ts):
    """split an alignment at indels >= GAP bp -> [(target start, target end, cs, query offset start, query offset end)];
    query offsets count along the alignment from its start (map them to read coordinates with the strand)"""
    out, p, q, start, qstart, buf = [], ts, 0, ts, 0, []
    for op, val in _ops(cs):
        if op in '+-' and len(val) >= GAP:
            if buf:
                out.append((start, p, ''.join(buf), qstart, q))
            p += len(val) if op == '-' else 0
            q += len(val) if op == '+' else 0
            start, qstart, buf = p, q, []
            continue
        buf.append(op + val)
        p += int(val) if op == ':' else 1 if op == '*' else len(val) if op == '-' else 0
        q += int(val) if op == ':' else 1 if op == '*' else len(val) if op == '+' else 0
    if buf:
        out.append((start, p, ''.join(buf), qstart, q))
    return out


def differences(cs, ts):
    """-> ({target pos: (ref, alt)} substitutions, [target positions of every edit])"""
    p, subs, edits = ts, {}, []
    for op, val in _ops(cs):
        if op == ':':
            p += int(val)
        elif op == '*':
            subs[p] = (val[0].upper(), val[1].upper()); edits.append(p); p += 1
        elif op == '-':
            edits.extend(range(p, p + len(val))); p += len(val)
        else:
            edits.append(p)
    return subs, edits


def observe(cs, ts, positions):
    """{target position in `positions`: read base on the target strand, '-' for a deletion}"""
    out, p, k = {}, ts, 0
    for op, val in _ops(cs):
        if k >= len(positions):
            break
        n = int(val) if op == ':' else 1 if op == '*' else len(val) if op == '-' else 0
        while k < len(positions) and positions[k] < p:
            k += 1
        while k < len(positions) and positions[k] < p + n:
            q = positions[k]
            out[q] = '=' if op == ':' else val[1].upper() if op == '*' else '-'
            k += 1
        p += n
    return out


def _homopolymer(seq, i):
    """seq[i] or a neighbour in a run of >= HP_RUN equal bases"""
    for j in (i - 1, i, i + 1):
        if 0 <= j < len(seq):
            b, a, e = seq[j], j, j
            while a > 0 and seq[a - 1] == b:
                a -= 1
            while e + 1 < len(seq) and seq[e + 1] == b:
                e += 1
            if e - a + 1 >= HP_RUN:
                return True
    return False


def _fasta(path):
    from .tools import open_text
    name, buf = None, []
    for line in open_text(path):
        if line.startswith('>'):
            if name is not None:
                yield name, ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


def _self_repeats(mt_fa, minimap2, threads):
    rep = collections.defaultdict(list)
    for h in _paf([minimap2, '-t', str(threads), '-cx', 'asm20', '-DP', '--dual=no', mt_fa, mt_fa]):
        if h['te'] - h['ts'] >= REPEAT_MIN and h['match'] >= REPEAT_IDENT * h['alen']:
            rep[h['t']].append((h['ts'], h['te']))
            rep[h['q']].append((h['qs'], h['qe']))
    return rep


def find_sites(mt_fa, nuclear_fa, minimap2='minimap2', threads=8):
    """-> sites {(mt contig, pos): {'ref': base, 'alt': {base: set(numt ids)}}}, numts {id: description}, excluded counts"""
    mt = dict(_fasta(mt_fa))
    segs = []
    for h in _paf([minimap2, '-t', str(threads), '-cx', 'asm5', '--cs=short', '-N', '50', '--secondary=yes', mt_fa, nuclear_fa]):
        for ts, te, cs, q0, q1 in pieces(h['cs'], h['ts']):
            subs, edits = differences(cs, ts)
            if te - ts >= MIN_NUMT and len(edits) <= (1 - IDENT) * (te - ts):
                # each piece's own place on the nuclear contig (codex: the whole alignment's qs/qe merged two NUMTs a
                # 10 kb insertion apart, beyond MERGE)
                qa, qb = (h['qs'] + q0, h['qs'] + q1) if h['strand'] == '+' else (h['qe'] - q1, h['qe'] - q0)
                segs.append((h['q'], qa, qb, h['t'], ts, te, subs, edits))
    segs.sort(key=lambda x: (x[0], x[1], x[2], x[3], x[4]))
    numts, owner, cur, last = {}, [], None, None
    for q, qs, qe, t, ts, te, *_ in segs:
        if cur is None or q != cur[0] or qs > last + MERGE:
            cur, last = (q, qs), qe
        last = max(last, qe)
        nid = f'{cur[0]}:{cur[1]}'
        numts.setdefault(nid, dict(contig=q, start=cur[1], end=last, pieces=[]))
        numts[nid]['end'] = max(numts[nid]['end'], last)
        numts[nid]['pieces'].append(f'{t}:{ts}-{te}')
        owner.append(nid)
    rep = _self_repeats(mt_fa, minimap2, threads)
    excluded = collections.Counter()
    sites = {}
    for (q, qs, qe, t, ts, te, subs, edits), nid in zip(segs, owner):
        ref_seq = mt.get(t, '')
        for p, (rb, ab) in subs.items():
            why = None
            if not (ts + END <= p < te - END):
                why = 'piece_end'
            elif rb not in 'ACGT' or ab not in 'ACGT':
                why = 'not_ACGT'
            elif any(e != p and abs(e - p) <= CLUSTER for e in edits):
                why = 'clustered'
            elif _homopolymer(ref_seq, p) or _homopolymer(ref_seq[max(0, p - HP_RUN - 1):p] + ab +
                                                            ref_seq[p + 1:p + HP_RUN + 2], min(p, HP_RUN + 1)):
                why = 'homopolymer'
            elif any(a <= p < b for a, b in rep.get(t, ())):
                why = 'mt_repeat'
            if why:
                excluded[why] += 1
                continue
            s = sites.setdefault((t, p), dict(ref=rb, alt={}))
            s['alt'].setdefault(ab, set()).add(nid)
    return sites, numts, excluded


def type_reads(reads_fa, mt_fa, sites, minimap2='minimap2', threads=8):
    """-> {read: {(contig, pos): set of observed bases}} from primary alignments"""
    by_contig = collections.defaultdict(list)
    for t, p in sites:
        by_contig[t].append(p)
    for t in by_contig:
        by_contig[t].sort()
    obs = collections.defaultdict(lambda: collections.defaultdict(set))
    for h in _paf([minimap2, '-t', str(threads), '-cx', 'map-hifi', '--secondary=no', '--cs=short', mt_fa, reads_fa]):
        if h['tp'] != 'P' or h['cs'] is None:
            continue
        ps = by_contig.get(h['t'], [])
        lo, hi = bisect.bisect_left(ps, h['ts'] + END), bisect.bisect_left(ps, h['te'] - END)
        for p, b in observe(h['cs'], h['ts'], ps[lo:hi]).items():
            obs[h['q']][(h['t'], p)].add(sites[(h['t'], p)]['ref'] if b == '=' else b)
    return obs


def _cap(copies, depth):
    from .extend import nuclear_bound, assumed_copies
    return nuclear_bound(assumed_copies(copies) * depth)


def cap_threshold(carriers, copies):
    """the nuclear depth above which _cap(copies, D) >= carriers (the allele is kept)"""
    from .extend import depth_at_bound, assumed_copies
    return depth_at_bound(carriers, assumed_copies(copies))


def cap_margin(sites, carriers, depth):
    """(lo, hi): the cap keeps the same alleles as at depth for lo <= D < hi (the kept allele with the highest
    threshold sets lo, the dropped one with the lowest sets hi); None for an open side"""
    ts = [cap_threshold(len(carriers[(k, b)]), len(ids)) for k, s in sites.items() for b, ids in s['alt'].items()]
    lo = max((t for t in ts if 0 < t <= depth), default=None)
    hi = min((t for t in ts if t > depth), default=None)
    return lo, hi


def validate(sites, obs, depth, source=None):
    """drop alleles more reads carry than nuclear copies give, and alleles an mt haplotype shares; -> kept
    {(site, alt): numt ids}, dropped counts. Only reads of source mt count against an allele: a read with positive
    nuclear evidence showing the mt allele at another site of the NUMT is another nuclear copy (a second NUMT the
    assembly holds once; rice case Q: 45 of 90 sites dropped, their carriers 23-27 reads = the nuclear depth), not an mt
    haplotype."""
    carriers = collections.defaultdict(set)
    for r, d in obs.items():
        for k, bases in d.items():
            if len(bases) == 1:
                b = next(iter(bases))
                if b in sites[k]['alt']:
                    carriers[(k, b)].add(r)
    kept, dropped = {}, collections.Counter()
    for k, s in sites.items():
        for b, ids in s['alt'].items():
            if depth and len(carriers[(k, b)]) > _cap(len(ids), depth):
                dropped['carriers_above_nuclear'] += 1
            else:
                kept[(k, b)] = set(ids)
    # consistency (one pass: dropping an allele only shrinks the other sites, it cannot add a contradiction). The
    # carriers include reads later made nuclear_numt; not recounted: fewer alleles dropped, fewer numt_strong (safe side)
    of_numt = collections.defaultdict(set)
    for (k, b), ids in kept.items():
        for n in ids:
            of_numt[n].add(k)
    bad = set()
    for (k, b), ids in kept.items():
        car = carriers[(k, b)]
        if not car:
            continue
        others = set().union(*(of_numt[n] for n in ids)) - {k}
        contra = sum(1 for r in car if (source is None or source.get(r) == 'mt') and
                     any(k2 in others and bases == {sites[k2]['ref']} for k2, bases in obs[r].items()))
        if contra >= max(3, 0.1 * len(car)):
            bad.add((k, b))
    for x in bad:
        del kept[x]
    if bad:
        dropped['shared_with_mt_haplotype'] += len(bad)
    return kept, dropped, carriers


def call(obs_read, sites, kept):
    """-> (call, best numt, alt, ref, other, conflict) for one read"""
    per = collections.defaultdict(lambda: [0, 0, 0, 0])      # numt -> alt, ref, other, conflict
    alleles = collections.defaultdict(list)
    for (k, b), ids in kept.items():
        alleles[k].append((b, ids))
    for k, bases in obs_read.items():
        if k not in alleles:
            continue
        for b, ids in alleles[k]:
            for n in ids:
                if len(bases) > 1:
                    per[n][3] += 1
                elif b in bases:
                    per[n][0] += 1
                elif sites[k]['ref'] in bases:
                    per[n][1] += 1
                else:
                    per[n][2] += 1
    if not per:
        return 'no_sites', None, 0, 0, 0, 0
    def rank(n):
        a, r, o, c = per[n]
        clean = r == o == c == 0
        return (clean and a >= 2, clean and a == 1, a > 0, -(r + o + c), a, n)
    best = max(per, key=rank)
    a, r, o, c = per[best]
    if r == o == c == 0 and a >= 2:
        label = 'numt_strong'
    elif r == o == c == 0 and a == 1:
        label = 'numt_weak'
    elif a:
        label = 'mixed'
    else:
        label = 'mt_sites'
    return label, best, a, r, o, c


BEYOND = 500    # read bases outside the shared stretch that show it is not a NUMT read (FLANK_MT of the gap rule)


def nuclear_numt(strong, source_rows, lengths):
    """the numt_strong reads of source mt that become nuclear_numt: those lying within the NUMT. A NUMT read cannot go
    on in mt sequence past the NUMT (past its edge it reads chromosome: nuclear_flank, or it ends there); an mt
    haplotype sharing the NUMT's alleles does (sim6: 59 numt_strong NUMT reads all <= 1 bp beyond; 1139 of
    2169 mt reads over the NUMT >= 500 bp). beyond = read length - shared_bp - nuc_only_bp."""
    out = []
    for r in source_rows:
        n = r['read']
        if n in strong and n in lengths:
            beyond = lengths[n] - int(r['shared_bp']) - int(r['nuc_only_bp'])
            if beyond < BEYOND:
                out.append(n)
    return sorted(out)


def run(reads_fa, mt_fa, nuclear_fa, depth, out_prefix, minimap2='minimap2', threads=8, read_names=None, source=None,
        depths=None):
    """write <out_prefix>sites.tsv and <out_prefix>reads.tsv; -> summary. depths: {label: D} other estimates of the
    nuclear depth, re-validated on the same observations (<out_prefix>depth_calls.tsv: reads whose call differs)"""
    sites, numts, excluded = find_sites(mt_fa, nuclear_fa, minimap2, threads)
    obs = type_reads(reads_fa, mt_fa, sites, minimap2, threads) if sites else {}
    kept, dropped, carriers = validate(sites, obs, depth, source)
    with open(out_prefix + 'sites.tsv', 'w') as f:
        f.write('mt_contig\tmt_pos\tref\tnumt_allele\tnumts\tcarrier_reads\tkept\n')
        for k, s in sorted(sites.items()):
            for b, ids in sorted(s['alt'].items()):
                n = len(carriers[(k, b)])
                f.write(f"{k[0]}\t{k[1] + 1}\t{s['ref']}\t{b}\t{','.join(sorted(ids))}\t{n}\t{int((k, b) in kept)}\n")
    counts = collections.Counter()
    labels = {}
    names = list(read_names) if read_names is not None else sorted(obs)
    with open(out_prefix + 'reads.tsv', 'w') as f:
        f.write('read\tsite_call\tnumt\tnumt_alleles\tmt_alleles\tother_alleles\tconflicting_sites\n')
        for r in names:
            label, n, a, rr, o, c = call(obs.get(r, {}), sites, kept)
            labels[r] = label
            counts[label] += 1
            f.write(f"{r}\t{label}\t{n or '.'}\t{a}\t{rr}\t{o}\t{c}\n")
    strong = lambda lab: sum(1 for r, x in lab.items() if x == 'numt_strong' and (source is None or source.get(r) == 'mt'))
    by_depth = {}
    with open(out_prefix + 'depth_calls.tsv', 'w') as f:
        f.write('read\tdepth_label\tnuclear_depth\tsite_call\tsite_call_at_nuclear_depth\n')
        for lab_name, d in sorted((depths or {}).items() if sites else ()):
            if not d or d == depth:
                continue
            kept_d, dropped_d, _ = validate(sites, obs, d, source)
            alt = {r: call(obs.get(r, {}), sites, kept_d)[0] for r in names}
            changed = sorted(r for r in names if alt[r] != labels[r])
            for r in changed:
                f.write(f"{r}\t{lab_name}\t{d:.2f}\t{alt[r]}\t{labels[r]}\n")
            by_depth[lab_name] = dict(nuclear_depth=round(d, 2), sites_kept=len(kept_d), sites_dropped=dict(dropped_d),
                                      mt_reads_numt_strong=strong(alt), reads_changed=len(changed))
    lo, hi = cap_margin(sites, carriers, depth) if depth else (None, None)
    return dict(numts=len(numts), sites=sum(len(s['alt']) for s in sites.values()), sites_kept=len(kept),
                sites_excluded=dict(excluded), sites_dropped=dict(dropped), reads=dict(counts),
                nuclear_depth=depth, mt_reads_numt_strong=strong(labels), by_depth=by_depth,
                cap_margin=dict(low=None if lo is None else round(lo, 2), high=None if hi is None else round(hi, 2))), labels
