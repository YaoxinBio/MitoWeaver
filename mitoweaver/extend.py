"""Mitochondrial sequence the Oatk contigs lack, found from the sample's own reads.

Oatk is only a seed. Its graph cleaning can drop real mitochondrial branches of lower coverage (library B: the
5.1 kb alternative branch at a long-Y fork, m30, and m17, part of m27: ~12 kb, when -c = 5 x the nuclear peak
sat near their k-mer coverage). Reads through such sequence are not explained by the mt reference and the mt
graph loses it. After each read-source round, on the mt, unexplained and nuclear-flank reads (flank reads are
included: mt sequence with a >= 99 % nuclear copy makes reads through it look like NUMT flank; library B m30, m17,
~570 reads each, all 'nuclear_flank'):
  1. each read is aligned to the current mt reference; explained = >= 99 % local identity (source._good);
  2. a read supports new sequence cleanly when it has exactly one unexplained gap of >= MIN_NEW bp with
     >= FLANK_MT bp explained on each side (union of actual good intervals, not necessarily contiguous):
     an mt molecule with one piece missing from the reference. (A NUMT
     flank read runs on to its end in nuclear sequence; two missing pieces on one read wait for the next
     round.) Judged on reads, not graph nodes: nodes of a few dozen bp do not align at all and would look new;
  3. the gaps of the supporting reads are assembled (mw-build). Sequence cannot tell an mt read from a read
     of a NUMT that copies the same stretch with its flanks (library B m17: 655 one-gap reads, 584 of them
     explained >= 90 % by one nuclear locus); counts can. A node's nuclear copies c = nuclear alignments
     covering >= NUC_COVERED of it at >= 99 % local identity; c copies give at most ~c x nuclear depth of reads.
     Accepted as mitochondrial when it is not in the mt reference yet (< NUC_COVERED of it, or the exact sequence;
     library B v1.9.9 accepted one 198 bp node in two rounds), is not plastid (>= 99 % over >= NUC_COVERED of it), and
     more reads than c + 1 nuclear copies give (c = copies in the assembly; one more for two near-identical copies
     the assembly merged, and for single-copy loci varying beyond Poisson: library A / library B NUMT loci at 0.85-1.63 x D),
     by both counts: the one-gap reads through it (reads joining it to mt on both sides: each holds its whole gap
     and 500 bp of mt on each side) and its per-base depth (median depth of the candidate reads aligned to it at
     >= 99 % identity; not measured, NA, for a node no read aligns to at all, minimap2's floor of ~250 bp: then
     the joining reads alone decide). 'More than' is beyond nuclear_bound((c + 1) x D): P(Poisson > count) <
     P_NUCLEAR. Counts above c copies but within c + 1 are nuclear_or_minor_mt: depth cannot tell a merged nuclear
     copy from a low-abundance mt molecule (library C: an 8 kb mt stretch at 2.3 x D, 0.27 x the mt level;
     the same stretch is at 5.8 x D in library B); it is not added (adding nuclear sequence corrupts the mt graph,
     leaving mt reads unexplained is reported). Until 0.9.17 only the one-gap reads counted, against 1.5 x c x D:
     library A / library B accepted 3-7 kb nodes of 0.1-1.3 x nuclear per-base depth, and the outcome changed with a 4 x
     lower depth estimate. The per-base depth alone would take a high-copy nuclear repeat collapsed in the
     assembly (library A 11.5 kb at 129 x nuclear depth, 21 reads joining it to mt); the one-gap reads keep it out.
  4. the accepted nodes join the mt reference and the reads are classified again.
Rounds stop when nothing new is accepted (at most MAX_ROUNDS).
"""
import collections
import csv
import hashlib
import json
import math
import statistics
import os
from pathlib import Path
import shutil
import subprocess

from . import graph, source

MIN_NEW = 500             # an unexplained gap on a read worth considering
FLANK_MT = 500            # explained mt on each side of the gap
NUC_COVERED = 0.9
END_SKIP = 100
P_NUCLEAR = 0.001          # a count k is beyond what nuclear copies give when P(Poisson(c x D) >= k) < P_NUCLEAR


def nuclear_bound(expected):
    """the largest count c nuclear copies plausibly give: the smallest k with P(Poisson(expected) > k) < P_NUCLEAR
    (one-sided); a count above it is not explained by those copies"""
    if expected <= 0:
        return 0
    log_e, k, log_p = math.log(expected), 0, -expected
    total = math.exp(log_p)
    while 1 - total >= P_NUCLEAR:
        k += 1
        log_p += log_e - math.log(k)
        total += math.exp(log_p)
    return k


def span_fraction(width, lengths):
    """the share of read bases that lie in reads spanning a stretch of `width` with FLANK_MT on each side: copies at
    depth D give D x span_fraction(width) reads joining it to its flanks (the expected_numt_reads arithmetic)"""
    total = sum(lengths)
    return sum(max(0, L - width - 2 * FLANK_MT) for L in lengths) / total if total else 0.0


def assumed_copies(c):
    """nuclear copies a stretch the assembly holds c times may have: one more (an assembly merges two near-identical
    copies into one; single-copy nuclear loci also vary beyond Poisson: library A / library B NUMTs at 0.85-1.63 x D)"""
    return c + 1


def depth_at_bound(n, copies):
    """the largest nuclear depth D at which n still exceeds nuclear_bound(copies x D) (bisection; nuclear_bound
    grows with D)"""
    if n <= 0:
        return 0.0
    if copies <= 0:
        return float('inf')                         # nothing nuclear could give it (a node no read can span)
    lo, hi = 0.0, float(n) / copies
    for _ in range(60):
        mid = (lo + hi) / 2
        if n > nuclear_bound(copies * mid):
            lo = mid
        else:
            hi = mid
    return lo
MAX_ROUNDS = 3


def nuclear_depth(raw_bases, nuclear_fa, organelle_bases=0):
    """nuclear read depth: the raw bases no mt or plastid alignment covers, over the length of the sample's nuclear
    assembly. Until 0.9.17 organelle bases were included (simulation: 68.6 x for a true 30 x; a rice library with 5 %
    organelle reads: +5 %). Used only when the assembly has no hifiasm contig read depth (run.py): the length still
    counts duplicated haplotigs of a heterozygous sample (case D: 648 Mb for a ~390 Mb genome) and the raw bases
    low-accuracy reads no alignment rule takes (library C)."""
    if not raw_bases:
        return None
    total = sum(len(s) for _, s in source._fasta(nuclear_fa))
    return max(0, raw_bases - (organelle_bases or 0)) / total if total else None


def _copies(fa, ref, minimap2, threads, lens):
    """{sequence: number of alignments to ref covering >= NUC_COVERED of it at >= 99 % local identity}"""
    n = collections.Counter()
    for a in source._paf(f'{minimap2} -t {threads} -cx asm5 --cs --secondary=yes -N 50 {ref} {fa} 2>/dev/null'):
        if len(source._mask(a['good'])) >= NUC_COVERED * lens[a['q']]:
            n[a['q']] += 1
    return n


def _node_depth(nodes, reads_fa, minimap2, threads, lengths):
    """{node: median per-base depth of the reads aligned to it at >= 99 % identity}, the node's ends left out (reads
    stop there); None for a node no read aligns to at all: minimap2 does not align to a target of <= ~250 bp
    (for example, the 113 and 166 bp nodes get no alignment), so its depth is not measured, not 0"""
    diff = {n: [0] * (L + 1) for n, L in lengths.items()}
    hit = set()
    for a in source._paf(f'{minimap2} -t {threads} -cx map-hifi --secondary=no {nodes} {reads_fa} 2>/dev/null'):
        if a['t'] in diff:
            hit.add(a['t'])
            if a['nm'] <= 0.01 * a['alen']:
                diff[a['t']][a['ts']] += 1; diff[a['t']][a['te']] -= 1
    out = {}
    for n, d in diff.items():
        if n not in hit:
            out[n] = None
            continue
        run, xs = 0, []
        for v in d[:-1]:
            run += v; xs.append(run)
        m = END_SKIP if len(xs) > 3 * END_SKIP else 0
        out[n] = statistics.median(xs[m:len(xs) - m]) if xs else 0
    return out


def _rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def _good_cover(fa, ref, minimap2, threads):
    """{sequence: bases inside >= 99 % local-identity stretches of its alignments to ref}"""
    iv = collections.defaultdict(list)
    for a in source._paf(f'{minimap2} -t {threads} -cx asm5 --cs --secondary=yes -N 20 {ref} {fa} 2>/dev/null'):
        iv[a['q']] += a['good']
    return {q: source._mask(v) for q, v in iv.items()}


def _gap_evidence(length, good):
    """One large unexplained gap and actual explained flank unions, in read coordinates."""
    union = []
    for a, b in sorted((max(0, a), min(length, b)) for a, b in good):
        if a >= b:
            continue
        if union and a <= union[-1][1]:
            union[-1] = (union[-1][0], max(union[-1][1], b))
        else:
            union.append((a, b))
    holes, last = [], 0
    for a, b in union:
        if a - last >= MIN_NEW:
            holes.append((last, a))
        last = b
    if length - last >= MIN_NEW:
        holes.append((last, length))
    result = dict(bp=length, large_gaps=len(holes), gap_start=None, gap_end=None,
                  left_good_bp=0, right_good_bp=0, accepted=False, reason='not_one_large_gap')
    if len(holes) != 1:
        return result
    x, y = holes[0]
    left = sum(max(0, min(b, x) - a) for a, b in union if a < x)
    right = sum(max(0, b - max(a, y)) for a, b in union if b > y)
    ok = left >= FLANK_MT and right >= FLANK_MT
    result.update(gap_start=x, gap_end=y, left_good_bp=left, right_good_bp=right,
                  accepted=ok, reason='accepted' if ok else 'insufficient_explained_flank')
    return result


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _gap_build(pieces, build, mw_build, k, threads, reads):
    """Reuse only a matching input/binary/k build whose complete saved products still match."""
    if k <= 0:
        raise ValueError('local gap construction requires a fixed positive k')
    executable = shutil.which(os.fspath(mw_build))
    if executable is None:
        raise FileNotFoundError(f'mw-build executable not found: {mw_build}')
    executable = str(Path(executable).resolve())
    identity = dict(schema='mitoweaver-local-gap-build-1', gaps_sha256=_sha256(pieces), k=k,
                    binary=executable, binary_sha256=_sha256(executable))
    keyfile = Path(build).parent / 'gap_build.json'
    products = ['build.json', 'lossless/graph.gfa', 'lossless/node_states.tsv',
                'lossless/read_nodes.tsv', 'lossless/summary.json']
    cached = False
    try:
        saved = json.loads(keyfile.read_text())
        cached = isinstance(saved, dict) and isinstance(saved.get('outputs'), dict) and saved.get('identity') == identity and all(
            saved.get('outputs', {}).get(p) == _sha256(Path(build) / p) for p in products)
    except (OSError, ValueError):
        pass
    if not cached:
        subprocess.run([executable, '--reads', pieces, '--out', build, '--k', str(k), '--lossless',
                        '--threads', str(threads)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    g, paths = graph.load(build)
    meta = json.loads((Path(build) / 'build.json').read_text())
    if set(paths) != set(reads) or meta['k'] != k or meta['n_reads'] != len(reads):
        raise ValueError('local gap build does not match its input read IDs, count or k')
    if not cached:
        saved = dict(identity=identity, outputs={p: _sha256(Path(build) / p) for p in products})
        temp = keyfile.with_suffix('.json.tmp')
        temp.write_text(json.dumps(saved, indent=1) + '\n')
        os.replace(temp, keyfile)
    return g, paths, 'reused' if cached else 'rebuilt'


def new_sequence(reads_fa, keep, mt_ref, pt_fa, nuclear_fa, depth_nuc, work, mw_build, k, minimap2, threads):
    """-> (accepted {node: seq}, report rows, read counts) for one round. Without the nuclear depth nothing can
    be told from a NUMT, so nothing is accepted (the Oatk seed stands alone)."""
    os.makedirs(work, exist_ok=True)
    if depth_nuc is None or not math.isfinite(depth_nuc) or depth_nuc <= 0:
        reason = 'unknown_nuclear_depth' if depth_nuc is None else 'invalid_nuclear_depth'
        detail = 'nuclear depth unknown' if depth_nuc is None else 'nuclear depth must be finite and positive'
        return {}, [], dict(status='skipped', reason=reason,
                            skipped=detail + ': give -i or --nuclear-depth')
    sub = os.path.join(work, 'reads.fa')
    seqs = {}
    with open(sub, 'w') as o:
        for n, s in source._fasta(reads_fa):
            if n in keep:
                if n in seqs:
                    raise ValueError(f'duplicate read ID in local gap input: {n}')
                o.write(f'>{n}\n{s}\n'); seqs[n] = s
    if not seqs:
        return {}, [], dict(status='skipped', reason='no_candidate_reads', one_gap_reads=0)
    explained = collections.defaultdict(list)
    for a in source._paf(f'{minimap2} -t {threads} -cx map-hifi --cs -N 5 {mt_ref} {sub} 2>/dev/null'):
        explained[a['q']] += a['good']
    gaps, flank_rejected = {}, 0
    ledger = os.path.join(work, 'gap_reads.tsv')
    with open(ledger, 'w') as f:
        fields = ['read', 'bp', 'large_gaps', 'gap_start', 'gap_end', 'left_good_bp', 'right_good_bp', 'accepted', 'reason']
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        for r, s in seqs.items():
            evidence = _gap_evidence(len(s), explained.get(r, []))
            writer.writerow(dict(read=r, **evidence))
            flank_rejected += evidence['reason'] == 'insufficient_explained_flank'
            if evidence['accepted']:
                gaps[r] = (evidence['gap_start'], evidence['gap_end'])
    # No node can have more distinct supporting reads than the round's one-gap reads, and the most lenient node rule is
    # that of the shortest gap (MIN_NEW) with no nuclear copy: below it the round cannot accept anything.
    gate_span = span_fraction(MIN_NEW, [len(q) for q in seqs.values()])
    info = dict(candidate_reads=len(seqs), one_gap_reads=len(gaps), insufficient_flank_reads=flank_rejected,
                gap_read_ledger=ledger, flank_evidence='union_of_good_intervals_on_each_side_not_necessarily_contiguous',
                gate_span_fraction=round(gate_span, 4), required_read_support=nuclear_bound(depth_nuc * gate_span) + 1)
    if not gaps:
        return {}, [], dict(info, status='skipped', reason='no_one_gap_reads')
    if len(gaps) <= nuclear_bound(depth_nuc * gate_span):
        return {}, [], dict(info, status='skipped', reason='insufficient_possible_source_support')
    pieces = os.path.join(work, 'gaps.fa')
    with open(pieces, 'w') as o:
        for r, (x, y) in gaps.items():
            o.write(f'>{r}\n{seqs[r][x:y]}\n')
    build = os.path.join(work, 'build')
    g, paths, info['build_cache_status'] = _gap_build(pieces, build, mw_build, k, threads, gaps)
    visits = collections.Counter(n for p in paths.values() for n in {m[0] for m in p if m})
    # the width a joining read spans is its gap, which holds every node on its path: the median gap of the reads
    # through a node (its own length when a node is longer than the reads' gaps, nodes not cut at piece ends)
    gap_widths = collections.defaultdict(list)
    for r, p in paths.items():
        for n in {m[0] for m in p if m}:
            gap_widths[n].append(gaps[r][1] - gaps[r][0])
    nodes = os.path.join(work, 'nodes.fa')
    with open(nodes, 'w') as o:
        for n, s in g.seq.items():
            o.write(f'>{n}\n{s}\n')
    if not g.seq:
        return {}, [], dict(info, status='skipped', reason='empty_supported_graph')
    copies = _copies(nodes, nuclear_fa, minimap2, threads, {n: len(q) for n, q in g.seq.items()})
    in_pt = _good_cover(nodes, pt_fa, minimap2, threads)
    in_mt = _good_cover(nodes, mt_ref, minimap2, threads)     # already in the mt reference: not new
    # minimap2 does not align a node of ~100-200 bp: library A / library B added the same 113 / 166 bp node in rounds 2 and 3
    ref_seqs = [q.upper() for _, q in source._fasta(mt_ref)] if os.path.exists(mt_ref) else []
    for n, q in g.seq.items():
        q = q.upper()
        if any(q in r or _rc(q) in r for r in ref_seqs):
            in_mt[n] = set(range(len(q)))
    per_base = _node_depth(nodes, reads_fa, minimap2, threads, {n: len(q) for n, q in g.seq.items()})
    read_lengths = [len(q) for q in seqs.values()]
    accepted, rows = {}, []
    for n, s in g.seq.items():
        depth = per_base.get(n)
        pt = len(in_pt.get(n, ())) / len(s)
        mt = len(in_mt.get(n, ())) / len(s)
        # joining reads span the node and its flanks: copies give D x span_fraction of them, fewer the longer the node
        # (case K: a 7.4 kb node at depth 215, 74 joining reads, had been held against the per-base bound)
        width = max(len(s), statistics.median(gap_widths[n])) if gap_widths.get(n) else len(s)
        span = span_fraction(width, read_lengths)
        bound = nuclear_bound(assumed_copies(copies[n]) * depth_nuc)
        join_bound = nuclear_bound(assumed_copies(copies[n]) * depth_nuc * span)
        low = (nuclear_bound(copies[n] * depth_nuc), nuclear_bound(copies[n] * depth_nuc * span)) if copies[n] else None
        reasons = []
        if low is not None and visits[n] > low[1] and (depth is None or depth > low[0]) and \
                (visits[n] <= join_bound or (depth is not None and depth <= bound)):
            reasons.append('nuclear_or_minor_mt')         # above c copies, within c + 1: depth cannot tell
        else:
            if visits[n] <= join_bound:
                reasons.append('few_reads_join_it_to_mt')
            if depth is not None and depth <= bound:      # unmeasured depth: the joining reads decide
                reasons.append('depth_within_nuclear_copies')
        if pt >= NUC_COVERED:
            reasons.append('plastid_explained')
        if mt >= NUC_COVERED:
            reasons.append('already_mt_explained')
        ok = not reasons
        rows.append(dict(node=n, bp=len(s), reads=visits[n], depth='NA' if depth is None else round(depth, 1), nuclear_copies=copies[n],
                         nuclear_bound=bound, span_fraction=round(span, 4), join_bound=join_bound, plastid_fraction=round(pt, 3), mt_fraction=round(mt, 3),
                         accepted=ok, reason='accepted' if ok else ';'.join(reasons)))
        if ok:
            accepted[n] = s
    return accepted, rows, dict(info, status='completed', reason='accepted_nodes' if accepted else 'no_nodes_pass_source_rules')


DEPTH_REASONS = {'few_reads_join_it_to_mt', 'depth_within_nuclear_copies', 'nuclear_or_minor_mt', 'accepted'}


def _depth_only(row):
    return set(row['reason'].split(';')) <= DEPTH_REASONS


def _span(row):
    return float(row.get('span_fraction', 1) or 1)          # tables before 0.9.19 compared joining reads unscaled


def _passes(row, depth):
    c = assumed_copies(int(row['nuclear_copies']))
    return float(row['reads']) > nuclear_bound(c * depth * _span(row)) and \
        (row['depth'] == 'NA' or float(row['depth']) > nuclear_bound(c * depth))


def depth_margin(info, rows, depth):
    """One round's acceptance as a function of the nuclear depth D: node n passes iff its one-gap reads exceed
    nuclear_bound(assumed_copies(copies_n) x D x span_fraction_n) and its per-base depth nuclear_bound(assumed_copies x
    D); the round runs iff its one-gap reads exceed nuclear_bound(D x gate_span_fraction). -> dict(low, high): the accepted nodes are the same for low < D <= high (None: open side),
    and the 'unevaluated_below' depth under which the round would run but did not (its nodes were never built)."""
    runs = info.get('reason') not in ('no_candidate_reads', 'unknown_nuclear_depth', 'invalid_nuclear_depth')
    gate = depth_at_bound(info.get('one_gap_reads', 0), info.get('gate_span_fraction', 1)) if runs else None
    if info.get('reason') == 'insufficient_possible_source_support':
        return dict(low=gate, high=None, unevaluated_below=gate)
    if info.get('status') != 'completed':
        return dict(low=None, high=None, unevaluated_below=None)        # no one-gap reads: no depth decides
    t = [min(depth_at_bound(float(r['reads']), assumed_copies(int(r['nuclear_copies'])) * _span(r)),
             float('inf') if r['depth'] == 'NA' else depth_at_bound(float(r['depth']), assumed_copies(int(r['nuclear_copies']))))
         for r in rows if _depth_only(r)]
    return dict(low=max((x for x in t if x < depth), default=None),
                high=min([x for x in t if x >= depth] + [gate], default=None), unevaluated_below=None)


def accepted_at(info, rows, depth):
    """the nodes a completed round accepts at nuclear depth D (same other rules); None: the round never built them"""
    runs = info.get('one_gap_reads', 0) > nuclear_bound(depth * info.get('gate_span_fraction', 1))
    if info.get('reason') == 'insufficient_possible_source_support':
        return None if runs else set()
    if info.get('status') != 'completed' or not runs:
        return set()
    return {r['node'] for r in rows if _depth_only(r) and _passes(r, depth)}
