"""Per-read source (mitochondrial vs nuclear) from the sample's own assemblies; nuclear needs positive evidence.

mt side      : the sample's Oatk mitochondrial contigs (linear projections of a graph, so split alignments
               are normal). Read segments left uncovered by whole-read mapping are aligned again on their
               own; a segment that aligns there at >= 99 % identity is mt-explained.
nuclear side : contigs of the sample's own nuclear assembly with >= 100 kb not aligning to the sample's organelle
               contigs (organelle contigs of the assembly are set aside; a contig carrying a NUMT is nuclear).
               When the organelle assembly is incomplete, a mitochondrial contig of the nuclear assembly can pass that
               test with mitochondrial sequence the organelle contigs lack; such a contig is recognised by the
               mitochondrial core genes in its part that matches no organelle contig, set aside from the nuclear
               side, and what the organelle contigs lack of it is added to the mt side (0.9.23; loci, end test, 0.9.24).
Explained = inside an alignment AND inside some 100-bp window with <= 1 edit (from the cs tag), on both sides.
Whole alignments are not enough: a nuclear read carrying mt pieces on both ends (a NUMT) aligns end to end to
the mt contigs through its nuclear middle at ~78 % identity; only its mt pieces are explained, the middle is
left for the nuclear side. Random substitutions along a read: 99.5 % -> ~100 % explained, 99 % -> 96.5 %,
98.5 % -> 89.5 %, 98 % -> 78.5 %, so with MT_EXPLAINED = 90 % identity alone rejects reads below ~98.3 %;
closer NUMT copies are told from mt only by the nuclear side (tried in v1.9.9: every 500-bp window >= 98 %
rejected down to 98.8 %, but also relaxed the nuclear side to 98 % and cut ~500 bp at alignment ends:
library B lost 502 mt reads through m17, whose NUMT copy then explained them, and m17 fell off the circle).
A read is nuclear only with
  flank     : >= FLANK bp aligning to nuclear contigs (>= 99 %) and to no mt sequence even alone, or
  haplotype : on >= 3 kb covered by both, nuclear edits per kb lower than mt by >= DELTA.
A read is mt only with positive mt evidence: >= MT_EXPLAINED of its length aligns to mt sequence.
Reads explained neither way are 'unexplained' (not used downstream, reported: candidate new sequence or
nuclear sequence missing from the assembly; their depth tells which).
"""
import collections
import os
import re
import subprocess

import numpy as np

from . import tools

FLANK, DELTA, MIN_SHARED = 500, 0.5, 3000
WINDOW, WINDOW_EDITS = 100, 1  # local identity: a base lies in some 100-bp window with <= 1 edit
MT_EXPLAINED = 0.90        # an mt read must be >= 90 % explained by mt sequence (split alignments allowed)
NUC_MIN_OTHER = 100_000     # a nuclear contig carries >= this much sequence that is not organelle
MT_TYPE_MAX_BP = 1_000_000  # a contig examined as a possible mitochondrial contig is shorter than this
UNCOVERED_MIN_BP = 300       # stretches matching no organelle contig that are scanned for core genes
MT_TYPE_MIN_GENES = 5        # distinct mitochondrial core genes (loci, named by best hit) in the unmatched part ...
MT_TYPE_GENES_PER_100KB = 2.0  # ... and at least this many per 100 kb of it
MT_TYPE_MAX_TAIL = 50_000    # ... and no end of the contig this long without any mitochondrial evidence
MT_TYPE_MIN_NEW_GENES = 3    # ... and this many of those genes are ones the organelle contigs do not carry
MT_ADD_MARGIN = 2000         # flank added around each unmatched stretch that goes to the mt side


def _fasta(path):
    name, buf = None, []
    for line in tools.open_text(path):
        if line.startswith('>'):
            if name is not None:
                yield name, ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


def _good(cs, qs, qe, strand):
    """query intervals (read coordinates) of an alignment where every WINDOW-bp window has <= WINDOW_EDITS
    edits; cs = minimap2's short cs string. Mismatches and inserted bases are edits on the read; a
    deletion marks the read base before it."""
    err = []
    for op, val in re.findall(r'([:*+\-~])([0-9A-Za-z]+)', cs):
        if op == ':':
            err.append(np.zeros(int(val), np.int8))
        elif op == '*':
            err.append(np.ones(1, np.int8))
        elif op == '+':
            err.append(np.ones(len(val), np.int8))
        elif op == '-' and err and len(err[-1]):
            err[-1] = err[-1].copy(); err[-1][-1] = 1
    e = np.concatenate(err) if err else np.zeros(0, np.int8)
    n = len(e)
    if n == 0:
        return []
    w = min(WINDOW, n)
    pre = np.concatenate([[0], np.cumsum(e, dtype=np.int64)])
    ok = (pre[w:] - pre[:-w]) <= WINDOW_EDITS * w / WINDOW            # window starting at i is good
    mark = np.zeros(n + 1, np.int64)
    starts = np.nonzero(ok)[0]
    np.add.at(mark, starts, 1); np.add.at(mark, starts + w, -1)
    good = np.cumsum(mark[:n]) > 0
    edges = np.diff(np.concatenate([[0], good.astype(np.int8), [0]]))
    runs = zip(np.nonzero(edges == 1)[0], np.nonzero(edges == -1)[0])
    if strand == '+':
        return [(qs + int(a), qs + int(b)) for a, b in runs]
    return [(qe - int(b), qe - int(a)) for a, b in runs]         # alignment order runs down the read


def _edits(cs, qs, qe, strand):
    """read positions of an alignment's edits, one entry per edit (NM-consistent): a mismatch on its base, an
    insertion on each inserted base, a deletion of d bases d times on the read base before it (the base _good
    marks; before the first read base: on that base)."""
    pos, i, lead = [], 0, 0
    for op, val in re.findall(r'([:*+\-~])([0-9A-Za-z]+)', cs):
        if op == ':':
            i += int(val)
        elif op == '*':
            pos.append(i); i += 1
        elif op == '+':
            pos.extend(range(i, i + len(val))); i += len(val)
        elif op == '-':
            if i:
                pos.extend([i - 1] * len(val))
            else:
                lead += len(val)
    pos = [0] * lead + pos
    p = np.array(pos, np.int64)
    return np.sort(qs + p) if strand == '+' else np.sort(qe - 1 - p)


def _paf(cmd):
    out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split('\t')
        nm = next(int(x[5:]) for x in f[12:] if x.startswith('NM:i:'))
        cs = next((x[5:] for x in f[12:] if x.startswith('cs:Z:')), None)
        qs, qe = int(f[2]), int(f[3])
        yield dict(q=f[0], ql=int(f[1]), qs=qs, qe=qe, t=f[5], tl=int(f[6]),
                   ts=int(f[7]), te=int(f[8]), nm=nm, alen=int(f[10]),
                   good=_good(cs, qs, qe, f[4]) if cs is not None else [(qs, qe)],
                   edits=_edits(cs, qs, qe, f[4]) if cs is not None else None)


def core_gene_loci(fasta, database, nhmmscan='nhmmscan', threads=8):
    """{sequence name: [(start, end, gene), ...]} for the sequences of a FASTA file: the core-gene profile hits at
    E <= oatk.CORE_E, merged where they overlap. One locus can hit several profiles (nad5 also hits nad4 and nad2,
    atp1 also atp9), so loci are counted, each named by its best hit, not profile names."""
    from . import oatk
    table = fasta + '.core.tbl'
    done = subprocess.run([nhmmscan, '--cpu', str(threads), '--noali', '--tblout', table, '-o', os.devnull, str(database),
                           fasta], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f'nhmmscan failed ({done.returncode}): {done.stderr.strip()}')
    hits = collections.defaultdict(list)
    for line in open(table):
        f = line.split()
        if line.startswith('#') or len(f) < 13:
            continue
        if f[0] in oatk.CORE and float(f[12]) <= oatk.CORE_E:
            a, b = sorted((int(f[6]), int(f[7])))
            hits[f[2]].append((a - 1, b, float(f[12]), f[0]))
    loci = {}
    for q, hs in hits.items():
        out = []
        for a, b, e, g in sorted(hs):
            if out and a < out[-1][1]:
                o = out[-1]
                out[-1] = (o[0], max(o[1], b), min(o[2], e), g if e < o[2] else o[3])
            else:
                out.append((a, b, e, g))
        loci[q] = [(a, b, g) for a, b, _e, g in out]
    return loci


def eligible_nuclear(nuclear_fa, organelle_fas, out_fa, minimap2='minimap2', threads=8, core_db=None, nhmmscan='nhmmscan'):
    """Keep the contigs with >= NUC_MIN_OTHER bp not aligning to the organelle contigs: nuclear sequence. The organelle
    contigs an assembler makes from the abundant organelle reads are set aside, but a contig that carries a large
    NUMT with its chromosome is nuclear (Arabidopsis: a 601 kb contig, 57 % mt-like, with 258 kb of nuclear sequence,
    had been set aside by '>= 1 Mb and < 20 % organelle' and 7 % of the reads were left unexplained). An organelle
    contig may hold some organelle sequence the Oatk contigs lack (library B: ~20 kb), never 100 kb of other sequence
    WHEN THE ORGANELLE CONTIGS ARE COMPLETE. When they are not (low mt depth: Oatk returns part of the genome), a
    mitochondrial contig of the nuclear assembly holds > 100 kb the organelle contigs lack, passed as nuclear, and the
    mt reads on it were called nuclear_flank (a 331 kb contig, 70 % organelle, 100.5 kb 'other' carrying cox1: 421
    reads, an ORF's 27 mt reads among them). Fraction and length cannot tell this from the 601 kb NUMT contig; the
    content of the part that matches no organelle contig can: nuclear sequence there, mitochondrial genes here.
    With core_db (the pressed mito profile database), a kept contig < MT_TYPE_MAX_BP whose unmatched part carries
    >= MT_TYPE_MIN_GENES distinct core genes at >= MT_TYPE_GENES_PER_100KB per 100 kb is set aside and returned as
    mitochondrial. One or two core genes are not enough: old NUMTs too diverged to match the organelle contigs carry
    them, and a nuclear contig with a large NUMT in a sample whose organelle assembly is incomplete carries several
    (rice, 14 samples with incomplete organelle assemblies: 13 mitochondrial contigs had 7 to 20 genes at 3.1 to 9.2
    per 100 kb of unmatched sequence and no end longer than 34 kb without mitochondrial evidence; nuclear contigs had at most 7, at <= 1.3 per 100 kb, and ends of 177 kb or more).
    The organelle fraction is not used: three of the 13 were below 20 %.

    A contig that meets the gene test but has an end of >= MT_TYPE_MAX_TAIL bp with nothing mitochondrial (no match,
    no core gene) is a NUMT with its chromosome and stays nuclear, reported as such.

    Returns (kept, table, missed): table rows are (contig, length, organelle_fraction, eligible, decision, core genes
    in the unmatched part, unmatched bp, genes per 100 kb of it, longest end without mitochondrial evidence,
    core genes absent from the organelle contigs);
    missed = {contig: {name: sequence}}, the stretches the organelle contigs lack, to add to the mt side."""
    org = out_fa + '.organelle.fa'
    with open(org, 'w') as o:
        for f in organelle_fas:
            for n, s in _fasta(f):
                o.write(f'>{n}\n{s}\n')
    # The assembly's contigs are the queries: every stretch of a contig that matches organelle sequence is reported.
    # With the organelle contigs as queries, each organelle stretch reported one best landing only, so organelle
    # molecules the assembler kept as their own contigs looked nuclear when a NUMT elsewhere matched them better
    # (msh1 case J: a 121 kb circular mt contig and a 241 kb one, 'organelle_fraction 0', kept as nuclear:
    # false NUMTs, inflated NUMT copies)
    cov = collections.defaultdict(list)
    for a in _paf(f'{minimap2} -t {threads} -cx asm5 {org} {nuclear_fa} 2>/dev/null'):
        cov[a['q']].append((a['qs'], a['qe']))
    rows, seqs, suspects, matched = [], {}, {}, {}
    for n, s in _fasta(nuclear_fa):
        merged = []
        for a, b in sorted(cov.get(n, [])):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        covered = sum(b - a for a, b in merged)
        frac = covered / len(s) if s else 0
        ok = len(s) - covered >= NUC_MIN_OTHER
        rows.append([n, len(s), round(frac, 4), ok, 'nuclear' if ok else 'organelle_contig', '.', '.', '.', '.', '.'])
        if ok:
            seqs[n] = s
            if core_db and len(s) < MT_TYPE_MAX_BP:
                gaps, last = [], 0
                for a, b in merged + [[len(s), len(s)]]:
                    if a - last >= UNCOVERED_MIN_BP:
                        gaps.append((last, a))
                    last = max(last, b)
                suspects[n], matched[n] = gaps, merged
    missed = {}
    if any(suspects.values()):
        probe = out_fa + '.unmatched.fa'
        with open(probe, 'w') as o:
            for n, gaps in suspects.items():
                for a, b in gaps:
                    o.write(f'>{n}|{a}|{b}\n{seqs[n][a:b]}\n')
        # the core genes the organelle contigs carry: a contig the organelle assembly MISSED holds genes it lacks. Where
        # the organelle contigs carry them all, a gene-rich stretch that matches none of them is a diverged copy (an
        # old NUMT, another mitotype at nuclear depth), and its reads are not this genome's (a wild tomato: a 273 kb
        # contig with 22 core genes in 177 kb unmatched, beside complete Oatk contigs; taken as mt, it brought 530
        # nuclear-depth nodes into the graph)
        have = {g for ls in core_gene_loci(org, core_db, nhmmscan, threads).values() for _a, _b, g in ls}
        loci = collections.defaultdict(list)
        for q, ls in core_gene_loci(probe, core_db, nhmmscan, threads).items():
            n, a0, _b0 = q.rsplit('|', 2)
            loci[n] += [(int(a0) + a, int(a0) + b, g) for a, b, g in ls]
        for row in rows:
            ls = sorted(loci.get(row[0], []))
            if not ls:
                continue
            n, L = row[0], row[1]
            genes = sorted({g for _a, _b, g in ls})
            unmatched = sum(b - a for a, b in suspects[n])
            # mitochondrial evidence along the contig: what matches the organelle contigs and the core-gene loci.
            # Beyond its first and last piece the contig shows nothing mitochondrial
            ev = sorted(matched[n] + [[a, b] for a, b, _g in ls])
            first, last = ev[0][0], max(b for _a, b in ev)
            tail = max(first, L - last)
            row[5] = ','.join(genes)
            new = [g for g in genes if g not in have]
            row[6:] = [unmatched, round(len(genes) * 1e5 / unmatched, 2), tail, ','.join(new) or '.']
            if len(genes) < MT_TYPE_MIN_GENES or len(genes) * 1e5 / unmatched < MT_TYPE_GENES_PER_100KB:
                continue
            if len(new) < MT_TYPE_MIN_NEW_GENES:
                row[4] = 'nuclear_with_diverged_mitochondrial_copy'  # the organelle contigs carry these genes already
                continue
            if tail >= MT_TYPE_MAX_TAIL:
                row[4] = 'nuclear_with_mitochondrial_core_genes'     # a NUMT with its chromosome: stays nuclear
                continue
            row[3], row[4] = False, 'mitochondrial_missed_by_organelle_assembly'
            s = seqs.pop(n)
            # to the mt side goes only what the organelle contigs lack (no second copy of what they have: two copies
            # would be self-repeats to numt_sites and split the reads), each stretch with a margin for alignment
            add = []                                   # the unmatched stretches with their margins, merged
            for a, b in suspects[n]:
                if b > first and a < last:
                    a, b = max(0, a - MT_ADD_MARGIN), min(L, b + MT_ADD_MARGIN)
                    if add and a <= add[-1][1]:
                        add[-1][1] = max(add[-1][1], b)
                    else:
                        add.append([a, b])
            missed[n] = {f'{n}_{a}_{b}': s[a:b] for a, b in add}
    with open(out_fa, 'w') as o:
        for n, s in seqs.items():
            o.write(f'>{n}\n{s}\n')
    return len(seqs), [tuple(r) for r in rows], missed


def _mask(iv):
    s = set()
    for a, b in iv:
        s.update(range(a, b))
    return s


def _rate(alns, bases):
    """edits per kb over `bases`: the edits each alignment places on them (from its cs), taking the most identical
    alignment first for each base. Until 0.9.17 the alignment's whole NM was spread over the bases it covered, which
    counted the edits of its low-identity stretches - kept out of `bases` by the mt side's window test - on the
    shared bases: case D, 333 of 809 'nuclear_haplotype' reads matched mt and nuclear equally (3.2 vs 3.1 edits/kb
    on the shared bases) but scored 4.8 on mt."""
    ed, n = 0, 0
    for qs, qe, nm, idt, good, edits in sorted(alns, key=lambda x: -x[3]):
        cov = {b for b in range(qs, qe) if b in bases}
        if not cov:
            continue
        if edits is None:
            raise ValueError('source._rate needs the edit positions of the cs string (minimap2 --cs)')
        ed += sum(1 for p in edits.tolist() if p in cov)
        n += len(cov)
        bases = bases - cov
    return (ed / n * 1000) if n else None


def classify(reads_fa, mt_fa, nuc_fa, out_dir, minimap2='minimap2', threads=8):
    os.makedirs(out_dir, exist_ok=True)
    def alns(ref, query, keep=None):
        d = collections.defaultdict(list)
        for a in _paf(f'{minimap2} -t {threads} -cx map-hifi -N 5 --cs {ref} {query} 2>/dev/null'):
            d[a['q']].append((a['qs'], a['qe'], a['nm'], 1 - a['nm'] / max(1, a['alen']), a['good'], a['edits']))
            if keep is not None:
                keep.write(f"{a['q']}\t{a['t']}\t{a['ts']}\t{a['te']}\t{1 - a['nm'] / max(1, a['alen']):.4f}\n")
        return d
    with open(os.path.join(out_dir, 'reads_on_nuclear.tsv'), 'w') as keep:   # where reads sit on the assembly (numt.py)
        keep.write('read\tcontig\tstart\tend\tidentity\n')
        MT, NU = alns(mt_fa, reads_fa), alns(nuc_fa, reads_fa, keep)
    seqs = dict(_fasta(reads_fa))
    gaps = os.path.join(out_dir, 'uncovered_segments.fa')
    with open(gaps, 'w') as g:
        for r, s in seqs.items():
            last, out = 0, []
            for qs, qe in sorted(iv for *_, good, _e in MT.get(r, []) for iv in good):
                if qs - last >= 100:
                    out.append((last, qs))
                last = max(last, qe)
            if len(s) - last >= 100:
                out.append((last, len(s)))
            for a, b in out:
                g.write(f'>{r}|{a}|{b}\n{s[a:b]}\n')
    for a in _paf(f'{minimap2} -t {threads} -cx map-hifi -N 5 --cs {mt_fa} {gaps} 2>/dev/null'):
        r, s0, _ = a['q'].rsplit('|', 2)
        s0 = int(s0)
        MT[r].append((s0 + a['qs'], s0 + a['qe'], a['nm'], 1 - a['nm'] / max(1, a['alen']),
                      [(s0 + x, s0 + y) for x, y in a['good']], s0 + a['edits']))
    counts, source = collections.Counter(), {}
    with open(os.path.join(out_dir, 'read_source.tsv'), 'w') as fh:
        fh.write('read\tnuc_only_bp\tshared_bp\tmt_edits_kb\tnuc_edits_kb\tsource\n')
        for r in seqs:
            m = _mask(iv for *_, good, _e in MT.get(r, []) for iv in good)
            n_hi = _mask(iv for *_, good, _e in NU.get(r, []) for iv in good)
            nuc_only = len(n_hi - m)
            shared = m & _mask((a[0], a[1]) for a in NU.get(r, []))
            mr = _rate(MT.get(r, []), shared) if shared else None
            nr = _rate(NU.get(r, []), shared) if shared else None
            L = len(seqs[r])
            if nuc_only >= FLANK:
                k = 'nuclear_flank'
            elif mr is not None and nr is not None and len(shared) >= MIN_SHARED and nr + DELTA <= mr:
                k = 'nuclear_haplotype'
            elif not m:
                k = 'unaligned'
            elif len(m) < MT_EXPLAINED * L:
                k = 'unexplained'
            else:
                k = 'mt'
            source[r] = k
            counts[k] += 1
            fmt = lambda x: '.' if x is None else f'{x:.2f}'
            fh.write(f'{r}\t{nuc_only}\t{len(shared)}\t{fmt(mr)}\t{fmt(nr)}\t{k}\n')
    return source, counts


def load(path):
    return {l.split('\t')[0]: l.rstrip('\n').split('\t')[-1] for l in open(path) if not l.startswith('read\t')}
