"""mw chimeric: candidate ORFs of some samples that a reference set of normal cytoplasms lacks, chimeric ones flagged
and grouped into families (0.9.20). This is a cohort step: the reference set is the user's choice, never built in.

mw chimeric -r REFERENCE_LIST [-t 8] OUT1 [OUT2 ...] > chimeric_orfs.tsv

REFERENCE_LIST has one MitoWeaver output directory per line: samples whose cytoplasm counts as normal (e.g. fertile lines of
the same lineage as the targets: wild-population divergence alone makes ORFs 'absent' from a distant reference).
Samples are identified by the real path of their directory, not by name. A target that is also in the reference
list is never compared with itself, in either the graph test or the read test.

Per target sample (its orfs.tsv, read_supported ORFs only):
  local homology   blastn of each ORF against the mt graph nodes of the other reference samples: bases covered by
                   hits >= 40 bp at >= 95 % (id95_bp) and at >= 80 % (hom80_bp).
                   absent_bp = length - id95_bp; novel_bp = length - hom80_bp.
  complete structure   blastn against windows of every reference graph (orfs.windows, which spells across links): a
                   reference has the ORF when one HSP covers >= 95 % of it at >= 95 % with <= 10 gap bases.
                   complete_in_reference_graphs lists those references.
  kept             absent_bp >= MIN_BP, or no reference graph has the complete ORF. The second rule catches ORFs
                   assembled from pieces that each exist in some reference (a rearranged join).
  chimeric         hom80_bp >= MIN_BP and novel_bp >= MIN_BP: part recognisably from the normal mt, part from nowhere
                   in it (the structure of the rice CMS genes WA352, orf79, CW-orf307, D1-orf182).
  rearranged       every part is homologous (novel_bp < MIN_BP), but no reference graph has the whole ORF.
  reference reads  each kept ORF is also searched in every other reference sample's own candidate reads, with the
                   per-sample structure rule (orfs.read_hits; >= 5 mt reads, >= 10 per 1,000 mt reads).
                   in_reference_by_reads: references whose reads carry the ORF although their graph does not show it.
                   reference_reads_unchecked: references whose reads could not be checked, with the reason
                   (no_candidate_reads, minimap2_failed). 'Not detected' means checked, not unchecked.
  families         single linkage of the kept ORFs of all targets: blastn >= 90 % identity over >= 80 % of the shorter.
The table is a candidate list. An ORF with in_reference_by_reads or complete_in_reference_graphs is not
cytoplasm-specific. Known CMS genes are named downstream (outside MitoWeaver): MitoWeaver only reports structure and reads.
Exit status 1 when a reference read check failed (the table is still written, the failure recorded per row).
Target ORFs require a completed stage and content provenance for the current graph, source table, candidate reads,
and ORF table. Legacy, failed, missing or stale provenance is rejected; rerun mw to regenerate the ORF stage.
"""
import argparse
import collections
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

from . import orfs as O
from . import orf_provenance

MIN_BP, FAM_ID, FAM_COVER = 60, 90.0, 0.8
COMPLETE_COVER, COMPLETE_ID, COMPLETE_GAPS = 0.95, 95.0, 10
COLUMNS = ['family', 'sample', 'orf', 'codons', 'kd_max', 'tm_like', 'spans_link', 'link_junctions', 'mt_reads_structure',
           'dose_per_1000_mt', 'hom80_bp', 'id95_bp', 'absent_bp', 'novel_bp', 'complete_in_reference_graphs',
           'chimeric', 'rearranged', 'in_reference_by_reads', 'reference_reads_unchecked', 'nt', 'protein']


def _sample(d):
    try:
        return json.load(open(os.path.join(d, 'mitoweaver.json')))['sample']
    except (OSError, KeyError, ValueError, TypeError):
        return os.path.basename(os.path.abspath(d.rstrip('/')))


def _key(d):
    return os.path.realpath(d.rstrip('/'))


def _candidates(d):
    """Prefer the ORF stage's actual reads over a possibly retained work/candidates.fa.
    Legacy references without ORF results can still use their candidate file or --reads input."""
    try:
        doc = json.load(open(os.path.join(d, 'mitoweaver.json')))
    except (OSError, ValueError):
        doc = {}
    if not isinstance(doc, dict) or not isinstance(doc.get('results', {}), dict):
        return None
    result = doc.get('results', {}).get('orfs')
    if result is not None and not isinstance(result, dict):
        return None
    if result is not None and 'candidate_reads' in result:
        recorded = result['candidate_reads']
        return recorded if isinstance(recorded, str) and recorded and os.path.isfile(recorded) else None
    inputs = doc.get('inputs', {})
    if not isinstance(inputs, dict):
        return None
    for p in (os.path.join(d, 'work', 'candidates.fa'),
              inputs.get('reads', {}).get('path') if isinstance(inputs.get('reads'), dict) else inputs.get('reads')):
        if isinstance(p, str) and p and os.path.isfile(p):
            return p
    return None


def coverage(blast_lines, lengths, own=None):
    """blastn outfmt '6 qseqid sseqid pident length qstart qend' -> {query: (hom80_bp, id95_bp)}. Subjects are named
    <reference index>|node; hits to the query's own sample (own {query: reference index}) are ignored."""
    c80 = {q: bytearray(n) for q, n in lengths.items()}
    c95 = {q: bytearray(n) for q, n in lengths.items()}
    for line in blast_lines:
        f = line.rstrip('\n').split('\t')
        if len(f) < 6:
            continue
        q, sid, pid, ln, qs, qe = f[0], f[1], float(f[2]), int(f[3]), int(f[4]), int(f[5])
        if ln < 40 or (own and sid.split('|')[0] == own.get(q)):
            continue
        a, b = min(qs, qe) - 1, max(qs, qe)
        for arr, cut in ((c80[q], 80), (c95[q], 95)):
            if pid >= cut:
                arr[a:b] = b'\x01' * (b - a)
    return {q: (sum(c80[q]), sum(c95[q])) for q in lengths}


def complete_in(blast_lines, lengths, own=None):
    """blastn outfmt '6 qseqid sseqid pident length qstart qend gaps' against reference windows (subjects
    <reference index>|window) -> {query: set(reference index)} with one HSP over the whole ORF"""
    out = collections.defaultdict(set)
    for line in blast_lines:
        f = line.rstrip('\n').split('\t')
        if len(f) < 7:
            continue
        q, ref = f[0], f[1].split('|')[0]
        if own and ref == own.get(q):
            continue
        qs, qe = sorted((int(f[4]), int(f[5])))
        if float(f[2]) >= COMPLETE_ID and qe - qs + 1 >= COMPLETE_COVER * lengths[q] and int(f[6]) <= COMPLETE_GAPS:
            out[q].add(ref)
    return out


def classify(length, hom80, id95, complete=False):
    absent, novel = length - id95, length - hom80
    return dict(hom80_bp=hom80, id95_bp=id95, absent_bp=absent, novel_bp=novel,
                kept=absent >= MIN_BP or not complete, chimeric=int(hom80 >= MIN_BP and novel >= MIN_BP),
                rearranged=int(not complete and novel < MIN_BP))


def families(blast_lines, n):
    """single linkage over n sequences named 0..n-1: >= FAM_ID % over >= FAM_COVER of the shorter -> group per index"""
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for line in blast_lines:
        f = line.rstrip('\n').split('\t')
        if len(f) < 6:
            continue
        a, b, pid, ln, ql, sl = int(f[0]), int(f[1]), float(f[2]), int(f[3]), int(f[4]), int(f[5])
        if pid >= FAM_ID and ln >= FAM_COVER * min(ql, sl):
            par[find(a)] = find(b)
    return [find(i) for i in range(n)]


def _blast(blastn, query, subject_args, fmt, threads):
    return subprocess.run([blastn, '-task', 'blastn', '-query', query, *subject_args, '-outfmt', fmt, '-evalue', '1e-5',
                           '-max_target_seqs', '5000', '-num_threads', str(threads)],
                          capture_output=True, text=True, check=True).stdout.splitlines()


def reference_reads(minimap2, query, reads, sources, junctions, threads, log):
    """-> {query index: read_supported} of one reference's reads; raises RuntimeError when minimap2 fails"""
    hom, struct = O.read_hits(O.map_reads(minimap2, query, reads, threads, log), junctions)
    probe = [dict(orf=k) for k in junctions]
    O.support(probe, hom, struct, sources)
    return {x['orf']: x['read_supported'] for x in probe}


def main(argv):
    ap = argparse.ArgumentParser(prog='mw chimeric', description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-r', '--reference', required=True, metavar='LIST',
                    help='file: one MitoWeaver output directory per line, the normal-cytoplasm reference set')
    ap.add_argument('outs', nargs='+', metavar='OUT', help='MitoWeaver output directories of the samples to search')
    ap.add_argument('-t', '--threads', type=int, default=8)
    ap.add_argument('--log-dir', metavar='DIR', help='keep minimap2 / BLAST logs here (default: a temporary directory, '
                    'whose logs are printed on failure)')
    ap.add_argument('--blastn', default='blastn')
    ap.add_argument('--makeblastdb', default='makeblastdb')
    ap.add_argument('--minimap2', default='minimap2')
    a = ap.parse_args(argv)
    for exe in (a.blastn, a.makeblastdb, a.minimap2):
        if not shutil.which(exe):
            ap.error(f'{exe}: not found (mw chimeric needs BLAST+ and minimap2)')
    refs = [l.strip() for l in open(a.reference) if l.strip() and not l.startswith('#')]
    for d in refs + a.outs:
        if not os.path.isfile(os.path.join(d, 'mt_graph.gfa')):
            ap.error(f'{d}: no mt_graph.gfa (not a MitoWeaver output directory)')
    for d in a.outs:
        if not os.path.isfile(os.path.join(d, 'orfs.tsv')):
            ap.error(f'{d}: no orfs.tsv (run mw to generate the ORF table)')
        try:
            orf_provenance.require_verified(d)
        except orf_provenance.ProvenanceError as e:
            ap.error(str(e))
    tmp = tempfile.mkdtemp(prefix='mitoweaver_chimeric_')
    logs = a.log_dir or tmp
    os.makedirs(logs, exist_ok=True)
    try:
        return _run(a, refs, tmp, logs)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _run(a, refs, tmp, logs):
    ref_keys = []                                         # reference index -> (key, display name, directory)
    for d in refs:
        k = _key(d)
        if k not in {x[0] for x in ref_keys}:
            ref_keys.append((k, _sample(d), d))
    rid = {k: str(i) for i, (k, _, _) in enumerate(ref_keys)}
    nodes, wins = os.path.join(tmp, 'ref_nodes.fa'), os.path.join(tmp, 'ref_windows.fa')
    with open(nodes, 'w') as f, open(wins, 'w') as g:
        for i, (k, _, d) in enumerate(ref_keys):
            seq, links = O.read_gfa(os.path.join(d, 'mt_graph.gfa'))
            for n, x in seq.items():
                f.write(f'>{i}|{n}\n{x}\n')
            for j, (s, _) in enumerate(O.windows(seq, links).values()):
                g.write(f'>{i}|w{j}\n{s}\n')
    for fa, db in ((nodes, 'refdb'), (wins, 'refwin')):
        subprocess.run([a.makeblastdb, '-in', fa, '-dbtype', 'nucl', '-out', os.path.join(tmp, db)], check=True,
                       capture_output=True)
    kept = []
    for d in a.outs:
        s, own = _sample(d), rid.get(_key(d))
        rows = [r for r in csv.DictReader(open(os.path.join(d, 'orfs.tsv')), delimiter='\t') if r['read_supported'] == '1']
        if not rows:
            continue
        q = os.path.join(tmp, 'q.fa')
        with open(q, 'w') as f:
            for r in rows:
                f.write(f">{r['orf']}\n{r['nt']}\n")
        lengths = {r['orf']: len(r['nt']) for r in rows}
        owner = {r['orf']: own for r in rows} if own is not None else None
        cov = coverage(_blast(a.blastn, q, ['-db', os.path.join(tmp, 'refdb')],
                              '6 qseqid sseqid pident length qstart qend', a.threads), lengths, owner)
        comp = complete_in(_blast(a.blastn, q, ['-db', os.path.join(tmp, 'refwin')],
                                  '6 qseqid sseqid pident length qstart qend gaps', a.threads), lengths, owner)
        for r in rows:
            c = classify(lengths[r['orf']], *cov[r['orf']], complete=bool(comp.get(r['orf'])))
            if c.pop('kept'):
                kept.append(dict(r, sample=s, _own=own, **c,
                                 complete_in_reference_graphs=','.join(ref_keys[int(x)][1] for x in sorted(comp.get(r['orf'], ()), key=int)) or '.'))
        print(f'{s}: {len(rows)} read-supported ORFs, {sum(k["sample"] == s for k in kept)} kept as candidates',
              file=sys.stderr)
    w = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, delimiter='\t', extrasaction='ignore')
    if not kept:
        w.writeheader()
        return 0
    q = os.path.join(tmp, 'kept.fa')
    with open(q, 'w') as f:
        for i, k in enumerate(kept):
            f.write(f">{i}\n{k['nt']}\n")
    junctions = {str(i): O.parse_junctions(k.get('link_junctions', '.')) for i, k in enumerate(kept)}
    seen_in, unchecked, failed = collections.defaultdict(list), collections.defaultdict(list), False
    for i, (key, s, d) in enumerate(ref_keys):
        mine = {str(j) for j, k in enumerate(kept) if k['_own'] != str(i)}      # never a target's own reads
        reads, rtsv = _candidates(d), os.path.join(d, 'reads.tsv')
        if not reads or not os.path.isfile(rtsv):
            print(f'reference {s}: candidate reads not found (work/ deleted?); its reads not checked', file=sys.stderr)
            for j in mine:
                unchecked[j].append(f'{s}:no_candidate_reads')
            continue
        sources = {r['read']: r['source'] for r in csv.DictReader(open(rtsv), delimiter='\t')}
        log = os.path.join(logs, f'reference_{i}.minimap2.log')
        try:
            res = reference_reads(a.minimap2, q, reads, sources, junctions, a.threads, log)
        except RuntimeError as e:
            failed = True
            print(f'reference {s}: {e}\n' + open(log).read()[-2000:], file=sys.stderr)
            for j in mine:
                unchecked[j].append(f'{s}:minimap2_failed')
            continue
        for j in mine:
            if res.get(j):
                seen_in[j].append(s)
    fam = families(_blast(a.blastn, q, ['-subject', q], '6 qseqid sseqid pident length qlen slen', 1), len(kept))
    groups = collections.defaultdict(list)
    for i, g in enumerate(fam):
        groups[g].append(i)
    order = sorted(groups, key=lambda g: (-len({kept[i]['sample'] for i in groups[g]}), min(groups[g])))
    name = {g: f'F{j + 1:03d}' for j, g in enumerate(order)}
    w.writeheader()
    for g in order:
        for i in groups[g]:
            w.writerow(dict(kept[i], family=name[g], in_reference_by_reads=','.join(seen_in[str(i)]) or '.',
                            reference_reads_unchecked=','.join(unchecked[str(i)]) or '.'))
    return 1 if failed else 0
