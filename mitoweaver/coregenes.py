"""Auditable core-gene homology on the final graph, independently of Oatk bait selection.

``present`` means a significant, non-boundary-truncated homologous interval on an
actual node or a supported graph walk. It never means an intact CDS, gene function,
or a phased molecule. HMM coverage is measured, never thresholded into completeness.
"""
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from . import graph, junctions, oatk, tools


MIN_LINK_READS = 3
DEFINITIONS = dict(
    present='Credible homologous interval, without visible query-boundary truncation, on a final node or a supported graph walk; not an intact CDS claim.',
    partial='Credible homology is visibly query-boundary-truncated or is supported only by a graph-candidate join.',
    not_detected='No core-profile hit at E <= 1e-10 in the scanned nodes and local walks; not evidence of biological loss or nuclear transfer.',
    dead_end='The nodes carrying the reported homologous evidence include a node end with no >=3-read graph link; recorded separately from sequence status.',
    completeness='not_established: neither profile coverage nor a significant hit establishes an intact CDS, function, or complete mitochondrial genome.',
    path_support='Whole node-walk support counts original IDs from carried read paths; it does not establish observed sequence alleles or their phase.',
    catalogue_coverage='seen/not_seen refers only to the enumerated bounded catalogue; even a complete catalogue does not establish biological absence. A truncated catalogue provides only observed coverage.',
    hit_counts='Scanner records can overlap or repeat a locus in different query windows; hit counts are not gene-copy counts.',
    coordinates='HMMER model/query coordinates are 1-based inclusive; mapped node start/end coordinates are 0-based, end-exclusive.',
)


def profile_lengths(path):
    """The actual model denominator, from the supplied DNA HMM database."""
    lengths, name = {}, None
    with tools.open_text(path) as f:
        for line in f:
            if line.startswith('NAME '):
                name = line.split()[1]
            elif line.startswith('LENG ') and name:
                lengths[name] = int(line.split()[1])
    missing = set(oatk.CORE) - lengths.keys()
    if missing:
        raise ValueError('core profiles missing from database: ' + ', '.join(sorted(missing)))
    return lengths


def _reverse(walk):
    return tuple(graph.flip(m) for m in reversed(walk))


def _contains(path, walk, circular=False):
    if not walk or len(walk) > len(path):
        return False
    path = tuple(tuple(m) if m is not None else None for m in path)
    walk = tuple(tuple(m) for m in walk)
    if len(walk) == 1:
        return walk[0] in path or graph.flip(walk[0]) in path
    orientations = (walk, _reverse(walk))
    ring = path + path[:len(walk) - 1] if circular else path
    return any(ring[i:i + len(walk)] in orientations
               for i in range(len(path) if circular else len(path) - len(walk) + 1))


def _window(g, walk, anchor, flank):
    """A splice-free graph window around an edge, with exact contributed-base coordinates."""
    seq, blocks, boundary = '', [], None
    for i, m in enumerate(walk):
        overlap = 0 if i == 0 else g.links[(walk[i - 1], m)]['ov']
        if overlap < 0 or overlap >= min(g.length(m[0]), g.length(walk[i - 1][0]) if i else g.length(m[0]) + 1):
            return None
        start = len(seq)
        seq += g.oriented(m)[overlap:]
        blocks.append(dict(node=m[0], orient=m[1], qstart=start, qend=len(seq),
                           start=overlap if m[1] == '+' else 0,
                           end=g.length(m[0]) if m[1] == '+' else g.length(m[0]) - overlap, index=i))
        if i == anchor:
            boundary = len(seq)
    left, right = max(0, boundary - flank), min(len(seq), boundary + flank)
    kept = []
    for b in blocks:
        a, z = max(left, b['qstart']), min(right, b['qend'])
        if a >= z:
            continue
        start = b['start'] + a - b['qstart'] if b['orient'] == '+' else b['end'] - (z - b['qstart'])
        end = b['start'] + z - b['qstart'] if b['orient'] == '+' else b['end'] - (a - b['qstart'])
        kept.append(dict(b, qstart=a - left, qend=z - left, start=start, end=end))
    return dict(sequence=seq[left:right], blocks=kept, walk=list(walk), kind='window')


def queries(g, flank, paths=None, mt_reads=None):
    """All nodes, supported edge windows, and bounded contexts occurring on provided read paths.

    No combinations of independent choices are enumerated. Unusual overlaps which cannot
    be mapped unambiguously are recorded as skipped instead of synthesising sequence.
    """
    records, skipped = {}, set()
    for n in sorted(g.seq):
        records['N_' + n] = dict(sequence=g.seq[n], kind='node', walk=[(n, '+')],
                                blocks=[dict(node=n, orient='+', start=0, end=g.length(n),
                                             qstart=0, qend=g.length(n), index=0)])
    valid = lambda a, b: (a, b) in g.links and g.links[a, b]['reads'] >= MIN_LINK_READS
    def add(walk, anchor):
        record = _window(g, tuple(walk), anchor, flank)
        if record is None:
            skipped.add(tuple(walk))
            return
        key = json.dumps([record['walk'], record['blocks']], sort_keys=True)
        records['W_' + hashlib.sha256(key.encode()).hexdigest()[:24]] = record
    done = set()
    for a, b in sorted(g.links):
        key = min((a, b), (graph.flip(b), graph.flip(a)))
        if key not in done and valid(a, b):
            done.add(key)
            add(key, 0)
    if paths is not None:
        mt_reads = set(paths) if mt_reads is None else mt_reads
        seen_contexts = set()
        for read, path in paths.items():
            if read not in mt_reads:
                continue
            for i in range(len(path) - 1):
                if path[i] is None or path[i + 1] is None or not valid(path[i], path[i + 1]):
                    continue
                lo, hi = i, i + 1
                span = g.length(path[lo][0])
                while lo and span < flank and path[lo - 1] and valid(path[lo - 1], path[lo]):
                    span += max(0, g.length(path[lo - 1][0]) - g.links[path[lo - 1], path[lo]]['ov'])
                    lo -= 1
                span = g.length(path[hi][0]) - g.links[path[i], path[hi]]['ov']
                while hi + 1 < len(path) and span < flank and path[hi + 1] and valid(path[hi], path[hi + 1]):
                    span += max(0, g.length(path[hi + 1][0]) - g.links[path[hi], path[hi + 1]]['ov'])
                    hi += 1
                context = (tuple(path[lo:hi + 1]), i - lo)
                if context not in seen_contexts:
                    seen_contexts.add(context)
                    add(*context)
    return records, [list(w) for w in sorted(skipped)]


def _read_support(paths, mt_reads):
    paths = {} if paths is None else paths
    mt_reads = set(paths) if mt_reads is None else mt_reads
    by_node = collections.defaultdict(set)
    for read, path in paths.items():
        if read in mt_reads:
            for node in {m[0] for m in path if m}:
                by_node[node].add(read)
    cache = {}
    def count(walk):
        key = min(tuple(walk), _reverse(walk))
        if key not in cache:
            cache[key] = len({r.rsplit('#', 1)[0] for r in by_node.get(walk[0][0], ())
                              if _contains(paths[r], walk)})
        return cache[key]
    return count


def parse_hits(table, records, g, paths=None, mt_reads=None):
    """Retain every reported core hit, with significance, clipping and graph provenance."""
    support, ends = _read_support(paths, mt_reads), junctions.link_neighbours(g)
    hits = []
    with open(table) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            x = line.split()
            if len(x) < 15:
                raise ValueError('malformed nhmmscan table row: ' + line.rstrip())
            if x[0] not in oatk.CORE:
                continue
            record = records[x[2]]
            hf, ht, af, at, ef, et, model_length = map(int, x[4:11])
            strand, evalue = x[11], float(x[12])
            if strand not in ('+', '-') or not math.isfinite(evalue) or evalue < 0:
                raise ValueError('invalid nhmmscan strand/E-value: ' + line.rstrip())
            length = len(record['sequence'])
            if not (1 <= hf <= ht <= model_length and 1 <= min(af, at, ef, et) <= max(af, at, ef, et) <= length):
                raise ValueError('nhmmscan coordinates outside model/query: ' + line.rstrip())
            low, high = min(af, at) - 1, max(af, at)
            locations, indices = [], []
            for block in record['blocks']:
                a, b = max(low, block['qstart']), min(high, block['qend'])
                if a >= b:
                    continue
                start = block['start'] + a - block['qstart'] if block['orient'] == '+' else block['end'] - (b - block['qstart'])
                end = block['start'] + b - block['qstart'] if block['orient'] == '+' else block['end'] - (a - block['qstart'])
                locations.append(dict(node=block['node'], start=start, end=end,
                                      strand=block['orient'] if strand == '+' else graph.FLIP[block['orient']]))
                indices.append(block['index'])
            walk = tuple(tuple(m) for m in record['walk'][min(indices):max(indices) + 1])
            whole_reads = support(walk)
            exact = all(g.links[a, b]['ov'] == 0 or g.oriented(a)[-g.links[a, b]['ov']:] == g.oriented(b)[:g.links[a, b]['ov']]
                        for a, b in zip(walk, walk[1:]))
            cross = len(walk) > 1
            candidate = cross and (whole_reads < MIN_LINK_READS or not exact)
            # HMM coordinates follow gene orientation; envelopes may face either sequence end.
            clipped_start = hf > 1 and (ef == 1 if strand == '+' else ef == length)
            clipped_end = ht < model_length and (et == length if strand == '+' else et == 1)
            truncated = clipped_start or clipped_end
            node_ends = {n: {end: sum(k for k in ends.get((n, end), {}).values() if k >= MIN_LINK_READS)
                             for end in ('H', 'T')} for n in {m[0] for m in walk}}
            dead_nodes = sorted(n for n, counts in node_ends.items() if not all(counts.values()))
            hits.append(dict(gene=x[0], query=x[2], hmm_from=hf, hmm_to=ht, model_length=model_length,
                             model_fraction=(ht - hf + 1) / model_length, query_from=af, query_to=at,
                             envelope_from=ef, envelope_to=et, query_length=length, strand=strand,
                             evalue=evalue, score=float(x[13]), credible=evalue <= oatk.CORE_E,
                             boundary_truncated=truncated, clipped_model_start=clipped_start,
                             clipped_model_end=clipped_end, locations=locations, walk=list(walk),
                             cross_node=cross, whole_walk_reads=whole_reads, join_exact=exact,
                             evidence='graph_candidate' if candidate else ('read_supported_graph_walk' if cross else 'final_graph_node'),
                             sequence_status='partial' if candidate or truncated else 'present',
                             node_end_reads=node_ends, dead_end_nodes=dead_nodes,
                             completeness='not_established', circuit_coverage='not_assessed'))
    # Stable IDs refer to retained scanner records; no union of disconnected hits upgrades a status.
    hits.sort(key=lambda h: (h['gene'], h['evalue'], h['query'], h['query_from'], h['hmm_from']))
    for i, hit in enumerate(hits, 1):
        hit['id'] = f'H{i}'
    return hits


def summarise(hits, lengths):
    rows = []
    for gene in oatk.CORE:
        credible = [h for h in hits if h['gene'] == gene and h['credible']]
        present = [h for h in credible if h['sequence_status'] == 'present']
        chosen = present or credible
        status = 'present' if present else ('partial' if credible else 'not_detected')
        dead = {bool(h['dead_end_nodes']) for h in chosen}
        structure = 'mixed' if len(dead) > 1 else ('dead-end' if dead == {True} else ('connected' if dead else 'not_detected'))
        rows.append(dict(gene=gene, sequence_status=status, structure_status=structure,
                         status='dead-end' if status == 'present' and structure == 'dead-end' else status,
                         completeness='not_established', model_length=lengths[gene],
                         best_hit_model_fraction=max((h['model_fraction'] for h in credible), default=0),
                         hits=[h['id'] for h in credible], nodes=sorted({p['node'] for h in credible for p in h['locations']}),
                         model_intervals=sorted({(h['hmm_from'], h['hmm_to']) for h in credible}),
                         cross_node=any(h['cross_node'] for h in credible),
                         graph_candidate_hits=sum(h['evidence'] == 'graph_candidate' for h in credible),
                         boundary_truncated_hits=sum(h['boundary_truncated'] for h in credible),
                         circuit_coverage='not_assessed'))
    return rows


def _write(out, doc):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.core-tables-', dir=out) as staging:
        staging = Path(staging)
        for name, records in [('core_genes.tsv', doc['genes']), ('core_gene_hits.tsv', doc['hits'])]:
            columns = list(records[0]) if records else ['id', 'gene', 'credible']
            with (staging / name).open('w') as f:
                writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                for record in records:
                    writer.writerow({k: json.dumps(v, separators=(',', ':'), sort_keys=True) if isinstance(v, (dict, list, tuple)) else v
                                     for k, v in record.items()})
        doc['file_sha256'] = {name: hashlib.sha256((staging / name).read_bytes()).hexdigest()
                              for name in ('core_genes.tsv', 'core_gene_hits.tsv')}
        for name in ('queries.fa', 'query_maps.json', 'nhmmscan.tbl'):
            path = out / 'core_gene_scan' / name
            if path.exists():
                doc['file_sha256']['core_gene_scan/' + name] = hashlib.sha256(path.read_bytes()).hexdigest()
        (staging / 'core_genes.json').write_text(json.dumps(doc, indent=1) + '\n')
        for name in ('core_genes.tsv', 'core_gene_hits.tsv', 'core_genes.json'):
            os.replace(staging / name, out / name)
    return {k: v for k, v in doc.items() if k != 'hits'}


def run(g, out_dir, nhmmscan='nhmmscan', db_dir=None, lineage='angiosperm', threads=8, paths=None, mt_reads=None):
    """Scan final graph homology; failures raise, never become fabricated not-detected calls."""
    if isinstance(g, (str, Path)):
        seq, links, _ = graph.read_gfa(str(g), link_tag='EC')
        g = graph.UFG(seq, links)
    binary = shutil.which(nhmmscan)
    if not binary:
        raise FileNotFoundError('final graph core-gene annotation requires nhmmscan: ' + nhmmscan)
    db_dir = db_dir or tools.oatk_db()
    if not db_dir:
        raise FileNotFoundError('final graph core-gene annotation requires the pressed OatkDB profiles (--oatk-db)')
    database = Path(db_dir) / f'{lineage}_mito.fam'
    lengths = profile_lengths(database)
    flank = max(lengths[g] for g in oatk.CORE)
    records, skipped = queries(g, flank, paths, mt_reads)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.core-scan-', dir=out) as staging:
        staging = Path(staging)
        fasta, table = staging / 'queries.fa', staging / 'nhmmscan.tbl'
        with fasta.open('w') as f:
            for name, record in records.items():
                f.write(f'>{name}\n{record["sequence"]}\n')
        with (staging / 'nhmmscan.stderr.log').open('w') as err:
            if records:
                try:
                    subprocess.run([binary, '--cpu', str(threads), '--noali', '--tblout', str(table), '-o',
                                    str(staging / 'nhmmscan.log'), str(database), str(fasta)], check=True, stderr=err)
                except subprocess.CalledProcessError as error:
                    err.flush()
                    detail = (staging / 'nhmmscan.stderr.log').read_text().strip()
                    raise RuntimeError(f'nhmmscan failed ({error.returncode}): {detail}') from error
            else:
                table.write_text('# No sequence in the final graph.\n')
                (staging / 'nhmmscan.log').write_text('No sequence in the final graph; no HMM scan was run.\n')
        hits = parse_hits(table, records, g, paths, mt_reads)
        if any(h['model_length'] != lengths[h['gene']] for h in hits):
            raise ValueError('nhmmscan model lengths disagree with the supplied profile database')
        # Keep query maps beside the results; a failed scanner cannot damage a previous audit bundle.
        maps = {q: {k: v for k, v in r.items() if k != 'sequence'} for q, r in records.items()}
        (staging / 'query_maps.json').write_text(json.dumps(maps, indent=1) + '\n')
        audit = out / 'core_gene_scan'
        audit.mkdir(exist_ok=True)
        for name in ('queries.fa', 'query_maps.json', 'nhmmscan.tbl', 'nhmmscan.log', 'nhmmscan.stderr.log'):
            os.replace(staging / name, audit / name)
    rows = summarise(hits, lengths)
    doc = dict(schema='mitoweaver-core-gene-homology-1', status='done', definitions=DEFINITIONS, genes=rows, hits=hits,
               core_genes_of=len(oatk.CORE), detected=sum(r['sequence_status'] != 'not_detected' for r in rows),
               present=sum(r['sequence_status'] == 'present' for r in rows),
               partial=sum(r['sequence_status'] == 'partial' for r in rows),
               not_detected=[r['gene'] for r in rows if r['sequence_status'] == 'not_detected'],
               dead_end=[r['gene'] for r in rows if r['structure_status'] == 'dead-end'],
               completeness='not_established', catalogue_status='not_assessed',
               scan=dict(profile=str(database), profile_sha256=hashlib.sha256(database.read_bytes()).hexdigest(),
                         threshold_e=oatk.CORE_E, local_flank=flank, node_queries=len(g.seq),
                         window_queries=len(records) - len(g.seq), whole_path_support_provided=paths is not None,
                         skipped_unmappable_walks=skipped),
               files=dict(genes='core_genes.tsv', hits='core_gene_hits.tsv', evidence='core_genes.json', scan='core_gene_scan/'))
    return _write(out, doc)


def clear_circuits(out_dir):
    """Republish cached scan evidence without coverage from a previous catalogue run."""
    out = Path(out_dir)
    doc = json.loads((out / 'core_genes.json').read_text())
    for row in doc['hits'] + doc['genes']:
        row['circuit_coverage'] = 'not_assessed'
    doc['catalogue_status'] = 'not_assessed'
    doc.pop('catalogue_scope', None)
    return _write(out, doc)


def add_circuits(out_dir, circuits_tsv, truncated=False):
    """Add coverage by enumerated circuits without rerunning annotation or claiming completeness."""
    out = Path(out_dir)
    doc = json.loads((out / 'core_genes.json').read_text())
    with open(circuits_tsv) as f:
        circuits = [(r['circuit'], int(r['layer']), [(m[:-1], m[-1]) for m in r['node_walk'].split(',')])
                    for r in csv.DictReader(f, delimiter='\t')]
    coverage = {}
    for hit in doc['hits']:
        key = min(tuple(tuple(m) for m in hit['walk']), _reverse(hit['walk']))
        if key not in coverage:
            covered = [(cid, layer) for cid, layer, walk in circuits if _contains(walk, key, circular=True)]
            coverage[key] = dict(layer0=sum(layer == 0 for _, layer in covered),
                                 higher_layer=sum(layer > 0 for _, layer in covered),
                                 examples=[cid for cid, _ in covered[:20]])
        hit['circuit_coverage'] = coverage[key]
    by_id = {h['id']: h for h in doc['hits']}
    for row in doc['genes']:
        found = [by_id[i]['circuit_coverage'] for i in row['hits']]
        row['circuit_coverage'] = dict(layer0='seen' if any(x['layer0'] for x in found) else 'not_seen',
                                       higher_layer='seen' if any(x['higher_layer'] for x in found) else 'not_seen',
                                       scope='enumerated_catalogue_only')
    doc['catalogue_status'] = 'truncated' if truncated else ('complete' if circuits else 'empty')
    doc['catalogue_scope'] = 'enumerated_catalogue_only'
    return _write(out, doc)
