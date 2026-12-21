"""Supplement primary Oatk recruitment bait with auditable, sample-local graph evidence.

This does not choose a new primary assembly, change source rules, or establish gene
completeness. Candidate names and coordinates always belong to one Oatk attempt.
"""
import collections
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import tempfile

from . import graph, oatk


ARTIFACTS = dict(mt='.mito.ctg.fasta', pt='.pltd.ctg.fasta', mito_graph='.mito.gfa',
                 pltd_graph='.pltd.gfa', unitigs_graph='.utg.final.gfa', annot_mito='.annot_mito.txt')


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_if_changed(path, content):
    """Keep content-identical outputs' mtimes, so downstream recruitment can be reused."""
    path = Path(path)
    content = content.encode() if isinstance(content, str) else content
    if path.exists() and path.read_bytes() == content:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.' + path.name, delete=False) as f:
        temporary = f.name
        f.write(content)
    os.replace(temporary, path)


def artifacts(prefix):
    return {name: str(prefix) + suffix for name, suffix in ARTIFACTS.items()}


def _gfa(path):
    seq, depth = {}, {}
    with open(path) as f:
        for line in f:
            if not line.startswith('S\t'):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) < 3 or not x[1] or x[1] in seq or not re.fullmatch('[ACGTNacgtn]+', x[2]):
                raise ValueError(f'invalid or duplicate GFA sequence in {path}: {x[:2]}')
            seq[x[1]] = x[2].upper()
            value = next((float(v[5:]) for v in x[3:] if v.startswith('SC:f:')), None)
            if value is not None and (not math.isfinite(value) or value < 0):
                raise ValueError(f'invalid GFA depth in {path}: {x[1]}')
            depth[x[1]] = value
    return seq, depth


def _contigs(path):
    seq, paths, name, chunks = {}, set(), None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    seq[name] = ''.join(chunks).upper()
                name, chunks = line[1:].split()[0], []
                if name in seq:
                    raise ValueError(f'duplicate Oatk contig name in {path}: {name}')
                match = re.search(r'\bpath=(\S+)', line)
                if not match:
                    raise ValueError(f'contig has no unitig path in {path}: {name}')
                for node in match[1].split(','):
                    if len(node) < 2 or node[-1] not in '+-':
                        raise ValueError(f'invalid contig path in {path}: {node}')
                    paths.add(node[:-1])
            else:
                chunks.append(line.strip())
    if name is not None:
        seq[name] = ''.join(chunks).upper()
    if any(not re.fullmatch('[ACGTN]+', s) for s in seq.values()):
        raise ValueError(f'invalid Oatk contig sequence in {path}')
    return seq, paths


def _annotation(path, sequences):
    hits, lengths = [], {}
    with open(path) as f:
        for line_no, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            x = line.split()
            if x[0] not in oatk.CORE:
                continue
            if len(x) < 15 or x[2] not in sequences:
                raise ValueError(f'core annotation has no matching final unitig: {path}:{line_no}')
            hf, ht, af, at, ef, et, model = map(int, x[4:11])
            evalue, score = float(x[12]), float(x[13])
            if not (1 <= hf <= ht <= model and
                    1 <= min(af, at, ef, et) <= max(af, at, ef, et) <= len(sequences[x[2]]) and
                    x[11] in '+-' and math.isfinite(evalue) and evalue >= 0 and math.isfinite(score)):
                raise ValueError(f'core annotation coordinate/value mismatch: {path}:{line_no}')
            if x[0] in lengths and lengths[x[0]] != model:
                raise ValueError(f'inconsistent profile length for {x[0]} in {path}')
            lengths[x[0]] = model
            hits.append(dict(gene=x[0], node=x[2], hmm_from=hf, hmm_to=ht, model_length=model,
                             query_from=af, query_to=at, envelope_from=ef, envelope_to=et,
                             strand=x[11], evalue=evalue, score=score, credible=evalue <= oatk.CORE_E,
                             annotation_line=line_no))
    return hits


def _union(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def _subtract(intervals, existing):
    """1-based inclusive model intervals, not nucleotide lengths or evidence of a complete gene."""
    out = []
    for a, b in _union(intervals):
        last = a
        for x, y in _union(existing):
            if y < last or x > b:
                continue
            if x > last:
                out.append((last, x - 1))
            last = max(last, y + 1)
        if last <= b:
            out.append((last, b))
    return out


def _sequence_key(sequence):
    return hashlib.sha256(min(sequence, graph.rc(sequence)).encode()).hexdigest()


def _inspect(attempt):
    files = artifacts(attempt['prefix'])
    absent = [name for name in ('mito_graph', 'pltd_graph', 'unitigs_graph', 'annot_mito')
              if not Path(files[name]).is_file()]
    if absent:
        raise ValueError('required attempt artifacts unavailable: ' + ', '.join(absent))
    seq, depth = _gfa(files['unitigs_graph'])
    mito, _ = _gfa(files['mito_graph'])
    pltd, _ = _gfa(files['pltd_graph'])
    for organelle, nodes in [('mito', mito), ('pltd', pltd)]:
        for node, sequence in nodes.items():
            if node not in seq or seq[node] != sequence:
                raise ValueError(f'{organelle} graph disagrees with final unitig sequence: {node}')
    contigs, selected_nodes = _contigs(files['mt']) if Path(files['mt']).is_file() else ({}, set())
    if not selected_nodes <= mito.keys():
        raise ValueError('mt contig path has nodes absent from its attempt mito graph: ' +
                         ', '.join(sorted(selected_nodes - mito.keys())))
    hits = _annotation(files['annot_mito'], seq)
    return dict(sequences=seq, depth=depth, mito=set(mito), pltd=set(pltd), contigs=contigs,
                path_nodes=selected_nodes, hits=hits, files=files)


def prepare(attempts, selected, out_dir):
    """Return recruitment bait and a ledger; primary selected mt/pt remain the source baseline.

    Missing or inconsistent evidence is explicitly unavailable and cannot admit nodes.
    When the selected baseline is unavailable, no attempt is allowed to guess its absence.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if len({a['c_factor'] for a in attempts}) != len(attempts):
        raise ValueError('Oatk attempt factors must be unique within one sample')
    if not any(a['c_factor'] == selected['c_factor'] and Path(a['prefix']).resolve() == Path(selected['prefix']).resolve()
               for a in attempts):
        raise ValueError('selected primary must refer to one recorded Oatk attempt')
    if Path(selected['mt']).resolve() != Path(artifacts(selected['prefix'])['mt']).resolve():
        raise ValueError('selected primary contigs disagree with the recorded attempt prefix')
    scans, attempts_audit = {}, []
    for attempt in attempts:
        attempt_id = f"c{attempt['c_factor']}"
        record = dict(attempt, attempt_id=attempt_id, artifacts=artifacts(attempt['prefix']))
        try:
            scan = _inspect(attempt)
            scans[attempt_id] = scan
            record.update(status='available', core_hits=scan['hits'])
        except (ValueError, OSError) as error:
            record.update(status='unavailable', reason=str(error), core_hits=[])
        record['artifact_sha256'] = {name: sha256(path) for name, path in record['artifacts'].items()
                                     if Path(path).is_file()}
        attempts_audit.append(record)
    # Intervals of different models are not a common coordinate system. Quarantine
    # every affected attempt rather than choosing whichever model was seen first.
    model_lengths = collections.defaultdict(set)
    for scan in scans.values():
        for hit in scan['hits']:
            model_lengths[hit['gene']].add(hit['model_length'])
    inconsistent = {gene for gene, lengths in model_lengths.items() if len(lengths) > 1}
    if inconsistent:
        for record in attempts_audit:
            if any(h['gene'] in inconsistent for h in record['core_hits']):
                scans.pop(record['attempt_id'], None)
                record.update(status='unavailable', reason='different profile coordinate systems across attempts: ' +
                              ', '.join(sorted(inconsistent)))
    primary_id = f"c{selected['c_factor']}"
    baseline = scans.get(primary_id)
    covered = collections.defaultdict(list)
    known_sequences = {}
    if baseline:
        for hit in baseline['hits']:
            if hit['credible'] and hit['node'] in baseline['path_nodes']:
                covered[hit['gene']].append((hit['hmm_from'], hit['hmm_to']))
        for node in baseline['path_nodes']:
            known_sequences[_sequence_key(baseline['sequences'][node])] = 'primary_path:' + node
        for name, sequence in baseline['contigs'].items():
            known_sequences[_sequence_key(sequence)] = 'primary_contig:' + name
    covered = {gene: _union(iv) for gene, iv in covered.items()}
    candidates, additions, extra_genes = [], [], set()
    for attempt in attempts:
        attempt_id = f"c{attempt['c_factor']}"
        scan = scans.get(attempt_id)
        if scan is None:
            continue
        by_node = collections.defaultdict(list)
        for hit in scan['hits']:
            by_node[hit['node']].append(hit)
        for node, hits in sorted(by_node.items()):
            seq = scan['sequences'][node]
            sequence_hash = _sequence_key(seq)
            intervals = collections.defaultdict(list)
            for hit in hits:
                if hit['credible']:
                    intervals[hit['gene']].append((hit['hmm_from'], hit['hmm_to']))
            new = {gene: _subtract(iv, covered.get(gene, [])) for gene, iv in intervals.items()} if baseline else {}
            new = {gene: iv for gene, iv in new.items() if iv}
            ident = attempt_id + ':' + node
            record = dict(candidate=ident, attempt_id=attempt_id, c_factor=attempt['c_factor'], node=node,
                          length=len(seq), depth=scan['depth'][node], sequence_sha256=sequence_hash,
                          in_mito_graph=node in scan['mito'], in_pltd_graph=node in scan['pltd'],
                          in_selected_path=attempt_id == primary_id and node in scan['path_nodes'],
                          new_model_intervals=new, hits=hits, status='rejected', reason=None,
                          fasta_id=None, duplicate_of=None)
            if not baseline:
                record['reason'] = 'selected_path_evidence_unavailable'
            elif node in scan['pltd']:
                record['reason'] = 'ambiguous_plastid_membership'
            elif node not in scan['mito']:
                record['reason'] = 'outside_attempt_mito_graph'
            elif record['in_selected_path']:
                record['reason'] = 'already_in_selected_path'
            elif not intervals:
                record['reason'] = 'no_credible_core_hit'
            elif not new:
                record['reason'] = 'no_new_model_interval'
            elif sequence_hash in known_sequences:
                record.update(status='deduplicated', reason='sequence_already_in_bait',
                              duplicate_of=known_sequences[sequence_hash])
            else:
                prefix_hash = hashlib.sha256(str(Path(attempt['prefix']).resolve()).encode()).hexdigest()[:12]
                fasta_id = 'mitoweaver_supp_' + attempt_id + '_' + prefix_hash + '_' + sequence_hash[:20]
                record.update(status='accepted', reason='new_core_model_interval', fasta_id=fasta_id)
                additions.append((fasta_id, seq))
                known_sequences[sequence_hash] = ident
                extra_genes.update(new)
            candidates.append(record)
    supplemental = out / 'supplemental_baits.fa'
    write_if_changed(supplemental, ''.join(f'>{name}\n{sequence}\n' for name, sequence in additions))
    primary = str(selected['mt'])
    combined = out / 'recruitment_mt.fa'
    if additions:
        original = Path(primary).read_bytes()
        write_if_changed(combined, original + (b'' if original.endswith(b'\n') else b'\n') + supplemental.read_bytes())
        recruitment = str(combined)
    else:
        recruitment = primary
        if combined.exists():
            write_if_changed(combined, '')
    genes = sorted(covered)
    unavailable = [a['attempt_id'] for a in attempts_audit if a['status'] == 'unavailable']
    doc = dict(schema='mitoweaver-supplemental-baits-1', status=('partial' if unavailable else 'done') if baseline else 'unavailable',
               definitions=dict(scope='Recruitment/mt-explanation bait only; primary mt/pt still define nuclear eligibility.',
                                coordinates='HMM model and unitig coordinates are 1-based inclusive.',
                                evidence='Novel model intervals relative to selected contig-path evidence; not completeness or source proof.',
                                unavailable='Missing/mismatching required artifacts cannot admit sequence.',
                                sequence_sha256='SHA256 of lexicographically smaller uppercase sequence and reverse complement.'),
               core_e=oatk.CORE_E, implementation_sha256=sha256(__file__),
               primary_attempt=primary_id, primary_mt=primary,
               recruitment_mt=recruitment, selected_model_intervals=covered,
               selected_bait_core_genes=len(genes) if baseline else None, selected_bait_core_gene_names=genes,
               selected_bait_core_missing=[g for g in oatk.CORE if g not in covered] if baseline else None,
               selected_path_evidence_available=bool(baseline), unavailable_attempts=unavailable,
               supplemental_core_genes=len(extra_genes), supplemental_core_gene_names=sorted(extra_genes),
               supplemental_nodes=len(additions), supplemental_bp=sum(len(s) for _, s in additions),
               attempts=attempts_audit, candidates=candidates,
               files=dict(ledger='bait_candidates.json', candidates='bait_candidates.tsv',
                          supplemental='supplemental_baits.fa', recruitment_mt=recruitment))
    doc['file_sha256'] = {'supplemental_baits.fa': sha256(supplemental), 'recruitment_mt': sha256(recruitment)}
    columns = ['candidate', 'attempt_id', 'c_factor', 'node', 'length', 'depth', 'sequence_sha256',
               'in_mito_graph', 'in_pltd_graph', 'in_selected_path', 'status', 'reason', 'fasta_id',
               'duplicate_of', 'new_model_intervals', 'hits']
    table = io.StringIO()
    writer = csv.DictWriter(table, fieldnames=columns, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    for candidate in candidates:
        writer.writerow({key: json.dumps(value, separators=(',', ':')) if isinstance(value, (dict, list, tuple)) else value
                         for key, value in candidate.items()})
    write_if_changed(out / 'bait_candidates.tsv', table.getvalue())
    doc['file_sha256']['bait_candidates.tsv'] = sha256(out / 'bait_candidates.tsv')
    write_if_changed(out / 'bait_candidates.json', json.dumps(doc, sort_keys=True, indent=1) + '\n')
    return recruitment, {key: value for key, value in doc.items() if key not in ('attempts', 'candidates', 'definitions')}
