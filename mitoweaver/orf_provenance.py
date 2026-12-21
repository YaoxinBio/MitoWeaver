"""Bind a completed ORF table to its exact graph, source table and candidate reads.

Old tables are deliberately retained when a stage fails. Their presence is never
evidence of success: cohort consumers require the completed stage record below.
"""
import csv
import hashlib
import json
import os

SCHEMA = 1


class ProvenanceError(ValueError):
    pass


def fingerprint(path):
    digest = hashlib.sha256()
    size = 0
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            size += len(block)
            digest.update(block)
    return dict(bytes=size, sha256=digest.hexdigest())


def inputs(out, reads):
    return dict(graph=fingerprint(os.path.join(out, 'mt_graph.gfa')),
                sources=fingerprint(os.path.join(out, 'reads.tsv')),
                candidate_reads=dict(path=os.path.abspath(reads), **fingerprint(reads)))


def _table(path):
    from .orfs import COLUMNS
    seen, supported = set(), 0
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if reader.fieldnames != COLUMNS:
            raise ProvenanceError('orfs.tsv has missing or unexpected columns')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ProvenanceError('orfs.tsv has an incomplete row')
            if not row['orf'] or row['orf'] in seen or not row['nt'] or not row['protein']:
                raise ProvenanceError('orfs.tsv has an empty or duplicate ORF')
            if row['read_supported'] not in ('0', '1'):
                raise ProvenanceError('orfs.tsv has invalid read_supported values')
            seen.add(row['orf'])
            supported += int(row['read_supported'])
    return dict(orfs=len(seen), read_supported=supported)


def run_checked(out, reads, fn, expected):
    """Publish provenance only after a complete table and unchanged inputs are verified."""
    result = fn()
    if inputs(out, reads) != expected:
        raise ProvenanceError('ORF inputs changed while the stage was running')
    table = os.path.join(out, 'orfs.tsv')
    counts = _table(table)
    if any(result.get(key) != value for key, value in counts.items()):
        raise ProvenanceError('ORF output counts do not match the stage result')
    if os.path.abspath(result.get('candidate_reads', '')) != expected['candidate_reads']['path']:
        raise ProvenanceError('ORF result names different candidate reads')
    return dict(result, provenance=dict(schema=SCHEMA, inputs=expected,
                                        output=dict(path='orfs.tsv', **fingerprint(table), **counts)))


def validate_result(out, result, expected=None):
    """Raise on missing/stale provenance; optionally reuse an already hashed input snapshot."""
    if not isinstance(result, dict):
        raise ProvenanceError('ORF stage has no result provenance')
    record = result.get('provenance')
    if not isinstance(record, dict) or record.get('schema') != SCHEMA:
        raise ProvenanceError('ORF stage has no supported content provenance')
    saved = record.get('inputs')
    if not isinstance(saved, dict) or not isinstance(saved.get('candidate_reads'), dict):
        raise ProvenanceError('ORF input provenance is incomplete')
    reads = saved['candidate_reads'].get('path')
    if not isinstance(reads, str) or not reads or result.get('candidate_reads') != reads:
        raise ProvenanceError('ORF candidate-read provenance is inconsistent')
    try:
        current = inputs(out, reads) if expected is None else expected
        if current != saved:
            raise ProvenanceError('current graph/source/candidate reads differ from the ORF stage')
        table = os.path.join(out, 'orfs.tsv')
        counts = _table(table)
        output = dict(path='orfs.tsv', **fingerprint(table), **counts)
    except (OSError, csv.Error, UnicodeError) as e:
        raise ProvenanceError(f'ORF input/output unavailable: {e}') from e
    if output != record.get('output') or any(result.get(key) != value for key, value in counts.items()):
        raise ProvenanceError('orfs.tsv is incomplete or differs from the completed ORF stage')
    return reads


def reusable(out, result, expected):
    try:
        validate_result(out, result, expected)
        return True
    except (ValueError, OSError, TypeError, KeyError, csv.Error):
        return False


def require_verified(out):
    """Fail closed before a cohort command consumes any target ORFs."""
    try:
        with open(os.path.join(out, 'mitoweaver.json')) as f:
            doc = json.load(f)
        stage = doc.get('stages', {}).get('orfs', {})
        if stage.get('status') != 'done':
            raise ProvenanceError(f"ORF stage is {stage.get('status', 'missing')}, not done")
        result = stage.get('result')
        reads = validate_result(out, result)
        key = json.loads(stage.get('key', 'null'))
        if not isinstance(key, dict) or key.get('inputs') != result['provenance']['inputs']:
            raise ProvenanceError('ORF stage key and input provenance do not match')
        if doc.get('results', {}).get('orfs') != result:
            raise ProvenanceError('ORF stage and reported result provenance do not match')
        return reads
    except (OSError, ValueError, TypeError, AttributeError, KeyError) as e:
        raise ProvenanceError(f'{out}: cannot verify ORF table ({e}); rerun mw to regenerate the ORF stage') from e
