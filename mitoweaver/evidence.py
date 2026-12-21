"""Durable observed landmark paths and paths carried onto the simplified graph.

Observed paths retain the builder's landmarks before bubble carrying and path filling; they
are not raw base calls. Carried paths are structural projections, not sequence-phase evidence.
Both coordinate systems and their decoding files are retained.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile


FILES = {
    'observed/read_paths.tsv': 'read_paths.tsv',
    'observed/unitig_landmarks.tsv': 'unitig_landmarks.tsv',
    'observed/arcs.tsv': 'arcs.tsv',
    'observed/unitigs.fa': 'unitigs.fa',
    'observed/build.json': 'build.json',
    'carried/read_nodes.tsv': 'lossless/read_nodes.tsv',
    'carried/node_states.tsv': 'lossless/node_states.tsv',
    'carried/graph.gfa': 'lossless/graph.gfa',
    'carried/summary.json': 'lossless/summary.json',
}
BUBBLE_AUDIT_FILES = ('reads.tsv', 'support_reads.tsv.gz', 'support_groups.tsv', 'carries.tsv', 'events.jsonl',
                      'events.tsv', 'relations.jsonl', 'sequences.fa', 'schema.json', 'summary.json')


def export(build, destination, bubble_audit=None):
    """Publish an evidence directory with SHA-256 checksums for every file.

    Missing sources fail before any output changes. Each file is replaced atomically and
    the manifest is published last; hashes detect incomplete updates after interruption.
    """
    build, destination = Path(build), Path(destination)
    sources = {relative: build / source for relative, source in FILES.items()}
    if bubble_audit is not None:
        sources.update({'bubbles/' + name: Path(bubble_audit) / name for name in BUBBLE_AUDIT_FILES})
        sources['bubbles/raw_events.tsv'] = build / 'lossless/bubble_events.tsv'
        sources['bubbles/raw_carries.tsv'] = build / 'lossless/bubble_carries.tsv'
    missing = [str(src) for src in sources.values() if not src.is_file()]
    if missing:
        raise FileNotFoundError('path evidence is incomplete: ' + ', '.join(missing))
    destination.mkdir(parents=True, exist_ok=True)
    files = {}
    # Prepare all copies first: a failed copy leaves the previous bundle intact.
    with tempfile.TemporaryDirectory(prefix='.paths-', dir=destination) as staging:
        staging = Path(staging)
        for relative, source in sources.items():
            target = staging / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
            digest = hashlib.sha256()
            with target.open('rb') as f:
                for block in iter(lambda: f.read(1024 * 1024), b''):
                    digest.update(block)
            files[relative] = dict(bytes=target.stat().st_size, sha256=digest.hexdigest())
        manifest = dict(schema='mitoweaver-path-evidence-2' if bubble_audit is not None else 'mitoweaver-path-evidence-1',
                        read_set='mt graph input reads',
                        observed=dict(path='observed/read_paths.tsv', coordinates='unitig landmark ranks',
                                      bubble_carry=False, path_fill=False),
                        carried=dict(path='carried/read_nodes.tsv', coordinates='simplified graph nodes',
                                     bubble_carry=True, path_fill=True, sequence_phase_evidence=False),
                        files=files)
        if bubble_audit is not None:
            manifest['bubbles'] = dict(directory='bubbles/', schema='bubbles/schema.json',
                                       original_events='bubbles/raw_events.tsv',
                                       actual_carry='bubbles/raw_carries.tsv', sequence_phase_evidence=False)
        (staging / 'manifest.json').write_text(json.dumps(manifest, indent=1) + '\n')
        for relative in sources:
            target = destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            os.replace(staging / relative, target)
        os.replace(staging / 'manifest.json', destination / 'manifest.json')
    return dict(directory='evidence/', manifest='evidence/manifest.json',
                observed='evidence/observed/read_paths.tsv', carried='evidence/carried/read_nodes.tsv',
                files=len(files), bytes=sum(f['bytes'] for f in files.values()))
