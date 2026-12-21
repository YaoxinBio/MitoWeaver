"""Explicit-file snapshots at the evidence boundary; never traverse a remote tree.

This copies a completed prefix, validates its bytes, and rewrites only relocated
paths in cache keys. It does not mark incomplete stages done or relax code keys.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

from . import evidence, oatk, extend

PREFIX_STAGES = ('oatk', 'recruit', 'source', 'numt_sites', 'build', 'bubble_audit')
BUILD_FILES = ('graph.gfa', 'unitigs.fa', 'arcs.tsv', 'unitig_landmarks.tsv', 'read_paths.tsv',
               'build.json', 'lossless/graph.gfa', 'lossless/node_states.tsv',
               'lossless/read_nodes.tsv', 'lossless/bubble_events.tsv',
               'lossless/bubble_carries.tsv', 'lossless/summary.json')
SOURCE_FILES = ('nuclear_eligible.fa', 'nuclear_contigs.tsv', 'read_source.tsv',
                'reads_on_nuclear.tsv', 'mt_reads.fa', 'numt_reads.tsv', 'numt_sites.tsv',
                'numt_depth_calls.tsv')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for data in iter(lambda: f.read(4 << 20), b''):
            h.update(data)
    return h.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=1) + '\n')
    os.replace(tmp, path)


def remap(value, mappings):
    if isinstance(value, dict):
        return {remap(k, mappings): remap(v, mappings) for k, v in value.items()}
    if isinstance(value, list):
        return [remap(v, mappings) for v in value]
    if isinstance(value, str):
        for old, new in mappings:
            if value == old or value.startswith(old + '/'):
                return new + value[len(old):]
    return value


def prepare(old_out, new_out, raw, nuclear, sample, min_free_bytes=60 << 30):
    old, new = Path(os.path.abspath(old_out)), Path(os.path.abspath(new_out))
    raw, nuclear = Path(os.path.abspath(raw)), Path(os.path.abspath(nuclear))
    if new.exists() or new == old or old in new.parents:
        raise ValueError('snapshot output must be a new, independent directory')
    original_bytes = (old/'mitoweaver.json').read_bytes()
    doc = json.loads(original_bytes)
    stages = doc.get('stages', {})
    if doc.get('sample') != sample or any(stages.get(s, {}).get('status') != 'done' for s in PREFIX_STAGES):
        raise ValueError('snapshot requires the complete evidence-stage prefix of the named sample')
    if stages.get('evidence', {}).get('status') not in ('running', 'failed'):
        raise ValueError('snapshot supports an unfinished evidence stage only')
    for label, path in [('raw', raw), ('nuclear', nuclear)]:
        saved = doc['inputs'][label]
        st = path.stat()
        if saved != dict(path=str(path), bytes=st.st_size, mtime=int(st.st_mtime)):
            raise ValueError('input identity changed before snapshot: ' + label)
    new.parent.mkdir(parents=True, exist_ok=True)
    mappings = [(str(old), str(new)), (str(nuclear.parent), str(new/'input/asm')),
                (str(raw), str(new/'input/reads.fq'))]
    sources = {}
    def add(path, required=True, target=None):
        path = Path(path)
        if not path.is_file():
            if required: raise FileNotFoundError('checkpoint input missing: ' + str(path))
            return
        target = Path(target or remap(str(path), mappings))
        if new not in target.parents:
            raise ValueError('checkpoint path is outside its new output directory')
        sources[str(target)] = str(path)

    add(raw)
    add(nuclear)
    for name in ['assembly.json', 'hifiasm/hifiasm.log', f'hifiasm/{sample}.bp.p_ctg.noseq.gfa']:
        add(nuclear.parent/name, required=False)
    add(old/'work/candidates.fa')
    for name in SOURCE_FILES: add(old/'work/source'/name)
    for name in BUILD_FILES: add(old/'work/build'/name)
    for name in evidence.BUBBLE_AUDIT_FILES: add(old/'work/bubble_audit'/name)
    for relative in evidence.FILES:
        add(old/'evidence'/relative)
    add(old/'evidence/manifest.json')
    for name in evidence.BUBBLE_AUDIT_FILES:
        add(old/'evidence/bubbles'/name)
    for name in ['raw_events.tsv', 'raw_carries.tsv']:
        add(old/'evidence/bubbles'/name)
    for name in ['reads.tsv', 'plastid.fa', 'plastid.gfa', 'bait_candidates.json',
                 'bait_candidates.tsv', 'supplemental_baits.fa', 'recruitment_mt.fa']:
        add(old/name, required=False)
    record = stages['oatk']['result']
    for path in [record['mt'], record['pt'], record['report']['primary_mt'], record['report']['primary_pt'],
                 stages['source']['result']['mt_reference']]:
        if not (str(path).startswith(str(old)+'/')):
            raise ValueError('snapshot supports internally generated bait paths only')
        add(path)
    attempts = record['report']['attempts']
    if len(attempts) > len(oatk.C_FACTORS):
        raise ValueError('unexpected number of Oatk attempts')
    for attempt in attempts:
        prefix = attempt['prefix']
        if not prefix.startswith(str(old)+'/work/oatk/'):
            raise ValueError('unexpected Oatk attempt path')
        for suffix in (*oatk._ASSEMBLY_OUTPUTS, '.attempt.json'):
            add(prefix+suffix, required=False)
        add(Path(prefix).parent/'oatk.log', required=False)
    # Depth sensitivity may replay the first extension against the initial reference.
    add(old/'work/source/mt_reference_0.fa', required=False)
    for rnd in range(1, extend.MAX_ROUNDS+2):
        add(old/f'work/source/mt_reference_{rnd}.fa', required=False)
        for name in ['reads.fa', 'new_sequence.tsv', 'gap_reads.tsv', 'gaps.fa', 'gap_build.json', 'nodes.fa']:
            add(old/f'work/source/extend{rnd}'/name, required=False)
        for name in BUILD_FILES:
            add(old/f'work/source/extend{rnd}/build'/name, required=False)
    # These five files were committed before lossless started. Preserve them as
    # the old builder's audit, separate from the new build's writable directory.
    for name in BUILD_FILES[:5]:
        add(old/'work/build_all'/name, target=new/'resume_original/build_all'/name)

    # A same-filesystem hard link preserves the completed 80 GB raw input without
    # duplicating it. All other outputs get independent copies, never write aliases.
    raw_link = raw.stat().st_dev == new.parent.stat().st_dev
    need = sum(Path(src).stat().st_size for dst, src in sources.items()
               if not (raw_link and src == str(raw)))
    if shutil.disk_usage(new.parent).free < need + min_free_bytes:
        raise OSError('insufficient snapshot space above the reserved free-space floor')
    new.mkdir()
    (new/'resume_original').mkdir()
    (new/'resume_original/mitoweaver.json').write_bytes(original_bytes)
    files = []
    for dst, src in sources.items():
        target, source = Path(dst), Path(src)
        target.parent.mkdir(parents=True, exist_ok=True)
        before = source.stat()
        if source == raw and raw_link:
            os.link(source, target)
            row = dict(path=str(target), bytes=before.st_size, mtime_ns=before.st_mtime_ns,
                       device=before.st_dev, inode=before.st_ino, kind='preserved_raw_inode')
        else:
            with source.open('rb') as f, target.open('xb') as g:
                h = hashlib.sha256()
                for data in iter(lambda: f.read(4 << 20), b''):
                    h.update(data); g.write(data)
            shutil.copystat(source, target)
            if digest(target) != h.hexdigest():
                raise ValueError('checkpoint copy checksum mismatch')
            row = dict(path=str(target), bytes=before.st_size, mtime_ns=before.st_mtime_ns,
                       sha256=h.hexdigest(), kind='copy')
        after = source.stat()
        if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
            raise ValueError('checkpoint source changed while copying')
        files.append(row)
    moved = remap(doc, mappings)
    for stage in moved['stages'].values():
        if 'key' in stage:
            stage['key'] = json.dumps(remap(json.loads(stage['key']), mappings), sort_keys=True, default=str)
    atomic_json(new/'resume_original/prepared_mitoweaver.json', moved)
    atomic_json(new/'mitoweaver.json', moved)
    receipt = dict(schema='mitoweaver-evidence-checkpoint-1', old_output=str(old), output=str(new), sample=sample,
                   raw=remap(str(raw), mappings), nuclear=remap(str(nuclear), mappings),
                   original_json_sha256=hashlib.sha256(original_bytes).hexdigest(),
                   prepared_json_sha256=digest(new/'resume_original/prepared_mitoweaver.json'), files=files,
                   prefix_stages=list(PREFIX_STAGES), stage='evidence', mappings=mappings)
    atomic_json(new/'resume_checkpoint.json', receipt)
    return receipt


def verify(receipt_path, args):
    receipt = json.loads(Path(receipt_path).read_text())
    out = Path(os.path.abspath(args.out))
    if receipt.get('schema') != 'mitoweaver-evidence-checkpoint-1' or receipt.get('output') != str(out):
        raise ValueError('checkpoint output identity mismatch')
    if args.sample != receipt['sample'] or args.raw != receipt['raw'] or args.nuclear != receipt['nuclear']:
        raise ValueError('checkpoint command input mismatch')
    prepared = out/'resume_original/prepared_mitoweaver.json'
    if digest(prepared) != receipt['prepared_json_sha256']:
        raise ValueError('checkpoint stage metadata was changed')
    doc = json.loads(prepared.read_text())
    expected = dict(read_type=args.read_type, k=args.k, oatk_lineage=args.oatk_lineage,
                    nuclear_depth=args.nuclear_depth, circuits=not args.no_circuits, graph_min_kb=args.graph_min_kb)
    if doc['parameters'] != expected or args.mt or args.pt or args.reads:
        raise ValueError('checkpoint scientific parameters changed')
    for row in receipt['files']:
        path = Path(row['path'])
        if out not in path.parents:
            raise ValueError('checkpoint file outside declared output')
        # The downstream run legitimately rewrites these deterministic products;
        # their source files remain separately verified in work/build and source.
        if path.relative_to(out).as_posix() in ('work/source/mt_reads.fa', 'reads.tsv', 'plastid.fa', 'plastid.gfa'):
            continue
        st = path.stat()
        if st.st_size != row['bytes']:
            raise ValueError('checkpoint file size changed')
        if row['kind'] == 'preserved_raw_inode':
            if (st.st_dev, st.st_ino, st.st_mtime_ns) != (row['device'],row['inode'],row['mtime_ns']):
                raise ValueError('checkpoint raw input identity changed')
        elif digest(path) != row['sha256']:
            raise ValueError('checkpoint file checksum changed')
    return {s: doc['stages'][s] for s in PREFIX_STAGES}, receipt


def completed_build(reads, out, executable, k, threads):
    """Reuse a finished native build if downstream work was interrupted.

    The native lossless search itself is restarted when it has no complete receipt.
    Threads affect scheduling only; input, executable and scientific flags key reuse.
    """
    out = Path(out)
    executable = shutil.which(executable) or executable
    identity = dict(schema='mitoweaver-native-checkpoint-1', reads_sha256=digest(reads),
                    executable_sha256=digest(executable), k=k, lossless=True)
    receipt_path = out/'native_checkpoint.json'
    if receipt_path.exists():
        saved = json.loads(receipt_path.read_text())
        if saved.get('identity') != identity:
            raise ValueError('native checkpoint input or code changed; use a new output directory')
        if set(saved.get('outputs', {})) != set(BUILD_FILES):
            raise ValueError('native checkpoint is incomplete')
        for name in BUILD_FILES:
            if digest(out/name) != saved['outputs'][name]:
                raise ValueError('native checkpoint output checksum changed')
        return 'reused'
    subprocess.run([executable, '--reads', str(reads), '--out', str(out), '--k', str(k),
                    '--lossless', '--threads', str(threads)], check=True, stdout=subprocess.DEVNULL)
    atomic_json(receipt_path, dict(identity=identity, outputs={f:digest(out/f) for f in BUILD_FILES}))
    return 'completed'
