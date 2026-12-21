"""MitoWeaver: the mitochondrial genome structure of one plant sample from its HiFi reads, reference-free.

mw -i reads.fq.gz -g genome.fa -o OUT [-t 32] [-s NAME]

Order: the sample's organelle contigs (Oatk on all reads; or --mt/--pt) -> candidate reads recruited with them ->
each read's source (mt, nuclear, unexplained) from the sample's own nuclear assembly (-g; mw assemble makes one),
mt sequence the contigs lack added from the reads -> the mt graph,
built from mt reads only (nuclear reads never shape mt topology) -> junctions, repeat states, linkage, projection,
circuits; the plastid as Oatk assembled it; the NUMTs of the nuclear assembly. Only the sample's own reads and
assemblies are used.

Outputs (OUT/); every column is described in OUT/COLUMNS.md:
  README.md          the answer, for a person or an agent: sub-conformations, how sure, what is unresolved
  mitoweaver.json          version, command, inputs, parameters, every stage (status, seconds, result), warnings;
                     written after each stage, so a failed run still says where it stopped
  mt_graph.gfa       the mt graph (node consensus; SC/KC per-copy coverage, EC mt reads per link)
  junctions.tsv      every junction unit: repeat regions R, zero-length junctions Z, long stems L, tips T, rare
                     nodes N, variants V, rare links J
  pairings.tsv       per unit, the reads of each pairing of its ports
  states.tsv         per repeat unit and component: entry x exit table, major share, Cramer's V, odds ratio
  linkage.tsv        pairs of junctions one read spans: is the choice at one linked to the choice at the other
  circuits.tsv/.fa   closed walks (sub-conformations): layer, compound, long stems, phase, share_ref
  projection.fa/.tsv a linear copy-number projection (a coordinate system, not a molecule) and its copies
  reads.tsv          every candidate read's source (mt / nuclear / unexplained) and evidence
  plastid.fa/.gfa    the plastid as Oatk assembled it (contigs; its graph when Oatk ran here)
  numts.tsv          NUMTs of the sample's nuclear assembly: place, mt nodes, identity, anchoring reads, flags (the
                     per-node audit behind pairings.tsv's expected_numt_reads)
  numt_catalogue.tsv the NUMT list to count and compare: plastid-explained bases removed, organelle contigs set
                     apart, reads across each boundary (support_class)
  orfs.tsv           DNA ORFs (>= 70 codons) of the mt graph, including across links, with the reads carrying each
                     ORF's structure by source and a TM-like score; cohort follow-up: mw chimeric
  cohort/            NUMT flanks and sequences for cohort steps (keep)
  graph QC           mitoweaver.json results.graph_qc: nuclear-contamination / completeness alerts (a strong one marks the run
                     PROVISIONAL); junctions.tsv min_detectable_minor
  evidence/          observed and carried read paths, decoding maps and checksums; retain with the results
  work/              intermediate files (Oatk, candidates, builds, polish, extension rounds, depth, logs); keep
                     candidate reads for mw chimeric (target ORF provenance and reference read checks)
Resuming: the expensive stages (oatk, recruit, source, build, evidence, polish, numts, numt_catalogue, orfs) are reused
only when mitoweaver.json
records them done with the same code (a hash of the files each runs), parameters and inputs, and no stage before
them was redone; the rest is always recomputed.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time

from . import (VERSION, graph, source, mtlayer, junctions, polish, projection, catalogue, depth, states, linkage, oatk,
               extend, report, numt, numt_catalogue, orfs, graph_qc, tools, qc, coregenes, bubbles)
from . import evidence as path_evidence
from . import orf_provenance

HERE = os.path.dirname(os.path.abspath(__file__))
SHARE_STEP = 0.01             # depth sensitivity: a share change worth reporting (one point)
NUCLEAR_LEVEL = qc.NUCLEAR_LEVEL  # QC only: overlapping depth levels cannot establish nuclear origin


def log(msg):
    print(f'[mitoweaver] {msg}', file=sys.stderr, flush=True)


def _revision():
    """the git commit (+ '-dirty') when run from a source checkout; None when installed (the version says it)"""
    if not os.path.isdir(os.path.join(tools.ROOT, '.git')):
        return None
    try:
        rev = subprocess.run(['git', '-C', tools.ROOT, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True,
                             check=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', tools.ROOT, 'status', '--porcelain', '--', 'mitoweaver', 'native'],
                               capture_output=True, text=True).stdout.strip()
        return rev + ('-dirty' if dirty else '')
    except (OSError, subprocess.CalledProcessError):
        return None


def _code(*modules, programs=()):
    """hash of the code a stage runs (package modules, program binaries): a stage is redone when its code changes,
    and only then"""
    h = hashlib.sha1()
    for f in modules:
        h.update(open(os.path.join(HERE, f), 'rb').read())
    for p in programs:
        path = shutil.which(p) or p
        h.update(open(path, 'rb').read() if os.path.exists(path) else p.encode())
    return h.hexdigest()[:12]


def _profiles(db, lineage):
    """hash of the Oatk profiles a run uses (by content: the same profiles installed elsewhere are the same)"""
    if not db or not os.path.isdir(db):
        return db
    h = hashlib.sha1()
    for f in sorted(x for x in os.listdir(db) if x.startswith(lineage + '_')):
        h.update(f.encode())
        h.update(open(os.path.join(db, f), 'rb').read())
    return h.hexdigest()[:12]


def _file(path):
    """a light fingerprint of an input: path, size, modification time"""
    if not path or not os.path.exists(path):
        return path
    st = os.stat(path)
    return dict(path=os.path.abspath(path), bytes=st.st_size, mtime=int(st.st_mtime))


def _path_key(paths, reads):
    """Content identity for whole-read support used by final-graph annotation."""
    digest = hashlib.sha256()
    for read in sorted(reads):
        digest.update(json.dumps([read, paths[read]], separators=(',', ':')).encode())
        digest.update(b'\n')
    return digest.hexdigest()


def _content_key(path):
    """Content identity for generated graph/evidence files used by annotation."""
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


class Run:
    """mitoweaver.json: written after every stage; a cached stage is reused only with the same key (its code, parameters
    and inputs) and nothing redone before it"""

    def __init__(self, out, doc):
        self.path = out + 'mitoweaver.json'
        old = json.load(open(self.path)) if os.path.exists(self.path) else {}
        self.old = old.get('stages', {}) if isinstance(old.get('stages', {}), dict) else {}
        self.doc = dict(doc, status='running', stages={}, results={}, warnings=[])
        self.redone = False
        self.resume_prefix = {}
        self.write()

    def write(self):
        tmp = self.path + '.tmp'
        with open(tmp, 'w') as f:
            json.dump(self.doc, f, indent=1, default=str)
        os.replace(tmp, self.path)

    def warn(self, msg):
        log('warning: ' + msg)
        self.doc['warnings'].append(msg)
        self.write()

    def stage(self, name, fn, key=None, cached=False, outputs=None, independent=False, validate=None):
        """outputs (files): the key names every input of the stage, so it is reused whenever the key matches and the
        outputs exist, even after an earlier stage was redone (the recruit after an Oatk stage that kept its contigs:
        a new mw-oatk build must not cost every sample its 40-50 min recruit). independent: an audit stage no later
        stage reads, whose rerun does not make the later cached stages rerun (numt_sites). validate, when supplied,
        must also accept the saved result before a completed stage can be reused."""
        key = json.dumps(key, sort_keys=True, default=str)
        prev = self.old.get(name)
        if name in self.resume_prefix:
            prev = self.resume_prefix[name]
            if prev.get('status') != 'done' or prev.get('key') != key:
                raise ValueError('verified checkpoint cache key changed: ' + name)
            log(f'{name}: reused verified checkpoint')
            self.doc['stages'][name] = dict(prev, reused=True, checkpoint=True)
            self.write()
            return prev.get('result')
        reusable = all(os.path.isfile(f) for f in outputs) if outputs is not None else not self.redone
        if (cached and reusable and isinstance(prev, dict) and prev.get('status') == 'done' and prev.get('key') == key
                and (validate is None or validate(prev.get('result')))):
            log(f'{name}: reused')
            self.doc['stages'][name] = dict(prev, reused=True)
            self.write()
            return prev.get('result')
        if not independent:
            self.redone |= cached
        log(name)
        rec = dict(status='running', key=key)
        self.doc['stages'][name] = rec
        self.write()
        t = time.time()
        try:
            res = fn()
        except (Exception, SystemExit) as e:
            self.doc['status'] = 'failed'
            rec.update(status='failed', seconds=round(time.time() - t, 1), error=f'{type(e).__name__}: {e}')
            self.write()
            raise
        rec.update(status='done', seconds=round(time.time() - t, 1), result=res)
        self.write()
        return res


def _tool_version(exe, flag='--version'):
    """the first line a program prints for its version (None when it cannot be run)"""
    try:
        out = subprocess.run([exe, flag], capture_output=True, text=True)
        lines = [x for x in (out.stdout + out.stderr).splitlines() if x.strip()]
        return lines[0].strip() if lines else None
    except OSError:
        return None


def _programs(a):
    """the versions of every program a run uses (recorded, and part of the keys of the stages that use them: a
    different minimap2 moves a few reads across the source rule, e.g. 7 of 24,578 in library A between 2.28 and 2.31)"""
    return dict(mw_build=_tool_version(a.mw_build), minimap2=_tool_version(a.minimap2),
                samtools=_tool_version(a.samtools), oatk=_tool_version(a.oatk) if not a.mt else None,
                nhmmscan=_hmmer_version(a.nhmmscan))


def _hmmer_version(exe):
    try:
        out = subprocess.run([exe, '-h'], capture_output=True, text=True).stdout
    except OSError:
        return None
    return next((x.lstrip('# ').strip() for x in out.splitlines() if 'HMMER' in x), None)


def _plastid(pt, out):
    """plastid.fa (and plastid.gfa, the Oatk graph, when it is next to the contigs): the plastid is reported as
    Oatk assembled it (one circle of ~135 kb in rice: two single-copy regions and the inverted repeat)"""
    contigs = []
    with open(out + 'plastid.fa', 'w') as o:
        for name, sq, head in _records(pt):
            o.write(f'>{head}\n{sq}\n')
            contigs.append(dict(name=name, bp=len(sq), circular='circular=true' in head))
    gfa = pt.replace('.ctg.fasta', '.gfa') if pt.endswith('.ctg.fasta') else None
    if gfa and os.path.exists(gfa):
        shutil.copy(gfa, out + 'plastid.gfa')
    return dict(contigs=contigs, graph=bool(gfa and os.path.exists(gfa)))


def _records(path):
    name, head, buf = None, None, []
    for line in tools.open_text(path):
        if line.startswith('>'):
            if name is not None:
                yield name, ''.join(buf), head
            head = line[1:].rstrip('\n'); name, buf = head.split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf), head


def _fasta_subset(src, names, dst):
    with open(dst, 'w') as o:
        keep = False
        for line in tools.open_text(src):
            if line.startswith('>'):
                keep = line[1:].split()[0] in names
            if keep:
                o.write(line)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='mw', description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-V', '--version', action='version', version=f'mw {VERSION}')
    io = ap.add_argument_group('input and output')
    io.add_argument('-i', '--input', dest='raw', metavar='READS',
                    help="all HiFi reads of the sample (FASTA/FASTQ, may be gzipped)")
    io.add_argument('-g', '--genome', dest='nuclear', metavar='FASTA', required=True,
                    help="the sample's own nuclear assembly, made from the same reads (mw assemble makes one). "
                         "Another plant's assembly, even of the same cultivar, misplaces NUMT reads")
    io.add_argument('-o', '--out', required=True, metavar='DIR', help='output directory')
    io.add_argument('-x', '--read-type', choices=('hifi', 'clr'), default='hifi',
                    help="hifi (default) or clr: corrected CLR reads (~99.5 %%); Oatk's k-mer size (1001 -> 301) and the "
                         "NUMT boundary-read divergence limit (1 %% -> 5 %%) change")
    io.add_argument('-t', '--threads', type=int, default=8)
    io.add_argument('-s', '--sample', help='sample name (default: the output directory name)')
    adv = ap.add_argument_group('optional inputs')
    adv.add_argument('--mt', metavar='FASTA', help="the sample's Oatk mitochondrial contigs (default: Oatk is run on -i)")
    adv.add_argument('--pt', metavar='FASTA', help="the sample's Oatk plastid contigs (with --mt)")
    adv.add_argument('--reads', metavar='FASTA', help='recruited candidate reads in FASTA, optionally gzipped (instead of -i)')
    adv.add_argument('--nuclear-depth', type=float, help='nuclear read depth per assembled copy (default: hifiasm contig read depth of an mw assemble '
                     'assembly, else read bases / assembly length)')
    opt = ap.add_argument_group('options')
    opt.add_argument('--oatk-lineage', default='angiosperm')
    opt.add_argument('--k', type=int, default=51, help='k-mer size of the mt graph (default 51)')
    opt.add_argument('--no-circuits', action='store_true', help='skip the circuit catalogue')
    opt.add_argument('--max-candidate-mb-per-x', type=float, default=200,
                     help='stop (candidate_inflation) when candidate Mb per 1 x nuclear coverage exceed this (default 200; '
                          'see mitoweaver/candidate_qc.py for the basis)')
    opt.add_argument('--max-candidate-fraction', type=float, default=0.06,
                     help='used only when the nuclear depth is unknown: stop when candidate bases exceed this share of the '
                          'input bases (default 0.06)')
    opt.add_argument('--max-candidate-gb', type=float, help='also stop above this many candidate gigabases (default: off)')
    opt.add_argument('--allow-candidate-inflation', action='store_true', help='warn instead of stopping on candidate_inflation')
    opt.add_argument('--graph-min-kb', type=float, default=graph_qc.GRAPH_KB,
                     help='graph QC: a final mt graph shorter than this is a completeness alert (default 300, for rice)')
    prog = ap.add_argument_group('programs (default: found on PATH, as a conda install puts them)')
    prog.add_argument('--mw-build', default=tools.BUILD)
    prog.add_argument('--evidence-build', help='builder for the background evidence stage only')
    opt.add_argument('--resume-evidence-checkpoint', metavar='JSON',
                     help='verify and reuse an explicit evidence-boundary snapshot')
    prog.add_argument('--oatk', default=oatk.DEFAULT_BIN, help='the pinned Oatk fork (mw-oatk)')
    prog.add_argument('--oatk-db', default=oatk.DEFAULT_DB, help='OatkDB profiles (default: $MW_OATK_DB, else installed)')
    prog.add_argument('--nhmmscan', default='nhmmscan')
    prog.add_argument('--minimap2', default='minimap2')
    prog.add_argument('--samtools', default='samtools')
    a = ap.parse_args(argv)
    if a.nuclear_depth is not None and (not math.isfinite(a.nuclear_depth) or a.nuclear_depth <= 0):
        ap.error('--nuclear-depth must be finite and positive')
    a.sample = a.sample or os.path.basename(os.path.abspath(a.out.rstrip('/')))
    for opt, path in (('-i', a.raw), ('-g', a.nuclear), ('--mt', a.mt), ('--pt', a.pt), ('--reads', a.reads)):
        if path and not os.path.isfile(path):                       # fail now, not after an hour of Oatk
            ap.error(f'{opt} {path}: no such file')
    if bool(a.mt) != bool(a.pt):
        ap.error('give both --mt and --pt, or neither (Oatk is run on -i)')
    if not a.mt and not a.raw:
        ap.error('Oatk needs all reads of the sample: give -i (or --mt and --pt)')
    if not a.raw and not a.reads:
        ap.error('give -i READS (or --reads with --mt, --pt)')
    out = a.out.rstrip('/') + '/'
    work = out + 'work/'
    os.makedirs(work, exist_ok=True)
    P = _programs(a)
    if a.evidence_build:
        P['mw_evidence_build'] = _tool_version(a.evidence_build)
    resume_prefix, resume_receipt = {}, None
    if a.resume_evidence_checkpoint:
        from .checkpoint import verify
        resume_prefix, resume_receipt = verify(a.resume_evidence_checkpoint, a)
    R = Run(out, dict(mitoweaver=dict(version=VERSION, revision=_revision()), sample=a.sample, command=sys.argv, programs=P,
                      parameters=dict(read_type=a.read_type, k=a.k, oatk_lineage=a.oatk_lineage, nuclear_depth=a.nuclear_depth,
                                      circuits=not a.no_circuits, graph_min_kb=a.graph_min_kb),
                      inputs=dict(raw=_file(a.raw), reads=_file(a.reads), mt=_file(a.mt), pt=_file(a.pt),
                                  nuclear=_file(a.nuclear))))
    R.resume_prefix = resume_prefix
    if resume_receipt:
        R.doc['resume'] = dict(stage='evidence', checkpoint=a.resume_evidence_checkpoint,
                               original_output=resume_receipt['old_output'],
                               original_json_sha256=resume_receipt['original_json_sha256'])
        R.write()

    # Primary organelle contigs control nuclear eligibility. Supplemental bait must not remove its own
    # nuclear comparison sequence; it is used only for recruitment and mitochondrial explanation.
    primary_mt, primary_pt = a.mt, a.pt
    if not a.mt:
        res = R.stage('oatk', lambda: dict(zip(('mt', 'pt', 'report'), oatk.run(
            a.raw, work + 'oatk', a.sample, a.threads, a.oatk, a.nhmmscan, a.oatk_db, a.oatk_lineage, a.read_type,
            evidence_dir=out))),
            key=dict(raw=_file(a.raw), read_type=a.read_type, lineage=a.oatk_lineage, db=_profiles(a.oatk_db, a.oatk_lineage),
                     oatk=_code(programs=[a.oatk]), nhmmscan=P['nhmmscan'], code=_code('oatk.py', 'baits.py')))
        # The light wrapper always verifies attempt manifests and output hashes; expensive assemblies have
        # their own provenance cache. A stage-level existence check would bypass those verifications.
        a.mt, a.pt = res['mt'], res['pt']
        o = res['report']
        primary_mt, primary_pt = o['primary_mt'], o['primary_pt']
        weak = o.get('c_factor') == min(oatk.C_FACTORS)
        R.doc['results']['oatk_signal'] = dict(c_factor=o.get('c_factor'), min_c_factor=min(oatk.C_FACTORS),
                                               mt_signal_weak=weak)
        if weak:
            R.warn(f"mt_signal_weak: Oatk assembled the mitochondrion only at its lowest k-mer coverage floor "
                   f"({o.get('c_factor')} x the nuclear peak); nuclear repeats above that floor can enter the bait. "
                   f"The candidate share after recruitment decides whether the run continues (candidate_qc)")
        if o.get('core_genes') is not None and o['core_genes'] < o['core_genes_of']:
            R.warn(f"Oatk's mt contigs carry {o['core_genes']} of {o['core_genes_of']} core mt genes (missing "
                   f"{', '.join(o['core_missing'])}; best of minimum k-mer coverage "
                   f"{', '.join(str(x['c_factor']) for x in o['attempts'])} x the nuclear peak). This describes bait "
                   f"homology, not the final graph or gene function; missing bait hits do not establish gene loss or "
                   f"transfer to the nucleus")
        elif o.get('c_factor', 5) < 5:
            R.warn(f"Oatk needed a minimum k-mer coverage of {o['c_factor']} x the nuclear peak (instead of 5 x) to "
                   f"detect all core mt gene profiles in the bait; this alone does not identify the cause")
    R.doc['results']['plastid'] = _plastid(a.pt, out)
    raw_bases, organelle_bases = None, 0
    if not a.reads:
        a.reads = work + 'candidates.fa'
        from . import recruit
        res = R.stage('recruit', lambda: recruit.recruit(a.raw, a.mt, a.pt, a.reads, a.minimap2, a.threads),
                      key=dict(raw=_file(a.raw), mt=_content_key(a.mt), pt=_content_key(a.pt),
                               code=_code('recruit.py'), minimap2=P['minimap2']),
                      cached=True, outputs=[a.reads])
        raw_bases = res.get('raw_bases')
        organelle_bases = res.get('organelle_bases', 0)
        if res.get('raw_duplicate_records'):
            R.warn(f"the reads repeat {res['raw_duplicate_records']} records (same ID, same sequence; "
                   f"{res['raw_reads']} distinct): each is used once from recruitment on, but Oatk read the repeats "
                   f"(its k-mer counts and floor); a read file merged from overlapping inputs?")

    # read sources, and mt sequence the contigs lack
    src_dir = work + 'source/'
    # the reads one copy of the nuclear assembly gets. Preferred: the read depth hifiasm measured on the assembly's own
    # contigs (the depth per assembled copy: haplotigs of a heterozygous genome, accurate reads only); otherwise
    # (an assembly not made by mw assemble) raw bases over the assembly length. Every other estimate is recorded
    # and the depth-based rules are re-evaluated at it (depth_sensitivity).
    import glob
    from .assemble import kmer_peaks, contig_read_depth, contig_layout
    hif = os.path.join(os.path.dirname(os.path.abspath(a.nuclear)), 'hifiasm') if a.nuclear else None
    gfa = sorted(glob.glob(os.path.join(hif, '*.bp.p_ctg.noseq.gfa'))) if hif else []
    D_rd = None
    if len(gfa) > 1:
        R.warn(f"{len(gfa)} hifiasm primary-contig graphs beside the nuclear assembly ({hif}): which made it is unknown, "
               f"the nuclear depth is raw bases / assembly length")
    elif gfa:
        lengths = {n: len(q) for n, q in source._fasta(a.nuclear)}
        if all(lengths.get(n) == L for n, L, _ in contig_layout(gfa[0])) and contig_layout(gfa[0]):
            D_rd = contig_read_depth(gfa[0])
        else:
            R.warn(f"{gfa[0]} does not hold the contigs of the nuclear assembly (names and lengths): another assembly; "
                   f"the nuclear depth is raw bases / assembly length")
    D_raw = extend.nuclear_depth(raw_bases, a.nuclear, organelle_bases)
    peaks = kmer_peaks(os.path.join(hif, 'hifiasm.log')) if hif else None
    if a.nuclear_depth is not None:
        D, depth_basis = a.nuclear_depth, dict(method='given', value=a.nuclear_depth)
    elif D_rd:
        D, depth_basis = D_rd, dict(method='hifiasm contig read depth + 1.5 (length-weighted median, primary contigs)',
                                    contigs=gfa[0])
    else:
        D = D_raw
        depth_basis = (dict(method='(raw - organelle bases) / nuclear assembly length') if raw_bases else
                       dict(method='unknown'))
    depth_basis.update(raw_bases=raw_bases, organelle_bases=organelle_bases, raw_over_assembly=D_raw,
                       contig_read_depth=D_rd)
    if peaks:
        depth_basis['hifiasm_kmer_peak_hom'], depth_basis['hifiasm_kmer_peak_het'] = peaks
    # fail fast before any graph is built when recruitment took in far more sequence than a mitochondrion explains
    from . import candidate_qc
    n_cand, b_cand = candidate_qc.fasta_bases(a.reads)
    cq = candidate_qc.evaluate(b_cand, raw_bases, n_cand, None, a.max_candidate_fraction,
                               int(a.max_candidate_gb * 1e9) if a.max_candidate_gb else None,
                               nuclear_depth=D, max_mb_per_x=a.max_candidate_mb_per_x)
    cq['mt_signal_weak'] = bool((R.doc['results'].get('oatk_signal') or {}).get('mt_signal_weak'))
    R.doc['results']['candidate_qc'] = cq
    R.write()
    if cq['status'] == 'candidate_inflation':
        msg = candidate_qc.message(cq, (R.doc['results'].get('oatk_signal') or {}).get('c_factor')
                                   if cq['mt_signal_weak'] else None, continuing=a.allow_candidate_inflation)
        if a.allow_candidate_inflation:
            R.warn(msg)
        else:
            R.doc['status'] = 'candidate_inflation'
            R.write()
            raise SystemExit(msg)
    if D is None:
        R.warn('nuclear depth unknown (give -i or --nuclear-depth): no mt sequence is added from the reads')
    estimates = {}
    if D:
        estimates['given' if a.nuclear_depth is not None else 'contig_read_depth' if D_rd else 'raw_over_assembly'] = D
        for label, v in (('contig_read_depth', D_rd), ('raw_over_assembly', D_raw),
                         ('hifiasm_kmer_peak', float(peaks[0]) if peaks else None)):
            if v and label not in estimates:
                estimates[label] = v
    other_depths = {k: v for k, v in estimates.items() if v != D}

    # the pressed mito profiles, to recognise mitochondrial contigs an incomplete organelle assembly missed
    core_db = os.path.join(a.oatk_db, f'{a.oatk_lineage}_mito.fam') if a.oatk_db else None
    if core_db and not (os.path.exists(core_db + '.h3m') and shutil.which(os.path.expanduser(a.nhmmscan))):
        core_db = None
    def classify():
        os.makedirs(src_dir, exist_ok=True)
        elig = src_dir + 'nuclear_eligible.fa'
        if core_db is None:
            R.warn('source: no pressed core-gene profiles or no nhmmscan: mitochondrial contigs of the nuclear assembly '
                   'that the organelle assembly missed are not recognised (they stay on the nuclear side)')
        kept, table, missed = source.eligible_nuclear(a.nuclear, [primary_mt, primary_pt], elig, a.minimap2, a.threads,
                                                      core_db, a.nhmmscan)
        with open(src_dir + 'nuclear_contigs.tsv', 'w') as f:
            f.write('contig\tlength\torganelle_fraction\teligible\tdecision\tcore_genes_in_unmatched_part\t'
                    'unmatched_bp\tcore_genes_per_100kb_unmatched\tlongest_end_without_mt_evidence_bp\t'
                    'core_genes_absent_from_organelle_contigs\n')
            for row in table:
                f.write('\t'.join(map(str, row)) + '\n')
        mt_ref, rounds = a.mt, []
        if missed:
            # mitochondrial sequence the organelle contigs lack: reads on it are mt, not nuclear_flank
            added_bp = sum(len(sq) for parts in missed.values() for sq in parts.values())
            R.warn(f"source: {len(missed)} contig(s) of the nuclear assembly carry "
                   f"mitochondrial core genes in sequence the organelle assembly lacks; set aside from the nuclear side "
                   f"and {added_bp:,} bp the organelle contigs lack added to the mt side: {', '.join(sorted(missed))}")
            mt_ref = src_dir + 'mt_reference_0.fa'
            with open(mt_ref, 'w') as o:
                for n, sq in source._fasta(a.mt):
                    o.write(f'>{n}\n{sq}\n')
                for parts in missed.values():
                    for n, sq in parts.items():
                        o.write(f'>missed_{n}\n{sq}\n')
        elif os.path.exists(src_dir + 'mt_reference_0.fa'):
            os.remove(src_dir + 'mt_reference_0.fa')       # of an earlier run
        for rnd in range(1, extend.MAX_ROUNDS + 2):
            log(f'source: classify reads (round {rnd})')
            cls, _ = source.classify(a.reads, mt_ref, elig, src_dir, a.minimap2, a.threads)
            unexp = {r for r, k in cls.items() if k == 'unexplained'}
            if rnd > extend.MAX_ROUNDS or not unexp:
                rounds.append(dict(round=rnd, unexplained=len(unexp), accepted=0))
                break
            keep = unexp | {r for r, k in cls.items() if k in ('mt', 'nuclear_flank')}
            acc, rows, info = extend.new_sequence(a.reads, keep, mt_ref, a.pt, elig, D, src_dir + f'extend{rnd}',
                                                  a.mw_build, a.k, a.minimap2, a.threads)
            with open(src_dir + f'extend{rnd}/new_sequence.tsv', 'w') as f:
                cols = ['node', 'bp', 'reads', 'depth', 'nuclear_copies', 'nuclear_bound', 'span_fraction', 'join_bound',
                        'plastid_fraction', 'mt_fraction',
                        'accepted', 'reason']
                f.write('\t'.join(cols) + '\n')
                for row in rows:
                    f.write('\t'.join(str(row[c]) for c in cols) + '\n')
            rounds.append(dict(round=rnd, unexplained=len(unexp), **info, new_nodes=len(rows), accepted=len(acc),
                               accepted_bp=sum(len(x) for x in acc.values())))
            if not acc:
                break
            new_ref = src_dir + f'mt_reference_{rnd}.fa'
            with open(new_ref, 'w') as o:
                for n, sq in source._fasta(mt_ref):
                    o.write(f'>{n}\n{sq}\n')
                for n, sq in acc.items():
                    o.write(f'>extend{rnd}_{n}\n{sq}\n')
            mt_ref = new_ref
        counts = collections.Counter(source.load(src_dir + 'read_source.tsv').values())
        return dict(counts=dict(counts), nuclear_depth=D, eligible_nuclear_contigs=kept, mt_reference=mt_ref,
                    mitochondrial_contigs_missed_by_organelle_assembly=sorted(missed), extension=rounds)
    res = R.stage('source', classify, key=dict(reads=_file(a.reads), mt=_content_key(a.mt), pt=_content_key(a.pt),
                                               eligibility_mt=_content_key(primary_mt),
                                               eligibility_pt=_content_key(primary_pt),
                                               nuclear=_file(a.nuclear), nuclear_depth=D, k=a.k,
                                               code=_code('source.py', 'extend.py', 'oatk.py', programs=[a.mw_build]),
                                               minimap2=P['minimap2'],
                                               core_scan=dict(profiles=_profiles(a.oatk_db, a.oatk_lineage),
                                                              nhmmscan=P.get('nhmmscan')) if core_db else None),
                  cached=True)
    src = source.load(src_dir + 'read_source.tsv')
    R.doc['results']['reads'] = dict(res['counts'], nuclear_depth=res['nuclear_depth'], nuclear_depth_basis=depth_basis)
    added = sum(r.get('accepted_bp', 0) for r in res['extension'])
    if added:
        R.warn(f'{added} bp of mt sequence the Oatk contigs lack were added from the reads (work/source/extend*)')
    # candidate sequence depth cannot tell apart (nuclear_or_minor_mt), from the last round that built nodes
    for r in reversed(res['extension']):
        table = src_dir + f"extend{r['round']}/new_sequence.tsv"
        if r.get('status') == 'completed' and os.path.exists(table):
            held = [x for x in csv.DictReader(open(table), delimiter='\t') if x['reason'] == 'nuclear_or_minor_mt']
            if held:
                R.warn(f"{sum(int(x['bp']) for x in held)} bp of candidate mt sequence ({len(held)} nodes) lie between "
                       f"c and c + 1 nuclear copies and were not added: a merged nuclear copy or a low-abundance mt "
                       f"molecule; the mt graph may lack them (work/source/extend{r['round']}/new_sequence.tsv)")
            break
    # NUMT allele typing of the candidate reads (numt_sites.py). A read of source mt with a NUMT's alleles at >= 2 of
    # its valid sites and the mt allele at none (numt_strong) becomes nuclear_numt: a NUMT read the source score could
    # not tell from mt. Reads with any mt allele stay mt (msh1 low-frequency recombinants are not touched).
    from . import numt_sites
    def type_numt_alleles():
        summ, labels = numt_sites.run(a.reads, res['mt_reference'], src_dir + 'nuclear_eligible.fa', res['nuclear_depth'],
                                      src_dir + 'numt_', a.minimap2, a.threads, read_names=sorted(src), source=src,
                                      depths=other_depths)
        summ['by_source'] = {k: dict(collections.Counter(labels[r] for r, s in src.items() if s == k))
                             for k in sorted(set(src.values()))}
        return summ
    nres = R.stage('numt_sites', type_numt_alleles,
                   key=dict(reads=_file(a.reads), mt_reference=_content_key(res['mt_reference']),
                            nuclear=_file(src_dir + 'nuclear_eligible.fa'), source=_file(src_dir + 'read_source.tsv'),
                            nuclear_depth=res['nuclear_depth'], other_depths=other_depths, code=_code('numt_sites.py', 'extend.py'),
                            minimap2=P['minimap2']),
                   cached=True, outputs=[src_dir + 'numt_reads.tsv', src_dir + 'numt_sites.tsv',
                                         src_dir + 'numt_depth_calls.tsv'])
    R.doc['results']['numt_sites'] = nres
    calls = {r['read']: r['site_call'] for r in csv.DictReader(open(src_dir + 'numt_reads.tsv'), delimiter='\t')}
    strong = {r for r, c in calls.items() if c == 'numt_strong' and src.get(r) == 'mt'}
    lengths = {n: len(q) for n, q in source._fasta(a.reads) if n in strong} if strong else {}
    numt_reads = numt_sites.nuclear_numt(strong, csv.DictReader(open(src_dir + 'read_source.tsv'), delimiter='\t'),
                                         lengths)
    for r in numt_reads:
        src[r] = 'nuclear_numt'
    if numt_reads:
        rd = R.doc['results']['reads']
        rd['mt'] = rd.get('mt', 0) - len(numt_reads)
        rd['nuclear_numt'] = len(numt_reads)
    if numt_reads:
        R.warn(f"{len(numt_reads)} reads the source score took for mt carry a NUMT's alleles at >= 2 of its sites and the "
               f"mt allele at none: source nuclear_numt, out of the mt graph (reads.tsv site_call numt_strong)")
    mt_reads = {r for r, k in src.items() if k == 'mt'}
    mt_reads_fa = src_dir + 'mt_reads.fa'
    os.makedirs(src_dir, exist_ok=True)
    _fasta_subset(a.reads, mt_reads, mt_reads_fa)
    report.reads_table(src_dir + 'read_source.tsv', out + 'reads.tsv', src_dir + 'numt_reads.tsv',
                       {r: 'nuclear_numt' for r in numt_reads})

    # the mt graph
    def build(reads, d, executable=None):
        n = sum(1 for line in open(reads) if line.startswith('>'))
        if n < 100:                                             # mw-build's own minimum
            raise SystemExit(f'only {n} mt reads: too few for an mt graph (the mt contigs Oatk assembled recruit '
                             f'almost nothing; see the warnings)')
        if executable:
            from .checkpoint import completed_build
            state = completed_build(reads, d, executable, a.k, a.threads)
            log('evidence native checkpoint: ' + state)
        else:
            subprocess.run([a.mw_build, '--reads', reads, '--out', d, '--k', str(a.k), '--lossless', '--threads',
                            str(a.threads)], check=True, stdout=subprocess.DEVNULL)
        return json.load(open(os.path.join(d, 'lossless', 'summary.json')))
    BUILD = _code(programs=[a.mw_build])
    built = R.stage('build', lambda: build(mt_reads_fa, work + 'build'), key=dict(k=a.k, reads=_content_key(mt_reads_fa), code=BUILD),
                    cached=True) or {}
    bubble_dir = work + 'bubble_audit'
    bubble_inputs = ('read_paths.tsv', 'unitig_landmarks.tsv', 'arcs.tsv', 'unitigs.fa',
                     'lossless/bubble_events.tsv', 'lossless/bubble_carries.tsv')
    audit = R.stage('bubble_audit', lambda: bubbles.export(work + 'build', bubble_dir),
                    key=dict(inputs={name: _content_key(work + 'build/' + name) for name in bubble_inputs},
                             code=_code('bubbles.py', 'reference.py', 'graph.py')),
                    cached=True, outputs=[bubble_dir + '/' + name for name in path_evidence.BUBBLE_AUDIT_FILES])
    R.doc['results']['bubble_audit'] = dict(audit, directory='evidence/bubbles/')
    R.doc['results']['path_evidence'] = R.stage(
        'path_evidence', lambda: path_evidence.export(work + 'build', out + 'evidence', bubble_audit=bubble_dir))
    bubble_qc = qc.bubble_review(built)
    R.doc['results']['bubble_qc'] = bubble_qc
    if bubble_qc['status'] == 'review':
        ratio = bubble_qc['max_weak_heavy_ratio']
        ratio_text = 'unavailable' if ratio is None else f'{ratio:.2f}'
        R.warn(f"{bubble_qc['high_support_popped_forks']} high-support popped forks (weaker branch >= 50 reads "
               f"and >= 20 % of the local heavier branch; largest ratio {ratio_text}) "
               f"need sequence-evidence review. Forks may overlap or be nested and are not independent physical loci. "
               f"Repeat-copy differences, read errors, mitochondrial variation and nuclear copies remain possible; "
               f"source and phase are unresolved. Carried paths are projections, not observed allele combinations")
    g, paths = graph.load(work + 'build')
    def evidence():
        with tools.builder_input(a.reads, work) as reads:
            build(reads, work + 'build_all', a.evidence_build)
        ge, pe = graph.load(work + 'build_all')
        Lr0 = sum(graph.read_lengths(a.reads).values()) / max(1, len(src))
        nuclear_ev = mtlayer.split(ge, pe, src, Lr0)[5]
        json.dump(nuclear_ev, open(work + 'nuclear_layer.json', 'w'), indent=1)
        return dict(nodes=len(nuclear_ev['nodes']), links=len(nuclear_ev['links']),
                    bp=sum(ge.length(n) for n in nuclear_ev['nodes']))
    EVIDENCE_BUILD = _code(programs=[a.evidence_build]) if a.evidence_build else BUILD
    R.stage('evidence', evidence, key=dict(k=a.k, code=EVIDENCE_BUILD, reads=_file(a.reads), source=_content_key(mt_reads_fa)),
            cached=True)

    L = graph.read_lengths(mt_reads_fa)
    Lr = sum(L.values()) / max(1, len(L))
    mt0 = mtlayer.split(g, paths, src, Lr)[0]
    mt, where = mtlayer.compact(mt0)                        # re-merge chains cut by removed branches
    paths = mtlayer.remap(paths, where)                    # None marks where a read leaves the mt layer
    cov, level, _ = graph.path_coverage(mt, {r: [m for m in p if m] for r, p in paths.items()}, Lr, reads=mt_reads)
    mtlayer.write_oatk_gfa(mt, cov, level, work + 'mt_layer.gfa')
    if not any(mt.length(n) >= 5000 for n in mt.seq):
        R.warn('no mt node >= 5 kb: the per-copy coverage level is the deepest node, so copy numbers in '
               'projection.tsv are not calibrated')

    def polished():
        mtp, info = polish.polish(mt, mt_reads_fa, work + 'polish', a.minimap2, a.samtools, a.threads)
        mtlayer.write_oatk_gfa(mtp, cov, level, out + 'mt_graph.gfa')
        return info
    info = R.stage('polish', polished, key=dict(nodes=len(mt.seq), links=len(mt.links),
                                                code=_code('polish.py', 'mtlayer.py', 'graph.py'),
                                                minimap2=P['minimap2'], samtools=P['samtools']), cached=True)
    if info and info.get('exact_overlaps') is not None and info['exact_overlaps'] < info.get('links', 0):
        R.warn(f"{info['links'] - info['exact_overlaps']} of {info['links']} links have no exact overlap after "
               f"polishing: circuit and projection sequences are approximate at those joins")
    seq, links, _ = graph.read_gfa(out + 'mt_graph.gfa', link_tag='EC')
    mtp = graph.UFG(seq, links)
    R.doc['results']['mt_graph'] = dict(nodes=len(mtp.seq), links=len({min(k, (graph.flip(k[1]), graph.flip(k[0]))) for k in mtp.links}),
                                        bp=sum(mtp.length(n) for n in mtp.seq), per_copy_level=round(level, 1),
                                        mt_reads=len(mt_reads))
    R.doc['results']['source_qc'] = qc.depth_source(R.doc['results']['reads'].get('nuclear_depth'), level)
    if R.doc['results']['source_qc']['status'] == 'not_separated':
        q = R.doc['results']['source_qc']
        R.warn(f"source ambiguity: mt per-copy depth {level:.2f} is within the nuclear-level QC band "
               f"(<= {NUCLEAR_LEVEL:g} x nuclear depth {q['nuclear_depth']:.2f}); depth alone cannot distinguish "
               f"mt sequence from nuclear copies, and nuclear-level nodes are not evidence of NUMT origin")

    # the assembly's NUMTs and organelle contigs (QC, fate)
    R.doc['results']['assembly'] = R.stage('numts', lambda: numt.annotate(
        mtp.seq, src_dir + 'nuclear_eligible.fa', src_dir + 'reads_on_nuclear.tsv', src_dir + 'nuclear_contigs.tsv',
        out + 'numts.tsv', a.minimap2, a.threads, work),
        key=dict(graph=_file(out + 'mt_graph.gfa'), nuclear=_file(a.nuclear), code=_code('numt.py'), minimap2=P['minimap2']),
        cached=True)

    # split read paths where they leave the mt layer (never join the pieces: that would invent adjacencies)
    mt_paths = {}
    for r, p in paths.items():
        seg, k = [], 0
        for m in p + [None]:
            if m is not None and m[0] in mtp.seq:
                seg.append(m); continue
            if seg:
                mt_paths[f'{r}#{k}'] = seg; k += 1
            seg = []
    mt_pieces = {x for x in mt_paths if x.rsplit('#', 1)[0] in mt_reads}

    # Homology on the final graph is independent of the bait gene count and circuit enumeration.
    core_outputs = [out + name for name in ('core_genes.tsv', 'core_gene_hits.tsv', 'core_genes.json',
                                           'core_gene_scan/queries.fa', 'core_gene_scan/query_maps.json',
                                           'core_gene_scan/nhmmscan.tbl', 'core_gene_scan/nhmmscan.log',
                                           'core_gene_scan/nhmmscan.stderr.log')]
    core = R.stage('core_genes', lambda: coregenes.run(mtp, out, a.nhmmscan, a.oatk_db, a.oatk_lineage,
                                                       a.threads, mt_paths, mt_pieces),
                   key=dict(graph=_content_key(out + 'mt_graph.gfa'), paths=_path_key(mt_paths, mt_pieces),
                            profiles=_profiles(a.oatk_db, a.oatk_lineage), nhmmscan=P['nhmmscan'],
                            code=_code('coregenes.py', 'graph.py', 'junctions.py', 'oatk.py', programs=[a.nhmmscan])),
                   cached=True, outputs=core_outputs)
    if a.no_circuits:
        core = R.stage('core_gene_circuits', lambda: coregenes.clear_circuits(out))
    R.doc['results']['core_genes'] = core
    partial = [row['gene'] for row in core['genes'] if row['sequence_status'] == 'partial']
    if partial or core['not_detected'] or core['dead_end']:
        R.warn('final-graph core-profile evidence needs review: ' +
               '; '.join(text + ', '.join(names) for text, names in (
                   ('partial: ', partial), ('not detected: ', core['not_detected']),
                   ('on dead-end nodes: ', core['dead_end'])) if names) +
               '. Homology and profile coverage do not establish intact CDS, gene function or biological loss')

    # junctions, projection
    units = {}

    def junction_stage():
        regions, longs, tips, variants, rare = junctions.repeat_regions(mtp, mt_paths, mt_pieces)
        zero = junctions.zero_length(mtp, mt_paths, mt_pieces, regions)
        walks = junctions.region_walks(mtp, regions, mt_paths, mt_pieces)
        proj = projection.solve(mtp, cov, linear=True)
        projection.write(proj, out, a.sample)
        dp = depth.measure(out + 'projection.fa', mt_reads_fa, a.minimap2, a.threads, work + 'depth.minimap2.log')
        rows, med = depth.profile(mtp, proj, dp)
        depth.write(rows, work + 'depth_profile.tsv')
        for b in longs:
            b['fork_depth'] = depth.end_depth(mtp, proj, dp, med, b['fork'])
            b['stem_depth'] = depth.end_depth(mtp, proj, dp, med, b['stem'])
        partial = junctions.region_partial(mtp, regions, mt_paths, mt_pieces)
        summ = {r['id']: states.summarise(states.pair_counts(walks[r['id']]), partial.get(r['id'])) for r in regions}
        summ.update({z['id']: states.summarise(states.zero_pairs(z)) for z in zero})
        # the remaining NUMT-like mt reads: one NUMT allele, no mt allele (numt_weak), a scenario column of pairings.tsv
        typed = {r for r, c in calls.items() if c == 'numt_weak' and src.get(r) == 'mt'}
        links = junctions.link_reads(mtp, mt_paths, mt_pieces)
        junctions.write(out, regions, walks, zero, longs, tips, variants, rare, {u: s[1] for u, s in summ.items()},
                        numt_typed=typed, links=links,
                        numt_cells=junctions.numt_copies(out + 'numts.tsv', regions, zero, longs,
                                                         list(graph.read_lengths(mt_reads_fa).values()), mtp,
                                                         R.doc['results'].get('reads', {}).get('nuclear_depth')))
        states.write(out + 'states.tsv', [r['id'] for r in regions] + [z['id'] for z in zero], summ)
        # the mt shares under the NUMT typing at each other nuclear-depth estimate: the mt reads that typing would call
        # numt_strong leave (reads that are numt_strong only at D would come back: counted, not placed)
        by_depth, dcalls = {}, src_dir + 'numt_depth_calls.tsv'
        if other_depths and os.path.exists(dcalls):
            alt = collections.defaultdict(dict)
            for r in csv.DictReader(open(dcalls), delimiter='\t'):
                alt[r['depth_label']][r['read']] = r['site_call']
            base = junctions.excl_shares(regions, walks, zero, longs, links, set())
            for label in sorted(other_depths):
                leave = {r for r, c in alt[label].items() if c == 'numt_strong' and src.get(r) == 'mt'}
                back = sum(1 for r in numt_reads if alt[label].get(r, 'numt_strong') != 'numt_strong')
                sh = junctions.excl_shares(regions, walks, zero, longs, links, leave)
                diff = {k: sh[k] - base[k] for k in base}
                worst = max(diff, key=lambda k: (abs(diff[k]), k), default=None)
                # returning reads are not in the mt graph: with any, the change is a lower bound
                by_depth[label] = dict(reads_leaving=len(leave), reads_returning=back,
                                       max_share_change=round(abs(diff[worst]), 4) if worst else 0.0,
                                       cell=' '.join(worst) if worst else None,
                                       cells_changed_over_1pt=sum(abs(v) > SHARE_STEP for v in diff.values()))
        lk = linkage.run(mtp, mt_paths, mt_pieces, regions, zero, longs, out + 'linkage.tsv')
        units.update(regions=regions, zero=zero, longs=longs)
        # QC only: low depth can be consistent with nuclear sequence, but is not an origin assignment.
        D = R.doc['results'].get('reads', {}).get('nuclear_depth')
        off = {m[0] for t in tips + variants for m in t['nodes']}
        low = [] if not D or level <= 0 else sorted((n for n in mtp.seq if n not in off and cov.get(n, 1) <= NUCLEAR_LEVEL * D / level),
                                      key=lambda n: int(n[1:]))
        if low:
            R.warn(f"{len(low)} mt graph nodes ({sum(mtp.length(n) for n in low)} bp: {', '.join(low[:10])}"
                   f"{', ...' if len(low) > 10 else ''}) have coverage at the nuclear level; this is a depth flag, "
                   f"not a source assignment. Check nuclear-flank and sequence evidence before interpreting their origin")
        return dict(repeat_regions=len(regions), zero_length=len(zero), mt_shares_by_depth=by_depth,
                    long_stems=len({tuple(m[0] for m in b['nodes']) for b in longs}), long_stem_ends=len(longs),
                    tips=sum(1 for t in tips if t['kind'] == 'tip'), rare_nodes=sum(1 for t in tips if t['kind'] == 'rare'),
                    variants=len(variants), rare_links=len(rare), linkage=lk,
                    nuclear_level_nodes=[dict(node=n, bp=mtp.length(n), coverage=round(cov[n], 4),
                                              depth=round(cov[n] * level, 2)) for n in low],
                    projection=dict(pieces=len(proj['pieces']), closed=proj['closed'], rare_branches=len(proj['rare']),
                                    unplaced_components=len(proj['unplaced'])),
                    depth=dict(median_single_copy=round(med, 1), **depth.summary(rows)))
    R.doc['results']['junctions'] = R.stage('junctions', junction_stage)

    if not a.no_circuits:
        cres = R.stage('circuits', lambda: catalogue.build(mtp, mt_paths, mt_pieces, units['regions'], units['zero'],
                                                          units['longs'], out))
        R.doc['results']['circuits'] = cres
        if cres['truncated']:
            t = cres.get('complete_through_layer')
            R.warn(f"circuit catalogue past {cres['max_circuits']} closed walks: circuits.tsv holds every circuit of layers "
                   f"0..{t} and none above" if t is not None and t >= 0 else
                   f"circuit catalogue truncated at {cres['max_circuits']} closed walks, within layer 0: circuits.tsv is "
                   f"incomplete")
        if not cres['circuits']:
            R.warn('no circuit was enumerated within the current graph representation, supported passages and visit '
                   'bounds; this does not establish the absence of circular molecules')
        if cres['share_groups_unpassed']:
            R.warn(f"{cres['share_groups_unpassed']} of {cres['share_groups_used']} read-count groups are passed by no "
                   f"circuit in the bounded catalogue; inspect full routes and blocking evidence in catalogue_coverage.json")
        if cres.get('unpassed_observed_cells'):
            R.warn(f"{cres['unpassed_observed_cells']} observed cells are not covered by the bounded catalogue "
                   f"({cres['unpassed_observed_unique_reads']} distinct original reads; catalogue_cells.tsv)")
        R.doc['results']['core_genes'] = R.stage('core_gene_circuits', lambda: coregenes.add_circuits(
            out, out + 'circuits.tsv', truncated=cres['truncated']))

    # the NUMT catalogue with boundary read support (numt_catalogue.py; numts.tsv above stays the pairings' audit),
    # the ORFs of the graph with the reads behind each (orfs.py), and the graph QC (graph_qc.py). Nothing earlier is
    # changed by them; a failure is recorded and warned about, and the report is still written.
    def optional(name, fn, **kw):
        try:
            return R.stage(name, fn, **kw)
        except Exception as e:                            # recorded as failed in mitoweaver.json by R.stage
            R.warn(f'{name} failed ({type(e).__name__}: {e}); the rest of the run is unaffected')
            return None
    R.doc['results']['numt_catalogue'] = optional('numt_catalogue', lambda: numt_catalogue.run(
        out, a.nuclear, a.reads, a.read_type, a.minimap2, a.threads, work + 'numt_catalogue'),
        key=dict(graph=_content_key(out + 'mt_graph.gfa'), projection=_content_key(out + 'projection.fa'),
                 plastid=_content_key(out + 'plastid.fa') if os.path.exists(out + 'plastid.fa') else None,
                 nuclear=_file(a.nuclear), reads=_file(a.reads), read_type=a.read_type, minimap2=P['minimap2'],
                 code=_code('numt_catalogue.py', 'tools.py')),
        cached=True, outputs=[out + f for f in numt_catalogue.OUTPUTS], independent=True)
    orf_inputs = orf_provenance.inputs(out, a.reads)
    R.doc['results']['orfs'] = optional('orfs', lambda: orf_provenance.run_checked(out, a.reads,
        lambda: orfs.run(out, a.reads, a.minimap2, a.threads, work + 'orfs'), orf_inputs),
        key=dict(inputs=orf_inputs, minimap2=P['minimap2'], code=_code('orfs.py', 'orf_provenance.py')),
        cached=True, outputs=[out + 'orfs.tsv'], independent=True,
        validate=lambda result: orf_provenance.reusable(out, result, orf_inputs))
    qc_res = optional('graph_qc', lambda: dict(
        graph_qc.evaluate(out + 'numt_catalogue.tsv' if R.doc['results']['numt_catalogue'] else None,
                          R.doc['results'].get('mt_graph', {}).get('bp'), a.graph_min_kb),
        units_without_5pct_minor_power=graph_qc.add_detection_power(out + 'junctions.tsv')))
    R.doc['results']['graph_qc'] = qc_res
    if qc_res and qc_res['status'] in ('provisional', 'review'):
        R.warn(f"graph QC {qc_res['status']}: {', '.join(qc_res['rules'])} (NUMT loci {qc_res.get('n80')}, "
               f"{qc_res.get('f5', 0):.0%} at >= 5 % divergence, graph {qc_res['graph_bp'] / 1000:.0f} kb). "
               + ('Repeat states and circuits are PROVISIONAL: the graph may hold nuclear repeats or be incomplete; '
                  'resolve the sources and rebuild before interpreting them' if qc_res['status'] == 'provisional' else
                  'review the graph sources before interpreting repeat states'))

    # the depth-based rules at every estimate of the nuclear depth (depth_sensitivity.py)
    if D:
        from . import depth_sensitivity
        def rerun_first(label, d):
            names = {n for n, _ in source._fasta(src_dir + 'extend1/reads.fa')}
            work_d = src_dir + f'depth_{label}/extend1'
            mt0 = src_dir + 'mt_reference_0.fa' if res.get('mitochondrial_contigs_missed_by_organelle_assembly') else a.mt
            acc, rows, _ = extend.new_sequence(a.reads, names, mt0, a.pt, src_dir + 'nuclear_eligible.fa', d,
                                               work_d, a.mw_build, a.k, a.minimap2, a.threads)
            if rows:
                with open(work_d + '/new_sequence.tsv', 'w') as f:
                    f.write('\t'.join(rows[0]) + '\n')
                    for row in rows:
                        f.write('\t'.join(str(v) for v in row.values()) + '\n')
            return acc
        def sensitivity():
            summ, table = depth_sensitivity.evaluate(
                D, estimates, res['extension'], src_dir, nres,
                R.doc['results']['junctions'].get('mt_shares_by_depth'), rerun_first)
            depth_sensitivity.write(table, out + 'depth_sensitivity.tsv')
            return summ
        ds = R.stage('depth_sensitivity', sensitivity, independent=True)
        R.doc['results']['depth_sensitivity'] = ds
        if ds['sensitive']:
            R.warn(f"depth-sensitive at nuclear depth {', '.join(f'{k} {v:g}' for k, v in ds['estimates'].items())}: "
                   f"{', '.join(ds['sensitive'])} (depth_sensitivity.tsv)")

    R.stage('report', lambda: report.write(out, R.doc))
    R.doc['status'] = 'done'
    R.write()
    log('done')


if __name__ == '__main__':
    main()
