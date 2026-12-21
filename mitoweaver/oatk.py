"""The sample's own organelle contigs, from all its reads, with the Oatk fork vendored in third_party/oatk (installed
as mw-oatk; upstream no longer maintained; MIT) and the OatkDB profiles vendored in third_party/oatkdb.

Oatk assembles mitochondrial and plastid contigs; MitoWeaver uses them only as baits to recruit candidate reads
(recruit.py) and to tell organelle from nuclear sequence in the nuclear assembly (source.py). No parameter
is set by hand:
  -k             syncmer size by read type: 1001 for HiFi (~0.1 % error: 37 % of 1001-mers carry no error), 301 for
                 corrected CLR (~0.5 %: 0.7 % of 1001-mers are error-free, Oatk's k-mer peak read 1000 instead of ~20
                 and nothing was assembled; rice case Q: k 301, 501, 701 all gave the same 337 + 19 kb mt and 134.5 kb pt,
                 301 with the highest peak, 21, the widest margin)
  -c 0           minimum k-mer coverage = OATK_C_FACTOR x the nuclear homozygous k-mer peak of this sample
                 (the fork's patch; upstream switches to 10 x the het peak when one is detected)
  C_FACTORS      5, then 3, then 2. Organelle k-mers usually sit far above the nuclear peak and 5 x keeps nuclear
                 k-mers out of the graph. But some libraries carry little organelle DNA (Arabidopsis case R: mt
                 ~4-5 x the nuclear copy number at a nuclear peak of 86, so a floor of 430 left a 17 kb mt contig; wild
                 rice case C: mt ~2 x). A lower factor is tried only while the mt contigs lack core mt genes, and is
                 kept only when it finds more of them (ties keep the higher factor: fewer nuclear k-mers).
  core genes     the 24 protein genes of angiosperm mitochondria that are almost never lost (atp1/4/6/8/9, ccmB/C/Fc/Fn,
                 cob, cox1-3, matR, mttB, nad1-7/4L/9), counted on Oatk's own annotation of the unitigs its mt contigs
                 walk (nhmmscan E <= 1e-10). This is bait homology evidence, not a test of intact CDS or of the final
                 graph. Missing bait hits are reported without inferring biological gene loss or nuclear transfer;
                 final-graph homology and structural diagnostics are recorded separately by coregenes.py.
The binary must be the pinned fork (`oatk --version` = 1.0-ufg+<REVISION>). The threshold used and the
nuclear peak are read back from Oatk's log and reported.
"""
import os
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from . import tools

DEFAULT_BIN = tools.OATK
DEFAULT_DB = tools.oatk_db()
K = dict(hifi=1001, clr=301)
C_FACTORS = (5, 3, 2)
CORE = ('atp1 atp4 atp6 atp8 atp9 ccmB ccmC ccmFc ccmFn cob cox1 cox2 cox3 matR mttB nad1 nad2 nad3 nad4 nad4L '
        'nad5 nad6 nad7 nad9').split()
CORE_E = 1e-10


def identity(binary):
    """path and version of the Oatk binary; refuses anything but the pinned fork"""
    path = shutil.which(os.path.expanduser(binary))
    if not path:
        raise SystemExit(f'Oatk not found ({binary}): install mitoweaver with conda, or build third_party/oatk/build.sh')
    version = subprocess.run([path, '--version'], capture_output=True, text=True).stdout.strip()
    revision = tools.OATK_REVISION
    if version != f'1.0-ufg+{revision}':
        raise SystemExit(f'Oatk must be the pinned fork 1.0-ufg+{revision}; got {version!r} ({path})')
    return dict(path=path, version=version)


def parse_log(text):
    """The last threshold setting and its paired nuclear peak, before error correction.

    The pinned fork prints both on the setting line. Older logs have the peak only
    in the preceding statistics; later statistics describe a different stage.
    """
    c, peak, pending_peak = None, None, None
    for line in text.splitlines():
        setting = re.search(r'set minimum kmer coverage as (\d+)', line)
        measured = re.search(r'kmer peak_hom:?\s+(-?\d+)', line)
        if setting:
            c = int(setting[1])
            peak = int(measured[1]) if measured else pending_peak
            if peak is not None and peak <= 0:
                peak = None
            pending_peak = None       # never reuse a prior setting's peak if this one has no pair
        elif measured:
            pending_peak = int(measured[1])
    return dict(c=c, kmer_peak_hom=peak)


def core_genes(mt_fasta, annot):
    """the core mt genes on the unitigs Oatk's mt contigs walk -> (sorted genes, contig bp)"""
    if not (os.path.exists(mt_fasta) and os.path.exists(annot)):
        return [], 0
    unitigs, bp = set(), 0
    for line in open(mt_fasta):
        if line.startswith('>'):
            m = re.search(r'path=(\S+)', line)
            if m:
                unitigs |= {x[:-1] for x in m.group(1).split(',')}
        else:
            bp += len(line.strip())
    found = set()
    for line in open(annot):
        f = line.split()
        if line.startswith('#') or len(f) < 13:
            continue
        if f[0] in CORE and f[2] in unitigs and float(f[12]) <= CORE_E:
            found.add(f[0])
    return sorted(found), bp


def _fingerprint(path):
    """Raw-data cache contract: path/size/mtime, not a claim to detect metadata-preserving edits."""
    path = Path(path).resolve()
    st = path.stat()
    return dict(path=str(path), size=st.st_size, mtime_ns=st.st_mtime_ns)


def _assembly_identity(tool, raw, nhmmscan, dbs, k, c):
    from .baits import sha256
    scanner = shutil.which(os.path.expanduser(nhmmscan))
    if scanner is None:
        raise FileNotFoundError('Oatk requires nhmmscan: ' + nhmmscan)
    return dict(schema='mw-oatk-assembly-inputs-1', raw=_fingerprint(raw), k=k, c_factor=c,
                oatk=dict(tool, sha256=sha256(tool['path'])),
                nhmmscan=dict(path=str(Path(scanner).resolve()), sha256=sha256(scanner)),
                databases={str(Path(db).resolve()): {suffix: sha256(db + suffix) if Path(db + suffix).is_file() else None
                                                    for suffix in ('', '.h3f', '.h3i', '.h3m', '.h3p')}
                           for db in dbs})


_ASSEMBLY_OUTPUTS = ('.mito.ctg.fasta', '.pltd.ctg.fasta', '.mito.gfa', '.pltd.gfa', '.utg.final.gfa',
                     '.utg.gfa', '.annot_mito.txt', '.annot_pltd.txt', '.mito.bed', '.pltd.bed',
                     '.mito.ctg.bed', '.pltd.ctg.bed')


def _output_hashes(prefix, log):
    from .baits import sha256
    return {suffix: sha256(prefix + suffix) if Path(prefix + suffix).is_file() else None for suffix in _ASSEMBLY_OUTPUTS} | \
           {'oatk.log': sha256(log) if Path(log).is_file() else None}


def _attempt(tool, raw, prefix, threads, nhmmscan, dbs, k, c):
    """Reuse only a provenance-matched attempt; failed reruns cannot publish stale output as fresh."""
    from . import baits
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    mt, pt = prefix + '.mito.ctg.fasta', prefix + '.pltd.ctg.fasta'
    log = os.path.join(os.path.dirname(prefix), 'oatk.log')
    manifest = prefix + '.attempt.json'
    identity = _assembly_identity(tool, raw, nhmmscan, dbs, k, c)
    try:
        prior = json.loads(Path(manifest).read_text())
    except (OSError, ValueError):
        prior = {}
    if not isinstance(prior, dict):
        prior = {}
    reused = prior.get('inputs') == identity and prior.get('outputs') == _output_hashes(prefix, log) and \
        prior.get('status') in ('done', 'no_mitochondrial_bait')
    if not reused:
        # Old files are left untouched until this attempt has a validated result. A
        # negative run cannot inherit a previous attempt's contigs or annotations.
        with tempfile.TemporaryDirectory(prefix='.oatk-attempt-', dir=os.path.dirname(prefix)) as staging:
            fresh = os.path.join(staging, os.path.basename(prefix))
            fresh_log = os.path.join(staging, 'oatk.log')
            cmd = [tool['path'], '-k', str(k), '-c', '0', '-t', str(threads), '--nhmmscan', nhmmscan,
                   '-m', dbs[0], '-p', dbs[1], '-o', fresh, str(Path(raw).resolve())]
            with open(fresh_log, 'w') as fh:
                process = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT,
                                         env=dict(os.environ, OATK_C_FACTOR=str(c)))
            text = Path(fresh_log).read_text()
            no_mito = process.returncode == 1 and 'no mitochondrial segments found' in text
            if process.returncode and not no_mito:
                failed_log = prefix + '.failed.log'
                baits.write_if_changed(failed_log, text)
                raise RuntimeError(f'Oatk failed ({process.returncode}); previous artifacts were not reused; see {failed_log}')
            if not no_mito:
                if not Path(fresh + '.mito.ctg.fasta').is_file() or not Path(fresh + '.annot_mito.txt').is_file():
                    raise RuntimeError('Oatk succeeded without required mitochondrial contig/annotation outputs: ' + prefix)
                if not baits._contigs(fresh + '.mito.ctg.fasta')[0]:
                    raise RuntimeError('Oatk succeeded with no mitochondrial contig records: ' + prefix)
                core_genes(fresh + '.mito.ctg.fasta', fresh + '.annot_mito.txt')
            if _assembly_identity(tool, raw, nhmmscan, dbs, k, c) != identity:
                raise RuntimeError('Oatk inputs changed during assembly; no new outputs or provenance were published')
            for suffix in _ASSEMBLY_OUTPUTS:
                src, dst = Path(fresh + suffix), Path(prefix + suffix)
                if src.exists():
                    baits.write_if_changed(dst, src.read_bytes())
                elif dst.exists():
                    dst.unlink()          # successful rerun no longer produced this owned cache artifact
            baits.write_if_changed(log, text)
        prior = dict(inputs=identity, outputs=_output_hashes(prefix, log),
                     status='no_mitochondrial_bait' if no_mito else 'done',
                     raw_identity_contract='absolute path, byte size, nanosecond mtime; metadata-preserving in-place edits are outside this contract')
        baits.write_if_changed(manifest, json.dumps(prior, sort_keys=True, indent=1) + '\n')
    genes, bp = core_genes(mt, prefix + '.annot_mito.txt')
    rec = dict(c_factor=c, core_genes=len(genes), mt_bp=bp, mt=mt if os.path.exists(mt) else None,
               pt=pt if os.path.exists(pt) else None, genes=genes, missing=[g for g in CORE if g not in genes],
               prefix=prefix, provenance=prior, provenance_file=manifest, reused=reused)
    if os.path.exists(log):
        rec.update(parse_log(open(log).read()))
    return rec


def run(raw, out_dir, sample, threads, binary, nhmmscan, db_dir, lineage='angiosperm', read_type='hifi', evidence_dir=None):
    """-> (recruitment mt bait, primary plastid, report including separate primary mt/pt paths)."""
    from . import baits
    tool = identity(binary)
    k = K[read_type]
    dbs = [os.path.join(db_dir, f'{lineage}_{kind}.fam') for kind in ('mito', 'pltd')]
    for d in dbs:
        if not os.path.exists(d):
            raise SystemExit(f'Oatk database missing: {d} (OatkDB, e.g. v20230210)')
    attempts, best = [], None
    for i, c in enumerate(C_FACTORS):
        where = out_dir if i == 0 else os.path.join(out_dir, f'c{c}')
        rec = _attempt(tool, raw, os.path.join(where, sample), threads, nhmmscan, dbs, k, c)
        attempts.append(rec)
        if rec['mt'] and (best is None or rec['core_genes'] > best['core_genes']):
            best = rec
        if best and best['core_genes'] == len(CORE):
            break
    if best is None or best['core_genes'] == 0:
        peak = next((r.get('kmer_peak_hom') for r in attempts if r.get('kmer_peak_hom')), None)
        raise SystemExit(f"Oatk assembled no mitochondrion at {', '.join(f'{c} x' for c in C_FACTORS)} the nuclear "
                         f"k-mer peak ({peak}): the reads carry too little mt sequence (a library with little "
                         f"organelle DNA?); see {os.path.join(out_dir, 'oatk.log')}")
    pt = best['pt'] or next((r['pt'] for r in attempts if r['pt']), None)
    if not pt:
        raise SystemExit(f'Oatk produced no plastid contigs; see {os.path.join(out_dir, "oatk.log")}')
    report = dict(tool=tool, k=k, read_type=read_type, lineage=lineage, c_factor=best['c_factor'],
                  c=best.get('c'), kmer_peak_hom=best.get('kmer_peak_hom'), core_genes=best['core_genes'],
                  core_genes_of=len(CORE), core_missing=best['missing'], mt_bp=best['mt_bp'],
                  attempts=attempts,
                  mito_contigs=sum(1 for l in open(best['mt']) if l.startswith('>')),
                  pltd_contigs=sum(1 for l in open(pt) if l.startswith('>')))
    recruitment, supplemental = baits.prepare(attempts, best, evidence_dir or os.path.join(out_dir, 'bait_evidence'))
    report.update(supplemental, primary_mt=best['mt'], primary_pt=pt,
                  candidate_ledger=str(Path(evidence_dir or os.path.join(out_dir, 'bait_evidence')) / 'bait_candidates.json'))
    return recruitment, pt, report
