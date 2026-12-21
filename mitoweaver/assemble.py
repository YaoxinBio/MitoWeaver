"""mw assemble: the sample's own nuclear assembly from its own HiFi reads, for mw -g.

  mw assemble -i reads.fq.gz -o DIR [-s NAME] [-t 32] [--hifiasm-opts=-l0]

hifiasm (primary contigs) -> DIR/NAME.asm.fa, with DIR/assembly.json (hifiasm version, command, contigs, bases, N50,
seconds) and hifiasm's own files in DIR/hifiasm/. Options go to hifiasm unchanged: -l0 (default) for inbred lines and
selfing species; for a heterozygous sample, e.g. a wild outcrossing rice, let hifiasm purge duplicates
(--hifiasm-opts=-l3; write the value after '=', since it starts with '-'). MitoWeaver needs
the assembly of the same plant as the reads: another plant's assembly, even of the same cultivar, places NUMT reads
wrongly (a public reference can carry mt sequence in its NUMTs).
"""
import argparse
import json
import os
import subprocess
import time

from . import VERSION


def _peak_and_histogram(log):
    """hifiasm's last 'peak_hom: X; peak_het: Y' line and the k-mer histogram printed just before it (hifiasm prints a
    histogram and its peaks at each counting pass: raw reads first, corrected reads last) -> ((hom, het), {cov: n})"""
    import re
    found, hist, current = None, {}, {}
    for line in open(log, errors='replace'):
        m = re.search(r'ha_hist_line\]\s+(\d+):\s+\S*\s+(\d+)', line)
        if m:
            k = int(m.group(1))
            if k in current:                                # a new histogram starts
                current = {}
            current[k] = int(m.group(2))
            continue
        m = re.search(r'peak_hom: (-?\d+); peak_het: (-?\d+)', line)
        if m:
            found, hist = (int(m.group(1)), int(m.group(2))), current
    return found, hist


def kmer_peaks(log):
    """hifiasm's k-mer histogram peaks (its last 'peak_hom: X; peak_het: Y' line) -> (hom, het or None), or None.
    k = 51 on homopolymer-compressed reads: hom follows the read depth nearly 1:1 (rice case Q 22 vs 22.4, library B 82 vs 81).
    A peak stands above its histogram on both sides: its count exceeds the counts at half and at twice its coverage
    (the left test is skipped when hifiasm also names a heterozygous peak: it then calls the higher of two peaks het,
    hist.cpp). case D's histogram falls from coverage 4 on and hifiasm named a 0.5 % bump at 58-59 its peak (raw bases
    give ~21 x): at 29 the histogram is 20 x higher, no peak, None. A peak absent from its histogram is not
    trusted either; at p <= 2 the left test compares p with itself and fails."""
    if not log or not os.path.exists(log):
        return None
    found, hist = _peak_and_histogram(log)
    if not found or found[0] <= 0:
        return None
    p, het = found[0], (found[1] if found[1] > 0 else None)
    if hist:
        if p not in hist:
            return None
        left = hist.get(p // 2 + 1, 0) if het is None else 0
        if hist[p] <= left or hist[p] <= hist.get(2 * p, 0):
            return None
    return p, het


RD_BIAS = 1.5     # hifiasm's rd misses the read itself (+1) and is truncated to an integer (+0.5 expected)


def contig_layout(gfa):
    """[(contig, length, rd)] of hifiasm's primary contigs (<prefix>.bp.p_ctg.noseq.gfa S lines with LN and rd)"""
    out = []
    if gfa and os.path.exists(gfa):
        for line in open(gfa):
            if line.startswith('S\t'):
                f = line.rstrip('\n').split('\t')
                tags = dict(x.split(':', 2)[0::2] for x in f[3:] if x.count(':') >= 2)
                if 'LN' in tags and 'rd' in tags:
                    out.append((f[1], int(tags['LN']), int(tags['rd'])))
    return out


def contig_read_depth(gfa):
    """the reads per copy the assembly holds: the length-weighted median of hifiasm's contig read depth over the
    primary contigs, + RD_BIAS. hifiasm's rd (Overlaps.cpp get_ug_coverage) is per-base depth from exact overlaps
    of the contig's reads with each other: the read itself is not counted and the ratio is truncated to an integer,
    so it runs ~1.5 below the depth (rice case Q 21 against 22.4 from raw bases and k-mer peak 23; library A 64 / 66; library B 81 /
    85). Exact overlaps only: the depth per assembled copy whatever the assembly is (both haplotypes of a
    heterozygous genome, case D 8 + 1.5 against 12.2 from raw bases / 648 Mb), accurate reads only (library C 7 +
    1.5 against 27.7 raw, k-mer peak 7). Contigs with rd 0 (nothing overlaps them) are left out. A heterozygous
    assembly mixes haplotigs (rd) and collapsed stretches (2 rd): the median lands on the one that holds most of the
    length; c + 1 copies cover a collapsed stretch when it lands on haplotigs, and holds back haplotig NUMTs (never
    accepts them) when it lands on collapsed ones. A polyploid assembly breaks the c + 1 assumption. None when the
    file is missing or has no rd tags."""
    pairs = sorted((rd, L) for _, L, rd in contig_layout(gfa) if rd > 0)
    if not pairs:
        return None
    half, acc = sum(L for _, L in pairs) / 2, 0
    for rd, L in pairs:
        acc += L
        if acc >= half:
            return rd + RD_BIAS


def hifiasm(reads, out, name, threads=8, opts='-l0', exe='hifiasm'):
    """-> dict(assembly, contigs, bp, n50, version, command, seconds)"""
    d = os.path.join(out, 'hifiasm')
    os.makedirs(d, exist_ok=True)
    prefix = os.path.join(d, name)
    cmd = f'{exe} -o {prefix} -t {threads} {opts} {reads}'
    t = time.time()
    with open(os.path.join(d, 'hifiasm.log'), 'w') as log:
        subprocess.run(cmd, shell=True, check=True, stdout=log, stderr=subprocess.STDOUT)
    gfa = next(f for f in (prefix + '.bp.p_ctg.gfa', prefix + '.p_ctg.gfa') if os.path.exists(f))
    fa, lens = os.path.join(out, f'{name}.asm.fa'), []
    with open(fa, 'w') as o:
        for line in open(gfa):
            if line.startswith('S\t'):
                f = line.split('\t')
                o.write(f'>{f[1]}\n{f[2]}\n'); lens.append(len(f[2]))
    lens.sort(reverse=True)
    acc, n50 = 0, 0
    for x in lens:
        acc += x
        if 2 * acc >= sum(lens):
            n50 = x; break
    version = subprocess.run([exe, '--version'], capture_output=True, text=True).stdout.strip()
    peaks = kmer_peaks(os.path.join(d, 'hifiasm.log'))
    return dict(assembly=fa, contigs=len(lens), bp=sum(lens), n50=n50, version=version, command=cmd,
                seconds=round(time.time() - t, 1), kmer_peak_hom=peaks[0] if peaks else None,
                kmer_peak_het=peaks[1] if peaks else None)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='mw assemble', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-i', '--input', required=True, metavar='READS', help='all HiFi reads of the sample')
    ap.add_argument('-o', '--out', required=True, metavar='DIR')
    ap.add_argument('-s', '--sample', help='sample name (default: the output directory name)')
    ap.add_argument('-t', '--threads', type=int, default=8)
    ap.add_argument('--hifiasm-opts', default='-l0', help="hifiasm options (default -l0; --hifiasm-opts=-l3 for a heterozygous sample)")
    ap.add_argument('--hifiasm', default='hifiasm')
    a = ap.parse_args(argv)
    if not os.path.isfile(a.input):
        ap.error(f'-i {a.input}: no such file')
    name = a.sample or os.path.basename(os.path.abspath(a.out.rstrip('/')))
    res = hifiasm(a.input, a.out, name, a.threads, a.hifiasm_opts, a.hifiasm)
    json.dump(dict(mitoweaver=VERSION, sample=name, reads=os.path.abspath(a.input), **res),
              open(os.path.join(a.out, 'assembly.json'), 'w'), indent=1)
    print(res['assembly'])
