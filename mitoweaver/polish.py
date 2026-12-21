"""Node consensus: mt reads mapped to the node sequences, samtools consensus (HiFi model), repeated
until nothing changes. A node keeps its draft when no complete consensus is produced (short repeat
nodes that reads do not map to). Link overlaps are re-derived as the exact suffix/prefix match
nearest to the original overlap.
"""
import os
import subprocess
from .graph import UFG, rc

MAX_ROUNDS = 3


def _read_fa(path):
    out, n, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if n is not None:
                out[n] = ''.join(buf)
            n, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if n is not None:
        out[n] = ''.join(buf)
    return out


def polish(mt, reads_fa, work, minimap2='minimap2', samtools='samtools', threads=8):
    os.makedirs(work, exist_ok=True)
    seq = dict(mt.seq)
    for rnd in range(1, MAX_ROUNDS + 1):
        nodes = os.path.join(work, f'nodes.r{rnd}.fa')
        with open(nodes, 'w') as f:
            for n, s in seq.items():
                f.write(f'>{n}\n{s}\n')
        bam = os.path.join(work, f'reads.r{rnd}.bam')
        command = [minimap2, '-t', str(threads), '-ax', 'map-hifi', nodes, reads_fa]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as mapper:
            try:
                subprocess.run([samtools, 'sort', '-@4', '-o', bam, '-'], stdin=mapper.stdout, check=True)
            finally:
                mapper.stdout.close()
        if mapper.returncode:
            raise subprocess.CalledProcessError(mapper.returncode, command)
        subprocess.run([samtools, 'index', bam], check=True)
        cons = os.path.join(work, f'consensus.r{rnd}.fa')
        subprocess.run([samtools, 'consensus', '--config', 'hifi', '-a', '--show-del', 'no',
                        '--show-ins', 'yes', '-f', 'fasta', '-o', cons, bam], check=True)
        c = _read_fa(cons)
        changed = 0
        for n, s in list(seq.items()):
            x = c.get(n, '')
            if x and 'N' not in x and abs(len(x) - len(s)) <= max(3, 0.02 * len(s)):
                new = x
            elif x and len(x) == len(s):
                new = ''.join(d if a == 'N' else a for a, d in zip(x, s))
            else:
                new = s
            if new != s:
                seq[n] = new; changed += 1
        if changed == 0:
            break
    links, exact = {}, 0
    for (x, y), info in mt.links.items():
        if (x, y) in links or ((y[0], '-' if y[1] == '+' else '+'), (x[0], '-' if x[1] == '+' else '+')) in links:
            continue
        a = seq[x[0]] if x[1] == '+' else rc(seq[x[0]])
        b = seq[y[0]] if y[1] == '+' else rc(seq[y[0]])
        ov0 = info['ov']
        cands = [o for o in range(max(0, ov0 - 8), ov0 + 9) if o <= min(len(a), len(b)) and a[len(a) - o:] == b[:o]]
        ov = min(cands, key=lambda o: abs(o - ov0)) if cands else ov0
        exact += bool(cands)
        links[(x, y)] = dict(info, ov=ov)
    return UFG(seq, links), dict(rounds=rnd, exact_overlaps=exact, links=len(links))
