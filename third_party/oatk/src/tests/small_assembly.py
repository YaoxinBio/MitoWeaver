"""Regression for uninitialized alignment workers on small assembly inputs."""
import pathlib
import random
import subprocess
import sys
import tempfile

binary = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else './syncasm').resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = pathlib.Path(tmp)
    reads = root / 'assembly.fa'
    rng = random.Random(22)
    reads.write_text(''.join('>contig%d\n%s\n' %
                            (i, ''.join(rng.choices('ACGT', k=6000))) for i in range(18)))
    expected = None
    for threads in (1, 8, 200):
        prefix = root / str(threads)
        result = subprocess.run([str(binary), '-k', '101', '-s', '11', '-c', '1',
                                 '-t', str(threads), '--no-read-ec', '--max-tip', '0',
                                 '-o', str(prefix), str(reads)],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert result.returncode == 0, (threads, result.returncode, result.stderr.decode())
        graphs = [pathlib.Path(str(prefix) + suffix).read_bytes()
                  for suffix in ('.utg.gfa', '.utg.final.gfa')]
        if expected is None:
            expected = graphs
        assert graphs == expected, 'thread count changed the graph'
    print('small assembly: 1/8/200 threads passed; graphs byte-identical')
