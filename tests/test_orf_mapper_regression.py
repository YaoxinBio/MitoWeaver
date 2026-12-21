"""Synthetic overlap and competing-target regressions using minimap2."""
import random
import shutil
import subprocess

import pytest

from mitoweaver import chimeric as C
from mitoweaver import orfs as O


pytestmark = pytest.mark.skipif(not shutil.which('minimap2'), reason='minimap2 not on PATH')


def _dna(seed, length):
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(length))


SHORT_QUERY = _dna(813, 333)


def _fasta(path, records):
    path.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in records))
    return str(path)


def _map(tmp_path, label, query, reads, ratio=None, limit=200):
    """Keep PAF and stderr in pytest's retained temporary directory for failed-regression diagnosis."""
    log = tmp_path / (label + '.log')
    if ratio is None:
        lines = list(O.map_reads('minimap2', query, reads, 1, str(log)))
    else:
        with log.open('w') as err:
            result = subprocess.run(['minimap2', '-c', '-x', 'map-hifi', '-N', str(limit), '-p', str(ratio),
                                     '-t', '1', query, reads], stdout=subprocess.PIPE, stderr=err, text=True,
                                    check=True)
        lines = result.stdout.splitlines(keepends=True)
    (tmp_path / (label + '.paf')).write_text(''.join(lines))
    return O.read_hits(lines)


def _carrier(tmp_path, carrier):
    # Match the observed overlap geometry: opposite-strand 3,132 bp competitor, 201/333 bp overlap.
    long_on_read = _dna(801, 2931) + SHORT_QUERY[:201]
    long_orf = O.rc(long_on_read)
    molecule = long_on_read + SHORT_QUERY[201:]
    positive = {f'carrier{carrier:02d}_mt{i}' for i in range(6)}
    nuclear = f'carrier{carrier:02d}_nuclear'
    records = [(name, _dna(carrier * 100 + i, 500) + molecule + _dna(999 + i, 500))
               for i, name in enumerate(sorted(positive) + [nuclear])]
    # Other source assignments do not contribute to the mt dose; the extra mt reads fix its denominator at 100.
    sources = {name: 'mt' for name in positive}
    sources.update({f'carrier{carrier:02d}_background{i}': 'mt' for i in range(94)})
    sources[nuclear] = 'nuclear_flank'
    return _fasta(tmp_path / 'reads.fa', records), long_orf, positive, nuclear, sources


@pytest.mark.parametrize('carrier', range(1, 11))
def test_short_query_ten_carriers_survive_library_expansion_and_reordering(tmp_path, carrier):
    assert len(SHORT_QUERY) == 333
    reads, long_orf, positive, nuclear, sources = _carrier(tmp_path, carrier)
    short = ('SHORT_QUERY', SHORT_QUERY)
    long = ('long_opposite_strand', long_orf)
    decoy = ('unrelated', _dna(981, 1000))
    singleton = _fasta(tmp_path / 'single.fa', [short])
    expanded = _fasta(tmp_path / 'expanded.fa', [long, short, decoy])
    reordered = _fasta(tmp_path / 'reordered.fa', [decoy, short, long])
    old_hom, old_struct = _map(tmp_path, 'old_p05', expanded, reads, ratio=0.5)
    assert not old_hom.get('SHORT_QUERY') and not old_struct.get('SHORT_QUERY')
    expected = positive | {nuclear}
    for label, query in [('single', singleton), ('expanded', expanded), ('reordered', reordered)]:
        hom, struct = _map(tmp_path, label, query, reads)
        assert hom['SHORT_QUERY'] == struct['SHORT_QUERY'] == expected
        row = dict(orf='SHORT_QUERY')
        assert O.support([row], hom, struct, sources) == 100
        assert (row['mt_reads_structure'], row['reads_structure'], row['dose_per_1000_mt'],
                row['read_supported']) == (6, 7, 60.0, 1)
        assert row['other_source_reads'] == 'nuclear_flank:1'


def test_reference_scan_uses_the_same_short_orf_rescue_and_source_gate(tmp_path):
    reads, long_orf, positive, nuclear, sources = _carrier(tmp_path, 1)
    query = _fasta(tmp_path / 'reference_query.fa', [('long', long_orf), ('SHORT_QUERY', SHORT_QUERY)])
    assert C.reference_reads('minimap2', query, reads, sources, {'SHORT_QUERY': []}, 1,
                             str(tmp_path / 'reference.log')) == {'SHORT_QUERY': 1}
    # A nuclear-only homolog must still be rejected as mt structural support.
    sources.update({name: 'nuclear_flank' for name in positive | {nuclear}})
    assert C.reference_reads('minimap2', query, reads, sources, {'SHORT_QUERY': []}, 1,
                             str(tmp_path / 'nuclear_only.log')) == {'SHORT_QUERY': 0}


def test_p0_retains_more_than_200_competing_targets(tmp_path):
    # 205 equal-scoring targets expose a -N200 cap without depending on ranking/ties or target ordering.
    sequence = _dna(22061, 1000)
    names = {f'orf{i:03d}' for i in range(205)}
    query = _fasta(tmp_path / 'many.fa', [(name, sequence) for name in sorted(names)])
    reads = _fasta(tmp_path / 'one.fa', [('carrier', _dna(777, 300) + sequence + _dna(778, 300))])
    _, old = _map(tmp_path, 'old_limit200', query, reads, ratio=0.5)
    assert len(old) == 201
    _, fixed = _map(tmp_path, 'fixed', query, reads)
    _, p0_limit1 = _map(tmp_path, 'p0_limit1', query, reads, ratio=0, limit=1)
    assert set(fixed) == set(p0_limit1) == names
    assert all(fixed[name] == p0_limit1[name] == {'carrier'} for name in names)
