"""mitoweaver.chimeric: candidate ORFs absent from a reference set of normal cytoplasms (0.9.20; codex review fixes: failed
reference checks are reported, self-exclusion by directory, whole-structure presence besides local homology)."""
import io
import json
import os
import random
import shutil
import sys

import pytest

from mitoweaver import chimeric as C
from mitoweaver import orf_provenance as P


def test_coverage_ignores_short_hits_and_the_target_itself():
    lines = ['O1\t0|m3\t99.0\t120\t1\t120', 'O1\t0|m8\t85.0\t60\t201\t260', 'O1\t0|m4\t100\t30\t261\t290',
             'O1\t1|m1\t100\t300\t1\t300']                   # reference 1 is the target's own directory
    assert C.coverage(lines, {'O1': 300}, {'O1': '1'})['O1'] == (180, 120)


def test_keep_chimeric_and_rearranged_rules():
    assert C.classify(300, 180, 120, complete=False) == dict(hom80_bp=180, id95_bp=120, absent_bp=180, novel_bp=120,
                                                             kept=True, chimeric=1, rearranged=0)
    assert C.classify(300, 290, 280, complete=True)['kept'] is False
    # every piece exists in some reference, the whole in none (codex review): kept, rearranged
    r = C.classify(300, 300, 300, complete=False)
    assert r['kept'] and r['rearranged'] == 1 and r['chimeric'] == 0 and r['absent_bp'] == 0


def test_complete_presence_needs_one_hsp_over_the_whole_orf():
    lines = ['O1\t0|w1\t99.0\t300\t1\t300\t0', 'O1\t1|w2\t99.0\t150\t1\t150\t0', 'O1\t2|w9\t99.0\t300\t1\t300\t30',
             'O1\t3|w4\t100\t300\t300\t1\t0']
    assert C.complete_in(lines, {'O1': 300}, {'O1': '3'}) == {'O1': {'0'}}


def test_families_by_single_linkage():
    g = C.families(['0\t1\t99.0\t290\t300\t310', '1\t2\t95.0\t250\t310\t260', '2\t3\t99.0\t100\t260\t600'], 4)
    assert g[0] == g[1] == g[2] != g[3]


# ---- end to end with BLAST+ and minimap2
needs = pytest.mark.skipif(not (shutil.which('blastn') and shutil.which('makeblastdb') and shutil.which('minimap2')),
                           reason='BLAST+ / minimap2 not on PATH')
random.seed(11)
_rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
_CODONS = ['GCT', 'GGA', 'CTG', 'AAG', 'TCC', 'CAG', 'GTT', 'ACC']
_nostop = lambda n: ''.join(random.choice(_CODONS) for _ in range(n // 3))
SHARED, HOMO, NOVEL, TAIL = _rnd(2000), _nostop(150), _nostop(150), _rnd(600)
ORF = 'ATG' + HOMO + NOVEL + 'TAA'


def _mitoweaver(path, name, node, orf=None, reads=None):
    os.makedirs(os.path.join(path, 'work'), exist_ok=True)
    open(os.path.join(path, 'mt_graph.gfa'), 'w').write(f'S\tm1\t{node}\n')
    doc = dict(sample=name)
    if orf:
        row = dict.fromkeys(C.O.COLUMNS, '.')
        row.update(orf='O1', codons=len(orf) // 3 - 1, kd_max=1.0, tm_like=0, spans_link=0,
                   mt_reads_structure=20, dose_per_1000_mt=20.0, read_supported=1, nt=orf, protein='M')
        C.O.write([row], os.path.join(path, 'orfs.tsv'))
        if reads is None:
            reads = [node] * 20
    if reads is not None:
        open(os.path.join(path, 'work', 'candidates.fa'), 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
        open(os.path.join(path, 'reads.tsv'), 'w').write('read\tsource\n' + ''.join(f'r{i}\tmt\n' for i in range(len(reads))))
    if orf:
        candidates = os.path.join(path, 'work', 'candidates.fa')
        expected = P.inputs(path, candidates)
        result = P.run_checked(path, candidates, lambda: dict(orfs=1, read_supported=1,
                              candidate_reads=os.path.abspath(candidates)), expected)
        doc.update(stages=dict(orfs=dict(status='done', key=json.dumps(dict(inputs=expected)), result=result)),
                   results=dict(orfs=result))
    json.dump(doc, open(os.path.join(path, 'mitoweaver.json'), 'w'))
    return path


def _run(tmp_path, refs, targets, extra=()):
    lst = tmp_path / 'refs.txt'
    lst.write_text(''.join(r + '\n' for r in refs))
    out, old = io.StringIO(), sys.stdout
    sys.stdout = out
    try:
        code = C.main(['-r', str(lst), '-t', '1', *extra, *targets])
    finally:
        sys.stdout = old
    rows = [dict(zip(out.getvalue().splitlines()[0].split('\t'), l.split('\t'))) for l in out.getvalue().splitlines()[1:]]
    return code, rows


@needs
def test_a_failed_reference_read_check_is_not_reported_as_not_detected(tmp_path):
    tgt = _mitoweaver(str(tmp_path / 'T'), 'T', SHARED + ORF + TAIL, orf=ORF)
    ref = _mitoweaver(str(tmp_path / 'R'), 'R', SHARED + HOMO + TAIL, reads=[SHARED + HOMO + TAIL] * 20)
    fake = tmp_path / 'mm2'
    fake.write_text('#!/bin/sh\necho "fake failure" >&2\nexit 1\n')
    os.chmod(fake, 0o755)
    code, rows = _run(tmp_path, [ref], [tgt], ['--minimap2', str(fake)])
    assert code == 1
    assert rows[0]['reference_reads_unchecked'] == 'R:minimap2_failed' and rows[0]['in_reference_by_reads'] == '.'
    code, rows = _run(tmp_path, [ref], [tgt])
    assert code == 0 and rows[0]['reference_reads_unchecked'] == '.' and rows[0]['chimeric'] == '1'


@needs
def test_a_reference_without_reads_is_unchecked(tmp_path):
    tgt = _mitoweaver(str(tmp_path / 'T'), 'T', SHARED + ORF + TAIL, orf=ORF)
    ref = _mitoweaver(str(tmp_path / 'R'), 'R', SHARED + HOMO + TAIL)
    code, rows = _run(tmp_path, [ref], [tgt])
    assert rows[0]['reference_reads_unchecked'] == 'R:no_candidate_reads'


@needs
def test_the_target_is_never_its_own_reference_but_a_namesake_is(tmp_path):
    tgt = _mitoweaver(str(tmp_path / 'T'), 'S', SHARED + ORF + TAIL, orf=ORF, reads=[SHARED + ORF + TAIL] * 20)
    code, rows = _run(tmp_path, [tgt], [tgt])                    # the target in its own reference list
    assert rows[0]['complete_in_reference_graphs'] == '.' and rows[0]['in_reference_by_reads'] == '.'
    twin = _mitoweaver(str(tmp_path / 'other_dir'), 'S', SHARED + ORF + TAIL, reads=[SHARED + ORF + TAIL] * 20)
    code, rows = _run(tmp_path, [twin], [tgt])                   # same sample name, another directory: compared
    assert rows == []                                            # its graph has the whole ORF: not a candidate


@needs
def test_an_orf_made_of_pieces_from_different_references_is_kept_as_rearranged(tmp_path):
    a, b = _nostop(240), _nostop(240)
    orf = 'ATG' + a + b + 'TAA'
    tgt = _mitoweaver(str(tmp_path / 'T'), 'T', _rnd(500) + orf + _rnd(500), orf=orf)
    r1 = _mitoweaver(str(tmp_path / 'R1'), 'R1', _rnd(500) + 'ATG' + a + _rnd(500), reads=[])
    r2 = _mitoweaver(str(tmp_path / 'R2'), 'R2', _rnd(500) + b + 'TAA' + _rnd(500), reads=[])
    code, rows = _run(tmp_path, [r1, r2], [tgt])
    assert len(rows) == 1 and rows[0]['rearranged'] == '1' and rows[0]['complete_in_reference_graphs'] == '.'
    assert int(rows[0]['absent_bp']) < 60
