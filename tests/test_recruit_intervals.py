"""Recruitment must count query bases, not overlapping alignment records."""
import csv
import random
from types import SimpleNamespace

import pytest

from mitoweaver import recruit


def _bases(intervals):
    return {x for start, end in intervals for x in range(start, end)}


def test_score_overlapping_hits_do_not_pass_the_mt_length_gate():
    score, bp, intervals = recruit._score([(0, 700, 0), (500, 900, 0)])
    assert (score, bp, intervals) == (900, 900, [(0, 900)])
    assert bp < recruit.MIN_MT_BP
    assert recruit._uncovered(intervals, []) == 900


def test_score_does_not_subtract_shared_overlap_twice():
    mt = [(0, 1000, 0), (500, 1400, 0), (800, 1700, 0)]
    assert recruit._score(mt) == (1700, 1700, [(0, 1700)])
    assert recruit._score(mt)[0] > recruit._score([(0, 1600, 0)])[0]
    assert recruit._uncovered([(0, 1700)], [(0, 1600)]) == 100


@pytest.mark.parametrize('extra, bp', [(99, 1000), (100, 1100)])
def test_score_keeps_the_novel_base_threshold(extra, bp):
    # A skipped alignment must not extend the covered set.
    assert recruit._score([(0, 1000, 0), (500, 1000 + extra, 0)]) == (bp, bp, [(0, bp)])


def test_score_keeps_priority_and_proportional_edit_penalty():
    # The first hit wins on raw span minus edits. Only 500 new bases of the
    # second hit receive its edit density, even though both full hits overlap.
    score, bp, intervals = recruit._score([(500, 1500, 100), (0, 1000, 50)])
    assert (score, bp, intervals) == (1400, 1500, [(0, 1500)])


def test_score_matches_an_independent_per_base_oracle():
    rng = random.Random(916)
    for _ in range(400):
        alns = []
        for _ in range(rng.randrange(16)):
            start, end = sorted(rng.sample(range(1800), 2))
            alns.append((start, end, rng.randrange(end - start + 1)))
        covered, expected_score = set(), 0.0
        for start, end, edits in sorted(alns, key=lambda a: a[2] - (a[1] - a[0])):
            new = set(range(start, end)) - covered
            if len(new) >= 100:
                expected_score += len(new) * (1 - edits / (end - start))
                covered.update(new)
        score, bp, intervals = recruit._score(alns)
        assert score == pytest.approx(expected_score)
        assert bp == len(covered)
        assert _bases(intervals) == covered
        assert sum(y - x for x, y in intervals) == bp
        assert all(a[1] < b[0] for a, b in zip(intervals, intervals[1:]))


def test_uncovered_matches_set_difference_with_overlapping_inputs():
    rng = random.Random(917)
    for _ in range(400):
        sides = [[tuple(sorted(rng.choices(range(200), k=2)))
                  for _ in range(rng.randrange(12))] for _ in range(2)]
        a, b = sides
        assert recruit._uncovered(a, b) == len(_bases(a) - _bases(b))
    assert recruit._uncovered([(0, 700), (500, 900)], []) == 900
    assert recruit._uncovered([(0, 900), (0, 900)], [(0, 400), (300, 900)]) == 0
    assert recruit._uncovered([(0, 500), (500, 900)], [(400, 600)]) == 700


def test_recruit_uses_union_lengths_and_scores_in_both_decision_branches(tmp_path, monkeypatch):
    # This exercises the public recruitment operation and its durable audit TSV,
    # using fixed PAF records so mapping heuristics cannot hide arithmetic errors.
    alignments = {
        'short': {'mt': [(0, 700), (500, 900)], 'pt': []},
        'score_wins': {'mt': [(0, 1000), (500, 1400), (800, 1700)], 'pt': [(0, 1600)]},
        'mt_only_short': {'mt': [(0, 700), (500, 1100)], 'pt': [(900, 2500)]},
        'mt_only_enough': {'mt': [(0, 700), (500, 1200)], 'pt': [(1000, 2500)]},
    }
    paf = []
    for read, organs in alignments.items():
        for organ, intervals in organs.items():
            for start, end in intervals:
                fields = [read, 3000, start, end, '+', f'{organ}|bait', 3000,
                          start, end, end - start, end - start, 60, 'NM:i:0']
                paf.append('\t'.join(map(str, fields)) + '\n')
    monkeypatch.setattr(recruit.subprocess, 'Popen', lambda *a, **k:
                        SimpleNamespace(stdout=iter(paf), wait=lambda: 0, returncode=0))
    reads, mt, pt, out = [tmp_path / name for name in ('reads.fa', 'mt.fa', 'pt.fa', 'candidates.fa')]
    reads.write_text(''.join(f'>{read}\n' + 'A' * 3000 + '\n' for read in alignments))
    for path in (mt, pt):
        path.write_text('>bait\n' + 'A' * 3000 + '\n')
    stats = recruit.recruit(str(reads), str(mt), str(pt), str(out))
    assert {r for r, _ in recruit._records(str(out))} == {'score_wins', 'mt_only_enough'}
    assert stats['written'] == stats['recruited'] == 2
    assert stats['recruited_mt_beyond_plastid'] == 1
    assert stats['raw_reads'] == 4 and stats['raw_bases'] == 12000
    with open(str(out) + '.recruit.tsv') as f:
        rows = {row['read']: row for row in csv.DictReader(f, delimiter='\t')}
    assert rows['short']['mt_bp'] == rows['short']['mt_only_bp'] == '900'
    assert rows['score_wins']['mt_score'] == '1700'
    assert rows['mt_only_short']['mt_only_bp'] == '900'
    assert rows['mt_only_enough']['mt_only_bp'] == '1000'


def _fixed_mt_paf(monkeypatch, reads):
    paf = ['\t'.join(map(str, [r, 3000, 0, 3000, '+', 'mt|bait', 3000, 0, 3000, 3000, 3000, 60, 'NM:i:0'])) + '\n'
           for r in reads]
    monkeypatch.setattr(recruit.subprocess, 'Popen', lambda *a, **k:
                        SimpleNamespace(stdout=iter(paf), wait=lambda: 0, returncode=0))


def test_a_record_repeated_in_the_reads_is_one_molecule(tmp_path, monkeypatch):
    """12 wild-rice read files (merged from overlapping inputs; case E written twice) repeat records verbatim: each is
    written and counted once, and the repeats are reported."""
    _fixed_mt_paf(monkeypatch, ['a', 'a', 'b'])
    reads, mt, pt, out = [tmp_path / n for n in ('reads.fa', 'mt.fa', 'pt.fa', 'candidates.fa')]
    reads.write_text('>a\n' + 'A' * 3000 + '\n>b\n' + 'C' * 3000 + '\n>a\n' + 'A' * 3000 + '\n')
    for path in (mt, pt):
        path.write_text('>bait\n' + 'A' * 3000 + '\n')
    stats = recruit.recruit(str(reads), str(mt), str(pt), str(out))
    assert [r for r, _ in recruit._records(str(out))] == ['a', 'b']
    assert stats['raw_reads'] == 2 and stats['raw_bases'] == 6000 and stats['raw_duplicate_records'] == 1


def test_an_id_with_two_sequences_is_refused(tmp_path, monkeypatch):
    _fixed_mt_paf(monkeypatch, ['a'])
    reads, mt, pt, out = [tmp_path / n for n in ('reads.fa', 'mt.fa', 'pt.fa', 'candidates.fa')]
    reads.write_text('>a\n' + 'A' * 3000 + '\n>a\n' + 'G' * 3000 + '\n')
    for path in (mt, pt):
        path.write_text('>bait\n' + 'A' * 3000 + '\n')
    with pytest.raises(ValueError, match='two different sequences'):
        recruit.recruit(str(reads), str(mt), str(pt), str(out))
