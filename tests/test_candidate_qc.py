import json
import subprocess
import sys

from mitoweaver import candidate_qc as cq


def _fa(tmp_path, seqs):
    p = tmp_path / 'c.fa'
    p.write_text(''.join(f'>r{i}\n{s[:7]}\n{s[7:]}\n' for i, s in enumerate(seqs)))
    return str(p)


def test_fasta_bases_multiline(tmp_path):
    assert cq.fasta_bases(_fa(tmp_path, ['A' * 10, 'C' * 30])) == (2, 40)


def test_mb_per_x_primary_rule():
    # 4.68 Gb candidates at nuclear depth 9.5 -> 493 Mb per 1 x: stalled barley example
    r = cq.evaluate(4_682_904_353, 40_000_006_289, nuclear_depth=9.5)
    assert r['rule'] == 'mb_per_x' and r['status'] == 'candidate_inflation' and round(r['mb_per_x']) == 493
    # largest finished sample (potato 126.5 Mb per 1 x) passes
    assert cq.evaluate(int(126.5e6 * 12.5), 50_000_000_000, nuclear_depth=12.5)['status'] == 'pass'


def test_mb_per_x_ignores_genome_size_share():
    # Arabidopsis-like: 5.5 % share (above the 0.06 fallback? no, below) but small genome; with depth the per-x rule decides
    r = cq.evaluate(7_000, 100_000, nuclear_depth=0.0001)        # 70 Mb per 1 x -> pass even at a 7 % share
    assert r['rule'] == 'mb_per_x' and r['status'] == 'pass'


def test_fallback_without_depth():
    assert cq.evaluate(7_000, 100_000)['rule'] == 'fraction'
    assert cq.evaluate(7_000, 100_000)['status'] == 'candidate_inflation'


def test_reads_only_with_depth_no_raw_bases():
    r = cq.evaluate(3_000_000_000, None, nuclear_depth=9.5)
    assert r['status'] == 'candidate_inflation' and r['fraction'] is None


def test_pass_below_fraction():
    r = cq.evaluate(1_000, 100_000, 10, 1_000)      # 1 %
    assert r['status'] == 'pass' and r['fraction'] == 0.01 and r['reasons'] == []


def test_inflation_above_fraction():
    r = cq.evaluate(12_800, 100_000, 120, 1_000)    # 12.8 %, like the stalled barley
    assert r['status'] == 'candidate_inflation' and r['reasons']


def test_boundary_equal_is_pass():
    assert cq.evaluate(6_000, 100_000)['status'] == 'pass'      # > 0.06 stops, == does not
    assert cq.evaluate(6_001, 100_000)['status'] == 'candidate_inflation'


def test_absolute_cap_optional():
    assert cq.evaluate(5_000, 100_000, max_bases=None)['status'] == 'pass'
    assert cq.evaluate(5_000, 100_000, max_bases=4_000)['status'] == 'candidate_inflation'


def test_threshold_configurable():
    assert cq.evaluate(12_800, 100_000, max_fraction=0.2)['status'] == 'pass'


def test_no_raw_bases_not_evaluated():
    assert cq.evaluate(10, 0)['status'] == 'not_evaluated'
    assert cq.evaluate(10, None)['status'] == 'not_evaluated'


def test_message_names_rule_and_weak_signal():
    r = cq.evaluate(12_800, 100_000)
    m = cq.message(r, 2)
    assert m.startswith('candidate_inflation') and 'mt_signal_weak' in m and '--max-candidate-mb-per-x' in m


def test_cli_exit_codes(tmp_path):
    fa = _fa(tmp_path, ['A' * 100])
    ok = subprocess.run([sys.executable, '-m', 'mitoweaver.candidate_qc', '--candidates', fa, '--raw-bases', '100000'],
                        capture_output=True, text=True)
    assert ok.returncode == 0 and json.loads(ok.stdout)['status'] == 'pass'
    bad = subprocess.run([sys.executable, '-m', 'mitoweaver.candidate_qc', '--candidates', fa, '--raw-bases', '1000'],
                         capture_output=True, text=True)
    assert bad.returncode == 1 and json.loads(bad.stdout)['status'] == 'candidate_inflation'


def test_run_options_parse():
    from mitoweaver import run
    src = open(run.__file__).read()
    for opt in ('--max-candidate-mb-per-x', '--max-candidate-fraction', '--max-candidate-gb', '--allow-candidate-inflation'):
        assert opt in src
    assert "R.doc['results']['candidate_qc']" in src and 'mt_signal_weak' in src
