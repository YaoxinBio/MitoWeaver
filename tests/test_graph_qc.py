"""mitoweaver.graph_qc: nuclear-contamination / completeness alerts and minor-detection power (0.9.20; codex review of the
NUMT pipeline, section 2). Reference numbers are the rice cases the rules were checked on."""
import csv

import pytest

from mitoweaver import graph_qc as Q


@pytest.mark.parametrize('name,n80,f5,graph_bp,status', [
    ('case A', 3605, 0.82, 268063, 'provisional'),     # nuclear repeats in the mt graph (found by the subcircle test)
    ('case B', 2592, 0.94, 86691, 'provisional'),
    ('case C', 254, 0.85, 290766, 'provisional'),     # moderate (>= 200 at >= 80 %) plus a short graph
    ('case S', 980, 0.03, 395393, 'pass'),             # many, but young NUMTs: a normal large-NUMT genome
    ('library A', 69, 0.16, 359547, 'pass'),
    ('short_only', 40, 0.10, 280000, 'review'),
    ('moderate_only', 600, 0.6, 400000, 'review'),
])
def test_rules_on_the_rice_cases(name, n80, f5, graph_bp, status):
    assert Q.rules(n80, f5, graph_bp)[0] == status


def test_rule_names_and_severity():
    assert Q.rules(2592, 0.94, 86691)[1] == ['strong_nuclear', 'severe_short_graph']
    assert Q.rules(254, 0.85, 290766)[1] == ['moderate_nuclear', 'short_graph', 'joint_moderate_and_short']
    assert Q.rules(None, None, 300000) == ('unknown', [])
    assert Q.rules(40, 0.1, 200000, graph_min_kb=150)[0] == 'pass'      # another species' expected size


def test_min_detectable_minor():
    assert Q.min_detectable(124) <= 0.05 < Q.min_detectable(110)
    assert 0.0095 < Q.min_detectable(628) <= 0.0101
    assert Q.min_detectable(2) is None and Q.min_detectable(0) is None


def test_catalogue_numbers_and_evaluate(tmp_path):
    p = tmp_path / 'numt_catalogue.tsv'
    rows = [('nuclear', 0.99, 1000), ('nuclear', 0.90, 3000), ('short_nuclear_contig', 0.93, 500),
            ('organelle_contig', 1.0, 200000), ('undetermined_contig', 1.0, 600)]
    p.write_text('numt\tcontig_class\tidentity_to_mt\tmt_bp\n' +
                 ''.join(f'C{i}\t{c}\t{d}\t{b}\n' for i, (c, d, b) in enumerate(rows)))
    n = Q.catalogue_numbers(str(p))
    assert n == dict(n80=4, f5=0.5, f5_bp=round(3500 / 5100, 4), numt_mt_bp=5100)
    assert Q.evaluate(str(p), 360000)['status'] == 'pass'
    assert Q.evaluate(None, 360000)['status'] == 'unknown'


def test_detection_power_column_is_appended_once(tmp_path):
    p = tmp_path / 'junctions.tsv'
    p.write_text('unit\tkind\tspanning_reads\nR1\trepeat_region\t2717\nR2\trepeat_region\t60\nL1\tlong_stem\t1\n')
    assert Q.add_detection_power(str(p)) == 2
    assert Q.add_detection_power(str(p)) == 2                            # idempotent
    rows = list(csv.DictReader(open(p), delimiter='\t'))
    assert list(rows[0]) == ['unit', 'kind', 'spanning_reads', 'min_detectable_minor']
    assert float(rows[0]['min_detectable_minor']) < 0.01 and rows[2]['min_detectable_minor'] == 'NA'
