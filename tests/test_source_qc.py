import json

import pytest

from mitoweaver import qc, report, samples


@pytest.mark.parametrize('nuclear,mt,status', [
    (29.71, 23.7, 'not_separated'), (25.33, 47.7, 'not_separated'),
    (10, 20, 'not_separated'), (10, 20.01, 'separated'),
    (None, 20, 'unknown'), (10, 0, 'unknown'), (0, 10, 'unknown'),
    (float('nan'), 20, 'unknown'), (10, float('inf'), 'unknown'),
])
def test_depth_band_is_a_diagnostic_and_not_a_source_assignment(nuclear, mt, status):
    q = qc.depth_source(nuclear, mt)
    assert q['status'] == status
    assert q['source_assignment_changed'] is False
    if status == 'unknown':
        assert q['mt_to_nuclear_ratio'] is None


def test_older_low_mt_depth_results_report_source_ambiguity(tmp_path):
    doc = dict(sample='case A-like', mitoweaver=dict(version='0.9.13'), stages={}, warnings=[],
               results=dict(reads=dict(nuclear_depth=29.71), mt_graph=dict(per_copy_level=23.7, mt_reads=596),
                            junctions=dict(nuclear_level_nodes=[dict(node='m1', bp=50, coverage=1)])))
    report.write(str(tmp_path) + '/', doc)
    text = (tmp_path / 'README.md').read_text()
    assert '**Source ambiguity**' in text
    assert 'do not establish NUMT origin' in text
    assert 'likely nuclear' not in text
    (tmp_path / 'mitoweaver.json').write_text(json.dumps(doc))
    row = samples.row(tmp_path)
    assert row['source_depth_status'] == 'not_separated'
    assert 'source ambiguity' in row['check']
