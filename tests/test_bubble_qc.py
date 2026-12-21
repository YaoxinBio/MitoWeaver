import pytest

from mitoweaver import qc


@pytest.mark.parametrize('forks,ratio,status,reasons', [
    (0, 0, 'no_trigger', []),
    (1, .79, 'no_trigger', []),
    (1, .8, 'review', ['near_balanced_popped_branch']),
    (2, .995, 'review', ['near_balanced_popped_branch']),
    (3, .2, 'review', ['multiple_high_support_popped_forks']),
    (3, .9, 'review', ['multiple_high_support_popped_forks', 'near_balanced_popped_branch']),
])
def test_a_single_balanced_pop_is_visible_without_claiming_a_haplotype(forks, ratio, status, reasons):
    q = qc.bubble_review(dict(bubble_loci_high_support=forks, bubble_max_share=ratio))
    assert q['status'] == status and q['reasons'] == reasons
    assert q['independent_physical_loci'] is False
    assert q['sequence_phase_established'] is False
    assert q['source_established'] is False


def test_absent_builder_evidence_is_not_a_negative_result():
    assert qc.bubble_review({})['status'] == 'unavailable'
