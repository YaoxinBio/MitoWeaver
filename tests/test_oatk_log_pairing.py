"""The nuclear peak reported for Oatk must belong to its threshold-setting stage."""
import pytest

from mitoweaver import oatk


@pytest.mark.parametrize('setting', [
    '[M::syncasm] set minimum kmer coverage as 52 (OATK_C_FACTOR 2 x kmer peak_hom 26; peak_het -1 ignored)',
    '[M::syncasm] set minimum kmer coverage as 52',
])
def test_oatk_uses_the_peak_paired_with_the_threshold_before_error_correction(setting):
    text = '\n'.join([
        '[M::sr_db_stat] kmer peak_hom: 26; peak_het: -1', setting,
        '[M::read_error_correction] Error Correction Summary Results',
        '[M::sr_db_stat] kmer peak_hom: 1000; peak_het: 26',
    ])
    assert oatk.parse_log(text) == dict(c=52, kmer_peak_hom=26)


def test_oatk_setting_line_peak_takes_precedence_over_prior_statistics():
    text = ('[M::sr_db_stat] kmer peak_hom: 1000; peak_het: 26\n'
            '[M::syncasm] set minimum kmer coverage as 52 '
            '(OATK_C_FACTOR 2 x kmer peak_hom 26; peak_het -1 ignored)\n')
    assert oatk.parse_log(text) == dict(c=52, kmer_peak_hom=26)


def test_oatk_reads_a_paired_setting_without_separate_peak_statistics():
    text = ('[M::syncasm] set minimum kmer coverage as 52 '
            '(OATK_C_FACTOR 2 x kmer peak_hom 26; peak_het -1 ignored)\n')
    assert oatk.parse_log(text) == dict(c=52, kmer_peak_hom=26)


def test_oatk_last_threshold_uses_its_own_peak():
    text = ('[M::sr_db_stat] kmer peak_hom: 26; peak_het: -1\n'
            '[M::syncasm] set minimum kmer coverage as 130\n'
            '[M::sr_db_stat] kmer peak_hom: 41; peak_het: -1\n'
            '[M::syncasm] set minimum kmer coverage as 82\n'
            '[M::sr_db_stat] kmer peak_hom: 1000; peak_het: 41\n')
    assert oatk.parse_log(text) == dict(c=82, kmer_peak_hom=41)


@pytest.mark.parametrize('text, expected_c', [
    ('', None),
    ('[M::sr_db_stat] kmer peak_hom: 1000; peak_het: 26\n', None),
    ('[M::syncasm] set minimum kmer coverage as 52\n'
     '[M::sr_db_stat] kmer peak_hom: 1000; peak_het: 26\n', 52),
    ('[M::sr_db_stat] kmer peak_hom: 26; peak_het: -1\n'
     '[M::syncasm] set minimum kmer coverage as 130\n'
     '[M::syncasm] set minimum kmer coverage as 52\n', 52),
    ('[M::sr_db_stat] kmer peak_hom: -1; peak_het: -1\n'
     '[M::syncasm] set minimum kmer coverage as 52\n', 52),
])
def test_oatk_does_not_invent_a_peak_when_no_pair_was_logged(text, expected_c):
    assert oatk.parse_log(text) == dict(c=expected_c, kmer_peak_hom=None)
