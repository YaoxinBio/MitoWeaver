"""Evidence limits shared by the run, report and batch summary; never source filters."""
import math


NUCLEAR_LEVEL = 2.0  # existing nuclear-level QC band, not a confidence interval
HIGH_SUPPORT_POPPED_FORKS = 3
NEAR_BALANCED_POP = 0.8


def depth_source(nuclear_depth, mt_level):
    """Can these point estimates separate the mt per-copy level from the nuclear QC band?"""
    def positive(value):
        return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value > 0

    valid = positive(nuclear_depth) and positive(mt_level)
    ratio = mt_level / nuclear_depth if valid else None
    status = 'unknown' if not valid else 'not_separated' if ratio <= NUCLEAR_LEVEL else 'separated'
    return dict(status=status, nuclear_depth=nuclear_depth if positive(nuclear_depth) else None,
                mt_per_copy_depth=mt_level if positive(mt_level) else None, mt_to_nuclear_ratio=ratio,
                nuclear_level_fold=NUCLEAR_LEVEL,
                basis='point estimates compared with the existing nuclear-level QC band, not confidence intervals',
                source_assignment_changed=False)


def from_results(results):
    """Also make the evidence limit visible when rendering an older result with both depth estimates."""
    return results.get('source_qc') or depth_source(results.get('reads', {}).get('nuclear_depth'),
                                                  results.get('mt_graph', {}).get('per_copy_level'))


def bubble_review(built):
    """Review triggers for graph simplification; never evidence of a phased mt haplotype."""
    forks = built.get('high_support_popped_forks', built.get('bubble_loci_high_support'))
    ratio = built.get('bubble_max_share')
    reasons = []
    if forks is not None and forks >= HIGH_SUPPORT_POPPED_FORKS:
        reasons.append('multiple_high_support_popped_forks')
    if forks and ratio is not None and ratio >= NEAR_BALANCED_POP:
        reasons.append('near_balanced_popped_branch')
    return dict(status='unavailable' if forks is None else 'review' if reasons else 'no_trigger',
                high_support_popped_forks=forks, max_weak_heavy_ratio=ratio, reasons=reasons,
                independent_physical_loci=False, sequence_phase_established=False, source_established=False)
