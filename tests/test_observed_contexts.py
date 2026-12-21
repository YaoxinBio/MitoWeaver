"""observed_contexts.tsv helpers (0.9.17)."""
from mitoweaver.catalogue_diagnostics import _span, _zmw


def test_span_runs_from_one_outer_port_node_to_the_other():
    t = ['m1+', 'm29+', 'm12-', 'm23-', 'm12+', 'm61-', 'm9+']
    assert _span(t, ['m23-'], {'m29', 'm61'}) == (1, 5)      # through the group's route
    assert _span(t, [], {'m29', 'm61'}) == (1, 5)            # a single region: the shortest stretch holding both
    assert _span(t, ['m7+'], {'m29', 'm61'}) is None


def test_subreads_of_one_zmw_are_one_molecule():
    assert _zmw('m64446e_230426_091047/787395/ccs') == _zmw('m64446e_230426_091047/787395/0_22755')
    assert _zmw('read_7') == 'read_7'


def test_a_route_reaching_only_one_port_is_not_a_context():
    # The stretch ran from the read start when one side never met an outer port node
    assert _span(['m29+', 'm12-', 'm23-', 'm12+', 'm61-', 'm9+'], ['m23-'], {'m1', 'm61'}) is None
