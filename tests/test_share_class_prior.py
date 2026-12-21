"""Allele enumeration must not create structural abundance merely by copying an identical column."""
import collections
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import sparse

from mitoweaver import shares


def _mixed(a, b, copies=1):
    left, right = ('J', 'R1', frozenset(('a', 'b'))), ('J', 'R1', frozenset(('c', 'd')))
    counts = [collections.Counter({left: 1}) for _ in range(copies)]
    counts += [collections.Counter({right: 1}), collections.Counter({left: 1})]
    return counts, {('J', 'R1'): collections.Counter({left: a, right: b})}, ['A'] * (copies + 1) + ['B']


@pytest.mark.parametrize('a,b', [(100, 0), (80, 20), (50, 50)])
def test_partially_distinguished_structure_is_invariant_to_duplicate_alleles(a, b):
    K, obs, keys = _mixed(a, b)
    before = shares.solve(K, obs, structural_keys=keys)
    K2, obs2, keys2 = _mixed(a, b, copies=4)
    after = shares.solve(K2, obs2, structural_keys=keys2)
    assert after['fit'] == before['fit']
    assert np.allclose([r['share_ref'] for r in before['structural_reference']],
                       [r['share_ref'] for r in after['structural_reference']], atol=1e-9, rtol=1e-8)
    assert after['reference'][:4] == [after['reference'][0]] * 4
    assert after['reference_prior'] == [.0625] * 4 + [.25, .5]
    assert after['reference_class_size'] == [4] * 4 + [1, 1]
    assert after['reference_structure_classes'] == [2] * 5 + [1]
    assert len(set(after['reference_class'][:4])) == 1
    assert after['reference_prior_mode'] == 'uniform_structures_observation_classes'


def test_empty_model_still_gives_equal_structure_mass():
    out = shares.solve([collections.Counter()] * 4, {}, structural_keys=['A', 'A', 'A', 'B'])
    assert np.allclose(out['reference'], [1 / 6] * 3 + [.5], atol=1e-12)
    assert np.allclose([r['share_ref'] for r in out['structural_reference']], [.5, .5], atol=1e-12)


def test_signatures_include_group_totals_zero_cells_and_absolute_counts(monkeypatch):
    # Kp-identical columns with different KG remain distinct. So do 1x/2x multiplicities,
    # even though a group's normalized cell proportions could be equal.
    model = SimpleNamespace(n=4, Kp=sparse.csr_matrix([[1, 1, 2, 1], [0, 0, 0, 1]]),
                            KG=sparse.csr_matrix([[1, 2, 2, 2]]))
    monkeypatch.setattr(sparse.csc_matrix, 'toarray', lambda *a, **k: pytest.fail('must remain sparse'))
    signatures = shares._column_signatures(model)
    assert len(set(signatures)) == 4
    bad = SimpleNamespace(n=1, Kp=sparse.csr_matrix([[1.5]]), KG=sparse.csr_matrix([[1.5]]))
    with pytest.raises(ValueError, match='finite integers'):
        shares._column_signatures(bad)


def test_unobserved_but_modelled_zero_cell_prevents_merging():
    K, obs, _ = _mixed(100, 0)
    extra = ('J', 'R1', frozenset(('e', 'f')))
    K[1] = collections.Counter(K[0])
    K[1][extra] = 1
    M = shares._Model(K, obs)
    assert 0 in M.cnt
    assert shares._column_signatures(M)[0] != shares._column_signatures(M)[1]


def test_reduced_objective_matches_original_joint_kl_and_gradient():
    K, obs, keys = _mixed(80, 20, copies=3)
    M = shares._Model(K, obs)
    reduced, members, mass, _, _ = shares._class_model(M, keys)
    X = np.array([.21, .34, .45])
    x, prior = np.zeros(M.n), np.zeros(M.n)
    for j, rows in enumerate(members):
        x[rows], prior[rows] = X[j] / len(rows), mass[j] / len(rows)
    value, gradient = shares._objective(M, prior)(x)
    reduced_value, reduced_gradient = shares._objective(reduced, mass)(X)
    assert value == pytest.approx(reduced_value, abs=1e-10)
    assert [float(gradient[rows].mean()) for rows in members] == pytest.approx(reduced_gradient, abs=1e-10)
    # Independent finite differences check the KL term and likelihood together.
    for i in range(M.n):
        step = np.zeros(M.n); step[i] = 1e-6
        numeric = (shares._objective(M, prior)(x + step)[0] - shares._objective(M, prior)(x - step)[0]) / 2e-6
        assert gradient[i] == pytest.approx(numeric, abs=1e-6)


def test_unique_structural_keys_preserve_legacy_solver_numerically():
    K, obs, _ = _mixed(80, 20)
    before = shares.solve(K, obs)
    after = shares.solve(K, obs, structural_keys=['A', 'B', 'C'])
    assert after['reference'] == before['reference']
    assert after['fit'] == before['fit']
    assert after['reference_prior_mode'] == 'legacy_uniform_circuits'


def test_input_row_order_does_not_change_new_class_solution():
    K, obs, keys = _mixed(80, 20, copies=3)
    before = shares.solve(K, obs, structural_keys=keys)
    permutation = [4, 2, 0, 3, 1]
    after = shares.solve([K[i] for i in permutation], obs, structural_keys=[keys[i] for i in permutation])
    assert after['reference'] == pytest.approx([before['reference'][i] for i in permutation], abs=1e-12)
    assert after['reference_prior'] == [before['reference_prior'][i] for i in permutation]
    assert after['reference_class'] == [before['reference_class'][i] for i in permutation]


def test_partial_structural_metadata_cannot_silently_revert_to_legacy_prior(monkeypatch):
    cat = SimpleNamespace(member_of={}, zl={}, forks={})
    monkeypatch.setattr(shares, 'groups', lambda *a: ({}, set()))
    monkeypatch.setattr(shares, '_passages', lambda *a: collections.Counter())
    with pytest.raises(ValueError, match='partially missing'):
        shares.run(cat, [dict(nodes=[], structural_key='A'), dict(nodes=[])], {}, set())
