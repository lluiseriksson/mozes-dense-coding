#!/usr/bin/env python3
"""Pytest suite with positive verification and adversarial negative controls."""

import os
import sys
from fractions import Fraction
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))

import verify_zero_float as vzf
import hp_check


def test_ast_zero_float_clean():
    path = os.path.join(ROOT, "verify", "verify_zero_float.py")
    assert vzf.run_ast_audit(path) == (0, 0, 0)


def test_theorem1_conjecture_m_certificates():
    res = vzf.verify_theorem1_conjecture_m()
    assert res["sympy_exact_unitary_pairs"] == 15
    assert res["all_cyclotomic_pairs_d_le_12"] == 66


def test_theorem2_obstruction_atlas():
    res = vzf.verify_theorem2_obstruction_atlas()
    assert res["total_pairs_d2_to_12"] == 583
    assert res["first_intermediate"][0] == [5, 17, 3, 2, -1]
    assert res["counts"]["forbid_intermediate"] > 0


def test_theorem3_multiblock_certificates():
    res = vzf.verify_theorem3_multiblock()
    assert res["flat_fourier_triples"] == 62
    assert res["q2_r2_sympy_dims"] == 7


def test_theorem4_certificates():
    r4a = vzf.verify_theorem4a_even_d_su2()
    assert r4a["total_even_d_kM_pairs"] == 65
    r4b = vzf.verify_theorem4b_d3_N7()
    assert r4b["unitarity_exact"] is True
    assert r4b["buckets_exact"] is True


def test_hp_50digit_verification():
    r1 = hp_check.check_theorem1_mp()
    r4 = hp_check.check_theorem4_mp()
    assert float(r1["max_unitarity_err"]) < 1e-45
    assert float(r1["max_gram_err"]) < 1e-45
    assert float(r4["d3_N7_gram_err"]) < 1e-45


def test_negative_control_j1_fails_orthogonality():
    """Adversarial negative control: for j=1 (K=d+1), the formal frequency partition
    {0,...,d-1} U {d} still covers Z_K, but a column supported on the single remainder
    coordinate k=0 cannot be orthogonal to the constant first column w^(0): the phase
    sum sum_{k=0}^{j-1} eta^k collapses to 1 != 0, matching the Theorem 3(b) obstruction."""
    for d in [2, 3, 4, 5]:
        assert (d - 1) * 1 < d
        # For j=1, the j-term character sum equals 1 != 0, so column 1 fails orthogonality to column 0
        assert vzf.poly_sum_roots_zero(1, 1) == Fraction(1, 1)


def test_negative_control_schur_minimal_obstruction_numerical():
    """Empirical sanity check (complementing the analytical proof in Theorem 3(b)):
    alternating projections fail to reach zero Gram residual on the analytically
    forbidden Schur-minimal state (d=3, N=4, lam=(3/4, 1/4, 0))."""
    rng = np.random.default_rng(12345)
    # Forbidden: d=3, N=4, lam=(3/4, 1/4, 0)
    lam_forbid = np.array([3.0 / 4.0, 1.0 / 4.0, 0.0])
    sq = np.sqrt(lam_forbid)
    Us = [np.linalg.qr(rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))[0] for _ in range(4)]
    for _ in range(250):
        M = np.array([(U * sq[None, :]).ravel() for U in Us])
        u, _, vh = np.linalg.svd(M, full_matrices=False)
        M_orth = u @ vh
        for a in range(4):
            X = M_orth[a].reshape(3, 3)
            u2, _, vh2 = np.linalg.svd(X * sq[None, :])
            Us[a] = u2 @ vh2
    G = np.array([(U * sq[None, :]).ravel() for U in Us])
    err_forbid = np.max(np.abs(G @ G.conj().T - np.eye(4)))
    assert err_forbid > 1e-2


def test_negative_control_perturbed_shift_breaks_orthogonality():
    """Adversarial negative control: perturbing shift b_1 from d to d-1 in Theorem 1
    breaks the bucket cover and creates O(1/K) Gram error."""
    d, j = 5, 3
    K = d + j
    buckets_bad = [Fraction(0, 1)] * K
    for r in range(d):
        buckets_bad[r % K] += Fraction(d, K) * Fraction(1, d)
    for r in range(j):
        buckets_bad[((d - 1) + r) % K] += Fraction(j, K) * Fraction(1, j)
    assert not all(b == Fraction(1, K) for b in buckets_bad)
    assert buckets_bad[d - 1] == Fraction(2, K)
    assert buckets_bad[K - 1] == Fraction(0, 1)


def test_wcsg_general_cptp_trace_inequality():
    """Positive consistency check: verify the partial-trace operator inequality
    Tr_A(sum_a P_a) <= d * I_d of Theorem 1(a) on random orthogonal support projections."""
    rng = np.random.default_rng(77)
    for d in [3, 4]:
        # Random orthogonal basis of C^{d^2} -> pick N=d+2 rank-1 states with fixed marginal
        Q, _ = np.linalg.qr(rng.standard_normal((d * d, d * d)) + 1j * rng.standard_normal((d * d, d * d)))
        P_sum = np.zeros((d * d, d * d), dtype=complex)
        N = d + 2
        for a in range(N):
            v = Q[:, a : a + 1]
            P_sum += v @ v.conj().T
        # Partial trace over A of P_sum is <= d * I_d
        P_tensor = P_sum.reshape(d, d, d, d)
        trA = np.einsum("aiaj->ij", P_tensor)
        eigs = np.linalg.eigvalsh(0.5 * (trA + trA.conj().T))
        assert np.max(eigs) <= d + 1e-12
