#!/usr/bin/env python3
"""
Pytest verification suite (with adversarial negative controls) for:
"Complete Resolution of the Nathanson and Ruskai Axis-State Conjecture
for Pauli Diagonal Channels Constant on Axes"
Author: Lluis Eriksson
"""

from fractions import Fraction
import pathlib
import sys
import tempfile

import mpmath as mp
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "verify"))

import verify_zero_float as vzf  # noqa: E402
import hp_check  # noqa: E402


def test_ast_zero_float_strict():
    target = REPO_ROOT / "verify" / "verify_zero_float.py"
    assert vzf.audit_zero_float_ast(target) == (0, 0, 0)


def test_ast_negative_control_catches_floats():
    with tempfile.TemporaryDirectory() as td:
        bad_file = pathlib.Path(td) / "bad.py"
        bad_file.write_text("import math\nx = 1.5\ny = float(2)\n", encoding="utf-8")
        assert vzf.audit_zero_float_ast(bad_file) == (1, 1, 1)


def test_all_zero_float_certificates():
    t1 = vzf.certify_theorem_1()
    assert len(t1["rat_family"]) == 11
    assert len(t1["boundary_family"]) == 6

    t2 = vzf.certify_theorem_2()
    assert t2["exact_matrix_checks"] == 20

    t3 = vzf.certify_theorem_3()
    assert len(t3) == 16

    t4a = vzf.certify_theorem_4a_d3()
    assert t4a["S_gap_15d"].startswith("0.0003053881355")

    t4b = vzf.certify_theorem_4b_composite()
    assert len(t4b["pairs"]) == 9


def test_high_precision_mpmath_agreement():
    vzf.main()
    hp_check.main()


def test_negative_control_d2_qubit_optimality():
    """Theorem 1(a): For d = 2, axis states majorize every output state."""
    mp.mp.dps = 40
    # Test various valid CPTP qubit channels (b, a, a)
    for a, b in [(Fraction(-1, 3), Fraction(1, 3)), (Fraction(1, 4), Fraction(-1, 4)), (Fraction(-1, 2), Fraction(0, 1))]:
        vzf.verify_cptp_one_axis(2, a, b)
        lam_max = max(abs(a), abs(b))
        ax_top = (1 + mp.mpf(lam_max.numerator) / mp.mpf(lam_max.denominator)) / 2
        for k in range(1, 10):
            c = mp.mpf(k) / 10
            s = mp.sqrt(1 - c * c)
            v = mp.matrix([[c], [s]])
            M = hp_check.apply_one_axis_mp(2, a, b, v * v.H)
            eigs, _ = mp.eigh(M)
            top = max(mp.re(e) for e in eigs)
            assert top <= ax_top + mp.mpf("1e-35")


def test_negative_control_p2_optimality_all_counterexamples():
    """Theorem 1(b): For p = 2, axis states achieve nu_2 on EVERY Theorem 1 and Theorem 3 channel."""
    for d in (3, 4, 5, 7):
        denom = d * d - d - 1
        a_d = Fraction(-1, denom)
        b_d = Fraction(1, (d - 1) * denom)
        lam_max = max(abs(a_d), abs(b_d))
        ax_p2 = (Fraction(1, 1) + (d - 1) * lam_max * lam_max) / Fraction(d, 1)
        m00, m11, lp = vzf.verify_w_eigendecomposition_exact(d, a_d, b_d)
        w_p2 = m00 * m00 + m11 * m11 + (d - 2) * lp * lp
        assert w_p2 <= ax_p2

    for d, _, _, a, b in vzf.THEOREM3_WITNESSES:
        lam_max = max(abs(a), abs(b))
        ax_p2 = (Fraction(1, 1) + (d - 1) * lam_max * lam_max) / Fraction(d, 1)
        m00, m11, lp = vzf.verify_w_eigendecomposition_exact(d, a, b)
        w_p2 = m00 * m00 + m11 * m11 + (d - 2) * lp * lp
        assert w_p2 <= ax_p2


def test_negative_control_p_infty_positive_dominant():
    """Theorem 1(c): Positive-dominant channels obey operator-norm axis optimality."""
    mp.mp.dps = 40
    for d in (3, 4, 5):
        # Positive-dominant: b = 1/3, a = -1/(2*d) -> max = 1/3 >= 1/(2*d) = -min, CPTP valid
        a, b = Fraction(-1, 2 * d), Fraction(1, 3)
        vzf.verify_cptp_one_axis(d, a, b)
        ax_top = (Fraction(1, 1) + (d - 1) * b) / Fraction(d, 1)
        m00, m11, lp = vzf.verify_w_eigendecomposition_exact(d, a, b)
        assert max(m00, m11, lp) <= ax_top


def test_negative_control_ky_fan_majorization_nonnegative_one_axis():
    """Theorem 4(c): For 0 <= a <= b <= 1, Phi_{a,b}(rho) is majorized by axis-1 output."""
    mp.mp.dps = 40
    for d in (3, 4, 5):
        a, b = Fraction(1, 5), Fraction(3, 5)
        vzf.verify_cptp_one_axis(d, a, b)
        ax_eigs = sorted(
            [(Fraction(1, 1) + (d - 1) * b) / Fraction(d, 1)]
            + [(Fraction(1, 1) - b) / Fraction(d, 1)] * (d - 1),
            reverse=True,
        )
        m00, m11, lp = vzf.verify_w_eigendecomposition_exact(d, a, b)
        w_eigs = sorted([m00, m11] + [lp] * (d - 2), reverse=True)
        # Check all Ky Fan k-sums
        for k in range(1, d + 1):
            assert sum(w_eigs[:k]) <= sum(ax_eigs[:k])


def test_negative_control_corrupted_witnesses_rejected():
    """Adversarial mutations must be rejected by the exact verifier."""
    # Violating CPTP lower bound
    with pytest.raises(AssertionError):
        vzf.verify_cptp_one_axis(3, Fraction(-1, 2), Fraction(0, 1))

    # Violating EB condition sum |lam| < 1
    with pytest.raises(AssertionError):
        vzf.eval_one_axis_witness(3, Fraction(1, 3), Fraction(1, 3), None)

    # Flipping sign of (a, b) on a Theorem 3 entropy witness reverses the cubic gap and must fail
    with pytest.raises(AssertionError):
        vzf.eval_one_axis_witness(3, Fraction(-1, 20), Fraction(3, 61), None)


def test_negative_dominant_can_still_attain_axis_optimality():
    """Confirm that positive-dominance is sufficient, NOT necessary, for p=infty axis optimality."""
    # d = 3, a = 0, b = -1/4: negative-dominant (max=0 < 1/4=-min), yet Phi(rho) = (5/12)I - (1/4)diag(rho)
    # has operator norm <= 5/12 = axis-1 operator norm.
    vzf.verify_cptp_one_axis(3, Fraction(0, 1), Fraction(-1, 4))
    ax1_top = (Fraction(1, 1) - Fraction(-1, 4)) / Fraction(3, 1)
    assert ax1_top == Fraction(5, 12)
    m00, m11, lp = vzf.verify_w_eigendecomposition_exact(3, Fraction(0, 1), Fraction(-1, 4))
    assert max(m00, m11, lp) == Fraction(5, 12)


def test_positive_negative_tie_boundary_only_positive_axis_optimal():
    """At d=3 with (1/10, -1/10, -1/10, -1/10), positive axis gives 2/5 while negative axes give 11/30."""
    vzf.verify_cptp_one_axis(3, Fraction(-1, 10), Fraction(1, 10))
    pos_ax = (Fraction(1, 1) + 2 * Fraction(1, 10)) / Fraction(3, 1)
    neg_ax = (Fraction(1, 1) - Fraction(-1, 10)) / Fraction(3, 1)
    assert pos_ax == Fraction(2, 5)
    assert neg_ax == Fraction(11, 30)
    assert pos_ax > neg_ax

