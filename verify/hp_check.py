#!/usr/bin/env python3
"""
Independent 60-digit high-precision verification using mpmath for:
"Complete Resolution of the Nathanson and Ruskai Axis-State Conjecture
for Pauli Diagonal Channels Constant on Axes"
Author: Lluis Eriksson

Independently constructs full d x d channel output matrices, computes eigenvalues
via mpmath.eigh, checks finite-difference Hessians against the Master Hessian Formula,
verifies every theorem and threshold p_*, and cross-checks certificates_summary.json.
"""

from fractions import Fraction
import json
import pathlib
import mpmath as mp

mp.mp.dps = 60


def apply_one_axis_mp(d, a, b, rho):
    a_m = mp.mpf(a.numerator) / mp.mpf(a.denominator)
    b_m = mp.mpf(b.numerator) / mp.mpf(b.denominator)
    c_id = (1 - b_m) / d
    c_diag = b_m - a_m
    M = mp.matrix(d, d)
    for i in range(d):
        for j in range(d):
            val = a_m * rho[i, j]
            if i == j:
                val += c_id + c_diag * rho[i, i]
            M[i, j] = val
    return M


def entropy_mp(eigs):
    s = mp.mpf(0)
    for x in eigs:
        x_r = mp.re(x)
        if x_r > mp.mpf("1e-50"):
            s -= x_r * mp.log(x_r)
    return s


def schatten_p_sum_mp(eigs, p):
    p_m = mp.mpf(p.numerator) / mp.mpf(p.denominator)
    s = mp.mpf(0)
    for x in eigs:
        x_r = mp.re(x)
        if x_r > mp.mpf("1e-50"):
            s += mp.power(x_r, p_m)
    return s


def dft_matrix_mp(d):
    F = mp.matrix(d, d)
    inv_sq = 1 / mp.sqrt(d)
    for j in range(d):
        for k in range(d):
            F[j, k] = inv_sq * mp.exp(2j * mp.pi * j * k / d)
    return F


def check_theorem_1(summary):
    for row in summary["theorem_1"]["rat_family"]:
        d = row["d"]
        a_d = Fraction(row["a_d"])
        b_d = Fraction(row["b_d"])
        ax = mp.mpf(d - 1) / mp.mpf(d * d - d - 1)
        lp = mp.mpf(d * (d * d - 3 * d + 3)) / mp.mpf((d - 1) ** 2 * (d * d - d - 1))
        assert lp - ax > 0
        if d in (3, 4, 5, 7):
            rho = mp.matrix(d, d)
            for i in range(1, d):
                for j in range(1, d):
                    rho[i, j] = mp.mpf(1) / (d - 1)
            M = apply_one_axis_mp(d, a_d, b_d, rho)
            eigs, _ = mp.eigh(M)
            top = max(mp.re(e) for e in eigs)
            assert abs(top - lp) < mp.mpf("1e-50")

    # Boundary family Phi_{d-1}: full d x d matrix check with explicit |psi> perp {|f_0>, |e_0>}
    for d in (3, 4, 5, 7):
        F = dft_matrix_mp(d)
        # Explicit unit vector |psi> = (0, 1, -1, 0, ..., 0) / sqrt(2) orthogonal to |f_0> and |e_0>
        psi = mp.matrix(d, 1)
        psi[1, 0] = 1 / mp.sqrt(2)
        psi[2, 0] = -1 / mp.sqrt(2)
        rho = psi * psi.H
        # Phi_{d-1}(rho) = ((1 - c)/d) I + (lam_neg - c) Psi_1(rho) + (lam_neg - c) Psi_2(rho) + c rho
        # Wait: sum_{J=1}^{d+1} Psi_J(rho) = rho + I  (complete MUB resolution of identity!).
        # Since (d-1) axes have c = 1/(d-1)^2 and axes 1,2 have -1/(d-1):
        # Phi_{d-1}(rho) = (1/(d-1)^2) * rho + ((1 - c*(d-1) - 2*lam_neg)/d? Let's use exact formula:)
        # Phi(rho) = (1 - sum_J lam_J)/d * I + sum_J lam_J Psi_J(rho)
        #          = (1 - (2*lam_neg + (d-1)*c))/d * I + c*(rho + I) + (lam_neg - c)*(Psi_1(rho) + Psi_2(rho))
        # Note 1 - sum_J lam_J = 1 + 1/(d-1) = d/(d-1), divided by d gives 1/(d-1)? Wait:
        # Recall Nathanson-Ruskai eq (2.5): Phi(rho) = I/d + sum_J lam_J (Psi_J(rho) - I/d)
        #   = (1 - sum_J lam_J)/d * I + sum_J lam_J Psi_J(rho)
        # Using sum_{J=1}^{d+1} (Psi_J(rho) - I/d) = rho - I/d:
        #   Phi_{d-1}(rho) = I/d + c*(rho - I/d) + (lam_neg - c)*(Psi_1(rho) - I/d + Psi_2(rho) - I/d)
        c = mp.mpf(1) / ((d - 1) ** 2)
        lam_neg = -mp.mpf(1) / (d - 1)
        I_d = mp.eye(d)
        psi1 = mp.matrix(d, d)
        for i in range(d):
            psi1[i, i] = rho[i, i]
        rot = F * rho * F.H
        diag_rot = mp.matrix(d, d)
        for i in range(d):
            diag_rot[i, i] = rot[i, i]
        psi2 = F.H * diag_rot * F
        out = I_d / d + c * (rho - I_d / d) + (lam_neg - c) * (psi1 + psi2 - 2 * I_d / d)
        eigs, _ = mp.eigh(out)
        top = max(mp.re(e) for e in eigs)
        ax = mp.mpf(1) / (d - 1)
        lb = ax + mp.mpf(1) / ((d - 1) ** 2 * (mp.sqrt(d) + 1))
        assert top >= lb - mp.mpf("1e-50"), f"d={d}: top={top} < lb={lb}"
        assert top > ax + mp.mpf("1e-6")


def check_theorem_2():
    """Verify Master Hessian Formula against 60-digit central finite differences of full d x d eigh."""
    h_step = mp.mpf("1e-12")
    for d in (3, 4, 5, 7):
        a = mp.mpf(-1) / 20
        b = mp.mpf(3) / 61
        th0 = mp.acos(1 / mp.sqrt(d))

        def eval_f_trace(theta, func_type):
            c = mp.cos(theta)
            s = mp.sin(theta)
            v = mp.matrix(d, 1)
            v[0, 0] = c
            for i in range(1, d):
                v[i, 0] = s / mp.sqrt(d - 1)
            rho = v * v.H
            c_id = (1 - b) / d
            c_diag = b - a
            M = mp.matrix(d, d)
            for i in range(d):
                for j in range(d):
                    val = a * rho[i, j]
                    if i == j:
                        val += c_id + c_diag * rho[i, i]
                    M[i, j] = val
            eigs, _ = mp.eigh(M)
            if func_type == "xlogx":
                return sum(mp.re(x) * mp.log(mp.re(x)) for x in eigs)
            p = mp.mpf(func_type)
            return sum(mp.power(mp.re(x), p) for x in eigs)

        alpha0 = (1 + (d - 1) * a) / d
        beta0 = (1 - a) / d
        for func_type in ("xlogx", "1.5", "3", "4"):
            f0 = eval_f_trace(th0, func_type)
            fp = eval_f_trace(th0 + h_step, func_type)
            fm = eval_f_trace(th0 - h_step, func_type)
            d1_num = (fp - fm) / (2 * h_step)
            d2_num = (fp - 2 * f0 + fm) / (h_step ** 2)
            assert abs(d1_num) < mp.mpf("1e-20"), f"Nonzero first derivative: {d1_num}"
            if func_type == "xlogx":
                f1 = ((mp.log(alpha0) + 1) - (mp.log(beta0) + 1)) / (alpha0 - beta0)
                f2 = 1 / beta0
            else:
                p = mp.mpf(func_type)
                f1 = (p * mp.power(alpha0, p - 1) - p * mp.power(beta0, p - 1)) / (alpha0 - beta0)
                f2 = p * (p - 1) * mp.power(beta0, p - 2)
            d2_exact = (4 * (b * b - a * a) / d) * f1 + (4 * (d - 2) * ((b - a) ** 2) / (d * d)) * (f2 - f1)
            assert abs(d2_num - d2_exact) < mp.mpf("1e-18"), f"Hessian mismatch: {d2_num} vs {d2_exact}"


def check_theorem_3(summary):
    for row in summary["theorem_3"]:
        d = row["d"]
        a = Fraction(row["a"])
        b = Fraction(row["b"])
        func = row["func"]
        rho = mp.matrix(d, d)
        for i in range(1, d):
            for j in range(1, d):
                rho[i, j] = mp.mpf(1) / (d - 1)
        M = apply_one_axis_mp(d, a, b, rho)
        eigs_w, _ = mp.eigh(M)

        a_m = mp.mpf(a.numerator) / mp.mpf(a.denominator)
        b_m = mp.mpf(b.numerator) / mp.mpf(b.denominator)
        eigs_ax1 = [(1 + (d - 1) * b_m) / d] + [(1 - b_m) / d] * (d - 1)
        eigs_ax2 = [(1 + (d - 1) * a_m) / d] + [(1 - a_m) / d] * (d - 1)

        if func == "S":
            v_w = entropy_mp(eigs_w)
            v_ax1 = entropy_mp(eigs_ax1)
            v_ax2 = entropy_mp(eigs_ax2)
            gap = min(v_ax1, v_ax2) - v_w
            assert gap > 0
        else:
            p = Fraction(func)
            v_w = schatten_p_sum_mp(eigs_w, p)
            v_ax1 = schatten_p_sum_mp(eigs_ax1, p)
            v_ax2 = schatten_p_sum_mp(eigs_ax2, p)
            gap = v_w - max(v_ax1, v_ax2)
            assert gap > 0

        # Cross-check all 15 decimal digits against verify_zero_float.py output
        assert mp.nstr(v_w, 20)[:17] == row["val_w_15d"] or abs(v_w - mp.mpf(row["val_w_15d"])) < mp.mpf("1e-15")
        assert abs(v_ax1 - mp.mpf(row["val_ax1_15d"])) < mp.mpf("1e-15")
        assert abs(v_ax2 - mp.mpf(row["val_ax2_15d"])) < mp.mpf("1e-15")
        assert abs(gap - mp.mpf(row["gap_15d"])) < mp.mpf("1e-15")


def check_theorem_4(summary):
    # Theorem 4(a): full 3 x 3 complex DFT matrix MUB check
    F3 = dft_matrix_mp(3)
    e0 = mp.matrix([[1 / mp.sqrt(3)], [1 / mp.sqrt(3)], [1 / mp.sqrt(3)]])
    f0 = mp.matrix([[1], [0], [0]])
    psi_p = (e0 + f0) / mp.sqrt(2 * (1 + 1 / mp.sqrt(3)))
    rho = psi_p * psi_p.H
    psi1 = mp.matrix(3, 3)
    for i in range(3):
        psi1[i, i] = rho[i, i]
    rot = F3 * rho * F3.H
    drot = mp.matrix(3, 3)
    for i in range(3):
        drot[i, i] = rot[i, i]
    psi2 = F3.H * drot * F3
    out = (psi1 + psi2) / 2
    eigs, _ = mp.eigh(out)
    eigs_sorted = sorted([mp.re(x) for x in eigs], reverse=True)
    expected = [mp.mpf("0.5") + 1 / (4 * mp.sqrt(3)), mp.mpf("0.25"), mp.mpf("0.25") - 1 / (4 * mp.sqrt(3))]
    for x, y in zip(eigs_sorted, expected):
        assert abs(x - y) < mp.mpf("1e-55")

    s_psi = entropy_mp(eigs_sorted)
    s_ax = entropy_mp([mp.mpf(2) / 3, mp.mpf(1) / 6, mp.mpf(1) / 6])
    s_gap = s_ax - s_psi
    assert s_gap > 0
    assert abs(s_ax - mp.mpf(summary["theorem_4a_d3"]["S_axis_15d"])) < mp.mpf("1e-15")
    assert abs(s_psi - mp.mpf(summary["theorem_4a_d3"]["S_psi_plus_15d"])) < mp.mpf("1e-15")
    assert abs(s_gap - mp.mpf(summary["theorem_4a_d3"]["S_gap_15d"])) < mp.mpf("1e-15")

    # Compute threshold p_*(3) where Tr(out^p) = Tr(ax^p)
    def diff_p3(p):
        return sum(mp.power(x, p) for x in eigs_sorted) - (mp.power(mp.mpf(2) / 3, p) + 2 * mp.power(mp.mpf(1) / 6, p))
    p_star_3 = mp.findroot(diff_p3, mp.mpf("1.015"))
    assert abs(diff_p3(p_star_3)) < mp.mpf("1e-50")

    # Theorem 4(b): composite d = a*b pairs + p_*(2, 2)
    for row in summary["theorem_4b_composite"]["pairs"]:
        a, b, d = row["a"], row["b"], row["d"]
        e_ax = [mp.mpf(d + 1) / (2 * d)] + [mp.mpf(1) / (2 * d)] * (d - 1)
        e_pr = [mp.mpf(a + b) / (2 * d)] + [mp.mpf(1) / (2 * b)] * (b - 1) + [mp.mpf(1) / (2 * a)] * (a - 1)
        s_ax = entropy_mp(e_ax)
        s_pr = entropy_mp(e_pr)
        assert abs(s_ax - mp.mpf(row["S_ax_15d"])) < mp.mpf("1e-15")
        assert abs(s_pr - mp.mpf(row["S_pr_15d"])) < mp.mpf("1e-15")
        assert abs((s_ax - s_pr) - mp.mpf(row["S_gap_15d"])) < mp.mpf("1e-15")

    def diff_p4(p):
        return (mp.power(mp.mpf(1) / 2, p) + 2 * mp.power(mp.mpf(1) / 4, p)) - (
            mp.power(mp.mpf(5) / 8, p) + 3 * mp.power(mp.mpf(1) / 8, p)
        )
    p_star_22 = mp.findroot(diff_p4, mp.mpf("1.14"))
    assert abs(diff_p4(p_star_22)) < mp.mpf("1e-50")

    return {
        "p_star_3_15d": mp.nstr(p_star_3, 16),
        "p_star_22_15d": mp.nstr(p_star_22, 16),
    }


def main():
    summary_path = pathlib.Path(__file__).resolve().parent / "certificates_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    check_theorem_1(summary)
    check_theorem_2()
    check_theorem_3(summary)
    thresholds = check_theorem_4(summary)
    print(f"THRESHOLDS: p_*(3)={thresholds['p_star_3_15d']}, p_*(2,2)={thresholds['p_star_22_15d']}")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
