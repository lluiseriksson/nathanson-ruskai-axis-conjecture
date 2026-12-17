#!/usr/bin/env python3
"""
Exact rational and rigorous rational-interval verifier for:
"Complete Resolution of the Nathanson and Ruskai Axis-State Conjecture
for Pauli Diagonal Channels Constant on Axes"
Author: Lluis Eriksson

Strictly zero-float: uses ONLY Python standard library (`ast`, `fractions`, `json`, `pathlib`, `sys`).
Every transcendental evaluation (ln, exp, rational power, sqrt) uses certified rational intervals
with explicit convergence assertions (`assert abs(y) < 1`) and rigorous geometric tail bounds.
"""

import ast
from fractions import Fraction
import json
import pathlib


# ---------------------------------------------------------------------------
# 1. Zero-Float AST Self-Audit
# ---------------------------------------------------------------------------

FORBIDDEN_IMPORTS = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy"}


def audit_zero_float_ast(filepath):
    """Return (float_literals, float_calls, forbidden_imports); must be (0, 0, 0)."""
    source = pathlib.Path(filepath).read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(filepath))
    float_literals = 0
    float_calls = 0
    forbidden_imports = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            func = node.func
            if isinstance(func, ast.Name) and func.id == "float":
                float_calls += 1
            elif isinstance(func, ast.Attribute) and func.attr == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    forbidden_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    forbidden_imports += 1
    return (float_literals, float_calls, forbidden_imports)


# ---------------------------------------------------------------------------
# 2. Pure-Integer Square Root & Certified Rational Interval Arithmetic over Q
# ---------------------------------------------------------------------------

def int_isqrt(n):
    """Exact floor(sqrt(n)) for non-negative integer n using pure integer Newton iteration."""
    assert isinstance(n, int) and n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            return x
        x = y


class Interval:
    """Closed interval [lo, hi] with exact Fraction endpoints."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo_f = Fraction(lo)
        hi_f = Fraction(hi)
        if lo_f > hi_f:
            raise ValueError(f"Invalid interval: {lo_f} > {hi_f}")
        self.lo = lo_f
        self.hi = hi_f

    def __add__(self, other):
        o = other if isinstance(other, Interval) else Interval(other)
        return Interval(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        o = other if isinstance(other, Interval) else Interval(other)
        return Interval(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, other):
        o = other if isinstance(other, Interval) else Interval(other)
        return Interval(o.lo - self.hi, o.hi - self.lo)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __mul__(self, other):
        o = other if isinstance(other, Interval) else Interval(other)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Interval(min(prods), max(prods))

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        o = other if isinstance(other, Interval) else Interval(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Division by interval containing zero")
        inv = Interval(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)
        return self * inv

    def pow_int(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return Interval(1, 1)
        if n == 1:
            return self
        res = Interval(1, 1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k > 0:
                base = base * base
        return res

    def mid_decimal(self, digits=15):
        """Decimal rounding of the midpoint; asserts interval width < 10^(-digits-2)."""
        scale = 10 ** digits
        assert (self.hi - self.lo) * (10 ** (digits + 2)) < 1, "Interval too wide for requested digits"
        mid = (self.lo + self.hi) / Fraction(2, 1)
        neg = mid < 0
        if neg:
            mid = -mid
        scaled = (mid * scale * 2 + 1) // 2
        int_part, frac_part = divmod(int(scaled), scale)
        sign = "-" if neg else ""
        return f"{sign}{int_part}.{frac_part:0{digits}d}"

    def round_out(self, bits=160):
        """Exact outward dyadic rounding: returns [lo_r, hi_r] containing [lo, hi] with 2^bits denominator."""
        # floor(a/b * 2^bits) = (a << bits) // b  (Python // is exact floor even for negative a!)
        # ceil(a/b * 2^bits)  = -((-a << bits) // b)
        lo_num = (self.lo.numerator << bits) // self.lo.denominator
        hi_num = -(((-self.hi.numerator) << bits) // self.hi.denominator)
        shift = 1 << bits
        lo_r = Fraction(lo_num, shift)
        hi_r = Fraction(hi_num, shift)
        assert lo_r <= self.lo and self.hi <= hi_r
        return Interval(lo_r, hi_r)


def sqrt_fraction_interval(x, prec_bits=120):
    """Certified [lo, hi] enclosing sqrt(x) for exact Fraction x >= 0."""
    x = Fraction(x)
    assert x >= 0
    if x == 0:
        return Interval(0, 0)
    shift = 1 << prec_bits
    scaled_num = (x.numerator * (shift * shift)) // x.denominator
    k = int_isqrt(scaled_num)
    lo = Fraction(k, shift)
    hi = Fraction(k + 1, shift)
    assert lo * lo <= x <= hi * hi
    return Interval(lo, hi)


def sqrt_interval(iv, prec_bits=120):
    """Certified [lo, hi] enclosing sqrt(iv) for Interval iv >= 0."""
    assert iv.lo >= 0
    lo_iv = sqrt_fraction_interval(iv.lo, prec_bits=prec_bits)
    hi_iv = sqrt_fraction_interval(iv.hi, prec_bits=prec_bits)
    return Interval(lo_iv.lo, hi_iv.hi)


def _ln_unit_fraction(m, terms=28):
    """Certified interval for ln(m) where exact Fraction m satisfies 1 <= m <= 2."""
    m = Fraction(m)
    assert Fraction(1, 1) <= m <= Fraction(2, 1)
    if m == 1:
        return Interval(0, 0)
    y_exact = (m - 1) / (m + 1)
    assert abs(y_exact) < 1
    assert Fraction(0, 1) <= y_exact <= Fraction(1, 3)
    y_iv = Interval(y_exact).round_out(128)
    assert y_iv.lo >= 0 and y_iv.hi < 1
    y2_iv = (y_iv * y_iv).round_out(128)
    s_iv = Interval(0, 0)
    ypow_iv = y_iv
    for j in range(terms):
        s_iv = (s_iv + ypow_iv / Interval(2 * j + 1)).round_out(128)
        ypow_iv = (ypow_iv * y2_iv).round_out(128)
    tail_hi = (Interval(2) * ypow_iv / (Interval(2 * terms + 1) * (Interval(1) - y2_iv))).hi
    lo = (Interval(2) * s_iv).lo
    hi = (Interval(2) * s_iv).hi + tail_hi
    return Interval(lo, hi).round_out(120)


_LN2_CACHE = {}


def ln2_interval(terms=28):
    if terms not in _LN2_CACHE:
        _LN2_CACHE[terms] = _ln_unit_fraction(Fraction(2, 1), terms=terms)
    return _LN2_CACHE[terms]


def ln_fraction_interval(x, terms=28):
    """Certified interval for ln(x) for any positive exact Fraction x > 0."""
    x = Fraction(x)
    assert x > 0
    k = 0
    m = x
    while m >= 2:
        m = m / Fraction(2, 1)
        k += 1
    while m < 1:
        m = m * Fraction(2, 1)
        k -= 1
    assert Fraction(1, 1) <= m < Fraction(2, 1)
    return (_ln_unit_fraction(m, terms=terms) + Interval(k, k) * ln2_interval(terms=terms)).round_out(120)


def ln_interval(iv, terms=28):
    """Certified interval for ln(iv) using monotonicity of ln on (0, infty)."""
    assert iv.lo > 0
    lo_iv = ln_fraction_interval(iv.lo, terms=terms)
    hi_iv = ln_fraction_interval(iv.hi, terms=terms)
    return Interval(lo_iv.lo, hi_iv.hi).round_out(120)


def _exp_small_fraction(u, terms=26):
    """Certified interval for exp(u) where exact Fraction |u| <= 1/2."""
    u = Fraction(u)
    assert abs(u) < 1
    assert abs(u) <= Fraction(1, 2)
    u_iv = Interval(u).round_out(128)
    s_iv = Interval(0, 0)
    term_iv = Interval(1, 1)
    for k in range(terms):
        s_iv = (s_iv + term_iv).round_out(128)
        term_iv = (term_iv * u_iv / Interval(k + 1)).round_out(128)
    abs_next = max(abs(term_iv.lo), abs(term_iv.hi))
    abs_u = max(abs(u_iv.lo), abs(u_iv.hi))
    denom = Fraction(1, 1) - abs_u / Fraction(terms + 1, 1)
    assert denom > 0
    err = abs_next / denom
    return Interval(s_iv.lo - err, s_iv.hi + err).round_out(120)


def exp_fraction_interval(x, terms=26):
    """Certified interval for exp(x) for any exact Fraction x."""
    x = Fraction(x)
    k = 0
    u = x
    while abs(u) > Fraction(1, 2):
        u = u / Fraction(2, 1)
        k += 1
    res = _exp_small_fraction(u, terms=terms)
    for _ in range(k):
        res = (res * res).round_out(120)
    return res


def exp_interval(iv, terms=26):
    """Certified interval for exp(iv) using monotonicity of exp."""
    lo_iv = exp_fraction_interval(iv.lo, terms=terms)
    hi_iv = exp_fraction_interval(iv.hi, terms=terms)
    return Interval(lo_iv.lo, hi_iv.hi).round_out(120)


def neg_entropy_term_interval(iv, terms=28):
    """Certified interval for x * ln(x) for non-negative Interval iv (strictly positive or exact 0)."""
    if iv.lo == 0 and iv.hi == 0:
        return Interval(0, 0)
    assert iv.lo > 0
    return (iv * ln_interval(iv, terms=terms)).round_out(120)


def pow_interval(iv, p, terms=28):
    """Certified interval for iv^p where p is a positive Fraction."""
    p = Fraction(p)
    assert p > 0
    if iv.lo == 0 and iv.hi == 0:
        return Interval(0, 0)
    assert iv.lo > 0
    if p.denominator == 1:
        return iv.pow_int(p.numerator)
    if p == Fraction(3, 2):
        return (iv * sqrt_interval(iv, prec_bits=120)).round_out(120)
    return exp_interval((Interval(p, p) * ln_interval(iv, terms=terms)).round_out(120), terms=26)


def entropy_of_spectrum(spec_mults, terms=28):
    """Compute von Neumann entropy S = -sum m_i * x_i * ln(x_i) as a certified Interval."""
    total = Interval(0, 0)
    for x, mult in spec_mults:
        iv = x if isinstance(x, Interval) else Interval(x)
        if iv.lo == 0 and iv.hi == 0:
            continue
        total = total - Interval(mult, mult) * neg_entropy_term_interval(iv, terms=terms)
    return total


def schatten_p_sum(spec_mults, p, terms=28):
    """Compute sum m_i * x_i^p as a certified Interval."""
    total = Interval(0, 0)
    for x, mult in spec_mults:
        iv = x if isinstance(x, Interval) else Interval(x)
        total = total + Interval(mult, mult) * pow_interval(iv, p, terms=terms)
    return total


# ---------------------------------------------------------------------------
# 3. Exact Rational Matrix Operations for One-Symmetry-Axis Channels
# ---------------------------------------------------------------------------

def apply_one_axis_channel_exact(d, a, b, rho):
    """
    Exact rational matrix application of the one-symmetry-axis channel:
        Phi_{a,b}(rho) = ((1 - b)/d) I_d + (b - a) diag(rho) + a rho
    """
    a = Fraction(a)
    b = Fraction(b)
    c_id = (Fraction(1, 1) - b) / Fraction(d, 1)
    c_diag = b - a
    out = [[Fraction(0, 1) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            val = a * rho[i][j]
            if i == j:
                val += c_id + c_diag * rho[i][i]
            out[i][j] = val
    return out


def make_w_density_matrix_exact(d):
    """Exact rational density matrix |w><w| where |w> = (0, 1, ..., 1)^T / sqrt(d - 1)."""
    entry = Fraction(1, d - 1)
    rho = [[Fraction(0, 1) for _ in range(d)] for _ in range(d)]
    for i in range(1, d):
        for j in range(1, d):
            rho[i][j] = entry
    return rho


def mat_vec_exact(M, v):
    d = len(M)
    return [sum(M[i][j] * v[j] for j in range(d)) for i in range(d)]


def verify_w_eigendecomposition_exact(d, a, b):
    """
    Build the exact d x d rational matrix M = Phi_{a,b}(|w><w|) and verify
    M v = lam v for a complete orthogonal basis of Q^d:
      - v_0 = e_0 with eigenvalue m00 = (1 - b)/d
      - v_1 = (0, 1, ..., 1) with eigenvalue m11 = (1 - b)/d + (b - a)/(d - 1) + a
      - v_k = e_1 - e_k (k = 2, ..., d - 1) with eigenvalue lam_perp = (1 - b)/d + (b - a)/(d - 1)
    """
    a = Fraction(a)
    b = Fraction(b)
    rho = make_w_density_matrix_exact(d)
    M = apply_one_axis_channel_exact(d, a, b, rho)

    m00 = (Fraction(1, 1) - b) / Fraction(d, 1)
    lam_perp = (Fraction(1, 1) - b) / Fraction(d, 1) + (b - a) / Fraction(d - 1, 1)
    m11 = lam_perp + a

    v0 = [Fraction(1, 1)] + [Fraction(0, 1)] * (d - 1)
    assert mat_vec_exact(M, v0) == [m00 * x for x in v0]

    v1 = [Fraction(0, 1)] + [Fraction(1, 1)] * (d - 1)
    assert mat_vec_exact(M, v1) == [m11 * x for x in v1]

    for k in range(2, d):
        vk = [Fraction(0, 1)] * d
        vk[1] = Fraction(1, 1)
        vk[k] = Fraction(-1, 1)
        assert mat_vec_exact(M, vk) == [lam_perp * x for x in vk]
        assert sum(vk[i] * v0[i] for i in range(d)) == 0
        assert sum(vk[i] * v1[i] for i in range(d)) == 0

    tr = sum(M[i][i] for i in range(d))
    assert tr == Fraction(1, 1)
    assert m00 + m11 + (d - 2) * lam_perp == Fraction(1, 1)
    return (m00, m11, lam_perp)


def verify_cptp_one_axis(d, a, b):
    """Exact rational check of Nathanson-Ruskai eq. (lamineq) for (b, a, ..., a)."""
    a = Fraction(a)
    b = Fraction(b)
    s = b + d * a
    lam_min = min(a, b)
    lower = Fraction(-1, d - 1)
    upper = Fraction(1, 1) + d * lam_min
    assert lower <= s <= upper, f"CPTP failed for d={d}, a={a}, b={b}: sum={s}, range=[{lower}, {upper}]"
    return (s, lower, upper)


# ---------------------------------------------------------------------------
# 4. Theorem 1(c): Refutation of Theorem 27 (p = infty) for all d >= 3
# ---------------------------------------------------------------------------

def certify_theorem_1():
    results = {"rat_family": [], "boundary_family": []}
    dims_rat = [3, 4, 5, 6, 7, 8, 9, 10, 16, 25, 100]
    for d in dims_rat:
        denom = d * d - d - 1
        a_d = Fraction(-1, denom)
        b_d = Fraction(1, (d - 1) * denom)
        s, lower, upper = verify_cptp_one_axis(d, a_d, b_d)
        assert s == lower

        ax1_top = (Fraction(1, 1) + (d - 1) * b_d) / Fraction(d, 1)
        ax1_bot = (Fraction(1, 1) - b_d) / Fraction(d, 1)
        ax2_top = (Fraction(1, 1) - a_d) / Fraction(d, 1)
        ax2_bot = (Fraction(1, 1) + (d - 1) * a_d) / Fraction(d, 1)
        expected_ax = Fraction(d - 1, denom)
        assert ax1_top == expected_ax
        assert ax2_top == expected_ax
        assert ax1_top >= ax1_bot >= 0
        assert ax2_top >= ax2_bot >= 0

        m00 = Fraction(d * (d - 2), (d - 1) * denom)
        lam_perp = Fraction(d * (d * d - 3 * d + 3), (d - 1) * (d - 1) * denom)
        m11 = Fraction(d * d * d - 4 * d * d + 5 * d - 1, (d - 1) * (d - 1) * denom)
        assert m00 > 0 and m11 > 0 and lam_perp > 0
        assert lam_perp > m00 and lam_perp > m11
        assert m00 + m11 + (d - 2) * lam_perp == 1
        gap = lam_perp - expected_ax
        assert gap == Fraction(1, (d - 1) * (d - 1) * denom)
        assert gap > 0

        if d in (3, 4, 5, 7):
            m00_m, m11_m, lp_m = verify_w_eigendecomposition_exact(d, a_d, b_d)
            assert (m00_m, m11_m, lp_m) == (m00, m11, lam_perp)

        results["rat_family"].append({
            "d": d,
            "a_d": str(a_d),
            "b_d": str(b_d),
            "axis_norm": str(expected_ax),
            "w_norm": str(lam_perp),
            "gap": str(gap),
        })

    for d in [3, 4, 5, 7, 9, 16]:
        lam_neg = Fraction(-1, d - 1)
        lam_pos = Fraction(1, (d - 1) * (d - 1))
        s = 2 * lam_neg + (d - 1) * lam_pos
        lower = Fraction(-1, d - 1)
        upper = Fraction(1, 1) + d * lam_neg
        assert s == lower and s == upper
        ax_neg_top = (Fraction(1, 1) - lam_neg) / Fraction(d, 1)
        ax_pos_top = (Fraction(1, 1) + (d - 1) * lam_pos) / Fraction(d, 1)
        assert ax_neg_top == Fraction(1, d - 1)
        assert ax_pos_top == Fraction(1, d - 1)
        sq_d = sqrt_fraction_interval(Fraction(d, 1), prec_bits=120)
        lb_gap = Interval(1, 1) / (Interval((d - 1) * (d - 1)) * (sq_d + Interval(1, 1)))
        assert lb_gap.lo > 0
        results["boundary_family"].append({
            "d": d,
            "axis_norm": str(Fraction(1, d - 1)),
            "lb_gap_15d": lb_gap.mid_decimal(15),
        })

    # Exact 4 x 4 rational matrix verification of stabilizer off-axis Weyl mixture Phi_3^{stab} at d = 4 = 2^2
    # Generators over F_2^2: X_2 = [[0,1],[1,0]], Z_2 = [[1,0],[0,-1]]; all 9 off-axis unitaries are exact integer matrices!
    def kron2(A, B):
        return [
            [A[i // 2][j // 2] * B[i % 2][j % 2] for j in range(4)]
            for i in range(4)
        ]

    def matmul4(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    I2 = [[Fraction(1, 1), Fraction(0, 1)], [Fraction(0, 1), Fraction(1, 1)]]
    X2 = [[Fraction(0, 1), Fraction(1, 1)], [Fraction(1, 1), Fraction(0, 1)]]
    Z2 = [[Fraction(1, 1), Fraction(0, 1)], [Fraction(0, 1), Fraction(-1, 1)]]
    X_ops = [kron2(I2, X2), kron2(X2, I2), kron2(X2, X2)]  # r in F_2^2 \ {0}
    Z_ops = [kron2(I2, Z2), kron2(Z2, I2), kron2(Z2, Z2)]  # s in F_2^2 \ {0}

    # Witness |psi> = (0, 1, -1, 0)^T / sqrt(2) perp {|f_0>, |e_0>}
    rho_psi4 = [[Fraction(0, 1) for _ in range(4)] for _ in range(4)]
    rho_psi4[1][1] = Fraction(1, 2)
    rho_psi4[2][2] = Fraction(1, 2)
    rho_psi4[1][2] = Fraction(-1, 2)
    rho_psi4[2][1] = Fraction(-1, 2)

    out_stab4 = [[Fraction(0, 1) for _ in range(4)] for _ in range(4)]
    for Xr in X_ops:
        for Zs in Z_ops:
            U = matmul4(Xr, Zs)
            UT = [[U[j][i] for j in range(4)] for i in range(4)]
            conj = matmul4(matmul4(U, rho_psi4), UT)
            for i in range(4):
                for j in range(4):
                    out_stab4[i][j] += conj[i][j] / Fraction(9, 1)

    # |u_+> proportional to |f_0> + |e_0> = (3/2, 1/2, 1/2, 1/2), norm^2 = 3
    u_vec = [Fraction(3, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)]
    u_norm_sq = sum(x * x for x in u_vec)
    assert u_norm_sq == Fraction(3, 1)
    Au = mat_vec_exact(out_stab4, u_vec)
    rayleigh4 = sum(u_vec[i] * Au[i] for i in range(4)) / u_norm_sq
    assert rayleigh4 == Fraction(10, 27)  # 1/3 + 1/(9*(2+1)) = 10/27 > 1/3

    return results


# ---------------------------------------------------------------------------
# 5. Theorem 2: Exact Rational Verification of 2x2 + (d-2) Spectral Reduction
# ---------------------------------------------------------------------------

def certify_theorem_2():
    """
    Verify on exact d x d rational matrices for d in {3, 4, 5, 7} that for
    unnormalized rational vectors u = (p, q, ..., q) in span{|f_0>, |w>}:
      - every v_k in {|f_0>, |w>}^perp is an exact eigenvector with eigenvalue lam_perp(theta),
      - span{|f_0>, |w>} is invariant with exact 2x2 block M(theta).
    """
    checked = 0
    for d in (3, 4, 5, 7):
        a = Fraction(-1, 13)
        b = Fraction(2, 17)
        for p_int, q_int in [(0, 1), (1, 0), (1, 1), (2, 1), (3, 2)]:
            N = Fraction(p_int * p_int + (d - 1) * q_int * q_int, 1)
            cos2 = Fraction(p_int * p_int, 1) / N
            sin2 = Fraction((d - 1) * q_int * q_int, 1) / N
            rho = [[Fraction(0, 1) for _ in range(d)] for _ in range(d)]
            for i in range(d):
                vi = Fraction(p_int if i == 0 else q_int, 1)
                for j in range(d):
                    vj = Fraction(p_int if j == 0 else q_int, 1)
                    rho[i][j] = (vi * vj) / N
            M = apply_one_axis_channel_exact(d, a, b, rho)
            lam_perp = (Fraction(1, 1) - b) / Fraction(d, 1) + ((b - a) / Fraction(d - 1, 1)) * sin2
            m00 = (Fraction(1, 1) - b) / Fraction(d, 1) + b * cos2
            m11 = lam_perp + a * sin2
            for k in range(2, d):
                vk = [Fraction(0, 1)] * d
                vk[1] = Fraction(1, 1)
                vk[k] = Fraction(-1, 1)
                assert mat_vec_exact(M, vk) == [lam_perp * x for x in vk]
            e0 = [Fraction(1, 1)] + [Fraction(0, 1)] * (d - 1)
            v1 = [Fraction(0, 1)] + [Fraction(1, 1)] * (d - 1)
            Me0 = mat_vec_exact(M, e0)
            Mv1 = mat_vec_exact(M, v1)
            c01 = a * Fraction(p_int * q_int, 1) / N
            assert Me0 == [m00 * e0[i] + c01 * v1[i] for i in range(d)]
            assert Mv1 == [(d - 1) * c01 * e0[i] + m11 * v1[i] for i in range(d)]
            assert m00 * m11 - (d - 1) * c01 * c01 == m00 * m11 - a * a * cos2 * sin2
            checked += 1
    return {"exact_matrix_checks": checked}


# ---------------------------------------------------------------------------
# 6. Theorem 3: 16 Explicit Rational EB Counterexamples (d in {3,4,5,7}, S, 3/2, 3, 4)
# ---------------------------------------------------------------------------

THEOREM3_WITNESSES = [
    (3, "S",   None,            Fraction(1, 20),  Fraction(-3, 61)),
    (3, "3/2", Fraction(3, 2),  Fraction(1, 20),  Fraction(-6, 121)),
    (3, "3",   Fraction(3, 1),  Fraction(-1, 20), Fraction(3, 61)),
    (3, "4",   Fraction(4, 1),  Fraction(-1, 20), Fraction(239, 4939)),
    (4, "S",   None,            Fraction(1, 20),  Fraction(-184, 3803)),
    (4, "3/2", Fraction(3, 2),  Fraction(1, 20),  Fraction(-245, 4982)),
    (4, "3",   Fraction(3, 1),  Fraction(-1, 20), Fraction(241, 4981)),
    (4, "4",   Fraction(4, 1),  Fraction(-1, 20), Fraction(190, 4053)),
    (5, "S",   None,            Fraction(1, 25),  Fraction(-192, 4993)),
    (5, "3/2", Fraction(3, 2),  Fraction(1, 25),  Fraction(-195, 4973)),
    (5, "3",   Fraction(3, 1),  Fraction(-1, 25), Fraction(1, 26)),
    (5, "4",   Fraction(4, 1),  Fraction(-1, 25), Fraction(1, 27)),
    (7, "S",   None,            Fraction(1, 40),  Fraction(-94, 3917)),
    (7, "3/2", Fraction(3, 2),  Fraction(1, 40),  Fraction(-85, 3471)),
    (7, "3",   Fraction(3, 1),  Fraction(-1, 40), Fraction(118, 4917)),
    (7, "4",   Fraction(4, 1),  Fraction(-1, 40), Fraction(3, 130)),
]


def eval_one_axis_witness(d, a, b, p_or_None):
    """Evaluate axis-1, axis-2, and |w> outputs as certified Intervals."""
    verify_cptp_one_axis(d, a, b)
    l1_norm = abs(b) + d * abs(a)
    assert l1_norm < Fraction(1, 1), f"Not strictly EB: sum|lam| = {l1_norm}"

    m00, m11, lam_perp = verify_w_eigendecomposition_exact(d, a, b)
    assert m00 > 0 and m11 > 0 and lam_perp > 0

    ax1_spec = [
        ((Fraction(1, 1) + (d - 1) * b) / Fraction(d, 1), 1),
        ((Fraction(1, 1) - b) / Fraction(d, 1), d - 1),
    ]
    ax2_spec = [
        ((Fraction(1, 1) + (d - 1) * a) / Fraction(d, 1), 1),
        ((Fraction(1, 1) - a) / Fraction(d, 1), d - 1),
    ]
    w_spec = [(m00, 1), (m11, 1), (lam_perp, d - 2)]
    for x, _ in ax1_spec + ax2_spec:
        assert x > 0

    if p_or_None is None:
        v_ax1 = entropy_of_spectrum(ax1_spec)
        v_ax2 = entropy_of_spectrum(ax2_spec)
        v_w = entropy_of_spectrum(w_spec)
        gap1 = v_ax1 - v_w
        gap2 = v_ax2 - v_w
        assert gap1.lo > 0 and gap2.lo > 0
        best_ax = Interval(min(v_ax1.lo, v_ax2.lo), min(v_ax1.hi, v_ax2.hi))
        gap = best_ax - v_w
        assert gap.lo > 0
    else:
        v_ax1 = schatten_p_sum(ax1_spec, p_or_None)
        v_ax2 = schatten_p_sum(ax2_spec, p_or_None)
        v_w = schatten_p_sum(w_spec, p_or_None)
        gap1 = v_w - v_ax1
        gap2 = v_w - v_ax2
        assert gap1.lo > 0 and gap2.lo > 0
        best_ax = Interval(max(v_ax1.lo, v_ax2.lo), max(v_ax1.hi, v_ax2.hi))
        gap = v_w - best_ax
        assert gap.lo > 0

    return {
        "d": d,
        "func": "S" if p_or_None is None else str(p_or_None),
        "a": str(a),
        "b": str(b),
        "l1_norm": str(l1_norm),
        "val_ax1_15d": v_ax1.mid_decimal(15),
        "val_ax2_15d": v_ax2.mid_decimal(15),
        "val_w_15d": v_w.mid_decimal(15),
        "gap_15d": gap.mid_decimal(15),
    }


def certify_theorem_3():
    return [eval_one_axis_witness(d, a, b, p_or_None) for d, _, p_or_None, a, b in THEOREM3_WITNESSES]


# ---------------------------------------------------------------------------
# 7. Theorem 4: Nonnegative-Multiplier EB Two-MUB Channel Phi_2
# ---------------------------------------------------------------------------

class QSqrt3:
    """Exact arithmetic in the quadratic field Q(sqrt(3)): u + v*sqrt(3)."""

    __slots__ = ("u", "v")

    def __init__(self, u, v=0):
        self.u = Fraction(u)
        self.v = Fraction(v)

    def __add__(self, o):
        o = o if isinstance(o, QSqrt3) else QSqrt3(o)
        return QSqrt3(self.u + o.u, self.v + o.v)

    def __sub__(self, o):
        o = o if isinstance(o, QSqrt3) else QSqrt3(o)
        return QSqrt3(self.u - o.u, self.v - o.v)

    def __mul__(self, o):
        o = o if isinstance(o, QSqrt3) else QSqrt3(o)
        return QSqrt3(self.u * o.u + 3 * self.v * o.v, self.u * o.v + self.v * o.u)

    def __truediv__(self, o):
        o = o if isinstance(o, QSqrt3) else QSqrt3(o)
        denom = o.u * o.u - 3 * o.v * o.v
        assert denom != 0
        return QSqrt3((self.u * o.u - 3 * self.v * o.v) / denom, (self.v * o.u - self.u * o.v) / denom)

    def __eq__(self, o):
        o = o if isinstance(o, QSqrt3) else QSqrt3(o)
        return self.u == o.u and self.v == o.v


def certify_theorem_4a_d3():
    """
    Exact Q(sqrt(3)) matrix verification of Phi_2(|psi_+><psi_+|) at d = 3
    plus certified rational-interval verification for S_min and p = 101/100.
    """
    c0_sq = QSqrt3(Fraction(1, 2), Fraction(1, 6))
    c1_sq = QSqrt3(Fraction(1, 4), Fraction(-1, 12))
    assert c0_sq + c1_sq + c1_sq == QSqrt3(1, 0)
    assert c0_sq / c1_sq == QSqrt3(4, 2)

    alpha = (c0_sq - c1_sq) * QSqrt3(Fraction(1, 2), 0)
    M = [[QSqrt3(0, 0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            val = alpha * QSqrt3(Fraction(1, 3), 0)
            if i == j:
                val = val + c1_sq
            if i == 0 and j == 0:
                val = val + alpha
            M[i][j] = val

    lam_plus = QSqrt3(Fraction(1, 2), Fraction(1, 12))
    lam_mid = QSqrt3(Fraction(1, 4), Fraction(0, 1))
    lam_minus = QSqrt3(Fraction(1, 4), Fraction(-1, 12))
    assert lam_plus + lam_mid + lam_minus == QSqrt3(1, 0)

    v_plus = [QSqrt3(1, 1), QSqrt3(1, 0), QSqrt3(1, 0)]
    v_minus = [QSqrt3(1, -1), QSqrt3(1, 0), QSqrt3(1, 0)]
    v_perp = [QSqrt3(0, 0), QSqrt3(1, 0), QSqrt3(-1, 0)]

    for vec, lam in [(v_plus, lam_plus), (v_minus, lam_mid), (v_perp, lam_minus)]:
        Mv = [sum((M[i][j] * vec[j] for j in range(3)), QSqrt3(0, 0)) for i in range(3)]
        assert Mv == [lam * x for x in vec]

    sq3 = sqrt_fraction_interval(Fraction(3, 1), prec_bits=120)
    ev_plus = Interval(Fraction(1, 2)) + sq3 / Interval(12)
    ev_mid = Interval(Fraction(1, 4))
    ev_minus = Interval(Fraction(1, 4)) - sq3 / Interval(12)
    assert ev_minus.lo > 0

    spec_psi = [(ev_plus, 1), (ev_mid, 1), (ev_minus, 1)]
    spec_ax = [(Fraction(2, 3), 1), (Fraction(1, 6), 2)]

    s_psi = entropy_of_spectrum(spec_psi)
    s_ax = entropy_of_spectrum(spec_ax)
    s_gap = s_ax - s_psi
    assert s_gap.lo > 0

    p_test = Fraction(101, 100)
    tr_psi = schatten_p_sum(spec_psi, p_test)
    tr_ax = schatten_p_sum(spec_ax, p_test)
    p_gap = tr_psi - tr_ax
    assert p_gap.lo > 0

    # Verify strict decreasing order of the 5 distinct bases for generalized Descartes sign count:
    # 2/3 > ev_plus > 1/4 > 1/6 > ev_minus > 0
    assert Interval(Fraction(2, 3)).lo > ev_plus.hi
    assert ev_plus.lo > Interval(Fraction(1, 4)).hi
    assert Interval(Fraction(1, 4)).lo > Interval(Fraction(1, 6)).hi
    assert Interval(Fraction(1, 6)).lo > ev_minus.hi
    assert ev_minus.lo > 0

    # Certified exact rational bracket for unique crossover p_*(3) in (1, infty)
    p3_lo = Fraction(1014947208159256, 10 ** 15)
    p3_hi = Fraction(1014947208159257, 10 ** 15)
    d3_lo = schatten_p_sum(spec_psi, p3_lo) - schatten_p_sum(spec_ax, p3_lo)
    d3_hi = schatten_p_sum(spec_psi, p3_hi) - schatten_p_sum(spec_ax, p3_hi)
    assert d3_lo.lo > 0 and d3_hi.hi < 0

    return {
        "S_axis_15d": s_ax.mid_decimal(15),
        "S_psi_plus_15d": s_psi.mid_decimal(15),
        "S_gap_15d": s_gap.mid_decimal(15),
        "p_test": str(p_test),
        "Tr_p_axis_15d": tr_ax.mid_decimal(15),
        "Tr_p_psi_plus_15d": tr_psi.mid_decimal(15),
        "Tr_p_gap_15d": p_gap.mid_decimal(15),
        "p_star_3_bracket": ["1.014947208159256", "1.014947208159257"],
    }


def certify_theorem_4b_composite():
    """
    Verify Theorem 4(b) for composite dimensions d = a * b (a, b >= 2):
      - Full exact 4 x 4 rational matrix verification at d = 4 using H_2 tensor H_2.
      - Exact corner certificate 2^12 = 4096 > 3125 = 5^5 -> F(2, 2) = ln(4096/3125) > 0.
      - Certified rational-interval verification for S_min and a rational p > 1 across pairs (a, b).
    """
    H4 = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)],
    ]
    rho4 = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(0, 1), Fraction(0, 1)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(0, 1), Fraction(0, 1)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)],
    ]

    def matmul(A, B):
        n = len(A)
        return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    rot = matmul(matmul(H4, rho4), H4)
    diag_rot = [[rot[i][i] if i == j else Fraction(0, 1) for j in range(4)] for i in range(4)]
    psi2 = matmul(matmul(H4, diag_rot), H4)
    phi2_out = [[Fraction(1, 2) * ((rho4[i][i] if i == j else Fraction(0, 1)) + psi2[i][j]) for j in range(4)] for i in range(4)]

    eig_pairs = [
        (Fraction(1, 2), [Fraction(1, 1), Fraction(1, 1), Fraction(0, 1), Fraction(0, 1)]),
        (Fraction(1, 4), [Fraction(1, 1), Fraction(-1, 1), Fraction(0, 1), Fraction(0, 1)]),
        (Fraction(1, 4), [Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(1, 1)]),
        (Fraction(0, 1), [Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(-1, 1)]),
    ]
    for lam, vec in eig_pairs:
        assert mat_vec_exact(phi2_out, vec) == [lam * x for x in vec]

    assert (2 ** 12) == 4096 and (5 ** 5) == 3125 and (2 ** 12) > (5 ** 5)
    f22 = ln_fraction_interval(Fraction(4096, 3125))
    assert f22.lo > 0

    pairs = [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4), (5, 5), (2, 10), (10, 10)]
    pair_results = []
    for a, b in pairs:
        d = a * b
        spec_ax = [
            (Fraction(d + 1, 2 * d), 1),
            (Fraction(1, 2 * d), d - 1),
        ]
        spec_pr = [
            (Fraction(a + b, 2 * d), 1),
            (Fraction(1, 2 * b), b - 1),
            (Fraction(1, 2 * a), a - 1),
        ]
        assert sum(x * m for x, m in spec_pr) == Fraction(1, 1)
        assert sum(x * m for x, m in spec_ax) == Fraction(1, 1)

        s_ax = entropy_of_spectrum(spec_ax)
        s_pr = entropy_of_spectrum(spec_pr)
        s_gap = s_ax - s_pr
        assert s_gap.lo > 0

        F_ab = (
            Interval(d) * ln_fraction_interval(Fraction(d, 1))
            - Interval(d + 1) * ln_fraction_interval(Fraction(d + 1, 1))
            + Interval(a + b) * ln_fraction_interval(Fraction(a + b, 1))
            - Interval(a) * ln_fraction_interval(Fraction(a, 1))
            - Interval(b) * ln_fraction_interval(Fraction(b, 1))
        )
        assert F_ab.lo > 0
        ratio_iv = F_ab / Interval(2 * d)
        assert ratio_iv.lo <= s_gap.hi and s_gap.lo <= ratio_iv.hi

        p_test = Fraction(101, 100) if d <= 25 else Fraction(1001, 1000)
        tr_ax = schatten_p_sum(spec_ax, p_test)
        tr_pr = schatten_p_sum(spec_pr, p_test)
        p_gap = tr_pr - tr_ax
        assert p_gap.lo > 0

        pair_results.append({
            "a": a,
            "b": b,
            "d": d,
            "S_ax_15d": s_ax.mid_decimal(15),
            "S_pr_15d": s_pr.mid_decimal(15),
            "S_gap_15d": s_gap.mid_decimal(15),
            "F_ab_15d": F_ab.mid_decimal(15),
            "p_test": str(p_test),
            "Tr_p_gap_15d": p_gap.mid_decimal(15),
        })

    # Certified exact rational bracket for unique crossover p_*(2, 2) in (1, infty)
    spec_ax_22 = [(Fraction(5, 8), 1), (Fraction(1, 8), 3)]
    spec_pr_22 = [(Fraction(1, 2), 1), (Fraction(1, 4), 2)]
    p22_lo = Fraction(1142588815846088, 10 ** 15)
    p22_hi = Fraction(1142588815846089, 10 ** 15)
    d22_lo = schatten_p_sum(spec_pr_22, p22_lo) - schatten_p_sum(spec_ax_22, p22_lo)
    d22_hi = schatten_p_sum(spec_pr_22, p22_hi) - schatten_p_sum(spec_ax_22, p22_hi)
    assert d22_lo.lo > 0 and d22_hi.hi < 0

    return {
        "F_2_2_15d": f22.mid_decimal(15),
        "p_star_22_bracket": ["1.142588815846088", "1.142588815846089"],
        "pairs": pair_results,
    }


def main():
    ast_counts = audit_zero_float_ast(__file__)
    assert ast_counts == (0, 0, 0), f"Zero-float AST audit FAILED: {ast_counts}"

    summary = {
        "ast_zero_float": list(ast_counts),
        "theorem_1": certify_theorem_1(),
        "theorem_2": certify_theorem_2(),
        "theorem_3": certify_theorem_3(),
        "theorem_4a_d3": certify_theorem_4a_d3(),
        "theorem_4b_composite": certify_theorem_4b_composite(),
    }

    out_path = pathlib.Path(__file__).resolve().parent / "certificates_summary.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(f"AST_ZERO_FLOAT={ast_counts}")
    print(f"THEOREM_1_PASS: {len(summary['theorem_1']['rat_family'])} rat dims + {len(summary['theorem_1']['boundary_family'])} boundary dims")
    print(f"THEOREM_2_PASS: {summary['theorem_2']['exact_matrix_checks']} exact matrix reductions")
    print(f"THEOREM_3_PASS: {len(summary['theorem_3'])} rational EB witnesses certified")
    print(f"THEOREM_4A_PASS: d=3 S_gap={summary['theorem_4a_d3']['S_gap_15d']} p={summary['theorem_4a_d3']['p_test']} gap={summary['theorem_4a_d3']['Tr_p_gap_15d']}")
    print(f"THEOREM_4B_PASS: F(2,2)={summary['theorem_4b_composite']['F_2_2_15d']}, {len(summary['theorem_4b_composite']['pairs'])} composite pairs certified")
    print("VERIFY_ZERO_FLOAT_ALL_PASS")


if __name__ == "__main__":
    main()
