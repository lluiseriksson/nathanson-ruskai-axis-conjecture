# Resolution of the Nathanson and Ruskai Axis-State Conjecture

**Author:** Lluis Eriksson  
**License:** MIT

Verification artifact and manuscript for:

> **Resolution of the Nathanson and Ruskai Axis-State Conjecture for Pauli Diagonal Channels Constant on Axes**

resolving Conjecture 9 and Theorem 27 of M. Nathanson and M. B. Ruskai, *Pauli diagonal channels constant on axes*, J. Phys. A: Math. Theor. **40** (2007), 8171-8204 (`arXiv:quant-ph/0611106`), and Proposition 2 (eq. (36)) of K. Siudzińska, *Regularized maximal fidelity of the generalized Pauli channels*, Phys. Rev. A **99** (2019), 012340 (`arXiv:1810.05160`).

## Verification Layers

1. **Zero-Float Rational and Interval Verifier** (`verify/verify_zero_float.py`):
   Pure Python standard library (`ast`, `fractions`, `json`, `pathlib`), AST-audited `(0, 0, 0)` (zero float literals, zero `float()` calls, zero floating-point imports). Certifies exact rational matrix eigendecompositions over $\mathbb{Q}$ and $\mathbb{Q}(\sqrt{3})$, rational interval bounds for $\ln$, $\exp$, $\sqrt{\cdot}$, and rational powers, all 16 explicit rational EB witnesses (Theorem 3), both $p = \infty$ refutation families (Theorem 1), and the nonnegative-multiplier EB two-MUB witnesses (Theorem 4).
2. **Independent 60-Digit High-Precision Cross-Check** (`verify/hp_check.py`):
   Independently constructs full $d \times d$ complex DFT and channel matrices in 60-digit `mpmath`, checks eigenvalues via `mpmath.eigh`, verifies the Master Hessian Formula against 60-digit finite differences, computes $p_*(3)$ and $p_*(2, 2)$, and cross-checks `verify/certificates_summary.json`.
3. **Pytest Suite with Adversarial Negative Controls** (`tests/test_verification.py`):
   Runs `pytest -W error`, including positive tests and adversarial negative controls ($d = 2$ qubit optimality, $p = 2$ optimality, positive-dominant $p = \infty$ optimality, Ky Fan majorization for $0 \le a \le b \le 1$, AST float-detection test, and rejection of corrupted witnesses).
4. **Lean 4.36.0 `Init`-Only Formalization** (`lean/NathansonRuskaiAxis.lean`, `lean/AuditAxioms.lean`):
   Compiles with `-DwarningAsError=true` and zero `sorry`, `admit`, or `native_decide`. All 17 universal all-dimension algebraic/polynomial theorems depend solely on standard Lean axioms `[propext, Quot.sound]`.
5. **Manuscript Sync Check and LaTeX Source** (`verify/check_paper_sync.py`, `paper/main.tex`, `paper/main.pdf`):
   Verifies digit-for-digit sync of all reported constants and Lean theorem mappings in `paper/main.tex`.

## Quick Reproduce

```bash
python3 verify/verify_zero_float.py
python3 verify/hp_check.py
python3 verify/check_paper_sync.py
pytest -W error -v
cd lean && lake build
```
