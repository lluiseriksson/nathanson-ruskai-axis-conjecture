#!/usr/bin/env python3
"""
Digit-for-digit sync, branding, prose-dash, and Lean-scope checker between
verify/certificates_summary.json, lean/NathansonRuskaiAxis.lean, and paper/main.tex.
Author: Lluis Eriksson
"""

import json
import pathlib
import re
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent


def main():
    tex_path = REPO_ROOT / "paper" / "main.tex"
    summary_path = REPO_ROOT / "verify" / "certificates_summary.json"
    lean_path = REPO_ROOT / "lean" / "NathansonRuskaiAxis.lean"

    tex = tex_path.read_text(encoding="utf-8")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    lean_src = lean_path.read_text(encoding="utf-8")

    # 1. Canonical author & zero-accent check
    assert r"\author{Lluis Eriksson}" in tex, "Missing canonical author Lluis Eriksson"
    assert "Lluís" not in tex and r"Llu\'is" not in tex and r"Llu\'{\i}s" not in tex, "Forbidden accented author name"

    # 2. Zero dashes (-- / --- / en-dash / em-dash) in paper/main.tex
    for forbidden in ("--", "---", "\u2013", "\u2014"):
        assert forbidden not in tex, f"Forbidden dash {forbidden!r} found in paper/main.tex"

    # 3. Honest Lean scope wording (never 'axiom-free' or 'no axioms')
    lower_tex = tex.lower()
    assert "axiom-free" not in lower_tex and "no axioms" not in lower_tex, "Forbidden 'axiom-free'/'no axioms' phrasing"

    # 4. Every public Lean theorem appears in Table of paper/main.tex
    lean_thms = re.findall(r"^theorem\s+([A-Za-z0-9_]+)\b", lean_src, flags=re.MULTILINE)
    assert len(lean_thms) == 17, f"Expected 17 Lean theorems, found {len(lean_thms)}"
    for name in lean_thms:
        tex_name = name.replace("_", r"\_")
        assert tex_name in tex, f"Lean theorem {name} missing from paper/main.tex"

    # 5. Digit-for-digit match of every reported constant in paper/main.tex
    # Theorem 1 boundary table (selected dims 3, 4, 5, 7, 9, 16)
    for row in summary["theorem_1"]["boundary_family"]:
        assert row["lb_gap_15d"] in tex, f"Missing Thm 1 boundary lb_gap_15d {row['lb_gap_15d']}"
    for row in summary["theorem_1"]["rat_family"]:
        if row["d"] in (3, 4, 5, 7, 9, 16):
            for field in ("a_d", "b_d", "axis_norm", "w_norm", "gap"):
                assert row[field] in tex, f"Missing Thm 1 rat field {field}={row[field]}"

    # Theorem 3: ALL 16 witnesses
    for row in summary["theorem_3"]:
        for field in ("a", "b", "l1_norm", "val_ax1_15d", "val_ax2_15d", "val_w_15d", "gap_15d"):
            assert row[field] in tex, f"Missing Thm 3 field d={row['d']} {row['func']} {field}={row[field]}"

    # Theorem 4(a): d = 3
    t4a = summary["theorem_4a_d3"]
    for field in ("S_axis_15d", "S_psi_plus_15d", "S_gap_15d", "p_test", "Tr_p_axis_15d", "Tr_p_psi_plus_15d", "Tr_p_gap_15d"):
        assert t4a[field] in tex, f"Missing Thm 4(a) field {field}={t4a[field]}"

    # Theorem 4(b): ALL 9 composite pairs
    for row in summary["theorem_4b_composite"]["pairs"]:
        for field in ("S_ax_15d", "S_pr_15d", "S_gap_15d", "F_ab_15d", "p_test", "Tr_p_gap_15d"):
            assert row[field] in tex, f"Missing Thm 4(b) pair ({row['a']},{row['b']}) {field}={row[field]}"

    print(f"PAPER_SYNC_PASS: {len(lean_thms)} Lean thms + all Theorem 1/3/4 constants verified digit-for-digit!")


if __name__ == "__main__":
    main()
