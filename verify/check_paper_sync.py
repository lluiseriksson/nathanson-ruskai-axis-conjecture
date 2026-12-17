#!/usr/bin/env python3
"""
Strict row-level sync, crossover-bracket, branding, prose-dash, and Lean-scope checker
between verify/certificates_summary.json, lean/NathansonRuskaiAxis.lean, and paper/main.tex.
Author: Lluis Eriksson
"""

import json
import pathlib
import re

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent


def extract_table_rows(tex, label):
    """Return list of raw LaTeX table rows inside the tabular following \\label{label}."""
    idx = tex.find(f"\\label{{{label}}}")
    assert idx != -1, f"Missing table label {label}"
    end_idx = tex.find(r"\end{tabular}", idx)
    assert end_idx != -1, f"Missing end tabular after {label}"
    block = tex[idx:end_idx]
    mid_idx = block.find(r"\midrule")
    bot_idx = block.find(r"\bottomrule")
    assert mid_idx != -1 and bot_idx != -1
    body = block[mid_idx + len(r"\midrule"):bot_idx]
    rows = [r.strip() for r in body.split(r"\\") if r.strip()]
    return rows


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

    # 3. Forbidden phrasing audit (honest Lean scope + R1 UMO/PE fixes)
    lower_tex = tex.lower()
    for bad_phrase in ("axiom-free", "no axioms", "saddle", "rigidity", "strictly entanglement-breaking"):
        assert bad_phrase not in lower_tex, f"Forbidden phrase {bad_phrase!r} found in paper/main.tex"
    assert re.search(r"p\s*\\in\s*\[1,\s*\\infty\)\s*\\setminus\s*\\\{2\\\}", tex) is None, "Found p in [1, infty)\\{2}"

    # 4. Every public Lean theorem appears in Table 1 of paper/main.tex
    lean_thms = re.findall(r"^theorem\s+([A-Za-z0-9_]+)\b", lean_src, flags=re.MULTILINE)
    assert len(lean_thms) == 17, f"Expected 17 Lean theorems, found {len(lean_thms)}"
    t1_rows = "\n".join(extract_table_rows(tex, "tab:lean-scope"))
    for name in lean_thms:
        tex_name = name.replace("_", r"\_")
        assert tex_name in t1_rows, f"Lean theorem {name} missing from tab:lean-scope"

    # 5. Full row-level check for Table 2 (tab:thm1-rat)
    rows_t1 = extract_table_rows(tex, "tab:thm1-rat")
    rat_map = {r["d"]: r for r in summary["theorem_1"]["rat_family"]}
    bdry_map = {r["d"]: r for r in summary["theorem_1"]["boundary_family"]}
    expected_dims = [3, 4, 5, 7, 9, 16]
    assert len(rows_t1) == len(expected_dims), f"tab:thm1-rat row count {len(rows_t1)} != {len(expected_dims)}"
    for row_str, d in zip(rows_t1, expected_dims):
        r = rat_map[d]
        b = bdry_map[d]
        for token in (str(d), r["a_d"], r["b_d"], r["axis_norm"], r["w_norm"], r["gap"], b["lb_gap_15d"]):
            assert token in row_str, f"Row mismatch in tab:thm1-rat d={d}: missing {token} in {row_str}"

    # 6. Full row-level check for Table 3 (tab:thm3-witnesses, ALL 16 rows)
    rows_t3 = extract_table_rows(tex, "tab:thm3-witnesses")
    assert len(rows_t3) == len(summary["theorem_3"]) == 16
    for row_str, r in zip(rows_t3, summary["theorem_3"]):
        for token in (str(r["d"]), r["func"], r["a"], r["b"], r["l1_norm"], r["val_ax1_15d"], r["val_ax2_15d"], r["val_w_15d"], r["gap_15d"]):
            assert token in row_str, f"Row mismatch in tab:thm3-witnesses d={r['d']} {r['func']}: missing {token}"

    # 7. Full row-level check for Table 4 (tab:thm4-comp, d=3 + ALL 9 composite pairs)
    rows_t4 = extract_table_rows(tex, "tab:thm4-comp")
    t4a = summary["theorem_4a_d3"]
    pairs = summary["theorem_4b_composite"]["pairs"]
    assert len(rows_t4) == 1 + len(pairs) == 10
    for token in ("d = 3", t4a["S_axis_15d"], t4a["S_psi_plus_15d"], t4a["S_gap_15d"], t4a["p_test"], t4a["Tr_p_gap_15d"]):
        assert token in rows_t4[0], f"Row mismatch in tab:thm4-comp d=3: missing {token}"
    for row_str, r in zip(rows_t4[1:], pairs):
        for token in (f"({r['a']}, {r['b']})", str(r["d"]), r["S_ax_15d"], r["S_pr_15d"], r["S_gap_15d"], r["F_ab_15d"], r["p_test"], r["Tr_p_gap_15d"]):
            assert token in row_str, f"Row mismatch in tab:thm4-comp ({r['a']},{r['b']}): missing {token}"

    # 8. Crossover bracket consistency in manuscript text
    for b in t4a["p_star_3_bracket"]:
        assert b in tex, f"Missing p_*(3) bracket endpoint {b} in paper/main.tex"
    for b in summary["theorem_4b_composite"]["p_star_22_bracket"]:
        assert b in tex, f"Missing p_*(2,2) bracket endpoint {b} in paper/main.tex"

    print(f"PAPER_SYNC_PASS: {len(lean_thms)} Lean thms + all {len(rows_t1)+len(rows_t3)+len(rows_t4)} table rows + crossover brackets verified!")


if __name__ == "__main__":
    main()
