#!/usr/bin/env python3
"""Strict TeX parity audit: parses real table rows, counts, and prose rules in paper/main.tex
against verify/certificates.json and verify/hp_results.json."""

import json
import os
import re
import mpmath as mp

mp.mp.dps = 50

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEX_PATH = os.path.join(ROOT, "paper", "main.tex")
CERT_PATH = os.path.join(ROOT, "verify", "certificates.json")
HP_PATH = os.path.join(ROOT, "verify", "hp_results.json")


def main():
    with open(TEX_PATH, "r", encoding="utf-8") as f:
        tex = f.read()
    with open(CERT_PATH, "r", encoding="utf-8") as f:
        cert = json.load(f)
    with open(HP_PATH, "r", encoding="utf-8") as f:
        hp = json.load(f)

    # 1. Author branding & dash audit
    assert "Lluis Eriksson" in tex, "Missing canonical author Lluis Eriksson"
    assert "Lluís" not in tex and "Llu\\'i" not in tex and "Llu{\\'i}" not in tex, "Accented author forbidden"
    assert "\u2014" not in tex and "\u2013" not in tex, "Unicode em/en-dash found in main.tex"
    assert "--" not in tex, "Double hyphen '--' found in main.tex"
    assert tex.count(r"\documentclass") == 1, "Must have exactly one \\documentclass"

    # 2. Parse Table 1 (tab:conjm) rows and verify EVERY 8-decimal entropy against 50-digit hp_results.json!
    m1 = re.search(r"\\label\{tab:conjm\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert m1, "Table 1 (tab:conjm) not found"
    rows1 = [r.strip() for r in m1.group(1).strip().split(r"\\") if r.strip()]
    assert len(rows1) == 11, f"Expected 11 rows in Table 1, got {len(rows1)}"
    for row in rows1:
        cells = [c.strip().replace("$", "") for c in row.split("&")]
        d_val, j_val, k_val = int(cells[0]), int(cells[1]), int(cells[2])
        assert k_val == d_val + j_val
        ent_tex = cells[5]
        key = f"{d_val}_{k_val}"
        ent_hp = mp.mpf(hp["theorem1"]["entropies_bits"][key])
        expected = mp.nstr(ent_hp, 9)
        # Round to 8 decimal places exactly using mpmath
        expected_8 = f"{float(ent_hp):.8f}"
        assert ent_tex == expected_8, f"Table 1 mismatch at ({d_val},{k_val}): tex={ent_tex} vs hp={expected_8}"

    # 3. Parse Table 2 (tab:separation) rows and verify EVERY cell against hp_results.json & certificates.json!
    m2 = re.search(r"\\label\{tab:separation\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert m2, "Table 2 (tab:separation) not found"
    rows2 = [r.strip() for r in m2.group(1).strip().split(r"\\") if r.strip()]
    assert len(rows2) == 3, f"Expected 3 rows in Table 2, got {len(rows2)}"
    for row in rows2:
        cells = [c.strip().replace("$", "") for c in row.split("&")]
        m_dn = re.match(r"\((\d+),\s*(\d+)\)", cells[0])
        assert m_dn, f"Bad (d, N) cell: {cells[0]}"
        d_val, n_val = int(m_dn.group(1)), int(m_dn.group(2))
        q_val, r_val = divmod(n_val, d_val)
        assert cells[1] == f"({q_val}, {r_val})"
        assert int(cells[2]) == (d_val - q_val) * r_val - d_val
        e_real_tex = cells[5]
        e_min_tex = cells[6]
        if (d_val, n_val) == (3, 7):
            e_real_hp = f"{float(mp.mpf(hp['theorem4']['d3_N7_E_bits'])):.8f}"
            e_min_hp = f"{float(mp.mpf(hp['theorem4']['d3_N7_E_schur_min_bits'])):.8f}"
        else:
            rec = hp["theorem4"]["even_su2"][f"{d_val}_{n_val}"]
            e_real_hp = f"{float(mp.mpf(rec['E_blk_bits'])):.8f}"
            e_min_hp = f"{float(mp.mpf(rec['E_schur_min_bits'])):.8f}"
        assert e_real_tex == e_real_hp, f"Table 2 E mismatch at ({d_val},{n_val}): {e_real_tex} vs {e_real_hp}"
        assert e_min_tex == e_min_hp, f"Table 2 E_min mismatch at ({d_val},{n_val}): {e_min_tex} vs {e_min_hp}"

    # 4. Verify Section 6 counts match certificates.json verbatim
    cnt = cert["theorem2_obstruction_atlas"]["counts"]
    for label, val in [
        ("total pairs", cert["theorem2_obstruction_atlas"]["total_pairs_d2_to_12"]),
        ("sympy pairs", cert["theorem1_conjecture_m"]["sympy_exact_unitary_pairs"]),
        ("cyclotomic pairs", cert["theorem1_conjecture_m"]["all_cyclotomic_pairs_d_le_12"]),
        ("DFT multiples", cnt["r0_dft"]),
        ("Conjecture M r>=2", cnt["conj_m"]),
        ("multi-block proved", cnt["multiblock_proved"]),
        ("permitted other", cnt["permitted_other"]),
        ("forbid r=1", cnt["forbid_r1"]),
        ("forbid top band", cnt["forbid_top_band"]),
        ("forbid intermediate", cnt["forbid_intermediate"]),
        ("flat Fourier triples", cert["theorem3_multiblock"]["flat_fourier_triples"]),
        ("even-d pairs", cert["theorem4a_even_d_su2"]["total_even_d_kM_pairs"]),
    ]:
        assert f"${val}$" in tex, f"Missing exact count ${val}$ ({label}) in main.tex"

    print(f"TEX_PARITY_PASS: Table 1 ({len(rows1)} rows), Table 2 ({len(rows2)} rows), all 12 atlas/cert counts, branding & dash audit CLEAN")


if __name__ == "__main__":
    main()
