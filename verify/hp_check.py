#!/usr/bin/env python3
"""50-digit mpmath high-precision independent verification for:
Complete All-Dimension Proof of the Mozes-Oppenheim-Reznik Dense Coding
Conjecture, Naimark-Complement Rigidity, and Schur-Minimal Boundary Obstructions.

Independently constructs explicit complex unitary encoding families U_0, ..., U_{N-1}
in 50-digit arithmetic (mp.dps = 50), verifies unitarity ||U_a^H U_a - I||_inf < 1e-45
and pairwise orthogonality ||Tr(U_a^H U_b Lambda) - delta_{ab}||_inf < 1e-45,
and computes exact 50-digit von Neumann entanglement entropies (in bits) for tables.
"""

import json
import os
import mpmath as mp

mp.mp.dps = 50


def mat_mul(A, B):
    m, k = len(A), len(B)
    n = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_dag(A):
    m, n = len(A), len(A[0])
    return [[mp.conj(A[j][i]) for j in range(m)] for i in range(n)]


def mat_max_abs_diff_eye(A):
    n = len(A)
    mx = mp.mpf("0")
    for i in range(n):
        for j in range(n):
            target = mp.mpf("1") if i == j else mp.mpf("0")
            v = abs(A[i][j] - target)
            if v > mx:
                mx = v
    return mx


def entropy_bits(lams):
    s = mp.mpf("0")
    ln2 = mp.log(2)
    for x in lams:
        if x > 0:
            s -= x * mp.log(x) / ln2
    return s


def check_theorem1_mp():
    max_u_err = mp.mpf("0")
    max_g_err = mp.mpf("0")
    entropies = {}
    for d in range(2, 9):
        for j in range(2, d + 1):
            K = d + j
            w = mp.exp(2 * mp.j * mp.pi / K)
            eta = mp.exp(2 * mp.j * mp.pi / j)
            W = [[mp.mpc("0") for _ in range(d)] for _ in range(d)]
            sd = mp.sqrt(d)
            sj = mp.sqrt(j)
            for r in range(d):
                W[r][0] = mp.mpf("1") / sd
            for m in range(1, j):
                for r in range(j):
                    W[r][m] = (eta ** (m * r)) / sj
            if j < d:
                s = d - j
                ss = mp.sqrt(s)
                zeta = mp.exp(2 * mp.j * mp.pi / s)
                a_top = mp.sqrt(mp.mpf(s) / (d * j))
                a_bot = -mp.sqrt(mp.mpf(j) / (d * s))
                for r in range(j):
                    W[r][j] = a_top
                for r in range(s):
                    W[j + r][j] = a_bot
                for m in range(1, s):
                    for r in range(s):
                        W[j + r][j + m] = (zeta ** (m * r)) / ss
            ue = mat_max_abs_diff_eye(mat_mul(mat_dag(W), W))
            if ue > max_u_err:
                max_u_err = ue
            # Build U_a = D^a W Phi_a and check Gram matrix
            lams = [mp.mpf(d) / K, mp.mpf(j) / K] + [mp.mpf("0")] * (d - 2)
            # Only columns 0 and 1 carry nonzero weights, so compute full U_a and check Tr(U_a^H U_b Lam)
            Us = []
            for a in range(K):
                Ua = [[mp.mpc("0") for _ in range(d)] for _ in range(d)]
                for r in range(d):
                    dr = w ** (a * r)
                    for c in range(d):
                        ph = (w ** (a * d)) if c == 1 else mp.mpf("1")
                        Ua[r][c] = dr * W[r][c] * ph
                Us.append(Ua)
            # Check Gram entries for a=0 vs all b (cyclic symmetry) and full matrix for d<=5
            b_range = range(K)
            a_range = range(K) if d <= 5 else [0, 1]
            for a in a_range:
                for b in b_range:
                    ip = mp.mpc("0")
                    for c in range(2):
                        col_ip = sum(mp.conj(Us[a][r][c]) * Us[b][r][c] for r in range(d))
                        ip += lams[c] * col_ip
                    target = mp.mpf("1") if a == b else mp.mpf("0")
                    err = abs(ip - target)
                    if err > max_g_err:
                        max_g_err = err
            if d <= 7:
                entropies[f"{d}_{K}"] = mp.nstr(entropy_bits(lams), 18)
    assert max_u_err < mp.mpf("1e-45"), f"Thm1 unitarity err {max_u_err}"
    assert max_g_err < mp.mpf("1e-45"), f"Thm1 gram err {max_g_err}"
    return {
        "max_unitarity_err": mp.nstr(max_u_err, 6),
        "max_gram_err": mp.nstr(max_g_err, 6),
        "entropies_bits": entropies,
    }


def check_theorem4_mp():
    # 1. Exact 50-digit check of (d=3, N=7) unistochastic matrix W_{3,7} and all 7 unitaries
    s2 = mp.sqrt(2)
    s3 = mp.sqrt(3)
    c0 = [1 / s3, 1 / s3, 1 / s3]
    c1 = [1 / s2, (-s2 + mp.j) / 3, (-1 - mp.j * s2) / (3 * s2)]
    c0c = [mp.conj(z) for z in c0]
    c1c = [mp.conj(z) for z in c1]
    c2 = [
        c0c[1] * c1c[2] - c0c[2] * c1c[1],
        c0c[2] * c1c[0] - c0c[0] * c1c[2],
        c0c[0] * c1c[1] - c0c[1] * c1c[0],
    ]
    W = [[c0[r], c1[r], c2[r]] for r in range(3)]
    u_err_37 = mat_max_abs_diff_eye(mat_mul(mat_dag(W), W))
    w7 = mp.exp(2 * mp.j * mp.pi / 7)
    shifts = [0, 3, 4]
    lams_37 = [mp.mpf(3) / 7, mp.mpf(2) / 7, mp.mpf(2) / 7]
    Us = []
    for a in range(7):
        Ua = [[(w7 ** (a * (r + shifts[c]))) * W[r][c] for c in range(3)] for r in range(3)]
        Us.append(Ua)
    g_err_37 = mp.mpf("0")
    for a in range(7):
        for b in range(7):
            ip = sum(lams_37[c] * sum(mp.conj(Us[a][r][c]) * Us[b][r][c] for r in range(3)) for c in range(3))
            err = abs(ip - (mp.mpf("1") if a == b else mp.mpf("0")))
            if err > g_err_37:
                g_err_37 = err
    assert u_err_37 < mp.mpf("1e-45") and g_err_37 < mp.mpf("1e-45")

    # 2. Exact 50-digit check of even-d SU(2)-block construction for (d=4, N=14) and (d=6, N=33)
    def su2(u):
        u0, u1, u2, u3 = u
        return [
            [u0 + mp.j * u3, u2 + mp.j * u1],
            [-u2 + mp.j * u1, u0 - mp.j * u3],
        ]

    even_res = {}
    for k, M in [(2, 5), (2, 7), (3, 11)]:
        d = 2 * k
        N = k * M
        rem = M - 4
        parts = [4]
        while rem >= 4:
            parts.append(4)
            rem -= 4
        if rem > 0:
            parts.append(rem)
        while len(parts) < k:
            parts.append(0)
        # Real Fourier basis of R^M (M odd here)
        ones = [[mp.mpf("1") / mp.sqrt(M) for _ in range(M)]]
        pairs = []
        for r in range(1, (M - 1) // 2 + 1):
            c_col = [mp.cos(2 * mp.pi * r * a / M) * mp.sqrt(mp.mpf("2") / M) for a in range(M)]
            s_col = [mp.sin(2 * mp.pi * r * a / M) * mp.sqrt(mp.mpf("2") / M) for a in range(M)]
            pairs.append((c_col, s_col))
        vecs = []
        oi, pi = 0, 0
        for m in parts:
            if m == 0:
                vecs.append([[mp.mpf("1"), mp.mpf("0"), mp.mpf("0"), mp.mpf("0")] for _ in range(M)])
                continue
            cols = []
            if m % 2 == 1:
                cols.append(ones[oi])
                oi += 1
            for _ in range(m // 2):
                cols.extend(pairs[pi])
                pi += 1
            scale = mp.sqrt(mp.mpf(M) / m)
            V = []
            for a in range(M):
                row = [cols[c][a] * scale for c in range(m)] + [mp.mpf("0")] * (4 - m)
                V.append(row)
            vecs.append(V)
        lams = [mp.mpf(m) / (2 * M) for m in parts for _ in range(2)]
        Us_e = []
        for r in range(k):
            for a in range(M):
                U = [[mp.mpc("0") for _ in range(d)] for _ in range(d)]
                for s in range(k):
                    rb = (s + r) % k
                    blk = su2(vecs[s][a])
                    for ii in range(2):
                        for jj in range(2):
                            U[2 * rb + ii][2 * s + jj] = blk[ii][jj]
                Us_e.append(U)
        ue = max(mat_max_abs_diff_eye(mat_mul(mat_dag(U), U)) for U in Us_e)
        ge = mp.mpf("0")
        for a in range(N):
            for b in range(N):
                ip = sum(lams[c] * sum(mp.conj(Us_e[a][rr][c]) * Us_e[b][rr][c] for rr in range(d)) for c in range(d))
                err = abs(ip - (mp.mpf("1") if a == b else mp.mpf("0")))
                if err > ge:
                    ge = err
        assert ue < mp.mpf("1e-45") and ge < mp.mpf("1e-45")
        q_m, r_m = divmod(N, d)
        lams_min = [mp.mpf(d) / N] * q_m + ([mp.mpf(r_m) / N] if r_m > 0 else [])
        even_res[f"{d}_{N}"] = {
            "unitarity_err": mp.nstr(ue, 6),
            "gram_err": mp.nstr(ge, 6),
            "E_blk_bits": mp.nstr(entropy_bits(lams), 18),
            "E_schur_min_bits": mp.nstr(entropy_bits(lams_min), 18),
        }

    # Also compute exact 50-digit entropies for (3,7) vs forbidden Schur-minimal (3/7,3/7,1/7)
    E_37_blk = entropy_bits(lams_37)
    E_37_min = entropy_bits([mp.mpf(3) / 7, mp.mpf(3) / 7, mp.mpf(1) / 7])
    return {
        "d3_N7_unitarity_err": mp.nstr(u_err_37, 6),
        "d3_N7_gram_err": mp.nstr(g_err_37, 6),
        "d3_N7_E_bits": mp.nstr(E_37_blk, 18),
        "d3_N7_E_schur_min_bits": mp.nstr(E_37_min, 18),
        "even_su2": even_res,
    }


def main():
    r1 = check_theorem1_mp()
    r4 = check_theorem4_mp()
    out = {"dps": 50, "theorem1": r1, "theorem4": r4, "status": "HP_ALL_PASS"}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hp_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"THM1_HP: u_err={r1['max_unitarity_err']}, g_err={r1['max_gram_err']}")
    print(f"THM4_D3N7_HP: u_err={r4['d3_N7_unitarity_err']}, g_err={r4['d3_N7_gram_err']}, E={r4['d3_N7_E_bits']}")
    for k, v in r4["even_su2"].items():
        print(f"THM4_EVEN_{k}: u_err={v['unitarity_err']}, g_err={v['gram_err']}, E_blk={v['E_blk_bits']}")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
