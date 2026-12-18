# Complete All-Dimension Proof of the Mozes-Oppenheim-Reznik Dense Coding Conjecture

**Author:** Lluis Eriksson  
**License:** MIT

Companion verification and formalization repository for:
*Complete All-Dimension Proof of the Mozes-Oppenheim-Reznik Dense Coding Conjecture, Naimark-Complement Rigidity, and Schur-Minimal Boundary Obstructions*.

## Overview of Main Results

1. **Theorem 1 (Unconditional Proof of Conjecture M):** For every local dimension $d \ge 2$ and every $j \in \{2, \dots, d\}$ ($K = d + j$), explicit closed-form local unitaries $U_a = D^a W_{d,j} \Phi_a \in U(d)$ achieve deterministic dense coding on $|\psi_{d, d+j}\rangle = \sqrt{d/(d+j)}|00\rangle + \sqrt{j/(d+j)}|11\rangle$, which uniquely minimizes every strictly Schur-concave entanglement measure (including von Neumann, Rényi-$\alpha$ for $\alpha \in (0, \infty)$, and Tsallis-$q$ for $q > 0, q \neq 1$) over all local CPTP encodings.
2. **Theorem 2 (CPTP-to-Unitary Boundary Collapse):** Self-contained 4-line proof of the general-CPTP WCSG bound $\lambda_0 \le d/N$ and proof that every deterministic $N$-message CPTP encoding on any state with $\lambda_0 = d/N$ produces pure encoded states and acts identically on the resource state to local unitaries.
3. **Theorem 3 (Naimark-Complement Rigidity and Master Trace-Obstruction Law):** Exact tight-frame / Naimark-complement characterization of all unitary encodings on the Schur-minimal boundary state $|\psi_{d, N}^{\min}\rangle$ ($N = qd + r$) and proof of the universal necessary inequality $(d - q)r \ge d$ (all $1 \le q, r \le d - 1$, all CPTP encodings), unifying $r = 1$ ($N = qd + 1$), the full top band $q = d - 1$, and an infinite intermediate obstruction zone beginning at $(d, N) = (5, 17)$.
4. **Theorem 4 (Unistochastic Shift-Fourier Criterion and Multi-Block Constructions):** Exact bucket-balance equivalence for $U_a = D_a W \Phi_a$ and closed-form multi-block realizations of $|\psi_{d, qd+r}^{\min}\rangle$ for $r = 0$, $1 \le q \le \min(r - 1, d - r)$ ($2 \le r \le d - 2$), and $(q, r) = (2, 2)$ ($d \ge 4$).
5. **Theorem 5 (Boundary-Saturation vs. Schur-Minimality Separation):** Explicit $\lambda_0 = d/N$ constructions inside $(d - q)r < d$ for every even $d = 2k \ge 4$ at $N = kM$ ($4 \le M \le 4k$, including $N = d^2 - d/2$) via real harmonic $SU(2)$-block Naimark frames, and at $(d, N) = (3, 7)$ via an explicit radical unitary over $\mathbb{Q}(\sqrt{2}, \sqrt{3}, i)$.

## Verification Layer Coverage

| Layer | Artifact | Scope Verified |
| :--- | :--- | :--- |
| Layer 1 | `verify/verify_zero_float.py` | AST `(0, 0, 0)` zero-float exact rational, cyclotomic, and SymPy radical certificates (66 Conjecture M pairs, 583-entry atlas, 62+7 multi-block cases, 65 even-$d$ $SU(2)$ pairs, exact $W_{3,7}$). |
| Layer 2 | `verify/hp_check.py` | 50-digit `mpmath` (`HP_ALL_PASS`) explicit complex matrix construction and residuals $\le 5.62 \times 10^{-50}$; all decimal entropies in Tables 1 and 2. |
| Layer 3 | `tests/test_all.py` | `pytest -v -W error` (10/10 pass, including 4 adversarial negative controls). |
| Layer 4 | `lean/MozesDenseCoding.lean` | Pure-Init Lean 4.36.0 (`-DwarningAsError=true`, 0 `sorry`/`admit`/`native_decide`, 12/12 theorems strictly $\subseteq \{\texttt{propext}, \texttt{Quot.sound}\}$ via `AuditAxioms.lean`). |
| Layer 5 | `paper/main.tex`, `verify/check_tex_parity.py` | Publication PDF (zero warnings) with automated table and count parity against JSON certificates. |

## Reproduction Commands

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
pytest -v -W error tests/test_all.py
cd lean && lake build && lake env lean AuditAxioms.lean && cd ..
python verify/make_figures.py
python verify/check_tex_parity.py
```
