# All-Dimension Proof of the Mozes-Oppenheim-Reznik Dense Coding Conjecture

**Author:** Lluis Eriksson  
**License:** MIT

Companion verification and formalization repository for:
*All-Dimension Proof of the Mozes-Oppenheim-Reznik Dense Coding Conjecture, Naimark-Complement Rigidity, and Schur-Minimal Boundary Obstructions*.

## Overview of Main Results

1. **Theorem 1 (WCSG Bound and CPTP-to-Unitary Boundary Collapse):** Self-contained four-line proof of the general-CPTP WCSG bound $\lambda_0 \le d/N$ and proof that every deterministic $N$-message CPTP encoding on any state with $\lambda_0 = d/N$ produces pure encoded states and acts identically on the resource state to local unitaries (recovering Beran and Cohen, PRA 79, 032307, 2009, Thm. 4).
2. **Theorem 2 (All-Dimension Proof of Conjecture M):** For every local dimension $d \ge 2$ and every $j \in \{2, \dots, d\}$ ($K = d + j$), explicit closed-form local unitaries $U_a = D^a W_{d,j} \Phi_a \in U(d)$ achieve deterministic dense coding on $|\psi_{d, d+j}\rangle = \sqrt{d/(d+j)}|00\rangle + \sqrt{j/(d+j)}|11\rangle$, which uniquely minimizes every strictly Schur-concave entanglement measure (including von Neumann, Renyi-$\alpha$ for $\alpha \in (0, \infty)$, and Tsallis-$q$ for $q > 0, q \neq 1$) over all local CPTP encodings.
3. **Theorem 3 (Naimark-Complement Rigidity and General Trace-Obstruction Law):** Exact tight-frame / Naimark-complement characterization of all unitary encodings on the Schur-minimal boundary state $|\psi_{d, N}^{\min}\rangle$ ($N = qd + r$) and proof of the universal necessary inequality $(d - q)r \ge d$ for every pure state with $\lambda_0 = \dots = \lambda_{q-1} = d/N$ ($1 \le q, r \le d - 1$, all CPTP encodings), defining the positive-remainder obstruction zone $\mathcal{O}_d = \{(q, r) : 1 \le q, r \le d - 1, (d - q)r < d\}$. This recovers the $r = 1$ obstructions of Bourdon et al. (Prop. II.3) and Beran and Cohen (Thm. 1) in full generality, rules out the top band $q = d - 1$, and identifies an infinite intermediate obstruction family beginning at $(d, N) = (5, 17)$.
4. **Theorem 4 (Unistochastic Shift-Fourier Criterion and Multi-Block Realizations):** Exact bucket-balance equivalence for $U_a = D_a W \Phi_a$ and explicit realizations of $|\psi_{d, qd+r}^{\min}\rangle$ for $r = 0$ (full DFT), $1 \le q \le \min(r - 1, d - r)$ ($2 \le r \le d - 2$), and $(q, r) = (2, 2)$ ($d \ge 4$).
5. **Theorem 5 (Boundary Saturation and Separation Inside $\mathcal{O}_d$):** Explicit $\lambda_0 = d/N$ constructions for every even $d = 2k \ge 4$ at $N = kM$ ($4 \le M \le 4k$) via real harmonic $SU(2)$-block Naimark frames (giving separation witnesses inside $\mathcal{O}_d$ precisely at $M = 4k - 1$, $N = d^2 - d/2$), together with an odd-dimension separation witness at $(d, N) = (3, 7) \in \mathcal{O}_3$ via an explicit radical unitary over $\mathbb{Q}(\sqrt{2}, \sqrt{3}, i)$.

## Supplementary Verification Layer Coverage

All five theorems are proved analytically in full in `paper/main.tex`. The repository supplies four supplementary verification layers (plus Layer 5 for figure generation, table parity, and PDF build):

| Layer | Artifact | Scope Checked |
| :--- | :--- | :--- |
| Layer 1 | `verify/verify_zero_float.py` | AST `(0, 0, 0)` zero-float exact rational, cyclic-polynomial, and SymPy radical checks (15 SymPy + 66 cyclic Conjecture M pairs, 583-entry partial atlas, 62+7 multi-block cases, 65 even-$d$ $SU(2)$ pairs, exact $W_{3,7}$). |
| Layer 2 | `verify/hp_check.py` | 50-digit `mpmath` (`HP_ALL_PASS`, max-entry norm) explicit complex matrix construction and residuals $\le 5.62 \times 10^{-50}$; all decimal entropies in Tables 1 and 2. |
| Layer 3 | `tests/test_all.py` | `pytest -v -W error` (10/10 pass: 6 positive verification tests, 3 adversarial negative/sanity controls, 1 positive operator-inequality consistency check). |
| Layer 4 | `lean/MozesDenseCoding.lean` | Pure-Init Lean 4.36.0 (`-DwarningAsError=true` in `lean/lakefile.lean`, 0 `sorry`/`admit`/`native_decide`, 12/12 integer/rational arithmetic, majorization, and bucket-cover theorems strictly $\subseteq \{\texttt{propext}, \texttt{Quot.sound}\}$ via `AuditAxioms.lean`). |
| Layer 5 | `paper/main.tex`, `verify/make_figures.py`, `verify/check_tex_parity.py` | Publication PDF (zero warnings) with automated table and count parity against JSON certificates. |

## Reproduction Commands

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
pytest -v -W error tests/test_all.py
cd lean && lake build && lake env lean AuditAxioms.lean && cd ..
python verify/make_figures.py
python verify/check_tex_parity.py
cd paper && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex
```
