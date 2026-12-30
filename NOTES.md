# Research and Prior-Art Log for Erdős Problem #114

## 1. Status and Initial Triage (2026-12-30)
- `python3 ops/mm.py 114`: `114 | open for partials | counted partials: 1 | set aside: 0`.
- `python3 ops/status.py 114`: `status: solved | claim: proved | updated 2026-12-22`.
- `problemas.json["cerrados"]`: 114 is NOT in `cerrados`.
- `COUNTED.md` / `python3 -I ops/rev.py bwrakd`: Only 1 counted partial (`bwrakd`, 2026-12-24, `thealex9817`, verdict PARTIAL): numerical checks only ($L(z^n - 1)$ Beta formula for $n \le 6$, one-parameter scan of $z^n - a$ for $n \le 5$, 10 Nelder–Mead cubic runs).
- `FormalConjectures/ErdosProblems/114.lean`: Formalizes `lemniscate`, `lemniscateLength`, `erdos_114`, `variants.large_n` (Tao 2025, arXiv:2512.12455), `variants.two` (Eremenko–Hayman 1999, arXiv:0805.2295), `variants.one`.
- `ops/axget.py 2611.12830 abs`: T. Zhang, *A proof of the Erdős–Herzog–Piranian lemniscate conjecture* (Nov 2026) — claims proof in every degree $n \ge 1$ with equality $p(z) = (z - z_0)^n - e^{i\theta}$ via Möbius variations and computer-assisted estimates in a finite range of degrees.
- `ops/axget.py 2512.12455 abs`: T. Tao, *The maximal length of the Erdős–Herzog–Piranian lemniscate in high degree* (Dec 2025).
- `plasma-ai/erdos` (`wiki/research/erdos_114/_index.md` and `all_degree_variance.md`): Introduces the exact Möbius Green identity and formulates the **All-Degree Variance Conjecture** ($\beta(P) \ge 4/n$ for all $P \in \mathcal{K}_n$, equality iff unicritical). Proved previously only for $n = 2$ (all elements of $\mathcal{K}_2$ are unicritical) and the single antipodal cubic $C_3$ ($\beta(C_3) - 4/3 > 13/147$, eq. (3)). Explicitly notes: "The conjecture ... is unproved in every degree $n \ge 3$."

## 2. Prior-Art Searches (Section 1 & Section 4 Audit)
1. `python3 ops/ghtree.py 114`:
   - `grandchallenge/MATH-PROGRAMME` editorial `0114.md`
   - `plasma-ai/erdos` (`wiki/research/erdos_114/all_degree_variance.md`, `cubic_extremizer_reduction.md`, `quartic_critical_values.md`)
   - `lefttosolve2/open-math-agents` (reductions/proofs for #114)
   - `rjwalters/lean-genius` (`Erdos114Problem.lean`, empty `erdos-114-oq-04/knowledge.md`)
   - None contains Shabat remainder/mean theorems, Chebyshev Joukowsky length bounds $2^{-1/n}L_\infty < L(C_n) < L_\infty$, all-$n$ proof of $\beta(C_n) > 1$, or $\beta(C_n) = 1 + 2\log(n)/n^2 + O(n^{-2})$.
2. `sh ops/ghprior.sh 114`:
   - Found `dumbjack/erdos-114-lemniscate-two-lean` ($n=2$ Lean), `bigdegenenergy/erdos-114-lean`, `Svyable/erdos-114`, `ashishbirr2808/erdos114-lemniscate-stability`, and several unrelated Erdős #114x repos. All three related repos (`Svyable/erdos-114`, `ashishbirr2808/erdos114-lemniscate-stability`, `dumbjack/erdos-114-lemniscate-two-lean`) have only a `main` branch.
3. `python3 -I ops/hexagrep.py 'lemniscate'`:
   - 12 matches (none on Chebyshev lemniscate arc length asymptotics or variance conjecture $\beta(P) \ge 4/n$; closest is `2612.02610` on intersection counts of two lemniscates).
4. `grep -i 'lemniscate|114' ops/nistal.txt`:
   - 8 entries on subunit area / component counts / centroid radius (none on lemniscate length of Chebyshev polynomials or variance $\beta$).
5. `python3 -I ops/prior.py 'Chebyshev lemniscate length' 'Erdős 114 variance'`:
   - DataCite 33 + 6 hits; zero relevant hits (only generic notes and unrelated physics/networks Zenodo entries).
6. `python3 -I ops/dcs.py` (3 queries: `"lemniscate" AND "Chebyshev"`, `"lemniscate" AND "variance"`, `"Erdős" AND "114"`):
   - Found Ali Uyar Zenodo `10.5281/zenodo.24765134` (Lean formalization of large-degree rigidity), Björn Dahlke `10.5281/zenodo.20318611` (cubic EHP inequality), Kenneth Mendoza `10.5281/zenodo.20087919` (computational check $3 \le n \le 14$), Ivan Besevic `10.5281/zenodo.24540795` (Dual Smale). Zero overlap with Shabat $R \equiv 1$/vanishing mean, Chebyshev $L_\infty = \frac{16}{\pi}K(1/\sqrt{2})$ all-$n$ bounds, $\beta(C_n) > 1$, or $\beta(C_n) = 1 + 2\log(n)/n^2 + O(n^{-2})$.
7. `sh ops/ghname.sh 'lemniscate Chebyshev' 'lemniscate variance' 'lemniscate Shabat' 'Eremenko Hayman' 'Fryntov Nazarov' 'Tao lemniscate'`:
   - Only `yooeonwoo/erdos-1042-chebyshev-lean` (Erdős #1042, different problem: component counts on $[-2,2]$), `ivan-fr/dual-smale-global`, and `dumbjack/erdos-114-lemniscate-two-lean` ($n=2$). Zero hits on `lemniscate variance`, `lemniscate Shabat`, `Fryntov Nazarov`, `Tao lemniscate`.
8. `gh api -X GET search/issues` for `lemniscate 114`, `repo:1337isnot1337/solved-conjectures 114`, and `repo:1337isnot1337/solved-conjectures lemniscate`:
   - Confirmed Zhang's `arXiv:2611.12830` Lean formalization is tracked in `open-math-agents` and `We-Solve/research`; zero issues/PRs in `solved-conjectures` cover Chebyshev lemniscate arc length asymptotics or the variance conjecture $\beta(P) \ge 4/n$.
9. Web search for `"Chebyshev" "lemniscate" length "9.442" OR "16/pi" OR "Gamma(1/4)" OR "elliptic"`:
   - Returned standard Bernoulli lemniscate ($2\varpi$) and Eremenko–Hayman upper bound references only; no prior match for $L_\infty = \frac{16}{\pi}K(1/\sqrt{2})$ or $\beta(C_n) = 1 + 2\log(n)/n^2 + O(n^{-2})$.

## 3. Failed Attempts, Technical Corrections, and Doubts
- **Discarded trivial direction:** Studying $L(z^n - a)$ via hypergeometric series ${}_2F_1(\frac{n-1}{2n}, \frac{n-1}{2n}; 1; a^2)$ was discarded immediately as too elementary (2-line calculus).
- **Cubic class $\mathcal{K}_3$:** We derived the exact formula $Q_a(z) = \frac{4}{3}P_a(z) - \frac{2}{3}a^2 z + \frac{2}{3}\sqrt{1 - 4a^6}$ for the full one-parameter family $P_a(z) = z^3 + 3a^2 z - \sqrt{1 - 4a^6}$ ($a \in [0, 2^{-1/3}]$) and verified numerically that $\beta(P_a)$ increases strictly from $4/3$ to $1.526818\dots$; however, proving $\beta(P_a) > 4/3$ analytically without subdivision across all $a \in (0, 2^{-1/3})$ was not pursued once the all-degree Chebyshev + Shabat theorems emerged cleanly.
- **Two-parameter Shabat family $B_{n,k}$:** Verified algebraically ($R \equiv 1$ for all 24 pairs $3 \le n \le 10$) and numerically ($B(4,1), B(5,2), B(6,3)$ have $\mathbb{E}[Q] = 0$ and $\beta > 4/n$), but observed $\beta(B_{n,1}) < 1$ for $n \ge 5$ (scaling like $1.15 \cdot 4/n$ rather than $\to 1$), so proving $\beta(B_{n,k}) > 4/n$ for all $n, k$ requires a sharper method than our $\beta > 1$ lower bound.
- **Double-check on $n = 3$ hand bound:** Our uniform bound $\beta(C_n) > 1$ gives $\beta(C_n) > 1 \ge 4/n$ immediately for all $n \ge 4$ (and exact equality $\beta(C_2) = 2 = 4/2$ at $n = 2$). For $n = 3$, since $1 < 4/3$, we honestly credit Plasma AI (`all_degree_variance.md`, eq. (3)) for the earlier degree-3 proof $\beta(C_3) > 4/3 + 13/147$, while independently confirming $\beta(C_3) \approx 1.5268182932$ to 12 digits via both methods.
- **Factor-of-$n$ audit:** During development, we double-checked the $1/n^2$ scaling in $C_1(n)$ and $C_2(n) = I_2(n)/n$ so that both $n^2 C_1(n) > 1.259$ and $n^2 C_2(n) = nI_2(n) > -0.8285$ are on the exact same scale.
- **Weakest point / open gap:** The variance conjecture for general non-unicritical $P \in \mathcal{K}_n$ ($n \ge 3$) remains open, and $\operatorname{Im}(\mathbb{E}_P[Q]) = 0$ for non-symmetric chiral complex Shabat polynomials ($n \ge 6$) is not proved here (Theorem 1 proves $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$ in full complex generality and $\mathbb{E}_P[Q] = 0$ for reflection-symmetric/real Shabat polynomials).
