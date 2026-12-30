# Erdős Problem #114: Shabat Identities, Chebyshev Lemniscate Asymptotics, and the All-Degree Variance Conjecture

Hand-proved all-degree ($n \ge 2$) results related to Erdős Problem #114 (maximizing the arc length $L(p) = \mathcal{H}^1(\{|p(z)| = 1\})$ of monic complex polynomials) and the Plasma-AI All-Degree Variance Conjecture ($\beta(P) \ge 4/n$ on $\mathcal{K}_n$). The printed Erdős–Herzog–Piranian question was already proved for large $n$ by Tao (2025) and claimed in every degree by T. Zhang (2026); the variance conjecture remains open for general $P \in \mathcal{K}_n$ ($n \ge 3$).

## Main results (all proved by hand in `PROOF.md`)
- **Theorem 1:** For every degree-$n$ Shabat polynomial ($n \ge 2$, critical values in $\{\pm 1\}$), $R \equiv 1$, $Q = 2P - P''(P^2-1)/(P')^2$, and $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$ (and $\mathbb{E}_P[Q] = 0$ for real Shabat polynomials).
- **Theorem 2:** Singularity-free Joukowsky integral for monic Chebyshev polynomials $C_n(z) = T_n(2^{1/n-1}z)$, uniform bounds $2^{-1/n}L_\infty < L(C_n) < L_\infty$ for all $n \ge 2$ with $L_\infty = \frac{16}{\pi}K(1/\sqrt{2}) = \frac{4}{\pi}L(z^2-1)$, and $2^{1/n}L(C_n) = L_\infty + \frac{C_L\log n}{n^2} + O(n^{-2})$.
- **Theorem 3:** $\beta(C_n) > 1$ for every $n \ge 2$, proving the strict variance conjecture $\beta(C_n) > 4/n$ for all $n \ge 4$ (with $n=2$ exact and $n=3$ credited to Plasma AI and re-verified here).
- **Theorem 4:** Exact second-order asymptotic $\beta(C_n) = 1 + \frac{2\log n}{n^2} + O(n^{-2})$ via exact elliptic-integral cancellation.

## Reproduction
Run `sh run_all.sh` (pure Python 3 standard library, runs in under 1 second, writes logs to `logs/`). `verify_all.py` checks exact $\mathbb{Q}[w]$ algebra and Joukowsky quadrature; `verify_independent.py` cross-checks via an independent $z$-plane Aberth–Ehrlich root-finder with positive and negative controls.

## Use of AI
This proof, text, and verification suite were written by Google Gemini in Antigravity at Daniel Seijo's request. Every algebraic identity and numerical check was independently verified by two pure-Python scripts (`verify_all.py` and `verify_independent.py`), and the mathematics has not been reviewed by a human mathematician.
