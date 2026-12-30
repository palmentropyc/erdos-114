**Note on status:** The printed Erdős–Herzog–Piranian lemniscate conjecture (Problem #114) was proved for large $n$ by Tao (arXiv:2512.12455, 2025) and claimed in every degree $n \ge 1$ by T. Zhang (arXiv:2611.12830, Nov 2026). This submission gives four all-$n$ hand-proved theorems addressing the open **All-Degree Variance Conjecture** (`plasma-ai/erdos`, `all_degree_variance.md`) and sharp Shabat/Chebyshev lemniscate asymptotics.

### Statement
For a monic degree-$n$ ($n \ge 2$) polynomial $P \in \mathbb{C}[z]$ whose finite critical values lie on the unit circle $\mathbf{T}$ ($P \in \mathcal{K}_n$), write Euclidean division $P^2 = P'V + R$ ($\deg R \le n-2$) and set $Q = V'$. On $\Gamma_P = \{|P(z)| = 1\}$ of arc length $L(P)$, let $\mathbb{E}_P[\cdot]$ be normalized arclength expectation and $\beta(P) = \mathbb{E}_P[|Q - \mathbb{E}_P[Q]|^2]$. The All-Degree Variance Conjecture asks whether $\beta(P) \ge 4/n$ for all $n \ge 2$ and all $P \in \mathcal{K}_n$ (equality iff $P$ is unicritical), which via the Möbius Green identity implies $L(P) \le L(z^n - 1)$.

### Known
- $L(p) \le L(z^n - 1)$: proved for $n=2$ (Eremenko–Hayman 1999), locally for all $n$ (Fryntov–Nazarov 2009), for large $n$ (Tao 2025), and claimed for all $n$ (Zhang 2026).
- Variance conjecture $\beta(P) \ge 4/n$: previously proved only for $n=2$ (every $P \in \mathcal{K}_2$ is unicritical, $\beta=2$) and the single degree-3 antipodal cubic $C_3$ (Plasma AI, $\beta(C_3) > 4/3 + 13/147$). No degree $n \ge 4$ or non-unicritical infinite family was settled.
- Prior submission `bwrakd` on #114 checked $L(z^n-1)$ and small-$n$ ($n \le 6$) numerical scans only.

### Result
We prove four theorems completely by hand for **every** integer $n \ge 2$:

1. **Shabat Identity & Vanishing Mean (Theorem 1):** For every monic degree-$n$ Shabat polynomial $P \in \mathbb{C}[z]$ (all finite critical values in $\{\pm 1\}$), $P' \mid (P^2 - 1)$, so $R(z) \equiv 1$, $Q = 2P - P''(P^2 - 1)/(P')^2$, $\beta(P)$ is affine-invariant, and $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$. If $P(cz+b) \in \mathbb{R}[z]$ for some $c \ne 0, b$, then $\mathbb{E}_P[Q] = 0$ identically and $\beta(P) = \mathbb{E}_P[|Q|^2]$.
2. **Chebyshev Parametrization & Uniform Bounds (Theorem 2):** For the monic Chebyshev polynomial $C_n(z) = T_n(2^{1/n-1}z) \in \mathcal{K}_n$, we have $Q_n(z) = C_n(z) + zC_n'(z)/n^2$ and the singularity-free Joukowsky integral
   $$L(C_n) = 8\sqrt{2}\,2^{-1/n}\int_0^{\pi/2}\frac{\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta}}{\sqrt{1+\sin^2(n\theta)}}\,d\theta, \qquad \lambda_n(\theta) = \frac{\operatorname{arsinh}|\sin(n\theta)|}{n}.$$
   Setting $L_\infty := \frac{16}{\pi}K(1/\sqrt{2}) = 4\sqrt{\frac{2}{\pi}}\frac{\Gamma(1/4)}{\Gamma(3/4)} = \frac{4}{\pi}L(z^2 - 1) \approx 9.4427247921$, for **every** $n \ge 2$:
   $$2^{-1/n}L_\infty < L(C_n) < L_\infty, \qquad 2^{1/n}L(C_n) = L_\infty + \frac{C_L\log n}{n^2} + O\!\left(\frac{1}{n^2}\right),$$
   with $C_L = \frac{8\sqrt{2}}{\pi}\int_0^{\pi/2}\frac{(\operatorname{arsinh}\sin\psi)^2}{\sqrt{1+\sin^2\psi}}\,d\psi \approx 1.7833386664$.
3. **All-Degree Variance Conjecture along $\{C_n\}$ (Theorem 3):** For **every** $n \ge 2$, $\beta(C_n) > 1$. Hence for every $n \ge 4$, $\beta(C_n) > 1 \ge 4/n$, proving the strict variance conjecture along the entire Chebyshev family for all $n \ge 4$ (joining exact equality at $n=2$ and Plasma AI's $n=3$ bound).
4. **Exact Second-Order Variance Asymptotic (Theorem 4):** As $n \to \infty$,
   $$\beta(C_n) = 1 + \frac{2\log n}{n^2} + O\!\left(\frac{1}{n^2}\right),$$
   with the exact integer coefficient $2$ arising from an exact cancellation of $K(1/\sqrt{2})$.

### Method
- **Theorem 1:** Critical multiplicities force $P' \mid (P^2 - 1)$. Integrating $2\cos\phi/|P'(z_j(\phi))|$ by parts on $[\delta, \pi-\delta]$ gives boundary terms $O(\delta^{1/(m+1)}) \to 0$ for every critical multiplicity $m \ge 1$, yielding $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$.
- **Theorem 2:** The Joukowsky map $z = 2^{-1/n}(\zeta+\zeta^{-1})$ converts $|C_n|=1$ to $r^n-r^{-n} = 2|\sin(n\theta)|$, cancelling the $|\sin(n\theta)|$ singularity identically. Positive Fourier cosine coefficients of $(1+\sin^2\psi)^{-1/2}$ give $2^{-1/n}L_\infty < L(C_n) < L_\infty$ for all $n \ge 2$, and a 4-line weighted averaging lemma gives the $O(n^{-2})$ error.
- **Theorems 3–4:** Expanding $|Q_n|^2 - 1$ splits $\beta(C_n)-1$ into positive terms $C_1(n), W_2(n)$ and an oscillatory integral $C_2(n) = I_2(n)/n$. An exact double-integral integration by parts proves $nI_2(n) > -2(\sqrt{2}-1) > -0.8285$, while $n^2 C_1(n) > 1.259$ for all $n \ge 2$, giving $\beta(C_n) > 1$. Integrating $2\sin\psi\operatorname{arsinh}(\sin\psi)$ by parts combines the two $\frac{\log n}{n^2}$ integrals into $\int_0^{\pi/2} 2(1+\sin^2\psi)^{-1/2}\,d\psi = \sqrt{2}K(1/\sqrt{2})$, cancelling $K(1/\sqrt{2})$ in $L_\infty$ to leave $2$.

### How to check
Run `sh run_all.sh` (< 1 s, pure Python 3 stdlib, zero `assert`):
- `verify_all.py`: exact $\mathbb{Q}[w]$ division for $T_n$ ($2 \le n \le 20$) and 24 Shabat $B_{n,k}$ ($3 \le n \le 10$); Joukowsky quadrature ($n=2\dots 160$); IBP identity ($10^{-10}$); $C_\beta = 2$ ($10^{-13}$); positive and negative controls.
- `verify_independent.py`: independent $z$-plane Aberth–Ehrlich root-finder and direct complex division, matching Method 1 on $C_2\dots C_8$ to $< 3\times 10^{-12}$, checking $B(4,1), B(5,2), B(6,3)$ and $z^n-1$, and rejecting non-Shabat $C_3(z)+0.3$.

### What is not ours
- Problem #114 itself (EHP58, ErHa99, Fryntov–Nazarov 2009, Tao 2025, Zhang 2026).
- The Möbius Green identity, variance conjecture, and degree-3 proof $\beta(C_3) > 4/3 + 13/147$ (Plasma AI).

### Status
Partial result (all-$n$ hand-proved theorems for Shabat and Chebyshev classes). General $\beta(P) \ge 4/n$ on $\mathcal{K}_n$ ($n \ge 3$) remains open.
