# Erdős Problem #114: Shabat Identities, Sharp Chebyshev Lemniscate Asymptotics, and an All-Degree Proof of the Variance Conjecture along the Chebyshev Family

## 1. Statement and Context

**Erdős Problem #114** (Erdős, Herzog, and Piranian [EHP58]) asks: if $p(z) \in \mathbb{C}[z]$ is a monic polynomial of degree $n \ge 1$, is the arc length
$$L(p) := \mathcal{H}^1\!\big(\Gamma_p\big), \qquad \Gamma_p := \{z \in \mathbb{C} : |p(z)| = 1\},$$
maximized when $p(z) = z^n - 1$?

**Status of the printed question (what is not ours):**
- $n = 1$ is trivial ($L(z - a) = 2\pi$).
- $n = 2$ was proved by Eremenko and Hayman [ErHa99] (arXiv:0805.2295).
- Local maximality of $z^n - 1$ for all $n$ was proved by Fryntov and Nazarov (2009).
- Global maximality of $z^n - 1$ for all sufficiently large $n$ was proved by Tao [Ta25] (arXiv:2512.12455).
- A complete proof in every degree $n \ge 1$ with equality characterization $p(z) = (z - z_0)^n - e^{i\theta}$ was posted by T. Zhang [Zh26] (arXiv:2611.12830, November 2026), using Möbius variations of critical values and computer-assisted estimates in a finite range of degrees.

**The open variance conjecture studied here:**
In the Möbius-variation framework for Problem #114 documented by Plasma AI (`plasma-ai/erdos`, `wiki/research/erdos_114/all_degree_variance.md`), let $\mathcal{K}_n$ denote the class of centered monic polynomials $P \in \mathbb{C}[z]$ of degree $n \ge 2$ whose finite critical values all lie on the unit circle $\mathbf{T} = \{w \in \mathbb{C} : |w| = 1\}$ (since $L(P)$ and $\beta(P)$ are translation-invariant, centering is a normalization convention and holds automatically for $C_n$). Given any polynomial $P \in \mathbb{C}[z]$ of degree $n \ge 2$, write Euclidean polynomial division
$$P(z)^2 = P'(z) V(z) + R(z), \qquad \deg R \le n - 2,$$
and set $Q(z) := V'(z)$. Let $\mathbb{E}_P[f] := L(P)^{-1} \int_{\Gamma_P} f(z)\,|dz|$ denote normalized arclength expectation on $\Gamma_P$, and define the arclength variance
$$\beta(P) := \mathbb{E}_P\!\Big[\big|Q - \mathbb{E}_P[Q]\big|^2\Big].$$
Along the Möbius family $p_\tau \in \mathcal{K}_n$ ($\tau \in \mathbb{D}$, $p_0 = P$) moving critical values by $v \mapsto (v - \bar\tau)/(1 - \tau v)$, the Green identity
$$\log \frac{L(P)}{L(z^n - 1)} = \frac{1}{2\pi} \int_{\mathbb{D}} \log\frac{1}{|\tau|}\,\frac{4/n - \beta(p_\tau)}{(1 - |\tau|^2)^2}\,dA(\tau)$$
shows that $\beta(P) \ge 4/n$ on $\mathcal{K}_n$ is strictly stronger than the lemniscate length bound $L(P) \le L(z^n - 1)$. The **All-Degree Variance Conjecture** (Plasma AI, `all_degree_variance.md`) asserts that for every $n \ge 2$ and every $P \in \mathcal{K}_n$, $\beta(P) \ge 4/n$, with equality if and only if $P$ is unicritical (where $\beta(z^n - 1) = 4/n$). Prior to this note, the conjecture was proved only at $n = 2$ (where every element of $\mathcal{K}_2$ is unicritical) and at the single degree-3 antipodal cubic $C_3$, leaving every degree $n \ge 3$ open in general and leaving no infinite family of non-unicritical polynomials settled across all degrees.

---

## 2. Main Results (All Proved by Hand for Every $n \ge 2$)

All four theorems below are proved completely by hand, without computer assistance. The accompanying Python scripts independently confirm the algebraic identities in exact rational arithmetic and cross-check every numerical integral and asymptotic constant by two unrelated methods.

### Theorem 1 (Shabat Remainder, Derivative Formula, and Vanishing Mean)
Let $P \in \mathbb{C}[z]$ be any monic polynomial of degree $n \ge 2$ whose finite critical values all lie in $\{+1, -1\}$ (a normalized *Shabat* polynomial; up to domain/value rotation $z \mapsto e^{i\alpha/n}z, P \mapsto e^{-i\alpha}P$, which preserves monicity and $\beta(P)$, this encompasses every $P \in \mathcal{K}_n$ with antipodal critical values). Then:
1. $P'(z)$ divides $P(z)^2 - 1$ in $\mathbb{C}[z]$. Consequently, in $P^2 = P'V + R$ ($\deg R \le n - 2$),
   $$R(z) \equiv 1, \qquad V(z) = \frac{P(z)^2 - 1}{P'(z)}, \qquad Q(z) = V'(z) = 2P(z) - \frac{P''(z)\big(P(z)^2 - 1\big)}{P'(z)^2}.$$
2. For any affine rescaling $\tilde{P}(z) = P(cz + b)$ with $c \in \mathbb{C}^\times$, $b \in \mathbb{C}$, the corresponding quotient derivative satisfies $\tilde{Q}(z) = Q(cz + b)$, and hence $\mathbb{E}_{\tilde{P}}[\tilde{Q}] = \mathbb{E}_P[Q]$ and $\beta(\tilde{P}) = \beta(P)$.
3. For every Shabat polynomial $P \in \mathbb{C}[z]$ of degree $n \ge 2$,
   $$\operatorname{Re}\!\big(\mathbb{E}_P[Q]\big) = 0.$$
   If in addition $P$ is affine-equivalent to a real polynomial (i.e., $P(cz+b) \in \mathbb{R}[z]$ for some $c \in \mathbb{C}^\times, b \in \mathbb{C}$, equivalently $P(\sigma(z)) = \overline{P(z)}$ for an antiholomorphic reflection $\sigma$), then $\mathbb{E}_P[Q] = 0$ identically, and therefore $\beta(P) = \mathbb{E}_P[|Q|^2]$.

### Theorem 2 (Singularity-Free Parametrization, Uniform Bounds, and Sharp Asymptotics of Chebyshev Lemniscates)
For each integer $n \ge 2$, let $C_n(z) := T_n(2^{1/n - 1} z) \in \mathcal{K}_n$ be the monic scaled Chebyshev polynomial of degree $n$ (whose $n-1$ critical values are all $\pm 1 \in \mathbf{T}$). Define
$$\lambda_n(\theta) := \frac{\operatorname{arsinh}|\sin(n\theta)|}{n}, \qquad r_n(\theta) := e^{\lambda_n(\theta)} = \Big(|\sin(n\theta)| + \sqrt{1 + \sin^2(n\theta)}\Big)^{1/n},$$
and let
$$L_\infty := \frac{16}{\pi}\,K\!\left(\frac{1}{\sqrt{2}}\right) = 4\sqrt{\frac{2}{\pi}}\,\frac{\Gamma(1/4)}{\Gamma(3/4)} = \frac{4}{\pi}\,L(z^2 - 1) \approx 9.4427247921\dots,$$
where $K(k) = \int_0^{\pi/2} (1 - k^2\sin^2 t)^{-1/2}\,dt$ is the complete elliptic integral of the first kind. Then for every $n \ge 2$:
1. $V_n(z) = n^{-2}(z^2 - 4^{1 - 1/n}) C_n'(z)$ and $Q_n(z) = C_n(z) + \dfrac{z C_n'(z)}{n^2}$.
2. The Joukowsky map $z = 2^{-1/n}(\zeta + \zeta^{-1})$ maps $\zeta(\theta) = r_n(\theta)e^{i\theta}$ ($\theta \in [0, 2\pi]$) onto $\Gamma_{C_n}$ (bijectively outside the finite set $\theta \in \frac{\pi}{n}\mathbb{Z}$) with smooth, singularity-free arclength element
   $$L(C_n) = 2^{3/2 - 1/n}\int_0^{2\pi} \frac{\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta}}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta = 8\sqrt{2}\,2^{-1/n}\int_0^{\pi/2} \frac{\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta}}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta.$$
3. *(Uniform all-$n$ two-sided bounds)* For every integer $n \ge 2$,
   $$2^{-1/n}\,L_\infty < L(C_n) < L_\infty.$$
   In particular, $L(C_n) \to L_\infty$ as $n \to \infty$, and $L(C_n) < 9.45$ is uniformly bounded for all $n$, in contrast to the linear growth $L(z^n - 1) = 2n + O(1)$.
4. *(Sharp second-order asymptotic)* As $n \to \infty$,
   $$2^{1/n} L(C_n) = L_\infty + \frac{C_L \log n}{n^2} + O\!\left(\frac{1}{n^2}\right), \qquad C_L := \frac{8\sqrt{2}}{\pi}\int_0^{\pi/2} \frac{(\operatorname{arsinh}\sin\psi)^2}{\sqrt{1 + \sin^2\psi}}\,d\psi \approx 1.7833386664.$$

### Theorem 3 (Proof of the All-Degree Variance Conjecture for the Chebyshev Family)
For every integer $n \ge 2$, the monic Chebyshev polynomial $C_n \in \mathcal{K}_n$ satisfies
$$\beta(C_n) > 1.$$
Consequently:
- For every $n \ge 4$, $\beta(C_n) > 1 \ge \dfrac{4}{n}$, proving the strict Plasma-AI All-Degree Variance Conjecture along the entire infinite family $\{C_n : n \ge 4\}$ by hand.
- At $n = 2$, $C_2(z) = z^2 - 1$ is unicritical with exact equality $\beta(C_2) = 2 = 4/2$.
- At $n = 3$, $\beta(C_3) > 4/3$ was previously proved by Plasma AI (`all_degree_variance.md`, equation (3): $\beta(C_3) - 4/3 > 13/147$) and is independently confirmed here ($\beta(C_3) \approx 1.5268182932$). Thus the strict variance conjecture holds for every non-unicritical Chebyshev polynomial $C_n$ ($n \ge 3$).

### Theorem 4 (Exact Second-Order Asymptotics of $\beta(C_n)$ with Exact Integer Constant $2$)
As $n \to \infty$,
$$\beta(C_n) = 1 + \frac{2\log n}{n^2} + O\!\left(\frac{1}{n^2}\right).$$
In particular, the elliptic integral $K(1/\sqrt{2})$ in $L_\infty$ cancels identically with the sum of the two leading $\frac{\log n}{n^2}$ integrals, leaving the exact integer coefficient $2$.

---

## 3. Complete Proofs

### 3.1. Proof of Theorem 1

**Part 1.** Let $z_0 \in \mathbb{C}$ be any root of $P'(z)$, say of multiplicity $m \ge 1$ in $P'$. Then $P(z) - P(z_0)$ vanishes to order $m + 1$ at $z_0$. By hypothesis $P(z_0) \in \{+1, -1\}$, so $P(z) - P(z_0)$ divides $P(z)^2 - 1 = (P(z) - 1)(P(z) + 1)$. Hence $(z - z_0)^{m+1}$, and in particular $(z - z_0)^m$, divides $P(z)^2 - 1$. Since this holds for every root of $P'$, we conclude that $P'$ divides $P^2 - 1$ in $\mathbb{C}[z]$. Writing $V(z) := (P(z)^2 - 1)/P'(z) \in \mathbb{C}[z]$, we have $P^2 = P'V + 1$ with $\deg(1) = 0 \le n - 2$ (as $n \ge 2$). By uniqueness of Euclidean division, $R(z) \equiv 1$. Differentiating $P^2 - 1 = P'V$ yields $2PP' = P''V + P'V'$, whence
$$Q(z) = V'(z) = 2P(z) - \frac{P''(z)V(z)}{P'(z)} = 2P(z) - \frac{P''(z)\big(P(z)^2 - 1\big)}{P'(z)^2}.$$

**Part 2.** Let $\tilde{P}(z) = P(cz + b)$ with $c \ne 0$. Then $\tilde{P}'(z) = c\,P'(cz + b)$, so $\tilde{P}(z)^2 = \tilde{P}'(z)\cdot c^{-1}V(cz + b) + R(cz + b)$ with $\deg R(cz + b) \le n - 2$. By uniqueness of division, $\tilde{V}(z) = c^{-1}V(cz + b)$, and differentiating gives $\tilde{Q}(z) = \tilde{V}'(z) = V'(cz + b) = Q(cz + b)$. The map $z \mapsto cz + b$ is a bijection from $\Gamma_{\tilde{P}}$ onto $\Gamma_P$ that scales arclength uniformly by $|c|$; hence the normalized arclength expectations $\mathbb{E}_{\tilde{P}}[\tilde{Q}]$ and $\beta(\tilde{P})$ are unchanged.

**Part 3.** Since all finite critical values of $P$ lie in $\{+1, -1\}$, the open intervals $(0, \pi)$ and $(\pi, 2\pi)$ contain no critical angles of $P$. Over each open interval $I \in \{(0, \pi), (\pi, 2\pi)\}$, the preimage $P^{-1}(e^{i\phi})$ consists of $n$ disjoint real-analytic branches $z_1(\phi), \dots, z_n(\phi)$ with $P'(z_j(\phi)) \ne 0$. Differentiating $P(z_j(\phi)) = e^{i\phi}$ gives
$$z_j'(\phi) = \frac{i e^{i\phi}}{P'(z_j(\phi))}, \qquad ds = |z_j'(\phi)|\,d\phi = \frac{d\phi}{|P'(z_j(\phi))|}.$$
On each branch we compute
$$\frac{d}{d\phi}\!\left(\frac{1}{|P'(z_j(\phi))|}\right) = -\frac{1}{|P'(z_j(\phi))|}\,\operatorname{Re}\!\left(\frac{P''(z_j(\phi))}{P'(z_j(\phi))}\,z_j'(\phi)\right) = -\frac{1}{|P'(z_j(\phi))|}\,\operatorname{Re}\!\left(\frac{i e^{i\phi} P''(z_j(\phi))}{P'(z_j(\phi))^2}\right).$$
For any sufficiently small $\delta > 0$, integrating by parts on $[\delta, \pi - \delta]$ gives
$$\int_\delta^{\pi - \delta} \frac{2\cos\phi}{|P'(z_j(\phi))|}\,d\phi = \left[\frac{2\sin\phi}{|P'(z_j(\phi))|}\right]_\delta^{\pi - \delta} + \int_\delta^{\pi - \delta} \operatorname{Re}\!\left(\frac{2i\sin\phi\,e^{i\phi} P''(z_j(\phi))}{P'(z_j(\phi))^2}\right)\frac{d\phi}{|P'(z_j(\phi))|}.$$
Observe that $2\cos\phi = \operatorname{Re}(2e^{i\phi}) = \operatorname{Re}(2P(z_j))$ and $2i\sin\phi\,e^{i\phi} = e^{2i\phi} - 1 = P(z_j)^2 - 1$. Rearranging therefore gives
$$\int_\delta^{\pi - \delta} \operatorname{Re}\!\big(Q(z_j(\phi))\big)\,\frac{d\phi}{|P'(z_j(\phi))|} = \left[\frac{2\sin\phi}{|P'(z_j(\phi))|}\right]_\delta^{\pi - \delta}.$$
We examine the boundary term as $\phi \to 0^+$ (the limit $\phi \to \pi^-$ is identical). As $\phi \to 0^+$, the branch $z_j(\phi)$ converges to a root $z_0$ of $P(z) = 1$.
- If $P'(z_0) \ne 0$, then $|2\sin\phi / P'(z_j(\phi))| = O(\delta) \to 0$.
- If $z_0$ is a critical point of multiplicity $m \ge 1$ in $P'$, then $P(z) - 1 = c(z - z_0)^{m+1}(1 + o(1))$ with $c \ne 0$, and $P'(z) = (m+1)c(z - z_0)^m(1 + o(1))$. Since $|P(z_j(\phi)) - 1| = |e^{i\phi} - 1| = \delta + O(\delta^2)$, we have $|z_j(\phi) - z_0| \sim (\delta/|c|)^{1/(m+1)}$ and $|P'(z_j(\phi))| \sim (m+1)|c|^{1/(m+1)}\delta^{m/(m+1)}$. Hence
$$\left|\frac{2\sin\phi}{P'(z_j(\phi))}\right| = O\!\left(\delta^{1 - \frac{m}{m+1}}\right) = O\!\left(\delta^{\frac{1}{m+1}}\right) \xrightarrow{\ \delta \to 0^+\ } 0.$$
Moreover, since $Q$ is a polynomial (hence bounded on the compact set $\Gamma_P$) and $|P'(z_j(\phi))|^{-1} = O(\delta^{-m/(m+1)})$ is integrable near $0$ and $\pi$, dominated convergence lets us pass to $\delta \to 0^+$ on $(0, \pi)$ and similarly on $(\pi, 2\pi)$. Summing over all $n$ branches and both intervals (and noting that the finite set of critical points has $\mathcal{H}^1$-measure zero) gives $\int_{\Gamma_P} \operatorname{Re}(Q)\,|dz| = 0$, i.e., $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$.

Finally, if $P(cz + b) \in \mathbb{R}[z]$ for some $c \in \mathbb{C}^\times, b \in \mathbb{C}$, then Part 2 reduces to the case $P \in \mathbb{R}[z]$ (note that a color-swapping reflection $P(\sigma(z)) = -\overline{P(z)}$ yields $Q(\sigma(z)) = -\overline{Q(z)}$ and only forces $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$). When $P \in \mathbb{R}[z]$, we have $P(\bar{z}) = \overline{P(z)}$ and $Q(\bar{z}) = \overline{Q(z)}$, while complex conjugation preserves $\Gamma_P$ and its arclength measure. Hence $\mathbb{E}_P[Q] = \overline{\mathbb{E}_P[Q]} \in \mathbb{R}$, so $\operatorname{Im}(\mathbb{E}_P[Q]) = 0$ and $\mathbb{E}_P[Q] = 0$ identically. $\square$

---

### 3.2. Proof of Theorem 2

**Part 1.** The Chebyshev polynomial $T_n(w)$ satisfies the classical algebraic identity $T_n(w)^2 - 1 = \frac{w^2 - 1}{n^2} T_n'(w)^2$ and the Chebyshev differential equation $(w^2 - 1)T_n''(w) + w T_n'(w) = n^2 T_n(w)$. Setting $c = 2^{1/n - 1}$ and $w = cz$ gives $C_n(z) = T_n(cz)$ (which is monic because $T_n$ has leading coefficient $2^{n-1}$ and $2^{n-1}c^n = 1$). Substituting $w = cz$ yields
$$C_n(z)^2 - 1 = \frac{z^2 - c^{-2}}{n^2}\,C_n'(z)^2,$$
so by Theorem 1(1), $V_n(z) = n^{-2}(z^2 - 4^{1 - 1/n})C_n'(z)$. Differentiating and applying the rescaled Chebyshev differential equation $(z^2 - c^{-2})C_n''(z) + z C_n'(z) = n^2 C_n(z)$ gives
$$Q_n(z) = V_n'(z) = \frac{1}{n^2}\Big[(z^2 - c^{-2})C_n''(z) + 2z C_n'(z)\Big] = C_n(z) + \frac{z C_n'(z)}{n^2}.$$

**Part 2.** Write $w = c z = \frac{1}{2}(\zeta + \zeta^{-1})$ with $|\zeta| \ge 1$, so $z = 2^{-1/n}(\zeta + \zeta^{-1})$. Since $T_n(\frac{1}{2}(\zeta + \zeta^{-1})) = \frac{1}{2}(\zeta^n + \zeta^{-n})$, the lemniscate condition $|C_n(z)| = 1$ becomes $|\zeta^n + \zeta^{-n}| = 2$. Writing $\zeta = r e^{i\theta}$ ($r \ge 1$, $\theta \in [0, 2\pi]$) and $\psi := n\theta$,
$$4 = |r^n e^{i\psi} + r^{-n} e^{-i\psi}|^2 = r^{2n} + r^{-2n} + 2\cos(2\psi) = (r^n - r^{-n})^2 + 4\cos^2\psi,$$
so $(r^n - r^{-n})^2 = 4\sin^2\psi$. Since $r \ge 1$, $r^n - r^{-n} \ge 0$, which forces
$$r^n - r^{-n} = 2|\sin\psi| \iff \sinh(n\log r) = |\sin\psi| \iff \log r = \frac{\operatorname{arsinh}|\sin(n\theta)|}{n} = \lambda_n(\theta).$$
Thus $r = r_n(\theta) = e^{\lambda_n(\theta)} = (|\sin\psi| + \sqrt{1 + \sin^2\psi})^{1/n}$ and $\cosh(n\lambda_n) = \sqrt{1 + \sin^2\psi}$. Whenever $\sin(n\theta) \ne 0$, we have $r_n(\theta) > 1$; since the Joukowsky map $\zeta \mapsto \frac{1}{2}(\zeta + \zeta^{-1})$ is injective on $\{|\zeta| > 1\}$ and $|T_n(w)| < 1$ on $(-1, 1)$ except at the $n - 1$ critical points $w = \cos(k\pi/n)$, the map $\theta \mapsto z(\theta) = 2^{-1/n}(r_n(\theta)e^{i\theta} + r_n(\theta)^{-1}e^{-i\theta})$ is a bijection from $[0, 2\pi] \setminus \frac{\pi}{n}\mathbb{Z}$ onto $\Gamma_{C_n}$ minus its finite critical/endpoint set.

To compute the arclength element $ds = d\phi / |C_n'(z)|$, note first that
$$C_n(z) = \frac{1}{2}(\zeta^n + \zeta^{-n}) = \cosh(n\lambda_n)\cos\psi + i\sinh(n\lambda_n)\sin\psi = \sqrt{1 + \sin^2\psi}\,\cos\psi + i|\sin\psi|\sin\psi.$$
Writing $C_n(z) = e^{i\phi}$, on every open interval $\psi \in (k\pi, (k+1)\pi)$ we have $\sin\phi = (-1)^k \sin^2\psi$ and $\cos\phi = \sqrt{1+\sin^2\psi}\cos\psi$. Differentiating $\sin\phi = (-1)^k\sin^2\psi$ gives $\cos\phi\,d\phi = (-1)^k 2\sin\psi\cos\psi\,d\psi = 2|\sin\psi|\cos\psi\,d\psi$, whence
$$\frac{d\phi}{d\psi} = \frac{2|\sin\psi|}{\sqrt{1 + \sin^2\psi}} > 0 \quad \text{for } \psi \notin \pi\mathbb{Z}.$$
Next, differentiating $T_n(\frac{1}{2}(\zeta + \zeta^{-1})) = \frac{1}{2}(\zeta^n + \zeta^{-n})$ with respect to $\zeta$ gives $T_n'(w) = n(\zeta^n - \zeta^{-n})/(\zeta - \zeta^{-1})$, so
$$|C_n'(z)| = 2^{1/n - 1} n\,\frac{|\zeta^n - \zeta^{-n}|}{|\zeta - \zeta^{-1}|}.$$
On $\Gamma_{C_n}$, $r^{2n} + r^{-2n} = 4 - 2\cos(2\psi)$, so
$$|\zeta^n - \zeta^{-n}|^2 = r^{2n} + r^{-2n} - 2\cos(2\psi) = 4 - 4\cos(2\psi) = 8\sin^2\psi \implies |\zeta^n - \zeta^{-n}| = 2\sqrt{2}\,|\sin\psi|.$$
Meanwhile $|\zeta - \zeta^{-1}| = 2\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta}$. Combining $d\phi = \frac{2|\sin\psi|}{\sqrt{1+\sin^2\psi}}\,n\,d\theta$ with $|C_n'(z)|$ cancels the $|\sin\psi|$ and $n$ factors identically:
$$ds = \frac{d\phi}{|C_n'(z)|} = \frac{2|\sin\psi|\,n\,d\theta}{\sqrt{1+\sin^2\psi}}\cdot \frac{2\sqrt{\sinh^2\lambda_n + \sin^2\theta}}{2^{1/n - 1} n \cdot 2\sqrt{2}\,|\sin\psi|} = 2^{3/2 - 1/n}\,\frac{\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta}}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta.$$
The integrand is invariant under $\theta \mapsto -\theta$ and $\theta \mapsto \pi - \theta$, so $\int_0^{2\pi} = 4\int_0^{\pi/2}$, giving the stated formula for $L(C_n)$.

**Part 3 (Uniform bounds $2^{-1/n}L_\infty < L(C_n) < L_\infty$ for all $n \ge 2$).**
Write $2^{1/n} L(C_n) = A_n + \Delta_L(n)$, where
$$A_n := 8\sqrt{2}\int_0^{\pi/2} \frac{\sin\theta}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta, \qquad \Delta_L(n) := 8\sqrt{2}\int_0^{\pi/2} \frac{\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta} - \sin\theta}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta.$$
Consider the $\pi$-periodic even function $f(\psi) := (1 + \sin^2\psi)^{-1/2} = \sqrt{2/3}\,(1 - \frac{1}{3}\cos 2\psi)^{-1/2}$. Expanding by the binomial series gives
$$f(\psi) = \sqrt{\frac{2}{3}}\sum_{j=0}^{\infty} \frac{(2j)!}{4^j(j!)^2}\,3^{-j}\cos^j(2\psi).$$
Since the series converges uniformly and every power $\cos^j(2\psi)$ has nonnegative Fourier cosine coefficients (with positive leading coefficient $2^{1-j}$ for $j \ge 1$), the Fourier cosine expansion
$$f(\psi) = a_0 + \sum_{k=1}^{\infty} a_k \cos(2k\psi)$$
has strictly positive coefficients $a_k > 0$ for all $k \ge 1$, and satisfies $\sum_{k=1}^{\infty} a_k = f(0) - a_0 = 1 - a_0$. Its constant term is
$$a_0 = \frac{2}{\pi}\int_0^{\pi/2} \frac{d\psi}{\sqrt{1 + \sin^2\psi}} = \frac{2}{\pi}\int_0^{\pi/2} \frac{d\varphi}{\sqrt{2 - \sin^2\varphi}} = \frac{\sqrt{2}}{\pi}\,K\!\left(\frac{1}{\sqrt{2}}\right),$$
where $\varphi = \pi/2 - \psi$. On $[0, \pi/2]$, $\int_0^{\pi/2} \sin\theta\,d\theta = 1$ and $\int_0^{\pi/2} \sin\theta\cos(2kn\theta)\,d\theta = -\frac{1}{4k^2n^2 - 1}$ for every integer $kn \ge 1$. Integrating term-by-term yields
$$A_n = 8\sqrt{2}\,a_0 - 8\sqrt{2}\sum_{k=1}^{\infty} \frac{a_k}{4k^2n^2 - 1} = L_\infty - 8\sqrt{2}\sum_{k=1}^{\infty} \frac{a_k}{4k^2n^2 - 1}.$$
(Also note the classical identity $L(z^2 - 1) = 4K(1/\sqrt{2}) = \sqrt{2\pi}\,\Gamma(1/4)/\Gamma(3/4)$, whence $L_\infty = \frac{16}{\pi}K(1/\sqrt{2}) = 4\sqrt{\frac{2}{\pi}}\,\frac{\Gamma(1/4)}{\Gamma(3/4)} = \frac{4}{\pi}L(z^2 - 1)$.)

Since $a_k > 0$ for all $k \ge 1$, we immediately have $A_n < L_\infty$, and
$$0 < L_\infty - A_n \le \frac{8\sqrt{2}(1 - a_0)}{4n^2 - 1}.$$
Using $K(1/\sqrt{2}) > 1.854$, we have $a_0 > 0.8346$, so $8\sqrt{2}(1 - a_0) < 1.872$, and hence for all $n \ge 2$,
$$L_\infty - A_n < \frac{1.872}{4n^2 - 1} \le \frac{1.872}{(15/4)n^2} < \frac{0.50}{n^2}.$$

*Lower bound $2^{1/n}L(C_n) > L_\infty$:* Let $\alpha := \operatorname{arsinh}(1) = \log(1 + \sqrt{2}) > 0.8813$. By concavity of $\operatorname{arsinh}$ on $[0, 1]$, $\operatorname{arsinh}(s) \ge \alpha s$ for all $s \in [0, 1]$, so $\sinh\lambda_n(\theta) \ge \lambda_n(\theta) \ge \frac{\alpha}{n}|\sin(n\theta)|$. Moreover, for all $n \ge 2$, $\lambda_n(\theta) \le \alpha/2$, so $\sinh^2\lambda_n(\theta) \le \sinh^2(\alpha/2) = \frac{\sqrt{2} - 1}{2} < 0.2072$. Hence $\sqrt{\sinh^2\lambda_n + \sin^2\theta} + \sin\theta \le \sqrt{1.2072} + 1 < 2.10$, and $\sqrt{1 + \sin^2(n\theta)} \le \sqrt{2}$. Therefore, for every $n \ge 2$,
$$\Delta_L(n) = 8\sqrt{2}\int_0^{\pi/2} \frac{\sinh^2\lambda_n(\theta)}{\sqrt{1 + \sin^2(n\theta)}\big(\sqrt{\sinh^2\lambda_n(\theta) + \sin^2\theta} + \sin\theta\big)}\,d\theta \ge \frac{8\alpha^2}{2.10\,n^2}\int_0^{\pi/2}\sin^2(n\theta)\,d\theta = \frac{8\alpha^2}{2.10\,n^2}\cdot\frac{\pi}{4} > \frac{2.32}{n^2}.$$
Thus $2^{1/n}L(C_n) - L_\infty = \Delta_L(n) - (L_\infty - A_n) > (2.32 - 0.50)/n^2 > 0$, proving $L(C_n) > 2^{-1/n}L_\infty$ for every $n \ge 2$.

*Upper bound $L(C_n) < L_\infty$:* At $n = 2$, $C_2(z) = z^2 - 1$, so $L(C_2) = \frac{\pi}{4}L_\infty < L_\infty$. For $n \ge 3$, let $M := 2\sinh(\alpha/2) = \sqrt{2(\sqrt{2} - 1)} \approx 0.91018$. Since $x \mapsto (\sinh x)/x$ is increasing on $(0, \infty)$ and $\lambda_n(\theta) \le \alpha/n \le \alpha/2$, we have $\sinh\lambda_n(\theta) \le \frac{\sinh(\alpha/2)}{\alpha/2}\cdot\frac{\alpha}{n} = \frac{M}{n}$. Using $\sqrt{u^2 + y^2} - y \le \min(u, \frac{u^2}{2y})$ (valid for $u \ge 0$, $y > 0$), $\sqrt{1 + \sin^2(n\theta)} \ge 1$, and $\sin\theta \ge \frac{2}{\pi}\theta$ on $(0, \pi/2]$, we split the integral at $\theta_0 := \frac{\pi M}{4n} < \frac{\pi}{2}$:
$$\Delta_L(n) \le 8\sqrt{2}\left(\int_0^{\theta_0} \frac{M}{n}\,d\theta + \int_{\theta_0}^{\pi/2} \frac{\pi M^2}{4n^2\theta}\,d\theta\right) = \frac{2\sqrt{2}\,\pi M^2}{n^2}\left(1 + \log\frac{2n}{M}\right) = \frac{4\pi(2 - \sqrt{2})}{n^2}\left(1 + \log\frac{2n}{M}\right).$$
Since $A_n < L_\infty$, to prove $L(C_n) = 2^{-1/n}(A_n + \Delta_L(n)) < L_\infty$ it suffices to verify $\Delta_L(n) < (2^{1/n} - 1)L_\infty$.
- At $n = 3$: $\Delta_L(3) \le \frac{4\pi(2 - \sqrt{2})}{9}(1 + \log(6/M)) < 2.361 < 2.454 < (2^{1/3} - 1)L_\infty$.
- For all $n \ge 4$: the function $g(n) := n\cdot\frac{4\pi(2 - \sqrt{2})}{n^2}(1 + \log(2n/M)) = \frac{4\pi(2-\sqrt{2})}{n}(1 + \log(2n/M))$ is strictly decreasing for $n \ge 1$ (its derivative is $-4\pi(2-\sqrt{2})n^{-2}\log(2n/M) < 0$), so $g(n) \le g(4) < 5.841$. Meanwhile $n(2^{1/n} - 1) > \log 2$ for all $n \ge 1$, so $n(2^{1/n} - 1)L_\infty > (\log 2)L_\infty > 6.545 > 5.841 \ge g(n)$.
Hence $L(C_n) < L_\infty$ for every $n \ge 2$.

**Part 4 (Second-order asymptotic of $2^{1/n}L(C_n)$).** We first state a general averaging lemma that serves both Theorem 2(4) and Theorem 4.

**Lemma (Weighted Oscillatory Averaging).** *Let $h : \mathbb{R} \to \mathbb{R}$ be continuous and $\pi$-periodic with mean $\bar{h} = \frac{1}{\pi}\int_0^\pi h(\psi)\,d\psi$ and $M_h = \sup |h|$. Then for every integer $n \ge 2$,*
$$\left|\int_{\pi/n}^{\pi/2} \frac{h(n\theta)}{\theta}\,d\theta - \bar{h}\log\frac{n}{2}\right| \le 2M_h.$$

*Proof of Lemma.* Set $H(\psi) := \int_0^\psi (h(t) - \bar{h})\,dt$. Then $H$ is $\pi$-periodic, $H(0) = H(\pi) = 0$, and $|H(\psi)| \le \pi M_h$ everywhere (in fact $|H(\psi)| \le \pi M_h$ since $\int_0^\psi$ has length at most $\pi/2$ modulo $\pi$ and $|h - \bar{h}| \le 2M_h$). Integrating by parts on $[\pi/n, \pi/2]$ gives
$$\int_{\pi/n}^{\pi/2} \frac{h(n\theta) - \bar{h}}{\theta}\,d\theta = \left[\frac{H(n\theta)}{n\theta}\right]_{\pi/n}^{\pi/2} + \frac{1}{n}\int_{\pi/n}^{\pi/2}\frac{H(n\theta)}{\theta^2}\,d\theta.$$
At $\theta = \pi/n$, $H(\pi) = 0$; at $\theta = \pi/2$, $|H(n\pi/2)/(n\pi/2)| \le 2M_h/n \le M_h$; and the integral is bounded in absolute value by $\frac{\pi M_h}{n}\int_{\pi/n}^{\pi/2} \theta^{-2}\,d\theta < \frac{\pi M_h}{n}\cdot\frac{n}{\pi} = M_h$. Summing gives $\le 2M_h$. $\square$

Applying this to $\Delta_L(n)$:
1. On $[0, \pi/n]$, $\sqrt{\sinh^2\lambda_n + \sin^2\theta} - \sin\theta \le \sinh\lambda_n \le M/n$, so this portion contributes at most $8\sqrt{2}\cdot\frac{\pi}{n}\cdot\frac{M}{n} = O(n^{-2})$.
2. On $[\pi/n, \pi/2]$, write $\frac{\sinh^2\lambda_n}{\sqrt{\sinh^2\lambda_n + \sin^2\theta} + \sin\theta} = \frac{\lambda_n^2}{2\theta} + E_1(\theta) + E_2(\theta) + E_3(\theta)$, where:
   - Replacing $\sinh^2\lambda_n$ by $\lambda_n^2 = (\operatorname{arsinh}|\sin(n\theta)|)^2/n^2$ has error $O(\lambda_n^4) = O(n^{-4})$, contributing $O(n^{-4}\log n) = O(n^{-2})$.
   - Replacing $(\sqrt{\sinh^2\lambda_n + \sin^2\theta} + \sin\theta)^{-1}$ by $(2\sin\theta)^{-1}$ has error at most $\frac{\sinh^2\lambda_n}{4\sin^3\theta} = O(n^{-2}\theta^{-3})$; multiplied by $\lambda_n^2 = O(n^{-2})$ and integrated on $[\pi/n, \pi/2]$, this contributes $O(n^{-4}\cdot n^2) = O(n^{-2})$.
   - Replacing $(2\sin\theta)^{-1}$ by $(2\theta)^{-1}$ has error bounded on $(0, \pi/2]$ (since $\theta^{-1} - (\sin\theta)^{-1} = O(\theta)$), contributing $O(n^{-2})$.
3. By the Lemma applied to $h(\psi) = \frac{(\operatorname{arsinh}|\sin\psi|)^2}{\sqrt{1 + \sin^2\psi}}$ (whose mean is $\bar{h} = \frac{2}{\pi}\int_0^{\pi/2}\frac{(\operatorname{arsinh}\sin\psi)^2}{\sqrt{1+\sin^2\psi}}\,d\psi$),
   $$\Delta_L(n) = \frac{8\sqrt{2}}{2n^2}\left(\bar{h}\log n + O(1)\right) + O\!\left(\frac{1}{n^2}\right) = \frac{C_L\log n}{n^2} + O\!\left(\frac{1}{n^2}\right).$$
Since $A_n = L_\infty + O(n^{-2})$, Part 4 follows. $\square$

---

### 3.3. Proof of Theorem 3

By Theorem 1(3), $\mathbb{E}_{C_n}[Q_n] = 0$, so $\beta(C_n) = \mathbb{E}_{C_n}[|Q_n|^2]$. By Theorem 2(1) and the Joukowsky substitution $\zeta = r_n(\theta)e^{i\theta}$ ($\psi = n\theta$, $s = |\sin\psi|$, $\lambda = \lambda_n(\theta) = n^{-1}\operatorname{arsinh} s$, $g := \sinh^2\lambda$, $D := g + \sin^2\theta$),
$$Q_n(z) = C_n(z) + W_n(z), \qquad W_n(z) := \frac{z C_n'(z)}{n^2} = \frac{1}{2n}\,\frac{\zeta + \zeta^{-1}}{\zeta - \zeta^{-1}}\big(\zeta^n - \zeta^{-n}\big).$$
Since $|C_n(z)| = 1$ on $\Gamma_{C_n}$, we have $|Q_n(z)|^2 - 1 = 2\operatorname{Re}(\overline{C_n}W_n) + |W_n|^2$. We compute both terms explicitly in $(\theta, \lambda)$:
- From $C_n = \cosh(n\lambda)\cos\psi + i\sinh(n\lambda)\sin\psi$ and $\frac{1}{2}(\zeta^n - \zeta^{-n}) = \sinh(n\lambda)\cos\psi + i\cosh(n\lambda)\sin\psi$,
  $$\overline{C_n}\cdot\frac{1}{2}(\zeta^n - \zeta^{-n}) = \sinh(n\lambda)\cosh(n\lambda) + i\sin\psi\cos\psi = s\sqrt{1+s^2} + i\sin\psi\cos\psi.$$
- Meanwhile,
  $$\frac{\zeta + \zeta^{-1}}{\zeta - \zeta^{-1}} = \frac{\sinh(2\lambda) - i\sin(2\theta)}{2(\sinh^2\lambda + \sin^2\theta)} = \frac{\sinh(2\lambda) - i\sin(2\theta)}{2D}.$$
- Taking the real part of their product gives
  $$2\operatorname{Re}\!\big(\overline{C_n}W_n\big) = \frac{1}{n}\,\frac{\sinh(2\lambda)\,s\sqrt{1+s^2} + \sin(2\theta)\sin\psi\cos\psi}{D}.$$
- For $|W_n|^2$, recall $|\zeta^n - \zeta^{-n}|^2 = 8s^2$, $|\zeta - \zeta^{-1}|^2 = 4D$, and $|\zeta + \zeta^{-1}|^2 = 4(\sinh^2\lambda + \cos^2\theta) = 4(g + \cos^2\theta)$, whence
  $$|W_n|^2 = \frac{2s^2(g + \cos^2\theta)}{n^2 D}.$$

Integrating $(|Q_n|^2 - 1)\,ds$ over $[0, 2\pi]$ and using 4-fold symmetry ($\int_0^{2\pi} = 4\int_0^{\pi/2}$), the common factor $2^{-1/n}$ cancels between numerator and denominator, giving
$$\beta(C_n) - 1 = \frac{8\sqrt{2}}{2^{1/n}L(C_n)}\Big(C_1(n) + W_2(n) + C_2(n)\Big),$$
where
$$C_1(n) := \frac{1}{n}\int_0^{\pi/2} \frac{\sinh(2\lambda_n(\theta))\,|\sin(n\theta)|}{\sqrt{D(\theta)}}\,d\theta, \qquad W_2(n) := \frac{2}{n^2}\int_0^{\pi/2} \frac{\sin^2(n\theta)\big(g(\theta) + \cos^2\theta\big)}{\sqrt{D(\theta)}\sqrt{1 + \sin^2(n\theta)}}\,d\theta,$$
$$C_2(n) := \frac{1}{n}I_2(n), \qquad I_2(n) := \int_0^{\pi/2} \frac{\sin(2\theta)}{\sqrt{D(\theta)}}\,\frac{\sin(n\theta)\cos(n\theta)}{\sqrt{1 + \sin^2(n\theta)}}\,d\theta.$$

**Exact Integration-by-Parts Identity for $nI_2(n)$.** For $u \in [0, 1]$, put $g_n(u) := \sinh^2(n^{-1}\operatorname{arsinh} u)$ and, for $\theta \in (0, \pi/2)$ and $t \in [0, 1]$, define
$$F(\theta, t) := \int_0^t \frac{u\,du}{\sqrt{g_n(u) + \sin^2\theta}\,\sqrt{1 + u^2}}.$$
Then $F(\theta, 0) = 0$, and on every open subinterval $(\frac{k\pi}{n}, \frac{(k+1)\pi}{n})$,
$$\frac{d}{d\theta}\Big[F\big(\theta, |\sin(n\theta)|\big)\Big] = \frac{\partial F}{\partial\theta}\big(\theta, |\sin(n\theta)|\big) + n\,\frac{\sin(n\theta)\cos(n\theta)}{\sqrt{D(\theta)}\sqrt{1 + \sin^2(n\theta)}}.$$
Note that $\theta \mapsto \sin(2\theta)F(\theta, |\sin(n\theta)|)$ is continuous on $[0, \pi/2]$ and vanishes at both endpoints $\theta = 0$ and $\theta = \pi/2$ (and at every multiple of $\pi/n$). Integrating by parts on $[0, \pi/2]$ yields
$$nI_2(n) = -\int_0^{\pi/2} \left(2\cos(2\theta)\,F\big(\theta, |\sin(n\theta)|\big) + \sin(2\theta)\,\frac{\partial F}{\partial\theta}\big(\theta, |\sin(n\theta)|\big)\right)d\theta.$$
Differentiating under the integral sign gives $\frac{\partial F}{\partial\theta}(\theta, t) = -\frac{1}{2}\sin(2\theta)\int_0^t \frac{u\,du}{(g_n(u) + \sin^2\theta)^{3/2}\sqrt{1+u^2}}$. Combining terms over the common denominator $(g_n(u) + \sin^2\theta)^{3/2}$ and simplifying
$$\frac{1}{2}\sin^2(2\theta) - 2\cos(2\theta)\big(g_n(u) + \sin^2\theta\big) = 2\sin^2\theta\cos^2\theta - 2(\cos^2\theta - \sin^2\theta)(g_n(u) + \sin^2\theta) = 2\sin^4\theta - 2g_n(u)\cos(2\theta)$$
produces the exact identity
$$nI_2(n) = \int_0^{\pi/2}\int_0^{|\sin(n\theta)|} \frac{u\,du}{\sqrt{1 + u^2}}\,\frac{2\sin^4\theta - 2g_n(u)\cos(2\theta)}{\big(g_n(u) + \sin^2\theta\big)^{3/2}}\,d\theta.$$

**Uniform Bound on the Negative Part.** Since $2\sin^4\theta \ge 0$ on $[0, \pi/2]$ and $-2g_n(u)\cos(2\theta) \ge 0$ on $[\pi/4, \pi/2]$, the only negative contribution to $nI_2(n)$ comes from $-2g_n(u)\cos(2\theta)$ on $\theta \in [0, \pi/4]$. Denoting its magnitude by $N_-(n)$, we bound it uniformly for every $n \ge 2$: using $|\sin(n\theta)| \le 1$, substituting $y = \sin\theta$ ($dy = \cos\theta\,d\theta$), and noting $\frac{\cos(2\theta)}{\cos\theta} \le \cos\theta \le 1$ on $[0, \pi/4]$,
$$\int_0^{\pi/4} \frac{2g_n(u)\cos(2\theta)}{\big(g_n(u) + \sin^2\theta\big)^{3/2}}\,d\theta \le \int_0^{1/\sqrt{2}} \frac{2g_n(u)\,dy}{\big(g_n(u) + y^2\big)^{3/2}} = \left[\frac{2y}{\sqrt{g_n(u) + y^2}}\right]_0^{1/\sqrt{2}} < 2$$
for every $u \in (0, 1]$ (and the integrand is $0$ at $u = 0$). Integrating over $u \in [0, 1]$ yields, for every $n \ge 2$,
$$N_-(n) < 2\int_0^1 \frac{u\,du}{\sqrt{1 + u^2}} = 2(\sqrt{2} - 1) < 0.8285.$$
Therefore $n^2 C_2(n) = nI_2(n) > -2(\sqrt{2} - 1) > -0.8285$ for every $n \ge 2$.

**Uniform Lower Bound on $n^2 C_1(n)$.** For every $n \ge 2$ and $\theta \in [0, \pi/2]$, we have $\sinh(2\lambda_n(\theta)) \ge 2\lambda_n(\theta) \ge \frac{2\alpha}{n}|\sin(n\theta)|$ (with $\alpha = \operatorname{arsinh}(1) > 0.8813$) and $D(\theta) = g(\theta) + \sin^2\theta \le \frac{\sqrt{2} - 1}{2} + 1 = \frac{\sqrt{2} + 1}{2}$, so $\sqrt{D(\theta)} \le \sqrt{\frac{\sqrt{2}+1}{2}} < 1.0987$. Consequently,
$$n^2 C_1(n) \ge \frac{2\alpha}{\sqrt{(\sqrt{2} + 1)/2}}\int_0^{\pi/2} \sin^2(n\theta)\,d\theta = \frac{2\alpha}{\sqrt{(\sqrt{2} + 1)/2}}\cdot\frac{\pi}{4} > 1.259.$$
Since $W_2(n) > 0$, we obtain for every integer $n \ge 2$:
$$n^2\big(C_1(n) + W_2(n) + C_2(n)\big) > 1.259 - 0.8285 = 0.4305 > 0,$$
and therefore $\beta(C_n) > 1$ for every $n \ge 2$.

In particular, for every $n \ge 4$, $\beta(C_n) > 1 \ge 4/n$. For $n = 2$, $C_2(z) = z^2 - 1$ is unicritical and has $\beta(C_2) = 2 = 4/2$. For $n = 3$, $\beta(C_3) > 4/3 + 13/147 > 4/3$ is established in Plasma AI (`all_degree_variance.md`, eq. (3)) and independently confirmed to 12 digits by both verification scripts here ($\beta(C_3) \approx 1.5268182932$). $\square$

---

### 3.4. Proof of Theorem 4

We evaluate each of the three terms $C_1(n)$, $W_2(n)$, and $C_2(n)$ up to $O(n^{-2})$.

1. **Contribution of $C_2(n)$:** From the exact IBP identity in Section 3.3, the negative part satisfies $N_-(n) < 2(\sqrt{2} - 1)$, while the positive part satisfies
   $$\int_0^{\pi/2}\int_0^{|\sin(n\theta)|} \frac{u\,du}{\sqrt{1+u^2}}\,\frac{2\sin^4\theta + 2g_n(u)|\cos(2\theta)|}{(g_n(u) + \sin^2\theta)^{3/2}}\,d\theta \le \int_0^1 \frac{u\,du}{\sqrt{1+u^2}}\left(\int_0^{\pi/2} 2\sin\theta\,d\theta + 4\right) = 6(\sqrt{2}-1).$$
   (Here the $|\cos(2\theta)|$ integral is $< 2$ on $[0, \pi/4]$ as in Section 3.3, and on $[\pi/4, \pi/2]$ it is at most $\frac{\pi}{4}\cdot 2g_n(u)/(1/2)^{3/2} \le \frac{\pi}{2}(2 - \sqrt{2}) < 2$.) Thus $|nI_2(n)| = O(1)$, and hence $C_2(n) = n^{-2}(nI_2(n)) = O(n^{-2})$.

2. **Contribution of $C_1(n)$:** On $[0, \pi/n]$, $\sinh(2\lambda)/\sqrt{D} \le 2\cosh\lambda\sinh\lambda/\sinh\lambda = 2\cosh\lambda \le 2\cosh(\alpha/2) = O(1)$, so $\frac{1}{n}\int_0^{\pi/n} = O(n^{-2})$. On $[\pi/n, \pi/2]$:
   - Replacing $\sinh(2\lambda)$ by $2\lambda = \frac{2}{n}\operatorname{arsinh}|\sin(n\theta)|$ incurs error $O(n^{-3})$, contributing $O(n^{-4}\log n) = O(n^{-2})$.
   - Replacing $D(\theta)^{-1/2} = (\sinh^2\lambda + \sin^2\theta)^{-1/2}$ by $(\sin\theta)^{-1}$ incurs error at most $\frac{\sinh^2\lambda}{2\sin^3\theta} = O(n^{-2}\theta^{-3})$; multiplied by $O(n^{-2})$ and integrated on $[\pi/n, \pi/2]$, this contributes $O(n^{-2})$.
   - Replacing $(\sin\theta)^{-1}$ by $\theta^{-1}$ incurs bounded error on $(0, \pi/2]$, contributing $O(n^{-2})$.
   Applying the Weighted Oscillatory Averaging Lemma (Section 3.2) to $h_1(\psi) := 2|\sin\psi|\operatorname{arsinh}|\sin\psi|$ gives
   $$C_1(n) = \frac{1}{n^2}\left(\frac{2}{\pi}I_{c_1}\log n + O(1)\right), \qquad I_{c_1} := \int_0^{\pi/2} 2\sin\psi\operatorname{arsinh}(\sin\psi)\,d\psi.$$

3. **Contribution of $W_2(n)$:** On $[0, \pi/n]$, since $|\sin(n\theta)| \le n\theta$ and $\sqrt{D(\theta)} \ge \sin\theta \ge \frac{2}{\pi}\theta$, the integrand satisfies $\frac{2\sin^2(n\theta)(g+\cos^2\theta)}{n^2\sqrt{D}\sqrt{1+s^2}} \le \frac{2\cdot 1\cdot (n\theta)\cdot 2}{n^2\cdot(2\theta/\pi)} = \frac{2\pi}{n}$, so $\int_0^{\pi/n} = O(n^{-2})$. On $[\pi/n, \pi/2]$, replacing $g + \cos^2\theta$ by $\cos^2\theta$, $D^{-1/2}$ by $(\sin\theta)^{-1}$, and $\frac{\cos^2\theta}{\sin\theta}$ by $\frac{1}{\theta}$ (noting $\frac{1}{\theta} - \frac{\cos^2\theta}{\sin\theta} = \left(\frac{1}{\theta} - \frac{1}{\sin\theta}\right) + \sin\theta$ is bounded on $(0, \pi/2]$) incurs total error $O(n^{-2})$. Applying the Averaging Lemma to $h_2(\psi) := \frac{2\sin^2\psi}{\sqrt{1 + \sin^2\psi}}$ gives
   $$W_2(n) = \frac{1}{n^2}\left(\frac{2}{\pi}I_{w_2}\log n + O(1)\right), \qquad I_{w_2} := \int_0^{\pi/2} \frac{2\sin^2\psi}{\sqrt{1 + \sin^2\psi}}\,d\psi.$$

4. **Exact Elliptic Cancellation:** Integrate $I_{c_1}$ by parts with $u = \operatorname{arsinh}(\sin\psi)$ and $dv = 2\sin\psi\,d\psi$ ($v = -2\cos\psi$):
   $$I_{c_1} = \Big[-2\cos\psi\operatorname{arsinh}(\sin\psi)\Big]_0^{\pi/2} + \int_0^{\pi/2} \frac{2\cos^2\psi}{\sqrt{1 + \sin^2\psi}}\,d\psi = \int_0^{\pi/2} \frac{2\cos^2\psi}{\sqrt{1 + \sin^2\psi}}\,d\psi.$$
   Adding $I_{c_1}$ and $I_{w_2}$ collapses the numerator via $\cos^2\psi + \sin^2\psi = 1$:
   $$I_{c_1} + I_{w_2} = \int_0^{\pi/2} \frac{2}{\sqrt{1 + \sin^2\psi}}\,d\psi = \sqrt{2}\,K\!\left(\frac{1}{\sqrt{2}}\right).$$

5. **Final Assembly:** By Theorem 2(4), $2^{1/n}L(C_n) = L_\infty + O(n^{-2}\log n)$, where $L_\infty = \frac{16}{\pi}K(1/\sqrt{2})$. Therefore
   $$\frac{8\sqrt{2}}{2^{1/n}L(C_n)}\cdot\frac{2}{\pi}(I_{c_1} + I_{w_2}) = \frac{16\sqrt{2}}{\pi L_\infty}\cdot\sqrt{2}\,K\!\left(\frac{1}{\sqrt{2}}\right) + O\!\left(\frac{\log n}{n^2}\right) = \frac{32 K(1/\sqrt{2})}{16 K(1/\sqrt{2})} + O\!\left(\frac{\log n}{n^2}\right) = 2 + O\!\left(\frac{\log n}{n^2}\right).$$
   Multiplying by $\frac{\log n}{n^2}$ and absorbing $O(n^{-4}(\log n)^2)$ into $O(n^{-2})$ yields
   $$\beta(C_n) = 1 + \frac{2\log n}{n^2} + O\!\left(\frac{1}{n^2}\right). \qquad \square$$

---

## 4. What Is Computational and How Everything Was Checked Twice

Every theorem in Section 2 is proved **by hand** in Section 3; no proof step depends on floating-point or symbolic computation. Two independent pure Python 3 standard-library scripts verify the exact identities and cross-check the analytic formulas:

- `verify_all.py` (Method 1, ~0.04 s):
  1. Exact rational arithmetic (`fractions.Fraction`) polynomial division $P^2 = P'V + R$ for Chebyshev $T_n$ ($2 \le n \le 20$), 24 two-parameter Shabat polynomials $B_{n,k}$ ($3 \le n \le 10$), and unicritical $z^n - 1$ ($2 \le n \le 12$), confirming $R \equiv 1$ and the exact $Q$ formulas.
  2. Smooth Joukowsky Gauss–Legendre quadrature for $n \in \{2,3,4,5,6,8,10,15,20,40,80,160\}$, verifying $2^{-1/n}L_\infty < L(C_n) < L_\infty$, $|\mathbb{E}[Q_n]| < 10^{-12}$, $\beta(C_n) > \max(1, 4/n)$, the IBP identity $nI_2(n) = \text{pos} + \text{neg}$ to $10^{-10}$, the hand bounds $n^2C_1(n) > 1.25 > 0.8285 > N_-(n)$, and stabilization of $n^2(\beta(C_n) - 1) - 2\log n$ (spread $< 0.008$ over $n = 20\dots 160$) and $n^2(2^{1/n}L(C_n) - L_\infty) - C_L\log n$ (spread $< 0.003$).
  3. Positive controls ($z^n - 1$ Beta-function formula and $I_{c_1}+I_{w_2} = \sqrt{2}K(1/\sqrt{2})$) and three negative controls (non-Shabat $z^3 + 3z - 2$ fails $\deg R = 0$; tampered $C_\beta = 1$ drifts by $> 2.0$; tampered claim $L(C_n) > L_\infty$ fails).

- `verify_independent.py` (Method 2, ~0.17 s):
  1. Works entirely in the $z$-plane without using the Joukowsky parametrization or the formula $Q_n = C_n + zC_n'/n^2$: constructs $C_n(z)$ in monomial form, performs direct complex polynomial division, solves $C_n(z) = e^{i\phi}$ via a standalone Aberth–Ehrlich root-finder, and integrates $ds = d\phi/|C_n'(z)|$ directly over $[0, 2\pi]$.
  2. Reproduces $L(C_n)$ and $\beta(C_n)$ from Method 1 for $n = 2, \dots, 8$ to better than $3 \times 10^{-12}$ (and $|\mathbb{E}[Q_n]| < 3 \times 10^{-13}$).
  3. Independently confirms $R \equiv 1$, $\mathbb{E}[Q] = 0$, and $\beta > 4/n$ on the Shabat polynomials $B(4,1)$, $B(5,2)$, $B(6,3)$; passes positive controls on $z^n - 1$ ($n = 2, 3, 4$, confirming $\beta = 4/n$); and rejects the non-Shabat perturbation $C_3(z) + 0.3$ (nonzero $|R_1| \approx 0.756$ and $|\mathbb{E}[Q]| \approx 0.158$).

---

## 5. Limits and Open Directions

- **Scope of the variance result:** Theorem 3 resolves the Plasma-AI All-Degree Variance Conjecture along the monic Chebyshev family $\{C_n : n \ge 2\}$ (and Theorem 1 establishes $R \equiv 1$ and $\operatorname{Re}\mathbb{E}[Q] = 0$ for all Shabat polynomials). The conjecture $\beta(P) \ge 4/n$ for arbitrary non-unicritical $P \in \mathcal{K}_n$ ($n \ge 3$) remains open in full generality (including general real Shabat polynomials $B_{n,k}$, for which our computations suggest $\beta(B_{n,k}) > 4/n$ with $n\beta(B_{n,1})/4 \approx 1.15$, though $\beta(B_{n,1}) < 1$ for $n \ge 5$).
- **Chiral & color-swapping Shabat polynomials:** Theorem 1(3) proves $\operatorname{Re}(\mathbb{E}_P[Q]) = 0$ for all complex Shabat polynomials and $\mathbb{E}_P[Q] = 0$ for Shabat polynomials affine-equivalent to a real polynomial; it does not extend to general complex or color-swapping reflection-symmetric Shabat polynomials (where $\operatorname{Im}(\mathbb{E}_P[Q])$ can be nonzero for $n \ge 6$).
- **Original Erdős #114:** As stated in Section 1, the printed question of Erdős–Herzog–Piranian was already proved for large $n$ by Tao [Ta25] and claimed for all $n \ge 1$ by Zhang [Zh26].

---

## 6. References Opened

- [EHP58] P. Erdős, F. Herzog, and G. Piranian, *Metric properties of polynomials*, J. Analyse Math. 6 (1958), 125–148 (cited via Formal Conjectures `114.lean`).
- [ErHa99] A. Eremenko and W. Hayman, *On the length of lemniscates*, Michigan Math. J. 46 (1999), 409–415 (arXiv:0805.2295).
- [Ta25] T. Tao, *The maximal length of the Erdős–Herzog–Piranian lemniscate in high degree*, arXiv:2512.12455 (2025).
- [Zh26] T. Zhang, *A proof of the Erdős–Herzog–Piranian lemniscate conjecture*, arXiv:2611.12830 (2026).
- Plasma AI, *The variance criterion in every degree*, `github.com/plasma-ai/erdos`, `wiki/research/erdos_114/all_degree_variance.md` (accessed December 2026).
- Google DeepMind, *Formal Conjectures*, `FormalConjectures/ErdosProblems/114.lean`.
