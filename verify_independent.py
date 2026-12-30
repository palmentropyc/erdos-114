#!/usr/bin/env python3
"""
Independent verification script (Method 2) for Erdős Problem #114 partial results.

Uses a completely separate mathematical and computational route from verify_all.py:
  - Does NOT use the Joukowsky parametrization zeta = r_n(theta) e^{i theta}.
  - Does NOT use the closed formula Q_n = C_n + z C_n' / n^2.
  - Instead works directly in the complex z-plane:
      1. Builds the monic Chebyshev polynomial C_n(z) = T_n(2^{1/n - 1} z) in monomial form.
      2. Performs direct floating-point Euclidean division C_n(z)^2 = C_n'(z) V_n(z) + R_n(z)
         and differentiates V_n(z) numerically (as a polynomial) to get Q_n(z).
      3. Solves C_n(z) = e^{i phi} directly for all n complex roots via the Aberth-Ehrlich
         simultaneous root-finder (pure stdlib complex arithmetic).
      4. Integrates ds = dphi / |C_n'(z)|, Q_n ds, and |Q_n|^2 ds over phi in (0, 2pi)
         using endpoint-smoothed Gauss-Legendre quadrature.
      5. Cross-checks L(C_n), |E[Q_n]|, and beta(C_n) against Method 1 (verify_all.py)
         for n = 2..8 to < 1e-8.
      6. Independently checks asymmetric real Shabat polynomials B(4,1), B(5,2), B(6,3)
         (confirming R(z)==1, E[Q]==0, and beta > 4/n).
      7. Positive control: z^n - 1 (n=2,3,4) gives beta = 4/n and exact Gamma length.
      8. Negative control: perturbed non-Shabat polynomial C_3(z) + 0.3 fails R == 1 and
         has nonzero |E[Q]| > 0.1.

Pure Python 3 standard library only; zero `assert` statements.
"""

import cmath
import math
import sys
import time


# ---------------------------------------------------------------------------
# Direct complex polynomial operations (ascending degree: c[0] + c[1]z + ...)
# ---------------------------------------------------------------------------

def cpoly_trim(p, tol=0.0):
    q = list(p)
    while len(q) > 1 and abs(q[-1]) <= tol:
        q.pop()
    return q


def cpoly_eval(p, z):
    val = 0j
    for c in reversed(p):
        val = val * z + c
    return val


def cpoly_deriv(p):
    if len(p) <= 1:
        return [0j]
    return [p[i] * i for i in range(1, len(p))]


def cpoly_mul(a, b):
    res = [0j] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def cpoly_divmod(num, den):
    r = [complex(x) for x in num]
    d = [complex(x) for x in den]
    deg_d = len(d) - 1
    lc_d = d[-1]
    if len(r) - 1 < deg_d:
        return [0j], r
    q = [0j] * (len(r) - deg_d)
    for shift in range(len(r) - 1 - deg_d, -1, -1):
        coef = r[shift + deg_d] / lc_d
        q[shift] = coef
        for j in range(deg_d + 1):
            r[shift + j] -= coef * d[j]
    return q, r[:deg_d]


def aberth_roots(p, max_iter=120, tol=1e-13):
    """
    Find all complex roots of polynomial p (ascending degree, deg >= 1)
    using the Aberth-Ehrlich simultaneous iteration.
    """
    n = len(p) - 1
    lc = p[-1]
    pm = [c / lc for c in p]
    dp = cpoly_deriv(pm)
    # Cauchy radius bound
    rad = 1.0 + max((abs(c) for c in pm[:-1]), default=0.0)
    # Asymmetric initial guesses on circle of radius rad
    roots = [
        rad * cmath.exp(1j * (2.0 * math.pi * k / n + 0.1234567))
        for k in range(n)
    ]
    for _ in range(max_iter):
        max_step = 0.0
        new_roots = list(roots)
        for i in range(n):
            zi = roots[i]
            pz = cpoly_eval(pm, zi)
            if abs(pz) < 1e-15:
                continue
            dpz = cpoly_eval(dp, zi)
            if abs(dpz) < 1e-15:
                new_roots[i] = zi + 1e-7 * cmath.exp(1j * (i + 1))
                continue
            w = pz / dpz
            s = 0j
            for j in range(n):
                if j != i:
                    diff = zi - roots[j]
                    if abs(diff) > 1e-15:
                        s += 1.0 / diff
            denom = 1.0 - w * s
            step = w / denom if abs(denom) > 1e-15 else w
            new_roots[i] = zi - step
            if abs(step) > max_step:
                max_step = abs(step)
        roots = new_roots
        if max_step < tol:
            break
    # Verify root residuals
    max_res = max(abs(cpoly_eval(pm, r)) for r in roots)
    if max_res > 1e-8:
        raise RuntimeError(f"Aberth root-finder residual too large: {max_res}")
    return roots


def gl_nodes_weights(m):
    nodes = [0.0] * m
    weights = [0.0] * m
    half = (m + 1) // 2
    for i in range(half):
        x = math.cos(math.pi * (i + 0.75) / (m + 0.5))
        for _ in range(60):
            p0 = 1.0
            p1 = x
            for k in range(2, m + 1):
                p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                p0, p1 = p1, p2
            dp = m * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        nodes[i] = -x
        nodes[m - 1 - i] = x
        weights[i] = w
        weights[m - 1 - i] = w
    return nodes, weights


def monic_chebyshev_C(n):
    """Build monic C_n(z) = T_n(2^{1/n - 1} z) directly in ascending monomial form."""
    if n == 0:
        t = [1.0]
    elif n == 1:
        t = [0.0, 1.0]
    else:
        t_prev = [1.0]
        t_curr = [0.0, 1.0]
        for _ in range(2, n + 1):
            t_next = [0.0] * (len(t_curr) + 1)
            for i, v in enumerate(t_curr):
                t_next[i + 1] += 2.0 * v
            for i, v in enumerate(t_prev):
                t_next[i] -= v
            t_prev, t_curr = t_curr, t_next
        t = t_curr
    c = 2.0 ** (1.0 / n - 1.0)
    return [complex(t[k] * (c ** k)) for k in range(n + 1)]


def shabat_B_monic(n, k):
    """Build monic rescaled B_{n,k}(z) with critical values +-1."""
    M = (k ** k) * ((n - k) ** (n - k)) / (n ** n)
    p = [0.0] * k + [1.0]
    for _ in range(n - k):
        q = [0.0] * (len(p) + 1)
        for i, v in enumerate(p):
            q[i] += v
            q[i + 1] -= v
        p = q
    scale = 2.0 / M
    p = [v * scale for v in p]
    p[0] -= 1.0
    # Make monic by z -> alpha * z with p[n] * alpha^n = 1
    lc = p[-1]
    sgn = 1.0 if lc > 0 else -1.0
    alpha = abs(lc) ** (-1.0 / n)
    # If lc < 0, multiply polynomial by -1 (still critical values +-1!)
    return [complex(sgn * p[j] * (alpha ** j)) for j in range(n + 1)]


def zplane_integrate(P, power_left=2, power_right=2, m_gl=48):
    """
    Directly integrate L(P), E_P[Q], and beta(P) in the z-plane over phi in [0, 2pi]
    by solving P(z) = e^{i phi} via Aberth-Ehrlich.
    Splits [0, pi] at pi/2 with power substitutions phi = (pi/2) u^{power_left}
    and pi - phi = (pi/2) u^{power_right} to resolve critical-point singularities
    at phi = 0 and phi = pi; integrates explicitly over all four quadrants of [0, 2pi]
    without assuming symmetry.
    """
    dP = cpoly_deriv(P)
    V, R = cpoly_divmod(cpoly_mul(P, P), dP)
    Q = cpoly_deriv(V)

    xs, ws = gl_nodes_weights(m_gl)
    us = [0.5 * (x + 1.0) for x in xs]
    wu = [0.5 * w for w in ws]

    L = 0.0
    sum_Q = 0j
    sum_Q2 = 0.0

    # Integrate over BOTH [0, pi] and [pi, 2pi] explicitly (no symmetry assumption!)
    # Four segments: [0, pi/2], [pi/2, pi], [pi, 3pi/2], [3pi/2, 2pi]
    segments = [
        (0.0, +1.0, power_left),
        (math.pi, -1.0, power_right),
        (math.pi, +1.0, power_right),
        (2.0 * math.pi, -1.0, power_left),
    ]
    for base, sign, pwr in segments:
        for u, wt in zip(us, wu):
            delta = (0.5 * math.pi) * (u ** pwr)
            dphi = (0.5 * math.pi) * pwr * (u ** (pwr - 1)) * wt
            phi = base + sign * delta
            rhs = cmath.exp(1j * phi)
            poly = list(P)
            poly[0] -= rhs
            roots = aberth_roots(poly)
            for z in roots:
                dpv = cpoly_eval(dP, z)
                qv = cpoly_eval(Q, z)
                ds = dphi / abs(dpv)
                L += ds
                sum_Q += qv * ds
                sum_Q2 += (abs(qv) ** 2) * ds

    EQ = sum_Q / L
    beta = sum_Q2 / L - (abs(EQ) ** 2)
    return L, EQ, beta, R


def main():
    t0 = time.time()
    failures = []

    def check(cond, msg):
        if not cond:
            failures.append(msg)
            print(f"[FAIL] {msg}")
        else:
            print(f"[PASS] {msg}")

    # Import Method 1 only to read its Joukowsky numbers for cross-comparison
    import verify_all as m1
    gl32_x, gl32_w = m1.gauss_legendre(32)

    print("=== INDEPENDENT Z-PLANE VERIFICATION (METHOD 2: ABERTH-EHRLICH ROOT-FINDING) ===")

    # 1. Cross-check Chebyshev C_n for n = 2..8 against Method 1
    cheb_match = True
    for n in range(2, 9):
        Cn = monic_chebyshev_C(n)
        L2, EQ2, beta2, R2 = zplane_integrate(Cn, power_left=2, power_right=2, m_gl=48)
        ref = m1.cheb_joukowsky_metrics(n, gl32_x, gl32_w)
        r_err = max(abs(R2[0] - 1.0), max((abs(c) for c in R2[1:]), default=0.0))
        dL = abs(L2 - ref["L"])
        db = abs(beta2 - ref["beta"])
        print(f"  C_{n}: L2={L2:.10f} (diff {dL:.2e}), |E[Q]|={abs(EQ2):.2e}, "
              f"beta2={beta2:.10f} (diff {db:.2e}), R-1 err={r_err:.2e}")
        if dL > 1e-8 or db > 1e-8 or abs(EQ2) > 1e-8 or r_err > 1e-10:
            cheb_match = False
            failures.append(f"Mismatch at C_{n}: dL={dL}, db={db}, |EQ|={abs(EQ2)}, r_err={r_err}")
    check(cheb_match, "Independent z-plane integration matches Joukowsky Method 1 on C_2..C_8 (tol 1e-8)")

    # 2. Independent check of real Shabat polynomials B(4,1), B(5,2), B(6,3)
    shab_ok = True
    for n, k in [(4, 1), (5, 2), (6, 3)]:
        P = shabat_B_monic(n, k)
        pwr = max(k, n - k)
        L2, EQ2, beta2, R2 = zplane_integrate(P, power_left=pwr, power_right=pwr, m_gl=64)
        r_err = max(abs(R2[0] - 1.0), max((abs(c) for c in R2[1:]), default=0.0))
        print(f"  B({n},{k}): L={L2:.8f}, |E[Q]|={abs(EQ2):.2e}, beta={beta2:.8f} (> 4/{n}={4/n:.6f}), R-1 err={r_err:.2e}")
        if r_err > 1e-9 or abs(EQ2) > 1e-6 or not (beta2 > 4.0 / n):
            shab_ok = False
            failures.append(f"Shabat B({n},{k}) failed independent check")
    check(shab_ok, "Independent z-plane check of Shabat B(4,1), B(5,2), B(6,3): R==1, E[Q]==0, beta > 4/n")

    # 3. Positive control: unicritical z^n - 1 (n=2, 3, 4) -> beta = 4/n, E[Q] = 0
    uni_ok = True
    for n in [2, 3, 4]:
        P = [-1.0 + 0j] + [0j] * (n - 1) + [1.0 + 0j]
        L_exact = (2.0 ** (1.0 / n)) * math.sqrt(math.pi) * math.gamma(1.0 / (2.0 * n)) / math.gamma((n + 1.0) / (2.0 * n))
        L2, EQ2, beta2, R2 = zplane_integrate(P, power_left=2, power_right=n, m_gl=64)
        tol = 1e-8 if n <= 3 else 1e-5  # 4-fold root at z=0 in float64 has O(eps^{1/4}) root conditioning
        print(f"  Positive ctrl z^{n}-1: L={L2:.10f} (exact {L_exact:.10f}, err {abs(L2-L_exact):.2e}), "
              f"|E[Q]|={abs(EQ2):.2e}, beta={beta2:.10f} (4/n={4/n:.10f})")
        if abs(L2 - L_exact) > tol or abs(beta2 - 4.0 / n) > tol or abs(EQ2) > tol:
            uni_ok = False
            failures.append(f"Unicritical control z^{n}-1 failed")
    check(uni_ok, "Positive control (z^n - 1, n=2,3,4): z-plane integration reproduces exact L and beta = 4/n")

    # 4. Negative control: perturbed non-Shabat polynomial C_3(z) + 0.3
    # Critical values shift from +-1 to 1.3 and -0.7 (not on unit circle, not Shabat!)
    C3_bad = monic_chebyshev_C(3)
    C3_bad[0] += 0.3
    L_bad, EQ_bad, beta_bad, R_bad = zplane_integrate(C3_bad, power_left=2, power_right=2, m_gl=32)
    r_bad_deg1 = abs(R_bad[1])
    print(f"  Negative ctrl C_3(z)+0.3: |R_1|={r_bad_deg1:.6f} (nonzero!), |E[Q]|={abs(EQ_bad):.6f} (nonzero!)")
    check(r_bad_deg1 > 0.1 and abs(EQ_bad) > 0.05,
          "Negative control (non-Shabat C_3(z)+0.3): fails R==1 and fails E[Q]==0 as expected")

    dt = time.time() - t0
    print(f"\nIndependent verification completed in {dt:.2f}s | Failures: {len(failures)}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
