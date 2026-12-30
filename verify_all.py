#!/usr/bin/env python3
"""
Primary verification script (Method 1) for Erdős Problem #114 partial results:
  - Theorem 1: Exact rational polynomial division for Shabat polynomials (Chebyshev T_n,
    two-parameter B_{n,k}, unicritical z^n - 1), confirming R(z) == 1 and Q = V' identity.
  - Theorem 2: Exact singularity-free Joukowsky integral for L(C_n), sharp two-sided bounds
    2^{-1/n} L_inf < L(C_n) < L_inf, and second-order (C_L log n)/n^2 asymptotics.
  - Theorem 3: Exact decomposition of beta(C_n) - 1, IBP identity for n*I_2(n), uniform hand
    bounds n^2 C_1(n) > 1.25 > 0.83 > 2(sqrt(2)-1) > N_-(n), proving beta(C_n) > 1 for all n>=2
    (hence beta(C_n) > 4/n for all n>=4) plus confirmation at n=2, 3.
  - Theorem 4: Exact integral identity I_{c1} + I_{w2} = sqrt(2) K(1/sqrt(2)) yielding C_beta = 2
    and verification that n^2(beta(C_n) - 1) - 2 log n stays bounded as n grows.
  - Positive controls and negative controls (must fail for the right reason).

Pure Python 3 standard library only; zero `assert` statements.
"""

from fractions import Fraction
import math
import sys
import time


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q (lists in ascending degree: c[0] + c[1]x + ...)
# ---------------------------------------------------------------------------

def poly_trim(p):
    q = list(p)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def poly_add(a, b):
    m = max(len(a), len(b))
    res = [Fraction(0)] * m
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return poly_trim(res)


def poly_sub(a, b):
    m = max(len(a), len(b))
    res = [Fraction(0)] * m
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return poly_trim(res)


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return poly_trim(res)


def poly_scale(a, c):
    return poly_trim([x * c for x in a])


def poly_deriv(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return poly_trim([a[i] * i for i in range(1, len(a))])


def poly_divmod(num, den):
    """Exact polynomial Euclidean division num = q * den + r over Q."""
    r = poly_trim(num)
    d = poly_trim(den)
    if len(d) == 1 and d[0] == 0:
        raise ZeroDivisionError("division by zero polynomial")
    deg_d = len(d) - 1
    lc_d = d[-1]
    if len(r) - 1 < deg_d:
        return [Fraction(0)], r
    q = [Fraction(0)] * (len(r) - deg_d)
    while len(r) - 1 >= deg_d and not (len(r) == 1 and r[0] == 0):
        shift = (len(r) - 1) - deg_d
        coef = r[-1] / lc_d
        q[shift] = coef
        for j in range(deg_d + 1):
            r[shift + j] -= coef * d[j]
        r = poly_trim(r)
    return poly_trim(q), poly_trim(r)


def chebyshev_T(n):
    """Exact T_n(w) in Q[w]."""
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    t_prev = [Fraction(1)]
    t_curr = [Fraction(0), Fraction(1)]
    two_w = [Fraction(0), Fraction(2)]
    for _ in range(2, n + 1):
        t_next = poly_sub(poly_mul(two_w, t_curr), t_prev)
        t_prev, t_curr = t_curr, t_next
    return t_curr


def shabat_B(n, k):
    """Exact B_{n,k}(w) = (2/M) w^k (1-w)^{n-k} - 1 in Q[w], critical values +-1."""
    M = Fraction((k ** k) * ((n - k) ** (n - k)), n ** n)
    p = [Fraction(0)] * k + [Fraction(1)]
    factor = [Fraction(1), Fraction(-1)]
    for _ in range(n - k):
        p = poly_mul(p, factor)
    p = poly_scale(p, Fraction(2) / M)
    p[0] -= Fraction(1)
    return poly_trim(p)


# ---------------------------------------------------------------------------
# Pure-stdlib Gauss-Legendre quadrature nodes and weights on [-1, 1]
# ---------------------------------------------------------------------------

def gauss_legendre(m):
    """Compute m-point Gauss-Legendre nodes and weights on [-1, 1] via Newton's method."""
    nodes = [0.0] * m
    weights = [0.0] * m
    half = (m + 1) // 2
    for i in range(half):
        # Chebyshev-style initial guess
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


def agm_K(k):
    """Complete elliptic integral K(k) = pi / (2 * AGM(1, sqrt(1 - k^2)))."""
    a = 1.0
    b = math.sqrt(1.0 - k * k)
    for _ in range(30):
        a, b = 0.5 * (a + b), math.sqrt(a * b)
        if abs(a - b) < 1e-15:
            break
    return math.pi / (2.0 * a)


def cheb_joukowsky_metrics(n, gl_nodes, gl_weights):
    """
    Compute exact smooth Joukowsky integrals for C_n on [0, pi/2] (4-fold symmetry):
      - L(C_n), 2^(1/n) L(C_n)
      - |E[Q_n]| (checking full [0, 2pi] integral)
      - C_1(n), W_2(n), C_2(n) = I_2(n)/n, beta(C_n)
      - Exact IBP decomposition of n*I_2(n) into pos_part and neg_part (and N_-(n))
    """
    scale_L = 8.0 * math.sqrt(2.0)
    L_scaled = 0.0
    C1 = 0.0
    W2 = 0.0
    C2 = 0.0
    # Integrate over each subinterval [j*pi/(2n), (j+1)*pi/(2n)], j = 0..n-1
    for j in range(n):
        a = j * math.pi / (2.0 * n)
        b = (j + 1) * math.pi / (2.0 * n)
        mid = 0.5 * (a + b)
        rad = 0.5 * (b - a)
        for x, wt in zip(gl_nodes, gl_weights):
            th = mid + rad * x
            dth = rad * wt
            psi = n * th
            s = abs(math.sin(psi))
            sq = math.sqrt(1.0 + s * s)
            lam = math.asinh(s) / n
            sh_lam = math.sinh(lam)
            g = sh_lam * sh_lam
            sin_th = math.sin(th)
            cos_th = math.cos(th)
            D = g + sin_th * sin_th
            sqrt_D = math.sqrt(D)

            L_scaled += scale_L * (sqrt_D / sq) * dth
            C1 += (math.sinh(2.0 * lam) * s / (n * sqrt_D)) * dth
            W2 += (2.0 * s * s * (g + cos_th * cos_th) / (n * n * sqrt_D * sq)) * dth
            C2 += (math.sin(2.0 * th) * math.sin(psi) * math.cos(psi) / (n * sqrt_D * sq)) * dth

    L_Cn = L_scaled * (2.0 ** (-1.0 / n))
    beta = 1.0 + (scale_L / L_scaled) * (C1 + W2 + C2)

    # Full [0, 2pi] check of E[Q_n] directly from Q_n = C_n + W_n
    sum_Q_re = 0.0
    sum_Q_im = 0.0
    sum_ds = 0.0
    for j in range(2 * n):
        a = j * math.pi / n
        b = (j + 1) * math.pi / n
        mid = 0.5 * (a + b)
        rad = 0.5 * (b - a)
        for x, wt in zip(gl_nodes, gl_weights):
            th = mid + rad * x
            dth = rad * wt
            psi = n * th
            s = abs(math.sin(psi))
            sq = math.sqrt(1.0 + s * s)
            r = (s + sq) ** (1.0 / n)
            zeta = complex(r * math.cos(th), r * math.sin(th))
            zn = zeta ** n
            Cn = 0.5 * (zn + 1.0 / zn)
            Wn = (1.0 / (2.0 * n)) * ((zeta + 1.0 / zeta) / (zeta - 1.0 / zeta)) * (zn - 1.0 / zn)
            Qn = Cn + Wn
            ds = (2.0 ** (0.5 - 1.0 / n)) * abs(zeta - 1.0 / zeta) / sq * dth
            sum_ds += ds
            sum_Q_re += Qn.real * ds
            sum_Q_im += Qn.imag * ds
    EQ_abs = math.hypot(sum_Q_re, sum_Q_im) / sum_ds

    return {
        "L": L_Cn,
        "L_full": sum_ds,
        "L_scaled": L_scaled,
        "EQ_abs": EQ_abs,
        "C1": C1,
        "W2": W2,
        "C2": C2,
        "beta": beta,
    }


def ibp_check_I2(n, gl_nodes, gl_weights):
    """Independently compute the double-integral IBP identity for n*I_2(n) and N_-(n)."""
    pos_part = 0.0
    neg_part = 0.0
    N_minus = 0.0
    for j in range(n):
        a = j * math.pi / (2.0 * n)
        b = (j + 1) * math.pi / (2.0 * n)
        mid = 0.5 * (a + b)
        rad = 0.5 * (b - a)
        for x, wt in zip(gl_nodes, gl_weights):
            th = mid + rad * x
            dth = rad * wt
            s = abs(math.sin(n * th))
            sin_th = math.sin(th)
            sin2 = sin_th * sin_th
            sin4 = sin2 * sin2
            cos2th = math.cos(2.0 * th)
            for xu, wu in zip(gl_nodes, gl_weights):
                u = 0.5 * s * (xu + 1.0)
                du = 0.5 * s * wu
                sh = math.sinh(math.asinh(u) / n)
                gu = sh * sh
                Du = gu + sin2
                fac = (u / math.sqrt(1.0 + u * u)) * du * dth / (Du * math.sqrt(Du))
                pos_part += fac * (2.0 * sin4)
                term2 = fac * (-2.0 * gu * cos2th)
                neg_part += term2
                if th <= math.pi / 4.0:
                    N_minus += fac * (2.0 * gu * cos2th)
    return pos_part, neg_part, N_minus


def main():
    t0 = time.time()
    failures = []

    def check(cond, msg):
        if not cond:
            failures.append(msg)
            print(f"[FAIL] {msg}")
        else:
            print(f"[PASS] {msg}")

    print("=== PART 1: EXACT RATIONAL ALGEBRAIC IDENTITIES (THEOREM 1 & 2.1) ===")
    # 1a. Chebyshev T_n for n = 2..20
    cheb_ok = True
    for n in range(2, 21):
        Tn = chebyshev_T(n)
        dTn = poly_deriv(Tn)
        V, R = poly_divmod(poly_mul(Tn, Tn), dTn)
        Q = poly_deriv(V)
        # Expected Q = T_n + (w * T_n') / n^2
        w_dTn = [Fraction(0)] + dTn
        Q_expected = poly_add(Tn, poly_scale(w_dTn, Fraction(1, n * n)))
        if R != [Fraction(1)] or Q != Q_expected:
            cheb_ok = False
            failures.append(f"Chebyshev identity failed at n={n}")
    check(cheb_ok, "Exact Q[w] division for T_n (n=2..20): R(w)==1 and Q_n = T_n + w*T_n'/n^2")

    # 1b. Two-parameter Shabat family B_{n,k} for n = 3..10, 1 <= k <= n//2
    shab_ok = True
    shab_count = 0
    for n in range(3, 11):
        for k in range(1, n // 2 + 1):
            P = shabat_B(n, k)
            dP = poly_deriv(P)
            ddP = poly_deriv(dP)
            V, R = poly_divmod(poly_mul(P, P), dP)
            Q = poly_deriv(V)
            # Check R == 1 and Q * (P')^2 == 2*P*(P')^2 - P''*(P^2 - 1)
            lhs = poly_mul(Q, poly_mul(dP, dP))
            p2_minus_1 = poly_sub(poly_mul(P, P), [Fraction(1)])
            rhs = poly_sub(poly_mul(poly_scale(P, Fraction(2)), poly_mul(dP, dP)),
                           poly_mul(ddP, p2_minus_1))
            if R != [Fraction(1)] or lhs != rhs:
                shab_ok = False
                failures.append(f"Shabat B({n},{k}) identity failed")
            shab_count += 1
    check(shab_ok, f"Exact Q[w] division for {shab_count} Shabat polynomials B(n,k) (3<=n<=10): R==1 and Q identity")

    # 1c. Positive control: unicritical z^n - 1 (n=2..12)
    uni_ok = True
    for n in range(2, 13):
        P = [Fraction(-1)] + [Fraction(0)] * (n - 1) + [Fraction(1)]
        dP = poly_deriv(P)
        V, R = poly_divmod(poly_mul(P, P), dP)
        Q = poly_deriv(V)
        Q_exp = [Fraction(-2, n)] + [Fraction(0)] * (n - 1) + [Fraction(n + 1, n)]
        if R != [Fraction(1)] or Q != Q_exp:
            uni_ok = False
    check(uni_ok, "Positive control (z^n - 1, n=2..12): R==1 and Q = ((n+1)z^n - 2)/n")

    # 1d. Negative control 1: non-Shabat polynomial in K_3 (exact rational parameter a=1/2 -> 1-4a^6=15/16; use b=3/5, 4a^6=16/25 not rational, use general non-Shabat P(z) = z^3 + 3z - 2)
    P_nonshab = [Fraction(-2), Fraction(3), Fraction(0), Fraction(1)]
    _, R_nonshab = poly_divmod(poly_mul(P_nonshab, P_nonshab), poly_deriv(P_nonshab))
    check(len(R_nonshab) > 1, f"Negative control 1 (non-Shabat z^3+3z-2): deg(R)={len(R_nonshab)-1} != 0 (R != const, rejected as expected)")

    print("\n=== PART 2: SINGULARITY-FREE JOUKOWSKY INTEGRALS & BOUNDS (THEOREMS 2, 3, 4) ===")
    gl32_x, gl32_w = gauss_legendre(32)
    gl24_x, gl24_w = gauss_legendre(24)

    K_half = agm_K(math.sqrt(0.5))
    L_inf = (16.0 / math.pi) * K_half
    L_z2 = 4.0 * K_half
    check(abs(L_inf - (4.0 / math.pi) * L_z2) < 1e-14,
          f"Exact constant L_inf = (16/pi)K(1/sqrt(2)) = (4/pi)L(z^2-1) = {L_inf:.12f}")

    # Exact integral identity for C_beta = 2:
    # I_c1 + I_w2 = int_0^{pi/2} [2 sin(psi) asinh(sin(psi)) + 2 sin^2(psi)/sqrt(1+sin^2(psi))] dpsi = sqrt(2) K(1/sqrt(2))
    I_c1 = 0.0
    I_w2 = 0.0
    I_arsinh2 = 0.0
    mid = math.pi / 4.0
    rad = math.pi / 4.0
    for x, wt in zip(gl32_x, gl32_w):
        psi = mid + rad * x
        dpsi = rad * wt
        s = math.sin(psi)
        sq = math.sqrt(1.0 + s * s)
        I_c1 += 2.0 * s * math.asinh(s) * dpsi
        I_w2 += (2.0 * s * s / sq) * dpsi
        I_arsinh2 += (math.asinh(s) ** 2 / sq) * dpsi
    C_L = (8.0 * math.sqrt(2.0) / math.pi) * I_arsinh2
    C_beta = (math.sqrt(2.0) / K_half) * (I_c1 + I_w2)
    check(abs((I_c1 + I_w2) - math.sqrt(2.0) * K_half) < 1e-13 and abs(C_beta - 2.0) < 1e-13,
          f"Exact C_beta identity: I_c1+I_w2={I_c1+I_w2:.12f} == sqrt(2)K(1/sqrt(2))={math.sqrt(2)*K_half:.12f} => C_beta={C_beta:.12f}")
    print(f"       Exact C_L = {C_L:.12f}")

    # Evaluate Chebyshev family across n = 2..160
    ns = [2, 3, 4, 5, 6, 8, 10, 15, 20, 40, 80, 160]
    residuals_beta = []
    residuals_L = []
    all_bounds_ok = True
    for n in ns:
        m = cheb_joukowsky_metrics(n, gl32_x, gl32_w)
        # Check L(C_n) consistency between [0, pi/2]*4 and [0, 2pi]
        if abs(m["L"] - m["L_full"]) > 1e-12:
            all_bounds_ok = False
            failures.append(f"4-fold symmetry mismatch at n={n}")
        # Check E[Q_n] == 0
        if m["EQ_abs"] > 1e-12:
            all_bounds_ok = False
            failures.append(f"|E[Q_{n}]| = {m['EQ_abs']} > 1e-12")
        # Check 2^(-1/n) L_inf < L(C_n) < L_inf
        if not (L_inf * (2.0 ** (-1.0 / n)) < m["L"] < L_inf):
            all_bounds_ok = False
            failures.append(f"L(C_{n}) two-sided bound failed")
        # Check beta(C_n) > 1 (and == 2 at n=2, > 4/3 at n=3, > 1 >= 4/n for n>=4)
        if n == 2:
            if abs(m["beta"] - 2.0) > 1e-12 or abs(m["L"] - L_z2) > 1e-12:
                all_bounds_ok = False
                failures.append("n=2 exact match failed")
        elif n == 3:
            if not (m["beta"] > 4.0 / 3.0 and m["beta"] > 1.0):
                all_bounds_ok = False
                failures.append("n=3 variance bound failed")
        else:
            if not (m["beta"] > 1.0 and m["beta"] > 4.0 / n):
                all_bounds_ok = False
                failures.append(f"n={n} variance bound failed")
        # Check elementary hand bound n^2 C_1(n) > 1.25
        if not (n * n * m["C1"] > 1.25):
            all_bounds_ok = False
            failures.append(f"Hand bound n^2 C_1({n}) > 1.25 failed")

        res_b = n * n * (m["beta"] - 1.0) - 2.0 * math.log(n)
        res_l = n * n * (m["L_scaled"] - L_inf) - C_L * math.log(n)
        if n >= 20:
            residuals_beta.append((n, res_b))
            residuals_L.append((n, res_l))
        print(f"  n={n:3d}: L={m['L']:.10f}, |E[Q]|={m['EQ_abs']:.2e}, beta={m['beta']:.10f}, "
              f"n^2(b-1)-2ln(n)={res_b:+.6f}, n^2(2^(1/n)L-Linf)-CL*ln(n)={res_l:+.6f}")

    check(all_bounds_ok, "All L(C_n), |E[Q_n]|=0, beta(C_n)>max(1,4/n), and n^2 C_1(n)>1.25 bounds hold for n in [2..160]")

    # Verify IBP identity n*I_2(n) = pos_part + neg_part and N_-(n) < 2(sqrt(2)-1) for n = 2, 3, 4, 5, 8, 12
    ibp_ok = True
    bound_N = 2.0 * (math.sqrt(2.0) - 1.0)
    for n in [2, 3, 4, 5, 8, 12]:
        m = cheb_joukowsky_metrics(n, gl24_x, gl24_w)
        pos_p, neg_p, N_m = ibp_check_I2(n, gl24_x, gl24_w)
        lhs = n * n * m["C2"]  # = n * I_2(n)
        rhs = pos_p + neg_p
        if abs(lhs - rhs) > 1e-10 or not (0.0 < N_m < bound_N):
            ibp_ok = False
            failures.append(f"IBP or N_- bound failed at n={n}: lhs={lhs}, rhs={rhs}, N_m={N_m}")
    check(ibp_ok, f"IBP identity n*I_2(n) = pos + neg (tol 1e-10) and N_-(n) < 2(sqrt(2)-1) = {bound_N:.6f} for n=2,3,4,5,8,12")

    # Verify Theorem 4 O(1) stability of n^2(beta-1) - 2 log n across n = 20, 40, 80, 160
    rb_vals = [v for _, v in residuals_beta]
    rl_vals = [v for _, v in residuals_L]
    check(max(rb_vals) - min(rb_vals) < 0.08 and max(rl_vals) - min(rl_vals) < 0.08,
          f"Asymptotic O(1/n^2) residuals stabilized for n=20..160: beta-res spread={max(rb_vals)-min(rb_vals):.5f}, L-res spread={max(rl_vals)-min(rl_vals):.5f}")

    # Negative control 2: tampered constant C_beta_fake = 1.0 must drift by ~log(8) = 2.079 from n=20 to n=160
    rb_fake = [v + math.log(n) for n, v in residuals_beta]
    drift_fake = rb_fake[-1] - rb_fake[0]
    check(drift_fake > 2.0,
          f"Negative control 2 (tampered C_beta=1.0): residual drifts by +{drift_fake:.4f} (>2.0) on n=20..160 (rejected as expected)")

    # Negative control 3: tampered upper bound L(C_n) > L_inf must fail at every n
    tampered_L_ok = any(cheb_joukowsky_metrics(n, gl24_x, gl24_w)["L"] > L_inf for n in [2, 3, 5, 10])
    check(not tampered_L_ok, "Negative control 3 (tampered claim L(C_n) > L_inf): rejected at all tested n")

    # Positive control 2: exact Beta formula for L(z^n - 1) at n = 2..6
    beta_ctrl_ok = True
    for n in range(2, 7):
        L_uni_exact = (2.0 ** (1.0 / n)) * math.sqrt(math.pi) * math.gamma(1.0 / (2.0 * n)) / math.gamma((n + 1.0) / (2.0 * n))
        # Direct smooth integral: L(z^n - 1) = int_0^{2pi} |1 + e^{i phi}|^(1/n - 1) dphi
        # = 2 * 2^(1/n - 1) * int_0^pi (cos(phi/2))^(1/n - 1) dphi
        # Substitute cos(phi/2) = u^n => smooth!
        # Let t = pi - phi in [0, pi], sin(t/2) = u^n, t = 2 arcsin(u^n), dt = 2 n u^{n-1} / sqrt(1 - u^{2n}) du
        # Integral = 2 * 2^(1/n - 1) * int_0^1 u^{1-n} * 2 n u^{n-1} / sqrt(1 - u^{2n}) du = 2^(1/n + 1) * n * int_0^1 du / sqrt(1 - u^{2n})
        # Substitute u = sin(v) to smooth endpoint u = 1:
        val = 0.0
        for x, wt in zip(gl32_x, gl32_w):
            v = 0.25 * math.pi * (x + 1.0)
            dv = 0.25 * math.pi * wt
            u = math.sin(v)
            # 1 - u^{2n} = (1 - u^2) * sum_{j=0}^{n-1} u^{2j} = cos^2(v) * geom_sum
            gsum = sum(u ** (2 * j) for j in range(n))
            val += (1.0 / math.sqrt(gsum)) * dv
        L_uni_quad = (2.0 ** (1.0 / n + 1.0)) * n * val
        if abs(L_uni_exact - L_uni_quad) > 1e-12:
            beta_ctrl_ok = False
        if n >= 3 and not (cheb_joukowsky_metrics(n, gl24_x, gl24_w)["L"] < L_uni_exact):
            beta_ctrl_ok = False
    check(beta_ctrl_ok, "Positive control 2: L(z^n - 1) Gamma formula matches smooth quadrature (tol 1e-12) and strictly exceeds L(C_n) for n=3..6")

    dt = time.time() - t0
    print(f"\nCompleted in {dt:.2f}s | Failures: {len(failures)}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
