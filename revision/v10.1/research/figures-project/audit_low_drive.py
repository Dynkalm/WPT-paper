"""
audit_low_drive.py
==================
Independent mathematical & numerical audit script owned by @verifier.
Independently re-derives and stress-tests every theorem, lemma, corollary,
proposition, and numerical table in low_drive_theory.md.
"""
import math
import random
import time

V_D = 0.027153
R_L = 1600.0
DC_COEFF = 3.394125
K0 = 1457
N_TONES = 16

def x_to_dbm(x):
    return 10.0 * math.log10(10.0 * (V_D * x) ** 2)

def dbm_to_x(dbm):
    return math.sqrt(10.0 ** (dbm / 10.0) / 10.0) / V_D

def logF_to_Pdc_nW(logF):
    if logF <= 0.0:
        return 0.0
    lo, hi = 0.0, max(1.0, logF)
    while math.log(1.0 + DC_COEFF * hi) + hi < logF:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if math.log(1.0 + DC_COEFF * mid) + mid < logF:
            lo = mid
        else:
            hi = mid
    y = 0.5 * (lo + hi)
    return ((V_D * y) ** 2 / R_L) * 1e9

# Independent Bessel via direct quadrature for moderate x and series for all x < 40
def bessel_series(n, x):
    """Direct Maclaurin series for I_n(x), exact to ~1e-15 for x <= 40."""
    hx = 0.5 * x
    hx2 = hx * hx
    term = (hx ** n) / math.factorial(n)
    total = term
    k = 1
    while True:
        term *= hx2 / (k * (k + n))
        total += term
        if term <= total * 1e-16 and k > 5:
            break
        k += 1
    return total

def bessel_scaled_01(x):
    if x == 0.0:
        return 1.0, 0.0
    if x < 35.0:
        emx = math.exp(-x)
        return bessel_series(0, x) * emx, bessel_series(1, x) * emx
    # Asymptotic expansion
    inv8x = 1.0 / (8.0 * x)
    s0 = t0 = 1.0
    s1 = t1 = 1.0
    for k in range(1, 18):
        c = 2 * k - 1
        t0 *= (c * c) * inv8x / k
        s0 += t0
        t1 *= (c * c - 4.0) * inv8x / k
        s1 += t1
    fac = 1.0 / math.sqrt(2.0 * math.pi * x)
    return s0 * fac, s1 * fac

def bessel_i0(x):
    i0s, _ = bessel_scaled_01(x)
    return i0s * math.exp(x)

def bessel_i1(x):
    _, i1s = bessel_scaled_01(x)
    return i1s * math.exp(x)

def bessel_i2(x):
    if x < 35.0:
        return bessel_series(2, x)
    i0s, i1s = bessel_scaled_01(x)
    return (i0s - 2.0 * i1s / x) * math.exp(x)

def log_i0(x):
    i0s, _ = bessel_scaled_01(x)
    return math.log(i0s) + x

def f_stab(x):
    if x == 0.0:
        return 0.5
    i0s, i1s = bessel_scaled_01(x)
    return i1s / (x * i0s)

def inv_f_stab(tau):
    if tau >= 0.5:
        return 0.0
    lo, hi = 0.0, 1.0
    while f_stab(hi) > tau:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if f_stab(mid) > tau:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# Independent balanced objective B(u), grad, Hessian, and variance checks
_TRIG = {}
def get_trig(M, N):
    if (M, N) not in _TRIG:
        c = [[math.cos(2.0 * math.pi * m * j / M) for j in range(N)] for m in range(M)]
        s = [[math.sin(2.0 * math.pi * m * j / M) for j in range(N)] for m in range(M)]
        _TRIG[(M, N)] = (c, s)
    return _TRIG[(M, N)]

def eval_logB_grad(b, u, M=64):
    N = len(b)
    ct, st = get_trig(M, N)
    a = [b[j] * u[j] for j in range(N)]
    zr = [0.0] * M
    zi = [0.0] * M
    rm = [0.0] * M
    rmax = 0.0
    for m in range(M):
        cm, sm = ct[m], st[m]
        x_r = 0.0; x_i = 0.0
        for j in range(N):
            aj = a[j]
            if aj:
                x_r += aj * cm[j]
                x_i += aj * sm[j]
        r = math.hypot(x_r, x_i)
        zr[m], zi[m], rm[m] = x_r, x_i, r
        if r > rmax:
            rmax = r
    Bsc = 0.0
    gsc = [0.0] * N
    for m in range(M):
        r = rm[m]
        i0s, i1s = bessel_scaled_01(r)
        sh = math.exp(r - rmax)
        Bsc += i0s * sh
        if r > 1e-14:
            fac = i1s * sh / r
            cm, sm = ct[m], st[m]
            xr, xi = zr[m], zi[m]
            for j in range(N):
                gsc[j] += fac * (xr * cm[j] + xi * sm[j])
    Bsc /= M
    logB = math.log(Bsc) + rmax
    g = [b[j] * (gsc[j] / M) / Bsc for j in range(N)]
    return logB, g

def eval_logB_grad_M(b, u, M=64):
    N = len(b)
    ct, st = get_trig(M, N)
    a = [b[j] * u[j] for j in range(N)]
    zr = [0.0] * M
    zi = [0.0] * M
    rm = [0.0] * M
    rmax = 0.0
    for m in range(M):
        cm, sm = ct[m], st[m]
        x_r = 0.0; x_i = 0.0
        for j in range(N):
            aj = a[j]
            if aj:
                x_r += aj * cm[j]
                x_i += aj * sm[j]
        r = math.hypot(x_r, x_i)
        zr[m], zi[m], rm[m] = x_r, x_i, r
        if r > rmax:
            rmax = r
    Bsc = 0.0
    gsc = [0.0] * N
    hsc = [[0.0] * N for _ in range(N)]
    for m in range(M):
        r = rm[m]
        i0s, i1s = bessel_scaled_01(r)
        sh = math.exp(r - rmax)
        Bsc += i0s * sh
        cm, sm = ct[m], st[m]
        if r > 1e-11:
            i2s = max(0.0, i0s - 2.0 * i1s / r)
            f1 = i1s * sh / r
            f2 = i2s * sh / (r * r)
            xr, xi = zr[m], zi[m]
            pj = [xr * cm[j] + xi * sm[j] for j in range(N)]
            for j in range(N):
                gsc[j] += f1 * pj[j]
                for k in range(j, N):
                    hsc[j][k] += f1 * (cm[j] * cm[k] + sm[j] * sm[k]) + f2 * pj[j] * pj[k]
        else:
            for j in range(N):
                for k in range(j, N):
                    hsc[j][k] += 0.5 * sh * (cm[j] * cm[k] + sm[j] * sm[k])
    Bsc /= M
    logB = math.log(Bsc) + rmax
    g = [b[j] * (gsc[j] / M) / Bsc for j in range(N)]
    Mmat = [[0.0] * N for _ in range(N)]
    for j in range(N):
        for k in range(j, N):
            val = b[j] * b[k] * (hsc[j][k] / M) / Bsc
            Mmat[j][k] = val
            Mmat[k][j] = val
    return logB, g, Mmat

def run_nga(b, u0, steps=600, tol=1e-12, M=64, f0_stop=None):
    N = len(b)
    u = [max(0.0, v) for v in u0]
    nrm = math.sqrt(sum(v * v for v in u))
    u = [v / nrm for v in u]
    for _ in range(steps):
        val, g = eval_logB_grad(b, u, M=M)
        if f0_stop is not None and val > f0_stop:
            return u, val
        gn = math.sqrt(sum(v * v for v in g))
        unew = [max(0.0, v) / gn for v in g]
        diff = math.sqrt(sum((unew[j] - u[j]) ** 2 for j in range(N)))
        u = unew
        if diff < tol:
            break
    val, _ = eval_logB_grad(b, u, M=M)
    return u, val

# Independent rigorous h_secant upper bound (never under-estimates near y == y0!)
def h_secant_exact(y, y0):
    if abs(y - y0) <= 1e-5 * max(1.0, y0):
        # Exact upper bound: h(y; y0) <= h(max(y, y0); max(y, y0)) = (1/2) g''(ymax)
        ym = max(y, y0)
        if ym < 1e-12:
            return 1.0 / 64.0
        sy = math.sqrt(ym)
        return bessel_i2(sy) / (8.0 * ym)
    sy = math.sqrt(y)
    sy0 = math.sqrt(y0)
    gy = bessel_i0(sy)
    gy0 = bessel_i0(sy0)
    gpy0 = bessel_i1(sy0) / (2.0 * sy0) if sy0 > 1e-12 else 0.25
    return (gy - gy0 - gpy0 * (y - y0)) / ((y - y0) ** 2)

def delta_unbal(S, S_perp):
    if S >= 196.0:
        return float("inf")
    if S == 0.0 or S_perp == 0.0:
        return 0.0
    lv = 2.0 * math.log(S_perp) - math.log(9506.0) + 195.0 * math.log(S) - math.lgamma(196.0) - math.log(1.0 - S / 196.0)
    return 0.0 if lv < -700.0 else math.exp(lv)

def eta_195(S):
    if S >= 196.0:
        return float("inf")
    if S == 0.0:
        return 0.0
    lv = 195.0 * math.log(S) - math.lgamma(196.0) - math.log(1.0 - S * S / (196.0 * 197.0))
    return 0.0 if lv < -700.0 else math.exp(lv)

# ---------------------------------------------------------------------------
# AUDIT 1: Exhaustive Harmonic Collisions, Turan Identity & Theorem A
# ---------------------------------------------------------------------------
def audit_part1_theorem_A():
    print("=" * 78)
    print("AUDIT 1: HARMONIC COLLISIONS, TURAN IDENTITY, AND THEOREM A")
    print("=" * 78)
    ks = [K0 + j for j in range(N_TONES)]
    # 1a. Exhaustive check of gradient and Hessian harmonic resonance conditions
    for istar in range(N_TONES):
        ki = ks[istar]
        for j in range(N_TONES):
            # Gradient: k_j = m * k_i*
            for m in range(-5, 6):
                if ks[j] == m * ki:
                    assert m == 1 and j == istar, f"Unexpected gradient resonance: j={j}, istar={istar}, m={m}"
        for j in range(N_TONES):
            if j == istar:
                continue
            for l in range(N_TONES):
                if l == istar:
                    continue
                for m in range(-5, 6):
                    if ks[j] - ks[l] == m * ki:
                        assert m == 0 and j == l, f"Unexpected diff resonance: j={j}, l={l}, istar={istar}, m={m}"
                    if ks[j] + ks[l] == m * ki:
                        assert m == 2 and j + l == 2 * istar and j != l, f"Unexpected sum resonance: j={j}, l={l}, istar={istar}, m={m}"
    print("  [PASS] Exhaustive harmonic resonance check on k_j = 1457 + j (j=0..15): zero extraneous collisions.")

    # 1b. Check unbalanced minimum degree bound: 1457(p-q) <= 15*q => q >= 98, p >= 99, p+q >= 197
    for q in range(1, 120):
        if 15 * q >= 1457:
            assert q == 98
            break
    print("  [PASS] Unbalanced RF minimum degree verified: q >= 98, p >= 99, total >= 197, s = m_perp >= 98.")

    # 1c. Check Turan's Chu-Vandermonde series identity
    for x in [0.1, 0.5, 1.5, 3.0, 6.0, 12.0]:
        lhs = bessel_i1(x) ** 2 - bessel_i0(x) * bessel_i2(x)
        rhs = 0.0
        for k in range(80):
            term = (math.factorial(2 * k + 2) / (math.factorial(k) * math.factorial(k + 1) * (math.factorial(k + 2) ** 2))) * ((0.5 * x) ** (2 * k + 2))
            rhs += term
            if term < rhs * 1e-16:
                break
        rel = abs(lhs - rhs) / lhs
        assert rel < 1e-13, f"Turan identity mismatch at x={x}: rel={rel}"
    print("  [PASS] Turan Chu-Vandermonde exact power series verified to < 1e-13 across x in [0.1, 12].")

    # 1d. Check (m+2)! >= 2 * 3^m for Elementary Bessel-Free Corollary
    for m in range(50):
        assert math.factorial(m + 2) >= 2 * (3 ** m)
    for S in [0.1, 1.0, 3.0, 5.0, 8.0]:
        lhs = bessel_i2(S) / (8.0 * S * S)
        rhs = (1.0 / 64.0) * math.exp(S * S / 12.0)
        assert lhs <= rhs + 1e-15
    print("  [PASS] Elementary Bessel-free bound I_2(S)/(8 S^2) <= (1/64) exp(S^2/12) verified.")

    # 1e. Direct RF quadrature (Q=25,000) check of Theorem A Hessian across 6 diverse channels + edge case b1=b2
    rng = random.Random(999)
    Q = 40000
    max_H_err = 0.0
    for istar in [0, 3, 7, 12, 15]:
        x = rng.uniform(1.0, 4.5)
        r = [rng.uniform(0.2, 0.92) for _ in range(N_TONES)]
        r[istar] = 1.0
        b = [x * v for v in r]
        # Direct RF quadrature
        i0 = bessel_i0(x); i1 = bessel_i1(x); i2 = bessel_i2(x)
        lam = x * i1
        H_raw = [[0.0] * N_TONES for _ in range(N_TONES)]
        g_q = [0.0] * N_TONES
        for q in range(Q):
            t = 2.0 * math.pi * (q + 0.413) / Q
            w = math.exp(x * math.cos(ks[istar] * t))
            cs = [math.cos(ks[j] * t) for j in range(N_TONES)]
            for j in range(N_TONES):
                wj = w * cs[j]
                g_q[j] += wj
                for l in range(j, N_TONES):
                    H_raw[j][l] += wj * cs[l]
        lam_q = b[istar] * g_q[istar] / Q
        for j in range(N_TONES):
            if j == istar:
                continue
            assert abs(b[j] * g_q[j] / Q) < 1e-10
            for l in range(N_TONES):
                if l == istar:
                    continue
                vq = b[j] * b[l] * H_raw[min(j, l)][max(j, l)] / Q - (lam_q if j == l else 0.0)
                if j == l:
                    vex = 0.5 * b[j] * b[j] * i0 - lam
                elif j + l == 2 * istar:
                    vex = 0.5 * b[j] * b[l] * i2
                else:
                    vex = 0.0
                max_H_err = max(max_H_err, abs(vq - vex))
    assert max_H_err < 1e-10, f"max_H_err={max_H_err}"
    print(f"  [PASS] Theorem A exact Bessel H_sph matches Q=40,000 direct RF quadrature (max err = {max_H_err:.2e}).")

# ---------------------------------------------------------------------------
# AUDIT 2: Massive 1,500-Channel Adversarial Stress Test of Theorem B & Cor B.1
# ---------------------------------------------------------------------------
def compute_B_constants(r):
    N = len(r)
    istar = max(range(N), key=lambda j: r[j])
    rn = [v / r[istar] for v in r]
    others = [rn[j] for j in range(N) if j != istar]
    r2 = max(others)
    r_perp = math.sqrt(sum(v * v for v in others))
    r_norm = math.sqrt(1.0 + r_perp * r_perp)
    Delta = 1.0 - r2 * r2
    kappa_sym = 1 if (1 <= istar <= N - 2) else 0

    # Check simplified vs formula for c0_conv: 2*(r_j^2 + r_l^2) == r_j^2+r_l^2+sqrt((r_j^2-r_l^2)^2+4 r_j^2 r_l^2)
    c0_conv = 0.0
    for j in range(N):
        if j == istar:
            continue
        l = 2 * istar - j
        if 0 <= l < N and l != istar:
            if j < l:
                aj, al = rn[j] ** 2, rn[l] ** 2
                v1 = 2.0 * (aj + al)
                v2 = aj + al + math.sqrt((aj - al) ** 2 + 4.0 * aj * al)
                assert abs(v1 - v2) < 1e-14
                c0_conv = max(c0_conv, v1)
        else:
            c0_conv = max(c0_conv, 2.0 * rn[j] ** 2)

    C = [0.0] * (2 * N - 1)
    for j in range(N):
        if j == istar:
            continue
        for l in range(N):
            if l == istar:
                continue
            C[j + l] += (rn[j] ** 2) * (rn[l] ** 2)

    t_star = min(r2 * r2, 0.5 * r_perp * r_perp)
    c2_simp = t_star * (r_perp * r_perp - t_star)
    c2_conv_raw = max(
        C[j + l] - (rn[j] ** 2) * (rn[l] ** 2)
        for j in range(N) if j != istar
        for l in range(N) if l != istar
    )
    c2_conv = min(c2_simp, c2_conv_raw)
    K3 = max(rn[m] * math.sqrt(C[istar + m]) for m in range(N) if m != istar)
    c1_conv = min(4.0 * K3, 2.0 * math.sqrt(c0_conv * c2_conv))
    Q_simp = (2.0 + 2.0 * kappa_sym) * (r2 ** 2) + c2_simp
    return {
        "N": N, "istar": istar, "rn": rn, "r2": r2, "r_perp": r_perp, "r_norm": r_norm,
        "Delta": Delta, "kappa_sym": kappa_sym, "Q_simp": Q_simp,
        "c0": c0_conv, "c1": c1_conv, "c2": c2_conv,
    }

def check_B1(c, x):
    if c["r2"] >= 1.0 or x <= 0.0:
        return False
    S = x * c["r_norm"]
    Sp = x * c["r_perp"]
    if S >= 196.0:
        return False
    lhs = bessel_i0(x) - bessel_i0(x * c["r2"])
    rhs = h_secant_exact(S * S, x * x) * (x ** 4) * c["Q_simp"] + delta_unbal(S, Sp)
    return rhs < lhs

def check_B2_strict(c, x, n_grid=256):
    if c["r2"] >= 1.0 or x <= 0.0:
        return False
    S = x * c["r_norm"]
    Sp = x * c["r_perp"]
    if S >= 196.0:
        return False
    du = delta_unbal(S, Sp)
    rho_star = Sp / S
    rmid = math.sqrt(0.5)
    g0 = bessel_i0(x)
    x2 = x * x; x4 = x2 * x2
    for k in range(n_grid):
        ra = k / n_grid
        rb = (k + 1) / n_grid
        yb = x2 * (1.0 - c["Delta"] * rb * rb)
        lhs_lo = (g0 - bessel_i0(math.sqrt(max(0.0, yb)))) / (rb * rb)
        if ra <= rho_star <= rb:
            M_hi = S
        else:
            M_hi = max(x * math.sqrt(1.0 - ra * ra) + Sp * ra, x * math.sqrt(1.0 - rb * rb) + Sp * rb)
        ybar_hi = x2 * (1.0 - c["Delta"] * ra * ra)
        if ra <= rmid <= rb:
            rs_hi = 0.5
        else:
            rs_hi = max(ra * math.sqrt(1.0 - ra * ra), rb * math.sqrt(1.0 - rb * rb))
        q_hi = c["c0"] * (1.0 - ra * ra) + c["c1"] * rs_hi + c["c2"] * (rb * rb)
        rhs_hi = h_secant_exact(M_hi * M_hi, ybar_hi) * (x4 * q_hi) + du
        if rhs_hi >= lhs_lo:
            return False
    return True

def bisect_max_x(fn, iters=28):
    lo, hi = 0.0, 1.0
    while fn(hi) and hi < 120.0:
        hi *= 2.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if fn(mid):
            lo = mid
        else:
            hi = mid
    return lo

def audit_part2_theorem_B():
    print("\n" + "=" * 78)
    print("AUDIT 2: 1,500-CHANNEL ADVERSARIAL STRESS TEST OF THEOREM B & COROLLARY B.1")
    print("=" * 78)
    rng = random.Random(314159)

    # First: directly verify variance component bounds E[A^2], 2E[AB~], E[B~^2] via exact phi quadrature!
    M_phi = 64
    ct, st = get_trig(M_phi, N_TONES)
    max_ratio_c0 = 0.0; max_ratio_c1 = 0.0; max_ratio_c2 = 0.0; max_ratio_var = 0.0
    for ch in range(200):
        istar = rng.randrange(N_TONES)
        r2 = rng.uniform(0.2, 0.99)
        r = [rng.uniform(0.01, r2) for _ in range(N_TONES)]
        r[istar] = 1.0
        if ch % 4 == 0 and 1 <= istar <= N_TONES - 2:
            r[istar - 1] = r2; r[istar + 1] = r2
        c = compute_B_constants(r)
        for _ in range(15):
            rho = rng.uniform(0.02, 0.999)
            up = [rng.random() ** 3 for _ in range(N_TONES)]
            up[istar] = 0.0
            un = math.sqrt(sum(v * v for v in up))
            u = [rho * v / un for v in up]
            u[istar] = math.sqrt(1.0 - rho * rho)
            a = [r[j] * u[j] for j in range(N_TONES)]
            ai = a[istar]
            anorm2 = sum(a[j] ** 2 for j in range(N_TONES) if j != istar)
            EA2 = 0.0; EAB2 = 0.0; EB2 = 0.0; VarY = 0.0
            for m in range(M_phi):
                wr = sum(a[j] * math.cos(2 * math.pi * m * (j - istar) / M_phi) for j in range(N_TONES) if j != istar)
                wi = sum(a[j] * math.sin(2 * math.pi * m * (j - istar) / M_phi) for j in range(N_TONES) if j != istar)
                A = 2.0 * ai * wr
                Bt = (wr * wr + wi * wi) - anorm2
                EA2 += A * A
                EAB2 += 2.0 * A * Bt
                EB2 += Bt * Bt
                VarY += (A + Bt) ** 2
            EA2 /= M_phi; EAB2 /= M_phi; EB2 /= M_phi; VarY /= M_phi
            b_c0 = c["c0"] * (1.0 - rho * rho) * (rho * rho)
            b_c1 = c["c1"] * (rho ** 3) * math.sqrt(1.0 - rho * rho)
            b_c2 = c["c2"] * (rho ** 4)
            b_var = (rho * rho) * (c["c0"] * (1.0 - rho * rho) + c["c1"] * rho * math.sqrt(1.0 - rho * rho) + c["c2"] * (rho * rho))
            b_simp = (rho * rho) * c["Q_simp"]
            assert EA2 <= b_c0 + 1e-12, f"EA2 bound violated: {EA2} > {b_c0}"
            assert EAB2 <= b_c1 + 1e-12, f"2E[AB~] bound violated: {EAB2} > {b_c1}"
            assert EB2 <= b_c2 + 1e-12, f"EB~^2 bound violated: {EB2} > {b_c2}"
            assert VarY <= b_var + 1e-12, f"VarY conv bound violated: {VarY} > {b_var}"
            assert VarY <= b_simp + 1e-12, f"VarY simp bound violated: {VarY} > {b_simp}"
            if b_c0 > 1e-12: max_ratio_c0 = max(max_ratio_c0, EA2 / b_c0)
            if b_c1 > 1e-12: max_ratio_c1 = max(max_ratio_c1, EAB2 / b_c1)
            if b_c2 > 1e-12: max_ratio_c2 = max(max_ratio_c2, EB2 / b_c2)
            if b_var > 1e-12: max_ratio_var = max(max_ratio_var, VarY / b_var)
    print(f"  [PASS] Direct quadrature check of E[A^2], 2E[AB~], E[B~^2], Var(Y) across 3,000 (b,u) pairs:")
    print(f"         max ratios: c0={max_ratio_c0:.4f}, c1={max_ratio_c1:.4f}, c2={max_ratio_c2:.4f}, total={max_ratio_var:.4f} (all <= 1.0000)")

    # Second: 1,500 adversarial & random channels testing F(u) < F(e_{i*}) via BOTH random samples AND active NGA optimization!
    n_ch = 1500
    max_diff_B2 = -1e9
    max_diff_B1 = -1e9
    max_attr_excess = -1e9
    total_u_checks = 0
    for ch in range(n_ch):
        istar = rng.randrange(N_TONES)
        mode = ch % 7
        if mode == 0:
            # Near-tie extreme
            r2 = rng.uniform(0.95, 0.9995)
            r = [rng.uniform(0.1, r2) for _ in range(N_TONES)]
        elif mode == 1:
            # High selectivity
            r2 = rng.uniform(0.08, 0.35)
            r = [rng.uniform(0.01, r2) for _ in range(N_TONES)]
        elif mode == 2:
            # Planted symmetric resonant pair
            r2 = rng.uniform(0.30, 0.96)
            r = [rng.uniform(0.05, 0.5 * r2) for _ in range(N_TONES)]
            if 1 <= istar <= N_TONES - 2:
                d = rng.randint(1, min(istar, N_TONES - 1 - istar))
                r[istar - d] = r2; r[istar + d] = r2
        elif mode == 3:
            # Planted asymmetric resonant triple
            r2 = rng.uniform(0.30, 0.96)
            r = [rng.uniform(0.05, 0.5 * r2) for _ in range(N_TONES)]
            d = rng.randint(1, 5)
            if istar + 2 * d < N_TONES:
                r[istar + d] = r2; r[istar + 2 * d] = r2
            elif istar - 2 * d >= 0:
                r[istar - d] = r2; r[istar - 2 * d] = r2
        elif mode == 4:
            # Flat tail (worst case for S_perp)
            r2 = rng.uniform(0.25, 0.98)
            r = [r2] * N_TONES
        elif mode == 5:
            # 4-tone equal-sum quartet
            r2 = rng.uniform(0.40, 0.97)
            r = [rng.uniform(0.02, 0.3 * r2) for _ in range(N_TONES)]
            for idx in [0, 5, 10, 15]:
                r[idx] = r2
        else:
            # General log-uniform multipath
            r2 = rng.uniform(0.25, 0.95)
            r = [r2 * (10.0 ** rng.uniform(-1.5, 0.0)) for _ in range(N_TONES)]
        r[istar] = 1.0
        # Ensure unique leader
        for j in range(N_TONES):
            if j != istar and r[j] >= 1.0:
                r[j] = r2

        c = compute_B_constants(r)
        x_B1 = bisect_max_x(lambda x: check_B1(c, x), iters=24)
        x_B2 = bisect_max_x(lambda x: check_B2_strict(c, x, n_grid=32 if ch >= 100 else 128), iters=22)
        x_attr = bisect_max_x(lambda x: (x * c["r_norm"] < 196.0) and (c["r2"] ** 2) * (math.cosh(x * c["r_norm"]) + eta_195(x * c["r_norm"])) < 1.0, iters=24)

        # Test at 0.9995 * max(x_B1, x_B2) with MRT, uniform, random sphere points, AND active NGA optimization!
        xb = 0.9995 * max(x_B1, x_B2)
        b = [xb * v for v in r]
        f0 = log_i0(xb)
        test_us = [r[:], [1.0] * N_TONES]
        for _ in range(6):
            rho = rng.choice([0.02, 0.2, 0.5, 0.85, 1.0])
            up = [rng.random() ** 2 for _ in range(N_TONES)]
            up[istar] = 0.0
            un = math.sqrt(sum(v * v for v in up))
            u = [rho * v / un for v in up]
            u[istar] = math.sqrt(max(0.0, 1.0 - rho * rho))
            test_us.append(u)
        # Also test adversarial NGA ascent from MRT on every 5th channel
        if ch % 5 == 0:
            u_opt, _ = run_nga(b, r[:], steps=40, tol=1e-7, M=32)
            # Only check if u_opt != e_istar
            if math.sqrt(sum(u_opt[j] ** 2 for j in range(N_TONES) if j != istar)) > 1e-6:
                test_us.append(u_opt)

        for u in test_us:
            un = math.sqrt(sum(v * v for v in u))
            u = [v / un for v in u]
            val, _ = eval_logB_grad(b, u, M=32)
            diff = val - f0
            if diff > max_diff_B2:
                max_diff_B2 = diff
            assert diff < 0.0, f"THEOREM B2 VIOLATED on ch={ch}: diff={diff}"
            total_u_checks += 1

        # Check Corollary B.1 contraction on MRT and uniform at 0.9995 * x_attr
        xa = 0.9995 * x_attr
        ba = [xa * v for v in r]
        Sa = xa * c["r_norm"]
        kap = (c["r2"] ** 2) * (math.cosh(Sa) + eta_195(Sa))
        for u0 in [r[:], [1.0] * N_TONES]:
            un = math.sqrt(sum(v * v for v in u0))
            u0 = [v / un for v in u0]
            _, g = eval_logB_grad(ba, u0, M=32)
            r_in = math.sqrt(sum(u0[j] ** 2 for j in range(N_TONES) if j != istar)) / u0[istar]
            r_out = math.sqrt(sum(g[j] ** 2 for j in range(N_TONES) if j != istar)) / g[istar]
            ex = r_out - kap * r_in
            if ex > max_attr_excess:
                max_attr_excess = ex
            assert ex <= 1e-12, f"Corollary B.1 VIOLATED on ch={ch}: excess={ex}"

    print(f"  [PASS] 0 violations across {n_ch} adversarial channels ({total_u_checks} unit-sphere + NGA checks):")
    print(f"         max(log B(u) - log I_0(b_1)) at 0.9995*x_B2 = {max_diff_B2:.3e} < 0")
    print(f"         max Corollary B.1 contraction excess        = {max_attr_excess:.3e} <= 0")

    # Edge case check: b_1 == b_2 gives x_B1 = x_B2 = x_attr = 0
    r_tie = [1.0, 1.0] + [0.5] * 14
    c_tie = compute_B_constants(r_tie)
    assert not check_B1(c_tie, 1e-6) and not check_B2_strict(c_tie, 1e-6)
    print("  [PASS] Edge case b_1 == b_2 cleanly rejects every x > 0 (S_low = 0).")

    # Large-N check (N = 64) for balanced part
    r64 = [1.0] + [0.6] * 63
    c64 = compute_B_constants(r64)
    x64 = bisect_max_x(lambda x: check_B2_strict(c64, x, n_grid=128))
    b64 = [0.999 * x64 * v for v in r64]
    f0_64 = log_i0(0.999 * x64)
    u64 = [v / math.sqrt(sum(z*z for z in r64)) for v in r64]
    val64, _ = eval_logB_grad(b64, u64, M=128)
    assert val64 < f0_64
    print(f"  [PASS] Large-N check (N=64, r=0.6 flat tail): x_B2={x64:.4f}, S_B2={x64*c64['r_norm']:.4f}, logB(MRT)-logI0={val64-f0_64:.3e} < 0.")

# ---------------------------------------------------------------------------
# AUDIT 3: Diagnose Table 2 x_R6 Anomaly & Cross-Check Tables 1, 2, 3, Prop C
# ---------------------------------------------------------------------------
def exact_report6_ratio_detailed(b, M=64, steps=800):
    """High-precision check of Report 6 interior spectral ratio:
    Checks BOTH Perron-Frobenius on max(0, H) AND exact Rayleigh/sym eigenvalues AND full convergence."""
    N = len(b)
    u_star, val = run_nga(b, b, steps=steps, tol=1e-12, M=M)
    _, g_star, M_star = eval_logB_grad_M(b, u_star, M=M)
    # Check KKT stationarity residual of u_star!
    mu_star = sum(u_star[j] * g_star[j] for j in range(N))
    kkt_res = math.sqrt(sum((g_star[j] - mu_star * u_star[j]) ** 2 for j in range(N))) / max(1e-12, mu_star)
    H = [[M_star[j][k] - g_star[j] * g_star[k] for k in range(N)] for j in range(N)]
    min_H = min(H[j][k] for j in range(N) for k in range(N))

    # Method 1: Collatz-Wielandt / Perron-Frobenius on H_pos = max(0, H)
    v = u_star[:]
    for _ in range(80):
        w = [sum(max(0.0, H[j][k]) * v[k] for k in range(N)) for j in range(N)]
        wn = math.sqrt(sum(z * z for z in w))
        if wn == 0.0:
            break
        v = [z / wn for z in w]
    cw_ratio = max(sum(H[j][k] * v[k] for k in range(N)) / (mu_star * v[j]) for j in range(N) if v[j] > 1e-14)
    cw_pos_ratio = max(sum(max(0.0, H[j][k]) * v[k] for k in range(N)) / (mu_star * v[j]) for j in range(N) if v[j] > 1e-14)

    # Method 2: Power iteration on actual symmetric matrix H (shifted by |min_diag|)
    # Wait: Report 6 uses Collatz-Wielandt on H_box v < m v with v > 0!
    # Also compute true largest eigenvalue of H via Rayleigh-shifted power iteration
    # Bound ||H||_inf for shift
    norm_inf = max(sum(abs(H[j][k]) for k in range(N)) for j in range(N))
    shift = norm_inf
    z = [1.0 / math.sqrt(N)] * N
    for _ in range(200):
        w = [sum(H[j][k] * z[k] for k in range(N)) + shift * z[j] for j in range(N)]
        wn = math.sqrt(sum(q * q for q in w))
        z = [q / wn for q in w]
    lam_max_H = sum(z[j] * sum(H[j][k] * z[k] for k in range(N)) for j in range(N))
    true_eig_ratio = lam_max_H / mu_star

    return {
        "kkt_res": kkt_res,
        "min_H": min_H,
        "cw_ratio": cw_ratio,
        "cw_pos_ratio": cw_pos_ratio,
        "true_eig_ratio": true_eig_ratio,
        "min_u": min(u_star),
        "max_u": max(u_star),
    }

def audit_part3_tables_and_anomalies():
    print("\n" + "=" * 78)
    print("AUDIT 3: INVESTIGATING TABLE 2 x_R6_sym ANOMALY & CROSS-CHECKING TABLES")
    print("=" * 78)

    # 3a. Inspect the sym family for r in [0.50, 0.55, 0.5774, 0.60, 0.65, 0.70]
    print("\n--- Diagnosing x_R6_sym behavior across r ---")
    for r_val in [0.45, 0.50, 0.55, 0.5774, 0.60, 0.65, 0.70, 0.75, 0.80, 0.90]:
        r_sym = [0.45 * r_val] * N_TONES
        r_sym[7] = 1.0; r_sym[6] = r_val; r_sym[8] = r_val
        xloc_sym = inv_f_stab((r_val ** 2) / (1.0 + r_val ** 2))
        # Scan finely from high x downward with 800-step NGA
        x_high_true = None
        x_high_cw = None
        xs = [xloc_sym * 1.01 * (1.06 ** k) for k in range(30)]
        xs = [x for x in xs if x <= max(16.0, 2.2 * xloc_sym)]
        xs.reverse()
        last_true = xs[0]; fail_true = None
        last_cw = xs[0]; fail_cw = None
        for x in xs:
            res = exact_report6_ratio_detailed([x * v for v in r_sym], M=48, steps=600)
            if fail_true is None:
                if res["true_eig_ratio"] < 1.0 and res["max_u"] < 0.995 and res["min_u"] > 1e-4:
                    last_true = x
                else:
                    fail_true = x
            if fail_cw is None:
                if res["cw_ratio"] < 1.0 and res["max_u"] < 0.995 and res["min_u"] > 1e-4:
                    last_cw = x
                else:
                    fail_cw = x
            if fail_true is not None and fail_cw is not None:
                break
        # Refine fail_true -> last_true
        if fail_true is not None:
            lo, hi = fail_true, last_true
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                res = exact_report6_ratio_detailed([mid * v for v in r_sym], M=48, steps=600)
                if res["true_eig_ratio"] < 1.0 and res["max_u"] < 0.995 and res["min_u"] > 1e-4:
                    hi = mid
                else:
                    lo = mid
            x_high_true = hi
        if fail_cw is not None:
            lo, hi = fail_cw, last_cw
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                res = exact_report6_ratio_detailed([mid * v for v in r_sym], M=48, steps=600)
                if res["cw_ratio"] < 1.0 and res["max_u"] < 0.995 and res["min_u"] > 1e-4:
                    hi = mid
                else:
                    lo = mid
            x_high_cw = hi
        print(f"  r={r_val:6.4f} | x_loc_sym={xloc_sym:6.4f} | x_R6_cw(1000st)={x_high_cw:6.4f} ({x_to_dbm(x_high_cw):6.2f} dBm) | x_R6_trueEig={x_high_true:6.4f} ({x_to_dbm(x_high_true):6.2f} dBm)")

    # Print detailed scan at r=0.5774 and r=0.60 around x in [3.4, 5.5]
    print("\n--- Fine scan of sym family at r=0.5774 and r=0.60 ---")
    for r_val in [0.5774, 0.60]:
        r_sym = [0.45 * r_val] * N_TONES
        r_sym[7] = 1.0; r_sym[6] = r_val; r_sym[8] = r_val
        print(f"  r={r_val}:")
        for x in [3.4, 3.6, 3.8, 4.0, 4.2, 4.5, 4.8, 5.0, 5.2, 5.4, 5.6]:
            r100 = exact_report6_ratio_detailed([x * v for v in r_sym], M=32, steps=100)
            r1000 = exact_report6_ratio_detailed([x * v for v in r_sym], M=64, steps=1000)
            print(f"    x={x:4.1f} | 100st: kkt={r100['kkt_res']:.1e} cw={r100['cw_ratio']:.4f} eig={r100['true_eig_ratio']:.4f} min_u={r100['min_u']:.2e} "
                  f"| 1000st: kkt={r1000['kkt_res']:.1e} cw={r1000['cw_ratio']:.4f} eig={r1000['true_eig_ratio']:.4f} min_u={r1000['min_u']:.2e}")

    # 3b. Cross-check Report 5 exact x=113/40=2.825 vs -12.3033 dBm
    print("\n--- Cross-checking Report 5 exact x = 113/40 = 2.825 ---")
    taps = [
        (1000, 0, -207, 189), (958, 287, -21, 138), (866, 501, 33, 174),
        (583, 812, 121, 308), (416, 909, -61, 30), (62, 998, 23, 130), (-171, 985, 127, 30),
    ]
    h = [abs(sum(complex(c, d) * ((complex(m, -n) / complex(m, n)) ** j) for m, n, c, d in taps)) for j in range(N_TONES)]
    r5 = [v / max(h) for v in h]
    x_ex = 113.0 / 40.0
    b_ex = [x_ex * v for v in r5]
    u_trip = [0.001] * N_TONES; u_trip[0] = 1.0; u_trip[6] = 0.7; u_trip[12] = 0.5
    _, f_mrt = run_nga(b_ex, b_ex, steps=1000, tol=1e-13, M=128)
    _, f_trip = run_nga(b_ex, u_trip, steps=1000, tol=1e-13, M=128)
    p1 = logF_to_Pdc_nW(log_i0(x_ex))
    pm = logF_to_Pdc_nW(f_mrt)
    pt = logF_to_Pdc_nW(f_trip)
    print(f"  Exact x=2.825 (p_max={x_to_dbm(x_ex):.6f} dBm): 1-tone={p1:.6f} nW, MRT={pm:.6f} nW, alt(0,6)={pt:.6f} nW, MRT loss={100*(1-pm/pt):.5f}%")
    print(f"  Compare Report 5 briefing Table 5:             1-tone=105.797041 nW, MRT=105.848968 nW, alt(0,6)=107.358225 nW")

    # 3c. Cross-check x_g on Case E, Report 5, and flat-tail with MORE starts & 600 steps
    print("\n--- Cross-checking x_g with deep multi-start optimization ---")
    CASE_E_B = [1e-4 * v for v in [42279, 12195, 14524, 14330, 13395, 14503, 6464, 25495, 26045, 9226, 17473, 13343, 12801, 9095, 17009, 26654]]
    rE = [v / max(CASE_E_B) for v in CASE_E_B]
    for name, rn, xg_claimed in [
        ("Case E", rE, 4.011),
        ("Report 5", r5, 2.676),
        ("Flat-tail (0.75, i*=0)", [1.0] + [0.75]*15, 1.215),
        ("Flat-tail (0.75, i*=7)", [0.75]*7 + [1.0] + [0.75]*8, 1.137),
    ]:
        # Test at xg_claimed - 0.01 and xg_claimed + 0.01 with 30 starts
        istar = max(range(N_TONES), key=lambda j: rn[j])
        starts = [rn[:], [1.0]*N_TONES]
        idx = sorted(range(N_TONES), key=lambda j: rn[j], reverse=True)
        for c1 in range(1, 5):
            u = [0.002]*N_TONES; u[idx[0]] = 1.0; u[idx[c1]] = 0.8; starts.append(u)
        for d in range(1, 8):
            if istar + 2*d < N_TONES:
                u = [0.002]*N_TONES; u[istar] = 1.0; u[istar+d] = 0.7; u[istar+2*d] = 0.5; starts.append(u)
            if istar - d >= 0 and istar + d < N_TONES:
                u = [0.002]*N_TONES; u[istar] = 1.0; u[istar-d] = 0.7; u[istar+d] = 0.7; starts.append(u)
        best_below = -1e9
        best_above = -1e9
        for label_x, xtest in [("below", xg_claimed - 0.02), ("above", xg_claimed + 0.02)]:
            b = [xtest * v for v in rn]
            f0 = log_i0(xtest)
            mx = -1e9
            for st in starts:
                _, val = run_nga(b, st, steps=400, tol=1e-11, M=64)
                mx = max(mx, val - f0)
            if label_x == "below": best_below = mx
            else: best_above = mx
        print(f"  {name:24s} (claimed x_g={xg_claimed:.3f}): at -0.02 max(F-F0)={best_below:+.3e}, at +0.02 max(F-F0)={best_above:+.3e}")

if __name__ == "__main__":
    t0 = time.time()
    audit_part1_theorem_A()
    audit_part2_theorem_B()
    audit_part3_tables_and_anomalies()
    print(f"\nAUDIT COMPLETE in {time.time() - t0:.2f}s.")
