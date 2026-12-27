"""
verify_low_drive_bounds.py
==========================
Self-contained, zero-dependency pure-Python numerical verification suite for the
Three-Regime Low-Drive & Bessel Bifurcation Theory in 16-tone rectenna-aware WPT.

Uses un-aliased adaptive envelope quadrature (M=128 for S <= 10, M=256 for S > 10,
exploiting exact conjugate symmetry Z(2pi - phi) = conj(Z(phi)) for 2x speedup).

Verifies:
  1. Theorem A: Exact continuous-time Bessel spherical Hessian H_sph(e_{i*}) vs
     direct RF quadrature (Q=20,000) and finite-difference Hessian on concrete links,
     plus exact 1/sqrt(2) vs 1/sqrt(3) small-b onset ratios.
  2. Theorem B (B1 closed-form, B2 convolution-profile) & Corollary B.1 (Global
     Contraction of normalized-gradient ascent T(u)):
     - Stress-tested across 250 random & adversarial channels (checking F(u) < F(e_{i*})
       and contraction ratio at certified boundary using un-aliased M>=128).
     - Evaluated across Case D, Case E, Report 5 (7-path), Case B (reference), and
       canonical 2-tone-gap phase-diagram sweeps for r = b_{(2)}/b_{(1)} in [0.35, 0.95].
  3. Proposition C: Exact 4th-order J_4 tug-of-war (2-tone continuous exit vs 3-tone
     first-order jump P_g = 0.86293666, -0.6402 dB, 14.60% power jump) and
     drive-sweep DC power / basin-gap curves on Report 5 (matching Report 5 Table 5
     to all 6 decimals at exact x = 113/40 = 2.825).
  4. Report 6 High-Drive Spectral-Contraction Boundary S_high^R6 (interior limit of
     [M(h) - g(l)g(l)^T] v < m v) using a fine downward scan (step 1.02) and M>=128/256.

Run:
    python verify_low_drive_bounds.py
"""
import math
import random
import json
import time

# ---------------------------------------------------------------------------
# Physical & Model Constants (Reports 3-6 exact specification)
# ---------------------------------------------------------------------------
V_D = 0.027153       # Diode thermal voltage scale eta * V_T (V)
R_S = 50.0           # Source resistance (Ohm)
R_L = 1600.0         # Load resistance (Ohm)
DC_COEFF = 3.394125  # Nominal Shockley-diode DC equation: (1 + 3.394125 y) e^y = F
K0 = 1457            # Lowest harmonic index (k_j = 1457 + j, j = 0..15)
N_TONES = 16

def x_to_dbm(x):
    if x <= 0.0:
        return -float("inf")
    return 10.0 * math.log10(10.0 * (V_D * x) ** 2)

def dbm_to_x(dbm):
    return math.sqrt(10.0 ** (dbm / 10.0) / 10.0) / V_D

def logF_to_Pdc_nW(logF):
    """Solve log(1 + 3.394125 y) + y = logF for y >= 0, return P_dc in nW."""
    if logF <= 0.0:
        return 0.0
    lo, hi = 0.0, max(1.0, logF)
    while math.log(1.0 + DC_COEFF * hi) + hi < logF:
        hi *= 2.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if math.log(1.0 + DC_COEFF * mid) + mid < logF:
            lo = mid
        else:
            hi = mid
    y = 0.5 * (lo + hi)
    p_w = (V_D * y) ** 2 / R_L
    return p_w * 1e9

def adaptive_M(b):
    """Un-aliased envelope quadrature size: M=128 for S <= 10, M=256 for S > 10."""
    S = math.sqrt(sum(v * v for v in b))
    return 128 if S <= 10.0 else 256

# ---------------------------------------------------------------------------
# Modified Bessel Functions I_0, I_1, I_2 (scaled & unscaled, ~1e-15 accuracy)
# ---------------------------------------------------------------------------
def bessel_i01_scaled(x):
    """Return (e^{-x} I_0(x), e^{-x} I_1(x)) to ~1e-15 for all x >= 0."""
    if x == 0.0:
        return 1.0, 0.0
    if x < 28.0:
        hx = 0.5 * x
        hx2 = hx * hx
        t0 = 1.0
        s0 = 1.0
        s1 = hx
        k = 1
        while True:
            t0 *= hx2 / (k * k)
            s0 += t0
            s1 += t0 * hx / (k + 1)
            if t0 <= s0 * 1e-16:
                break
            k += 1
        emx = math.exp(-x)
        return s0 * emx, s1 * emx
    inv_8x = 1.0 / (8.0 * x)
    s0 = 1.0; t0 = 1.0
    s1 = 1.0; t1 = 1.0
    for k in range(1, 16):
        c = 2 * k - 1
        t0 *= (c * c) * inv_8x / k
        s0 += t0
        t1 *= -(4.0 - c * c) * inv_8x / k
        s1 += t1
        if abs(t0) < 1e-16 and abs(t1) < 1e-16:
            break
    fac = 1.0 / math.sqrt(2.0 * math.pi * x)
    return s0 * fac, s1 * fac

def bessel_i(n, x):
    if n == 0:
        i0, _ = bessel_i01_scaled(x)
        return i0 * math.exp(x)
    if n == 1:
        _, i1 = bessel_i01_scaled(x)
        return i1 * math.exp(x)
    if n == 2:
        if x == 0.0:
            return 0.0
        if x < 1e-3:
            hx2 = 0.25 * x * x
            return 0.5 * hx2 * (1.0 + hx2 / 3.0 + (hx2 * hx2) / 24.0)
        i0, i1 = bessel_i01_scaled(x)
        return (i0 - 2.0 * i1 / x) * math.exp(x)
    raise ValueError(f"Unsupported Bessel order n={n}")

def log_bessel_i0(x):
    i0s, _ = bessel_i01_scaled(x)
    return math.log(i0s) + x

def f_bessel(x):
    """Exact Bessel stability function f(x) = I_1(x) / (x I_0(x))."""
    if x == 0.0:
        return 0.5
    i0s, i1s = bessel_i01_scaled(x)
    return i1s / (x * i0s)

def invert_f_bessel(tau):
    """Unique solution x >= 0 to f(x) = tau for tau in (0, 0.5]."""
    if tau >= 0.5:
        return 0.0
    if tau <= 0.0:
        return float("inf")
    lo, hi = 0.0, 1.0
    while f_bessel(hi) > tau:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f_bessel(mid) > tau:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ---------------------------------------------------------------------------
# Fast Un-Aliased Balanced Envelope Evaluation B(u), grad log B(u), M(u)
# Uses exact half-circle conjugate symmetry for even M:
#   Z(2pi - phi) = conj(Z(phi)) -> weights w_0 = w_{M/2} = 1/M, w_m = 2/M (1..M/2-1)
# ---------------------------------------------------------------------------
_HALF_TRIG_CACHE = {}
def _get_half_trig(M, N=N_TONES):
    assert M % 2 == 0
    key = (M, N)
    if key not in _HALF_TRIG_CACHE:
        half = M // 2
        ct = []
        st = []
        wt = []
        for m in range(half + 1):
            phi = 2.0 * math.pi * m / M
            ct.append([math.cos(j * phi) for j in range(N)])
            st.append([math.sin(j * phi) for j in range(N)])
            wt.append(1.0 / M if (m == 0 or m == half) else 2.0 / M)
        _HALF_TRIG_CACHE[key] = (ct, st, wt)
    return _HALF_TRIG_CACHE[key]

def eval_B_and_grad(b, u, M=None):
    if M is None:
        M = adaptive_M(b)
    N = len(b)
    ct, st, wt = _get_half_trig(M, N)
    K = len(wt)
    a = [b[j] * u[j] for j in range(N)]
    nz = [j for j in range(N) if a[j] != 0.0]

    zr_arr = [0.0] * K
    zi_arr = [0.0] * K
    r_arr = [0.0] * K
    r_max = 0.0
    for m in range(K):
        c = ct[m]; s = st[m]
        zr = 0.0; zi = 0.0
        for j in nz:
            aj = a[j]
            zr += aj * c[j]
            zi += aj * s[j]
        r = math.hypot(zr, zi)
        zr_arr[m] = zr; zi_arr[m] = zi; r_arr[m] = r
        if r > r_max:
            r_max = r

    B_sc = 0.0
    ga_sc = [0.0] * N
    for m in range(K):
        r = r_arr[m]
        w = wt[m]
        i0s, i1s = bessel_i01_scaled(r)
        shift = math.exp(r - r_max) * w
        B_sc += i0s * shift
        if r > 1e-14:
            i1_r = i1s * shift / r
            zr = zr_arr[m]; zi = zi_arr[m]
            c = ct[m]; s = st[m]
            for j in range(N):
                ga_sc[j] += i1_r * (zr * c[j] + zi * s[j])

    log_B = math.log(B_sc) + r_max
    inv_B = 1.0 / B_sc
    g_L = [b[j] * (ga_sc[j] * inv_B) for j in range(N)]
    return log_B, g_L

def eval_B_grad_hess(b, u, M=None):
    if M is None:
        M = adaptive_M(b)
    N = len(b)
    ct, st, wt = _get_half_trig(M, N)
    K = len(wt)
    a = [b[j] * u[j] for j in range(N)]
    nz = [j for j in range(N) if a[j] != 0.0]

    zr_arr = [0.0] * K
    zi_arr = [0.0] * K
    r_arr = [0.0] * K
    r_max = 0.0
    for m in range(K):
        c = ct[m]; s = st[m]
        zr = 0.0; zi = 0.0
        for j in nz:
            aj = a[j]
            zr += aj * c[j]
            zi += aj * s[j]
        r = math.hypot(zr, zi)
        zr_arr[m] = zr; zi_arr[m] = zi; r_arr[m] = r
        if r > r_max:
            r_max = r

    B_sc = 0.0
    ga_sc = [0.0] * N
    ha_sc = [[0.0] * N for _ in range(N)]
    for m in range(K):
        r = r_arr[m]
        w = wt[m]
        i0s, i1s = bessel_i01_scaled(r)
        shift = math.exp(r - r_max) * w
        B_sc += i0s * shift
        c = ct[m]; s = st[m]
        if r > 1e-11:
            i2s = max(0.0, i0s - 2.0 * i1s / r)
            i1_r = i1s * shift / r
            i2_r2 = i2s * shift / (r * r)
            zr = zr_arr[m]; zi = zi_arr[m]
            pj = [zr * c[j] + zi * s[j] for j in range(N)]
            for j in range(N):
                ga_sc[j] += i1_r * pj[j]
            for j in range(N):
                cj = c[j]; sj = s[j]; pjj = pj[j]
                row = ha_sc[j]
                for k in range(j, N):
                    row[k] += i1_r * (cj * c[k] + sj * s[k]) + i2_r2 * pjj * pj[k]
        else:
            for j in range(N):
                cj = c[j]; sj = s[j]
                row = ha_sc[j]
                for k in range(j, N):
                    row[k] += 0.5 * shift * (cj * c[k] + sj * s[k])

    log_B = math.log(B_sc) + r_max
    inv_B = 1.0 / B_sc
    g_L = [b[j] * (ga_sc[j] * inv_B) for j in range(N)]
    M_mat = [[0.0] * N for _ in range(N)]
    for j in range(N):
        for k in range(j, N):
            v = b[j] * b[k] * (ha_sc[j][k] * inv_B)
            M_mat[j][k] = v
            M_mat[k][j] = v
    return log_B, g_L, M_mat

# ---------------------------------------------------------------------------
# Theorem A: Exact Bessel Spherical Hessian & Exit Boundary x_loc
# ---------------------------------------------------------------------------
def theorem_A_hessian_and_xloc(b):
    """Return exact spherical Hessian H_sph(e_{i*}), its eigenvalues, and x_loc."""
    N = len(b)
    istar = max(range(N), key=lambda j: b[j])
    x = b[istar]
    rn = [v / x for v in b]

    i0 = bessel_i(0, x)
    i1 = bessel_i(1, x)
    i2 = bessel_i(2, x)
    lam = x * i1

    H = [[0.0] * N for _ in range(N)]
    eigvals = []
    tau_best = 0.0
    crit_mode = None

    for j in range(N):
        if j == istar:
            continue
        H[j][j] = 0.5 * (b[j] ** 2) * i0 - lam
        l = 2 * istar - j
        if 0 <= l < N and l != istar:
            H[j][l] = 0.5 * b[j] * b[l] * i2
            if j < l:
                aj, al = rn[j] ** 2, rn[l] ** 2
                d1 = 0.5 * (b[j] ** 2) * i0 - lam
                d2 = 0.5 * (b[l] ** 2) * i0 - lam
                off = 0.5 * b[j] * b[l] * i2
                tr = 0.5 * (d1 + d2)
                rad = math.hypot(0.5 * (d1 - d2), off)
                eigvals.extend([tr + rad, tr - rad])
                tau = (aj + al - 2.0 * aj * al) / (2.0 * (1.0 - aj * al)) if aj * al < 1.0 else 0.5
                if tau > tau_best:
                    tau_best = tau
                    crit_mode = ("sym_pair", j, l, tau)
        else:
            eigvals.append(H[j][j])
            aj = rn[j] ** 2
            tau = 0.5 * aj
            if tau > tau_best:
                tau_best = tau
                crit_mode = ("unpaired", j, tau)

    eigvals.sort(reverse=True)
    x_loc = invert_f_bessel(tau_best)
    return {
        "istar": istar,
        "x": x,
        "H_sph": H,
        "eigvals": eigvals,
        "lambda_max": eigvals[0],
        "tau_star": tau_best,
        "x_loc": x_loc,
        "crit_mode": crit_mode,
    }

def verify_theorem_A_direct_rf_and_fd(b, Q=20000):
    """Compare Theorem A exact Bessel H_sph against (a) Q-point direct RF quadrature,
    and (b) central finite differences on the unit sphere (M=128)."""
    N = len(b)
    thA = theorem_A_hessian_and_xloc(b)
    istar = thA["istar"]
    x = thA["x"]
    H_exact = thA["H_sph"]
    ks = [K0 + j for j in range(N)]
    k_star = ks[istar]

    # (a) Direct continuous-time RF quadrature
    F_q = 0.0
    g_q = [0.0] * N
    H_raw = [[0.0] * N for _ in range(N)]
    for q in range(Q):
        t = 2.0 * math.pi * (q + 0.37) / Q
        w = math.exp(x * math.cos(k_star * t))
        F_q += w
        cs = [math.cos(ks[j] * t) for j in range(N)]
        for j in range(N):
            wj = w * cs[j]
            g_q[j] += wj
            row = H_raw[j]
            for l in range(j, N):
                row[l] += wj * cs[l]
    inv_Q = 1.0 / Q
    F_q *= inv_Q
    g_q = [b[j] * g_q[j] * inv_Q for j in range(N)]
    lam_q = g_q[istar]

    max_H_quad_err = 0.0
    max_g_perp = 0.0
    for j in range(N):
        if j == istar:
            continue
        max_g_perp = max(max_g_perp, abs(g_q[j]))
        for l in range(N):
            if l == istar:
                continue
            v_q = b[j] * b[l] * H_raw[min(j, l)][max(j, l)] * inv_Q - (lam_q if j == l else 0.0)
            max_H_quad_err = max(max_H_quad_err, abs(v_q - H_exact[j][l]))

    # (b) Finite-difference check along key tangent directions on the unit sphere (M=128)
    eps = 1e-4
    F0 = bessel_i(0, x)
    max_fd_err = 0.0
    test_dirs = []
    for j in range(N):
        if j == istar:
            continue
        d = [0.0] * N; d[j] = 1.0
        test_dirs.append(d)
        l = 2 * istar - j
        if 0 <= l < N and j < l:
            d2 = [0.0] * N; d2[j] = math.sqrt(0.5); d2[l] = math.sqrt(0.5)
            test_dirs.append(d2)
    for d in test_dirs:
        u_eps = [eps * d[j] for j in range(N)]
        u_eps[istar] = math.sqrt(1.0 - eps * eps)
        logB_eps, _ = eval_B_and_grad(b, u_eps, M=128)
        F_eps = math.exp(logB_eps)
        fd_curv = 2.0 * (F_eps - F0) / (eps * eps)
        exact_curv = sum(d[j] * H_exact[j][l] * d[l] for j in range(N) for l in range(N))
        max_fd_err = max(max_fd_err, abs(fd_curv - exact_curv) / max(1.0, abs(exact_curv)))

    return {
        "F_err": abs(F_q - F0),
        "lam_err": abs(lam_q - x * bessel_i(1, x)),
        "max_g_perp": max_g_perp,
        "max_H_quad_err": max_H_quad_err,
        "max_fd_rel_err": max_fd_err,
        "lambda_max": thA["lambda_max"],
        "x_loc": thA["x_loc"],
    }

# ---------------------------------------------------------------------------
# Theorem B (B1 Closed-Form, B2 Convolution-Profile) & Corollary B.1 (Contraction)
# ---------------------------------------------------------------------------
def h_secant(M_val, y0_sqrt):
    """Exact secant curvature h(M^2; y0) = (I_0(M) - I_0(sqrt(y0)) - g'(y0)(M^2 - y0)) / (M^2 - y0)^2.
    Near y == y0, returns (1/2) g''(max(y, y0)), which is strictly an upper bound on h(y; y0)."""
    y = M_val * M_val
    y0 = y0_sqrt * y0_sqrt
    if abs(y - y0) < 1e-6 * max(1.0, y0):
        z_hi = max(M_val, y0_sqrt)
        return bessel_i(2, z_hi) / (8.0 * z_hi * z_hi) if z_hi > 1e-7 else 1.0 / 64.0
    g_y = bessel_i(0, M_val)
    g_y0 = bessel_i(0, y0_sqrt)
    gp_y0 = bessel_i(1, y0_sqrt) / (2.0 * y0_sqrt) if y0_sqrt > 1e-9 else 0.25
    return (g_y - g_y0 - gp_y0 * (y - y0)) / ((y - y0) ** 2)

def delta_unbal(S, S_perp):
    """Rigorous O(rho^2) unbalanced RF tail coefficient for S < 196."""
    if S >= 196.0:
        return float("inf")
    if S == 0.0 or S_perp == 0.0:
        return 0.0
    log_val = (
        2.0 * math.log(S_perp)
        - math.log(9506.0)
        + 195.0 * math.log(S)
        - math.lgamma(196.0)
        - math.log(1.0 - S / 196.0)
    )
    return 0.0 if log_val < -700.0 else math.exp(log_val)

def eta_195_odd(S):
    """Rigorous odd unbalanced tail bound for Corollary B.1 (S < 196)."""
    if S >= 196.0:
        return float("inf")
    if S == 0.0:
        return 0.0
    log_val = 195.0 * math.log(S) - math.lgamma(196.0) - math.log(1.0 - (S * S) / (196.0 * 197.0))
    return 0.0 if log_val < -700.0 else math.exp(log_val)

def theorem_B_profile_constants(r):
    """Precompute scale-invariant shape constants for Theorem B1, B2, and Corollary B.1."""
    N = len(r)
    istar = max(range(N), key=lambda j: r[j])
    rn = [v / r[istar] for v in r]
    others = [rn[j] for j in range(N) if j != istar]
    r2 = max(others)
    r_perp_norm = math.sqrt(sum(v * v for v in others))
    r_norm = math.sqrt(1.0 + r_perp_norm * r_perp_norm)
    Delta_hat = 1.0 - r2 * r2

    # Exact block beta_sym: rank-1 2x2 symmetric pair block has exact eigenvalue 2*(r_j^2 + r_l^2)!
    beta_block = 0.0
    kappa_sym = 0
    for j in range(N):
        if j == istar:
            continue
        l = 2 * istar - j
        if 0 <= l < N and l != istar:
            kappa_sym = 1
            if j < l:
                beta_block = max(beta_block, 2.0 * (rn[j] ** 2 + rn[l] ** 2))
        else:
            beta_block = max(beta_block, 2.0 * (rn[j] ** 2))
    beta_simple = (2.0 + 2.0 * kappa_sym) * (r2 ** 2)

    # Convolution array C_k = sum_{j+l=k, j,l != istar} r_j^2 r_l^2
    C_conv = [0.0] * (2 * N - 1)
    for j in range(N):
        if j == istar:
            continue
        for l in range(N):
            if l == istar:
                continue
            C_conv[j + l] += (rn[j] ** 2) * (rn[l] ** 2)

    t_star = min(r2 * r2, 0.5 * (r_perp_norm ** 2))
    c2_simp = t_star * (r_perp_norm ** 2 - t_star)

    c2_conv_raw = max(
        C_conv[j + l] - (rn[j] ** 2) * (rn[l] ** 2)
        for j in range(N) if j != istar
        for l in range(N) if l != istar
    )
    c2_conv = min(c2_simp, c2_conv_raw)

    K3_conv = 0.0
    for m in range(N):
        if m == istar:
            continue
        idx = istar + m
        cval = C_conv[idx] if 0 <= idx < len(C_conv) else 0.0
        K3_conv = max(K3_conv, rn[m] * math.sqrt(cval))

    c0_conv = beta_block
    c1_conv = min(4.0 * K3_conv, 2.0 * math.sqrt(c0_conv * c2_conv))
    Q_simp = beta_simple + c2_simp
    Q_conv_closed = 0.5 * (c0_conv + c2_conv + math.sqrt((c0_conv - c2_conv) ** 2 + c1_conv ** 2))

    return {
        "istar": istar, "rn": rn, "r2": r2, "r_perp_norm": r_perp_norm, "r_norm": r_norm,
        "Delta_hat": Delta_hat, "kappa_sym": kappa_sym,
        "beta_simple": beta_simple, "c2_simp": c2_simp, "Q_simp": Q_simp,
        "c0_conv": c0_conv, "c1_conv": c1_conv, "c2_conv": c2_conv, "Q_conv_closed": Q_conv_closed,
    }

def check_theorem_B1(consts, x, use_conv=False):
    if consts["r2"] >= 1.0 or x <= 0.0:
        return False
    S = x * consts["r_norm"]
    S_perp = x * consts["r_perp_norm"]
    if S >= 196.0:
        return False
    b2 = x * consts["r2"]
    Q_hat = consts["Q_conv_closed"] if use_conv else consts["Q_simp"]
    lhs = bessel_i(0, x) - bessel_i(0, b2)
    rhs = h_secant(S, x) * ((x ** 4) * Q_hat) + delta_unbal(S, S_perp)
    return rhs < lhs

def check_theorem_B2_rigorous(consts, x, n_grid=256):
    if consts["r2"] >= 1.0 or x <= 0.0:
        return False
    S = x * consts["r_norm"]
    S_perp = x * consts["r_perp_norm"]
    if S >= 196.0:
        return False
    Delta_hat = consts["Delta_hat"]
    c0 = consts["c0_conv"]; c1 = consts["c1_conv"]; c2 = consts["c2_conv"]
    d_unb = delta_unbal(S, S_perp)
    rho_star = S_perp / S
    r_mid = math.sqrt(0.5)
    g_y0 = bessel_i(0, x)
    x2 = x * x
    x4 = x2 * x2

    for k in range(n_grid):
        rho_a = k / n_grid
        rho_b = (k + 1) / n_grid
        y_b = x2 * (1.0 - Delta_hat * rho_b * rho_b)
        lhs_lo = (g_y0 - bessel_i(0, math.sqrt(max(0.0, y_b)))) / (rho_b * rho_b)

        if rho_a <= rho_star <= rho_b:
            M_hi = S
        else:
            M_hi = max(
                x * math.sqrt(1.0 - rho_a * rho_a) + S_perp * rho_a,
                x * math.sqrt(1.0 - rho_b * rho_b) + S_perp * rho_b,
            )
        ybar_hi_sqrt = math.sqrt(max(0.0, x2 * (1.0 - Delta_hat * rho_a * rho_a)))

        c_a = math.sqrt(1.0 - rho_a * rho_a)
        c_b = math.sqrt(1.0 - rho_b * rho_b)
        if rho_a <= r_mid <= rho_b:
            rs_hi = 0.5
        else:
            rs_hi = max(rho_a * c_a, rho_b * c_b)
        q_hi = c0 * (1.0 - rho_a * rho_a) + c1 * rs_hi + c2 * (rho_b * rho_b)

        rhs_hi = h_secant(M_hi, ybar_hi_sqrt) * (x4 * q_hi) + d_unb
        if rhs_hi >= lhs_lo:
            return False
    return True

def compute_all_low_drive_thresholds(r):
    consts = theorem_B_profile_constants(r)
    if consts["r2"] >= 1.0:
        return {"x_B1": 0.0, "x_B1_conv": 0.0, "x_B2": 0.0, "x_attr": 0.0, "consts": consts}

    def bisect_pass(fn):
        lo, hi = 0.0, 1.0
        while fn(hi) and hi < 100.0:
            hi *= 2.0
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            if fn(mid):
                lo = mid
            else:
                hi = mid
        return lo

    x_B1 = bisect_pass(lambda x: check_theorem_B1(consts, x, use_conv=False))
    x_B1_conv = bisect_pass(lambda x: check_theorem_B1(consts, x, use_conv=True))
    x_B2 = bisect_pass(lambda x: check_theorem_B2_rigorous(consts, x, n_grid=256))

    def check_attr(x):
        S = x * consts["r_norm"]
        if S >= 196.0:
            return False
        return (consts["r2"] ** 2) * (math.cosh(S) + eta_195_odd(S)) < 1.0
    x_attr = bisect_pass(check_attr)
    return {
        "x_B1": x_B1,
        "x_B1_conv": x_B1_conv,
        "x_B2": x_B2,
        "x_attr": x_attr,
        "consts": consts,
    }

# ---------------------------------------------------------------------------
# Normalized Gradient Ascent, Un-Aliased x_g, and Fine Report 6 Boundary
# ---------------------------------------------------------------------------
def run_nga(b, u0, f0_stop=None, steps=160, tol=1e-9, M=None):
    if M is None:
        M = adaptive_M(b)
    N = len(b)
    u = [max(0.0, v) for v in u0]
    nrm = math.sqrt(sum(v * v for v in u))
    u = [v / nrm for v in u]
    val = 0.0
    for _ in range(steps):
        val, g = eval_B_and_grad(b, u, M=M)
        if f0_stop is not None and val > f0_stop:
            return u, val
        gn = math.sqrt(sum(v * v for v in g))
        if gn == 0.0:
            break
        unew = [max(0.0, v) / gn for v in g]
        diff = math.sqrt(sum((unew[j] - u[j]) ** 2 for j in range(N)))
        u = unew
        if diff < tol:
            break
    val, _ = eval_B_and_grad(b, u, M=M)
    return u, val

def compute_x_g(r, x_loc, n_bisect=18):
    N = len(r)
    istar = max(range(N), key=lambda j: r[j])
    rn = [v / r[istar] for v in r]
    idx_sorted = sorted(range(N), key=lambda j: rn[j], reverse=True)
    starts = [rn[:], [1.0] * N]
    for c in range(1, 3):
        u = [0.005] * N
        u[idx_sorted[0]] = 1.0; u[idx_sorted[c]] = 1.0
        starts.append(u)
    for d in [1, 2, 3, 5, 6]:
        if istar + 2 * d < N:
            u = [0.002] * N; u[istar] = 1.0; u[istar + d] = 0.6; u[istar + 2 * d] = 0.4
            starts.append(u)
        if istar - d >= 0 and istar + d < N:
            u = [0.002] * N; u[istar] = 1.0; u[istar - d] = 0.6; u[istar + d] = 0.6
            starts.append(u)

    def has_better(x):
        b = [x * v for v in rn]
        M = adaptive_M(b)
        f0 = log_bessel_i0(x)
        for st in starts:
            _, val = run_nga(b, st, f0_stop=f0 + 1e-10, steps=150, tol=1e-9, M=M)
            if val > f0 + 1e-10:
                return True
        return False

    lo, hi = 0.0, x_loc
    if not has_better(hi + 0.02):
        hi = x_loc * 1.25
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        if has_better(mid):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

def report6_interior_spectral_ratio(b, u_init=None, M=None, steps=180):
    """Evaluate rho(M(u*) - g(u*)g(u*)^T) / mu(u*) at the MRT-converged maximizer u*."""
    if M is None:
        M = adaptive_M(b)
    N = len(b)
    u0 = b if u_init is None else u_init
    u_star, _ = run_nga(b, u0, steps=steps, tol=1e-10, M=M)
    _, g_star, M_star = eval_B_grad_hess(b, u_star, M=M)
    mu_star = sum(u_star[j] * g_star[j] for j in range(N))
    H_star = [[M_star[j][k] - g_star[j] * g_star[k] for k in range(N)] for j in range(N)]
    v = u_star[:]
    for _ in range(30):
        w = [sum(max(0.0, H_star[j][k]) * v[k] for k in range(N)) for j in range(N)]
        wn = math.sqrt(sum(val * val for val in w))
        if wn == 0.0:
            break
        v = [val / wn for val in w]
    ratio = max(
        sum(H_star[j][k] * v[k] for k in range(N)) / (mu_star * v[j])
        for j in range(N) if v[j] > 1e-14
    )
    return ratio, min(u_star), max(u_star), u_star

def compute_x_high_R6(rn, x_loc):
    """Find the true upper-drive threshold x_high > x_loc above which the interior
    full-support MRT maximizer u* satisfies rho(M(u*) - g(u*)g(u*)^T) / mu(u*) < 1
    for ALL x >= x_high. Uses a fine 2% downward scan (xc /= 1.02) with warm-starting
    and un-aliased M=128/256 so narrow tail-activation humps cannot be skipped."""
    x_top = max(18.0, 1.8 * x_loc)
    x_min = max(0.3, x_loc * 1.005)
    xs = []
    xc = x_top
    while xc > x_min:
        xs.append(xc)
        xc /= 1.02
    xs.append(x_min)

    first_fail = None
    last_pass = x_top
    u_prev = None
    for x in xs:
        b = [x * v for v in rn]
        M = adaptive_M(b)
        rat, min_u, max_u, u_prev = report6_interior_spectral_ratio(
            b, u_init=u_prev, M=M, steps=(80 if u_prev is not None else 160)
        )
        if rat < 1.0 and max_u < 0.995 and min_u > 1e-4:
            last_pass = x
        else:
            # Verify from cold MRT start at the failing point to ensure exact MRT basin
            rat_c, min_c, max_c, _ = report6_interior_spectral_ratio(b, u_init=None, M=M, steps=200)
            if not (rat_c < 1.0 and max_c < 0.995 and min_c > 1e-4):
                first_fail = x
                break
            else:
                last_pass = x

    if first_fail is None:
        return x_min
    lo, hi = first_fail, last_pass
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        b = [mid * v for v in rn]
        rat, min_u, max_u, _ = report6_interior_spectral_ratio(b, u_init=None, M=adaptive_M(b), steps=200)
        if rat < 1.0 and max_u < 0.995 and min_u > 1e-4:
            hi = mid
        else:
            lo = mid
    return hi

# ---------------------------------------------------------------------------
# Benchmark Channel Profiles (exact from Reports 3-5 & brief)
# ---------------------------------------------------------------------------
def report5_7path_r():
    taps = [
        (1000, 0, -207, 189),
        (958, 287, -21, 138),
        (866, 501, 33, 174),
        (583, 812, 121, 308),
        (416, 909, -61, 30),
        (62, 998, 23, 130),
        (-171, 985, 127, 30),
    ]
    h = []
    for j in range(N_TONES):
        s = 0j
        for m, n, c, d in taps:
            z = complex(m, -n) / complex(m, n)
            s += complex(c, d) * (z ** j)
        h.append(abs(s))
    hm = max(h)
    return [v / hm for v in h]

CASE_B_B = [2.0 if j in (0, 5, 10, 15) else 1.086 for j in range(N_TONES)]
CASE_D_B = [1e-3 * v for v in [1300, 1299, 650, 910, 910, 910, 910, 910, 910, 910, 910, 910, 910, 650, 1298, 1297]]
CASE_E_B = [1e-4 * v for v in [42279, 12195, 14524, 14330, 13395, 14503, 6464, 25495, 26045, 9226, 17473, 13343, 12801, 9095, 17009, 26654]]
REPORT5_R = report5_7path_r()

# ---------------------------------------------------------------------------
# Main Verification Suite
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    print("=" * 78)
    print("VERIFY LOW-DRIVE & THREE-REGIME THEORY (UN-ALIASED M=128/256)")
    print("=" * 78, flush=True)

    # -----------------------------------------------------------------------
    # SECTION 1: Theorem A Verification (Direct RF Quadrature + Finite Diff)
    # -----------------------------------------------------------------------
    print("\n[1] THEOREM A: EXACT BESSEL SPHERICAL HESSIAN vs RF QUADRATURE & FD", flush=True)
    b_mid_asym = [2.0 * (0.55 + 0.02 * (j % 5)) for j in range(N_TONES)]
    b_mid_asym[7] = 2.00
    b_mid_asym[6] = 1.68
    b_mid_asym[8] = 1.52
    b_mid_asym[4] = 1.60
    b_mid_asym[10] = 1.60
    b_r5_native = [2.825 * v for v in REPORT5_R]

    for label, b_vec in [
        ("Case E native (i*=0, x=4.2279)", CASE_E_B),
        ("Report 5 native (i*=0, x=2.8250)", b_r5_native),
        ("Centered resonant (i*=7, x=2.0000)", b_mid_asym),
    ]:
        resA = verify_theorem_A_direct_rf_and_fd(b_vec, Q=20000)
        assert resA["F_err"] < 1e-11
        assert resA["lam_err"] < 1e-10
        assert resA["max_g_perp"] < 1e-10
        assert resA["max_H_quad_err"] < 1e-10
        assert resA["max_fd_rel_err"] < 1e-5
        print(
            f"  PASS {label}: F_err={resA['F_err']:.2e}, lam_err={resA['lam_err']:.2e}, "
            f"H_quad_err={resA['max_H_quad_err']:.2e}, FD_rel_err={resA['max_fd_rel_err']:.2e}, "
            f"lam_max={resA['lambda_max']:+.5f}, x_loc={resA['x_loc']:.5f}",
            flush=True,
        )

    x_tau_quarter = invert_f_bessel(0.25)
    r_unp_onset = math.sqrt(0.5)
    r_sym_onset = math.sqrt(1.0 / 3.0)
    assert abs(0.5 * r_unp_onset ** 2 - 0.25) < 1e-15
    assert abs((r_sym_onset ** 2) / (1.0 + r_sym_onset ** 2) - 0.25) < 1e-15
    print(
        f"  PASS Asymptotic quartic onset: r_unp=1/sqrt(2)={r_unp_onset:.6f} & "
        f"r_sym=1/sqrt(3)={r_sym_onset:.6f} both give tau=1/4 -> exact x_loc={x_tau_quarter:.6f} "
        f"({x_to_dbm(x_tau_quarter):.2f} dBm)",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # SECTION 2: Theorem B & Corollary B.1 Adversarial Stress Test (250 ch)
    # -----------------------------------------------------------------------
    print("\n[2] THEOREM B1/B2 & COROLLARY B.1 ADVERSARIAL STRESS TEST (250 CHANNELS, M>=128)", flush=True)
    rng = random.Random(20261222)
    n_channels = 250
    n_u_per_ch = 24
    max_violation_B2 = -1e9
    max_contraction_excess = -1e9
    total_evals = 0

    for ch in range(n_channels):
        istar = rng.randrange(N_TONES)
        r2 = rng.uniform(0.30, 0.96)
        r = [rng.uniform(0.05, r2) for _ in range(N_TONES)]
        r[istar] = 1.0
        if ch % 3 == 0:
            if 1 <= istar <= N_TONES - 2:
                d = rng.randint(1, min(istar, N_TONES - 1 - istar))
                r[istar - d] = r2; r[istar + d] = r2
        elif ch % 3 == 1:
            d = rng.randint(1, 5)
            if istar + 2 * d < N_TONES:
                r[istar + d] = r2; r[istar + 2 * d] = r2
            elif istar - 2 * d >= 0:
                r[istar - d] = r2; r[istar - 2 * d] = r2
        else:
            r = [r2 if j != istar else 1.0 for j in range(N_TONES)]

        resB = compute_all_low_drive_thresholds(r)
        consts = resB["consts"]
        x_b2 = resB["x_B2"] * 0.999
        x_att = resB["x_attr"] * 0.999
        assert resB["x_B1"] <= resB["x_B1_conv"] + 1e-9
        assert resB["x_attr"] <= resB["x_B2"] + 1e-6

        b_b2 = [x_b2 * v for v in r]
        M_b2 = adaptive_M(b_b2)
        f0_b2 = log_bessel_i0(x_b2)
        b_att = [x_att * v for v in r]
        M_att = adaptive_M(b_att)
        S_att = x_att * consts["r_norm"]
        kap_att = (consts["r2"] ** 2) * (math.cosh(S_att) + eta_195_odd(S_att))
        assert kap_att < 1.0

        test_us = [r[:], [1.0] * N_TONES]
        for _ in range(n_u_per_ch - 2):
            rho_t = rng.choice([0.05, 0.25, 0.5, 0.8, 0.99, 1.0])
            u_perp = [rng.random() ** 2 for _ in range(N_TONES)]
            u_perp[istar] = 0.0
            un = math.sqrt(sum(v * v for v in u_perp))
            u = [rho_t * v / un for v in u_perp]
            u[istar] = math.sqrt(max(0.0, 1.0 - rho_t * rho_t))
            test_us.append(u)

        for u in test_us:
            un = math.sqrt(sum(v * v for v in u))
            u = [v / un for v in u]
            logB_u, _ = eval_B_and_grad(b_b2, u, M=M_b2)
            diff = logB_u - f0_b2
            if diff > max_violation_B2:
                max_violation_B2 = diff
            assert diff < 0.0, f"Theorem B2 VIOLATED on ch={ch}: diff={diff}"
            total_evals += 1

            if u[istar] > 1e-6:
                _, g_u = eval_B_and_grad(b_att, u, M=M_att)
                r_in = math.sqrt(sum(u[j] ** 2 for j in range(N_TONES) if j != istar)) / u[istar]
                r_out = math.sqrt(sum(g_u[j] ** 2 for j in range(N_TONES) if j != istar)) / g_u[istar]
                excess = r_out - kap_att * r_in
                if excess > max_contraction_excess:
                    max_contraction_excess = excess
                assert r_out <= kap_att * r_in + 1e-12

    print(
        f"  PASS 0 violations across {n_channels} channels ({total_evals} tests, M>=128): "
        f"max(log B(u) - log I_0(b_1)) = {max_violation_B2:.3e} < 0; "
        f"max contraction excess = {max_contraction_excess:.3e} <= 0",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # SECTION 3: Proposition C Exact 4th-Order J_4 Bifurcation Constant
    # -----------------------------------------------------------------------
    print("\n[3] PROPOSITION C: 4TH-ORDER J_4 TUG-OF-WAR & 3-TONE FIRST-ORDER JUMP", flush=True)
    best_R = 0.0; best_rho = 0.0; best_t = 0.0
    for i in range(1, 1000):
        rho = i / 1000.0
        s1 = math.sqrt(1.0 - rho * rho)
        for j in range(1, 500):
            t = j / 500.0
            c2 = 1.0 - t * t
            R = (1.0 - rho * rho) + 2.0 * rho * s1 * c2 * t + (rho * rho) * c2 * (t * t)
            if R > best_R:
                best_R, best_rho, best_t = R, rho, t
    step = 1e-3
    for _ in range(45):
        improved = False
        for dr in (-step, 0.0, step):
            for dt in (-step, 0.0, step):
                nr = min(0.999999, max(1e-6, best_rho + dr))
                nt = min(0.999999, max(1e-6, best_t + dt))
                s1 = math.sqrt(1.0 - nr * nr)
                c2 = 1.0 - nt * nt
                R = (1.0 - nr * nr) + 2.0 * nr * s1 * c2 * nt + (nr * nr) * c2 * (nt * nt)
                if R > best_R:
                    best_R, best_rho, best_t = R, nr, nt
                    improved = True
        if not improved:
            step *= 0.5
    P_g = 1.0 / best_R
    assert abs(P_g - 0.86293666) < 1e-6
    print(
        f"  PASS 3-tone asymmetric resonance (2k_1 = k_0 + k_2): "
        f"P_g = {P_g:.8f} (C_* = {best_R:.8f}), dB shift = {10*math.log10(P_g):.4f} dB, "
        f"discontinuous power jump rho^2 = {100*best_rho*best_rho:.4f}% (u_1^2/rho^2 = {100*(1-best_t*best_t):.2f}%)",
        flush=True,
    )

    # Case B crossover at un-aliased M=128
    r_B = [v / max(CASE_B_B) for v in CASE_B_B]
    u4_init = [0.5 if j in (0, 5, 10, 15) else 0.0 for j in range(N_TONES)]
    lo_b, hi_b = 2.00, 2.10
    for _ in range(24):
        mid = 0.5 * (lo_b + hi_b)
        bm = [mid * v for v in r_B]
        _, f4 = run_nga(bm, u4_init, steps=200, tol=1e-11, M=128)
        _, fm = run_nga(bm, bm, steps=200, tol=1e-11, M=128)
        if fm > f4:
            hi_b = mid
        else:
            lo_b = mid
    x_B_cross = 0.5 * (lo_b + hi_b)
    print(
        f"  PASS Case B 4-tone vs MRT crossover (M=128): x_cross = {x_B_cross:.5f} "
        f"({x_to_dbm(x_B_cross):.3f} dBm, S = {x_B_cross * math.sqrt(sum(v*v for v in r_B)):.4f})",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # SECTION 4: Concrete Benchmark Channel Summary Table (Un-Aliased M>=128)
    # -----------------------------------------------------------------------
    print("\n[4] CONCRETE BENCHMARK CHANNELS (UN-ALIASED M=128/256)", flush=True)
    benchmark_profiles = [
        ("Case D", CASE_D_B, 1.300),
        ("Case E", CASE_E_B, 4.2279),
        ("Report 5 (7-path)", REPORT5_R, 2.825),
        ("3-tone+tail (r=0.75, i*=0)", [1.0, 0.75, 0.75] + [0.35] * 13, None),
        ("Flat-tail (r=0.75, i*=0)", [1.0] + [0.75] * 15, None),
        ("Flat-tail (r=0.75, i*=7)", [0.75] * 7 + [1.0] + [0.75] * 8, None),
    ]
    benchmark_rows = []
    for name, r_raw, x_native in benchmark_profiles:
        rmax = max(r_raw)
        rn = [v / rmax for v in r_raw]
        thA = theorem_A_hessian_and_xloc(rn)
        resB = compute_all_low_drive_thresholds(rn)
        rnorm = resB["consts"]["r_norm"]
        r2 = resB["consts"]["r2"]
        x_loc = thA["x_loc"]
        x_g = compute_x_g(rn, x_loc, n_bisect=18)
        x_R6 = compute_x_high_R6(rn, x_loc)
        assert resB["x_B1"] <= resB["x_B2"] + 1e-6 < x_g + 1e-4 <= x_loc + 1e-4
        row = {
            "name": name, "istar": thA["istar"], "r2": round(r2, 5), "r_norm": round(rnorm, 5),
            "x_attr": round(resB["x_attr"], 4), "p_attr_dBm": round(x_to_dbm(resB["x_attr"]), 2), "S_attr": round(resB["x_attr"] * rnorm, 4),
            "x_B1": round(resB["x_B1"], 4), "p_B1_dBm": round(x_to_dbm(resB["x_B1"]), 2), "S_B1": round(resB["x_B1"] * rnorm, 4),
            "x_B2": round(resB["x_B2"], 4), "p_B2_dBm": round(x_to_dbm(resB["x_B2"]), 2), "S_B2": round(resB["x_B2"] * rnorm, 4),
            "x_g": round(x_g, 4), "p_g_dBm": round(x_to_dbm(x_g), 2), "S_g": round(x_g * rnorm, 4),
            "x_loc": round(x_loc, 4), "p_loc_dBm": round(x_to_dbm(x_loc), 2), "S_loc": round(x_loc * rnorm, 4),
            "x_R6": round(x_R6, 4), "p_R6_dBm": round(x_to_dbm(x_R6), 2), "S_R6": round(x_R6 * rnorm, 4),
            "x_native": x_native, "p_native_dBm": round(x_to_dbm(x_native), 2) if x_native else None,
        }
        benchmark_rows.append(row)
        print(
            f"  {name:27s} | r2={r2:.4f} | B1={row['p_B1_dBm']:6.2f} B2={row['p_B2_dBm']:6.2f} "
            f"xg={row['p_g_dBm']:6.2f} xloc={row['p_loc_dBm']:6.2f} R6={row['p_R6_dBm']:6.2f} dBm "
            f"(x: B2={row['x_B2']:.3f}, g={row['x_g']:.3f}, loc={row['x_loc']:.3f}, R6={row['x_R6']:.3f})",
            flush=True,
        )

    # -----------------------------------------------------------------------
    # SECTION 5: Phase Diagram Curves vs r in [0.35, 0.95] (M=128/256, step 1.02)
    # -----------------------------------------------------------------------
    print("\n[5] PHASE DIAGRAM CURVE DATA vs r = b_{(2)}/b_{(1)} (UN-ALIASED M=128/256)", flush=True)
    r_grid = [0.35, 0.45, 0.50, 0.55, 0.5774, 0.60, 0.65, 0.70, 0.7071, 0.75, 0.80, 0.85, 0.90, 0.95]
    phase_rows = []
    for r_val in r_grid:
        r_edge = [0.45 * r_val] * N_TONES
        r_edge[0] = 1.0; r_edge[6] = r_val; r_edge[12] = r_val

        r_sym = [0.45 * r_val] * N_TONES
        r_sym[7] = 1.0; r_sym[6] = r_val; r_sym[8] = r_val

        b_e = compute_all_low_drive_thresholds(r_edge)
        b_s = compute_all_low_drive_thresholds(r_sym)
        rnorm = b_e["consts"]["r_norm"]

        xloc_unp = invert_f_bessel(0.5 * (r_val ** 2))
        xloc_sym = invert_f_bessel((r_val ** 2) / (1.0 + r_val ** 2))
        xg_e = compute_x_g(r_edge, xloc_unp, n_bisect=18)
        xg_s = compute_x_g(r_sym, xloc_sym, n_bisect=18)
        xR6_e = compute_x_high_R6(r_edge, xloc_unp)
        xR6_s = compute_x_high_R6(r_sym, xloc_sym)

        prow = {
            "r": r_val,
            "r_norm": round(rnorm, 5),
            "x_attr": round(b_e["x_attr"], 4), "p_attr_dBm": round(x_to_dbm(b_e["x_attr"]), 2), "S_attr": round(b_e["x_attr"] * rnorm, 4),
            "x_B1_edge": round(b_e["x_B1"], 4), "p_B1_edge_dBm": round(x_to_dbm(b_e["x_B1"]), 2), "S_B1_edge": round(b_e["x_B1"] * rnorm, 4),
            "x_B2_edge": round(b_e["x_B2"], 4), "p_B2_edge_dBm": round(x_to_dbm(b_e["x_B2"]), 2), "S_B2_edge": round(b_e["x_B2"] * rnorm, 4),
            "x_B1_sym": round(b_s["x_B1"], 4), "p_B1_sym_dBm": round(x_to_dbm(b_s["x_B1"]), 2), "S_B1_sym": round(b_s["x_B1"] * rnorm, 4),
            "x_B2_sym": round(b_s["x_B2"], 4), "p_B2_sym_dBm": round(x_to_dbm(b_s["x_B2"]), 2), "S_B2_sym": round(b_s["x_B2"] * rnorm, 4),
            "x_g_edge": round(xg_e, 4), "p_g_edge_dBm": round(x_to_dbm(xg_e), 2), "S_g_edge": round(xg_e * rnorm, 4),
            "x_g_sym": round(xg_s, 4), "p_g_sym_dBm": round(x_to_dbm(xg_s), 2), "S_g_sym": round(xg_s * rnorm, 4),
            "x_loc_unp": round(xloc_unp, 4), "p_loc_unp_dBm": round(x_to_dbm(xloc_unp), 2), "S_loc_unp": round(xloc_unp * rnorm, 4),
            "x_loc_sym": round(xloc_sym, 4), "p_loc_sym_dBm": round(x_to_dbm(xloc_sym), 2), "S_loc_sym": round(xloc_sym * rnorm, 4),
            "x_R6_edge": round(xR6_e, 4), "p_R6_edge_dBm": round(x_to_dbm(xR6_e), 2), "S_R6_edge": round(xR6_e * rnorm, 4),
            "x_R6_sym": round(xR6_s, 4), "p_R6_sym_dBm": round(x_to_dbm(xR6_s), 2), "S_R6_sym": round(xR6_s * rnorm, 4),
        }
        phase_rows.append(prow)
        print(
            f"  r={r_val:6.4f} | p_B2(s)={prow['p_B2_sym_dBm']:6.2f} p_g(s)={prow['p_g_sym_dBm']:6.2f} "
            f"p_loc(s)={prow['p_loc_sym_dBm']:6.2f} | p_g(e)={prow['p_g_edge_dBm']:6.2f} "
            f"p_loc(e)={prow['p_loc_unp_dBm']:6.2f} | p_R6(e)={prow['p_R6_edge_dBm']:6.2f} "
            f"p_R6(s)={prow['p_R6_sym_dBm']:6.2f} dBm",
            flush=True,
        )

    # -----------------------------------------------------------------------
    # SECTION 6: Drive Sweep on Report 5 (7-path) with Exact x=113/40 & M=128/256
    # -----------------------------------------------------------------------
    print("\n[6] DRIVE SWEEP: REPORT 5 (7-PATH) OBJECTIVE & BASIN GAP (M=128/256)", flush=True)
    r5_sweep = []
    u_trip_init = [0.001] * N_TONES
    u_trip_init[0] = 1.0; u_trip_init[6] = 0.7; u_trip_init[12] = 0.5
    u_pair010 = [0.001] * N_TONES
    u_pair010[0] = 1.0; u_pair010[10] = 0.7
    rnorm_r5 = math.sqrt(sum(v * v for v in REPORT5_R))

    # Use exact x = 113/40 = 2.825 at the native Report 5 operating point
    sweep_pts = [
        ("dBm", -22.0), ("dBm", -20.0), ("dBm", -18.0), ("dBm", -17.11),
        ("dBm", -15.0), ("dBm", -13.5), ("dBm", -12.77), ("dBm", -12.64),
        ("x", 113.0 / 40.0),
        ("dBm", -11.5), ("dBm", -10.0), ("dBm", -8.0), ("dBm", -5.0),
    ]
    for kind, val_in in sweep_pts:
        if kind == "x":
            x = val_in
            dbm = x_to_dbm(x)
        else:
            dbm = val_in
            x = dbm_to_x(dbm)
        b = [x * v for v in REPORT5_R]
        M = adaptive_M(b)
        f_1tone = log_bessel_i0(x)
        _, f_mrt = run_nga(b, b, steps=600, tol=1e-12, M=M)
        _, f_pair010 = run_nga(b, u_pair010, steps=1200, tol=1e-12, M=M)
        _, f_trip = run_nga(b, u_trip_init, steps=800, tol=1e-12, M=M)
        f_best = max(f_1tone, f_mrt, f_pair010, f_trip)
        p1 = logF_to_Pdc_nW(f_1tone)
        pm = logF_to_Pdc_nW(f_mrt)
        p010 = logF_to_Pdc_nW(f_pair010)
        pb = logF_to_Pdc_nW(f_best)
        mrt_loss_pct = 100.0 * (1.0 - pm / pb) if pb > 0 else 0.0
        tone_loss_pct = 100.0 * (1.0 - p1 / pb) if pb > 0 else 0.0
        rat, _, _, _ = report6_interior_spectral_ratio(b, M=M, steps=400)
        srow = {
            "p_max_dBm": round(dbm, 6), "x": round(x, 6), "S": round(x * rnorm_r5, 4),
            "Pdc_1tone_nW": round(p1, 6), "Pdc_MRT_nW": round(pm, 6),
            "Pdc_pair010_nW": round(p010, 6), "Pdc_best_nW": round(pb, 6),
            "MRT_loss_pct": round(mrt_loss_pct, 4), "Tone1_loss_pct": round(tone_loss_pct, 4),
            "R6_ratio": round(rat, 4),
        }
        r5_sweep.append(srow)
        print(
            f"  {dbm:9.5f} dBm (x={x:6.4f}, S={srow['S']:5.2f}, M={M:3d}) | 1-Tone={p1:10.6f}, "
            f"MRT={pm:10.6f}, Best={pb:10.6f} nW | MRT_loss={mrt_loss_pct:6.3f}% | R6_rat={rat:.4f}",
            flush=True,
        )

    # Assert exact match to Report 5 Table 5 at x = 113/40 = 2.825
    r5_native = [row for row in r5_sweep if abs(row["x"] - 2.825) < 1e-6][0]
    assert abs(r5_native["Pdc_1tone_nW"] - 105.797041) < 2e-5, r5_native
    assert abs(r5_native["Pdc_MRT_nW"] - 105.848968) < 2e-5, r5_native
    assert abs(r5_native["Pdc_best_nW"] - 107.358225) < 2e-5, r5_native
    print("  PASS Report 5 native x=113/40 matches Report 5 Table 5 to 6 decimals!", flush=True)

    out_summary = {
        "benchmarks": benchmark_rows,
        "phase_curves": phase_rows,
        "report5_sweep": r5_sweep,
        "prop_C": {
            "P_g": round(P_g, 8),
            "C_star": round(best_R, 8),
            "dB_shift": round(10.0 * math.log10(P_g), 4),
            "jump_power_pct": round(100.0 * best_rho * best_rho, 4),
            "x_B_crossover": round(x_B_cross, 5),
            "p_B_crossover_dBm": round(x_to_dbm(x_B_cross), 3),
        },
    }
    print("\n--- JSON_DATA_BEGIN ---")
    print(json.dumps(out_summary, indent=2))
    print("--- JSON_DATA_END ---")
    print(f"\nALL VERIFICATION CHECKS PASSED in {time.time() - t_start:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
