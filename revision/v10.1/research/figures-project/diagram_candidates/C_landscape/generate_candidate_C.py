"""
Candidate C: Three-Regime Optimization Landscape of Multisine WPT
Exact 3-tone resonant sub-problem: tones (0, 6, 12) -> k = (1457, 1463, 1469),
with normalized channel gains r = (1, 0.75, 0.75) (matching Report 5's resonant
triple (0, 6, 12) and Proposition C's asymmetric triple).

Produces:
  - candidate_C_landscape.pdf  (IEEE double-column 7.16 in, vector PDF)
  - candidate_C_landscape.png  (300 DPI)
  - verification_report.txt    (exact maxima counts, Hessians, RF quadrature checks)
"""

import os
import sys
import math
import numpy as np
from scipy.special import i0e, i1e
from scipy.optimize import minimize

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon, ConnectionPatch
from matplotlib.lines import Line2D

# Reuse exact constants and verification helpers (read-only)
REPO_DIR = r"C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable"
OUT_DIR = os.path.join(REPO_DIR, "diagram_candidates", "C_landscape")
os.makedirs(OUT_DIR, exist_ok=True)
sys.path.insert(0, REPO_DIR)
import verify_low_drive_bounds as vldb

# ---------------------------------------------------------------------------
# 1. Exact Model Specification & Un-Aliased Quadrature (M = 256)
# ---------------------------------------------------------------------------
OFFSETS = (0, 6, 12)
R_VAL = 0.75
R3 = np.array([1.0, R_VAL, R_VAL], dtype=float)
MRT_U = R3 / np.linalg.norm(R3)
MRT_P = MRT_U ** 2  # (0.470588, 0.264706, 0.264706)

# Three drives: Regime I, Regime II (strictly in x_g < x < x_loc), Regime III
DRIVES_DBM = [-18.0, -12.9, -5.0]
PANEL_LABELS = ["I", "II", "III"]

# Apex zoom domain in spherical tangent amplitude coordinates: u_6 + u_12 <= U_SUM_MAX
# Unfolds the quadratic compression near e_0 (u_0^2 = 1 - u_6^2 - u_12^2) so the
# exact saddle (u_6 + u_12 = 0.207) sits 1/3 down from e_0 and u*_res (0.515) sits 4/5 down.
U_SUM_MAX = 0.64

M_QUAD = 256
_half = M_QUAD // 2
_m = np.arange(_half + 1)
_phi = 2.0 * np.pi * _m / M_QUAD
_w = np.full(_half + 1, 2.0 / M_QUAD)
_w[0] = 1.0 / M_QUAD
_w[-1] = 1.0 / M_QUAD
_c1 = np.cos(_phi)[None, :]
_s1 = np.sin(_phi)[None, :]
_c2 = np.cos(2.0 * _phi)[None, :]
_s2 = np.sin(2.0 * _phi)[None, :]
_w_row = _w[None, :]


def eval_logB_and_grad_batch(b3, U):
    """Exact balanced log B(u) and Euclidean gradient wrt u on (K, 3) array (M=256)."""
    U = np.asarray(U, dtype=float)
    a0 = (b3[0] * U[:, 0])[:, None]
    a1 = (b3[1] * U[:, 1])[:, None]
    a2 = (b3[2] * U[:, 2])[:, None]
    zr = a0 + a1 * _c1 + a2 * _c2
    zi = a1 * _s1 + a2 * _s2
    r = np.hypot(zr, zi)
    rmax = np.max(r, axis=1, keepdims=True)
    i0s = i0e(r)
    i1s = i1e(r)
    shift = np.exp(r - rmax) * _w_row
    B_sc = np.sum(i0s * shift, axis=1)
    logB = np.log(B_sc) + rmax[:, 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        fac = np.where(r > 1e-14, i1s * shift / r, 0.0)
    g0 = b3[0] * np.sum(fac * zr, axis=1) / B_sc
    g1 = b3[1] * np.sum(fac * (zr * _c1 + zi * _s1), axis=1) / B_sc
    g2 = b3[2] * np.sum(fac * (zr * _c2 + zi * _s2), axis=1) / B_sc
    return logB, np.stack([g0, g1, g2], axis=1)


def logF_to_Pdc_nW_vec(logF):
    """Exact vectorized Newton solve of (1 + 3.394125 y) e^y = F -> P_dc [nW]."""
    c = vldb.DC_COEFF
    lf = np.asarray(logF, dtype=float)
    y = np.where(lf > 0.0, np.maximum(lf - np.log1p(c * np.maximum(lf, 0.0)), 1e-12), 0.0)
    for _ in range(18):
        f = np.log1p(c * y) + y - lf
        df = c / (1.0 + c * y) + 1.0
        y = np.where(lf > 0.0, np.maximum(y - f / df, 0.0), 0.0)
    return ((vldb.V_D * y) ** 2 / vldb.R_L) * 1e9


def eval_direct_RF(b3, u, Q=40000):
    """Direct continuous-time RF quadrature E_t exp(sum b_j u_j cos(k_j t))."""
    t = 2.0 * np.pi * np.arange(Q) / Q
    ks = [1457 + o for o in OFFSETS]
    v = (b3[0] * u[0] * np.cos(ks[0] * t)
         + b3[1] * u[1] * np.cos(ks[1] * t)
         + b3[2] * u[2] * np.cos(ks[2] * t))
    vmax = np.max(v)
    return math.log(np.mean(np.exp(v - vmax))) + vmax


def embed16(b3, u3):
    b16 = [0.0] * 16
    u16 = [0.0] * 16
    for o, bv, uv in zip(OFFSETS, b3, u3):
        b16[o] = float(bv)
        u16[o] = float(uv)
    return b16, u16


def exact_kkt_and_hessian(b3, u):
    """Check KKT stationarity & spherical Hessian eigenvalues on S_+ via vldb."""
    b16, u16 = embed16(b3, u)
    logB, g16, M16 = vldb.eval_B_grad_hess(b16, u16, M=256)
    g = np.array([g16[o] for o in OFFSETS])
    M = np.array([[M16[o1][o2] for o2 in OFFSETS] for o1 in OFFSETS])
    H_logB = M - np.outer(g, g)
    lam = float(np.dot(g, u))
    gt = g - lam * u
    gt_feas = np.where((u <= 1e-12) & (gt < 0.0), 0.0, gt)
    H_sph = H_logB - lam * np.eye(3)
    if u[0] > 0.999999:
        B = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    elif u[1] > 0.999999:
        B = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 1.0]])
    elif u[2] > 0.999999:
        B = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
    else:
        e1 = np.array([-u[1], u[0], 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        B = np.column_stack([e1, e2])
    eigs = np.linalg.eigvalsh(B.T @ H_sph @ B)
    return logB, float(np.linalg.norm(gt_feas)), eigs, g, M, lam


def trace_riemannian_ascent(b3, u0, max_steps=4000, ds=0.005, tol=1e-11):
    """Exact projected Riemannian gradient ascent trajectory on S_+."""
    u = np.maximum(np.array(u0, dtype=float), 0.0)
    u /= np.linalg.norm(u)
    traj = [u.copy()]
    for _ in range(max_steps):
        _, G = eval_logB_and_grad_batch(b3, u[None, :])
        g = G[0]
        gt = g - np.dot(g, u) * u
        gt = np.where((u <= 1e-14) & (gt < 0.0), 0.0, gt)
        gn = np.linalg.norm(gt)
        if gn < tol:
            break
        step = min(ds, 0.4 * gn)
        un = np.maximum(u + (step / gn) * gt, 0.0)
        un /= np.linalg.norm(un)
        if np.linalg.norm(un - u) < 1e-12:
            traj.append(un.copy())
            break
        u = un
        traj.append(u.copy())
    return np.array(traj)


def find_strict_maxima_on_Splus(b3):
    """Exhaustive multi-start verification strictly enforcing u >= 0."""
    starts = []
    for i in range(1, 20):
        for j in range(1, 20 - i):
            p0, p1 = i / 20.0, j / 20.0
            p2 = 1.0 - p0 - p1
            starts.append([math.sqrt(p0), math.sqrt(p1), math.sqrt(p2)])
    for p0 in [0.90, 0.95, 0.975, 0.99, 0.997, 0.9995]:
        for f1 in [0.05, 0.25, 0.50, 0.65, 0.85, 0.95]:
            starts.append([math.sqrt(p0), math.sqrt((1 - p0) * f1), math.sqrt((1 - p0) * (1 - f1))])
    starts += [
        [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0],
        [0.8, 0.6, 0.0], [0.8, 0.0, 0.6], [0.0, 0.7071, 0.7071],
        MRT_U.tolist(),
    ]
    U = np.array(starts, dtype=float)
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    for _ in range(2500):
        _, G = eval_logB_and_grad_batch(b3, U)
        Gp = np.maximum(G, 0.0)
        norms = np.linalg.norm(Gp, axis=1, keepdims=True)
        Un = np.where(norms > 1e-15, Gp / np.maximum(norms, 1e-15), U)
        if np.max(np.linalg.norm(Un - U, axis=1)) < 1e-13:
            U = Un
            break
        U = Un

    cands = [np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0])]
    for uk in U:
        if not any(np.linalg.norm(uk - c) < 1e-4 for c in cands):
            cands.append(uk)

    strict_max = []
    for uk in cands:
        logB, kkt_res, eigs, g, M, lam = exact_kkt_and_hessian(b3, uk)
        if kkt_res > 1e-6:
            continue
        is_max = bool(np.all(eigs < -1e-9))
        if not is_max and np.any(uk < 1e-10):
            f0 = logB
            ok = True
            for d in np.eye(3):
                ut = uk + 1e-4 * d
                ut /= np.linalg.norm(ut)
                if np.linalg.norm(ut - uk) > 1e-9:
                    ft, _ = eval_logB_and_grad_batch(b3, ut[None, :])
                    if ft[0] > f0 + 1e-12:
                        ok = False
                        break
            is_max = ok and np.all(eigs <= 1e-9)
        if is_max:
            pdc = float(logF_to_Pdc_nW_vec(logB))
            strict_max.append({
                "u": uk, "p": uk ** 2, "logB": logB, "Pdc_nW": pdc,
                "eigs": eigs, "kkt": kkt_res,
            })
    strict_max.sort(key=lambda d: -d["logB"])
    return strict_max


def find_exact_saddle(b3, p_int):
    """Find exact mountain-pass saddle between e0 and u_int."""
    t_int = math.acos(math.sqrt(p_int[0]))
    ts = np.linspace(0.02, t_int * 0.92, 120)
    angs = np.linspace(0.05, math.pi / 2 - 0.05, 80)
    TT, AA = np.meshgrid(ts, angs, indexing="ij")
    U = np.stack([np.cos(TT), np.sin(TT) * np.cos(AA), np.sin(TT) * np.sin(AA)], axis=-1).reshape(-1, 3)
    F, _ = eval_logB_and_grad_batch(b3, U)
    F = F.reshape(len(ts), len(angs))
    ridge_idx = np.argmax(F, axis=1)
    ridge_F = F[np.arange(len(ts)), ridge_idx]
    sad_i = int(np.argmin(ridge_F))
    t0, a0 = float(ts[sad_i]), float(angs[ridge_idx[sad_i]])

    def gtan_sq(z):
        t, a = z
        u = np.array([math.cos(t), math.sin(t) * math.cos(a), math.sin(t) * math.sin(a)])
        _, G = eval_logB_and_grad_batch(b3, u[None, :])
        g = G[0]
        gt = g - np.dot(g, u) * u
        return float(np.dot(gt, gt))

    res = minimize(gtan_sq, [t0, a0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-22})
    ts_opt, as_opt = res.x
    u_sad = np.array([math.cos(ts_opt), math.sin(ts_opt) * math.cos(as_opt), math.sin(ts_opt) * math.sin(as_opt)])
    logB, kkt_res, eigs, _, _, _ = exact_kkt_and_hessian(b3, u_sad)
    return {
        "u": u_sad, "p": u_sad ** 2, "logB": logB,
        "Pdc_nW": float(logF_to_Pdc_nW_vec(logB)), "eigs": eigs, "kkt": kkt_res,
    }


def compute_separatrix_amp(b3, u_sum_max=U_SUM_MAX, n_ang=90):
    """Exact vectorized basin boundary curve in amplitude triangle u_6 + u_12 <= u_sum_max."""
    # Parameterize rays by f1 = u_6 / (u_6 + u_12) in (0, 1) and s = u_6 + u_12 in (0, u_sum_max]
    f1 = np.linspace(0.015, 0.985, n_ang)
    lo = np.full(n_ang, 0.01, dtype=float)
    hi = np.full(n_ang, u_sum_max, dtype=float)

    def batch_goes_to_e0(s_vec, steps=800, ds=0.008):
        u1 = s_vec * f1
        u2 = s_vec * (1.0 - f1)
        u0 = np.sqrt(np.maximum(1.0 - u1 * u1 - u2 * u2, 1e-12))
        U = np.stack([u0, u1, u2], axis=1)
        for _ in range(steps):
            _, G = eval_logB_and_grad_batch(b3, U)
            dot = np.sum(G * U, axis=1, keepdims=True)
            Gt = G - dot * U
            Gt = np.where((U <= 1e-14) & (Gt < 0.0), 0.0, Gt)
            gn = np.linalg.norm(Gt, axis=1, keepdims=True)
            if np.max(gn) < 1e-9:
                break
            step = np.minimum(ds, 0.45 * gn)
            with np.errstate(divide="ignore", invalid="ignore"):
                dU = np.where(gn > 1e-10, (step / gn) * Gt, 0.0)
            U = np.maximum(U + dU, 0.0)
            U /= np.linalg.norm(U, axis=1, keepdims=True)
        return U[:, 0] > 0.995

    for _ in range(15):
        mid = 0.5 * (lo + hi)
        is_e0 = batch_goes_to_e0(mid, steps=700, ds=0.008)
        lo = np.where(is_e0, mid, lo)
        hi = np.where(is_e0, hi, mid)

    s_mid = 0.5 * (lo + hi)
    u1 = s_mid * f1
    u2 = s_mid * (1.0 - f1)
    u0 = np.sqrt(np.maximum(1.0 - u1 * u1 - u2 * u2, 0.0))
    return np.stack([u0, u1, u2], axis=1)


# ---------------------------------------------------------------------------
# 2. Ternary Simplex Coordinate Helpers
# ---------------------------------------------------------------------------
SQRT3_2 = math.sqrt(3.0) / 2.0


def p_to_xy(p0, p1, p2):
    """Map barycentric weights (p0, p1, p2) -> equilateral triangle (x, y)."""
    x = 0.5 * p0 + 1.0 * p2
    y = SQRT3_2 * p0
    return x, y


def u_to_xy_amp_apex(u0, u1, u2, u_sum_max=U_SUM_MAX):
    """Map amplitude apex triangle (u1 + u2 <= u_sum_max) onto unit equilateral triangle."""
    q1 = u1 / u_sum_max
    q2 = u2 / u_sum_max
    q0 = 1.0 - q1 - q2
    return p_to_xy(q0, q1, q2)


def make_full_power_grid(N=160):
    pts_p = []
    idx_map = {}
    cnt = 0
    for i in range(N + 1):
        for j in range(N + 1 - i):
            p0 = i / N
            p1 = j / N
            p2 = max(0.0, 1.0 - p0 - p1)
            pts_p.append((p0, p1, p2))
            idx_map[(i, j)] = cnt
            cnt += 1
    pts_p = np.array(pts_p, dtype=float)
    tris = []
    for i in range(N):
        for j in range(N - i):
            a = idx_map[(i, j)]
            b = idx_map[(i + 1, j)]
            c = idx_map[(i, j + 1)]
            tris.append((a, b, c))
            if i + j + 1 < N:
                d = idx_map[(i + 1, j + 1)]
                tris.append((b, d, c))
    xs, ys = p_to_xy(pts_p[:, 0], pts_p[:, 1], pts_p[:, 2])
    return pts_p, mtri.Triangulation(xs, ys, np.array(tris, dtype=int))


def make_amp_apex_grid(N=160, u_sum_max=U_SUM_MAX):
    pts_u = []
    idx_map = {}
    cnt = 0
    for i in range(N + 1):
        for j in range(N + 1 - i):
            q0 = i / N
            q1 = j / N
            q2 = max(0.0, 1.0 - q0 - q1)
            u1 = q1 * u_sum_max
            u2 = q2 * u_sum_max
            u0 = math.sqrt(max(0.0, 1.0 - u1 * u1 - u2 * u2))
            pts_u.append((u0, u1, u2))
            idx_map[(i, j)] = cnt
            cnt += 1
    pts_u = np.array(pts_u, dtype=float)
    tris = []
    for i in range(N):
        for j in range(N - i):
            a = idx_map[(i, j)]
            b = idx_map[(i + 1, j)]
            c = idx_map[(i, j + 1)]
            tris.append((a, b, c))
            if i + j + 1 < N:
                d = idx_map[(i + 1, j + 1)]
                tris.append((b, d, c))
    xs, ys = u_to_xy_amp_apex(pts_u[:, 0], pts_u[:, 1], pts_u[:, 2], u_sum_max=u_sum_max)
    return pts_u, mtri.Triangulation(xs, ys, np.array(tris, dtype=int))


# ---------------------------------------------------------------------------
# 3. Run Numerical Verification & Prepare Data
# ---------------------------------------------------------------------------
x_loc_exact = vldb.invert_f_bessel(0.5 * R_VAL * R_VAL)
p_loc_exact = vldb.x_to_dbm(x_loc_exact)

_lo, _hi = 0.8 * x_loc_exact, 0.999 * x_loc_exact
_probe = np.array([[0.90, 0.35, 0.23]])
_probe /= np.linalg.norm(_probe)
for _ in range(32):
    _mid = 0.5 * (_lo + _hi)
    _u = _probe.copy()
    for _ in range(800):
        _, _G = eval_logB_and_grad_batch(_mid * R3, _u)
        _Gp = np.maximum(_G, 0.0)
        _u = _Gp / np.linalg.norm(_Gp)
    _f, _ = eval_logB_and_grad_batch(_mid * R3, _u)
    if _u[0, 0] < 0.995 and _f[0] > vldb.log_bessel_i0(_mid):
        _hi = _mid
    else:
        _lo = _mid
x_g_exact = _hi
p_g_exact = vldb.x_to_dbm(x_g_exact)

report_lines = [
    "CANDIDATE C — EXACT NUMERICAL VERIFICATION REPORT",
    "=" * 72,
    f"Sub-problem : 3-tone equally-spaced resonant triple (0, 6, 12)",
    f"Harmonics   : k = (1457, 1463, 1469), 2*k_6 = k_0 + k_12",
    f"Gains       : b = x * (1, {R_VAL}, {R_VAL}), ||r||_2 = {np.linalg.norm(R3):.6f}",
    f"MRT power   : p_MRT = ({MRT_P[0]:.4f}, {MRT_P[1]:.4f}, {MRT_P[2]:.4f})",
    f"Exact x_g   : {x_g_exact:.6f} ({p_g_exact:.4f} dBm)",
    f"Exact x_loc : {x_loc_exact:.6f} ({p_loc_exact:.4f} dBm) [Theorem A]",
    f"Window      : p_loc - p_g = {p_loc_exact - p_g_exact:.4f} dB",
    "",
]

panel_data = []
pts_full, tri_full = make_full_power_grid(N=160)
U_full = np.sqrt(np.maximum(pts_full, 0.0))

for idx, (lab, p_dbm) in enumerate(zip(PANEL_LABELS, DRIVES_DBM)):
    x = vldb.dbm_to_x(p_dbm)
    b3 = x * R3
    maxima = find_strict_maxima_on_Splus(b3)
    assert len(maxima) == (1 if idx != 1 else 2), f"Expected 1/2/1 maxima, got {len(maxima)} in panel {lab}"

    logB_grid, _ = eval_logB_and_grad_batch(b3, U_full)
    pdc_grid = logF_to_Pdc_nW_vec(logB_grid)
    pdc_star = maxima[0]["Pdc_nW"]
    pdc_norm = np.clip(pdc_grid / pdc_star, 0.0, 1.0)
    traj_mrt = trace_riemannian_ascent(b3, MRT_U, max_steps=3000, ds=0.006)

    _, _, _, g_st, M_st, mu_st = exact_kkt_and_hessian(b3, maxima[0]["u"])
    rho_r6 = float(np.max(np.abs(np.linalg.eigvalsh(M_st - np.outer(g_st, g_st))))) / mu_st

    report_lines.append(f"Panel {lab}: p_max = {p_dbm:.2f} dBm, x = {x:.6f}, S = {np.linalg.norm(b3):.6f}")
    report_lines.append(f"  Verified strict local maxima on S_+: {len(maxima)}")
    for k_m, m_info in enumerate(maxima):
        f_rf = eval_direct_RF(b3, m_info["u"], Q=40000)
        kind = "GLOBAL" if k_m == 0 else "LOCAL "
        report_lines.append(
            f"    [{kind}] u=({m_info['u'][0]:.4f},{m_info['u'][1]:.4f},{m_info['u'][2]:.4f}) "
            f"p=({m_info['p'][0]:.4f},{m_info['p'][1]:.4f},{m_info['p'][2]:.4f}) | "
            f"P_dc={m_info['Pdc_nW']:.4f} nW ({100*m_info['Pdc_nW']/pdc_star:.4f}%) | "
            f"Hess eigs=({m_info['eigs'][0]:+.4f},{m_info['eigs'][1]:+.4f}) | "
            f"|B_256-F_RF|={abs(m_info['logB']-f_rf):.2e}"
        )
    report_lines.append(f"  Report 6 spectral ratio rho_R6(u*) = {rho_r6:.4f}")
    report_lines.append(
        f"  MRT Riem-ascent endpoint: p=({traj_mrt[-1][0]**2:.4f}, {traj_mrt[-1][1]**2:.4f}, {traj_mrt[-1][2]**2:.4f})"
    )

    extra = {}
    if idx == 1:
        saddle = find_exact_saddle(b3, maxima[0]["p"])
        pts_u_apex, tri_apex = make_amp_apex_grid(N=160, u_sum_max=U_SUM_MAX)
        logB_apex, _ = eval_logB_and_grad_batch(b3, pts_u_apex)
        pdc_apex = logF_to_Pdc_nW_vec(logB_apex) / pdc_star
        sep_u = compute_separatrix_amp(b3, u_sum_max=U_SUM_MAX, n_ang=90)

        # Diverging trajectories on opposite sides of the dashed separatrix along the right flank
        # (generous clearance from '+' saddle so the saddle stays completely open & readable!)
        sep_f1 = sep_u[:, 1] / np.maximum(sep_u[:, 1] + sep_u[:, 2], 1e-12)
        f1_pair = 0.14
        k_p = int(np.argmin(np.abs(sep_f1 - f1_pair)))
        s_sep_p = sep_u[k_p, 1] + sep_u[k_p, 2]

        # Trapped crimson trajectory: starts clearly inside the e_0 basin -> sweeps cleanly up into e_0
        s_t = max(0.14, s_sep_p - 0.058)
        u1_t, u2_t = s_t * f1_pair, s_t * (1.0 - f1_pair)
        u0_t = math.sqrt(1.0 - u1_t**2 - u2_t**2)
        traj_trap = trace_riemannian_ascent(b3, [u0_t, u1_t, u2_t], max_steps=3500, ds=0.002)
        assert traj_trap[-1][0] > 0.999, f"Trapped trajectory missed e0: {traj_trap[-1]}"

        # Escaping dark-ink trajectory: starts clearly across the separatrix -> climbs into u*_res
        s_e = min(U_SUM_MAX - 0.05, s_sep_p + 0.050)
        u1_e, u2_e = s_e * f1_pair, s_e * (1.0 - f1_pair)
        u0_e = math.sqrt(1.0 - u1_e**2 - u2_e**2)
        traj_escape = trace_riemannian_ascent(b3, [u0_e, u1_e, u2_e], max_steps=3500, ds=0.002)
        assert traj_escape[-1][0] < 0.95, f"Escape trajectory missed interior peak: {traj_escape[-1]}"

        report_lines.append(
            f"  Exact saddle: u=({saddle['u'][0]:.4f},{saddle['u'][1]:.4f},{saddle['u'][2]:.4f}) "
            f"p=({saddle['p'][0]:.4f},{saddle['p'][1]:.4f},{saddle['p'][2]:.4f}) | "
            f"P_dc={saddle['Pdc_nW']:.4f} nW ({100*saddle['Pdc_nW']/pdc_star:.4f}%) | "
            f"Hess eigs=({saddle['eigs'][0]:+.4f},{saddle['eigs'][1]:+.4f})"
        )
        report_lines.append(
            f"  Barrier depth below e0: {100*(maxima[1]['Pdc_nW']-saddle['Pdc_nW'])/maxima[1]['Pdc_nW']:.4f}% DC"
        )
        report_lines.append(
            f"  Trapped start u=({u0_t:.4f},{u1_t:.4f},{u2_t:.4f}) -> end u=({traj_trap[-1][0]:.4f},{traj_trap[-1][1]:.4f},{traj_trap[-1][2]:.4f})"
        )
        extra = {
            "saddle": saddle,
            "tri_apex": tri_apex,
            "pdc_apex": pdc_apex,
            "sep_u": sep_u,
            "traj_trap": traj_trap,
            "traj_escape": traj_escape,
        }

    report_lines.append("")
    panel_data.append({
        "label": lab, "p_dbm": p_dbm, "x": x, "b3": b3,
        "maxima": maxima, "pdc_norm": pdc_norm, "pdc_star": pdc_star,
        "traj_mrt": traj_mrt, "rho_r6": rho_r6, "extra": extra,
    })

report_text = "\n".join(report_lines)
with open(os.path.join(OUT_DIR, "verification_report.txt"), "w", encoding="utf-8") as fh:
    fh.write(report_text)
print(report_text)

# ---------------------------------------------------------------------------
# 4. Render Publication-Grade IEEE Double-Column Figure (7.16 in wide)
# ---------------------------------------------------------------------------
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman", "CMU Serif", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 8.5,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Perceptual light-to-dark gray colormap capped at medium-dark charcoal (#56565E)
# so #111111 filled dots, 'x' MRT markers, and thin trajectories pop cleanly without heavy halos.
GRAY_CMAP = LinearSegmentedColormap.from_list(
    "academic_gray",
    [(0.0, "#FAFAFA"), (0.35, "#E4E4E7"), (0.70, "#ADADB4"), (0.90, "#7A7A82"), (1.0, "#54545C")],
    N=256,
)
INK = "#111113"
MID = "#52525B"
LIGHT_LINE = "#A1A1AA"
CRIMSON = "#9B1C1C"

# Exact IEEE double-column width = 7.16 in; height = 2.88 in (balanced top/bottom margins, strict 8-9 pt floor)
FIG_W, FIG_H = 7.16, 2.88
fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor="white")

# Three equal equilateral triangles in a row + generous amplitude-space apex zoom in the II-III gap
TRI_W = 1.62
TRI_H = TRI_W * SQRT3_2  # 1.403 in
Y_BOT = 0.56             # clean room for vertex labels + bottom inline symbol key

# Horizontal layout (inches) — generous clearances everywhere, zero touching!
# Panel I:   0.20 .. 1.82
# Panel II:  2.06 .. 3.68
# Apex zoom: 3.58 .. 4.54 (sits cleanly in upper V-space: II right edge at y_zoom=3.29, III left edge=5.01!)
# Panel III: 4.62 .. 6.24
# Colorbar:  6.44 .. 6.545 (tick labels + rotated label well inside 7.16 in!)
X_LEFT = [0.20, 2.06, 4.62]

axes = []
for i in range(3):
    ax = fig.add_axes([X_LEFT[i] / FIG_W, Y_BOT / FIG_H, TRI_W / FIG_W, TRI_H / FIG_H])
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.04, SQRT3_2 + 0.04)
    ax.set_aspect("equal")
    ax.axis("off")
    axes.append(ax)

# Magnified amplitude-space apex zoom inset symmetrically centered in the II-III V-gap,
# with data coordinate y = SQRT3_2 aligned to the EXACT same pixel height as Panels I-III!
ZOOM_W = 0.94
ZOOM_H = ZOOM_W * SQRT3_2  # 0.814 in
ZOOM_X = 3.68              # symmetric 0.33 in clearance from both Panel II right edge and Panel III left edge
ZOOM_Y = Y_BOT + (TRI_H - ZOOM_H) * (SQRT3_2 + 0.04) / (SQRT3_2 + 0.08)
ax_zoom = fig.add_axes([ZOOM_X / FIG_W, ZOOM_Y / FIG_H, ZOOM_W / FIG_W, ZOOM_H / FIG_H])
ax_zoom.set_xlim(-0.04, 1.04)
ax_zoom.set_ylim(-0.04, SQRT3_2 + 0.04)
ax_zoom.set_aspect("equal")
ax_zoom.axis("off")

# Shared vertical colorbar on far right (well inside 7.16 in!)
CB_X = 6.44
CB_W = 0.105
CB_Y = Y_BOT + 0.08
CB_H = TRI_H - 0.14
cax = fig.add_axes([CB_X / FIG_W, CB_Y / FIG_H, CB_W / FIG_W, CB_H / FIG_H])


def draw_ternary_frame(ax, lw=0.75):
    verts = [(0.5, SQRT3_2), (0.0, 0.0), (1.0, 0.0)]
    poly = Polygon(verts, closed=True, fill=False, edgecolor=INK, linewidth=lw, zorder=6)
    ax.add_patch(poly)


def plot_trajectory_with_arrow(ax, traj_u, color, lw=0.85, use_amp_apex=False, arrow_frac=0.55, zorder=8):
    if not use_amp_apex:
        p = traj_u ** 2
        xs, ys = p_to_xy(p[:, 0], p[:, 1], p[:, 2])
    else:
        xs, ys = u_to_xy_amp_apex(traj_u[:, 0], traj_u[:, 1], traj_u[:, 2], u_sum_max=U_SUM_MAX)
    ax.plot(xs, ys, color="white", lw=lw + 0.75, solid_capstyle="round", alpha=0.72, zorder=zorder - 0.5)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=zorder)
    dists = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xs), np.diff(ys)))])
    if dists[-1] > 0.04:
        target = arrow_frac * dists[-1]
        k = int(np.searchsorted(dists, target))
        k = max(1, min(k, len(xs) - 1))
        k0 = max(0, k - 2)
        ax.annotate(
            "", xy=(xs[k], ys[k]), xytext=(xs[k0], ys[k0]),
            arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.18", color=color, lw=lw, shrinkA=0, shrinkB=0),
            zorder=zorder + 0.5,
        )


def format_pdc(pdc_nw):
    if pdc_nw >= 1000.0:
        return rf"{pdc_nw / 1000.0:.2f}\,\mu\mathrm{{W}}"
    return rf"{pdc_nw:.1f}\,\mathrm{{nW}}"


SUBTITLES = [
    r"1-tone ($x < x_{\mathrm{B2}}$), $7.2\,\mathrm{nW}$",
    r"2 peaks ($x_g < x < x_{\mathrm{loc}}$), $79.9\,\mathrm{nW}$",
    r"Multitone ($\rho_{\mathrm{R6}} < 1$), $4.84\,\mu\mathrm{W}$",
]

main_levels_fill = np.linspace(0.0, 1.0, 65)
main_levels_line = [0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.97]
tcf_ref = None

# Figure-level header alignment well above all triangles AND aligned apex zoom inset
TITLE_Y_FIG = (Y_BOT + TRI_H + 0.49) / FIG_H
SUBTITLE_Y_FIG = (Y_BOT + TRI_H + 0.30) / FIG_H

for i, (ax, pd) in enumerate(zip(axes, panel_data)):
    tcf = ax.tricontourf(tri_full, pd["pdc_norm"], levels=main_levels_fill, cmap=GRAY_CMAP, vmin=0.0, vmax=1.0, zorder=1)
    if i == 0:
        tcf_ref = tcf
    ax.tricontour(tri_full, pd["pdc_norm"], levels=main_levels_line, colors="#27272A", linewidths=0.42, alpha=0.55, zorder=3)
    draw_ternary_frame(ax, lw=0.75)

    # Vertex labels centered directly beneath corners (8.5 pt regular weight, clean inter-panel gap)
    ax.text(0.50, SQRT3_2 + 0.048, r"$e_0$", ha="center", va="bottom", fontsize=8.5, color=INK)
    ax.text(0.00, -0.052, r"$e_6$", ha="center", va="top", fontsize=8.5, color=INK)
    ax.text(1.00, -0.052, r"$e_{12}$", ha="center", va="top", fontsize=8.5, color=INK)
    if i == 0:
        ax.text(0.50, -0.068, r"power $(u_0^2, u_6^2, u_{12}^2)$", ha="center", va="top", fontsize=8.0, color=MID)

    # Panel title & concise non-overlapping subtitle (8.0-9.0 pt floor!)
    xc_fig = (X_LEFT[i] + 0.5 * TRI_W) / FIG_W
    fig.text(
        xc_fig, TITLE_Y_FIG,
        rf"{pd['label']}: $p_{{\max}} = {pd['p_dbm']:.1f}\,\mathrm{{dBm}}$",
        ha="center", va="bottom", fontsize=9.0, color=INK,
    )
    fig.text(
        xc_fig, SUBTITLE_Y_FIG,
        SUBTITLES[i],
        ha="center", va="bottom", fontsize=8.0, color=MID,
    )

    # MRT point (small x) + MRT gradient-ascent trajectory
    mx, my = p_to_xy(*MRT_P)
    plot_trajectory_with_arrow(ax, pd["traj_mrt"], color=INK, lw=0.78, arrow_frac=0.52, zorder=8)
    ax.plot(mx, my, marker="x", markersize=4.5, markeredgewidth=1.0, color=INK, zorder=10)
    if i == 2:
        ax.text(mx + 0.055, my - 0.055, r"MRT", ha="left", va="top", fontsize=8.0, color=INK, zorder=11)
    else:
        ax.text(mx + 0.050, my - 0.025, r"MRT", ha="left", va="top", fontsize=8.0, color=INK, zorder=11)

    # Mark strict local maxima: filled solid black dot = global, crisp white-filled open circle = local
    for k_m, m_info in enumerate(pd["maxima"]):
        px, py = p_to_xy(*m_info["p"])
        if k_m == 0:
            ax.plot(px, py, marker="o", markersize=4.8, markerfacecolor=INK, markeredgecolor="white", markeredgewidth=0.4, zorder=12)
        else:
            ax.plot(px, py, marker="o", markersize=4.8, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.05, zorder=12)

    # Panel II: mark the zoom crop arc u_6 + u_12 = U_SUM_MAX with a thin SOLID hairline
    # matching the callout lines (reserving '--' exclusively for the separatrix inside the zoom!)
    if i == 1:
        f_bnd = np.linspace(0.0, 1.0, 80)
        u1_b = U_SUM_MAX * f_bnd
        u2_b = U_SUM_MAX * (1.0 - f_bnd)
        u0_b = np.sqrt(np.maximum(1.0 - u1_b**2 - u2_b**2, 0.0))
        xb, yb = p_to_xy(u0_b**2, u1_b**2, u2_b**2)
        ax.plot(xb, yb, color="white", lw=1.15, alpha=0.55, zorder=8.8)
        ax.plot(xb, yb, color="#8A8A93", lw=0.60, linestyle="-", zorder=9)

# ---------------------------------------------------------------------------
# 5. Render Magnified Amplitude-Space Apex Zoom Inset for Panel II
# ---------------------------------------------------------------------------
ex = panel_data[1]["extra"]
tri_apex = ex["tri_apex"]
pdc_apex = ex["pdc_apex"]
max_II = panel_data[1]["maxima"]
sad_II = ex["saddle"]

# Focused shading on [0.9945, 1.0000] so BOTH dark peaks (e_0 & u*_res) + light saddle neck pop cleanly!
Z_MIN, Z_MAX = 0.9945, 1.0000
pdc_apex_clip = np.clip(pdc_apex, Z_MIN, Z_MAX)
zoom_fill_levels = np.linspace(Z_MIN, Z_MAX, 56)
ax_zoom.tricontourf(tri_apex, pdc_apex_clip, levels=zoom_fill_levels, cmap=GRAY_CMAP, vmin=Z_MIN, vmax=Z_MAX, zorder=1)

# Crisp contours showing the double-well topology & figure-8 saddle level curve!
sad_level = sad_II["Pdc_nW"] / panel_data[1]["pdc_star"]
zoom_line_levels = [0.9955, 0.9970, 0.9980, 0.9985, 0.9990, 0.9995, 0.99985]
ax_zoom.tricontour(tri_apex, pdc_apex, levels=zoom_line_levels, colors="#27272A", linewidths=0.40, alpha=0.62, zorder=3)
ax_zoom.tricontour(tri_apex, pdc_apex, levels=[sad_level], colors=INK, linewidths=0.55, linestyles=":", zorder=4)

draw_ternary_frame(ax_zoom, lw=0.72)

# Exact basin boundary (separatrix) cleanly cutting through the saddle
sep_u = ex["sep_u"]
sx, sy = u_to_xy_amp_apex(sep_u[:, 0], sep_u[:, 1], sep_u[:, 2], u_sum_max=U_SUM_MAX)
ax_zoom.plot(sx, sy, color=MID, lw=0.80, linestyle="--", zorder=7)

# Diverging trajectories on opposite sides of the dashed separatrix:
# Crimson (the ONE crimson element) = trapped ascent into suboptimal e_0;
# Dark ink = escaping ascent into global u*_res.
plot_trajectory_with_arrow(ax_zoom, ex["traj_trap"], color=CRIMSON, lw=1.10, use_amp_apex=True, arrow_frac=0.68, zorder=9)
plot_trajectory_with_arrow(ax_zoom, ex["traj_escape"], color=INK, lw=0.75, use_amp_apex=True, arrow_frac=0.58, zorder=8)

# Saddle marker (+) — cleanly uncluttered
sad_x, sad_y = u_to_xy_amp_apex(*sad_II["u"], u_sum_max=U_SUM_MAX)
ax_zoom.plot(sad_x, sad_y, marker="+", markersize=5.2, markeredgewidth=0.95, color=INK, zorder=11)

# Both maxima inside apex zoom
g_x, g_y = u_to_xy_amp_apex(*max_II[0]["u"], u_sum_max=U_SUM_MAX)
l_x, l_y = u_to_xy_amp_apex(*max_II[1]["u"], u_sum_max=U_SUM_MAX)
ax_zoom.plot(g_x, g_y, marker="o", markersize=4.8, markerfacecolor=INK, markeredgecolor="white", markeredgewidth=0.4, zorder=12)
ax_zoom.plot(l_x, l_y, marker="o", markersize=4.8, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.05, zorder=12)

# Direct labels in open whitespace around apex zoom (strict >= 8.0 pt print floor, zero overlaps!)
ax_zoom.text(0.50, SQRT3_2 + 0.055, r"$e_0$ (local)", ha="center", va="bottom", fontsize=8.0, color=INK)
ax_zoom.annotate(
    r"saddle",
    xy=(sad_x - 0.03, sad_y), xytext=(0.14, sad_y + 0.02),
    ha="right", va="center", fontsize=8.0, color=MID,
    arrowprops=dict(arrowstyle="-", color=MID, lw=0.45, shrinkA=1, shrinkB=2),
    zorder=11,
)
ax_zoom.annotate(
    r"$u^*_{\mathrm{res}}$",
    xy=(g_x + 0.035, g_y), xytext=(1.02, 0.24),
    ha="left", va="center", fontsize=8.2, color=INK,
    arrowprops=dict(arrowstyle="-", color=INK, lw=0.45, shrinkA=1, shrinkB=3),
    zorder=11,
)
ax_zoom.text(0.76, 0.67, r"trapped", ha="left", va="center", fontsize=8.0, color=CRIMSON)
ax_zoom.text(
    0.50, -0.068,
    r"Zoom: $u_6 + u_{12} \leq 0.64$" + "\n" + r"($P_{\mathrm{dc}}/P_{\mathrm{dc}}^* \in [0.9945, 1]$)",
    ha="center", va="top", fontsize=8.0, color=MID, linespacing=1.22,
)

# Matching thin solid callout hairlines connecting Panel II's crop arc to the aligned apex zoom
# (con_top is strictly horizontal since zoom apex aligns with Panel II apex!)
p_br_edge = (1.0 - U_SUM_MAX**2, 0.0, U_SUM_MAX**2)
con_top = ConnectionPatch(
    xyA=p_to_xy(1.0, 0.0, 0.0), coordsA=axes[1].transData,
    xyB=(0.50, SQRT3_2), coordsB=ax_zoom.transData,
    color="#8A8A93", linewidth=0.58, linestyle="-", zorder=1,
)
con_br = ConnectionPatch(
    xyA=p_to_xy(*p_br_edge), coordsA=axes[1].transData,
    xyB=(0.0, 0.0), coordsB=ax_zoom.transData,
    color="#8A8A93", linewidth=0.58, linestyle="-", zorder=1,
)
fig.add_artist(con_top)
fig.add_artist(con_br)

# ---------------------------------------------------------------------------
# 6. Shared Colorbar & Minimal Non-Redundant Unboxed Symbol Key
# ---------------------------------------------------------------------------
cbar = fig.colorbar(tcf_ref, cax=cax, ticks=[0.0, 0.25, 0.5, 0.75, 1.0])
cbar.outline.set_linewidth(0.55)
cbar.outline.set_edgecolor(INK)
cbar.ax.tick_params(labelsize=8.0, length=2.5, width=0.5, pad=2.5, colors=INK)
cbar.set_label(r"$P_{\mathrm{dc}}(u) / P_{\mathrm{dc}}^*$", fontsize=8.5, color=INK, labelpad=4)

key_handles = [
    Line2D([0], [0], marker="o", linestyle="none", markersize=4.6, markerfacecolor=INK, markeredgecolor="white", markeredgewidth=0.35, label=r"Global max"),
    Line2D([0], [0], marker="o", linestyle="none", markersize=4.6, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.0, label=r"Local max"),
    Line2D([0], [0], color=MID, lw=0.80, linestyle="--", label=r"Separatrix"),
]
fig.legend(
    handles=key_handles,
    loc="lower center",
    bbox_to_anchor=(0.455, 0.018),
    ncol=3,
    frameon=False,
    fontsize=8.0,
    handletextpad=0.40,
    columnspacing=1.8,
    handlelength=1.6,
)

pdf_path = os.path.join(OUT_DIR, "candidate_C_landscape.pdf")
png_path = os.path.join(OUT_DIR, "candidate_C_landscape.png")
fig.savefig(pdf_path, dpi=300)
fig.savefig(png_path, dpi=300)
plt.close(fig)
print(f"\nSaved:\n  {pdf_path}\n  {png_path}")
