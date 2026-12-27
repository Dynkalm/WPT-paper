"""Compute exact bifurcation branches (1-tone, multitone stable, index-1 saddle),
exact fold point p_SN, exact spherical Hessian stability, and MRT/1-tone DC loss
for the canonical Table-1 link: Flat-tail (r = 0.75, i* = 0).

All objective/gradient/Hessian evaluations import directly from
../../verify_low_drive_bounds.py (un-aliased M=128 for S<=10, M=256 for S>10).
"""
import csv, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import verify_low_drive_bounds as V

N = V.N_TONES
R = [1.0] + [0.75] * (N - 1)


def norm2(v):
    return math.sqrt(sum(x * x for x in v))


def neff(u):
    return 1.0 / sum(x ** 4 for x in u)


def solve_linear(A, b):
    """Gaussian elimination with partial pivoting (pure Python, small N<=17)."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-15:
            return None
        M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= diag
        for r in range(n):
            if r != col and M[r][col] != 0.0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def sym_eigs_jacobi(A, max_iter=200):
    """All eigenvalues of a small symmetric matrix via cyclic Jacobi."""
    n = len(A)
    M = [row[:] for row in A]
    for _ in range(max_iter):
        max_off = 0.0
        p, q = 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(M[i][j])
                if v > max_off:
                    max_off = v
                    p, q = i, j
        if max_off < 1e-13:
            break
        diff = M[q][q] - M[p][p]
        if abs(M[p][q]) < 1e-15 * abs(diff):
            t = M[p][q] / diff
        else:
            phi = diff / (2.0 * M[p][q])
            t = 1.0 / (abs(phi) + math.sqrt(phi * phi + 1.0))
            if phi < 0.0:
                t = -t
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        tau = s / (1.0 + c)
        mpq = M[p][q]
        M[p][p] -= t * mpq
        M[q][q] += t * mpq
        M[p][q] = M[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                mrp, mrq = M[r][p], M[r][q]
                M[r][p] = M[p][r] = mrp - s * (mrq + tau * mrp)
                M[r][q] = M[q][r] = mrq + s * (mrp - tau * mrq)
    return sorted([M[i][i] for i in range(n)], reverse=True)


def spherical_hessian_eigs(b, u):
    """Eigenvalues of the Riemannian Hessian of L(u)=log B(u) on the unit sphere S^{N-1}."""
    M_quad = V.adaptive_M(b)
    lb, g, M_mat = V.eval_B_grad_hess(b, u, M=M_quad)
    # Hessian of L = log B is H_L = M_mat - g g^T
    # Spherical Hessian on tangent space T_u S^{N-1} is P_T (H_L - (u^T g) I) P_T
    lam = sum(u[j] * g[j] for j in range(N))
    # Build orthonormal basis Q (N x (N-1)) of u^perp via Householder reflection
    # Pick pivot coordinate with largest |u_k|
    piv = max(range(N), key=lambda j: abs(u[j]))
    # Householder vector v = u + sgn(u_piv) e_piv
    v = u[:]
    sgn = 1.0 if u[piv] >= 0.0 else -1.0
    v[piv] += sgn
    vn2 = sum(x * x for x in v)
    # Columns of I - 2 v v^T / vn2 excluding column piv form an orthonormal basis of u^perp
    basis = []
    for k in range(N):
        if k == piv:
            continue
        col = [(-2.0 * v[i] * v[k] / vn2) + (1.0 if i == k else 0.0) for i in range(N)]
        basis.append(col)
    # H_ambient = M_mat - g g^T - lam I
    H = [[M_mat[i][j] - g[i] * g[j] - (lam if i == j else 0.0) for j in range(N)] for i in range(N)]
    # Project: H_tan[a][c] = basis[a]^T H basis[c]
    d = N - 1
    Hb = [[sum(H[i][j] * basis[c][j] for j in range(N)) for i in range(N)] for c in range(d)]
    H_tan = [[sum(basis[a][i] * Hb[c][i] for i in range(N)) for c in range(d)] for a in range(d)]
    return lb, g, lam, sym_eigs_jacobi(H_tan)


def newton_kkt(b, u_init, max_iter=30, tol=1e-12):
    """Solve KKT system g_L(u) - lam * u = 0, ||u||^2 = 1 via exact damped Newton.
    Works for BOTH stable maxima and index-1 saddle points!"""
    M_quad = V.adaptive_M(b)
    u = u_init[:]
    nu = norm2(u)
    u = [v / nu for v in u]
    _, g, _ = V.eval_B_grad_hess(b, u, M=M_quad)
    lam = sum(u[j] * g[j] for j in range(N))
    for _ in range(max_iter):
        lb, g, M_mat = V.eval_B_grad_hess(b, u, M=M_quad)
        # Residual F(u, lam) = [g - lam*u; 0.5*(||u||^2 - 1)]
        res = [g[j] - lam * u[j] for j in range(N)] + [0.5 * (sum(x * x for x in u) - 1.0)]
        r_norm = norm2(res)
        if r_norm < tol:
            return u, lb, r_norm
        # Jacobian of [g - lam*u; 0.5*(||u||^2 - 1)] wrt [u; lam]
        J = [[0.0] * (N + 1) for _ in range(N + 1)]
        for i in range(N):
            for j in range(N):
                J[i][j] = (M_mat[i][j] - g[i] * g[j]) - (lam if i == j else 0.0)
            J[i][N] = -u[i]
            J[N][i] = u[i]
        step = solve_linear(J, [-x for x in res])
        if step is None:
            return None, None, 1e9
        # Damping if step is large or violates nonnegativity
        alpha = 1.0
        max_du = max(abs(step[j]) for j in range(N))
        if max_du > 0.25:
            alpha = 0.25 / max_du
        for _bt in range(12):
            u_try = [u[j] + alpha * step[j] for j in range(N)]
            if min(u_try) < -1e-9:
                alpha *= 0.5
                continue
            u_try = [max(0.0, x) for x in u_try]
            lam_try = lam + alpha * step[N]
            _, g_try = V.eval_B_and_grad(b, u_try, M=M_quad)
            res_try = [g_try[j] - lam_try * u_try[j] for j in range(N)] + [0.5 * (sum(x * x for x in u_try) - 1.0)]
            if norm2(res_try) < r_norm or alpha < 1e-4:
                u = u_try
                lam = lam_try
                break
            alpha *= 0.5
    lb, g, _ = V.eval_B_grad_hess(b, u, M=M_quad)
    res = [g[j] - lam * u[j] for j in range(N)] + [0.5 * (sum(x * x for x in u) - 1.0)]
    return u, lb, norm2(res)


def nga(b, u0, steps=6000, tol=1e-12):
    M_quad = V.adaptive_M(b)
    u = [max(0.0, v) for v in u0]
    n = norm2(u)
    u = [v / n for v in u]
    for _ in range(steps):
        _, g = V.eval_B_and_grad(b, u, M=M_quad)
        gn = norm2([max(0.0, v) for v in g])
        if gn == 0.0:
            break
        un = [max(0.0, v) / gn for v in g]
        if math.sqrt(sum((un[j] - u[j]) ** 2 for j in range(N))) < tol:
            u = un
            break
        u = un
    lb, _ = V.eval_B_and_grad(b, u, M=M_quad)
    return u, lb


def main():
    # 1. Cross-check Table 1 thresholds
    res_A = V.theorem_A_hessian_and_xloc(R)
    x_loc = res_A["x_loc"]
    p_loc = V.x_to_dbm(x_loc)
    th_B = V.compute_all_low_drive_thresholds(R)
    x_B2 = th_B["x_B2"]
    p_B2 = V.x_to_dbm(x_B2)
    x_attr = th_B["x_attr"]
    p_attr = V.x_to_dbm(x_attr)
    x_g = V.compute_x_g(R, x_loc, n_bisect=24)
    p_g = V.x_to_dbm(x_g)
    x_R6 = V.compute_x_high_R6(R, x_loc)
    p_R6 = V.x_to_dbm(x_R6)

    print(f"Table-1 verification for Flat-tail (r=0.75, i*=0):")
    print(f"  x_attr = {x_attr:.6f} ({p_attr:.4f} dBm)")
    print(f"  x_B2   = {x_B2:.6f} ({p_B2:.4f} dBm)")
    print(f"  x_g    = {x_g:.6f} ({p_g:.4f} dBm)")
    print(f"  x_loc  = {x_loc:.6f} ({p_loc:.4f} dBm)")
    print(f"  x_R6   = {x_R6:.6f} ({p_R6:.4f} dBm)")

    # 2. Trace upper multitone branch downward from p = 0 dBm to find exact fold p_SN!
    # Start at p = -18.0 dBm with NGA + Newton polish, then step down finely
    x0 = V.dbm_to_x(-18.0)
    u_up, _ = nga([x0 * v for v in R], R[:])
    u_up, _, err = newton_kkt([x0 * v for v in R], u_up)
    print(f"Initial upper branch at -18.0 dBm: N_eff={neff(u_up):.4f}, err={err:.2e}")

    # Step down by 0.05 dB until Newton fails or eigenvalue crosses 0, then bisect p_SN
    p_cur = -18.0
    u_prev = u_up[:]
    while p_cur > -21.0:
        p_next = p_cur - 0.02
        x_next = V.dbm_to_x(p_next)
        b_next = [x_next * v for v in R]
        u_try, lb_try, err_try = newton_kkt(b_next, u_prev, max_iter=30, tol=1e-11)
        if u_try is None or err_try > 1e-8 or neff(u_try) < 1.5:
            break
        _, _, _, eigs = spherical_hessian_eigs(b_next, u_try)
        if eigs[0] >= 0.0:
            break
        p_cur = p_next
        u_prev = u_try
    print(f"Upper branch valid down to p={p_cur:.4f} dBm, N_eff={neff(u_prev):.4f}")

    # Fine bisection for p_SN in [p_cur - 0.02, p_cur]
    lo, hi = p_cur - 0.02, p_cur
    u_hi = u_prev[:]
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        xm = V.dbm_to_x(mid)
        bm = [xm * v for v in R]
        # NGA from u_hi to test if multitone basin still exists (or Newton)
        ut, lbt, et = newton_kkt(bm, u_hi, max_iter=40, tol=1e-11)
        if ut is not None and et < 1e-8 and neff(ut) > 1.5:
            _, _, _, eigs = spherical_hessian_eigs(bm, ut)
            if eigs[0] < 0.0:
                hi = mid
                u_hi = ut
                continue
        lo = mid
    p_sn = hi
    x_sn = V.dbm_to_x(p_sn)
    b_sn = [x_sn * v for v in R]
    lb_sn, _, _, eigs_sn = spherical_hessian_eigs(b_sn, u_hi)
    pdc_1t_sn = V.logF_to_Pdc_nW(V.log_bessel_i0(x_sn))
    pdc_mt_sn = V.logF_to_Pdc_nW(lb_sn)
    loss_sn = 100.0 * (1.0 - pdc_mt_sn / pdc_1t_sn)
    print(f"EXACT FOLD p_SN = {p_sn:.5f} dBm (x_SN = {x_sn:.6f}), N_eff(SN) = {neff(u_hi):.4f}, "
          f"lam_max = {eigs_sn[0]:.3e}, DC loss vs 1t = {loss_sn:.3f}%")

    # Verify MRT converges to multitone just above p_SN and to 1-tone just below p_SN
    for dp in (-0.005, +0.001, +0.005, +0.02):
        pt = p_sn + dp
        xt = V.dbm_to_x(pt)
        bt = [xt * v for v in R]
        um, lbm = nga(bt, R[:], steps=15000, tol=1e-12)
        p1 = V.logF_to_Pdc_nW(V.log_bessel_i0(xt))
        pm = V.logF_to_Pdc_nW(lbm)
        print(f"  Check p_SN{dp:+.3f} ({pt:.4f} dBm): MRT -> N_eff={neff(um):.3f}, MRT loss={100*(1-pm/max(p1,pm)):.3f}%")

    # 3. Compute exact upper stable branch & exact unstable saddle branch across dense p_grid!
    # Build a rich p grid covering [-25.0, 0.0] with ultra-fine spacing near p_SN, p_g, p_loc
    ps_set = set()
    # Coarse grid every 0.25 dB
    for k in range(101):
        ps_set.add(round(-25.0 + 0.25 * k, 4))
    # Fine grid around p_SN to p_g (-20.34 to -19.4)
    for dp in [0.0002, 0.001, 0.003, 0.008, 0.015, 0.03, 0.05, 0.08, 0.12, 0.16, 0.22, 0.30, 0.40, 0.50, 0.60, 0.70]:
        ps_set.add(round(p_sn + dp, 5))
    for k in range(1, 20):
        ps_set.add(round(-20.34 + 0.05 * k, 4))
    # Fine grid near p_loc (-12.8 to -12.28)
    for p_val in [-12.70, -12.60, -12.50, -12.40, -12.35, -12.32, -12.30, -12.29, round(p_loc - 0.001, 5)]:
        ps_set.add(p_val)
    # Exact special thresholds
    ps_set.add(round(p_sn, 5))
    ps_set.add(round(p_g, 5))
    ps_set.add(round(p_loc, 5))
    p_grid = sorted(p for p in ps_set if -25.0 <= p <= 0.0)

    # Trace UPPER STABLE branch upward from p_sn
    upper = {}
    u_cur = u_hi[:]
    for p in p_grid:
        if p < p_sn - 1e-9:
            continue
        x = V.dbm_to_x(p)
        b = [x * v for v in R]
        ut, lbt, et = newton_kkt(b, u_cur, max_iter=30, tol=1e-12)
        if ut is None or et > 1e-9:
            ut, lbt = nga(b, u_cur, steps=6000, tol=1e-12)
            ut, lbt, et = newton_kkt(b, ut, max_iter=30, tol=1e-12)
        _, _, _, eigs = spherical_hessian_eigs(b, ut)
        assert eigs[0] < 1e-8, f"Upper branch not stable at p={p}: {eigs[0]}"
        u_cur = ut
        upper[p] = (ut, lbt, eigs[0])

    # Trace UNSTABLE SADDLE branch from p = -19.58 (found via geodesic separatrix bisection + Newton)
    # downward to p_sn and upward to p_loc!
    def find_saddle_seed(p_seed):
        x = V.dbm_to_x(p_seed)
        b = [x * v for v in R]
        um = upper[p_seed][0]
        lo_t, hi_t = 0.0, 1.0
        for _ in range(35):
            mid = 0.5 * (lo_t + hi_t)
            u0 = [(1.0 - mid) * (1.0 if j == 0 else 0.0) + mid * um[j] for j in range(N)]
            u_end, _ = nga(b, u0, steps=1500, tol=1e-9)
            if neff(u_end) > 1.2:
                hi_t = mid
            else:
                lo_t = mid
        t = 0.5 * (lo_t + hi_t)
        u_sep = [(1.0 - t) * (1.0 if j == 0 else 0.0) + t * um[j] for j in range(N)]
        us, lbs, errs = newton_kkt(b, u_sep, max_iter=40, tol=1e-12)
        _, _, _, eigs = spherical_hessian_eigs(b, us)
        print(f"Saddle seed at p={p_seed}: N_eff={neff(us):.4f}, err={errs:.2e}, top2_eigs=({eigs[0]:.4e}, {eigs[1]:.4e})")
        return us

    p_seed = round(p_g, 5)
    u_sad_seed = find_saddle_seed(p_seed)

    saddle = {}
    # Go downward from p_seed to p_sn
    down_ps = [p for p in reversed(p_grid) if p_sn - 1e-9 <= p <= p_seed + 1e-9]
    u_cur = u_sad_seed[:]
    for p in down_ps:
        x = V.dbm_to_x(p)
        b = [x * v for v in R]
        ut, lbt, et = newton_kkt(b, u_cur, max_iter=40, tol=1e-12)
        if ut is not None and et < 1e-9:
            _, _, _, eigs = spherical_hessian_eigs(b, ut)
            if eigs[0] > -1e-6 and eigs[1] < 1e-6:
                u_cur = ut
                saddle[p] = (ut, lbt, eigs[0], eigs[1])

    # Go upward from p_seed to p_loc
    up_ps = [p for p in p_grid if p_seed - 1e-9 <= p <= p_loc + 1e-9]
    u_cur = u_sad_seed[:]
    for p in up_ps:
        x = V.dbm_to_x(p)
        b = [x * v for v in R]
        if abs(p - p_loc) < 1e-4:
            e0 = [1.0] + [0.0] * (N - 1)
            saddle[p] = (e0, V.log_bessel_i0(x), 0.0, -1.0)
            continue
        ut, lbt, et = newton_kkt(b, u_cur, max_iter=40, tol=1e-12)
        if ut is not None and et < 1e-9:
            _, _, _, eigs = spherical_hessian_eigs(b, ut)
            if eigs[0] > -1e-6 and eigs[1] < 1e-6:
                u_cur = ut
                saddle[p] = (ut, lbt, eigs[0], eigs[1])

    print(f"Exact saddle traced over {len(saddle)} points, p in [{min(saddle):.4f}, {max(saddle):.4f}]")
    print(f"  At p_SN ({p_sn:.5f}): upper N_eff={neff(upper[round(p_sn,5)][0]):.4f}, "
          f"saddle N_eff={neff(saddle[min(saddle)][0]):.4f}")

    # 4. Compute exact MRT cold-start basin & DC losses across entire p_grid and write clean CSV!
    csv_path = os.path.join(HERE, "bifurcation_data.csv")
    rows = []
    for p in p_grid:
        x = V.dbm_to_x(p)
        b = [x * v for v in R]
        lb_1t = V.log_bessel_i0(x)
        pdc_1t = V.logF_to_Pdc_nW(lb_1t)
        one_tone_stable = (x < x_loc - 1e-9)

        has_mt = (p in upper)
        if has_mt:
            u_mt, lb_mt, _ = upper[p]
            neff_mt = neff(u_mt)
            pdc_mt = V.logF_to_Pdc_nW(lb_mt)
        else:
            neff_mt = None
            pdc_mt = None

        has_sad = (p in saddle)
        if has_sad:
            u_sd, lb_sd, _, _ = saddle[p]
            neff_sd = neff(u_sd)
            pdc_sd = V.logF_to_Pdc_nW(lb_sd)
        else:
            neff_sd = None
            pdc_sd = None

        # Exact global best
        pdc_best = pdc_1t if (not has_mt) else max(pdc_1t, pdc_mt)
        global_branch = "1tone" if (not has_mt or pdc_1t >= pdc_mt) else "multitone"

        # Cold-start MRT convergence (verified against exact fixed points!)
        # Below p_SN: unique 1tone; above p_SN: check exact NGA from MRT
        if not has_mt:
            mrt_branch = "1tone"
            mrt_neff = 1.0
            pdc_mrt = pdc_1t
        else:
            # Verify near p_SN with extra steps; far above p_SN it converges fast
            u_m, lb_m = nga(b, R[:], steps=(12000 if p < -19.8 else 3000), tol=1e-11)
            if neff(u_m) > 1.5:
                mrt_branch = "multitone"
                mrt_neff = neff_mt
                pdc_mrt = pdc_mt
            else:
                mrt_branch = "1tone"
                mrt_neff = 1.0
                pdc_mrt = pdc_1t

        mrt_loss_pct = max(0.0, 100.0 * (1.0 - pdc_mrt / pdc_best))
        t1_loss_pct = (max(0.0, 100.0 * (1.0 - pdc_1t / pdc_best)) if one_tone_stable else 0.0)
        mt_rel_pct = (100.0 * pdc_mt / pdc_best) if has_mt else None
        t1_rel_pct = (100.0 * pdc_1t / pdc_best) if one_tone_stable else None

        rows.append({
            "p_max_dBm": p,
            "x": x,
            "S": x * norm2(R),
            "one_tone_stable": int(one_tone_stable),
            "neff_1tone": 1.0 if one_tone_stable else "",
            "neff_multitone": f"{neff_mt:.6f}" if has_mt else "",
            "neff_saddle": f"{neff_sd:.6f}" if has_sad else "",
            "global_branch": global_branch,
            "mrt_branch": mrt_branch,
            "mrt_neff": f"{mrt_neff:.6f}",
            "Pdc_1tone_nW": f"{pdc_1t:.6f}",
            "Pdc_multitone_nW": f"{pdc_mt:.6f}" if has_mt else "",
            "Pdc_best_nW": f"{pdc_best:.6f}",
            "mrt_loss_pct": f"{mrt_loss_pct:.6f}",
            "one_tone_loss_pct": f"{t1_loss_pct:.6f}",
            "rel_pdc_1tone_pct": f"{t1_rel_pct:.6f}" if t1_rel_pct is not None else "",
            "rel_pdc_multitone_pct": f"{mt_rel_pct:.6f}" if mt_rel_pct is not None else "",
        })

    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    meta = {
        "profile": "Flat-tail (r=0.75, i*=0)",
        "r": R,
        "x_attr": x_attr, "p_attr_dBm": p_attr,
        "x_B2": x_B2, "p_B2_dBm": p_B2,
        "x_SN": x_sn, "p_SN_dBm": p_sn, "neff_SN": neff(u_hi), "mrt_loss_SN_pct": loss_sn,
        "x_g": x_g, "p_g_dBm": p_g, "neff_mt_at_xg": neff(upper[round(p_g,5)][0]),
        "x_loc": x_loc, "p_loc_dBm": p_loc, "neff_mt_at_xloc": neff(upper[round(p_loc,5)][0]),
        "x_R6": x_R6, "p_R6_dBm": p_R6,
    }
    with open(os.path.join(HERE, "bifurcation_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)

    # Print key rows around transitions
    print("\nKey points in bifurcation_data.csv:")
    for row in rows:
        p = row["p_max_dBm"]
        if (abs(p - p_sn) < 0.05) or (abs(p - p_g) < 0.06) or (abs(p - p_loc) < 0.06) or p in (-25.0, -21.0, -20.0, -18.0, -16.0, -14.0, -10.0, -5.0, 0.0):
            print(f"  p={p:8.4f} | 1t={row['one_tone_stable']} | N_mt={str(row['neff_multitone'])[:6]:>6} | N_sd={str(row['neff_saddle'])[:6]:>6} | glob={row['global_branch']:<9} | mrt={row['mrt_branch']:<9} | mrtL={float(row['mrt_loss_pct']):6.2f}% | 1tL={float(row['one_tone_loss_pct']):6.2f}%")


if __name__ == "__main__":
    main()
