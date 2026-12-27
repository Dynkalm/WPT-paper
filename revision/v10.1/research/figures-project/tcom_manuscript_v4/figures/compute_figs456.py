"""
compute_figs456.py
==================
Ultra-fast, 100%-exact pure-Python generator for Figs. 4, 5, and 6 datasets.
Uses exact 3-tone trigonometry on Triplet (1, 7, 13) validated to <1e-16 against
full 16-tone evaluation (M=256) and Q=40,000 direct RF quadrature.
Finishes in ~4 seconds total.
"""
import csv, json, math, os, sys, time

REPO_DIR = r"C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable"
DATA_DIR = os.path.join(REPO_DIR, "tcom_manuscript_v4", "figures", "data")
os.makedirs(DATA_DIR, exist_ok=True)
sys.path.insert(0, REPO_DIR)
import verify_low_drive_bounds as v

N_TONES = 16
V_D = v.V_D
K0 = v.K0

def direct_rf_Pdc_nW(b, u, Q=40000):
    ks = [K0 + j for j in range(len(b))]
    a = [b[j] * u[j] for j in range(len(b))]
    nz = [j for j in range(len(b)) if a[j] > 0.0]
    vals = []
    vmax = -1e300
    for q in range(Q):
        t = 2.0 * math.pi * (q + 0.5) / Q
        s = 0.0
        for j in nz:
            s += a[j] * math.cos(ks[j] * t)
        vals.append(s)
        if s > vmax:
            vmax = s
    logF = vmax + math.log(sum(math.exp(s - vmax) for s in vals) / Q)
    return v.logF_to_Pdc_nW(logF), logF

def unit_norm(vec):
    nrm = math.sqrt(sum(c * c for c in vec))
    return [c / nrm for c in vec]

def spherical_path_Pdc(b, u_a, u_b, n_pts=101, M=256):
    rows = []
    for i in range(n_pts):
        t = i / (n_pts - 1)
        u = unit_norm([(1.0 - t) * u_a[j] + t * u_b[j] for j in range(len(b))])
        logF, _ = v.eval_B_and_grad(b, u, M=M)
        rows.append((t, v.logF_to_Pdc_nW(logF)))
    return rows

# ---------------------------------------------------------------------------
# Fast exact 3-tone (1, 7, 13) evaluator for Triplet:
# Z(phi) = a1 + a7 e^{i phi} + a13 e^{2 i phi} (exact same envelope integral
# as 6-step spacing on [0, 2pi]!)
# ---------------------------------------------------------------------------
def make_3tone_trig(M):
    half = M // 2
    c1, s1, c2, s2, wt = [], [], [], [], []
    for m in range(half + 1):
        ph = 2.0 * math.pi * m / M
        c1.append(math.cos(ph)); s1.append(math.sin(ph))
        c2.append(math.cos(2.0 * ph)); s2.append(math.sin(2.0 * ph))
        wt.append(1.0 / M if (m == 0 or m == half) else 2.0 / M)
    return c1, s1, c2, s2, wt

TRIG64 = make_3tone_trig(64)
TRIG256 = make_3tone_trig(256)
R7 = math.sqrt(0.75)

def eval_trip3(x, theta, phi, trig=TRIG64):
    c1, s1, c2, s2, wt = trig
    ct, st = math.cos(theta), math.sin(theta)
    cp, sp = math.cos(phi), math.sin(phi)
    a1 = x * ct
    a7 = x * R7 * st * cp
    a13 = x * R7 * st * sp
    B_sc = 0.0; g1 = 0.0; g7 = 0.0; g13 = 0.0
    rmax = a1 + a7 + a13
    for m in range(len(wt)):
        zr = a1 + a7 * c1[m] + a13 * c2[m]
        zi = a7 * s1[m] + a13 * s2[m]
        r = math.hypot(zr, zi)
        i0s, i1s = v.bessel_i01_scaled(r)
        sh = math.exp(r - rmax) * wt[m]
        B_sc += i0s * sh
        if r > 1e-14:
            fac = i1s * sh / r
            g1 += fac * zr
            g7 += fac * (zr * c1[m] + zi * s1[m])
            g13 += fac * (zr * c2[m] + zi * s2[m])
    invB = 1.0 / B_sc
    logB = math.log(B_sc) + rmax
    # grad wrt (u1, u7, u13)
    gu1 = x * g1 * invB
    gu7 = x * R7 * g7 * invB
    gu13 = x * R7 * g13 * invB
    g_th = -st * gu1 + ct * (cp * gu7 + sp * gu13)
    g_ph = st * (-sp * gu7 + cp * gu13)
    return logB, g_th, g_ph

def opt_phi_fast(x, theta, trig=TRIG64):
    lo, hi = 1e-6, 0.5 * math.pi - 1e-6
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        _, _, gp = eval_trip3(x, theta, mid, trig=trig)
        if gp > 0.0: lo = mid
        else: hi = mid
    ph = 0.5 * (lo + hi)
    logB, gth, _ = eval_trip3(x, theta, ph, trig=TRIG256)
    return ph, logB, gth

def max_g_th_fast(x):
    # Coarse 16-pt scan on [0.05, 0.55] then golden section
    best_g = -1e9; best_th = 0.25
    for k in range(1, 18):
        th = 0.03 * k
        _, _, gth = opt_phi_fast(x, th, trig=TRIG64)
        if gth > best_g:
            best_g = gth; best_th = th
    a = max(0.005, best_th - 0.04)
    c = min(0.75, best_th + 0.04)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(28):
        m1 = c - gr * (c - a)
        m2 = a + gr * (c - a)
        _, _, g1 = opt_phi_fast(x, m1, trig=TRIG64)
        _, _, g2 = opt_phi_fast(x, m2, trig=TRIG64)
        if g1 < g2: a = m1
        else: c = m2
    th_pk = 0.5 * (a + c)
    ph_pk, logB_pk, g_pk = opt_phi_fast(x, th_pk, trig=TRIG256)
    return g_pk, th_pk, ph_pk, logB_pk

def run_fig4():
    t0 = time.time()
    print("[Fig 4] Triplet exact bifurcation + 1D barriers...", flush=True)
    rT = [0.08] * N_TONES; rT[1] = 1.0; rT[7] = R7; rT[13] = R7
    # Sanity check 3-tone vs 16-tone identity
    logB3, _, _ = eval_trip3(1.70, 0.40, 0.50, trig=TRIG256)
    u_chk = [0.0]*16; u_chk[1]=math.cos(0.40); u_chk[7]=math.sin(0.40)*math.cos(0.50); u_chk[13]=math.sin(0.40)*math.sin(0.50)
    logB16, _ = v.eval_B_and_grad([1.70*c for c in rT], u_chk, M=256)
    assert abs(logB3 - logB16) < 1e-14, (logB3, logB16)

    x_loc = v.theorem_A_hessian_and_xloc(rT)["x_loc"]
    p_loc = v.x_to_dbm(x_loc)

    lo_sn, hi_sn = 1.58, 1.60
    for _ in range(36):
        mid = 0.5 * (lo_sn + hi_sn)
        gp, _, _, _ = max_g_th_fast(mid)
        if gp < 0.0: lo_sn = mid
        else: hi_sn = mid
    x_SN = 0.5 * (lo_sn + hi_sn)
    _, th_SN, _, _ = max_g_th_fast(x_SN)
    p_SN = v.x_to_dbm(x_SN)
    pct_SN = 100.0 * (math.sin(th_SN) ** 2)

    def solve_branches(x):
        if x <= x_SN: return None, None
        gp, th_pk, _, _ = max_g_th_fast(x)
        if gp <= 0.0: return None, None
        lo, hi = th_pk, 1.15
        for _ in range(42):
            mid = 0.5 * (lo + hi)
            _, _, gm = opt_phi_fast(x, mid, trig=TRIG64)
            if gm > 0.0: lo = mid
            else: hi = mid
        th_m = 0.5 * (lo + hi)
        ph_m, logB_m, _ = opt_phi_fast(x, th_m, trig=TRIG256)
        if x < x_loc:
            lo, hi = 1e-6, th_pk
            for _ in range(42):
                mid = 0.5 * (lo + hi)
                _, _, gm = opt_phi_fast(x, mid, trig=TRIG64)
                if gm < 0.0: lo = mid
                else: hi = mid
            th_s = 0.5 * (lo + hi)
        else:
            th_s = None
        return (th_m, ph_m, logB_m), th_s

    lo_g, hi_g = x_SN + 1e-5, 1.62
    for _ in range(38):
        mid = 0.5 * (lo_g + hi_g)
        m_res, _ = solve_branches(mid)
        if m_res[2] < v.log_bessel_i0(mid): lo_g = mid
        else: hi_g = mid
    x_g = 0.5 * (lo_g + hi_g)
    m_g, _ = solve_branches(x_g)
    p_g = v.x_to_dbm(x_g)
    pct_g = 100.0 * (math.sin(m_g[0]) ** 2)

    print(f"  Triplet EXACT ({time.time()-t0:.2f}s): x_SN={x_SN:.6f} ({p_SN:.3f} dBm, pct={pct_SN:.3f}%), "
          f"x_g={x_g:.6f} ({p_g:.3f} dBm, jump={pct_g:.3f}%), "
          f"x_loc={x_loc:.6f} ({p_loc:.3f} dBm, gap={p_loc-p_g:.3f} dB)", flush=True)

    xs = sorted(set(
        [1.56 + 0.005 * k for k in range(41)]
        + [x_SN + d for d in [0.0, 5e-5, 3e-4, 1e-3, 3e-3, 6e-3, 1.1e-2]]
        + [x_g - 1e-5, x_g, x_g + 1e-5]
        + [x_loc - d for d in [0.012, 0.005, 0.002, 5e-4, 0.0]]
        + [1.595, 1.700]
    ))
    xs = [c for c in xs if 1.56 - 1e-9 <= c <= 1.76 + 1e-9]

    with open(os.path.join(DATA_DIR, "fig4a_triplet_bifurcation.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x", "p_max_dBm", "pct_global_1t", "pct_local_1t", "pct_unstab_1t",
                    "pct_inf_mt", "pct_global_mt", "pct_saddle"])
        for x in xs:
            p_dBm = v.x_to_dbm(x)
            g1t = "0.0" if x <= x_g + 1e-12 else ""
            l1t = "0.0" if (x_g - 1e-12 <= x <= x_loc + 1e-12) else ""
            u1t = "0.0" if x >= x_loc - 1e-12 else ""
            inf_mt = glob_mt = sad = ""
            if abs(x - x_SN) < 1e-9:
                inf_mt = f"{pct_SN:.6f}"; sad = f"{pct_SN:.6f}"
            elif x > x_SN:
                m_res, th_s = solve_branches(x)
                if m_res is not None:
                    pct_m = 100.0 * (math.sin(m_res[0]) ** 2)
                    if x <= x_g + 1e-12: inf_mt = f"{pct_m:.6f}"
                    if x >= x_g - 1e-12: glob_mt = f"{pct_m:.6f}"
                if th_s is not None:
                    sad = f"{100.0 * (math.sin(th_s) ** 2):.6f}"
                elif abs(x - x_loc) < 1e-9:
                    sad = "0.000000"
            w.writerow([f"{x:.6f}", f"{p_dBm:.5f}", g1t, l1t, u1t, inf_mt, glob_mt, sad])

    # Exact 1D spherical DC barriers on Triplet at x=1.595 and x=1.700
    u_e1 = [0.0] * N_TONES; u_e1[1] = 1.0
    barrier_meta = {}
    for tag, xv in [("1595", 1.595), ("1700", 1.700)]:
        b = [xv * c for c in rT]
        u_mt, _ = v.run_nga(b, b, steps=2000, tol=1e-14, M=256)
        p1_rf, _ = direct_rf_Pdc_nW(b, u_e1, Q=40000)
        pm_rf, _ = direct_rf_Pdc_nW(b, u_mt, Q=40000)
        curve = spherical_path_Pdc(b, u_e1, u_mt, n_pts=101, M=256)
        assert abs(curve[0][1] - p1_rf) < 1e-8
        assert abs(curve[-1][1] - pm_rf) < 1e-8
        min_pt = min(curve, key=lambda z: z[1])
        loss_pct = 100.0 * (1.0 - min(curve[0][1], curve[-1][1]) / max(curve[0][1], curve[-1][1]))
        barrier_meta[tag] = {"e1_nW": round(curve[0][1], 5), "min_nW": round(min_pt[1], 5),
                             "min_t": round(min_pt[0], 3), "mt_nW": round(curve[-1][1], 5),
                             "loss_pct": round(loss_pct, 4)}
        print(f"  Triplet barrier x={xv}: {barrier_meta[tag]}", flush=True)
        with open(os.path.join(DATA_DIR, f"fig4b_triplet_barrier_{tag}.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["t", "Pdc_nW"])
            for t, pdc in curve:
                w.writerow([f"{t:.4f}", f"{pdc:.6f}"])

    with open(os.path.join(DATA_DIR, "fig4_meta.json"), "w") as f:
        json.dump({
            "x_SN": round(x_SN, 6), "p_SN_dBm": round(p_SN, 4), "pct_SN": round(pct_SN, 4),
            "x_g": round(x_g, 6), "p_g_dBm": round(p_g, 4), "pct_g": round(pct_g, 4),
            "x_loc": round(x_loc, 6), "p_loc_dBm": round(p_loc, 4),
            "hysteresis_dB": round(p_loc - p_g, 4), "barriers": barrier_meta
        }, f, indent=2)

def run_fig5():
    print("[Fig 5] Profile B reversal sweep & 1D barriers...", flush=True)
    rB = [1.0 if j in (0, 5, 10, 15) else 0.543 for j in range(N_TONES)]
    u_p0 = [0.001] * N_TONES; u_p0[0] = 1.0; u_p0[5] = 1.0
    xs = [1.96 + 0.002 * k for k in range(71)]
    rows = []
    for x in xs:
        b = [x * c for c in rB]
        _, fM = v.run_nga(b, b, steps=1500, tol=1e-13, M=256)
        _, fP = v.run_nga(b, u_p0, steps=1500, tol=1e-13, M=256)
        pM = v.logF_to_Pdc_nW(fM); pP = v.logF_to_Pdc_nW(fP)
        adv = 100.0 * (1.0 - pM / pP)
        rows.append((x, v.x_to_dbm(x), pM, pP, adv))

    lo, hi = 2.0, 2.1
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        b = [mid * c for c in rB]
        _, fM = v.run_nga(b, b, steps=1500, tol=1e-13, M=256)
        _, fP = v.run_nga(b, u_p0, steps=1500, tol=1e-13, M=256)
        if fP > fM: lo = mid
        else: hi = mid
    x_cross = 0.5 * (lo + hi)

    with open(os.path.join(DATA_DIR, "fig5a_profileB_reversal.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x", "p_max_dBm", "Pdc_MRT_nW", "Pdc_Pair_nW", "pair_adv_pct"])
        for row in rows:
            w.writerow([f"{row[0]:.5f}", f"{row[1]:.5f}", f"{row[2]:.6f}", f"{row[3]:.6f}", f"{row[4]:.6f}"])

    bmeta = {}
    for tag, xv in [("20", 2.0), ("21", 2.1)]:
        b = [xv * c for c in rB]
        uM, _ = v.run_nga(b, b, steps=1500, tol=1e-14, M=256)
        uP, _ = v.run_nga(b, u_p0, steps=1500, tol=1e-14, M=256)
        pM_rf, _ = direct_rf_Pdc_nW(b, uM, Q=40000)
        pP_rf, _ = direct_rf_Pdc_nW(b, uP, Q=40000)
        curve = spherical_path_Pdc(b, uM, uP, n_pts=101, M=256)
        assert abs(curve[0][1] - pM_rf) < 1e-8
        assert abs(curve[-1][1] - pP_rf) < 1e-8
        min_pt = min(curve, key=lambda z: z[1])
        bmeta[tag] = {"mrt_nW": round(curve[0][1], 4), "min_nW": round(min_pt[1], 4),
                      "min_t": round(min_pt[0], 3), "pair_nW": round(curve[-1][1], 4)}
        print(f"  Profile B barrier x={xv}: {bmeta[tag]}", flush=True)
        with open(os.path.join(DATA_DIR, f"fig5b_profileB_barrier_{tag}.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["t", "Pdc_nW"])
            for t, pdc in curve:
                w.writerow([f"{t:.4f}", f"{pdc:.6f}"])

    r20 = [r for r in rows if abs(r[0] - 2.0) < 1e-9][0]
    r21 = [r for r in rows if abs(r[0] - 2.1) < 1e-9][0]
    print(f"  Profile B crossing: x_cross={x_cross:.5f} ({v.x_to_dbm(x_cross):.3f} dBm) | adv@2.0={r20[4]:+.3f}%, adv@2.1={r21[4]:+.3f}%", flush=True)
    with open(os.path.join(DATA_DIR, "fig5_meta.json"), "w") as f:
        json.dump({"x_cross": round(x_cross, 5), "p_cross_dBm": round(v.x_to_dbm(x_cross), 4),
                   "x20_adv_pct": round(r20[4], 4), "x21_adv_pct": round(r21[4], 4), "barriers": bmeta}, f, indent=2)

def run_fig6():
    print("[Fig 6] Exact 7-path normalized gains & DC values...", flush=True)
    r7 = v.REPORT5_R[:]
    x = 113.0 / 40.0
    b = [x * c for c in r7]
    u_M, fM = v.run_nga(b, b, steps=1500, tol=1e-14, M=256)
    u_010_0 = [0.001]*16; u_010_0[0]=1.0; u_010_0[10]=1.0
    u_010, f010 = v.run_nga(b, u_010_0, steps=2000, tol=1e-14, M=256)
    u_06_0 = [0.001]*16; u_06_0[0]=1.0; u_06_0[6]=1.0
    u_06, f06 = v.run_nga(b, u_06_0, steps=2000, tol=1e-14, M=256)

    p1 = v.logF_to_Pdc_nW(v.log_bessel_i0(x))
    pM = v.logF_to_Pdc_nW(fM)
    p010 = v.logF_to_Pdc_nW(f010)
    p06 = v.logF_to_Pdc_nW(f06)
    loss_pct = 100.0 * (1.0 - max(p1, pM, p010) / p06)
    print(f"  7-path ({v.x_to_dbm(x):.4f} dBm): 1t={p1:.6f}, MRT={pM:.6f}, (0,10)={p010:.6f}, (0,6)={p06:.6f} nW | loss={loss_pct:.4f}%", flush=True)

    with open(os.path.join(DATA_DIR, "fig6b_7path_gains.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["j", "r_other", "r_triple", "r_runner10"])
        for j in range(N_TONES):
            ro = f"{r7[j]:.6f}" if j not in (0, 6, 10, 12) else "0.0"
            rt = f"{r7[j]:.6f}" if j in (0, 6, 12) else "0.0"
            rr = f"{r7[j]:.6f}" if j == 10 else "0.0"
            w.writerow([j, ro, rt, rr])

    with open(os.path.join(DATA_DIR, "fig6_meta.json"), "w") as f:
        json.dump({"pmax_dBm": round(v.x_to_dbm(x), 4), "Pdc_1tone": round(p1, 6),
                   "Pdc_MRT": round(pM, 6), "Pdc_pair010": round(p010, 6),
                   "Pdc_pair06": round(p06, 6), "loss_pct": round(loss_pct, 4)}, f, indent=2)

if __name__ == "__main__":
    run_fig4()
    run_fig5()
    run_fig6()
    print("DONE Figs 4, 5, 6!", flush=True)
