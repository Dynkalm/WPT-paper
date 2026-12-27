"""Compute exact boundary extensions for both canonical 16-tone families
(edge-leader resonant triple and centered-leader symmetric pair) at extra r
values so phase-diagram curves reach the axis borders cleanly without
eyeballed extrapolation. Imports verify_low_drive_bounds.py (read-only)."""
import sys
import time

sys.path.insert(0, r"C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable")
import verify_low_drive_bounds as V

N = V.N_TONES

# Extra r values near r -> 1 and around r in [0.35, 0.45]
r_list = [0.38, 0.40, 0.42, 0.96, 0.97, 0.98, 0.99, 0.995]

print("r,p_B2_sym,p_loc_sym,p_B2_edge,p_g_edge,p_loc_unp,p_R6_edge")
for r_val in r_list:
    t0 = time.time()
    r_edge = [0.45 * r_val] * N
    r_edge[0] = 1.0
    r_edge[6] = r_val
    r_edge[12] = r_val

    r_sym = [0.45 * r_val] * N
    r_sym[7] = 1.0
    r_sym[6] = r_val
    r_sym[8] = r_val

    b_e = V.compute_all_low_drive_thresholds(r_edge)
    b_s = V.compute_all_low_drive_thresholds(r_sym)
    xloc_unp = V.invert_f_bessel(0.5 * (r_val ** 2))
    xloc_sym = V.invert_f_bessel((r_val ** 2) / (1.0 + r_val ** 2))
    xg_e = V.compute_x_g(r_edge, xloc_unp, n_bisect=18)
    xR6_e = V.compute_x_high_R6(r_edge, xloc_unp)

    print(
        f"{r_val:.4f},"
        f"{V.x_to_dbm(b_s['x_B2']):.2f},"
        f"{V.x_to_dbm(xloc_sym):.2f},"
        f"{V.x_to_dbm(b_e['x_B2']):.2f},"
        f"{V.x_to_dbm(xg_e):.2f},"
        f"{V.x_to_dbm(xloc_unp):.2f},"
        f"{V.x_to_dbm(xR6_e):.2f}",
        flush=True,
    )
