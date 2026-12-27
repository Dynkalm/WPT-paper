"""Compute intermediate exact points along the canonical boundaries so
TikZ curves have zero visible polygonal kinks near r in [0.85, 0.98]."""
import sys
sys.path.insert(0, r"C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable")
import verify_low_drive_bounds as V

N = V.N_TONES
r_list = [0.475, 0.525, 0.625, 0.675, 0.725, 0.775, 0.825, 0.875, 0.920, 0.935, 0.965, 0.975]

print("r,p_B2_sym,p_loc_sym,p_R6_edge")
for r_val in r_list:
    r_edge = [0.45 * r_val] * N
    r_edge[0] = 1.0; r_edge[6] = r_val; r_edge[12] = r_val

    r_sym = [0.45 * r_val] * N
    r_sym[7] = 1.0; r_sym[6] = r_val; r_sym[8] = r_val

    b_s = V.compute_all_low_drive_thresholds(r_sym)
    xloc_sym = V.invert_f_bessel((r_val ** 2) / (1.0 + r_val ** 2))
    xloc_unp = V.invert_f_bessel(0.5 * (r_val ** 2))
    xR6_e = V.compute_x_high_R6(r_edge, xloc_unp)

    print(
        f"{r_val:.4f},"
        f"{V.x_to_dbm(b_s['x_B2']):.2f},"
        f"{V.x_to_dbm(xloc_sym):.2f},"
        f"{V.x_to_dbm(xR6_e):.2f}",
        flush=True,
    )
