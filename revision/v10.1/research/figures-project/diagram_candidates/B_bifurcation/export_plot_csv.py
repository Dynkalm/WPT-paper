"""Post-process bifurcation_data.csv and bifurcation_meta.json into clean
PGFPlots-ready columns (using exact fold closure and NaN for inactive segments)
while keeping all physical columns in bifurcation_data.csv.
"""
import csv, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "bifurcation_meta.json")) as fh:
    meta = json.load(fh)

p_sn = meta["p_SN_dBm"]
p_g = meta["p_g_dBm"]
p_loc = meta["p_loc_dBm"]
neff_sn = meta["neff_SN"]
loss_sn = meta["mrt_loss_SN_pct"]

with open(os.path.join(HERE, "bifurcation_data.csv")) as fh:
    raw = list(csv.DictReader(fh))

# Build enriched rows including exact pre-fold zero point for clean vertical step
# and exact fold closure on upper & saddle curves.
out = []
inserted_pre_sn = False

for r in raw:
    p = float(r["p_max_dBm"])
    x = float(r["x"])
    S = float(r["S"])
    one_t = int(r["one_tone_stable"])
    n_mt = float(r["neff_multitone"]) if r["neff_multitone"] != "" else None
    n_sd = float(r["neff_saddle"]) if r["neff_saddle"] != "" else None
    mrt_l = float(r["mrt_loss_pct"])
    t1_l = float(r["one_tone_loss_pct"])

    # Insert exact pre-fold point (p_SN - 1e-4) where MRT loss is still 0
    if (not inserted_pre_sn) and p >= p_sn - 1e-6:
        inserted_pre_sn = True
        out.append({
            "p_max_dBm": f"{p_sn - 1e-4:.5f}",
            "x": f"{meta['x_SN']:.6f}",
            "S": f"{meta['x_SN'] * 3.0721328:.6f}",
            "neff_global_1t": "1.000000",
            "neff_local_1t": "nan",
            "neff_mrt_trap": "nan",
            "neff_global_mt": "nan",
            "neff_saddle": "nan",
            "mrt_loss_pct": "0.000000",
            "one_tone_loss_pct": "0.000000",
            "Pdc_1tone_nW": r["Pdc_1tone_nW"],
            "Pdc_multitone_nW": "nan",
            "Pdc_best_nW": r["Pdc_best_nW"],
        })

    # Snap exact fold point
    is_sn = abs(p - p_sn) < 1e-4
    is_g = abs(p - p_g) < 1e-4
    is_loc = abs(p - p_loc) < 1e-4

    # Assign segmented columns cleanly for PGFPlots
    g1t = "1.000000" if (p <= p_g + 1e-4) else "nan"
    l1t = "1.000000" if (p_g - 1e-4 <= p <= p_loc + 1e-4) else "nan"

    if is_sn:
        mrt_trap = f"{neff_sn:.6f}"
        sd_val = f"{neff_sn:.6f}"
        gmt = "nan"
        mrt_l_out = f"{loss_sn:.6f}"
    else:
        mrt_trap = f"{n_mt:.6f}" if (n_mt is not None and p <= p_g + 1e-4) else "nan"
        gmt = f"{n_mt:.6f}" if (n_mt is not None and p >= p_g - 1e-4) else "nan"
        if is_loc:
            sd_val = "1.000000"
        elif n_sd is not None:
            sd_val = f"{n_sd:.6f}"
        else:
            sd_val = "nan"
        mrt_l_out = "0.000000" if p >= p_g - 1e-4 else f"{mrt_l:.6f}"

    out.append({
        "p_max_dBm": f"{p:.5f}",
        "x": f"{x:.6f}",
        "S": f"{S:.6f}",
        "neff_global_1t": g1t,
        "neff_local_1t": l1t,
        "neff_mrt_trap": mrt_trap,
        "neff_global_mt": gmt,
        "neff_saddle": sd_val,
        "mrt_loss_pct": mrt_l_out,
        "one_tone_loss_pct": f"{t1_l:.6f}",
        "Pdc_1tone_nW": r["Pdc_1tone_nW"],
        "Pdc_multitone_nW": r["Pdc_multitone_nW"] if r["Pdc_multitone_nW"] != "" else "nan",
        "Pdc_best_nW": r["Pdc_best_nW"],
    })

csv_out = os.path.join(HERE, "bifurcation_plot_data.csv")
with open(csv_out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

print(f"Wrote {len(out)} rows to {csv_out}")
