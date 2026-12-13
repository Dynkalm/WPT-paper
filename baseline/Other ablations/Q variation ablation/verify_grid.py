#!/usr/bin/env python3
"""Reproduce the audit's grid checks; does not rerun manuscript basin counts.

Run: OPENBLAS_NUM_THREADS=1 python3 verify_grid.py --out results
Requires numpy and scipy. All grids are periodic rectangle rules, not trapz.
"""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
import sys

import numpy as np
import scipy

N = 16
DELTA_F = 625e3
F = 910e6 + DELTA_F * np.arange(1, N + 1)
OMEGA = 2 * np.pi * F
T = 1 / DELTA_F
ALPHA = np.sqrt(2 * 50) / (1.05 * 0.02586)


def basis(q, shift=0.0):
    t = (np.arange(q) + shift) / q * T
    tau = (t + T / 2) % T - T / 2
    return tau, np.cos(OMEGA[:, None] * tau)


def evaluate(s, h, c):
    x = ALPHA * ((h * s) @ c)
    peak = x.max()
    w = np.exp(x - peak)
    total = w.sum()
    w /= total
    return float(peak + np.log(total) - np.log(len(x))), c @ w


def scp_endpoint(h, power, c):
    """Same MRT-initialized fixed-point iteration as original_audit_math.py."""
    s = np.sqrt(power) * h / np.linalg.norm(h)
    converged = False
    for iteration in range(1, 41):
        _, phi = evaluate(s, h, c)
        g = h * phi
        if np.min(g) <= 0:
            raise RuntimeError("Positive-gradient assumption failed in this check")
        new = np.sqrt(power) * g / np.linalg.norm(g)
        if np.linalg.norm(new - s) < 1e-13:
            s, converged = new, True
            break
        s = new
    return s, iteration, converged


def approximation(s, h, tau):
    a = h * s
    total = a.sum()
    center = a @ OMEGA / total
    delta = OMEGA - center
    theta = (center * tau + np.pi) % (2 * np.pi) - np.pi
    variance = (a * delta**2).sum() / total
    x = ALPHA * total - ALPHA * total / 2 * (theta**2 + variance * tau**2)
    w = np.exp(x - x.max())
    w /= w.sum()
    u, v, z = w @ theta**2, w @ (theta * tau), w @ tau**2
    return 1 - 0.5 * (u + 2 * delta * v + delta**2 * z)


def angle_degrees(a, b):
    """Stable near-zero angle, avoiding rounded-to-one arccos."""
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    cosine = float(a @ b)
    return float(np.degrees(np.arctan2(np.linalg.norm(a - cosine * b), cosine)))


def metrics(case, mode, h, power, q, shift):
    tau, c = basis(q, shift)
    s = np.sqrt(power) * h / np.linalg.norm(h)
    iteration, converged = 0, False
    if mode == "scp_endpoint":
        s, iteration, converged = scp_endpoint(h, power, c)
    logf, phi = evaluate(s, h, c)
    gradient = ALPHA * h * phi
    mapped = np.sqrt(power) * gradient / np.linalg.norm(gradient)
    trial = np.maximum(s + 1e-3 * gradient, 0)
    trial *= min(1.0, np.sqrt(power) / np.linalg.norm(trial))
    predicted = approximation(s, h, tau)
    row = {
        "case": case, "allocation": mode, "power_W": power,
        "Q": q, "shift_samples": shift, "logF": logf,
        "phi_range": float(np.ptp(phi)), "phi_min": float(phi.min()),
        "phi_max": float(phi.max()), "phi_max_min_ratio": float(phi.max()/phi.min()),
        "cosine_to_MRT": float(s @ h / np.linalg.norm(s) / np.linalg.norm(h)),
        "angle_to_MRT_deg": angle_degrees(s, h),
        "fixed_point_residual_relative": float(np.linalg.norm(mapped-s)/np.sqrt(power)),
        "projected_gradient_norm_alpha_0p001": float(np.linalg.norm(trial-s)/1e-3),
        "approximation_max_abs_phi_error": float(np.max(np.abs(phi-predicted))),
        "approximation_range_relative_error_pct": float(100*abs(np.ptp(predicted)/np.ptp(phi)-1)),
        "scp_iterations": iteration, "scp_step_tolerance_met": converged,
    }
    return row, s, phi


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = [
        ("audit_original_1W", np.linspace(0.1, 0.5, N), 1.0, "fixed_MRT",
         [(q, 0.0) for q in [2000, 10000, 100000, 200000, 400000, 800000]]
         + [(q, 0.5) for q in [10000, 100000, 400000]]),
        ("development_10W", np.linspace(0.1, 1.0, N), 10.0, "scp_endpoint",
         [(q, 0.0) for q in [100000, 200000, 400000, 800000]]),
        ("development_10W", np.linspace(0.1, 1.0, N), 10.0, "fixed_MRT",
         [(q, shift) for q in [100000, 400000] for shift in [0.0, 0.5]]),
    ]
    rows, amplitudes, corrections, groups = [], [], [], {}
    for case, h, power, mode, grids in cases:
        group = []
        for q, shift in grids:
            row, s, phi = metrics(case, mode, h, power, q, shift)
            rows.append(row)
            group.append((row, s))
            amplitudes.append({"case":case, "allocation":mode, "Q":q,
                               "shift_samples":shift, **{f"s{n+1}":float(v) for n,v in enumerate(s)}})
            corrections.append({"case":case, "allocation":mode, "Q":q,
                                "shift_samples":shift, **{f"phi{n+1}":float(v) for n,v in enumerate(phi)}})
            print(f"{case:18} {mode:12} Q={q:6} shift={shift:g} "
                  f"logF={row['logF']:.12f} range={row['phi_range']:.12g} "
                  f"angle_MRT={row['angle_to_MRT_deg']:.9g} deg", flush=True)
        reference, s_reference = max(((r,s) for r,s in group if r['shift_samples']==0.0),
                                    key=lambda pair:pair[0]['Q'])
        for row, s in group:
            row["reference_Q"] = reference["Q"]
            row["logF_minus_reference"] = row["logF"]-reference["logF"]
            row["F_relative_difference_pct"] = float(100*np.expm1(row['logF']-reference['logF']))
            row["phi_range_relative_difference_pct"] = float(100*(row['phi_range']/reference['phi_range']-1))
            row["angle_to_reference_allocation_deg"] = angle_degrees(s, s_reference)
        groups[(case, mode)] = group
    write_csv(args.out / "grid_results.csv", rows)
    write_csv(args.out / "allocations.csv", amplitudes)
    write_csv(args.out / "corrections.csv", corrections)
    write_csv(args.out / "channels.csv", [
        {"case":case, "power_W":power, **{f"h{n+1}":float(v) for n,v in enumerate(h)}}
        for case,h,power,_,_ in cases[:2]])
    metadata = {"python":sys.version, "numpy":np.__version__, "scipy":scipy.__version__,
                "platform":platform.platform(), "alpha":ALPHA, "period_s":T,
                "frequencies_Hz":F.tolist(), "quadrature":"equal-weight periodic rectangle rule",
                "time_convention":"t=(q+shift)*T/Q; tau=(t+T/2)%T-T/2",
                "solver":"MRT-initialized SCP direction map, maximum 40 iterations; step norm <1e-13",
                "scope":"independent spot checks; not manuscript channel ensemble or basin-count reruns",
                "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (args.out / "run_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")


if __name__ == "__main__":
    main()
