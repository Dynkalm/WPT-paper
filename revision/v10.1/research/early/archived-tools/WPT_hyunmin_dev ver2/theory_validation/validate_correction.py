"""Compare correction approximations on the original fixed Q=100000 grid.

Uses the supplied phi-analysis settings, with a new independent SciPy LHS
sample. It does not reproduce MATLAB lhsdesign(seed=1) or replace the
manuscript's archived 500-channel statistics. No grid-size sweep is made.
"""
from pathlib import Path
import json
import argparse
import numpy as np
from scipy.stats import qmc
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits


def correction_models(h, s, alpha, f, tau, basis):
    a = h * s
    total = a.sum()
    omega = 2 * np.pi * f
    omega_bar = a @ omega / total
    delta = omega - omega_bar
    variance = a @ (delta ** 2) / total
    exact_x = alpha * (a @ basis)
    w = np.exp(exact_x - exact_x.max())
    w /= w.sum()
    exact = basis @ w
    old = np.exp(-omega ** 2 / (2 * alpha * (a @ omega ** 2)))

    # Each sample is assigned to its nearest weighted-carrier phase cycle.
    # Cross terms cancel since sum(a_n delta_n)=0.
    theta = (omega_bar * tau + np.pi) % (2 * np.pi) - np.pi
    log_mix = -0.5 * alpha * total * (theta ** 2 + variance * tau ** 2)
    wm = np.exp(log_mix - log_mix.max())
    wm /= wm.sum()
    # Cosine is even; at a sampled point it is cos(theta+delta_n*tau).
    mix_cos = basis @ wm
    u = theta ** 2 @ wm
    v = (theta * tau) @ wm
    z = tau ** 2 @ wm
    mix_quadratic = 1 - 0.5 * (u + 2 * delta * v + delta ** 2 * z)
    envelope = 1 - (1 + delta ** 2 / variance) / (2 * alpha * total)
    gamma = (h @ (h * exact)) / (np.linalg.norm(h) * np.linalg.norm(h * exact))
    ratio = exact.max() / exact.min()
    cosine_bound = 2 * np.sqrt(ratio) / (1 + ratio)
    scp_map = np.sqrt(s @ s) * h * exact / np.linalg.norm(h * exact)
    return {
        'exact': exact, 'single_peak': old, 'mixture_cos': mix_cos,
        'mixture_quadratic': mix_quadratic, 'envelope': envelope,
        'weights': w, 'mixture_weights': wm,
        'alpha_A': alpha * total, 'sigma_hz': np.sqrt(variance) / (2 * np.pi),
        'gamma': gamma, 'ratio': ratio, 'cosine_bound': cosine_bound,
        'scp_fixedpoint': np.linalg.norm(scp_map-s),
        'mass_in_central_carrier_cycle': float(w[np.abs(omega_bar*tau)<np.pi].sum()),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--channels', type=int, default=32)
    parser.add_argument('--out', type=Path, default=Path(__file__).parent/'results')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    n = 16
    power = 10.0
    alpha = np.sqrt(2 * 50) / (1.05 * 25.86e-3)
    f = 910e6 + np.arange(1, n+1) * 625e3
    period = 1 / 625e3
    q = 100000
    t = np.arange(1, q+1) * period / q
    tau = ((t + period/2) % period) - period/2
    basis = np.cos((2*np.pi*f)[:, None]*t[None, :])
    h_all = .001 + .999 * qmc.LatinHypercube(d=n, seed=1).random(args.channels)
    rows = []
    arrays = {k: [] for k in ['s', 'exact', 'single_peak', 'mixture_cos', 'mixture_quadratic', 'envelope']}
    with threadpool_limits(limits=1):
        for j,h in enumerate(h_all):
            s = np.full(n, np.sqrt(power/n))
            previous = logsumexp(alpha*(h*s) @ basis)-np.log(q)
            for iteration in range(1,501):
                x=alpha*(h*s) @ basis
                w=np.exp(x-x.max())
                beta=h*(basis @ w)
                assert (beta>0).all()
                sn=np.sqrt(power)*beta/np.linalg.norm(beta)
                updated=logsumexp(alpha*(h*sn) @ basis)-np.log(q)
                relative=abs(updated-previous)/max(abs(previous),1e-12)
                s,previous=sn,updated
                if relative <= 1e-7:break
            r=correction_models(h,s,alpha,f,tau,basis)
            actual_range=np.ptp(r['exact'])
            row={'channel':j+1,'iterations':iteration,'log_objective':float(previous)}
            for k in ['alpha_A','sigma_hz','gamma','ratio','cosine_bound','scp_fixedpoint','mass_in_central_carrier_cycle']:
                row[k]=float(r[k])
            row['actual_range']=float(actual_range)
            for k in ['single_peak','mixture_cos','mixture_quadratic','envelope']:
                row[k+'_range']=float(np.ptp(r[k]))
                row[k+'_max_abs_error']=float(np.max(abs(r[k]-r['exact'])))
                row[k+'_range_relative_error']=float(abs(np.ptp(r[k])-actual_range)/actual_range)
            assert r['gamma'] >= r['cosine_bound']-5e-15
            rows.append(row)
            arrays['s'].append(s)
            for k in arrays:
                if k!='s':arrays[k].append(r[k])
            if (j+1)%8==0 or args.channels<=8:
                print('Completed',j+1,'of',args.channels,flush=True)

    import pandas as pd
    frame=pd.DataFrame(rows)
    frame.to_csv(args.out/'correction_validation.csv',index=False)
    np.savez(args.out/'correction_validation_arrays.npz',h=h_all,f=f,**{k:np.asarray(v) for k,v in arrays.items()})
    summary={'channels':args.channels,'sample':'Independent SciPy LHS, seed 1; not the archived MATLAB ensemble',
             'N':n,'P_T':power,'h_bounds':[.001,1.0],'Q':q,'frequency_hz':f.tolist(),'alpha':alpha,
             'actual_range_min_median_max':frame.actual_range.agg(['min','median','max']).tolist(),
             'single_peak_underestimation_min_median_max':(frame.actual_range/frame.single_peak_range).agg(['min','median','max']).tolist(),
             'central_cycle_mass_min_median_max':frame.mass_in_central_carrier_cycle.agg(['min','median','max']).tolist(),
             'largest_fixedpoint_residual':float(frame.scp_fixedpoint.max()),
             'exact_direction_bound_satisfied':True}
    for k in ['single_peak','mixture_cos','mixture_quadratic','envelope']:
        summary[k]={'max_abs_error':float(frame[k+'_max_abs_error'].max()),
                    'range_relative_error_median_max':frame[k+'_range_relative_error'].agg(['median','max']).tolist()}
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
