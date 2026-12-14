"""Read the physical pilot's CSV files and write an independent numerical audit."""
import os

# Avoid accidental oversubscription when this check runs alongside MATLAB.
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy as np
from certificates import CELLS, challengers, moments, strongest_test, two_tone

ROOT = Path(__file__).resolve().parents[1]
SEED = 4012026
K = np.arange(1457, 1473)
V0 = 1.05 * 0.02586
Q = 300007
OFFSET = 3 / 8
BMAX = 46.59
TOL = 2e-9
NORM = np.linalg.norm


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def flag(value):
    return {'true': True, '1': True, 'false': False, '0': False}[str(value).lower()]


def grid():
    # Reduce phase modulo one cycle before forming each RF cosine.
    cycles = ((np.arange(Q)[:, None] + OFFSET) * K) % Q
    return np.cos(cycles * (2 * np.pi / Q))


def direct(cosines, coeff):
    """RF log average, gradient w.r.t. b*u and RF mean square in exponent units."""
    L, tilt, second = [], [], []
    for start in range(0, len(coeff), 12):
        z = coeff[start:start + 12] @ cosines.T
        second.append(np.einsum('ij,ij->i', z, z) / Q)
        peak = z.max(axis=1)
        np.exp(z - peak[:, None], out=z)
        total = z.sum(axis=1)
        L.append(peak + np.log(total / Q))
        tilt.append((z @ cosines) / total[:, None])
    return np.concatenate(L), np.vstack(tilt), np.concatenate(second)


def numerical_basics(cosines):
    # An order-n monomial in the cosines has no Fourier mode beyond n*k_max.
    # At degree <=196 an unbalanced sign count leaves at least 1457-97*15.
    check(196 * K[-1] < Q and 1457 - 97 * 15 > 0 and 98 * 15 < 2048,
          'Harmonic separation assumptions changed')
    errors = {}
    for order, label in enumerate(('F', 'dF_dbu', 'd2F_dbu2')):
        n = 197 - order
        errors[label] = math.exp(math.log(2) + n * math.log(BMAX) - math.lgamma(n + 1)
                                 - math.log1p(-BMAX / (n + 1)))
    x = np.linspace(1e-3, BMAX, 2001)
    envelope = np.log(np.i0(x)) / x
    gaussian = 1 + math.log(math.sqrt(math.pi / (8 * BMAX))) / BMAX
    check(np.all(np.diff(envelope) > 0) and envelope[-1] < gaussian < 0.95,
          'Continuous-time upper bound failed')
    # Separate frequency harmonics and nonuniform exponents.
    b = np.linspace(0.25, 11.65, 16)
    L, tilt, _ = direct(cosines, np.diag(b))
    I0, I1, _ = moments(b)
    single = float(np.max(abs(L - np.log(np.i0(b)))))
    gradient = float(np.max(abs(tilt * b - np.diag(b * I1 / I0))))
    rng = np.random.default_rng(SEED)
    u = rng.uniform(size=(6, 16))
    u /= NORM(u, axis=1, keepdims=True)
    b = np.logspace(-1, 0, 16)[None, :] * np.linspace(1.16, 11.65, 6)[:, None]
    _, true, _ = direct(cosines, b * u)
    e = np.eye(16) * 1e-5
    sides = (u[:, None, :] + np.vstack((e, -e))) * b[:, None, :]
    values = direct(cosines, sides.reshape(-1, 16))[0].reshape(-1, 32)
    diff = (values[:, :16] - values[:, 16:]) / 2e-5
    finite_diff = float(np.max(abs(true * b - diff)))
    angles, pairs = two_tone()
    coeff = np.zeros((len(pairs), 16))
    coeff[:, [0, -1]] = pairs[:, :2]
    angles['max_abs_log_error_RF'] = float(np.max(abs(direct(cosines, coeff)[0] - pairs[:, 2])))
    check(max(angles['max_abs_log_error_RF'], single, gradient) < TOL and finite_diff < 2e-7,
          'Single-tone, two-tone or finite-difference checks failed')
    return dict(single_log_abs=single, single_gradient_abs=gradient,
                finite_difference_max_abs=finite_diff, two_tone=angles,
                Taylor_absolute_bounds=errors, max_logI0_over_S=float(envelope[-1]),
                gaussian_ratio_bound=gaussian, S_bound=BMAX)


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source))


def col(table, key):
    return np.array([float(row[key]) for row in table])


def matrix(table, prefix):
    return np.column_stack([col(table, f'{prefix}{j}') for j in range(1, 17)])


def compare(table, metrics, scaled=()):
    errors = {}
    for key, estimate in metrics.items():
        expected = col(table, key)
        # The origin has no direction and its RF power in dBm is -infinity.
        # Compare those conventions explicitly, never silently skip a NaN.
        mask = np.isfinite(expected)
        check(np.isfinite(estimate) == mask, f'{key} finite mask changed')
        check(np.isnan(estimate) == np.isnan(expected), f'{key} missing value mismatch')
        check(np.isneginf(estimate) == np.isneginf(expected), f'{key} infinity mismatch')
        delta = np.zeros_like(expected)
        delta[mask] = abs(estimate[mask] - expected[mask])
        if key in scaled:
            delta /= np.maximum(1, abs(expected))
        worst = np.argmax(delta)
        check(delta[worst] < TOL, f'{key} mismatch on row {worst + 1}, error {delta[worst]}')
        errors[key] = float(delta[worst])
    return errors


def cases_and_design(table):
    ids = [int(r['id']) for r in table]
    check(len(set(ids)) == len(table) == 498, 'Missing or duplicate diagnostic cases')
    check(sum(flag(r['pilot']) for r in table) == 76, 'Wrong number of pilot cases')
    h, raw = matrix(table, 'h'), matrix(table, 'raw')
    pt = col(table, 'PT')
    scale, level = col(table, 'scale'), col(table, 'level')
    fixed = np.array([r['mode'] == 'fixed' for r in table])
    check(np.sum(fixed) == 144 and np.all(scale[fixed] == 1) and
          np.allclose(level[fixed] / 1000, pt[fixed], atol=1e-14, rtol=0),
          'Unexpected fixed-transmit cases')
    check(np.max(abs(h - scale[:, None] * raw)) < 1e-13 and np.all(h > 0),
          'Link scaling mismatch')
    amp = np.sqrt(pt)[:, None] * h
    pmax = np.max(amp, axis=1) ** 2
    check(np.max(abs(level[~fixed] - 10 * np.log10(pmax[~fixed] * 1e3))) < TOL,
          'Controlled reference changed')
    b = 10 * amp / V0
    S = NORM(b, axis=1)
    check(np.max(S) <= BMAX, 'Outside the declared drive range')
    return ids, b, compare(table, dict(S=S, pmax_W=pmax))


def test_theory(cosines, table, b):
    rng = np.random.default_rng(SEED)
    tests = [strongest_test(bi) for bi in b]
    stats = Counter()
    contenders = []
    # Precompute a carrier-averaged quadrature used only to challenge certificates.
    E = np.exp((2j * np.pi / 2048) * np.outer(K - K[0], np.arange(2048)))
    for j, (t, r) in enumerate(zip(tests, table)):
        check(t['local'] == r['local'] and not flag(r['pass95']), f"Local/drive label {r['id']}")
        stats[t['local']] += 1
        for key in ('closedPass', 'intervalPass'):
            check(t[key] == flag(r[key]), f"{key} disagrees for {r['id']}")
            stats[key] += int(t[key])
        if t['closedPass'] or t['intervalPass']:
            u = challengers(b[j], rng)
            candidate = b[j] * u
            vals = np.log(np.i0(abs(candidate @ E)).mean(axis=1))
            check(max(vals) <= math.log(np.i0(max(b[j]))) + TOL,
                  f"Certificate counterexample for {r['id']}")
            stats['alternative_vectors'] += len(candidate)
            contenders.append((j, candidate[np.argmax(vals)]))
    metrics = {k: np.array([t[k] for t in tests]) for k in
               ('strongest', 'margin', 'lambda', 'rho', 'closedRatio', 'intervalRatio')}
    j = np.arange(len(b))
    v = np.eye(len(K))[b.argmax(axis=1)]
    mrt = b / NORM(b, axis=1, keepdims=True)
    metrics['Lmrt'] = direct(cosines, b * mrt)[0]
    L0, tilt, _ = direct(cosines, b * v)
    metrics['Ltone'] = L0
    metrics['thetaInc'] = np.maximum(L0, metrics['Lmrt']) / NORM(b, axis=1)
    errors = compare(table, metrics, scaled=('closedRatio', 'intervalRatio'))
    # Directional second derivative from independently tilted RF samples.
    rays = np.vstack([t['ray'] for t in tests])
    hessian = []
    for i in range(0, len(b), 12):
        s = j[i:i + 12]
        weights = np.exp((b[s] * v[s]) @ cosines.T)
        weights /= weights.sum(axis=1, keepdims=True)
        proj = (b[s] * rays[s]) @ cosines.T
        variance = (weights * proj**2).sum(axis=1) - ((weights * proj).sum(axis=1))**2
        hessian.extend(variance - (tilt[s] * b[s] * v[s]).sum(axis=1))
    errors['sphere_RF_second_derivative'] = float(np.max(abs(np.array(hessian) + metrics['margin'])))
    check(errors['sphere_RF_second_derivative'] < TOL, 'RF tangent curvature mismatch')
    if contenders:
        diff = direct(cosines, np.array([c for _, c in contenders]))[0] - L0[[i for i, _ in contenders]]
        check(max(diff) <= TOL, 'RF challenge failed')
        errors['best_challenger_minus_tone_RF'] = float(max(diff))
    witness = [
        dict(id=int(table[i]['id']), strict_margin=float(t['margin']),
             Ltone=float(L0[i]), Lmrt=float(metrics['Lmrt'][i]))
        for i, t in enumerate(tests)
        if t['local'] == 'strict' and metrics['Lmrt'][i] > L0[i] + TOL
    ]
    return dict(counts=dict(stats), errors=errors, cells=CELLS, strict_nonglobal=witness)


def test_sampled(table, b):
    """Check all sampled cap bounds with full grids including both halves."""
    Qs = col(table, 'Q').astype(int)
    outputs = {k: np.full(len(b), np.nan) for k in
               ('minPhi', 'chi', 'minPhiInc', 'chiInc', 'Lmrt', 'Ltone')}
    outputs['S'] = NORM(b, axis=1)
    for q in np.unique(Qs):
        D = 2 * np.sin((np.outer(np.arange(q), K) % q) * (np.pi / q))**2
        D2 = D**2
        selected = np.flatnonzero(Qs == q)
        batch = max(1, 2000000 // q)
        for start in range(0, len(selected), batch):
            s = selected[start:start + batch]
            h = b[s]
            norm = outputs['S'][s]
            unit = h / norm[:, None]
            along = (h * unit) @ D.T
            radius2 = h**2 @ D2.T
            cross = np.sqrt(np.maximum(0, radius2 - along**2))
            denom = np.exp(-np.sqrt(radius2)).sum(axis=1, keepdims=True)
            single = h.max(axis=1)
            tone_loss = D.T[h.argmax(axis=1)] * single[:, None]
            outputs['Ltone'][s] = single + np.log(np.exp(-tone_loss).mean(axis=1))
            outputs['Lmrt'][s] = norm + np.log(np.exp(-along).mean(axis=1))
            inc = np.maximum(outputs['Ltone'][s], outputs['Lmrt'][s]) / norm
            for suffix, theta in (('', 0.95), ('Inc', inc[:, None])):
                width = np.sqrt(1 - theta**2)
                weights = np.minimum(1, np.exp(np.minimum(0, width * cross - theta * along)) / denom)
                phi = 1 - weights @ D
                limit = np.where(unit >= theta, 1, theta * unit + width * np.sqrt(1 - unit**2))
                outputs['minPhi' + suffix][s] = phi.min(axis=1)
                valid = phi.min(axis=1) > 0
                outputs['chi' + suffix][s[valid]] = np.sum(
                    (h[valid] * limit[valid] / phi[valid]) * (weights[valid] @ D2), axis=1)
    for key in ('chi', 'chiInc'):
        check(np.isnan(outputs[key]) == np.isnan(col(table, key)), f'Undefined {key} mismatch')
    errors = {}
    for key, values in outputs.items():
        expected = col(table, key)
        finite = ~np.isnan(expected)
        err = abs(values[finite] - expected[finite]) / np.maximum(1, abs(expected[finite]))
        errors[key] = float(max(err, default=0))
        check(errors[key] < TOL, f'Reconstruction of {key} failed, error {errors[key]}')
    predictions = dict(drivePass=outputs['S'] >= np.log(Qs) / (1 - 0.95),
                       phiPass=outputs['minPhi'] > 0, curvaturePass=outputs['chi'] < 1,
                       passInc=outputs['chiInc'] < 1)
    predictions['pass95'] = predictions['drivePass'] & predictions['phiPass'] & predictions['curvaturePass']
    for key, values in predictions.items():
        check(values == [flag(r[key]) for r in table], f'Reconstruction of {key} disagrees')
    return dict(cases=len(b), max_scaled_error=errors,
                counts={key: int(sum(vals)) for key, vals in predictions.items()})


@np.errstate(invalid='ignore', divide='ignore')
def test_endpoints(cosines, table, cases, ids, b, theory):
    slot = {key: index for index, key in enumerate(ids)}
    index = np.array([slot[int(r['id'])] for r in table])
    counts = Counter((int(r['id']), r['solver'], r['start']) for r in table if r['phase'] == 'primary')
    pilot = {int(c['id']) for c in cases if flag(c['pilot'])}
    check(len(counts) == 1824 and max(counts.values()) == 1 and
          {x[0] for x in counts} == pilot and
          all(sum(k[0] == i for k in counts) == 24 for i in pilot),
          'Incomplete or repeated primary runs')
    b, u = b[index], matrix(table, 'u')
    L, tilt, second = direct(cosines, b * u)
    norm = NORM(u, axis=1)
    S = NORM(b, axis=1)
    Lstar = np.log(np.i0(b.max(axis=1)))
    g = (b * tilt) / Lstar[:, None]
    z = np.maximum(0, u + g)
    pg = NORM(z / np.maximum(1, NORM(z, axis=1, keepdims=True)) - u, axis=1)
    feas = np.maximum(0, np.maximum(norm - 1, -u.min(axis=1)))
    lam = np.maximum(0, (u * g).sum(axis=1) / np.maximum(norm**2, np.finfo(float).eps))
    dual = lam[:, None] * u - g
    kkt = np.maximum.reduce([NORM(np.minimum(dual, 0), axis=1),
                             NORM(u * np.maximum(dual, 0), axis=1),
                             abs(lam * (1 - norm)), feas])
    # A monotone bracket replaces the root finder used in the primary code.
    low, high = np.zeros_like(L), V0 * L
    for _ in range(60):
        v = (low + high) / 2
        above = v / V0 + np.log1p(v / (1600 * 5e-6)) > L
        low, high = np.where(above, low, v), np.where(above, v, high)
    exponent = (b * u).sum(axis=1)
    rf = V0**2 * second / 50
    zero = norm == 0
    check((rf == 0) == zero, 'Zero input energy mismatch')
    metrics = dict(L=L, pg=pg, kkt=kkt, feas=feas, exponent=exponent, peak_V=V0 * exponent,
                   rf_W=rf, rf_dBm=10 * np.log10(1e3 * rf), dc_V=v, dc_W=v**2 / 1600,
                   cosMRT=exponent / (S * norm), cosTone=u[np.arange(len(u)), b.argmax(axis=1)] / norm,
                   concentration=(u**2).max(axis=1) / norm**2)
    errors = compare(table, metrics)
    accepted = (feas <= 1e-8) & (pg <= 1e-6)
    check(accepted == [flag(r['stationary']) for r in table], 'Stationarity classification changed')
    ok = feas <= 1e-8
    check(L[ok] <= np.log(np.i0(exponent[ok])) + TOL, 'Jensen bound violated')
    certified = np.array([flag(t['intervalPass']) for t in theory])[index]
    check(L[ok & certified] <= Lstar[ok & certified] + TOL, 'Global bound violated by solver')
    return dict(counts=dict(Counter(r['phase'] for r in table)), max_abs_error=errors,
                origin=int(zero.sum()), infeasible=int((~ok).sum()),
                stationary=int(accepted.sum()), certificate_challenges=int(np.sum(ok & certified)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=ROOT / 'results')
    parser.add_argument('--self-test', action='store_true', help='Test mathematical checks without a pilot')
    args = parser.parse_args()
    cosines = grid()
    report = dict(python=platform.python_version(), numpy=np.__version__, seed=SEED,
                  RF_Q=Q, offset_samples=OFFSET, checks=numerical_basics(cosines))
    if not args.self_test:
        files = [args.results / name for name in
                 ('cases.csv', 'theory.csv', 'endpoints.csv', 'historical.csv')]
        report['sha256_LF'] = {f.name: hashlib.sha256(f.read_bytes().replace(b'\r\n', b'\n')).hexdigest() for f in files}
        cases, theory, endpoints, history = map(rows, files)
        ids, b, report['design_max_abs_error'] = cases_and_design(cases)
        check([int(t['id']) for t in theory] == ids, 'Mismatched case identifiers')
        report['theory'] = test_theory(cosines, theory, b)
        report['endpoints'] = test_endpoints(cosines, endpoints, cases, ids, b, theory)
        report['sampled_physical'] = test_sampled(theory, b)
        historical_b = 10 * np.sqrt(col(history, 'PT'))[:, None] * matrix(history, 'h') / V0
        report['sampled_historical'] = test_sampled(history, historical_b)
        report['status'] = 'PASS'
        (args.results / 'independent.json').write_text(
            json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()

