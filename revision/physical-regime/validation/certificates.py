"""Separate checks on the *continuous-time* strongest-tone conditions for R4.1.

Use direct angular quadrature for tilted moments, full symmetric eigensystems
for pair couplings, and a finite power series for the loss at t near one.
Nothing here imports MATLAB's implementations or accepts their labels as truth.
"""

import numpy as np

CELLS = 256
REL_GUARD = 1e-10
PHASE = 2 * np.pi * (np.arange(256) + 0.125) / 256
COS = np.cos(PHASE)
KERNEL = np.column_stack([np.ones_like(PHASE), COS, np.cos(2 * PHASE)]) / len(PHASE)


def moments(x):
    """I0, I1, I2 from the integral representation at one or several x."""
    return (np.exp(np.atleast_1d(x)[:, None] * COS) @ KERNEL).T


def coefficient(z):
    """Taylor remainder (exp(z) - 1 - z) / z², continuous at z = 0."""
    z = np.asarray(z)
    exact = np.divide(np.expm1(z) - z, z**2, out=np.zeros_like(z), where=z != 0)
    return np.where(z < 1e-4, 0.5 + z / 6 + z**2 / 24 + z**3 / 120, exact)


def loss(x, t):
    """(I0(x)-I0(x*t))/(1-t²) without subtracting two similar numbers."""
    # Each positive Bessel term is weighted by 1 + t² + ... + t^(2k-2).
    geom = np.ones_like(t)
    term = 1.0
    total = np.zeros_like(t)
    for k in range(1, 65):
        term *= (x / (2 * k)) ** 2
        total += term * geom
        geom = 1 + geom * t**2
    return total


def strongest_test(b):
    """Return local curvature, a feasible test ray, and both sufficient ratios."""
    i = np.argmax(b)
    keep = np.flatnonzero(np.arange(len(b)) != i)
    rest = b[keep]
    B = np.linalg.norm(rest)
    t = np.linspace(0, 1, CELLS + 1)
    I0, I1, I2 = moments(b[i] * t)
    diagonal = np.diag(rest**2)
    # For this tone band the only nonzero off-diagonal moments are symmetric pairs.
    pairs = np.outer(rest, rest) * (np.add.outer(keep, keep) == 2 * i)
    A = (I0[:, None, None] * diagonal + I2[:, None, None] * pairs) / 2
    radii = np.linalg.eigvalsh(A)[:, -1]
    lam = b[i] * I1[-1] / I0[-1]
    rho = radii[-1] / I0[-1]
    ray = np.zeros_like(b)
    ray[keep] = np.abs(np.linalg.eigh(A[-1])[1][:, -1])
    margin = lam - rho
    tol = REL_GUARD * max(1, lam, rho)
    local = 'boundary' if abs(margin) <= tol else ('strict' if margin > 0 else 'improve')
    # The numerator is bounded above and the denominator below on each cell.
    D = loss(b[i], t[:-1])
    closed = coefficient(B) * radii[-1] / D[0]
    interval = np.max(coefficient(B * np.sqrt(1 - t[:-1] ** 2)) * radii[1:] / D)
    unique = np.count_nonzero(b == b[i]) == 1
    return dict(strongest=i + 1, rho=rho, margin=margin, local=local, ray=ray,
                closedRatio=closed, intervalRatio=interval,
                closedPass=unique and closed < 1 - REL_GUARD,
                intervalPass=unique and interval < 1 - REL_GUARD, **{'lambda': lam})


def challengers(b, rng):
    """Try pure tones, near-vertex mixtures, random supports and inverse gain."""
    i = np.argmax(b)
    others = np.eye(len(b))[np.arange(len(b)) != i]
    groups = [others, b[None, :], 1 / b[None, :]]
    for angle in (1e-3, 0.2, np.pi / 4, 1.3):
        groups.append(np.cos(angle) * np.eye(len(b))[i] + np.sin(angle) * others)
    draws = rng.exponential(size=(48, len(b)))
    # Include at least one other tone so a sparse draw cannot reproduce e_i.
    draws[:24] *= rng.uniform(size=(24, len(b))) > 0.7
    draws[:24, i] = rng.uniform(0.1, 1, 24)
    _, runner_up = np.argsort(-b)[:2]
    if runner_up == i:
        runner_up = np.flatnonzero(np.arange(len(b)) != i)[0]
    draws[:24, runner_up] = rng.uniform(0.1, 1, 24)
    groups.append(draws)
    u = np.vstack(groups)
    return u / np.linalg.norm(u, axis=1, keepdims=True)


def two_tone():
    """Exhaust the angle grid in the two-tone envelope model."""
    angles = np.linspace(0, np.pi / 2, 16385)
    x, y = np.cos(angles), np.sin(angles)
    counts = dict(grid_points=len(x), pairs=0, strict=0, improving=0,
                  closed=0, interval=0, local_but_grid_better=0)
    samples = []
    # Include dominant, close, tied and threshold-adjacent test pairs at each level.
    for db in (-20, -15, -10, -5, -3, 0):
        a = 10 * np.sqrt(10 ** ((db - 30) / 10)) / (1.05 * 0.02586)
        I0, I1, _ = moments(a)[:, 0]
        r0 = np.sqrt(2 * I1 / (a * I0))
        for ratio in (0.05, 0.35, 0.75, r0 - 0.002, r0 + 0.002, 0.99, 1.0):
            b = np.array([a, a * ratio])
            test = strongest_test(b)
            # For two tones the independent envelope phase average factorizes.
            vals = np.log(np.i0(a * x)) + np.log(np.i0(b[1] * y))
            gain = np.max(vals) - vals[0]
            improves = gain > 1e-11
            certified = test['closedPass'] or test['intervalPass']
            if (certified and improves) or (test['local'] == 'improve' and not improves):
                raise ValueError(f'Contradictory two-tone result for {db} dBm, ratio={ratio}')
            counts['pairs'] += 1
            counts['strict'] += int(test['local'] == 'strict')
            counts['improving'] += int(test['local'] == 'improve')
            counts['closed'] += int(test['closedPass'])
            counts['interval'] += int(test['intervalPass'])
            counts['local_but_grid_better'] += int(test['local'] == 'strict' and improves)
            for j in (len(x) // 3, np.argmax(vals)):
                samples.append((a * x[j], b[1] * y[j], vals[j]))
    return counts, np.array(samples)

