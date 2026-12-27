"""Matched descriptive fits to S. Kaneko's deposited early-layer run.
https://doi.org/10.5281/zenodo.23091783, paper_code.zip,
data/win/retard_3000_0.03_16.npz. Run python -I comparison.py PATH_TO_NPZ
Requires NumPy. No new simulations and no network calls.
"""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
import numpy as np

# The archive contains pickled NumPy arrays. Only read this exact byte stream.
DIGEST = "194210bd377d218881b3d7f1d9951e94e741fc4faecbc4cfc162e336f6f560a2"
blob = Path(sys.argv[1]).read_bytes()
if sha256(blob).hexdigest() != DIGEST:
    raise SystemExit("Unexpected archive. Refusing to load object arrays.")
with np.load(BytesIO(blob), allow_pickle=True) as archive:
    data = dict(archive)

T = float(data['T'])
edges = np.arange(0, T + 1e-9, .2)
mid = (edges[:-1] + edges[1:]) / 2
starts = np.arange(2.5, T - .5 - 1.2, 1.25)
windows = [(mid >= a) & (mid < a + 1.25) for a in starts]
centre = starts + .625
assert len(starts) == 7 and len(data['t']) == 3 and np.isclose(data['eps'], .03)


def slope(y, span):
    """OLS with intercept along the final (window) axis."""
    t = centre[span]
    dt = t - t.mean()
    return (np.log(y[..., span]) @ dt) / (dt @ dt)


def measure(var, k, s):
    t = np.asarray(data['t'][s], float)
    r = np.asarray(data['r'][s], float)
    field = np.asarray(data[var][s], float)[:, k]
    tube = r < .4 * np.minimum(t, T - t) + .3
    t, field = t[tube], field[tube]
    # Same bin boundaries and element selection for both binned statistics.
    m = np.full((2, len(mid)), np.nan)
    for j, (left, right) in enumerate(zip(edges, edges[1:])):
        x = field[(t >= left) & (t < right)]
        if len(x) >= 2:
            m[:, j] = np.median(x), np.median(abs(x))
    # The raw-element diagnostics use exact window edges, not rounded bins.
    raw = []
    for a in starts:
        x = field[(t >= a) & (t < a + 1.25)]
        if not len(x) or np.any(x == 0) or not np.all(np.isfinite(x)):
            raise ValueError("Undefined log magnitude in a window")
        raw.append([np.exp(np.log(abs(x)).mean()), np.sqrt(np.mean(x*x)), len(x)])
    return m, np.array(raw).T


for var in ('pn', 'pv'):
    for k in (1, 2):
        bins, raw = map(np.array, zip(*(measure(var, k, s) for s in range(3))))
        # For each bin form the three matched averages across sprinklings.
        b = np.stack((bins[:, 0], abs(bins[:, 0]), bins[:, 1]))
        curves = np.array([np.sqrt(np.nanmean(np.nanmean(b[:, :, w], axis=1)**2, axis=1))
                           for w in windows]).T
        K, H, A = curves
        assert np.all(K <= H + 1e-14) and np.all(H <= A + 1e-14)
        print(var, 'layers', 2*k+4, 'counts per window', raw[:, 2].astype(int).tolist())
        print('K, H, A by window\n', curves.round(5))
        for span in (slice(0, 7), slice(3, 7), slice(3, 6)):
            fits = slope(curves, span)
            element = slope(raw[:, :2], span).T
            print(f'{span.start+1}-{span.stop} K H A G R',
                  ' '.join(f'{x:+.4f}' for x in [*fits, *element.mean(axis=1)]),
                  ' | G individually', element[0].round(4), 'R individually', element[1].round(4))
            print('    within (H/A), across (K/H)',
                  f'{slope(H/A,span):+.4f}', f'{slope(K/H,span):+.4f}')
