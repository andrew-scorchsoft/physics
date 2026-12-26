"""Random comparison of each published criterion with a direct minimum of the quartic potential.
Usage: python audit.py [points per model] [seed]. About a minute per 400 points on one core."""
import sys, json, numpy as np
from scipy.optimize import minimize
from criteria import MODELS
N = int(sys.argv[1]) if len(sys.argv) > 1 else 400
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
only = sys.argv[3] if len(sys.argv) > 3 else ''
MARGIN = 1e-4

def direct_min(l, red, k, Y, polish=4):
    v = red(l, Y); best = v.min(); at = Y[:, v.argmin()]
    f = lambda y: float(red(l, y.reshape(k, 1))[0])
    if best > -MARGIN:
        for i in np.argsort(v)[:polish]:
            r = minimize(f, Y[:, i], method='L-BFGS-B', bounds=[(0, 1)]*k, options=dict(maxiter=200))
            if r.fun < best: best, at = r.fun, r.x
    return best, at

def second_look(l, red, k, rng, n=60000):
    """Denser search near the edges, used before calling anything a false alarm. The first pass
    once missed a thin valley, so a false alarm must survive this as well."""
    Y = rng.random((k, n)); p = rng.choice([1, 3, 6], (k, n))
    Y = np.where(rng.random((k, n)) < .5, Y**p, 1 - Y**p)
    return min(direct_min(l, red, k, Y, 20)[0], direct_min(l, red, k, np.where(rng.random((k, n)) < .4, np.round(2*Y)/2, Y), 20)[0])

if __name__ == '__main__':
    print(f'{"model":46s} {"stable":>6s} {"false pass":>10s} {"false alarm":>11s} {"unclear":>7s}')
    for name, (crit, red, k, samp) in MODELS.items():
        if only not in name: continue
        rng = np.random.default_rng(seed); n = 6000
        Y = rng.random((k, n)); Y[:, :n//2] = np.where(rng.random((k, n//2)) < .35, np.round(Y[:, :n//2]*2)/2, Y[:, :n//2])
        fp = fa = st = uc = 0; ex = {}
        for _ in range(N):
            l = samp(rng); c = bool(crit(l)); m, y = direct_min(l, red, k, Y)
            if abs(m) < MARGIN: uc += 1; continue
            if not c and m > 0:
                m = min(m, second_look(l, red, k, np.random.default_rng(99)))
            st += m > 0
            if c and m < 0:
                fp += 1
                if m < ex.get('fp', (0,))[0]: ex['fp'] = (m, [round(x, 3) for x in l], [round(float(x), 3) for x in y])
            if not c and m > 0:
                fa += 1
                if m > ex.get('fa', (0,))[0]: ex['fa'] = (m, [round(x, 3) for x in l])
        print(f'{name:46s} {st:6d} {fp:10d} {fa:11d} {uc:7d}', flush=True)
        for key, v in ex.items(): print('     worst', key, v)
