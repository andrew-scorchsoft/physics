"""Independent replay of the three D252 challenges, Python 3.10+ and NumPy.

python -I score.py --release /path/to/retard_3000_0.03_16.npz --hold /path/to/hold
Use either flag separately. The public archive contains pickle and is accepted only
by digest. The hold directory contains plain numerical {seed}.npz files, with
fields [element, weight rule, kernel, source] in the frozen order.
"""
import argparse
import io
import math
import statistics as stats
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import numpy as np


DIGEST = "194210bd377d218881b3d7f1d9951e94e741fc4faecbc4cfc162e336f6f560a2"
FIRST, N, EPS, TOL = 1329000, 18, .03, 1e-8
K, H, A = range(3)
NAN = float('nan')


def height(nk):
    return math.sqrt(math.sqrt(24 * nk / math.pi))


def windows(T):
    starts = []
    t = 2.5
    while t < T - .5 - 1.2:
        starts.append(t)
        t += 1.25
    return starts


def rms(values):
    return math.hypot(*values) / math.sqrt(len(values)) if values else NAN


def positive(values):
    return all(v > 0 and math.isfinite(v) for v in values)


def slope(values, first, last):
    # 1-based inclusive. OLS abscissae can be translated without changing slope.
    cut = values[first - 1:last]
    if len(cut) != last - first + 1 or not positive(cut):
        return NAN
    return stats.linear_regression([i * 1.25 for i in range(len(cut))],
                                   list(map(math.log, cut))).slope


def run(T, t, r, field):
    if not (len(t) == len(r) == len(field)) or not all(
            np.isfinite(x).all() for x in (t, r, field)):
        raise ValueError('invalid input numbers')
    # Re-intersect with the smaller diamond before applying its aperture.
    keep = (r < t) & (r < T - t) & (r < .3 + .4 * np.minimum(t, T - t))
    t, field = t[keep], field[keep]
    if np.any(np.diff(t) < 0):
        raise ValueError('need time-ordered events')
    small = defaultdict(list)
    # At non-boundary times floor(t/.2) equals the bin index. Correct for
    # binary multiplication of exact edge locations on each side.
    for ti, f in zip(t.tolist(), field.tolist()):
        i = math.floor(ti / .2)
        if ti < i * .2:
            i -= 1
        if ti >= (i + 1) * .2:
            i += 1
        if (i + 1) * .2 < T + 1e-9:
            small[i].append(f)
    medians = {}
    for i, items in small.items():
        if len(items) >= 2:
            v = stats.median(items)
            medians[i] = (v, abs(v), stats.median(map(abs, items)))
    R, G, counts, zeros = [], [], [], []
    for start in windows(T):
        a, b = t.searchsorted([start, start + 1.25])
        x = field[a:b].tolist()
        counts.append(len(x))
        zeros.append(x.count(0.))
        R.append(rms(x))
        G.append(math.exp(stats.fmean(math.log(max(abs(z), 1e-100))
                                      for z in x)) if x else NAN)
    return dict(med=medians, R=R, G=G, counts=counts, zeros=zeros)


def batch(T, runs):
    # Mean within the same time bin over qualified replicates, then RMS.
    by_window = [[], [], []]
    bins = sorted(set().union(*(v['med'] for v in runs)))
    for start in windows(T):
        vv = [[], [], []]
        for i in bins:
            centre = .5 * (i * .2 + (i + 1) * .2)
            if start <= centre < start + 1.25:
                rows = [v['med'][i] for v in runs if i in v['med']]
                for c in range(3):
                    vv[c].append(stats.fmean(row[c] for row in rows))
        for c in range(3):
            by_window[c].append(rms(vv[c]))
    for k, h, a in zip(*by_window):
        if k > h + 1e-12 or h > a + 1e-12:
            raise ValueError('violated K <= H <= A')
    return by_window


def numbers(values):
    return ' '.join(f'{x:+.9f}' for x in values)


def public(path):
    blob = path.read_bytes()
    if sha256(blob).hexdigest() != DIGEST:
        raise ValueError('unrecognised public archive')
    with np.load(io.BytesIO(blob), allow_pickle=True) as file:
        data = dict(file)
    T = float(data['T'])
    if abs(T - height(3000)) > 1e-10 or len(data['t']) != 3 or float(data['eps']) != EPS:
        raise ValueError('archive parameters')
    expected = {('pn',1): [-.0818,.2243,.0990], ('pn',2): [-.1179,.1597,-.0041],
                ('pv',1): [-.2073,-.3545,-.3047], ('pv',2): [-.1269,-.0852,-.0973]}
    print('release rule layers first last K H A G R')
    for (rule, kernel), ref in expected.items():
        sample = [run(T, np.asarray(t,float), np.asarray(r,float),
                      np.asarray(field,float)[:, kernel])
                  for t,r,field in zip(data['t'], data['r'], data[rule])]
        curves = batch(T, sample)
        for (i,j), k in zip([(1,7),(4,7),(4,6)], ref):
            values = [slope(c,i,j) for c in curves]
            values += [stats.fmean(slope(v[metric],i,j) for v in sample)
                       for metric in ('G','R')]
            print(rule, 4 + 2 * kernel, i, j, numbers(values))
            if not abs(values[0] - k) <= .0001:
                raise ValueError('failed public K benchmark')
    print('release PASS 12/12 K slopes within 0.0001')


def tail(n, k):
    return sum(math.comb(n,x) for x in range(k,n+1)) / 2**n


def cp_lower(n,k):
    # One-sided Clopper-Pearson lower 95% confidence bound.
    if k == 0:
        return 0.
    lo, hi = 0., 1.
    for _ in range(60):
        p = .5 * (hi+lo)
        if sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1)) < .05:
            lo = p
        else:
            hi = p
    return .5 * (hi + lo)


def report(name, values, n, test):
    if len(values) != n or not all(map(math.isfinite, values)):
        print(name, 'INCONCLUSIVE')
    else:
        print(name, 'PASS' if test(values) else 'FAIL')


def hold(directory):
    T, smaller = height(4200), height(3000)
    readings, nested = {}, {}
    print('run seed R1-3 R5-7 success n1..8 zero_count')
    trials = []
    for seed in range(FIRST, FIRST + N):
        path = directory / f'{seed}.npz'
        if not path.exists():
            print(seed, 'MISSING')
            continue
        try:
            with np.load(path, allow_pickle=False) as d:
                if int(d['nk']) != 4200 or float(d['eps']) != EPS:
                    raise ValueError('holdout design mismatch')
                t, r = d['t'], d['r']
                if len(t) != np.random.Generator(np.random.PCG64(seed)).poisson(140000):
                    raise ValueError('holdout seed or Poisson sample mismatch')
                field = d['field']
                if field.shape != (len(t), 3, 2, 3):
                    raise ValueError(f'{seed} field shape {field.shape}')
                phi = field[:, 0, 0, 0]
                if not np.all(phi[t<1] == 1):
                    raise ValueError('layer mismatch')
                row = run(T, t, r, phi)
                subrow = run(smaller, t, r, phi)
        except (OSError, KeyError, ValueError, EOFError) as error:
            print(seed, 'INVALID', str(error))
            continue
        readings[seed], nested[seed] = row, subrow
        a, b = slope(row['R'],1,3), slope(row['R'],5,7)
        ok = int(a < -TOL and b > .05) if all(map(math.isfinite, (a,b))) else NAN
        trials.append(ok)
        print(seed, numbers([a,b]), ok, *row['counts'], sum(row['zeros']))
    print('trio first_seed K1-3 K5-8 K5-7 K1-7 A1-7 A_minus_K log_KA_ratio_w7 success')
    signs, gaps, changes = [], [], []
    for first in range(FIRST, FIRST + N, 3):
        group = range(first, first + 3)
        if not all(j in readings for j in group):
            continue
        full = batch(T, [readings[j] for j in group])
        sub = batch(smaller, [nested[j] for j in group])
        p, q, u, v = [slope(full[K],i,j) for i,j in [(1,3),(5,8),(5,7),(1,7)]]
        w = slope(full[A],1,7)
        gaps.append(w-v)
        vals = [full[K][6], full[A][6], sub[K][6], sub[A][6]]
        change = (math.log(vals[0]/vals[1])-math.log(vals[2]/vals[3])
                  if positive(vals) else NAN)
        changes.append(change)
        ok = (int(p < -TOL and min(q,u) > TOL)
              if all(map(math.isfinite, (p,q,u))) else NAN)
        signs.append(ok)
        print(first, numbers([p,q,u,v,w,w-v,change]), ok)
        print('w7 first_seed K,H,A larger K,H,A smaller n_larger n_smaller',
              first, numbers([curve[6] for curve in full + sub]),
              sum(readings[j]['counts'][6] for j in group),
              sum(nested[j]['counts'][6] for j in group))
    for name, seq, n in [('R challenge', trials,18),('K signs', signs,6)]:
        if seq and all(map(math.isfinite,seq)):
            print(name, 'successes',sum(seq),'of',len(seq),
                  'p(one-sided 0.5)', tail(n,sum(seq)) if len(seq)==n else 'NA',
                  'lower95', cp_lower(n,sum(seq)) if len(seq)==n else 'NA')
    if gaps:
        print('mean A-K, mean log KA ratio', numbers([stats.fmean(gaps), stats.fmean(changes)]))
    report('P52.1', trials,18,lambda x: sum(x) >= 14)
    report('P52.2_signs', signs,6,lambda x: sum(x) >= 4)
    report('P52.2_gap', gaps,6,lambda x: stats.fmean(x) >= .06)
    report('P52.3', changes,6,lambda x: stats.fmean(x) < -.20)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release',type=Path)
    parser.add_argument('--hold',type=Path)
    args = parser.parse_args()
    if not (args.release or args.hold):
        parser.error('specify --release and/or --hold')
    if args.release:
        public(args.release)
    if args.hold:
        hold(args.hold)
