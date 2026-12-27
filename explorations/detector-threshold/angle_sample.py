"""Run or audit the finite co-rotation experiment of ANGLE_SAMPLES.md."""
import argparse
from math import exp, gamma, isclose, log, pi, sqrt
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.stats import beta

from rotation_reading import readings

HERE = Path(__file__).resolve().parent
# L, seed, draws per block, domain method (0 = adaptive, 1 = whole box)
RUNS = [(1, 710100, 65536, 0), (2, 710200, 16384, 0), (4, 710400, 512, 0),
        (1, 711100, 16384, 1), (2, 711200, 8192, 1), (4, 711400, 256, 1)]
GRIDS = (1, 2, 4, 8, 16)


def simulate(exe, spec, root):
    L, seed, size, route = spec
    with (root / f'{seed}.txt').open('w') as out:
        subprocess.run([exe, str(L), str(seed), '64', str(size), str(route),
                        '16', root / f'{seed}.pts'], check=True, stdout=out)


def time_runs(exe, spec, root):
    L, seed, size, _ = spec
    with (root / f'{seed}.timing').open('w') as out:
        for route, N in [*((0, n) for n in GRIDS), (2, 1)]:
            subprocess.run([exe, str(L), str(seed), '8', str(size), str(route),
                            str(N), '-'], check=True, stdout=out)


def dedicated(exe, root):
    """Follow-up timing. Interleave grids and restrict generation to their own angles."""
    L, seed, size, _ = RUNS[1]
    with (root / 'dedicated.txt').open('w') as out:
        for r in range(3):
            for block in range(8):
                for j in range(5):
                    grid = GRIDS[(j+block+2*r) % 5]
                    subprocess.run([exe, str(L), str(seed+block), '1', str(size), '2',
                                    str(grid), '-'], check=True, stdout=out)


def audit_dedicated(root):
    d = np.loadtxt(root / 'dedicated.txt')
    v = np.loadtxt(root / '710200.txt').reshape(64, 5, 19).sum(axis=0)
    assert d.shape == (120, 8) and np.all(d[:, 4] == 2) and np.all(d[:, 0] == 2)
    rows = np.stack([d[d[:, 3] == n] for n in GRIDS])
    assert np.all(rows[:, :, 1] == np.tile(710200+np.arange(8), 3))
    assert np.all(rows[:, :, 2] == 16384)
    assert np.all(rows[:, :, 5].reshape(5, 3, 8) == rows[:, None, :8, 5])
    cpu, wall = np.median(rows[:, :, 6:], axis=1).T*1e6/16384
    print('L=2 dedicated median CPU, wall microseconds/draw', cpu, wall)
    print('  variance × CPU relative to single', (1-reduction(v))*cpu/cpu[0])


def check_readings(path):
    worst, count = 0., 0
    with path.open() as handle:
        for header in handle:
            L, size, *vals = map(float, header.split())
            pts = [tuple(map(float, next(handle).split())) for _ in range(int(size))]
            expected, _ = readings(pts, 1, L**(-.5), N=16)
            assert len(vals) == 16
            for a, b in zip(vals, expected):
                assert isclose(a, b, rel_tol=1e-9, abs_tol=1e-300), (a, b)
                worst = max(worst, abs(a-b)/max(abs(b), 1e-300))
            for N in GRIDS:
                def passes(v):
                    s = np.array(v[::16//N], dtype=np.longdouble)
                    return s.any() and s.mean()**2 <= .9*(s**2).mean()
                assert passes(vals) == passes(expected)
            count += 1
    assert count >= 6
    return count, worst


def reduction(rows):
    return rows[..., 13]/(rows[..., 12]-rows[..., 10]**2/rows[..., 2])


def check_connections():
    """Follow-up to the difference in connection rates at L=2, N=8.

    Sample endpoints in a disk in the transverse plane. No diamonds or readings.
    """
    rng = np.random.Generator(np.random.PCG64(712200))
    batch, repeats = 32768, 128
    r2 = 5/16
    ids = np.arange(batch)

    def endpoints():
        index = np.repeat(ids, rng.poisson(4*pi*r2, batch))
        t, x, u, v = rng.random((4, len(index)))
        t -= .5
        x -= .5
        angle = 2*pi*v
        radius = np.sqrt(r2*u)
        mask = np.zeros(len(index), dtype=np.uint8)
        for j in range(8):
            z2 = r2*u*np.sin(angle-j*pi/8)**2
            inside = t*t+x*x+(r2*u-z2)+4*z2*z2 < .25
            mask[inside] |= 1 << j
        use = mask > 0
        p = np.array([t[use], x[use], radius[use]*np.cos(angle[use]),
                      radius[use]*np.sin(angle[use])])
        return p, mask[use], np.bincount(index[use], minlength=batch)

    count = 0
    for _ in range(repeats):
        a, ma, na = endpoints()
        b, mb, nb = endpoints()
        pairs = na*nb
        trial = np.repeat(ids, pairs)
        offset = np.arange(len(trial))-(pairs.cumsum()-pairs)[trial]
        i = (na.cumsum()-na)[trial]+offset//nb[trial]
        j = (nb.cumsum()-nb)[trial]+offset%nb[trial]
        t, x, y, z = b[:, j]-a[:, i]
        linked = ((4+t)**2 > (4+x)**2+y*y+z*z) & ((ma[i] & mb[j]) > 0)
        count += np.count_nonzero(np.bincount(trial[linked], minlength=batch))
    print('L=2, N=8 disk connections', count, batch*repeats, count/(batch*repeats))


def audit(root, spec):
    L, seed, size, route = spec
    d = np.loadtxt(root / f'{seed}.txt').reshape((64, 5, 19))
    assert np.all(d[:, :, 0] == L) and np.all(d[:, :, 1] == seed+np.arange(64)[:, None])
    assert np.all(d[:, :, 2] == size) and np.all(d[:, :, 3] == GRIDS)
    assert np.all(d[:, :, 5] >= d[:, :, 6]) and np.all(d[:, :, 6] >= d[:, :, 7])
    assert np.all(d[:, :, 4] == d[:, :1, 4])
    assert np.all(np.diff(d[:, :, 5], axis=1) >= 0)
    assert np.allclose(d[:, :, 11]+d[:, :, 13], d[:, :, 12], rtol=1e-12, atol=0)
    assert np.allclose(d[:, :, 18].sum(axis=1), d[:, -1, 13], rtol=1e-12, atol=0)
    t = d.sum(axis=0)
    volume = pi/24*gamma(.25)*gamma(2.5)/gamma(2.75)
    empty_prob = 1-(1-exp(-L*L*volume))**2
    print(f'L={L} seed={seed} route={route} draws={size*64} empty N=1 {t[0,4]:.0f} '
          f'(observed {t[0,4]/t[0,2]:.7f}, exact {empty_prob:.7f})')
    for k, N in enumerate(GRIDS):
        r = t[k]
        n, connected, z, wins = map(int, r[[2, 5, 6, 7]])
        mean = r[10]/n
        sd, sd_single = np.sqrt(r[11:13]/n-mean**2)
        f = r[8]/z
        var_f = (r[9]-r[8]**2/z)/(z-1)
        err = sqrt(log(40)/(2*z))
        lo = beta.ppf(.025, wins, z-wins+1) if wins else 0
        hi = beta.ppf(.975, wins+1, z-wins) if wins < z else 1
        blocks = reduction(d[:, k])
        loo = reduction(r-d[:, k])
        se = sqrt(63/64*np.sum((loo-loo.mean())**2))
        peak = d[:, k, 16:18].max(axis=0)/r[11:13]
        eff = r[11:13]**2/r[14:16]
        print(f' N={N:2d} connected={connected} nonzero={z} ({z/n:.7f}) '
              f'mean={mean:.8g} SD={sd:.8g} single SD={sd_single:.8g}')
        if N > 1:
            print(f'   F={f:.8f} ({max(0,f-err):.8f},{min(1,f+err):.8f}) '
                  f'Var(F)={var_f:.8f} wins={wins} {wins/z:.8f} ({lo:.8f},{hi:.8f})')
            print(f'   gain={reduction(r):.8f} jackknife={se:.8f} '
                  f'blocks [{blocks.min():.8f},{blocks.max():.8f}]')
        print(f'   peak (average, single) {peak} effective counts {eff}')
    print('  phase-averaged gains 1→2→4→8→16, units of single variance',
          t[:-1, 18]/(t[-1, 12]-t[-1, 10]**2/t[-1, 2]))
    if route == 0:
        timing = np.loadtxt(root / f'{seed}.timing').reshape((6, 8, 8))
        assert np.all(timing[:, :, 0] == L) and np.all(timing[:, :, 1] == seed+np.arange(8))
        assert np.all(timing[:, :, 2] == size)
        assert np.all(timing[:, :, 3].T == [*GRIDS, 1])
        assert np.all(timing[:, :, 4].T == [0, 0, 0, 0, 0, 2])
        assert np.allclose(timing[:5, :, 5].T, d[:8, :, 10], rtol=1e-10, atol=1e-15)
        cpu, wall = timing[:, :, 6:].mean(axis=1).T*1e6/size
        print('  CPU and wall microseconds/draw, common grids then single domain', cpu, wall)
        print('  variance × CPU relative to common and dedicated single',
              (1-reduction(t))*cpu[:5]/cpu[0], (1-reduction(t))*cpu[:5]/cpu[-1])
    return check_readings(root / f'{seed}.pts')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--save', type=Path, help='new directory for block data and checks')
    options.add_argument('--read', type=Path, help='audit previous outputs without resampling')
    options.add_argument('--connections', action='store_true', help='only run the disk follow-up')
    args = parser.parse_args()
    if args.connections:
        check_connections()
        return
    with tempfile.TemporaryDirectory() as tmp:
        root = args.save or args.read or Path(tmp)
        if args.save:
            root.mkdir(parents=True)
        if not args.read:
            exe = Path(tmp) / 'angles'
            subprocess.run(['g++', '-O3', '-std=c++17', '-ffp-contract=off', '-march=native',
                            HERE / 'angle_sample.cpp', '-o', exe], check=True)
            for spec in RUNS:
                simulate(exe, spec, root)
            for spec in RUNS[:3]:
                time_runs(exe, spec, root)
            dedicated(exe, root)
        checks = [audit(root, spec) for spec in RUNS]
        audit_dedicated(root)
        print(f'{sum(c for c,_ in checks)} configurations checked, '
              f'largest relative error {max(e for _,e in checks):.3g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
