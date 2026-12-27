"""Run and verify the matched experiment of SAMPLES.md, or read an existing run."""
import argparse
from fractions import Fraction
from math import factorial, isclose
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.stats import beta

from paired_reading import readings

HERE = Path(__file__).resolve().parent
# L, initial seed, number per block, force enclosing box
RUNS = {
    'primary': (1, 610100, 65536, 0),
    'secondary': (2, 610200, 4096, 0),
    'attenuation': (4, 610400, 256, 0),
    'box_trial': (1, 610900, 2048, 1),
    'box_primary': (1, 611100, 65536, 1),
    'box_secondary': (2, 611200, 4096, 1),
}


def certify_single():
    """Bound the modulus at all stationary points by exact rational arithmetic."""
    b = (80000, -893010, 2729690, -4341160, 3760800, -1336320, 0)

    def derivative(x):
        return sum((b[j+1]-b[j])*x**j/factorial(j) for j in range(6))

    for i in (406174, 1667117, 2910065, 4746731, 9341390):
        lo, hi = Fraction(i, 10**6), Fraction(i+1, 10**6)
        assert derivative(lo)*derivative(hi) < 0
        terms = [(b[j]*lo**j/factorial(j), b[j]*hi**j/factorial(j)) for j in range(6)]
        bound = max(-sum(map(min, terms)), sum(map(max, terms)))
        assert bound < b[0]*sum(lo**j/factorial(j) for j in range(21))


def verify(path):
    count, largest = 0, 0
    with path.open() as handle:
        for header in handle:
            L, a, b, n = map(float, header.split())
            points = [list(map(float, next(handle).split())) for _ in range(int(n))]
            c, v = readings(points, 1, L**(-0.5), thetas=(1, 0))
            assert (abs(a)>abs(b)) == (abs(c)>abs(v))
            for actual, expected in ((a, c), (b, v)):
                assert isclose(actual, expected, rel_tol=1.e-9, abs_tol=1.e-300)
                largest = max(largest, abs(actual-expected)/max(abs(expected), 1.e-300))
            count += 1
    return count, largest


def summary(path, run):
    L, seed, size, _ = RUNS[run]
    d = np.loadtxt(path)
    assert d.shape == (64, 18)
    assert np.all(d[:, 1] == seed + np.arange(64))
    assert np.all(d[:, 0] == L) and np.all(d[:, 2] == size)
    assert np.all(d[:, 7] == d[:, 8])
    s = d.sum(axis=0)
    n, empty, connected, wins, near, single = map(int, s[2:8])
    lo = beta.ppf(.025, wins, connected-wins+1)
    hi = beta.ppf(.975, wins+1, connected-wins)

    def ratio(t):
        return np.sqrt((t[..., 11]-t[..., 9]**2/t[..., 2]) /
                       (t[..., 12]-t[..., 10]**2/t[..., 2]))

    by_block = ratio(d)
    leave_one_out = ratio(s-d)
    se = np.sqrt(63/64 * np.sum((leave_one_out-leave_one_out.mean())**2))
    peak = d[:, 16:18].max(axis=0)/s[11:13]
    effective = s[11:13]**2/s[14:16]
    sd = np.sqrt(s[11:13]/n-(s[9:11]/n)**2)
    corr = (s[13]/n-s[9]*s[10]/n**2)/sd.prod()
    print(run, 'samples/empty/connected/wins/near/single', n, empty, connected, wins, near, single)
    print(f'  conditional fraction {wins/connected:.8f}, 95% interval ({lo:.8f}, {hi:.8f})')
    print(f'  SD ratio {ratio(s):.6g}, block jackknife SE {se:.5g}, '
          f'block range [{by_block.min():.5g}, {by_block.max():.5g}]')
    print('  count then volume, mean', s[9:11]/n, 'SD', sd, 'correlation', corr)
    print('  peak second-moment share', peak, 'effective count', effective)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save', type=Path, help='new directory for the summary and check files')
    parser.add_argument('--read', type=Path, help='verify outputs without resampling')
    args = parser.parse_args()
    if args.save and args.read:
        parser.error('choose either --save or --read')
    certify_single()
    checked, worst = 0, 0
    with tempfile.TemporaryDirectory() as tmp:
        root = args.save or args.read or Path(tmp)
        if args.save:
            root.mkdir(parents=True)
        exe = Path(tmp) / 'simulate'
        if not args.read:
            subprocess.run(['g++', '-O3', '-std=c++17', '-ffp-contract=off', '-march=native',
                            str(HERE / 'finite_sample.cpp'), '-o', str(exe)], check=True)
        for label, spec in RUNS.items():
            table, points = root / (label + '.txt'), root / (label + '_check.txt')
            if not args.read:
                L, seed, size, box = spec
                with table.open('w') as out:
                    subprocess.run([str(exe), str(L), str(seed), '64', str(size),
                                    str(box), str(points)], stdout=out, check=True)
            summary(table, label)
            k, m = verify(points)
            checked += k
            worst = max(m, worst)
    print(f'{checked} configurations checked, largest relative difference {worst:.3g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
