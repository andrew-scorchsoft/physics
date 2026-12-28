"""P19. Run python sparc.py /path/to/tables. No external packages or network."""
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import product
from math import isclose, sqrt
from pathlib import Path
from statistics import median
import sys

# SHA-256 of the bytes from the SPARC site, before newline conversion.
FILES = {
    "SPARC_Lelli2016c.mrt": "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243",
    "MassModels_Lelli2016c.mrt": "9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c",
}
TESTS = [(10, False), (8, False), (5, False), (0, False), (8, True)]


def table(root, name):
    raw = (root / name).read_bytes()
    if sha256(raw).hexdigest() != FILES[name]:
        raise ValueError(f"unexpected release or line endings for {name}")
    return raw.decode("ascii").rsplit("-" * 80, 1)[1].strip("\r\n").splitlines()


def fit(rows, tenths, wide):
    """Exact comparison in catalogue units of 0.01 kpc and 0.01 km/s.

    Each row consists of radius, speed, error, gas, disc, bulge.
    Return the squared threshold and maximum, in hundredths of (0.01 km/s)^2.
    """
    end, speed, error, *_ = max(rows)
    if speed <= 0 or 10 * error > speed:
        return None
    top = 0
    for radius, _, _, gas, disc, bulge in rows:
        if 10 * radius < tenths * end:
            continue
        weights = (11 if gas >= 0 else 9, 8 if disc >= 0 else 3,
                   10 if bulge >= 0 else 5) if wide else (10, 5, 7)
        total = sum(w * v * abs(v) for w, v in zip(weights, (gas, disc, bulge)))
        top = max(top, total * (12 if wide else 10))
    return 100 * (speed - 2 * error)**2, top


def catalogue(sample, models):
    keep = set()
    for row in sample:
        fields = row.split()
        assert len(fields) == 19
        if int(fields[17]) in (1, 2) and Decimal(fields[5]) >= 30:
            keep.add(fields[0])
    curves = defaultdict(list)
    for row in models:
        fields = row.split()
        assert len(fields) == 10
        values = [100 * Decimal(v) for v in fields[2:8]]
        assert all(v == int(v) for v in values)
        curves[fields[0]].append(tuple(map(int, values)))
    assert set(curves) == {line.split()[0] for line in sample}
    assert all(len({r[0] for r in c}) == len(c) for c in curves.values())
    print(f"{len(curves)} galaxies, {len(models)} rows, {len(keep)} after Q and inclination")
    return {key: {t: fit(curves[key], *t) for t in TESTS}
            for key in sorted(keep) if fit(curves[key], 8, False) is not None}


def second(sample, models):
    """Fixed columns, floating speeds and all corners, instead of signed maxima."""
    # Table 1 in this release has separators missing from its byte map.
    allowed = {s[:11].strip() for s in sample
               if int(s[115:116]) <= 2 and float(s[31:35]) >= 30}
    results = {}
    for key in allowed:
        lines = [s for s in models if s[:11].strip() == key]
        segments = [(19, 25), (26, 32), (33, 38), (39, 45), (46, 52), (53, 59)]
        records = sorted(tuple(float(s[a:b]) for a, b in segments) for s in lines)
        outer, v, dv = records[-1][:3]
        if v <= 0 or dv / v > .1:
            continue
        results[key] = {}
        for t, wide in TESTS:
            factors = list(product((.9, 1.1), (.3, .8), (.5, 1.), (1., 1.2))) if wide else [
                (1., .5, .7, 1.)]
            peak = 0.
            for r, _, _, g, d, b in records:
                if r / outer + 1e-12 < t / 10:
                    continue
                for a, h, k, distance in factors:
                    value = (a * g * abs(g) + h * d * abs(d) + k * b * abs(b)) * distance
                    peak = max(peak, sqrt(max(0., value)))
            results[key][t, wide] = (v - 2 * dv, peak)
    return results


def controls():
    # A very fast inner row must not leak into the outer window.
    rows = [(79, 1, 0, 400, 0, 0), (80, 1, 0, 80, 0, 0), (100, 100, 10, 20, 0, 0)]
    assert fit(rows, 8, False) == (640000, 640000)  # strict comparison fails at equality
    assert fit(rows, 10, False) == (640000, 40000)
    assert fit(rows, 0, False) == (640000, 16000000)
    # Failing the outer error cut must never cause a fallback to an inner point.
    assert fit(rows + [(101, 100, 11, 0, 0, 0)], 8, False) is None
    assert fit([(1, 0, 0, 1, 2, 3)], 8, False) is None
    assert fit([(1, 2, 0, -4, 0, 0)], 8, False)[1] == 0
    assert fit([(1, 2, 0, -4, 10, -2)], 8, True)[1] == 12 * (-9*16 + 8*100 - 5*4)


def main(folder):
    controls()
    sample, models = [table(folder, name) for name in FILES]
    one, two = catalogue(sample, models), second(sample, models)
    assert one.keys() == two.keys()
    for t in TESTS:
        gaps = {}
        for key, values in one.items():
            a, b = values[t]
            low, high = two[key][t]
            assert (a > b) == (low > high)
            assert isclose(a, low**2 * 1e6, rel_tol=1e-11)
            assert isclose(b, high**2 * 1e6, rel_tol=1e-11)
            gaps[key] = low - high
        nearest = min(gaps, key=lambda key: abs(gaps[key]))
        count = sum(row[t][0] > row[t][1] for row in one.values())
        print(f"x={t[0]/10:.1f}, wide={t[1]}: {count}/{len(one)}, "
              f"median gap {median(gaps.values()):.3f}, nearest {nearest} {gaps[nearest]:+.5f} km/s")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to retain the cross-checks.")
    main(Path(sys.argv[1]))
