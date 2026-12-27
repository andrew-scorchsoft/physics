"""Check independent seed blocks and print simultaneous empirical Bernstein intervals."""
from collections import defaultdict
from math import ceil, floor, log, sqrt
from pathlib import Path
import sys


def report(lines):
    stats = defaultdict(dict)
    for line in lines:
        rho, seed, n, profile, noise, gain, cut, total, sq = line.split()
        key = int(rho), int(profile), int(noise), int(gain), float(cut)
        seed = int(seed)
        if seed in stats[key]:
            raise ValueError("Repeated seed in a setting")
        stats[key][seed] = int(n), int(total), int(sq)
    assert len(stats) == 2*28+8
    # The broad design has one channel on each side, so both comparisons agree.
    assert stats[(64, 2, -10, 3, -1.)] == stats[(64, 2, -10, 3, 0.)]
    for key, blocks in sorted(stats.items()):
        rho, profile, noise, gain, cut = key
        assert rho in (12, 24, 64)
        count = 16 if rho == 24 else 32
        first = 100000*rho+90100
        if set(blocks) != set(range(first, first+count)):
            raise ValueError(f"Unexpected seeds for {key}")
        for draws, total, sq in blocks.values():
            assert draws == {12: 1024, 24: 512, 64: 256}[rho]
            assert abs(total) <= sq <= 4*draws and (sq-total) % 2 == 0
        n, s, q = map(sum, zip(*blocks.values()))
        # Each decision in {-1,0,1}. Paired advantage=(d_plus-d_minus)/4.
        correct = .5+s/(4*n)
        variance = (q-s*s/n)/(16*(n-1))
        assert 0 <= correct <= 1 and variance >= 0
        t = log(4*(9 if rho == 64 else 128)/.01)
        e = sqrt(2*variance*t/n) + 7*t/(3*(n-1))
        lo = floor(10000*(correct-e))/100
        hi = ceil(10000*(correct+e))/100
        print(f"{rho} {profile} {noise} {gain} {cut:.0e} {s} {q}  "
              f"{100*correct:.3f}  [{lo:.2f}, {hi:.2f}]")


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_suffix(".txt")
    report(path.read_text().splitlines())
