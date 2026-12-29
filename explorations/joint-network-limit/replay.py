"""P46, second calculation using closed intersections and scalar autocorrelations."""
from fractions import Fraction as F
from pathlib import Path
import math
import re

import mpmath as mp

mp.mp.dps = 60
report = Path(__file__).with_name("independent.txt").read_text()
for n in [9, 11, 14, 17]:
    # Switching is the transposition (0 1) on the base graph.
    def ball(i):
        return {(i + d) % n for d in range(-2, 3)}

    def miss(i, j):
        return F(1, 2 ** len(ball(i) | ball(j)))

    shuffled = sum(miss(0, i) for i in range(1, n)) / (n-1)
    segment = report.split(f"N {n} ")[1].split("training fixture max")[0]
    assert segment.count(f"shuffled={shuffled} ") >= 2
    trigger = [miss(u, 2) for u in (0, 1)]
    step = [F(len((ball(u) - {u}) & (ball(2) - {2})), 16) for u in (0, 1)]
    for arm, (a, b) in {
            "real": trigger, "shuffled": [shuffled]*2,
            "split": [F(1,1024)]*2, "unbiased": [F(1,1024)]*2}.items():
        weight = (1 + b - a) / 2
        differences = [(weight-F(1,2))*(x-y) for x,y in [trigger, step]]
        assert differences == ([-F(1,32768), -F(1,4096)] if arm == "real" else [0,0])
        pair, walk = differences
        assert f"  {arm} weights {weight} {1-weight} law " in segment
        assert f"1/{2**n} shift {pair} {walk} {walk} 0" in segment
    r = math.ceil(math.log(n)**2)
    for t in [1, math.isqrt(r), r, 2*r]:
        assert f"{t}: {[min(4*t+1,n)]*n}" in segment
    assert 4*r+1 >= n and f"full packing 1, target {F(n,5*r)}" in segment
    print(n, "pair and walk shifts, shuffled rate, flood and packing checked", shuffled)

times = [0, mp.mpf(1)/3, 1, 2, mp.e, -1, mp.mpf(7)/5]
q = mp.cos(mp.pi/8)
largest = 0
for m in [4, 9, 17, 31, 64]:
    def c(t):
        return mp.exp(mp.j*t)*(mp.exp(mp.j*t*mp.pi/4)/2 + mp.mpf(1)/2)**m
    lines = report.split(f"m={m} ")[1].splitlines()
    assert abs(mp.mpf(lines[0].split("autocorrelation=")[1].split()[0])-q**m) < 1e-10
    for t, line in zip(times, lines[1:8], strict=True):
        # Subtract final reflection from the free trial, using W^2=1.
        # The difference is twice a sum of two separable vectors.
        x, y = c(1+t), c(1)*c(-t)
        d2 = abs(x)**2+abs(y)**2-2*mp.re(mp.conj(x)*y*c(t)**2)
        value = 2*mp.sqrt(max(d2, 0))
        actual = re.search(r't=([^ ]+) norm=([^ ]+)',line)
        assert abs(mp.mpf(actual[1])-t) <= 1e-10
        largest = max(largest, abs(value-mp.mpf(actual[2])))
        assert value >= 2-2*q**m if t == -1 else value <= 4*q**m
assert largest < 1e-10
print("35 scalar calculations passed, maximum difference", mp.nstr(largest, 6))
