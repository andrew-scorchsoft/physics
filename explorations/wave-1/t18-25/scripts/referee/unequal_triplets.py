"""Referee's hunt for a counterexample to the author's follow-up idea (proposals.jsonl, first line):
'the lowest direction has one triplet off, or two triplets of equal size and shape'.
At fixed bidoublet angle the left-right quartic is F + h.t + Q(t), so instability needs the ratio
R = (h.t)^2/Q large with h.t < 0. We compare max R over all directions with max R over the two special
families. Run: python unequal_triplets.py [points] [seed]"""
import sys, numpy as np
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
s = np.linspace(0, 1, 41); a = np.linspace(0, 1, 81)
A, S1, S2 = np.meshgrid(a, s, s, indexing='ij'); B = 1-A
def ratio(p, A, S1, S2):
    r1, r2, r3, r4, m, D = p; B = 1-A
    q = (r1+r2*(1-S1**2))*A*A+(r1+r2*(1-S2**2))*B*B+(r3-2*abs(r4)*np.sqrt((1-S1**2)*(1-S2**2)))*A*B
    h = (m-D*S1)*A+(m-D*S2)*B
    return q, np.where(h < 0, h*h/np.maximum(q, 1e-12), 0)
fine = np.linspace(0, 1, 4001); worst = (0, None); used = 0
for _ in range(n):
    r1 = 1.; r2 = rng.uniform(-1, 3); r3 = rng.uniform(-2, 4); r4 = rng.uniform(-2, 2)*rng.integers(0, 2); m = rng.choice([-1., 1., 0.]); D = 10**rng.uniform(-2, 1)
    p = (r1, r2, r3, r4, m, D)
    if min(r1+r2, r3+2*r1, r3+2*(r1+r2)-2*abs(r4)) <= .02: continue
    q, R = ratio(p, A, S1, S2)
    if q.min() <= 0: print("triplet part itself negative although the four g-conditions hold:", p, q.min()); continue
    used += 1
    eq = max(ratio(p, np.full_like(fine, .5), fine, fine)[1].max(), ratio(p, np.ones_like(fine), fine, fine)[1].max())
    if eq > 0 and R.max()/eq-1 > worst[0]:
        i = R.argmax(); worst = (R.max()/eq-1, [round(float(x), 4) for x in p], [float(X.flat[i]) for X in (A, S1, S2)])
print(f"{used} coupling points; largest relative excess of an unequal direction over the special ones: {worst}")
