"""D85 three-cut test versus strict branch feasibility on small integer boxes."""
from itertools import product
from random import Random

import numpy as np
from scipy.optimize import linprog


def sample(times, boxes, finalzero):
    """Test (1) directly by maximising slack on each branch."""
    n = len(times) - 1
    basis = np.eye(2*n+3)
    r, p, slack = basis[:n+1], basis[n+1:-1], basis[-1]
    bounds = list(boxes) + [(0, None)]*(n+1) + [(0, 1)]
    if finalzero:
        bounds[-2] = (0, 0)
    differences = []
    for i in range(1, n+1):
        d = (r[i]-r[i-1])/(times[i]-times[i-1])
        differences.append((p[i-1]-d, d-p[i]))
    for mode in product([True, False], repeat=n):
        eq = [a for strict, pair in zip(mode, differences) if not strict for a in pair]
        ub = [slack-a for strict, pair in zip(mode, differences) if strict for a in pair]
        lp = linprog(-slack, A_eq=eq or None, b_eq=np.zeros(len(eq)) if eq else None,
                     A_ub=ub or None, b_ub=np.zeros(len(ub)) if ub else None,
                     bounds=bounds)
        if lp.status not in (0, 2):
            raise RuntimeError(lp.message)
        if lp.success and -lp.fun > 1e-6:
            return True
    return False


def check():
    rng = Random(1138)
    counts = [0]*3
    for n in range(1, 5):
        for trial in range(70):
            times = [0] + sorted(rng.sample(range(1, 9), n))
            boxes = [tuple(sorted(rng.choices(range(1, 10), k=2))) for _ in times]
            if trial % 4 == 0:
                # Include boxes that can force a positive straight terminal run.
                boxes = [(2+2*t-rng.randrange(2), 2+2*t+rng.randrange(2)) for t in times]
            b, ell = times[-1], boxes[-1][0]
            contact = any(
                boxes[i][0] < ell and
                (b-times[i])*boxes[j][1] == (b-times[j])*boxes[i][0]+(times[j]-times[i])*ell
                for j in range(1, n) for i in range(j)
            )
            if not sample(times, boxes, False):
                counts[0] += 1
                continue
            zero = sample(times, boxes, True)
            assert zero != contact, (times, boxes, zero, contact)
            counts[1+int(contact)] += 1
    print('infeasible / zero / forced', counts)


if __name__ == '__main__':
    check()
