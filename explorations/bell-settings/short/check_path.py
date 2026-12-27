"""Finite D50 checks. Synthetic inputs only. Run with assertions enabled."""
from itertools import product
import numpy as np

rng = np.random.default_rng(5031)


def frame(d, width):
    z = rng.normal(size=(width, d)) + 1j * rng.normal(size=(width, d))
    rows = np.linalg.qr(z)[0]
    size = np.linalg.norm(rows, axis=1)
    return rows / size[:, None], size**2 / d


def entropy(p):
    q = p[p > 0]
    return -q @ np.log2(q)


def kl(p, q):
    keep = p > 0
    assert np.all(q[keep] > 0)
    return p[keep] @ np.log2(p[keep] / q[keep])


def close(x, y):
    assert abs(x-y) < 2e-9, (x, y)


def le(x, y):
    assert x <= y + 2e-9, (x, y)


def check(d, width, mu, t, shared, variant):
    n = np.log2(d)
    m = len(mu)
    mu = mu/mu.sum()
    px, py = mu.sum(1), mu.sum(0)
    count = width*m
    setting = np.repeat(np.arange(m), width)
    answer = np.tile(np.arange(width), m)
    (f, r), (g, s) = [tuple(map(np.concatenate, zip(*(frame(d, width)
                      for _ in range(m))))) for _ in range(2)]
    if variant == 'split':
        f[:] = [[1, 0], [0, 1], [0, 1]]*m
        r[:] = [.5, .125, .375]*m
        g[:3] = f[:3]
        s[:3] = r[:3]
    overlap = f.conj() @ g.T
    root = np.abs(overlap)
    x, y = setting[:, None], setting[None, :]
    joint = mu[x, y] * d * r[:, None] * s[None, :] * root**2
    left, right = px[setting]*r, py[setting]*s
    assert np.allclose(joint.sum(1), left) and np.allclose(joint.sum(0), right)
    # Normalise the score by enumerating every local deterministic pair.
    score = np.exp(3*rng.normal(size=joint.shape))
    if variant == 'zeros':
        score[rng.random(size=joint.shape) < .4] = 0
    strategies = [np.arange(0, count, width)+a for a in product(range(width), repeat=m)]
    omega = max(np.sum(mu*score[np.ix_(a,b)]) for a,b in product(strategies, repeat=2))
    F = score / omega
    beta = 2 + (4 if shared else 2)/t
    power = F**(1/(t*beta))

    # (3) by explicit path summation and via the complex operator.
    nodes = np.indices((count,)*(t+1)).reshape(t+1, -1)
    R = left[nodes[0]].copy()
    weight = np.abs((f.conj() @ f.T)[nodes[0], nodes[-1]])
    scores = []
    for i, (a, b) in enumerate(zip(nodes, nodes[1:])):
        u, v = (b, a) if i % 2 else (a, b)
        R *= joint[u, v] / (right if i % 2 else left)[a]
        weight *= power[u, v]
        scores.append(F[u, v])
    close(R.sum(), 1)
    L = R @ weight
    K = (mu[x, y]/px[x])*d*s[None, :]*overlap*root*power
    Kstar = (K.conj().T*left[None, :]) / right[:, None]
    gram = K @ Kstar
    moment = np.trace(f.T @ (left[:, None]*np.linalg.matrix_power(gram,t//2)) @ f.conj())
    lower = (joint*root*power).sum()**t
    close(moment.imag, 0)
    le(lower, moment.real)
    le(moment.real, L)

    P = R*weight/L
    D0 = kl(P, R)
    keep = P > 0
    idx = nodes[:, keep]
    p = P[keep]
    z, c = setting[idx[0]], answer[idx[0]]
    k = -2*p @ np.log2(np.abs((f.conj() @ f.T)[idx[0], idx[-1]]))
    logf = np.array([p @ np.log2(score_i[keep]) for score_i in scores])
    close(logf.mean(), beta*(np.log2(L)+D0+k/2))
    assert np.allclose(logf, logf[::-1])

    def h(*variables):
        code = np.zeros(len(p), dtype=np.int64)
        for v in variables:
            code = code*count + v
        return entropy(np.bincount(code, weights=p))

    def info(one, two, given):
        return (h(*one,*given) + h(*two,*given)
                - h(*one,*two,*given) - h(*given))

    costs = []
    for i in range(t):
        a, b = idx[i:i+2]
        X, A, Y, B = setting[a], answer[a], setting[b], answer[b]
        law = mu.T if i % 2 else mu
        dxy = kl(np.bincount(X*m+Y,weights=p,minlength=m*m),law.ravel())
        G = -p @ np.log2(r[idx[0]]) - h(c,z,X,Y)+h(z,X,Y)
        setting_cost = info([z],[X],[Y])+info([z],[Y],[X])
        costs.append(setting_cost)
        lhs6 = dxy+G+info([A],[Y],[X,z,c])+info([B],[A,X,z,c],[Y])
        lhs7 = info([B],[z,c],[Y])
        le(logf[i], 1+setting_cost+lhs6-lhs7)
        le(lhs6, D0+n)
        le(n-k-D0, lhs7)
        le(lhs6-lhs7, k+2*D0)
    if shared:
        radius = np.log2((mu/(px[:, None]*py[None, :])).max())
        cost = 2*radius
        le(sum(costs[1:])+costs[-1], cost+4*D0)
    else:
        cost = np.log2(m)
        le(sum(costs), cost+2*D0)
    le(logf.mean(), 1+cost/t+beta*D0+k)
    le(beta*np.log2(lower), 1+cost/t)
    w = (joint*score).sum()/score.max()
    opt = omega/score.max()
    le(-np.log2(opt)-1-cost/t-t*beta/2*np.log2(d*opt),
       1.5*t*beta*np.log2(1/w))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    laws = [
        [[.1, .4], [.4, .1]], [[1, 0], [0, 7]], [[.01, 1], [0, .0001]],
        [[.13, .27], [.24, .36]], [[.25, .25], [.25, .25]]
    ]
    cases = 0
    for law, (dim, size, variant), t, shared in product(
        laws, [(2, 3, 'zeros'), (2, 3, 'split'), (4, 4, 'dense')], [2, 4], [False, True]
    ):
        check(dim, size, np.array(law), t, shared, variant)
        cases += 1
    print(f"Passed {cases} path checks, with enumerated local scores and spectral comparisons.")
