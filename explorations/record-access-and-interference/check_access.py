"""Independent P35 and P36 checks against FREEZE.md at 77932fc3.

OpenAI Codex, 29 December 2026. Run with Python 3 and NumPy.
No inputs, fitting, shot noise or postselection.
"""
from collections import Counter
from itertools import product
import platform

import numpy as np

TOL = 1e-9
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
PROBES = (I[0], I[1], np.array([1, 1])/np.sqrt(2), np.array([1, 1j])/np.sqrt(2))


class Audit:
    def __init__(self):
        self.counts = Counter()
        self.worst = Counter()
        self.failures = []

    def check(self, kind, actual, target, case, upper=False):
        gap = np.asarray(actual) - target
        error = np.maximum(gap, 0) if upper else np.abs(gap)
        self.counts[kind] += error.size
        self.worst[kind] = max(self.worst[kind], float(error.max()))
        for index in zip(*np.nonzero(np.atleast_1d(~np.isfinite(error) | (error > TOL)))):
            delta = np.atleast_1d(gap)[index]
            self.failures.append(f'{case} {kind} {tuple(map(int, index))} delta={delta}')

    def report(self):
        print('Quantity                       scalars   max error or positive excess')
        for kind, count in self.counts.items():
            print(f'{kind:30} {count:7}   {self.worst[kind]:.6g}')
        for failure in self.failures:
            print('FAIL', failure)
        print(f'{sum(self.counts.values())} scalar checks, {len(self.failures)} failures')
        if self.failures:
            raise SystemExit(1)


def detector_cases():
    """Each tensor has indices (classical label, Q, waste, input tag).

    The classical label is also copied to waste, implemented by tracing
    within each label separately. Global Fourier frequency labels distinguish
    discarded outcomes even in the unequal-bin extension.
    """
    for d, M in [(3, 1), (5, 2), (7, 3), (8, 2), (8, 4), (8, 8), (11, 5)]:
        A = np.zeros((M, 1, d, d), complex)
        for m, indices in enumerate(np.array_split(np.arange(d), M)):
            A[m, 0, indices] = np.fft.fft(np.eye(d), norm='ortho')[indices]
        yield 'classical', A

    for d, M, q in [(8, 1, 2), (8, 2, 2), (12, 1, 2), (16, 2, 2),
                    (18, 1, 3), (24, 2, 2)]:
        K = M*q*q
        L = d//K
        A = np.zeros((M, q, q, L, d), complex)
        for i in range(d):
            s, r = divmod(i % K, q*q)
            shift, ramp = divmod(r, q)
            for m, b in product(range(M), range(q)):
                phase = m*s/M + ramp*b/q + np.arange(L)*i/d
                A[m, (b+shift) % q, b, :, i] = np.exp(2j*np.pi*phase)/np.sqrt(M*q*L)
        yield 'Bell', A.reshape(M, q, q*L, d)

    for d, M, q in [(6, 1, 2), (10, 2, 2), (15, 1, 3), (21, 2, 3)]:
        N = d//q
        A = np.zeros((M, q, N, d), complex)
        c, i = np.ogrid[:q, :d]
        for index, frequencies in enumerate(np.array_split(np.arange(N), M*q)):
            m, a = divmod(index, q)
            w = np.exp(2j*np.pi*(a*c/q + c*N*i/d))/np.sqrt(q)
            for k in frequencies:
                A[m, :, k, :] = np.sqrt(q/d)*np.exp(2j*np.pi*k*i/d)*w
        yield 'extension', A

    for (d, M, q), seed in product([(5, 2, 1), (8, 1, 2), (9, 2, 2)],
                                   [219, 684, 20261229]):
        rng = np.random.default_rng(seed)
        shape = (M*q*d, d)
        G = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
        W, _ = np.linalg.qr(G, mode='reduced')
        yield f'QR {seed}', W.reshape(M, q, d, d)

    A = np.zeros((2, 1, 8, 8), complex)
    A[0, 0, 0, :2], A[1, 0, 1, :2] = np.array([[1, 1], [1, -1]])/np.sqrt(2)
    A[0, 0, 2:, 2:] = np.eye(6)
    yield 'known pair', A


def returned_state(A):
    """Apply the channel to the tag of a uniformly weighted marked state."""
    M, q, _, d = A.shape
    psi = A.transpose(0, 3, 1, 2).reshape(M, d*q, -1)/np.sqrt(d)
    return (psi @ psi.conj().transpose(0, 2, 1)).reshape(M, d, q, d, q)


def ports(rho, i, j, U, phase):
    """Apply a private phase on S (commutes with the return), then mix.

    One fixed controlled unitary U is used at both phases. Return the
    probabilities of +, - and all unselected paths, summed over labels.
    """
    M, d, q = rho.shape[:3]
    pair = rho[:, [i, j]][:, :, :, [i, j], :].reshape(M, 2*q, 2*q)
    mixing = np.empty_like(pair)
    mixing[:, :q, :q] = mixing[:, q:, :q] = np.exp(1j*phase)*U
    mixing[:, :q, q:] = np.eye(q)
    mixing[:, q:, q:] = -np.eye(q)
    out = (mixing @ pair @ mixing.conj().transpose(0, 2, 1)).sum(axis=0)/2
    plus, minus = out.diagonal().reshape(2, q).sum(axis=1)
    rest = np.delete(np.einsum('miaia->i', rho), [i, j]).sum()
    return np.array([plus, minus, rest])


def responses(audit, case, rho, i, j, U, expected, fake=False):
    d = rho.shape[1]
    scores = []
    for sign, phase in [(1, 0), (-1, np.pi)]:
        p = ports(rho, i, j, U, phase)
        if fake:  # report either selected result as +, retaining other paths
            p = np.array([p[0]+p[1], 0, p[2]])
        mean = p[0]-p[1]
        signed = (1 if fake else sign)*expected
        audit.check('P35 probabilities', p, np.array([1+signed, 1-signed, d-2])/d,
                    (case, i, j, phase))
        audit.check('P35 signed mean', mean, 2*signed/d, (case, i, j, phase))
        scores.append(mean.real)
    return np.array(scores)


def control_tests(audit, A, rho, U):
    # Start with a full classical return. Independently model three ways
    # of losing the phase, and a comparator which fakes a favourable result.
    M, q, w, d = A.shape
    ignored = np.einsum('miaja->ij', rho)[None, :, None, :, None]
    sealed = (A[:, :, :, None, :]*np.eye(d)).reshape(M, q, w*d, d)
    dephased = rho*np.eye(d)[None, :, None, :, None]
    for name, state, unitary in [
            ('ignored', ignored, np.ones((1, 1, 1))),
            ('sealed copy', returned_state(sealed), U),
            ('dephased S', dephased, U),
            ('fabricated', rho, U)]:
        fake = name == 'fabricated'
        if not fake:
            audit.check('P35 residual coherence', state[:, 0, :, 1, :], 0, name)
        scores = responses(audit, name, state, 0, 1, unitary, int(fake), fake)
        audit.check('P35 control response', scores[0]-scores[1], 0, name)
        print(f'  {name:13} means {scores[0]: .10f} {scores[1]: .10f}')


def test_returns(audit):
    print('P35             d  M q   min cycle    mean cycle   discrete cap  max row')
    for name, A in detector_cases():
        M, q, _, d = A.shape
        K = M*q*q
        case = (name, d, M, q)
        W = A.reshape(-1, d)
        audit.check('P35 isometry', W.conj().T @ W, np.eye(d), case)
        rho = returned_state(A)
        blocks = d*rho.transpose(1, 3, 0, 2, 4)
        left, singular, right_h = np.linalg.svd(blocks)
        v = singular.sum(axis=(2, 3))
        rows = (v*v).sum(axis=1)
        audit.check('P35 diagonal', v.diagonal(), 1, case)
        audit.check('P35 row bound', rows, K, case, upper=True)
        audit.check('P35 off-diagonal minimum', v[~np.eye(d, dtype=bool)].min(),
                    min(1, np.sqrt((K-1)/(d-1))), case, upper=True)
        if K == d:
            audit.check('P35 full return', v, 1, case)
        cycle = v[np.arange(d), (np.arange(d)+1) % d]
        L, r = divmod(d, K)
        discrete = ((K-r)*np.sin(np.pi*L/d) + r*np.sin(np.pi*(L+1)/d))/(d*np.sin(np.pi/d))
        smooth = K*np.sin(np.pi/K)/(d*np.sin(np.pi/d))
        audit.check('P35 cycle bound', cycle.mean(), discrete, case, upper=True)
        if name in ('classical', 'Bell', 'extension'):
            target = smooth if name == 'Bell' else discrete
            audit.check('P35 '+name+' edges', cycle, target, case)
        if d == 8 and name in ('classical', 'Bell'):
            reference = {(2, 1): 1/(4*np.sin(np.pi/8)),
                         (1, 2): np.sin(np.pi/4)/(2*np.sin(np.pi/8)),
                         (2, 2): 1, (8, 1): 1}
            if (M, q) in reference:
                audit.check('P35 eight-path values', cycle, reference[M, q], case)
        if name == 'known pair':
            audit.check('P35 known pair', v[0, 1], 1, case)
        print(f'{name:15} {d:2} {M:2} {q}  {cycle.min():.10f} {cycle.mean():.10f}'
              f' {discrete:.10f} {rows.max():.9f}')
        for i in range(d):
            j = (i+1) % d
            U = (left[i, j] @ right_h[i, j]).conj().transpose(0, 2, 1)
            scores = responses(audit, case, rho, i, j, U, v[i, j])
            if d == 8 and i == 0 and not name.startswith('QR'):
                print(f'  (0,1)         means {scores[0]: .10f} {scores[1]: .10f}')
                if M == 8:
                    control_tests(audit, A, rho, U)


def reset_cases(D, theta):
    t = theta*np.arange(D+1)
    values, vectors = np.linalg.eigh(X)
    yield 'X rotation', [(vectors*np.exp(1j*a*values)) @ vectors.T for a in t]
    yield 'flag', [np.kron(I, np.array([[np.cos(a)], [np.sin(a)]])) for a in t]
    yield 'phase', [np.exp(1j*a)*I for a in t]
    yield 'ideal', [I]*(D+1)
    yield 'deleted', [I]*D + [-I]


def reset_dilation(maps):
    n, w = len(maps), len(maps[0])
    T = np.zeros((2, n, w, 2, n), complex)
    for x, V in enumerate(maps):
        T[0, x, :, :, x] = V
    return T.reshape(2*n, w, 2*n)


def output(T, ket):
    psi = T @ ket
    return psi @ psi.conj().T


def test_resets(audit):
    print('P36  D  theta    X rotation    flag          phase         ideal         deleted')
    for D, theta in product((3, 7, 15), (0.09, 0.03, 0.01)):
        n = D+1
        basis = np.eye(n)
        ends = (basis[0]+basis[D])/np.sqrt(2)
        endpoint = np.kron(PROBES[2], ends)
        ideal = np.kron(I[0], ends)
        distances = []
        for name, maps in reset_cases(D, theta):
            case = (name, D, theta)
            T = reset_dilation(maps)
            W = T.reshape(-1, 2*n)
            audit.check('P36 isometry', W.conj().T @ W, np.eye(2*n), case)
            for k, ket in enumerate(np.eye(2*n)):
                correct = np.eye(2*n)[k % n]
                audit.check('P36 truth table', output(T, ket), np.outer(correct, correct),
                            (case, k))
            for x, (p, probe) in product(range(D), enumerate(PROBES)):
                ket = np.kron(probe, (basis[x]+basis[x+1])/np.sqrt(2))
                rho = output(T, ket)
                z = 2*rho[x+1, x]
                if name == 'deleted' and x == D-1:
                    audit.check('P36 omitted edge', z, -1, (case, x, p))
                    continue
                target = 1
                if name == 'flag' or (name == 'X rotation' and p != 2):
                    target = np.cos(theta)
                if name == 'phase' or (name == 'X rotation' and p == 2):
                    target = np.exp(1j*theta)
                audit.check('P36 '+name+' fringes', z, target, (case, x, p))
                if name == 'phase':
                    audit.check('P36 phase modulus', abs(z), 1, (case, x, p))
            diff = output(T, endpoint) - np.outer(ideal, ideal)
            distance = np.abs(np.linalg.eigvalsh(diff)).sum()/2
            s = np.sin(D*theta/2)
            target = {'X rotation': s, 'flag': s*s, 'phase': s, 'ideal': 0, 'deleted': 1}
            audit.check('P36 endpoint', distance, target[name], case)
            distances.append(distance)
        print(f'    {D:2}  {theta:.2f}    ' + '  '.join(f'{x:.10f}' for x in distances))


def test_ranks(audit):
    # Anchor at 000. For each remaining word use coefficients in I, X, Y, Z.
    for probes, expected in [(PROBES, 28), (PROBES[:2], 14)]:
        rows = []
        for x, y in product(range(8), repeat=2):
            if x < y and (x ^ y) in (1, 2, 4):
                for p in probes:
                    coeff = [np.vdot(p, H @ p).real for H in (I, X, Y, Z)]
                    rows.append(np.kron((np.eye(8)[y]-np.eye(8)[x])[1:], coeff))
        s = np.linalg.svd(rows, compute_uv=False)
        rank = np.count_nonzero(s > 1e-8)
        print(f'P36 {len(probes)} probes  shape {np.shape(rows)}  rank {rank}'
              f'  smallest retained {s[rank-1]:.10g}  largest discarded {max(s[rank:], default=0):.3g}')
        audit.check('P36 rank', rank, expected, len(probes))


if __name__ == '__main__':
    print(f'Python {platform.python_version()}, NumPy {np.__version__}')
    audit = Audit()
    test_returns(audit)
    test_resets(audit)
    test_ranks(audit)
    audit.report()
