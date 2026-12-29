"""Bound pairs: which operator is a rigid charge?  Track A, D259.  Synthetic model checks only.
Units hbar=c=1.  s-wave, relative coordinate, sine basis on (0,L): kinetic energy diagonal, V by quadrature.
sigma couples to O; the static charge is Q=<int O>.  Agent = string/field supplying V(r).
Its stress enters the trace as +r V'(r).  Instantaneous V: retardation (Breit) terms are left out.
Dropping them is consistent with the scaling identity, not a statement about real spectra."""
import os; os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
from numpy.polynomial.legendre import leggauss

def solve(V, dV, L, N, m=None, M0=0., ng=4):
    n = np.arange(1, N+1); k = n*np.pi/L
    x, w = leggauss(ng*N); r = L*(x+1)/2; w = w*L/2
    S = np.sqrt(2/L)*np.sin(np.outer(k, r))
    mat = lambda f: (S*(w*f(r)))@S.T
    Vm, Wm = mat(V), mat(lambda r: r*dV(r))
    if m is None:                       # non-relativistic, reduced mass 1, rest mass M0
        T = k**2/2; tr = M0 - T; pv = 2*T; rest = M0*np.ones(N)
    else:                               # spinless relativistic pair, equal masses m
        e = np.sqrt(k**2+m*m); T = 2*(e-m); tr = 2*m*m/e; pv = 2*k*k/e; rest = 2*m*np.ones(N)
    H = np.diag(rest+T)+Vm
    E, U = np.linalg.eigh(H)
    ops = dict(T00=H, trace=np.diag(tr)+Vm+Wm, trace_no_agent_stress=np.diag(tr)+Vm,
               constituent_trace=np.diag(tr), kinetic=np.diag(T), stress=np.diag(pv)-Wm)
    return E, U, ops

def table(name, E, U, ops, sts=(0, 1, 2)):
    print(f'\n{name}'); q = {}
    print('  level      E   ' + ''.join(f'{o[:22]:>24}' for o in ops))
    for s in sts:
        u = U[:, s]; q[s] = {o: u@A@u for o, A in ops.items()}
        print(f'  {s}  {E[s]:12.7f}' + ''.join(f'{q[s][o]:24.7f}' for o in ops))
    print('  dQ/dE 0->1, 1->2:', {o: tuple(float(round((q[b][o]-q[a][o])/(E[b]-E[a]), 4))+0.0 for a, b in ((0, 1), (1, 2))) for o in ops})
    # eigenstate variances of the total charge (equal-time, zero momentum)
    print('  Var Q in level 0:', {o: float(f'{(U[:,0]@A@A@U[:,0]-q[0][o]**2):.4g}') for o, A in ops.items()})
    return q

if __name__ == '__main__':
    M0 = 100.
    out = {}
    for name, V, dV, L in (('NR Coulomb -1/r', lambda r: -1/r, lambda r: 1/r**2, 50.),
                           ('NR linear string r', lambda r: r, lambda r: 0*r+1, 14.),
                           ('NR harmonic r^2/2', lambda r: r*r/2, lambda r: r, 11.)):
        E, U, ops = solve(V, dV, L, 600 if 'Coul' in name else 160, M0=M0)
        q = table(name, E, U, ops); out[name] = (E, U, ops)
        for s in range(3): assert abs(q[s]['trace']-E[s]) < 2e-3 and abs(q[s]['stress']) < 2e-3
    # massless and massive relativistic constituents on a string V=r
    for m in (0., 0.3, 2.):
        E, U, ops = solve(lambda r: r, lambda r: 0*r+1, 28., 260, m=m)
        q = table(f'relativistic pair on a string, constituent mass {m}', E, U, ops)
        for s in range(3): assert abs(q[s]['trace']-E[s]) < 3e-3
    # hard box instead of a dynamical agent: domain failure of the virial commutator
    print('\nhard box, L=1, mass 1: <2T> = -L dE/dL, not 0:', [round(float(2*(n*np.pi)**2/2), 4) for n in (1, 2)])
    # mixture and superposition, harmonic pair
    E, U, ops = out['NR harmonic r^2/2']
    p = (.5, .5)
    Qm = {o: sum(p[i]*(U[:, i]@A@U[:, i]) for i in (0, 1)) for o, A in ops.items()}
    Em = p[0]*E[0]+p[1]*E[1]
    print('\n50/50 mixture: E=%.6f trace=%.6f' % (Em, Qm['trace']))
    X = U.T@ops['trace']@U
    t = np.linspace(0, 2*np.pi/(E[1]-E[0]), 201)[:-1]
    qt = Em+0*t+X[0, 1]*np.cos((E[1]-E[0])*t)+(X[0, 0]-E[0]+X[1, 1]-E[1])/2
    print('50/50 superposition: trace charge swings %.4f..%.4f, mean %.6f, frequency E1-E0=%.5f'
          % (qt.min(), qt.max(), qt.mean(), E[1]-E[0]))
    # second order: contact + static susceptibility must sum to zero for B=1+sigma, H=M0 B + p^2/(2B) + V with V scaling
    E, U, ops = out['NR Coulomb -1/r']
    T = U.T@ops['kinetic']@U; g = E-E[0]; g[0] = np.inf
    chi = -2*np.sum(T[1:, 0]**2/g[1:]); contact = 2*T[0, 0]
    print('Coulomb 1s, B=1+sigma: contact %.5f + connected static response %.5f = %.5f (exact scaling: 0)' % (contact, chi, contact+chi))
    assert abs(contact+chi) < 5e-3
    # driven harmonic relative coordinate, external force F cos wt with no agent counted
    w0, w, F = 1., .6, .1; x0 = F/(w0**2-w**2)
    tt = np.linspace(0, 2*np.pi/w, 4001)[:-1]; x = x0*np.cos(w*tt); v = -x0*w*np.sin(w*tt)
    miss = np.mean(-v*v+x*x*w0**2)      # Q_trace - H = -2T + x V'
    print('driven pair: mean(Q-H)=%.6f, mean(x F_ext)=%.6f' % (miss, np.mean(x*F*np.cos(w*tt))))
    # Dirac-Coulomb: <beta m> = E exactly (constituent trace, EM traceless)
    import mpmath as mp
    for Z in (1, 40, 92):
        a = Z/137.035999; g_ = np.sqrt(1-a*a)
        # 1s: upper/lower ratio f/g = -(1-g)/a ; <beta> = (g^2-f^2)/(g^2+f^2)
        R = (1-g_)/a; print(f'Dirac 1s Z={Z}: E/m={g_:.8f} <beta>={(1-R*R)/(1+R*R):.8f}')
