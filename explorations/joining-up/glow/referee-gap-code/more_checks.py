from projected import *
import finite_age as fa
print('A. smallest singular value of the four spin>=4 traces t_22, t_20, t_02, t_00 (each scaled to 1), random kicks')
r = np.random.default_rng(8)
for xi in (0, 1/6, .25):
    out = []
    for _ in range(5):
        E = r.uniform(2.1, 6); e1 = r.uniform(.2, .8)*E; kk = np.sqrt(max(e1, E - e1)**2 + r.uniform(.05, 4))
        p1, p2, X, X4 = amp(E, e1, kk, xi)
        T = np.array([traces(X4, F(p1, *a), F(p2, *b)) for a in ((1, 0), (0, 1)) for b in ((1, 0), (0, 1))])[:, ::nph]
        out.append(np.linalg.svd(T/np.linalg.norm(T, axis=1)[:, None], compute_uv=False)[-1])
    print(f'   xi={xi:.3f}', ' '.join('%.1e' % s for s in out))
print('B. small Q/m, Newton combination held at 1 for each kick: f2=x, f0=3-2x, x free at each kick')
# (2/3)f2 + (1/3)f0 = const = 1  ->  f0 = 3 - 2 f2   (trace-only: f2=0)
for E in (2.05, 2.4, 4., 10.):
    Q2a, Q2b = 1e-4, 2e-4; e1 = (E*E + Q2b - Q2a)/(2*E); kk = np.sqrt(e1*e1 + Q2a)
    p1, p2, X, X4 = amp(E, e1, kk, 0)
    T = [[traces(X4, F(p1, *a), F(p2, *b)) for b in ((1, 0), (0, 1))] for a in ((1, 0), (0, 1))]
    f = lambda x: np.array([x, 3 - 2*x])
    g = lambda x, y: w@abs(sum(f(x)[i]*f(y)[j]*T[i][j] for i in range(2) for j in range(2)))
    grid = np.r_[-30, -10, -5, -3, np.linspace(-2, 4, 61), 6, 10, 30]
    v = np.array([[g(x, y) for y in grid] for x in grid]); i, j = np.unravel_index(v.argmin(), v.shape)
    print(f'   E={E} m: int|trace| trace-only {g(0,0):.2e}, Einstein (x=2) {g(2,2):.2e}, least over mixes {v.min():.2e} at x={grid[i]:.2f}, y={grid[j]:.2f}')
print('C. finite age: missing factor and kick range')
J = 6.2415e-5
m = 5.11e5
lo, hi = 1e6, 1e12
print('   electron-mass scalar, budget %.1e: K = %.2e eV; if 1/(2 pi)^4 is left out, K = %.2e eV' % (J, fa.solve(m, J), fa.solve(m, J/(2*np.pi)**4)))
for Lm in (1., 1e-3, 1e-4):
    for name, mm in (('electron', m), ('pion', 1.35e8)):
        for b in (J, 5.8e-7):
            K = fa.solve(mm, b, L=Lm/fa.hbc)
            print(f'   {name:8s} kicks 52 um to {Lm:g} m, budget {b:.1e}: K={K:.4e} eV, K-2m={K-2*mm:.1e}, boost {K/2*fa.l:.1e} to {K/2*Lm/fa.hbc:.1e}')
print('   pion pairs, eV/cm^3 at K=0.28,0.3,0.4,1 GeV:', [f'{fa.eVcm3(fa.eps(1.35e8, k)):.1e}' for k in (2.8e8, 3e8, 4e8, 1e9)], ' kicks 52-104 um only:', [f'{fa.eVcm3(fa.eps(1.35e8, k, L=2*fa.l)):.1e}' for k in (2.8e8, 3e8, 4e8, 1e9)])
sT, U, c_, me = 6.652e-25, .2606, 2.998e10, 5.11e5
for K in (4e7, 1.8e8, 4.5e8, 1e9):
    ga = K/2/me; print(f'   electron of energy {K/2:.1e} eV: microwave cooling time {3*me/(4*sT*U*c_*ga)/3.156e7:.1e} yr, upscattered photon {4/3*ga**2*6.34e-4:.1e} eV')
