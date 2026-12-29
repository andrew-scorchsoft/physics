"""Checks of the rigidity theorem and numbers for source swaps.  Track A, D259.  Synthetic / arithmetic only."""
import numpy as np
rng = np.random.default_rng(259)
herm = lambda n: (lambda a: (a+a.conj().T)/2)(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
# 1. degenerate H: rigid Q <=> Q=a+bH+i[H,D] <=> every first-order gap slope equals b
E = np.array([0, 1, 1, 1.7, 2.9, 2.9]); H = np.diag(E); D = herm(6); a, b = .3, .8
Q = a*np.eye(6)+b*H+1j*(H@D-D@H)
def slopes(Q, h=1e-5): return (np.linalg.eigvalsh(H+h*Q)-np.linalg.eigvalsh(H-h*Q))/(2*h)
s = slopes(Q); print('rigid: slopes-(a+bE) max', np.abs(s-(a+b*E)).max())
X = np.zeros((6, 6)); X[1, 2] = X[2, 1] = .2          # hidden inside a degenerate level
hp = 1e-5; print('degenerate off-diagonal term: one-sided level slopes', np.round((np.linalg.eigvalsh(H+hp*(Q+X))-np.linalg.eigvalsh(H))/hp, 4), 'a+bE', a+b*E)
# 2. gaps closing: H=+diag(n,n+1/n), X=+sigma_x is off-diagonal and bounded, D has entries n (unbounded)
#    but X_eps = eps*int e^{-eps t}X(t)dt -> 0 on each vector: |matrix element| = eps/sqrt(eps^2+1/n^2)
for eps in (1e-2, 1e-4): print('closing gaps, eps=%g: residual on block n=1,10,100:' % eps, [float('%.2e' % (eps/np.hypot(eps, 1/n))) for n in (1, 10, 100)])
# 3. two hbar-scales: hydrogenic pair and harmonic pair exchanging 1 eV with O=T
print('O=T: move 1 eV from a harmonic pair (dT/dE=1/2) to a Coulomb pair (-1): dQ = -1.5 eV at dE=0')
# 4. hyperfine in hydrogen for O=T: E_C ~ m, E_hf ~ m^3 (|psi(0)|^2), T=-m dE/dm at fixed V, contact strength
eC = lambda m: -m/2; ehf = lambda m: 1e-3*m**3; h = 1e-5
TC, Th = [-(f(1+h)-f(1-h))/(2*h) for f in (eC, ehf)]
print('dT/dE: orbital %.4f, spin flip %.4f' % (-TC/eC(1)*-1, Th/ehf(1)))
# 5. mediator self-energy: K fixed and B=exp(sigma), versus B=1+sigma (Nordstrom)
C = 1e-3                                                # GsM/Rc^2 with strength alpha absorbed; uniform sphere
Mexp = lambda s: np.exp(s)*(1-.6*C*np.exp(2*s)); Mlin = lambda s: (1+s)*(1-.6*C)
for n, f in (('exp', Mexp), ('linear', Mlin)): print(f'B {n}: Q/E-1 = %.3e  (-6C/5 = %.3e)' % ((f(1e-5)-f(-1e-5))/2e-5/f(0)-1, -1.2*C))
# 6. benchmark numbers
c, G, ev, NA = 299792458., 6.67430e-11, 1.602176634e-19, 6.02214076e23
y1 = G/c**4*(1/.2-1/.4); M = 10.
print('clock excess, a=.2,b=.4: M: %.5e ; per joule of charge %.4e' % (y1*M*c*c, y1))
print('rows: name, dE (J), slope k=dQ/dE, dQ-dE relative to Mc^2, change in y for unit-strength coupling')
Cal = 450.                                           # J/(kg K), assumed round value
rows = [('pluck 0.75 mJ, O=trace', 7.5e-4, 1), ('pluck, O=rest mass+T (NR Coulomb matter)', 7.5e-4, -1),
        ('heat 10 kg Fe by 1 K, O=rest+T', M*Cal, -1), ('1 J of light in, trace without wall stress', 1., 0),
        ('1 J in H spin flips instead of heat, O=rest+T', 1., -3),
        ('1 mol Th-229 isomer 8.36 eV, alpha coupling k=5900', 8.36*ev*NA, 5900)]
for n, dE, k in rows: print('  %-52s %.3e %7.1f  %.2e  %.2e' % (n, dE, k, (k-1)*dE/(M*c*c), (k-1)*dE*y1))
print('one H spin flip: %.3e eV' % (1420405751.768*4.135667696e-15))
print('O=rest+T_electrons: 2*(T/M)[Pt-Al] = %.2e, T/M from Carlip gr-qc/9909014v1 eq 10' % (2*(3.3e-6-2.6e-7)))
qe = lambda Z, A: 7.7e-4*Z*(Z-1)/A**(4/3); print('Damour-Donoghue Q_e: Pt %.2e Ti %.2e diff %.2e' % (qe(78, 195.1), qe(22, 47.9), qe(78, 195.1)-qe(22, 47.9)))
