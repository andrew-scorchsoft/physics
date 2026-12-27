"""Independent checks of the K01 claims for Q0299 and Q0310."""
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad
# --- Q0299: I = int_0^inf w|q(w)|^2 dw = (1/2) iint (q-q')^2/(t-t')^2
I = lambda q, T, n=2**20, pad=200: (lambda L: (lambda w, F: np.sum(w*np.abs(F)**2)*(w[1]))(2*np.pi*np.arange(n//2+1)/L, np.fft.rfft(q(np.arange(n)*L/n))*L/n))(pad*T)
bump = lambda T: (lambda t: np.where((t > 0) & (t < T), np.sin(np.pi*t/T)**2, 0))
print('stretch: I for T=1, 3, 10 on one fixed grid', [round(I(bump(T), 10, pad=80), 7) for T in (1, 3, 10)])
tri = lambda t: np.clip(np.minimum(t, 1-t), 0, None)**2
print('out-and-back, FFT:', I(tri, 1))
# exact value of int_0^inf (1-sin y/y)^2/y^3 dy
mp.mp.dps = 30
v = mp.quad(lambda y: (1-mp.sin(y)/y)**2/y**3, [mp.mpf(10)**-6]+list(mp.linspace(1, 400, 200)))+1/(2*mp.mpf(400)**2)
# time-domain Gagliardo form, a different route: (1/2)iint, inside + outside parts, polynomial q
f = lambda t: min(t, 1-t)**2
ins = quad(lambda s: 2*quad(lambda t: (f(t+s)-f(t))**2, 0, 1-s, points=sorted({min(max(x, 0), 1-s) for x in (.5-s, .5, .5-s/2)}), limit=200)[0]/s**2, 1e-9, 1, limit=200, epsabs=1e-10)[0]
out = 2*quad(lambda t: f(t)**2*(1/t+1/(1-t)), 0, 1, points=[.5])[0]
print('out-and-back: frequency', mp.nstr(v, 12), ' time domain', (ins+out)/2, ' guess ln2/... :', mp.identify(v, ['log(2)']))
# --- Q0310: conserved source built as T = sum a_i (F_i k)(F_i k), F_i antisymmetric; no particles involved
eta = np.diag([1., -1, -1, -1]); rng = np.random.default_rng(5)
B = [(lambda M: M-M.T)(rng.normal(size=(4, 4))) for _ in range(3)]; a = [1., -.7, .4]
def boost(b):
    b = np.array(b); g = 1/np.sqrt(1-b@b); L = np.eye(4); L[0, 0] = g; L[0, 1:] = L[1:, 0] = -g*b; L[1:, 1:] += (g-1)*np.outer(b, b)/(b@b); return L
P = np.array([1., 0, 0, 0]); U = boost([.5, .1, -.3])@P; Th = .3
xg, wg = np.polynomial.legendre.leggauss(40); yg, vg = np.polynomial.legendre.leggauss(80); ph = 2*np.pi*np.arange(80)/80
def Gam(L, TT):
    Fs = [L@F@L.T for F in B]; p = L@P; uu = L@U; s = 0
    for c, wc in zip(xg, wg):
        for f in ph:
            n = np.array([1, np.sqrt(1-c*c)*np.cos(f), np.sqrt(1-c*c)*np.sin(f), c]); kl = eta@n
            pk = p@kl; w = 5*(yg+1)/pk; dw = 5*vg/pk
            T = sum(ai*np.outer(F@kl, F@kl) for ai, F in zip(a, Fs))
            if TT:
                Q = np.eye(3)-np.outer(n[1:], n[1:]); A = Q@T[1:, 1:]@Q; c2 = (A*A).sum()-.5*np.trace(A)**2
            else: c2 = ((eta@T@eta)*T).sum()-.5*np.trace(eta@T)**2
            s += wc*2*np.pi/80*np.sum(dw*w*c2*w**4*np.exp(-(w*pk)**2)*(1+2/np.expm1(w*(uu@kl)/Th)))
    return s
g0 = Gam(np.eye(4), True)
print('frame test: TT', g0, ' covariant', Gam(np.eye(4), False), ' boosted TT', Gam(boost([.3, -.4, .2]), True))
# symbolic small-V coefficients: weight = |TT part of traceless diag|^2 for stretching axis z, bath velocity along z or x
c, f, V = sp.symbols('c f V'); s2 = 1-c**2
n = sp.Matrix([sp.sqrt(s2)*sp.cos(f), sp.sqrt(s2)*sp.sin(f), c])
Q = sp.diag(-1, -1, 2)/3; Pj = sp.eye(3)-n*n.T; A = (Pj*Q*Pj); W = sp.simplify((A*A).trace()-A.trace()**2/2)
av = lambda g: sp.integrate(sp.integrate(sp.expand(W*g), (f, 0, 2*sp.pi)), (c, -1, 1))
for name, nv in (('along', n[2]), ('across', n[0])):
    # sqrt(1-V^2)/(1-V nv) to order V^2
    print(name, sp.simplify(av(nv**2)/av(1)-sp.Rational(1, 2)), ' linear term', sp.simplify(av(nv)/av(1)))
print('closed form (ln2 - 1/4)/3 =', mp.nstr((mp.log(2)-mp.mpf(1)/4)/3, 12))
print('if T means the one-way time, the same trip has coefficient', mp.nstr(16*(mp.log(2)-mp.mpf(1)/4)/3, 6))
