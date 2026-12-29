"""D29.  Two species, massless fermion psi and massless scalar phi, both exactly
relativistic when free.  Coupling g phi(x) Psibar_u(x) Psi_u(x), where Psi_u is psi
smeared by sqrt f(D/Lambda), D = u.k = |k| gamma (1 - v.khat), in the frame u(x).
u(x) is random in space, fixed in lab time.  H is Hermitian, all norms positive.
Same frame at two points distance r apart with probability c(r), else independent.

X = scalar leak in units g^2/(6 pi^2): v_scalar - 1 = X g^2/(24 pi^2).
Z = fermion shift in the same units:   v_fermion - 1 = Z g^2/(24 pi^2).
Everything below is momentum space, with the p-derivatives taken by hand.
f = exp(-D^2), h = sqrt f.  Lambda = 1.  l = jitter length."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

def logs(a, b, n, m=12):
    x, w = leggauss(m); e = np.linspace(np.log(a), np.log(b), n+1)
    t = np.concatenate([(q-p)/2*x+(p+q)/2 for p, q in zip(e[:-1], e[1:])])
    return np.exp(t), np.concatenate([(q-p)/2*w for p, q in zip(e[:-1], e[1:])])*np.exp(t)

# correlation c(r): Fourier transform C(P), C'(P), Laplacian of C
def gauss(l):
    N = (2*np.pi)**1.5*l**3
    return (lambda P: N*np.exp(-(l*P)**2/2), lambda P: -l*l*P*N*np.exp(-(l*P)**2/2),
            lambda P: N*np.exp(-(l*P)**2/2)*(l**4*P*P-3*l*l))
def expo(l):   # c = exp(-r/l): cells cut by random planes
    N = 8*np.pi*l**3
    return (lambda P: N/(1+(l*P)**2)**2, lambda P: -4*l*l*P*N/(1+(l*P)**2)**3,
            lambda P: N*(24*l**4*P*P/(1+(l*P)**2)**4-12*l*l/(1+(l*P)**2)**3))

def var_small(q1, q2, mu):          # coefficient of <v^2>, small jitter
    f = np.exp(-(q1*q1+q2*q2))      # a_i = q_i h'(q_i)/h(q_i) = -q_i^2
    return f*(q1**4+q2**4+2*mu*q1*q1*q2*q2)/3
def frames(eta, n=16, m=16):        # directions at fixed rapidity
    x, w = leggauss(n); ph = 2*np.pi*(np.arange(m)+.5)/m
    return np.repeat(x, m), np.tile(ph, n), np.repeat(w/2, m)/m
def var_big(eta):                   # shell of frames at rapidity eta, all directions
    ch, sh = np.cosh(eta), np.sinh(eta); z, ph, w = frames(eta)
    def V(q1, q2, mu):
        s = np.sqrt(1-mu*mu); o = np.zeros(np.broadcast(q1, q2, mu).shape); W = o.copy(); F = o.copy()
        for zz, p, ww in zip(z, ph, w):
            d = (q1*(ch-sh*zz))**2+(q2*(ch-sh*(zz*mu+np.sqrt(1-zz*zz)*np.cos(p)*s)))**2
            e = np.exp(-d/2); W += ww*e; F += ww*e*e
        return F-W*W
    return V

def X_corr(V, corr, qmax=8., n=9, m=48):
    """correlated part of the scalar leak.  Integrate q1, q2 and P=|q1+q2|."""
    C, C1, C2 = corr; q, w = logs(1e-3, qmax, n); y, wy = leggauss(m)
    q1, q2 = q[:, None, None], q[None, :, None]
    # map mu with extra points near P = |q1-q2|: P from |q1-q2| to q1+q2, log-ish
    a, b = np.abs(q1-q2), q1+q2; t = (y+1)/2; P = a+(b-a)*t**2; dP = (b-a)*t*wy
    mu = np.clip((P*P-q1*q1-q2*q2)/(2*q1*q2), -1, 1); S = q1+q2
    I = V(q1, q2, mu)*(1-mu)*(2*C(P)/S**3+C2(P)/3/S)*P*dP*q1*q2
    return -12*np.pi**2*8*np.pi**2/(2*np.pi)**6*np.einsum('i,j,ijk->', w, w, I)

def Z_corr(Vk, corr, qmax=8., n=9, m=48):
    """correlated part of the fermion shift: 24 pi^2 (A - B)."""
    C, C1, C2 = corr; k, wk = logs(1e-3, qmax, n); q, wq = logs(1e-4, 200., 2*n); y, wy = leggauss(m)
    k_, q_ = k[:, None, None], q[None, :, None]
    a, b = np.abs(k_-q_), k_+q_; t = (y+1)/2; P = a+(b-a)*t**2; dP = (b-a)*t*wy
    kP = (P*P+k_*k_-q_*q_)/(2*k_*P); S = k_+q_
    I = Vk(k)[:, None, None]*(-C(P)/(2*q_*S*S)-kP*C1(P)/3/(2*q_*S))*P*dP*k_*q_
    return 24*np.pi**2*8*np.pi**2/(2*np.pi)**6*np.einsum('i,j,ijk->', wk, wq, I)

# X for a uniform or uncorrelated frame.  The pair carries momenta q and -q, so its two
# legs see D+- = k gamma (1 -+ v mu).  Write h+-, f+- for the cutoffs at D+-.  Then
#   same frame everywhere:  X = 1 + 2 int k dk <f'(D+) f'(D-)>            = 2/(1+v^2) here
#   independent frames:     X = 1 + int k w'^2 + 4 int k w <h'(D+) h'(D-)>,  w = <h+ h->
def X_same(eta): return 2/(1+np.tanh(eta)**2)
def X_indep(eta):
    v, g = np.tanh(eta), np.cosh(eta); m, W = leggauss(200); W = W/2; a = g*g*(1+(v*m)**2); b = g*g*(1-(v*m)**2)
    w = lambda k: (W*np.exp(-k*k*a)).sum(); w1 = lambda k: (W*np.exp(-k*k*a)*-2*k*a).sum()
    H = lambda k: (W*k*k*b*np.exp(-k*k*a)).sum()
    return 1+quad(lambda k: k*(w1(k)**2+4*w(k)*H(k)), 0, 9, limit=400)[0]
def Z_uniform():
    """uniform frame.  f tends to 1 at small k and only that matters (scalar mass 1 as regulator)."""
    def g(k):
        o = np.hypot(k, 1); S = k+o
        return k*k*(-1/(2*o*S*S)+k/3*(1/(2*o**3*S)+1/(2*o*o*S*S)))
    return 24*np.pi**2/(2*np.pi**2)*quad(g, 0, np.inf, limit=400)[0]
def Vk_small(k): return np.exp(-k*k)*k**4/3
def Vk_big(eta):
    ch, sh = np.cosh(eta), np.sinh(eta); z, w = leggauss(80); w = w/2; g = ch-sh*z
    return lambda k: np.array([(w*np.exp(-(x*g)**2)).sum()-(w*np.exp(-(x*g)**2/2)).sum()**2 for x in k])

if __name__ == '__main__':
    Z0 = Z_uniform(); print(f'uniform frame: X = {X_same(0):.4f}, Z = {Z0:.6f}, difference {X_same(0)-Z0:.4f}')
    e = .02; Yi = (X_indep(e)-2)/np.tanh(e)**2; Ys = (X_same(e)-2)/np.tanh(e)**2
    print(f'\nSMALL JITTER, coefficient of <v^2>.  independent frames {Yi:.4f}, one frame everywhere {Ys:.4f}')
    print('   l       scalar(Gauss c)  scalar(exp c)   fermion(Gauss) fermion(exp)')
    for l in (.01, .03, .1, .3, .5, .7, 1, 1.5, 2, 3, 5, 10):
        r = [Yi+X_corr(var_small, c(l)) for c in (gauss, expo)]+[Z_corr(Vk_small, c(l)) for c in (gauss, expo)]
        print(f'{l:6.2f} '+' '.join(f'{x:14.5f}' for x in r))
    print('\nLARGE JITTER, frames on a shell of rapidity eta, Gaussian c')
    ls = (.1, .3, 1, 2, 5); print('  eta   indep  '+' '.join(f' l={l:<6}' for l in ls)+'  same      then fermion Z on next line')
    for eta in (.5, 1, 2):
        V = var_big(eta); q = 7.
        print(f'{eta:5.2f} {X_indep(eta):7.3f} '+' '.join(f'{X_indep(eta)+X_corr(V, gauss(l), q, 7, 28):8.3f}' for l in ls)+f' {X_same(eta):7.3f}')
        print('              '+' '.join(f'{Z0+Z_corr(Vk_big(eta), gauss(l), q):8.3f}' for l in ls))
