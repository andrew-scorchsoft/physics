"""Independent hostile checks of DUAL-ORDINARY, plus strict axion-strip seed."""
import numpy as np
import sympy as sy
import math
import mpmath as mp

# Old Gaussian complex strip: R/(c^2 y)=1+a^2-h^2+2iah.
# Re(R^2) may become negative for h>1/sqrt(2), at a^2=3h^2-1.
a2,h=sy.symbols('a2 h', real=True)
p=(1+a2-h*h)**2-4*h*h*a2
assert sy.expand(p.subs(a2,3*h*h-1)-4*h*h*(1-2*h*h))==0
assert p.subs({h:sy.Rational(4,5),a2:sy.Rational(23,25)}) < 0
# Exact Re(1+d)^2 lower bound |d|<=1/8:
# Re(1+d)^2=1+2a+2a²-|d|², monotone in a on [-1/8,1/8].
assert 1-2*sy.Rational(1,8)+sy.Rational(1,8)**2==sy.Rational(49,64)
assert sy.Rational(49,64)>sy.Rational(3,4)

# New seed satisfies exactly the same local Laplacian source identity.
t=sy.symbols('t',positive=True)
U=sy.log(1+1/t)*sy.exp(-t*t)/t
f=t**(-sy.Rational(1,2))*sy.exp(-U)
assert sy.simplify(t*t*sy.diff(f,t,2)-sy.Rational(3,4)*f-f*(t*sy.diff(U,t)+t*t*(sy.diff(U,t)**2-sy.diff(U,t,2))))==0
print('Old complex-strip limitation, local complex estimate and alternate seed operator: exact.')

def alt_seed(R):
    return np.sqrt(R)*np.exp(-R*np.log1p(R)*np.exp(-1/R**2))

def alt_orbit(x,y,cmax=9,dmax=40):
    z=np.asarray(x,dtype=complex)
    out=np.zeros_like(z)
    for c in range(1,cmax+1):
        for d in range(-dmax,dmax+1):
            if math.gcd(c,d)!=1:continue
            R=c*c*y+(c*z+d)**2/y
            out+=alt_seed(R)
    return out

# Compare direct Fourier integral to its contour shift OUTSIDE the
# old proof's |Im x|<y/sqrt(2) domain, inside the alternate's analytic strip.
for y in (1.2,2.7,5.7):
    x=np.arange(1024)/1024
    direct=alt_orbit(x,y)
    shifted=alt_orbit(x-0.8j*y,y)
    far=alt_orbit(x-0.8j*y,y,cmax=13,dmax=58)
    assert np.max(np.abs(far-shifted))<1e-12*max(1,np.max(np.abs(far)))
    assert np.max(np.abs(alt_orbit(x+1-0.8j*y,y)-shifted))<1e-12*max(1,np.max(np.abs(shifted)))
    for k in (0,1,2,3):
        b=np.mean(direct*np.exp(-2j*np.pi*k*x))
        c=np.mean(shifted*np.exp(-2j*np.pi*k*(x-0.8j*y)))
        assert abs(b-c)<max(2e-13,2e-9*abs(b)),(y,k,b,c)
        if abs(b)>1e-10:assert abs(c/b-1)<1e-5
    print(f'Alternate seed direct Fourier and complex-axion contour y={y:g}: pass.')

# Mellin check of the original seed. Split off the exactly integrated
# asymptotic power before numerical quadrature at the pole.
mp.mp.dps=50
def mellin(w):
    def safe_seed(z):
        # z=log(t); never evaluate t^2 if enormous.
        if z>5:return mp.exp(-z/2)
        return mp.exp(-z/2-mp.exp(-2*z-mp.exp(2*z)))
    low=mp.quad(lambda z:safe_seed(z)*mp.exp(w*z),[-6,-2,0])
    high=mp.quad(lambda z:(safe_seed(z)-mp.exp(-z/2))*mp.exp(w*z),[0,1,2,5])
    return 1/(mp.mpf('.5')-w)+low+high
for eps in (mp.mpf('.01'),mp.mpf('.001'),mp.mpf('.0001')):
    s=mp.mpf('1.5')-eps
    phi=mp.sqrt(mp.pi)*mp.gamma(s-mp.mpf('.5'))*mp.zeta(2*s-1)/(mp.gamma(s)*mp.zeta(2*s))
    T=mellin(s-1)+phi*mellin(-s)
    assert abs(eps*T-1)<3*eps
    print('Original continuous-Eisenstein transform residue check:',mp.nstr(eps*T,18))
print('All independent modular diagnostics pass.')
