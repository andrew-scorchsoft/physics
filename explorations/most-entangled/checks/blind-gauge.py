# Gauge test: B[h] = -4G*Q = (1/2)int N F2 + A2 - (2/R)V2 for metric data h = h_phys + L_xi delta, exact rational polynomials.
# Expect B[h+L_xi] = B[h] + (1/2)(L-2) xi_r(R)^2  (edge moved off the stationary place), no dependence on xi in the interior.
import sys, importlib; sys.dont_write_bytecode=True
globals().update({k:v for k,v in vars(importlib.import_module('blind-metric')).items() if not k.startswith('__')})
import random
random.seed(3)
Rv=sp.Integer(1); N=(1-r**2)/2
def B(l,comps):
    c1,F2,V2,A2=quad(l,comps)
    I=sp.integrate(sp.expand(sp.simplify((N*F2/2-2*V2)*r**2)),(r,0,1))
    return sp.simplify(c1),sp.nsimplify(sp.simplify(I+(A2*r**2).subs(r,1)))
def rp(p): return sum(sp.Rational(random.randint(-4,4),random.randint(1,3))*r**(p+k) for k in range(3))
def gauge(l,xr,xe,xm):  # (ge13) of 1908.01800
    L=l*(l+1); la=(l-1)*(l+2); s=sp.sqrt; d=lambda f: sp.diff(f,r)
    return dict(l0=2*d(xr),t0=2*s(2)/r*xr-s(2*L)/r*xe,e1=s(2*L)/r*xr+s(2)*d(xe)-s(2)/r*xe,e2=s(2*la)/r*xe,
                m1=s(2)*d(xm)-s(2)/r*xm,m2=s(2*la)/r*xm)
for l in map(int,sys.argv[1:] or ['2']):   # l=2 about 3 minutes, l=3 about 8
    L=l*(l+1); la=(l-1)*(l+2)
    f=rp(l+1); g=rp(l)
    phi=f                                     # phi_II = gamma r h  -> comps
    ph=dict(e1=-phi/sp.sqrt(la)/r,e2=phi/r,l0=-sp.sqrt(sp.Rational(L,2))/sp.sqrt(la)*phi/r)
    pm=dict(m1=g)
    c0,Be=B(l,ph); c0m,Bm=B(l,pm)
    Kpe=sp.integrate(sp.expand(N*(sp.diff(phi,r)**2+L*phi**2/r**2)),(r,0,1))/8
    Kpm=sp.integrate(sp.expand(N*la*g**2),(r,0,1))/8
    print('l',l,'constraint',c0,c0m,' B_e+4G K_e =',sp.simplify(Be+Kpe),' B_m+4G K_m =',sp.simplify(Bm+Kpm))
    for t in range(2):
        xr,xe,xm=rp(l-1),rp(l-1),rp(l)
        gg=gauge(l,xr,xe,xm)
        he={k:ph.get(k,0)+gg[k] for k in ('l0','t0','e1','e2')}; hm={k:pm.get(k,0)+gg[k] for k in ('m1','m2')}
        c,Bg=B(l,he); cm,Bgm=B(l,hm)
        print('   gauge',t,'constraint',c,cm,' B-B0 (e)=',sp.simplify(Bg-Be),' predicted',sp.Rational(L-2,2)*xr.subs(r,1)**2,' (m)',sp.simplify(Bgm-Bm))
