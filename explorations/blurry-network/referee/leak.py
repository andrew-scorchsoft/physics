"""Referee checks of L1, L2. Own derivation: Pi ~ int d^4k (k1.k2)/(k1^2 k2^2) f_u(k1) f_u'(k2), k1,2 = k +/- p/2.
Symbolic second p-derivatives; energy contour k0 = x(1 + i a/sqrt(1+(a x/b)^2)), which passes the light cone on the
Feynman side but stays within b of the real axis, so no singularity of the cutoff is crossed.
Normalised by the one-frame Gaussian case (Collins' formula: X = 2)."""
import numpy as np, sympy as sp
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
k=sp.symbols('k0:4'); p=sp.symbols('p0:4'); S,C,S2,C2=sp.symbols('S C S2 C2')
dot=lambda a,b: a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]
k1=[a+b/2 for a,b in zip(k,p)]; k2=[a-b/2 for a,b in zip(k,p)]
q=lambda v,c,s:(c*v[0]-s*v[3])**2-dot(v,v)
prof={'gauss':(lambda x:1,1),'power':(lambda x:(1+x)**-4,0),'mix':(lambda x:1+x,1)}   # (prefactor, exponential?)
def build(kd):
    pre,ex=prof[kd]; q1,q2=q(k1,C,S),q(k2,C2,S2)
    F=dot(k1,k2)/dot(k1,k1)/dot(k2,k2)*pre(q1)*pre(q2); e=sp.expand(-(q1+q2)*ex)
    z={y:0 for y in p}
    d=[(sp.diff(F,x,2)+2*sp.diff(F,x)*sp.diff(e,x)+F*(sp.diff(e,x)**2+sp.diff(e,x,2))).subs(z) for x in p]
    return sp.lambdify((k,S,C,S2,C2),d+[e.subs(z)],'numpy',cse=True)
fn={n:build(n) for n in prof}
h,wh=leggauss(16)
def X(kd,r1,r2,a=.5,bs=.5,nc=32,top=3.4,seg=26):
    g,w=leggauss(nc); sm=max(abs(np.sinh(r1)),abs(np.sinh(r2))); b=bs/sm if sm>0 else 1e9
    # angle nodes crowd round the light cone chi = +-pi/4
    e=np.concatenate([[0],np.geomspace(1e-3,np.pi/4,9)]); y=np.unique(np.round(np.concatenate([s*np.pi/4+t*e for s in(1,-1) for t in(1,-1)]),12))
    chi=np.concatenate([(v-u)/2*h+(u+v)/2 for u,v in zip(y,y[1:])]); wc=np.concatenate([(v-u)/2*wh for u,v in zip(y,y[1:])])
    ts=np.linspace(-9,top,seg+1); out=0
    for u,v in zip(ts,ts[1:]):
        t=(v-u)/2*h+(u+v)/2; rho=np.exp(t); wr=(v-u)/2*wh
        R,Q,c=np.meshgrid(rho,chi,g,indexing='ij'); W=wr[:,None,None]*wc[:,None]*w[None]
        x=R*np.sin(Q); m=R*np.cos(Q); s=np.sqrt(1-c**2)/2**.5; n=1+(a*x/b)**2
        k0=x*(1+1j*a/np.sqrt(n)); J=1+1j*a/n**1.5
        *d,ex=fn[kd]((k0,m*s,m*s,m*c),np.sinh(r1),np.cosh(r1),np.sinh(r2),np.cosh(r2))
        B=R**4*np.cos(Q)**2*J*W*np.exp(ex); out=out+np.array([(v_*B).sum() for v_ in d])
    return out[0]+out[1:].sum()/3
if __name__=='__main__':
    # The massless log term leaves an offset that depends on the contour but not on the cutoff or frame. So use
    # differences: X = 2 + K (Y - Y_gauss,rest). K comes from the 'mix' cutoff at rest; 'power' at rest is then a test.
    df={'gauss':lambda x:-2*x*np.exp(-x*x),'power':lambda x:-8*x/(1+x*x)**5,'mix':lambda x:-2*x**3*np.exp(-x*x)}
    col={n:1+2*quad(lambda x:x*df[n](x)**2,0,np.inf)[0] for n in df}; cons=[dict(a=.5,bs=.5),dict(a=.3,bs=.35)]; cal=[]
    for c in cons:
        Y={n:X(n,0,0,**c) for n in fn}; K=(col['mix']-2)/(Y['mix']-Y['gauss']); cal.append((K,Y['gauss']))
        print('contour',c,' K =',np.round(K,5),' power at rest: loop',np.round(2+K*(Y['power']-Y['gauss']),5),' Collins formula',round(col['power'],5))
    print('L2: legs at +r and -r, two contours')
    for n in fn:
        for r in (.05,.2,.5,1.):
            v=[2+K*(X(n,r,-r,**c)-Y0) for c,(K,Y0) in zip(cons,cal)]; print('  %-6s r=%.2f'%(n,r),np.round(v,4),' at rest',round(col[n],4),flush=True)
    s2=sp.Rational(3,8)/sp.Rational(-1,2)      # linear pieces of int sinh^4 = sinh4R/32-sinh2R/4+3R/8 and int sinh^2 = (sinh2R-2R)/4
    print('L1 full boost average, growing pieces dropped: <sinh^2> =',s2,' factor =',1+sp.Rational(4,3)*s2)
    z=sp.symbols('z',real=True)
    print('L1 fermion one-loop speed shift (scalar leg uncut), energy integral:',sp.integrate((z**2-sp.Rational(1,3))/(z**2+1)**3,(z,-sp.oo,sp.oo)))
