"""F2 final referee. Own check of WALL.md table and numbers. No audit code used."""
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
# 1. symbolic: mu^2=0 solution, and what multiplies sin(theta)
r,n=sp.symbols('rho nu',positive=True)
R=(sp.sin(n*r)*sp.cosh(r)-n*sp.cos(n*r)*sp.sinh(r))/sp.sinh(r)**3
res=sp.diff(sp.sinh(r)**4*sp.diff(R,r),r)+(4+n**2)*sp.sinh(r)**4*R
print('ODE residual at mu2=0 (3 pts):',[sp.N(res.subs({r:a,n:b}),8,maxn=60) for a,b in((.7,1.3),(2.1,.6),(3,1.8))])
th=lambda x,v:v*x-np.arctan(v*np.tanh(x))
for x in(1.,2.,4.):
    v=1.4;print(' R sinh^3/sin(theta) at rho=%g: %.5f ; sqrt(cosh^2+nu^2 sinh^2)=%.5f'%(x,(np.sin(v*x)*np.cosh(x)-v*np.cos(v*x)*np.sinh(x))/np.sin(th(x,v)),np.hypot(np.cosh(x),v*np.sinh(x))))
# 2. thresholds by raw shooting (no closed form), Kinu zeros
def firstzero(v,mu2):
    f=lambda x,y:[y[1],-4/np.tanh(x)*y[1]-(4+v*v+mu2/np.sinh(x)**2)*y[0]]
    lam=(-3+np.sqrt(9-4*mu2))/2; e=1e-3
    ev=lambda x,y:y[0]; ev.terminal=True
    s=solve_ivp(f,(e,60),[1,lam/e-(4+v*v)*e/5],rtol=1e-10,atol=1e-13,events=ev)
    return s.t_events[0][0]
def xnu(v):
    K=lambda x:float(mp.re(mp.besselk(1j*v,x)))
    xs=np.exp(np.linspace(np.log(v+1),-9,900)); p=K(xs[0])
    for a,b in zip(xs,xs[1:]):
        q=K(b)
        if p*q<0:return brentq(K,b,a,xtol=1e-13)
        p=q
Lc=37e-6/2.998e8; HL=2.46e-31
print('  m2L2     nu    pi/nu  rho*(shoot) rho*(formula)  HLmax   x_nu   e-fold(s)  HLmax/HL  N_ball N_slab30')
for m2 in(-4.45275812,-5.95515,-6.251,-6.77359,-7.200):
    v=np.sqrt(-4-m2);a=firstzero(v,0.);b=brentq(lambda x:th(x,v)-np.pi,.5,40);x=xnu(v)
    rw=np.arcsinh(1/HL)
    print('%9.4f %.4f %.4f %10.5f %10.5f %10.4f %.5f %.2e %.1e %5d %5d'%(m2,v,np.pi/v,a,b,1/np.sinh(b),x,Lc/x,1/np.sinh(b)/HL,th(rw,v)//np.pi,(th(rw,v)-th(rw-30,v))//np.pi))
# 3. sign flip of lowest mu^2 around threshold: first zero for mu2=-+small brackets rho*
v=np.sqrt(3.2);print('nu^2=3.2: first zero at mu2=-1,0,+1:',[round(firstzero(v,m),4) for m in(-1,0,1)])
# 4. slab rate (flat wall): z^2*(K,I combination) vanishing at k and k e^D
print('slab rate / x_nu versus depth beyond pi/nu')
for m2 in(-4.45275812,-5.95515,-7.2):
    v=np.sqrt(-4-m2);x=xnu(v);out=[]
    for ex in(.02,.1,.3,.5,1,2):
        D=np.pi/v+ex
        # g''=(k^2 e^{2s}-v^2) g , s depth; g(0)=0=g(D)
        def end(k):
            s=solve_ivp(lambda s,y:[y[1],(k*k*np.exp(2*s)-v*v)*y[0]],(0,D),[0,1],rtol=1e-10,atol=1e-14);return s.y[0,-1]
        kk=np.linspace(1.03*x,1e-3*x,400);e=[end(k) for k in kk];i=next(i for i in range(399) if e[i]*e[i+1]<0);out.append((ex,round(brentq(end,kk[i+1],kk[i])/x,4)))
    print(m2,out)
# 5. numbers
l2L=8.7e-121;print('rho_w',np.arcsinh(1/HL),' eps=(HL)^2/2',HL**2/2,' B',24*np.pi**2/l2L)
for nm,s,j,v,c in(('p1',2.8768,-2.0459,1.398268,.163259),('p2',2.6615,-1.6701,1.665409,.170937)):
    C=np.hypot(j,(s+2*j)/v);N=1.08e31
    print(nm,'C/2=',C/2,' depth where C/2N e^{2s}=1:',.5*np.log(2*N/C),' eps shift ratio',c/N/(HL**2/2))
