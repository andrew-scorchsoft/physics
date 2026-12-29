"""Hostile-referee checks for R-FLOOR.md. Independent of r_floor_*.py. Units G=c=M=a=mu=1."""
import numpy as np, sympy as sp
from scipy.optimize import minimize
# ---- 1. Einstein's exchange with conservation solved -----------------------------------------
w,r,t,p=sp.symbols('w rho tau p'); s1,s2=sp.symbols('s1 s2')
T=sp.Matrix([[r,w*r,p,0],[w*r,w**2*r,w*p,0],[p,w*p,t+s1,s2],[0,0,s2,t-s1]])   # k along 1, T^{mu nu}
eta=sp.diag(-1,1,1,1); Tl=eta*T*eta
X=sp.simplify((sum(T[i,j]*Tl[i,j] for i in range(4) for j in range(4))-(eta*T).trace()**2/2)/(1-w**2))
print('X =',sp.collect(sp.expand(sp.simplify(X-(2*s1**2+2*s2**2)/(1-w**2))),[r,t,p]),'+ sigma^2/(1-w^2)')
# ---- 2. K by time integral --------------------------------------------------------------------
def orbit(e,n=4096):
    E=2*np.pi*np.arange(n)/n; R=1-e*np.cos(E); wt=R/n
    n_=np.array([(np.cos(E)-e)/R,np.sqrt(1-e*e)*np.sin(E)/R]); v=np.array([-np.sin(E),np.sqrt(1-e*e)*np.cos(E)])/R
    def ddt(f): F=np.fft.fft(f); k=np.fft.fftfreq(n,1/n); return np.real(np.fft.ifft(1j*k*F))/R
    return R,wt,n_,v,ddt
def terms(e):
    R,wt,n_,v,d=orbit(e); B=1/R; I=np.eye(3)
    def mat(a,b): 
        m=np.zeros((3,3,len(R)));m[0,0]=a[0]*b[0];m[1,1]=a[1]*b[1];m[0,1]=m[1,0]=a[0]*b[1];return m
    def D(m): return np.array([[d(m[i,j]) for j in range(3)] for i in range(3)])
    iso=lambda f: np.array([[f*(i==j) for j in range(3)] for i in range(3)])
    vv,nn=mat(v,v),mat(n_,n_)*B; b=[D(iso((v**2).sum(0))),D(vv),D(iso(B)),D(nn)]
    # angle average of (k.M.k)(k.N.k) = (trM trN + 2 M:N)/15
    ip=lambda M,N: ((np.einsum('iit,jjt->t',M,N)+2*np.einsum('ijt,ijt->t',M,N))/15*wt).sum()
    G=np.array([[ip(x,y) for y in b] for x in b]); C=D(vv-nn); Q=C-iso(np.einsum('iit->t',C)/3)
    ten=2/5*(np.einsum('ijt,ijt->t',Q,Q)*wt).sum(); return G,ten
def Kmin(e,g2=None,free=True):
    G,ten=terms(e)
    # c.J=.5v^2+g2 vk^2+g3 B+g4 B nk^2 ; static-body condition fixes g3
    f=lambda g2,g4: (lambda c:2*c@G@c/ten)(np.array([.5,g2,-(.5+g2/3+g4/3),g4]))
    if not free: return min((f(x,-x),x) for x in np.linspace(-1,1,20001)) if g2 is None else (f(g2,-g2),g2)
    if g2 is None: s=minimize(lambda x:f(*x),[0,0],tol=1e-14); return s.fun,s.x
    s=minimize(lambda x:f(g2,x[0]),[0],tol=1e-14); return s.fun,s.x
for nm,e in (('J0737',.0877770),('B1913',.6171340)):
    Kt=5/64*(e**2+e**4/4)/(1+73/24*e**2+37/96*e**4)
    print(nm,'K_trace closed %.4e; conserved(g2=0) %.4e; conserved min'%(Kt,Kmin(e,0.,False)[0]),Kmin(e,None,False),'; all free',Kmin(e))
    print('   K at fixed longitudinal coupling g2 (free / conserved binding):',[(g,'%.3g'%Kmin(e,g)[0],'%.3g'%Kmin(e,g,False)[0]) for g in (-.75,-.25,.25,.5)])
    print('   without assumption 5, coupling .5v^2 - B: ', '%.1e'%(lambda c,G:2*c@G@c/G[1])(np.array([.5,0,-1,0]),terms(e)[0]) if 0 else '%.1e'%(2*np.array([.5,0,-1,0])@terms(e)[0]@np.array([.5,0,-1,0])/terms(e)[1]))
# ---- 3. trace-coupled carrier of speed u: total helicity-0 excess ------------------------------
def tracewave(e,u):
    G,ten=terms(e); y=1/u; c=np.array([1,y*y,-1,-y*y]); return .5*y*c@G@c/ten
for u in (1,2,3,4,5,6): print('u',u,'excess J0737 %.3e B1913 %.3e circular %.3e  1/(6u^5)=%.3e'%(tracewave(.087777,u),tracewave(.617134,u),tracewave(1e-6,u),1/(6*u**5)))
# ---- 4. omega^2 rho^2 term -> alpha_2 for: settled scalar(s)+symmetric momentum field ------------
# momentum energy a*E_ij^2+b*E_ii^2 with i k_i E_ij=T0j, E_ij symmetric
rng=np.random.default_rng(1); worst=9
for _ in range(20000):
    a=1.; b=10**rng.uniform(-4,5) if rng.random()<.7 else -rng.uniform(0,1/3)
    x=-b/(a+2*b); C=(1+2*x*x)+b*(1+2*x)**2
    W=rng.dirichlet(np.ones(4)); u=10**rng.uniform(-.5,3,4); q=(W/u**2).sum(); ub=(W*u).sum()
    a2=2*(q/2+1-C+.5); worst=min(worst,a2-q); assert a2>=1/ub**2-1e-9
print('alpha2-<u^-2> least over random media: %.2e'%worst)
# ---- 5. masses without periastron advance (J0737) -----------------------------------------------
T0=4.925490947e-6; mA,mB=1.338185,1.248868; Pb=.10225156*86400;n=2*np.pi/Pb;e=.087777
pk=lambda mA,mB:np.array([np.log(3*(T0*n*(mA+mB))**(2/3)),  # omdot 1PN
   np.log(mB*(mA+2*mB)*(mA+mB)**(-4/3)), np.log(mB*(mA+mB)**(-2/3)), np.log(mA/mB)])  # gammaE, 1/s, R
Pd=lambda mA,mB:np.log(mA*mB*(mA+mB)**(-1/3))
h=1e-5; J=np.array([(pk(mA+h,mB)-pk(mA-h,mB))/(2*h),(pk(mA,mB+h)-pk(mA,mB-h))/(2*h)]).T
g=np.array([(Pd(mA+h,mB)-Pd(mA-h,mB)),(Pd(mA,mB+h)-Pd(mA,mB-h))])/(2*h)
sig=np.array([7e-7,2.4e-4,1e-5,1e-3])
for nm,idx in (('omdot+s',[0,2]),('gammaE+s',[1,2]),('R+s',[3,2]),('gammaE+s+R',[1,2,3])):
    A=J[idx]/sig[idx][:,None]; print(nm,'-> 1-sigma relative error in predicted decay %.1e'%np.sqrt(g@np.linalg.inv(A.T@A)@g))
print('d ln Pdot/d ln omdot at fixed s: %.2f'%(g@np.linalg.solve(J[[0,2]],[1,0])))
M=(mA+mB); print('v^2/c^2=(n GM)^(2/3) = %.2e'%(T0*n*M)**(2/3))
