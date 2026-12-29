"""1. Least average delay (G23 Prop. 3 / eq. 5.9e-22 s) by a separate convex optimisation. 2. Pulsar limit.
3. Shape and size of the light. 4. Size of Theorem 1(a) at Einstein strength. 5. constraint: which record parts can be noisy."""
import numpy as np
from scipy.optimize import minimize
from light import GeV,hbarc,hbar,gruber,H0,Om
c=2.99792458e8
for L in (40e-6,52e-6):
    m0=hbarc/L; C=GeV*(m0**4/2)*.5*4*np.pi/(2*np.pi)**4        # pair rate per dE  = C*E*f(E)  (E>>m0)
    w=np.geomspace(1e5,1e10,110); lw=np.gradient(w); e=np.geomspace(3e3,1e9,140)   # above 100 MeV use the fit's tail (generous)
    z=np.linspace(0,1,21); dz=np.gradient(z); dz[[0,-1]]/=2
    # photons flat in energy up to E: source(x)=int_{E>x} 2 C f dE ;  I(e)= c/4pi int dz/H src(e(1+z))/(1+z)^3
    A=np.zeros((len(e),len(w)))
    for q,d in zip(z,dz): A+=d/(1+q)**3/(H0*np.sqrt(Om*(1+q)**3+1-Om))*(w[None,:]>e[:,None]*(1+q))
    low=np.array([sum(d/(1+q)**3/(H0*np.sqrt(Om*(1+q)**3+1-Om))*max(0,1e5-x*(1+q)) for q,d in zip(z,dz)) for x in e])
    pre=c/(4*np.pi)*2*C/hbarc**3/hbar*1e-4*e**2/gruber(e)
    A=A*lw[None,:]*pre[:,None]; b=1-.5*low*pre               # f=1/2 below 100 keV costs no delay
    # maximise sum lw/w^2 sqrt(2f), 0<=f<=1/2, A f<=b.  dual ascent by SLSQP in y=sqrt(2f)
    wt=lw/w**2; s=1/wt.sum()
    obj=lambda y:-(wt*y).sum()*s; jac=lambda y:-wt*s
    con={'type':'ineq','fun':lambda y:b-A@(y*y/2),'jac':lambda y:-A*y[None,:]}
    y0=np.minimum(1,(2e5/w)**2)*.3
    r=minimize(obj,y0,jac=jac,constraints=[con],bounds=[(0,1)]*len(w),method='SLSQP',options=dict(maxiter=500,ftol=1e-12))
    Td=2/np.pi*((wt*(1-r.x)).sum()+1/w[-1])*hbar
    print("L=%.0f um: least delay %.2e s (paper: 5.9e-22 at 40, 4.4e-22 at 52)"%(L*1e6,Td), r.success)
G=6.674e-11; M=1.33*1.989e30; rho=M/(4/3*np.pi*14e3**3); P=8834.5; Pdot=1.248e-12
print("pulsar: rho=%.2e, T_d < %.1e s"%(rho,1.3e-4*Pdot/(3*P*4*np.pi*G/3*rho)))
m0=hbarc/52e-6
for E in (.71e6,1e9):
    u=GeV*m0**4*E**3/(6*(2*np.pi)**3)/hbarc**3/hbar/H0; print("energy made per Hubble time, cut at %.1e eV: %.1e of critical density"%(E,u/4.8e9))
print("cut at which it equals the critical density: %.2f GeV"%((4.8e9/(GeV*m0**4/(6*(2*np.pi)**3)/hbarc**3/hbar/H0))**(1/3)/1e9))
# 4. Theorem 1(a): response r ~ G/l^2 for a pair cell of size and duration l; N ~ r^2 (T/l)^3 / l^3 (order one factors dropped)
l=52e-6; lp=1.616e-35; T=4.35e17*c; r=(lp/l)**2
print("Theorem 1(a) at Einstein strength: r~%.0e, floor over the age of the universe ~%.0e per m^3"%(r,r*r*(T/l)**3/l**3))
# 5. conserved noise xi with P^mu xi_mn=0 that also keeps the constraints of one slicing noise-free (xi_mn n^n=0)
def dim(om,k,n_free):
    g=np.diag([-1,1,1,1.]); P=np.array([-om,0,0,k]); idx=[(a,b) for a in range(4) for b in range(a,4)]
    rows=[]
    def add(v):          # v^m xi_mn = 0
        for nn in range(4):
            r=np.zeros(10)
            for i,(a,b) in enumerate(idx):
                if b==nn: r[i]+=v[a]
                if a==nn and a!=b: r[i]+=v[b]
            rows.append(r)
    add(g@P)
    if n_free: add(np.array([1,0,0,0.]))
    return 10-np.linalg.matrix_rank(np.array(rows),tol=1e-9)
print("noise components allowed at timelike P (k!=0): conserved only",dim(2.,1.,0),"; and constraints of one frame exact",dim(2.,1.,1))
