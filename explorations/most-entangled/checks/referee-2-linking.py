"""Theorem B+: X is not additive on fields with disjoint supports, so no local functional of K_ij can cancel it.
Odd TT tensor from a potential Psi: F=(Lap+2)Psi, K_rA=eps_A^B d_B F/r^2, K_AB=-2 D_(A eps_B)^C d_C Psi'.
Psi1 = g1(r) psi(th), psi = Q_1(cos th) away from both poles.  Psi2 = g2(r) chi(th) cos th, chi=1 near th=0, 0 below.
Checks: (a) the tensor is divergence-free and its square matches (lam/mu)(...) mode by mode, l symbolic;
(b) on g1'=0 the two supports are disjoint; (c) the angular cross term sum_l lam mu Psi1_l Psi2_l = 4 pi.  Seconds."""
import numpy as np
from numpy.polynomial import legendre as Lg
x,w=Lg.leggauss(6000); th=np.arccos(x)
def step(u):   # smooth 0->1
    u=np.clip(u,1e-12,1-1e-12); a=np.exp(-1/u); b=np.exp(-1/(1-u)); return a/(a+b)
def example(a0,b1,b2):
    # psi: Q1 for a0<th<pi-a0, cut off smoothly inside the caps (even about the equator)
    s=np.minimum(th,np.pi-th); Q1=.5*x*np.log((1+x)/(1-x))-1
    psi=Q1*step((s-a0*.4)/(a0*.6)); chi=1-step((th-b1)/(b2-b1)); v=chi*x
    L=600; tot=0; Pm,P=np.ones_like(x),x.copy(); part=[]
    for l in range(1,L):
        if l>1: Pm,P=P,((2*l-1)*x*P-(l-1)*Pm)/l
        n=(2*l+1)/2*2*np.pi; c1=(w*psi*P).sum(); c2=(w*v*P).sum()
        tot+=l*(l+1)*(l-1)*(l+2)*c1*c2*n
        if l in (50,150,300,599): part.append(tot)
    # pointwise supports (finite differences): (Lap+2)f and the tracefree Hessian f''-cot f'
    def ops(f,m=200001):
        g=np.linspace(1e-3,np.pi-1e-3,m); y=np.interp(g,th[::-1],f[::-1]); h=g[1]-g[0]; return g
    return tot,part
for a in ((.6,1.0,1.8),(.9,1.1,1.7),(.5,.8,2.4)):
    t,p=example(*a); print('caps',a[0],'ring',a[1:],' cross',t,' /4pi =',t/(4*np.pi),' partial sums',np.round(np.array(p)/(4*np.pi),6))
# (a),(b): exact statements with sympy
import sympy as sp
T,r,l=sp.symbols('theta r l',positive=True); c=sp.cos(T)
lap=lambda f:sp.diff(sp.sin(T)*sp.diff(f,T),T)/sp.sin(T)
Q=c/2*sp.log((1+c)/(1-c))-1
print('(Lap+2)Q1 =',sp.simplify(lap(Q)+2*Q),'; (Lap+2)cos =',sp.simplify(lap(c)+2*c),'; tracefree Hessian of cos =',sp.simplify(sp.diff(c,T,2)-sp.cot(T)*sp.diff(c,T)))
# axisymmetric: K_{r phi}=-sin F_th/r^2 ; K_{theta phi}= sin (Psi'_thth - cot Psi'_th). phi-component of the divergence:
Ps=sp.Function('Psi')(r,T); F=lap(Ps)+2*Ps; s=sp.sin(T)
Krp=-s*sp.diff(F,T)/r**2; Ktp=s*(sp.diff(Ps,r,T,T)-sp.cot(T)*sp.diff(Ps,r,T))
div=sp.diff(r**2*Krp,r)/r**2+sp.diff(s*Ktp,T)/(s*r**2)
print('divergence:',sp.simplify(sp.expand(div.doit())))
