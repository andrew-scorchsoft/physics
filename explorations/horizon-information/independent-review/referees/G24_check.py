"""Referee checks for Gravity 24 (independent of the authors' scripts). H=1 throughout."""
import numpy as np, sympy as sp
from scipy.optimize import linprog
from scipy.integrate import solve_ivp, quad
rng=np.random.default_rng(1)
# Complete solution set of Hess R=-R h on dS2: R=V.Y. Decide by LP over ALL V whether a
# whole comoving rectangle can be strictly trapped, in each FLRW slicing k=0,+1,-1.
def Y(k,T,X):
    if k==0:
        e=np.exp(T); return np.array([np.sinh(T)-e*X*X/2+e*X*X, np.cosh(T)-e*X*X/2, e*X])
    if k==1: return np.array([np.sinh(T),np.cosh(T)*np.cos(X),np.cosh(T)*np.sin(X)])
    return np.array([np.sinh(T)*np.cosh(X),np.sinh(T)*np.sinh(X),np.cosh(T)])
def dY(k,T,X,h=1e-5):
    a={0:np.exp,1:np.cosh,-1:np.sinh}[k](T)
    return (Y(k,T+h,X)-Y(k,T-h,X))/(2*h),(Y(k,T,X+h)-Y(k,T,X-h))/(2*h*a)
def margin(k,Ti,Tf,L,n=13,x0=.3):
    A=[]
    for T in np.linspace(Ti,Tf,5):
        for X in x0+np.linspace(-L/2,L/2,n):
            y=Y(k,T,X); t,s=dY(k,T,X)
            sc=max(1,np.abs(y).max())
            for row in (-y,t+s,t-s): A.append(np.r_[row/sc,1])   # R>=m, R_T+-R_s<=-m
    r=linprog([0,0,0,-1],A_ub=np.array(A),b_ub=np.zeros(len(A)),bounds=[(-1,1)]*3+[(None,1)],method='highs')
    return -r.fun
def width(k,Ti,Tf):
    a={0:np.exp,1:np.cosh,-1:np.sinh}[k](Tf); lo,hi=1e-3,(2*np.pi if k==1 else 40/a)
    for _ in range(40):
        m=(lo+hi)/2
        if margin(k,Ti,Tf,m)>1e-9: lo=m
        else: hi=m
    return a*lo
print("k Tf  LP width   formula")
for Tf in (.2,.7,1.5):
    f={0:2.,1:2*np.cosh(Tf)*np.arcsin(1/np.cosh(Tf)),-1:2*np.sinh(Tf)*np.arcsinh(1/np.sinh(Tf))}
    for k in (0,1,-1): print(k,Tf,round(width(k,.5*Tf,Tf),4),round(f[k],4))
# Milne reference a=T,k=-1: R=g-T cosh(X) (linear), trapped on ANY width for g large
T,X,g,b=sp.symbols('T X g b',positive=True); R=g-T*sp.cosh(X)
H=1/T
nn=sp.diff(R,T,2); ns=(sp.diff(R,T,X)-H*sp.diff(R,X))/T; ss=(sp.diff(R,X,2)-T*sp.diff(R,T))/T**2
print("Milne Hessian (should vanish):",[sp.simplify(q) for q in (nn,ns,ss)],
      " |grad R|^2 =",sp.simplify(-sp.diff(R,T)**2+(sp.diff(R,X)/T)**2))
# single-slice finite-error width: P''=-(1-e)P-|P'| extremal, width=2*int du/(u^2+u+1-e)
for e in (0,.1,.3): print("one-slice M_ss-only width bound, e=",e,2*quad(lambda u:1/(u*u+u+1-e),0,np.inf)[0])
# static-slice width of the same patch: int dr/sqrt(1-r^2) over (-1,1)=pi
print("static-slice width",quad(lambda r:1/np.sqrt(1-r*r),-1,1)[0])
# Completion: integrate q with the paper's slope, C=0 and 1/2; tail against Reissner-Nordstrom
def chi(s):
    if s<=0:return 0.
    if s>=1:return 1.
    u=np.exp(-1/s);v=np.exp(-1/(1-s));return u/(u+v)
def complete(q0,slope,Rb,f0,d):
    F=lambda r,y:[ ((1-chi((r-Rb)/d))*slope(r)-2*chi((r-Rb)/d))*y[0]/r, 1-y[0]]
    return solve_ivp(F,[Rb,4000],[q0,Rb*f0],rtol=1e-10,atol=1e-12,dense_output=True,max_step=1.,first_step=d/200)
for name,q0,sl,Rb,f0 in [("C=0",1+3*4,lambda r:6*r*r/(1+3*r*r),2.,-4.),("C=.5",.5+12,lambda r:6*r*r/(.5+3*r*r),2.,-3.5),
      ("weak d=.5,al=1/32",1-1/1024,lambda r:(6*r*r-4*.5*r)/(1-1/1024+.25-2*r+3*r*r),.5,1/1024)]:
    s=complete(q0,sl,Rb,f0,.02); r=np.r_[np.linspace(Rb,60,60001),4000.]; q,Rf=s.sol(r)
    k=np.where(np.diff(np.sign(Rf)))[0]
    Q2=q[-1]*r[-1]**2; M=(r[-1]-Rf[-1]+Q2/r[-1])/2; f=1-2*M/r+Q2/r**2
    tail=r>Rb+.02
    print(name,"outer zeros",len(k),r[k],"M=%.4f Q2=%.4f Q2/M2=%.4f"%(M,Q2,Q2/M**2),"max|f-f_RN| on tail %.1e"%np.abs(Rf/r-f)[tail].max())
