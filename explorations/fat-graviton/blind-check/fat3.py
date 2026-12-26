"""Torque for F = -G M M/r^2 [1-exp(-(c r/L)^3)], c=.914, a=L/c.
Deviation potential (in units where Newton = 1/r):  dV = -Int_r^inf e^{-(r'/a)^3}/r'^2 dr' = -(1/a) v(r/a),
 v(x) = e^{-x^3}/x - Gamma(2/3,x^3).   In-plane Hankel transform done numerically:
 H(k,z)=Int rho drho J0(k rho) dV(sqrt(rho^2+z^2)); torque = sum W(k) Int dz dz' H(k,s+z+z')  (Newton: H=e^{-kz}/k)."""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'wrong-shape'))
from fitlib import *
from scipy.special import j0,gammaincc,gamma
C0=.914
def v(x): return np.exp(-x**3)/x-gamma(2/3)*gammaincc(2/3,x**3)
def quad(edges,n):
    x,w=np.polynomial.legendre.leggauss(n); e=np.asarray(edges); h=np.diff(e)/2
    return ((e[:-1]+h)[:,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
XM=3.6   # e^{-46}
RQ,RW=quad(np.r_[0,np.geomspace(.02,XM,70)],16) # rho/a nodes, graded to the origin
def kernel(L,g,s=SG,nu=4):
    """(ns,nk): double z-integral of H incl. thin missing-glue layers; 0 where s > XM a"""
    a=L/C0; tp,ta=g['tp'],g['ta']
    u,w=quad([0,min(tp,ta),max(tp,ta),tp+ta],nu)
    w=w*np.minimum.reduce([u,np.full_like(u,min(tp,ta)),tp+ta-u])
    _,_,lay=P.weights(120 if g is GEO[120] else 18,EPS[1])
    if g['dp'] or g['da']:
        u1,w1=quad([0,ta],8);u2,w2=quad([0,tp],8); u=np.r_[u,u1,u2]; w=np.r_[w,w1*lay[0]*g['dp'],w2*lay[1]*g['da']]
    n=int((s<XM*a).sum()); out=np.zeros((len(s),len(KC)))
    if n==0: return out
    J=j0(np.outer(KC*a,RQ))*(RQ*RW)              # nk x nrho
    for i in range(0,n,40):
        z=(s[i:min(i+40,n),None]+u)/a; zz=z.ravel(); zz=np.minimum(zz,XM+1)
        f=v(np.sqrt(RQ[:,None]**2+zz**2)); H=-a*(J@f)   # a^2 * (1/a)
        out[i:i+z.shape[0]]=(H.reshape(len(KC),*z.shape)@w).T
    return out
def fat3_torque(m,s,L,eps=0.):
    g=GEO[120 if m==120 else 18]; W,_,_=P.weights(m,eps); return kernel(L,g,np.atleast_1d(s))@W
class Tab3(Tab):
    def __init__(self,L):
        K={120:kernel(L,GEO[120]),18:kernel(L,GEO[18])}; self.sp=[]
        for m in M:
            k=K[120 if m==120 else 18]; q=[]
            for e in EPS:
                W,_,_=P.weights(m,e); q.append([k@W,k@(W*KC**2)/4])
            self.sp.append(CubicSpline(np.log(SG),np.moveaxis(np.array(q),2,0)))
class NumTab(Tab): pass
