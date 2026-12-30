"""Explicit certificate, no LP and no grid: on the line beta1=beta3 (beta_-=0), every beta_+, any x.
phiA has Hankel transform (J1(z)/z)^2, phiB has (J2(z)/z)^2, z=b*q1/2: squares, so >=0 at every b exactly. phiA=autocorrelation of a disc, phiB=of a dipole on a disc.
a_10=P/(1+q^2)+Q/q^2+(1/3-bp/12)-q^2(1-bp)/24 ; a_00=P/(1+q^2)+Q/q^2+c0(bp)-q^2(3-8bp)/72 ; P=1/4-Q, Q=x(1-x).
int q dq phiB=0 kills c0, int q^3 phiB<0; the mix w cancels bp. Total<0 = excluded."""
import numpy as np;from scipy.special import j0,jv;from scipy.integrate import quad;from mpmath import mp,mpf
g=np.euler_gamma
# closed forms: u=q/q1 in [0,1]; lens overlap of two discs radius 1 at distance 2u
def A(u): return (2/np.pi)*(np.arccos(u)-u*np.sqrt(1-u*u))          # = phiA/phiA(0)
def raw(u):
    # int over lens of k.(k+d) d^2k, d=2u: = int [|k+d/2|^2 - u^2] , polar about the lens centre by quadrature
    f=lambda y:(lambda X:2*(X**3/3+(y*y-u*u)*X))(np.sqrt(1-y*y)-u) # x from -X to X, y along the lens
    return quad(f,-np.sqrt(1-u*u),np.sqrt(1-u*u),epsabs=1e-13)[0] if u<1 else 0.
R0=raw(0.);Bf=lambda u:raw(u)/R0
for nm,f,n in(("A",A,1),("B",Bf,2)):   # confirm the transforms
    r=[quad(lambda u:u*f(u)*j0(2*z*u),0,1,limit=200)[0]/(jv(n,z)/z)**2 for z in(.7,2.,5.,9.)];print("Hankel(phi%s)/(J%d/z)^2 constant:"%(nm,n),np.round(r,6))
mom=lambda f,p:quad(lambda u:u**p*f(u),0,1)[0];lg=lambda f:quad(lambda u:(f(u)-1)/u,0,1)[0]
mA1,mA3,mB1,mB3=mom(A,1),mom(A,3),mom(Bf,1),mom(Bf,3);lA,lB=lg(A),lg(Bf);print("moments",mA1,mA3,"%.1e"%mB1,mB3,"logs",lA,lB)
def total(T,Q,log):
    q1=T**.5;P=.25-Q;w=(mA3*T*T/24-mA1*T/12)*9/(-mB3*T*T);pole=lambda f:T*quad(lambda u:u*f(u)/(1+T*u*u),0,1)[0]
    pl=lambda l:Q*(log+np.log(q1/2)+g+l)
    return P*pole(A)+pl(lA)+mA1*T/3-mA3*T*T/24+w*(P*pole(Bf)+pl(lB)+mB3*T*T*(-1/24)),w
if __name__=="__main__":
    from scipy.optimize import brentq
    for Q,l,n in((0,0,'dRGT x=1'),(.0099,75,'x=.99 log 75'),(.25,10,'x=.5 log 10'),(.25,75,'x=.5 log 75'),(.25,140,'x=.5 log 140')):
        T=brentq(lambda T:total(T,Q,l)[0],15,1e5);print("%-14s excluded for every beta_+ once |t| reaches %.0f m^2 ; at twice that, total=%.2f, mix w=%.3f"%(n,T,*total(2*T,Q,l)))
