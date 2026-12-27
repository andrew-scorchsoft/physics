# independent check of the scale-invariant reduction: proper-distance gauge, no DeTurck, shooting from axis
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
R0,R1=1e-3,9.
def rhs(r,y,q,m2):
    N,Np,M,Mp,S,Sp,h,hp,f,fp=y
    P=2*m2*f*f; l=lambda a,b:a/b
    lN,lM,lS=Np/N,Mp/M,Sp/S; e1=(hp/N)**2; e2=(h/(M*N))**2; w=(h/N)**2; Mi=1/M**2
    Npp=N*(3-P+4*q*q*f*f*w+e1+e2-Mi-lN*lS-lM*lN)
    Mpp=M*(3-P-e1+e2-Mi-lM*lS-lM*lN)
    Spp=S*(3-P-e1-e2-lN*lS-lM*lS)
    hpp=2*q*q*f*f*h-(lS+lM-lN)*hp
    fpp=(m2-q*q*w)*f-(lS+lM+lN)*fp
    return [Np,Npp,Mp,Mpp,Sp,Spp,hp,hpp,fp,fpp]
def init(M0,h0,f0,q,m2):
    # N0=1; even expansions, X''(0) from regularity (S'/S X' -> X''): 2X''=...
    P=2*m2*f0*f0; e2=(h0/M0)**2; w=h0**2; Mi=1/M0**2
    n2=(3-P+4*q*q*f0*f0*w+e2-Mi)/2; m_2=M0*(3-P+e2-Mi)/2; h2=q*q*f0*f0*h0; f2=(m2-q*q*w)*f0/2
    s3=(3-P-e2-n2-m_2/M0)  # S'''(0)= S'(..): S''~ r*(...)
    r=R0
    return [1+n2*r*r/2,n2*r,M0+m_2*r*r/2,m_2*r,r+s3*r**3/6,1+s3*r*r/2,h0+h2*r*r/2,h2*r,f0+f2*r*r/2,f2*r]
def shoot(M0,h0,f0,q,m2,D,full=False):
    s=solve_ivp(rhs,(R0,R1),init(M0,h0,f0,q,m2),args=(q,m2),method='DOP853',rtol=1e-11,atol=1e-13,dense_output=full)
    y=s.y[:,-1]; N,Np,M,Mp,S,Sp,h,hp,f,fp=y
    if s.t[-1]<R1: return None
    J=(fp+D*f)*np.exp((3-D)*R1); a=(h+hp)*M/N
    return S/M-1,J,a,s
def solve(q,D,f0,g,full=False):
    m2=D*(D-3)
    def F(x):
        r=shoot(x[0],x[1],f0,q,m2,D)
        return [1e3,1e3] if r is None else [r[0],r[1]/max(abs(f0),1e-8)]
    x,i,ok,msg=fsolve(F,g,full_output=True,xtol=1e-11)
    good=np.abs(i['fvec']).max()<1e-7
    r=shoot(x[0],x[1],f0,q,m2,D,full)
    return x,good,r
def invariants(r,y,q,D):
    m2=D*(D-3); N,Np,M,Mp,S,Sp,h,hp,f,fp=y; d=rhs(r,y,q,m2)
    # Riemann orthonormal comps for diag static scale-invariant metric
    a=d[1]/N; b=d[3]/M; c=d[5]/S; lN,lM,lS=Np/N,Mp/M,Sp/S
    Rtrtr=-a; Rsrsr=b; Rprpr=c   # sectional pieces
    ts=lN*lM-1/M**2; tp=lN*lS; sp=lM*lS; tsr=(lN-lM)/M  # mixed t s t r component
    K=4*(a*a+b*b+c*c+ts**2+tp**2+sp**2)-8*tsr**2*0+0*tsr
    mixed=(lN-lM)/M
    return dict(K=K+8*mixed**2,F2=-2*(hp**2/N**2+h**2/(M*N)**2),mixed=mixed)
if __name__=='__main__':
    D=2.
    for qq in [float(z) for z in sys.argv[1:]]:
        q=qq*D; print('q/qW',qq)
        # start: guess from bare solution near threshold: M0=r0, h0/N0 = a/ r0
        x=None
