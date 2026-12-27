# 4D test of the two facts the replacement proof of Theorem B rests on, for the L=5 member of certify.py (units l_k).
#  (1) E D_z phi_eps = eps^2 * D_1 with D_1 the same for every eps  [direct simulation at eps = 1, 0.5, 0.25]
#  (2) D_1 -> rhat(zeta1) rhat(zeta2) as zeta1.zeta2 -> infinity       [Monte Carlo integration of the jump terms]
import numpy as np, math, sys
from numba import njit
from ghat import *
beta=[125/32,-1505/32,1255/8,-1055/4,230,-80]; a=-119/32
b=np.array([-x/a for x in beta]); L=len(b)
R=series([mpf(-1)*mpf(x)/mpf(a) for x in beta],300,120)
tt=np.linspace(0,3.2,6401); rt=np.array([float(ev(R,t)) for t in tt])
fact=np.array([math.factorial(k) for k in range(L)],float)
db=np.append(b[1:],0)-b     # derivative: sum (b_{k+1}-b_k) pi_k(V)
C=math.pi/24
@njit
def fp(V):
    s=0.;p=math.exp(-V)
    for k in range(L): s+=db[k]*p; p*=V/(k+1)
    return s
@njit
def rh(t2):
    t=math.sqrt(max(t2,0.)); x=t/3.2*6400; i=int(x)
    if i>=6400: return rt[6400]
    return rt[i]+(x-i)*(rt[i+1]-rt[i])
@njit
def m(p,q):
    A=p[0]+q[0];B=p[1]+q[1];c=p[2]+q[2];d=p[3]+q[3]
    t2=max(A*A-B*B-c*c-d*d,0.); return fp(C*t2*t2)
@njit
def pt(T):  # uniform point in interval from 0 to (T,0,0,0)
    while True:
        t=np.random.random()*T; x=(np.random.random()-.5)*T;y=(np.random.random()-.5)*T;z=(np.random.random()-.5)*T
        r=math.sqrt(x*x+y*y+z*z)
        if r<t and r<T-t: return t,x,y,z
@njit
def jump(T1,T2,eta,n,seed):
    np.random.seed(seed); ch=math.cosh(eta);sh=math.sinh(eta)
    V1=C*T1**4;V2=C*T2**4; s=0.;s2=0.
    for _ in range(n):
        # frame of z: p=z-u in rest frame of zeta1 ; q=v-z boosted by eta
        p=pt(T1);q0=pt(T2)
        q=(ch*q0[0]+sh*q0[1],sh*q0[0]+ch*q0[1],q0[2],q0[3])
        Q=(ch*T2,sh*T2,0.,0.)
        ZZ=(T1,0.,0.,0.)
        # atom->end, interior->end, atom->interior, interior->interior
        ru=rh((T1-p[0])**2-p[1]**2-p[2]**2-p[3]**2); rv=rh((T2-q0[0])**2-q0[1]**2-q0[2]**2-q0[3]**2)
        w=m(ZZ,Q)+V1*ru*m(p,Q)+V2*rv*m(ZZ,q)+V1*V2*ru*rv*m(p,q)
        s+=w;s2+=w*w
    return s/n,math.sqrt((s2/n-(s/n)**2)/n)
@njit
def U(n,e):
    s=0.
    for k in range(min(n,L-1)+1):
        c=1.
        for j in range(k): c*=(n-j)/(j+1.)
        s+=b[k]*c*e**k*(1-e)**(n-k)
    return e*s
@njit
def sim(T1,T2,eta,e,n,seed):
    np.random.seed(seed)
    ch=math.cosh(eta);sh=math.sinh(eta)
    X0=T1+ch*T2;X1=sh*T2;T=math.sqrt(X0*X0-X1*X1);g=X0/T;h=X1/T
    zt=g*T1;zx=-h*T1  # z in rest frame of x
    V=C*T**4;s=0.;s2=0.
    for it in range(n):
        N=np.random.poisson(V/e); P=np.zeros((N+3,4)); 
        for i in range(N): P[i+1]=pt(T)
        P[N+1]=(zt,zx,0.,0.);P[N+2]=(T,0.,0.,0.)
        o=np.argsort(P[:,0]);P=P[o];M=N+3
        iz=0
        for i in range(M):
            if o[i]==N+1: iz=i
        A=np.zeros((M,M),np.bool_)
        for i in range(M):
            for j in range(i+1,M):
                d=P[j]-P[i]; A[i,j]=d[0]>0 and d[0]*d[0]>d[1]*d[1]+d[2]*d[2]+d[3]*d[3]
        A[0,:]=True;A[0,0]=False;A[:,M-1]=True;A[M-1,M-1]=False
        res=np.zeros(2)
        for w in range(2):
            f=np.zeros(M);f[0]=1
            for j in range(1,M):
                if w==0 and j==iz: continue
                for i in range(j):
                    if A[i,j] and not(w==0 and i==iz):
                        c=0
                        for k in range(i+1,j):
                            if A[i,k] and A[k,j] and not(w==0 and k==iz): c+=1
                        f[j]+=U(c,e)*f[i]
            res[w]=f[M-1]
        d=(res[1]-res[0])/e**2
        s+=d;s2+=d*d
    return s/n,math.sqrt((s2/n-(s/n)**2)/n)
T1,T2=1.3,1.5
rr=rh(T1**2)*rh(T2**2); print("rhat(%.1f) rhat(%.1f) = %.5f"%(T1,T2,rr))
print("(2) jump part / (rhat rhat):")
for eta in [0,1,2,3,4,5,6,8,10]:
    mm,e=jump(T1,T2,float(eta),4000000,1); print("  gap %4.1f zeta.zeta' %10.2f  jump %.6f +- %.6f  ratio %+.5f"%(eta,T1*T2*math.cosh(eta),mm,e,mm/rr),flush=True)
print("(1) direct simulation of E D_z phi_eps / eps^2, against rhat rhat + jump:")
for eta,n in [(0.,200000),(1.,100000)]:
    mm,er=jump(T1,T2,eta,4000000,2)
    print("  gap",eta,"integral",round(rr+mm,5),"+-",round(er,5))
    for e,nn in [(1.,8*n),(.5,3*n),(.25,n)]:
        q=sim(T1,T2,eta,e,nn,3); print("     eps %.2f  simulated %.4f +- %.4f"%(e,*q),flush=True)
