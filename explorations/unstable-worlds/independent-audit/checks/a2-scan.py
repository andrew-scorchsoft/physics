"""Trace the components of Sigma=0 and scan the lowest adjoint mass (and singlets) along them."""
import numpy as np
from flag import *
np.set_printoptions(linewidth=150,precision=8,suppress=True)
def S(u): # log coords, scaled for conditioning
    s1,s2=np.exp(u); return Sigma(s1,s2)*(s1*s2)**1.0
def grad(u,h=1e-6): return np.array([(S(u+[h,0])-S(u-[h,0]))/(2*h),(S(u+[0,h])-S(u-[0,h]))/(2*h)])
def newton(u):
    for _ in range(30):
        g=grad(u); st=S(u)*g/(g@g); u=u-st
        if np.abs(st).max()<1e-15: break
    return u
def trace(s0,h=0.01,maxn=6000):
    u=newton(np.log(np.array(s0,float))); pts=[u]; g=grad(u); t=np.array([-g[1],g[0]])/np.linalg.norm(g); u0=u
    for n in range(maxn):
        v=newton(u+h*t); g=grad(v); tn=np.array([-g[1],g[0]])/np.linalg.norm(g)
        if tn@t<0: tn=-tn
        u,t=v,tn; pts.append(u)
        if n>5 and np.linalg.norm(u-u0)<h*0.8: break
    return np.exp(np.array(pts))
def flux(s1,s2):
    q1,q2,q3=qvals([1/s1,1/s2,1.]); f1=sqrt(max(q1,0)); f2=sqrt(max(q2,0))
    return (f1,f2 if q3>=0 else -f2)
def low(s1,s2,rep='adj',all=False):
    F=Flag(s1,s2,rep=rep,f1f2=flux(s1,s2)); Q=Quad(F); ev=Q.physical()*F.L2
    return (ev,F,Q)
if __name__=='__main__':
    import sys
    from scipy.optimize import brentq
    which=sys.argv[1]
    P=trace((2,2) if which=='triangle' else (4,4))
    if which=='triangle': P=P[P[:,0]>=P[:,1]*(1-1e-9)]; P=P[P[:,1]>=1-1e-3]   # fundamental region s1>=s2>=1
    else: P=P[P[:,0]>=P[:,1]*(1-1e-9)]
    P=P[::max(1,len(P)//110)]
    L=[];Sg=[];cnt=set();kmin=9;ein=0;nb=[];neg=[]
    for (x,y) in P:
        ev,F,Q=low(x,y); L.append(ev[0]); cnt.add((len(ev),Q.rg)); kmin=min(kmin,Q.kphys.min()); ein=max(ein,F.einst); nb.append(int((ev<-4).sum())); neg.append(ev[1])
        Sg.append(low(x,y,'triv')[0][0])
    L=np.array(L);Sg=np.array(Sg);i,j=L.argmin(),L.argmax()
    print(which,'(half with s1>=s2) samples',len(P))
    print('  lowest-8 m2L2: min %.6f at s=%s ; max %.6f at s=%s'%(L[i],P[i],L[j],P[j]))
    print('  (nphys,gauge rank)',cnt,' min K %.6f'%kmin,' einstein resid %.1e'%ein,' #8-modes below BF',set(nb),' second-lowest in [%.4f,%.4f]'%(min(neg),max(neg)))
    print('  lowest singlet: min %.5f at %s, max %.5f; #samples with singlet below BF: %d'%(Sg.min(),P[Sg.argmin()],Sg.max(),(Sg<-4-1e-7).sum()))
    for k in range(0,len(P),11): print('    s=(%.6f,%.6f)  t=f2/f1=%.4f  8:%.6f  singlet:%.6f'%(P[k][0],P[k][1],flux(*P[k])[1]/max(flux(*P[k])[0],1e-9),L[k],Sg[k]))
    # vanishing flux component on this component
    def solve(cond,guess):
        import mpmath as mp
        return guess
