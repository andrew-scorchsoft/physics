"""Trace both components of Sigma=0 inside the fundamental wedge s1>=s2>=1 and follow the lowest adjoint mode.
Uses the 30-dim complement b=B_m=c_{mu np}=0 (checked elsewhere to be a complement of the gauge space)."""
from analyse import *
import sys
def low(a):
    b=BG(*a); m=Modes(b); o=m.off; ix=list(range(o['a'],o['a']+2))+list(range(o['h'],o['c12'])); n=len(ix); Qs=[]
    L2=b.L2
    for D in (4.7,6.1):
        x=D*(D-4); Q=np.zeros((n,n)); 
        for jj,j in enumerate(ix):
            u=np.zeros(m.N);u[j]=1; h,c=m.expand(u,D); dX,dE,dM,dG=b.lin(h,c,D); e=m.project(dE,dM,D)
            v=np.concatenate([-(5*e[:2]+x/L2*e[2:4]),-e[o['h']:o['c3']],e[o['c3']:o['c12']]/6]); Q[:,jj]=v
        Qs.append((x,Q))
    B=(Qs[1][1]-Qs[0][1])/(Qs[1][0]-Qs[0][0]); A=Qs[0][1]-Qs[0][0]*B
    w=np.sort(sl.eig(A,-B,right=False).real); return b,w,n
def grad(l,e=1e-7):
    f=lambda l:float(S(mp.e**mp.mpf(l[0]),mp.e**mp.mpf(l[1])))
    return np.array([(f(l+e*v)-f(l-e*v))/2/e for v in np.eye(2)])
def newton(l):
    for _ in range(30):
        g=grad(l); s=float(S(mp.e**mp.mpf(l[0]),mp.e**mp.mpf(l[1]))); d=g*s/(g@g); l=l-d
        if abs(d).max()<1e-13: break
    return l
def trace(start,step,stop,first,nmax=400):
    l=newton(np.log(start)); pts=[l]; t=np.array(first,float)
    for k in range(nmax):
        g=grad(l); tt=np.array([-g[1],g[0]]); tt/=np.linalg.norm(tt); tt*=np.sign(tt@t); t=tt
        l=newton(l+step*t); pts.append(l)
        if stop(l): break
    return pts
if __name__=="__main__":
    np.set_printoptions(linewidth=150,precision=6,suppress=True)
    T=trace((2.,2.),.11,lambda l:l[1]<0,(1,-1)); Bm=trace((4.,4.),.13,lambda l:l[0]<l[1],(1,-1))
    for nm,p in [('TRIANGLE from (2,2)',T),('BOOMERANG from (4,4)',Bm)]:
        print(nm,len(p),'points; last',np.exp(p[-1]))
        for l in p:
            s=np.exp(l); a=(mp.mpf(s[0]),mp.mpf(s[1])); b,w,n=low(a)
            print(' s=(%.5f,%.5f) f=%s m2L2_min=%.6f next %.4f %.4f | #eig %d, <-1e-3: %d, n(0)=%d n(4)=%d'%(s[0],s[1],np.round(b.fl,4),w[0],w[1],w[2],len(w),(w<-1e-3).sum(),(abs(w)<1e-3).sum(),(abs(w-4)<1e-4).sum()),flush=True)
