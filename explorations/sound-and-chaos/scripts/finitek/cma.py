import os;os.environ['OMP_NUM_THREADS']='1'
import numpy as np,sys,time
from joint import form
from scipy.linalg.lapack import dptsv
from pieces import best
def setup(n,xi,L,J,NG,joint,umax=8):
    H=1+xi;kn=-L*(np.arange(J)/(J-1.))[::-1]**1.4;kn[-1]=0
    l=np.r_[np.linspace(-L-5,-L,20)[:-1],np.linspace(-L,0,NG)]
    hh=np.diff(l)
    def prof(p):
        ku=np.exp(np.clip(p[:J],-9,np.log(umax*(n+1))));kw=np.exp(np.clip(p[J:],-12,6))
        u=np.exp(np.interp(l,kn,np.log(ku)));w=np.exp(np.interp(l,kn,np.log(kw)))
        t=l<-L; u[t]*=np.exp(3*(l[t]+L));w[t]*=np.exp(3*(l[t]+L))
        I=((w[1:]+w[:-1])/2)@hh;w*=np.log(H)/I
        return u,w
    def ev(p):
        u,w=prof(p);D,o,ln,M,delta,c0=form(l,u,w,n,H)
        d_,e_,x,info=dptsv(D+1e-10,o,ln)
        if info!=0:return np.log(delta),-1.
        return np.log(delta),(M-ln@x if joint else 1.)
    return l,kn,prof,ev
def cma(ev,x0,s,T,seed):
    rng=np.random.default_rng(seed);N=len(x0);lam=4*N;mu=lam//2;W=np.log(mu+.5)-np.log(np.arange(1,mu+1));W/=W.sum();me=1/(W**2).sum()
    cc=4/(N+4);cs=(me+2)/(N+me+3);c1=2/((N+1.3)**2+me);cm=min(1-c1,2*(me-2+1/me)/((N+2)**2+me));ds=1+cs
    m=x0.copy();C=np.eye(N);pc=np.zeros(N);ps=np.zeros(N);chi=N**.5*(1-1/(4*N));bf=9;bx=m;t0=time.time()
    while time.time()-t0<T:
        w,B=np.linalg.eigh(C);w=np.sqrt(np.maximum(w,1e-20));Y=(rng.standard_normal((lam,N))*w)@B.T;Xs=m+s*Y
        F=[]
        for x in Xs:
            f,g=ev(x);F.append(f if g>=0 else 5-g*0+1e-3*np.sum((x-bx)**2))
        i=np.argsort(F)
        if F[i[0]]<bf:bf=F[i[0]];bx=Xs[i[0]].copy()
        yw=W@Y[i[:mu]];m=m+s*yw
        ps=(1-cs)*ps+np.sqrt(cs*(2-cs)*me)*(B@((B.T@yw)/w));s*=np.exp(cs/ds*(np.linalg.norm(ps)/chi-1));s=min(s,1.)
        pc=(1-cc)*pc+np.sqrt(cc*(2-cc)*me)*yw
        C=(1-c1-cm)*C+c1*np.outer(pc,pc)+cm*(Y[i[:mu]].T*W)@Y[i[:mu]]
        if s<1e-5:break
    return bf,bx
if __name__=='__main__':
    n=int(sys.argv[1]);xi=float(sys.argv[2]);L=float(sys.argv[3]);J=int(sys.argv[4]);joint=int(sys.argv[5]);T=float(sys.argv[6]);seed=int(sys.argv[7])
    l,kn,prof,ev=setup(n,xi,L,J,400,joint)
    x0=np.r_[np.log(.02)+kn*1.,.5*(n-1)*kn]
    print('start',np.exp(ev(x0)[0])/(2*n),ev(x0)[1])
    f,x=cma(ev,x0,.3,T,seed)
    d=n+1;B=best(n,xi);a=(n-1)*xi/d
    l2,_,_,ev2=setup(n,xi,L,J,3200,joint)
    print(f'n={n} xi={xi} L={L} J={J} joint={joint} vB2={np.exp(f)/(2*n):.5f} fine:{np.exp(ev2(x)[0])/(2*n):.5f},g={ev2(x)[1]:.3g} coarse g={ev(x)[1]:.3g}| pieces {B[0]:.5f} h={B[1]:.2f} t={B[2]:.2f} RN {d/(d+(n-1)*(1+xi)):.5f} homog {d/(2*n)*np.exp(-2*a/(1-a)) if a<1 else 0:.5f}')
    np.save(f'cma_{n}_{xi}_{L}_{joint}.npy',x)
    u,w=prof(x);h=np.diff(l);lc=np.r_[np.cumsum((((w[1:]+w[:-1])/2)*h)[::-1])[::-1],0]
    um=(u[1:]+u[:-1])/2;wm=(w[1:]+w[:-1])/2
    R=np.exp(f-np.r_[np.cumsum(((n+1-um-wm)*h)[::-1])[::-1],0])
    for z in kn:
        i=np.argmin(abs(l-z));print('%.2f u=%.3f w=%.4f c=%.3f R=%.4f'%(l[i],u[i],w[i],np.exp(lc[i]),R[i]))
