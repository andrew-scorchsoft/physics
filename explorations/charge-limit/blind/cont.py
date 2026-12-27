from sol import *
import sys, json, warnings, time
warnings.filterwarnings('ignore')
from lin import M0
aa=lambda L:np.sqrt((L-1)*(L+3))/L**2
def bare(s,L):
    X=np.r_[np.zeros(3*s.n),np.full(s.n,.05),np.zeros(s.n)]; c=np.zeros(5*s.n); c[s.n]=1
    a=.05
    for l in np.linspace(1.01,L,max(3,int(abs(L-1)/.08)+2)): X,_,a=s.newton(X,1.,a,cond=(c,0.,-2*np.log(l)))
    return X,a
def onset(q,De,lo=1.0001,hi=1.3722813):  # lambda with static zero mode on lower branch, else upper
    from scipy.optimize import brentq
    f=lambda L:M0(L,De)[0]-q*q*aa(L)**2
    if f(lo)*f(hi)<0: return brentq(f,lo,hi)
    Ls=np.linspace(hi,4.4,80); v=[f(L) for L in Ls]
    for i in range(79):
        if v[i]*v[i+1]<0: return brentq(f,Ls[i],Ls[i+1])
    return None
def start(s,q,eps=1e-3):
    L=onset(q,s.De); 
    if L is None: return None
    X,a=bare(s,L); F,J,Fa,FQ=s.res(X,q,a); n=s.n
    Jp=J[4*n:,4*n:]; U,S,Vt=np.linalg.svd(Jp); v=Vt[-1]; v=v/v[0]
    X2=X.copy(); X2[4*n:]=eps*v
    c=np.zeros(5*n); c[4*n]=1
    amp=0.03 
    r=s.newton(X2,q,a,cond=(c,0.,eps)); return L,a,r
def branch(s,q,X0,a0,X1,a1,ds=.1,steps=200,amax=20,stop=None,log=print,dsmax=.6,free='a',logev=1):
    """pseudo-arclength at fixed q (or fixed a if free='q'); weights: field values rms + log param"""
    n=5*s.n; W=np.ones(n)/s.n; W[4*s.n:]*=(s.z**s.De)**2+1e-6; W[3*s.n:4*s.n]/=max(1,a0**2)
    out=[]; Y0,l0,Y1,l1=X0,a0,X1,a1; par=lambda l:l
    while steps>0:
        dY=Y1-Y0; dl=l1-l0; nr=np.sqrt((W*dY*dY).sum()+dl*dl); tY=dY/nr; tl=dl/nr
        Yp=Y1+ds*tY; lp=l1+ds*tl; c=W*tY; val=c@Yp+tl*lp
        r=s.newton(Yp,*( (q,lp) if free=='a' else (lp,q)),free=free,cond=(c,tl,val),itmax=10)
        if r is None:
            ds/=2
            if ds<1e-5: break
            continue
        Y,qq,a=r; l=a if free=='a' else qq
        jump=np.sqrt((W*(Y-Y1)**2).sum()+(l-l1)**2)
        if jump>3*ds: 
            ds/=2
            if ds<1e-5: break
            continue
        Y0,l0,Y1,l1=Y1,l1,Y,l; steps-=1; ds=min(ds*1.3,dsmax)
        d=s.diag(Y,qq); d.update(q=qq,a=a); out.append((d,Y)); 
        if log and len(out)%logev==0: log('a=%.5f q=%.5f phi0=%.4g vev=%.4g A0/B0=%.3e B0=%.4g Kax=%.5g Kmax=%.5g zz=%.1e sz=%.1e'%(a,qq,d['phi0'],d['psi'],np.exp(d['ab']),d['B0'],d['Kax'],d['Kmax'],d['zz'],d['sz']),flush=True)
        if stop and stop(d): break
        if a>amax or a<0.01 : break
    return out
if __name__=='__main__':
    De=int(sys.argv[1]); r_=float(sys.argv[2]); N=int(sys.argv[3]); q=r_*De; am=float(sys.argv[4]) if len(sys.argv)>4 else 20
    s=P(N,De,float(os.environ.get('KAP','0'))); L,a,r=start(s,q)
    print('De',De,'q/qW',r_,'N',N,'onset lam',L,'a',a,'r',r is not None)
    r2=s.newton(r[0]*1,q,r[2],cond=(np.eye(5*s.n)[4*s.n],0.,3e-3))
    out=branch(s,q,r[0],r[2],r2[0],r2[2],ds=.05,amax=am,dsmax=.4,logev=6,steps=int(sys.argv[5]) if len(sys.argv)>5 else 120)
    np.savez('br_D%d_r%.4f_N%d.npz'%(De,r_,N),X=np.array([o[1] for o in out]),d=json.dumps([{k:float(v) for k,v in o[0].items()} for o in out]))
