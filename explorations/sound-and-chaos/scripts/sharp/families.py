import numpy as np, csv
from scipy.optimize import brentq
from adversary import signcount,bound,logistic
# A. three-piece state: RN (u=0) to b1, throat u=d (C const, R=beta) of optical length t=dlog(1/f), then u=0,C const.
def three(n,xi,beta,t):
    d=n+1;k=n-1;x1=beta*((1+xi)/d-xi/(2*n));return beta+d*(1-x1)*np.exp(-t),x1,(1-x1)*(1-np.exp(-t))/beta  # delta,x1,log(b2/b1)
def threshold(n,xi,N=4000):
    d=n+1;k=n-1
    def neg(t):
        # Sigma: kH | k+d on throat | k ; stiffness 2u per unit tau
        A=np.full(N,k+d,float);return signcount(np.r_[k*(1+xi)-A[0],np.zeros(N-1),A[-1]-k],np.full(N,2*d*N/t))
    lo,hi=1e-3,60.
    for _ in range(50):
        m=(lo+hi)/2
        if neg(m):hi=m
        else:lo=m
    return lo
print('A: stability threshold of throat length: discretised vs 2a/(1-a)')
for n in(2,3,5):
    for al in(.1,.5,.8):print(n,al,round(threshold(n,al*(n+1)/(n-1)),6),2*al/(1-al))
print('A: n=2, delta/4 at threshold vs beta, and limit')
for xi in(.1,.3,1,2):
    al=xi/3;print(xi,[round(three(2,xi,b,2*al/(1-al))[0]/4,6) for b in(.1,.01,.001,1e-4)],'->',round(bound(2,1+xi)/4,6),'old',(3-2*xi)/4)
# B. zero-cost smooth family: Sigma=c(k+u+w)=const, u increasing to uinf; c=S int_l^inf exp(-int(k+u)). e.Le=0 so E>=0 manifestly.
def zero(n,uinf,lh,a=None,l0=0.,N=200001):
    d=n+1;k=n-1;a=a or d+1
    l=np.linspace(-14,lh+30/k,N);h=l[1]-l[0]
    u=uinf*logistic(a*(l-l0));I=k*(l-l[0])+uinf/a*(np.logaddexp(0,a*(l-l0))-np.logaddexp(0,a*(l[0]-l0)))
    e=np.exp(-(I-I[0]))
    # c e^{-I}=S int_l^inf e^{-I}; integrate backwards in stable form
    c=np.empty(N);c[-1]=1/(k+uinf)
    dI=np.diff(I);g=1/(k+u)
    for i in range(N-2,-1,-1):
        E=np.exp(-dI[i]);c[i]=c[i+1]*E+(1-E)*(g[i]+g[i+1])/2
    j=np.searchsorted(l,lh);l,u,c=l[:j+1],u[:j+1],c[:j+1]/c[j]
    w=c[0]*k/c-k-u   # from Sigma const (Sigma = k H)
    lq=np.r_[0,np.cumsum((u[1:]+u[:-1])/2*h)];R=c*np.exp(d*(l)-lq);x=np.r_[0,np.cumsum((R[1:]+R[:-1])/2*h)]+R[0]/d
    H=c[0];delta=R[-1]/x[-1];Lam=H*np.exp(d*lh)/x[-1]/d
    return H-1,delta,Lam,w.min(),u.min()
print('B: smooth zero-cost family (e.Le=0): n,uinf/d,lh: xi, alpha, vB2, sharp bound, Lambda, min w, local exponent')
for n,al in((2,.3333),(2,.6667),(2,1.),(2,1.5),(3,1.5)):
    old=None
    for lh in(1,2,4,8):
        xi,dl,Lam,wm,um=zero(n,al*(n+1),lh);r=(np.log(dl),np.log(Lam))
        ex='' if old is None else round((r[0]-old[0])/(r[1]-old[1]),4);old=r
        print(n,al,lh,round(xi,5),round((n-1)*xi/(n+1),5),'%.6g'%(dl/2/n),'%.6g'%(bound(n,1+xi)/2/n),'%.4g'%Lam,'%.1e'%wm,ex)
with open('vmin.csv','w') as fh:
    wr=csv.writer(fh,lineterminator='\n');wr.writerow('xi alpha sharp_vB2 old_bound three_piece_beta0.01 three_piece_logthroat_beta0.01 zero_cost_limit RN'.split())
    for xi in np.r_[0:3.01:.1]:
        al=xi/3;s=bound(2,1+xi)/4;tp=three(2,xi,.01,2*al/(1-al)) if al<.999 else (float("nan"),)*3
        wr.writerow([round(xi,2),round(al,4)]+['%.6g'%z for z in(s,max(0,(3-2*xi)/4),tp[0]/4,tp[2],.75*(1-al),3/(4+xi))])
