import numpy as np
from scipy.linalg import eigh_tridiagonal
h=2e-4*5
def run(soft,jumps,X,x0=-7.):
    # soft(x)>=1 = mu'; jumps {x: D}. returns v(X), min of t+pi, lowest eigenvalue of W, max(t-T proxy)
    N=int(round((X-x0)/h)); js={int(round((k-x0)/h)):D for k,D in jumps.items()}
    v=np.exp(2*x0);u=3-.6*v*soft(x0);lm=0.;q=1.;n=-3.
    def F(x,s):
        v,u,lm,q,n=s; return np.array([v*(u-1),u*(3-u)-u*v*soft(x),u,u*q+n,-4*u*q-(1+u)*n])
    s=np.array([v,u,lm,q,n]);S=[s];vm=v;nz=None;blocks=[]
    # node lists with doubled nodes at jumps
    xs=[x0];sts=[s];springs=[]  # spring between node i,i+1
    for i in range(N):
        x=x0+i*h
        k1=F(x,s);k2=F(x+h/2,s+h/2*k1);k3=F(x+h/2,s+h/2*k2);k4=F(x+h,s+h*k3)
        new=s+h/6*(k1+2*k2+2*k3+k4); mid=(s+new)/2
        if nz is None and new[4]>=0: nz=x+h
        springs.append(('e',x+h/2,mid)); s=new; xs.append(x+h);sts.append(s)
        if i+1 in js and i+1<N:
            old=s.copy(); s=s.copy(); s[1]*=np.exp(-s[0]*js[i+1])
            springs.append(('j',x+h,(old,s))); xs.append(x+h); sts.append(s)
    M=len(xs);d=np.zeros(M);e=np.zeros(M-1);B=np.zeros(M)
    # f=y/r^3, y nodal
    for i,(k,x,st) in enumerate(springs):
        if k=='e':
            v,u,lm=st[:3];r=np.exp(x);m=np.exp(lm)
            a=m*u/soft(x)/r**6/h
            g=4*m*u*v/r**6*h/2; b=m*u*r**2/r**6*h/2
            d[i]+=a-g;d[i+1]+=a-g;e[i]-=a;B[i]+=b;B[i+1]+=b
        else:
            o,nw=st;a=np.exp(o[2])*o[0]/(1/nw[1]-1/o[1])/np.exp(6*x)
            d[i]+=a;d[i+1]+=a;e[i]-=a
    d,e,B=d[1:],e[1:],B[1:]  # y=0 at centre
    sB=np.sqrt(B)
    lam=eigh_tridiagonal(d/B,e/(sB[:-1]*sB[1:]),select='i',select_range=(0,0),eigvals_only=True)[0]
    return sts[-1][0],max(z[0] for z in sts),nz,lam
one=lambda x:1.
_,vm,nz,_=run(one,{},4.);print('iso vmax',vm,'n zero at x',nz)
print('iso just inside / outside critical',run(one,{},nz-.03),run(one,{},nz+.03))
for X in(3,4,5,6):print('deep iso X',X,run(one,{},X))
soft=lambda x:1+.8*np.sin(3*x)**2
J={.3:.4,.9:.15}
_,_,nz,_=run(soft,J,4.);r=run(soft,J,nz-.03),run(soft,J,nz+.03);print('soft+jumps nz',nz,*r)
rng=np.random.default_rng(1);bad=0;best=0
for k in range(60):
    a,b,c=rng.uniform(0,2),rng.uniform(1,5),rng.uniform(0,6);so=lambda x:1+a*np.sin(b*x+c)**2
    J={rng.uniform(-1.5,2):rng.uniform(0,.6)};X=rng.uniform(.3,4);vR,vm,nz,l=run(so,J,X)
    if (nz is not None)!=(l<0):bad+=1;print('mismatch',X,nz,l)
    if l>0:best=max(best,vR)
print('mismatches',bad,'largest stable v',best)
