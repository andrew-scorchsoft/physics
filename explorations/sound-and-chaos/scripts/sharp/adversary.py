"""Random states: is any FE-stable state below the bound?  Also checks E[eta*] identity, exact families."""
import numpy as np
rng=np.random.default_rng(5)
def signcount(dl,kp):
    """negative pivots of tridiag(dl_i+kp_{i-1}+kp_i,-kp_i), cancellation free: p_i=kp_i+r_i, r_{i+1}=dl_{i+1}+kp_i r_i/(kp_i+r_i)"""
    r=dl[0];cnt=0
    for i,k in enumerate(kp):
        p=k+r;cnt+=p<0;r=dl[i+1]+k*(r/p)
    return int(cnt+(r<0))
def bound(n,H):
    d=n+1;a=(n-1)*(H-1)/d;return d*np.exp(-2*a/(1-a)) if a<1 else 0.
def solve(n,l,u,c):
    """piecewise data on log b nodes l; R from f(b_h)=0; returns node x, R at nodes"""
    d=n+1;h=np.diff(l);um=(u[1:]+u[:-1])/2
    lq=np.r_[0,np.cumsum(um*h)];R=c*np.exp(d*l-lq);
    x=np.r_[0,np.cumsum((R[1:]+R[:-1])/2*h)]+R[0]/d
    return x/x[-1],R/x[-1],lq
def lowest(n,l,u,c,w,x,R):
    k=n-1;m=lambda y:(y[1:]+y[:-1])/2;S=c*(k+u+w);h=np.diff(l)
    A=m(S);f=1-m(x);kp=2*m(u)*m(c)*f/m(R)/h
    return signcount(np.r_[k*c[0]-A[0],A[:-1]-A[1:],A[-1]-S[-1]],kp)
def logistic(t):return 1/(1+np.exp(-np.clip(t,-500,500)))
if __name__=='__main__':
    near=[];stats=[0,0];worst=9;viol=0;idn=0;near=[]
    for it in range(12000):
        n=int(rng.choice([2,2,3,4]));d=n+1;k=n-1
        L=rng.uniform(1,25);l=np.linspace(-9,L,2500)
        u=1e-4*logistic((d+1)*l)*np.ones_like(l)
        for _ in range(rng.integers(1,4)):
            a=rng.uniform(-3,L);b=a+rng.exponential(L/2);wd=rng.uniform(.05,1)
            u+=rng.choice([1,d])*rng.uniform(0,1.2)*logistic((d+1)*(l-a))*logistic((b-l)/wd)
        H=1+rng.choice([rng.uniform(0,.6),rng.uniform(0,1.2)])*d/k
        l1=rng.uniform(-3,min(L,4));p=rng.uniform(1,5)
        c=1+(H-1)*np.exp(-p*np.logaddexp(0,k*(l-l1)));c/=c[-1]
        w=-np.gradient(np.log(c),l);H=c[0]
        x,R,lq=solve(n,l,u,c);stats[0]+=1
        if k*(H-1)/d>=.97:continue
        if lowest(n,l,u,c,w,x,R)==0:
            stats[1]+=1;r=R[-1]/bound(n,H);a=k*(H-1)/d;near.append((r,n,a,R[-1]/d));viol+=r<1-1e-3
    near.sort();print('states',stats[0],'stable',stats[1],'violations',viol);print('closest',[tuple(round(float(v),4) for v in t) for t in near[:8]])
    print('GR n=2: a, exact vB2, sharp bound, old bound')
    for a in (.1,.5,1,2,2.9):print(a,3/(4+a),bound(2,1+a)/4,(3-2*a)/4)
