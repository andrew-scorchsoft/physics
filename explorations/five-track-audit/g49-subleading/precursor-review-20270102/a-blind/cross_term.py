"""size of the derivative-of-source cross term: be*c_{-1}-type piece with H fixed and e_n[A] differentiated; SU(N), direct quadrature"""
import numpy as np, brute_np
MODE='full'
def eA(a,l,P,Q,nm):
    num=[np.ones_like(a[0])+0j]
    for r in [x for j,x in enumerate(a) if j!=l]+[a[l]+1j*P,a[l]+1j*Q]:
        num=[(num[i] if i<len(num) else 0)+(num[i-1]*r if i>0 else 0) for i in range(len(num)+1)]
    b=a[l]+1j*(P+Q);o=[]
    for n in range(nm+1): o.append((num[n] if n<len(num) else 0)-(b*o[n-1] if n else 0))
    return o
def H(a,l,P,Q):
    r=1
    for j in range(len(a)):
        if j!=l: x=a[l]-a[j]; r=r*(x+1j*P)*(x+1j*Q)/(x*(x+1j*(P+Q)))
    return r
def raw(a,k,d,nm):
    tot=[0]*(nm+1);h=1e-4
    for p in range(1,k+1):
        if k%p or p*p>k: continue
        q=k//p;al=-2*(p+q)/(p*q)/(2 if p==q else 1);be=-2*(p-q)/(p*q)
        for l in range(len(a)):
            f0=H(a,l,p,q);e0=eA(a,l,p,q,nm)
            fp,fm=H(a,l,p*(1+h),q*(1-h)),H(a,l,p*(1-h),q*(1+h))
            ep,em=eA(a,l,p*(1+h),q*(1-h),nm),eA(a,l,p*(1-h),q*(1+h),nm)
            for n in range(nm+1):
                s=be*f0*(ep[n]-em[n])/(2*h)
                tot[n]=tot[n]+(s if MODE=='src' else al*f0*e0[n]+be*(fp*ep[n]-fm*em[n])/(2*h))
    return tot
brute_np.raw=raw
for N,k,y,n in ((2,2,1.,300),(3,2,1.,90),(3,3,1.,90),(4,2,.5,46),(4,3,.5,46)):
    MODE='full'; f=brute_np.run(N,k,y,True,n,9); MODE='src'; s=brute_np.run(N,k,y,True,n,9)
    print(N,k,y,'C^SU=%.9f'%f.real,'of which source-derivative cross term %.9f'%s.real)
