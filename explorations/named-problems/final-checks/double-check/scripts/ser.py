# exact power series in tau^4 (arb arithmetic) for rhat, rhat^2 and m = M/eps^2
import flint, time, numpy as np, pickle
from flint import arb, arb_poly, arb_series, fmpq, ctx
from math import lgamma
A={5:['1','-11.162625','34.121125','-54.2645','47.01','-16.704'],
   7:['1','-9.4855703125','23.463140625','-27.0155703125','13.553','-7.028','15.844','-10.331']}
def q(s):
    s=s.strip(); neg=s[0]=='-'; s=s.lstrip('-'); i,_,f=s.partition('.')
    v=fmpq(int(i+f),10**len(f)); return -v if neg else v
def coeffs(K):
    a=[q(x) for x in A[K]]; H=fmpq(0); F=fmpq(0)
    for k,x in enumerate(a):
        if k: H+=fmpq(1,k)
        F+=3*x*H
    return a,F
def moments(K):
    # M1~sum a G(k+1/2)/k!, M3~sum a, M5~sum a G(k+3/2)/k!  (ratios to G(1/2)) exact rationals
    a,_=coeffs(K); m1=m5=fmpq(0); g=fmpq(1)
    for k,x in enumerate(a):
        if k: g*=fmpq(2*k-1,2*k)
        m1+=x*g; m5+=x*g*fmpq(2*k+1,2)
    return m1,sum(a,fmpq(0)),m5
def series(K,N):
    a,F0=coeffs(K); c=arb.pi()/24
    b=[x/F0 for x in a]
    # f = e^{-V} sum b_k V^k/k!
    e=[arb(1)]
    for n in range(1,N): e.append(-e[-1]/n)
    p=arb_poly([arb(x) for x in b]); 
    pk=[]; fac=1
    for k,x in enumerate(b):
        if k: fac*=k
        pk.append(arb(x)/fac)
    f=[None]*N; 
    for n in range(N):
        s=arb(0)
        for k in range(min(len(pk),n+1)): s+=pk[k]*e[n-k]
        f[n]=s
    # to tau^4 powers, then transform C(4n)=4pi 2^{4n+1} (2n)!(2n+1)!
    C=[8*arb.pi()]; cp=[arb(1)]
    for n in range(1,N):
        C.append(C[-1]*16*(2*n)*(2*n-1)*(2*n+1)*(2*n)); cp.append(cp[-1]*c)
    f=[f[n]*cp[n] for n in range(N)]
    return f,C
def resolv(h,C,lam=1):
    """ coefficients of m = h + lam h*h + ...  """
    N=len(h)
    H=arb_series([arb(0)]+[h[n]*C[n]*lam for n in range(N)],N+1)
    R=H/(1-H); L=R.coeffs(); 
    return [L[n+1]/C[n]/lam for n in range(N)]
