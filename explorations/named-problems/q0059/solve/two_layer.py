"""Two-layer sums. z=exp(-2i beta) per link.
U(m,k): each unlabelled two-coloured bipartite graph once (Burnside over cycle types).
Height<=2 posets each once: H_n = V_n - V_{n-1}, V_n = sum_m U(m,n-m).  Labelled: closed form."""
import numpy as np, sys
from math import gcd, lgamma, log, pi, factorial, comb
from functools import lru_cache
from sympy.utilities.iterables import partitions
from mpmath import mp, mpf, mpc
mp.dps = 60
@lru_cache(None)
def P(n):
    ps=[dict(p) for p in partitions(n)] if n else [{}]
    A=np.zeros((len(ps),max(n,1))); w=np.zeros(len(ps))
    for a,p in enumerate(ps):
        for i,mi in p.items(): A[a,i-1]=mi; w[a]-=mi*log(i)+lgamma(mi+1)
    return A,w
def logU(m,k,z):
    """returns (log scale, complex mantissa)"""
    if m==0 or k==0: return 0.,1+0j
    A,a=P(m);B,b=P(k)
    L=np.array([[gcd(i,j)*np.log(1+z**(i*j//gcd(i,j))+0j) for j in range(1,k+1)] for i in range(1,m+1)])
    AL=A@L; sc=-1e300; tot=0j
    for s in range(0,len(B),2000):
        E=AL@B[s:s+2000].T+a[:,None]+b[None,s:s+2000]
        M=E.real.max(); t=np.exp(E-M).sum()
        if M>sc: tot=tot*np.exp(sc-M)+t if sc>-1e299 else t; sc=M
        else: tot+=t*np.exp(M-sc)
    return sc,tot
def logV(n,z):
    T=[logU(m,n-m,z) for m in range(n+1)]; M=max(t[0] for t in T)
    return M,sum(t[1]*np.exp(t[0]-M) for t in T)
# second method: homogeneous symmetric functions, high precision
def U2(m,k,z):
    A,_=P(k); tot=mpc(0)
    for row in A:
        zl=mpf(1); 
        for j,kj in enumerate(row,1): zl*=mpf(j)**int(kj)*factorial(int(kj))
        p=[None]+[mp.fprod((1+z**(r*j//gcd(r,j)))**(gcd(r,j)*int(kj)) for j,kj in enumerate(row,1) if kj) for r in range(1,m+1)]
        h=[mpc(1)]
        for q in range(1,m+1): h.append(sum(p[r]*h[q-r] for r in range(1,q+1))/q)
        tot+=h[m]/zl
    return tot
def labelled(n,z,strict=True):
    """posets of height exactly 2 (bottom = minimal elements)"""
    w=1+z; return sum(comb(n,m)*(w**m-1)**(n-m) for m in range(1,n))
def rates(b): return {r:np.log(abs(2*np.cos(r*b*pi))+1e-300)/r for r in (1,2,3)}
def a_R(k,R):  # log of  #{t in S_k: t^R=1}/k!
    from scipy.special import logsumexp
    return logsumexp([-(p and lgamma(p+1))-((k-p)//R)*log(R)-lgamma((k-p)//R+1) for p in range(k%R,k+1,R)])
def predV(n,b):
    """leading asymptotic form (theorem 2)"""
    rt=rates(b); R=max(rt,key=rt.get); z=mp.expjpi(-2*mpf(b)); lam=complex(mp.log(1+z**R)/R)
    if R==1: T=[(lam*m*(n-m)-lgamma(m+1)-lgamma(n-m+1)) for m in range(n+1)]; f=1
    else: T=[(lam*m*(n-m)-(m//R)*log(R)-lgamma(m//R+1)+a_R(n-m,R)) for m in range(0,n+1,R)]; f=2
    M=max(t.real for t in T); return R,M,f*sum(np.exp(t-M) for t in T)
if __name__=="__main__":
    import itertools
    z=mp.expjpi(-2*mpf('0.41')); zc=complex(z)
    # brute force posets of height<=2, n=5: labelled, and one per class
    n=5; lab=mpc(0); seen=set(); once=mpc(0); perms=list(itertools.permutations(range(n)))
    prs=[(i,j) for i in range(n) for j in range(n) if i!=j]
    for r in range(0,7):
        for c in itertools.combinations(prs,r):
            if {a for a,_ in c}&{b for _,b in c}: continue
            if r: lab+=z**r
            key=min(tuple(sorted((p[a],p[b]) for a,b in c)) for p in perms) if c not in seen else None
            if key is not None and key not in seen: seen.add(key); once+=z**r
    s=logV(5,zc); s4=logV(4,zc)
    print("n=5 brute labelled",mp.nstr(lab,10)," formula",mp.nstr(labelled(5,z),10))
    print("n=5 brute once   ",mp.nstr(once,10)," formula",s[1]*np.exp(s[0])-s4[1]*np.exp(s4[0]),"classes",len(seen))
    for m,k in ((9,8),(12,13)):
        x=logU(m,k,zc); y=U2(m,k,z); print("U",m,k,"methods agree to",abs(complex(x[1]*mp.exp(x[0])/y)-1))
    N=[int(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else [10,20,30,40]
    for b in (0.30,0.36,0.40,0.45,0.50,0.55,0.63):
        rt=rates(b)
        for n in N:
            M,t=logV(n,np.exp(-2j*pi*b)); H=M; M1,t1=logV(n-1,np.exp(-2j*pi*b)); Hn=t-t1*np.exp(M1-M)
            R,Mp,tp=predV(n,b); L=labelled(n,mp.expjpi(-2*mpf(str(b))))
            print("beta/pi %.2f n %d  log2|once|=%.2f (R=%d; ratio to theorem %.4f arg %.3f; leading rate %.4f n^2)  log2|labelled|=%.2f  vs log2 n!=%.1f"%(b,n,(M+np.log(abs(Hn)))/log(2),R,abs(t/tp)*np.exp(M-Mp),np.angle(t/tp),max(rt.values())/4/log(2),float(mp.log(abs(L),2)) if abs(L)>0 else -999,lgamma(n+1)/log(2)),flush=True)
