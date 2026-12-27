# Phase 1, claims 1 and 2. Burnside for unlabelled height<=2 posets; brute-force check; growth.
import numpy as np, itertools, math
from math import gcd, lgamma, log, pi
def parts(n,m=None):
    if m is None: m=n
    if n==0: yield {}; return
    for k in range(min(n,m),0,-1):
        for r in range(n//k,0,-1):
            for p in parts(n-r*k,k-1):
                q=dict(p); q[k]=r; yield q
P={}
def setup(n):
    if n in P: return P[n]
    L=list(parts(n)); M=np.zeros((len(L),n+1)); w=np.zeros(len(L))
    for i,p in enumerate(L):
        for k,r in p.items(): M[i,k]=r; w[i]-=r*log(k)+lgamma(r+1)
    P[n]=(M,w); return P[n]
def B(a,b,beta,scale):
    # returns B(a,b)*exp(-scale)
    if a==0 or b==0: return math.exp(-scale)
    Ma,wa=setup(a); Mb,wb=setup(b)
    z=np.exp(-2j*beta)
    X=np.zeros((a+1,b+1),complex)
    for i in range(1,a+1):
        for j in range(1,b+1):
            g=gcd(i,j); v=1+z**(i*j//g)
            X[i,j]=g*(np.log(v) if abs(v)>1e-13 else -1e4)
    E=Ma@X@Mb.T+wa[:,None]+wb[None,:]-scale
    return np.exp(E).sum()
def H(n,beta,scale):
    s=sum(B(a,n-a,beta,scale) for a in range(n+1))
    if n: s-=sum(B(a,n-1-a,beta,scale) for a in range(n))
    return s
def brute(n,beta):
    # canonical forms of height<=2 posets on n points
    z=np.exp(-2j*beta); seen=set(); tot=0; lab=0
    prs=[(i,j) for i in range(n) for j in range(n) if i!=j]
    perms=list(itertools.permutations(range(n)))
    def rec(k,E,dn,up):
        if k==len(prs): yield frozenset(E); return
        yield from rec(k+1,E,dn,up)
        i,j=prs[k]
        if i not in up and j not in dn: yield from rec(k+1,E+[(i,j)],dn|{i},up|{j})
    for E in rec(0,[],frozenset(),frozenset()):
        lab+=z**len(E)
        if E in seen: continue
        for p in perms: seen.add(frozenset((p[i],p[j]) for i,j in E))
        tot+=z**len(E)
    return tot,lab
def Lab(n,beta):
    w=1+np.exp(-2j*beta)
    Pn=[sum(math.comb(k,a)*w**(a*(k-a)) for a in range(k+1)) for k in range(n+1)]
    return sum(math.comb(n,k)*(-1)**(n-k)*Pn[k] for k in range(n+1))
if __name__=="__main__":
    for n in range(1,6):
        for be in (1.1,1.3,pi/2):
            t,l=brute(n,be); print(n,be,abs(t-H(n,be,0)),abs(l-Lab(n,be)),"H",t)
    bs=np.linspace(pi/3,2*pi/3,400001)
    m=np.maximum(np.abs(2*np.cos(2*bs))**.5,np.abs(2*np.cos(3*bs))**(1/3)); i=m.argmin(); print("min max(g2,g3)",m[i],"at",bs[i], "g4max",2**.25)
    # leading asymptotics: E_r(a) J_r(b) (1+z^r)^(ab/r), for r|a (b any), plus mirror
    def lead(n,be,r,scale):
        z=np.exp(-2j*be); L=np.log(1+z**r)
        def J(b): # sum over tau^r=1 of 1/z_tau
            return sum(math.exp(-(m*log(r)+lgamma(m+1)+lgamma(b-r*m+1))) for m in range(b//r+1))
        def Ee(a): return math.exp(-(a//r*log(r)+lgamma(a//r+1)))
        s=0
        for a in range(n+1):
            b=n-a; ph=np.exp(L*a*b/r-scale)
            if a%r==0: s+=Ee(a)*J(b)*ph
            if b%r==0: s+=J(a)*Ee(b)*ph
            if a%r==0 and b%r==0: s-=Ee(a)*Ee(b)*ph
        return s
    for be in (pi/3,1.1,1.2,bs[i],1.3,1.45,pi/2,1.7):
        g2=abs(2*math.cos(2*be))**.5; g3=abs(2*math.cos(3*be))**(1/3); r=2 if g2>g3 else 3; g=max(g2,g3)
        print("beta %.4f g2 %.4f g3 %.4f target %.5f"%(be,g2,g3,log(g)/4))
        for n in (12,20,28,29,30,31,32,33,34,35,36,40,41):
            sc=n*n/4*log(g)
            h=H(n,be,sc); l=lead(n,be,r,sc)
            print("  n",n,"n^-2 log|H| %.5f"%((log(abs(h))+sc)/n**2),"H/lead",np.round(h/l,4),"|lab|^(1/n) %.3f"%(abs(Lab(n,be))**(1/n)))
