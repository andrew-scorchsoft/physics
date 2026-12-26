"""Referee check of Lemma 6 and Corollary 7's spectral ratio. Written without looking at the authors' code.
Part A: from first principles. List every maximal isotropic x, every chain p1,p2,... and every y, and build the operator.
Part B: exact rational eigenvalues of the dual polar scheme (up to 40 qubits), from its intersection numbers,
        after checking those numbers by brute force on 3 qubits."""
import itertools, sys
from fractions import Fraction as F
import numpy as np

def form(n):
    mask=(1<<n)-1
    return lambda u,v: (bin((u>>n)&v&mask).count('1')+bin((v>>n)&u&mask).count('1'))&1
def span(g):
    s={0}
    for v in g: s|={v^w for w in s}
    return frozenset(s)
def isotropic(n,k):
    f=form(n); level={frozenset([0])}
    for _ in range(k):
        level={frozenset(S|{v^w for w in S}) for S in level for v in range(1,4**n) if v not in S and all(f(v,w)==0 for w in S)}
    return sorted(level,key=sorted)
def nu(n,m): return F(2*(2**(n-1)-2**(n-m)),(2**(n-1)-1)*(2**(n-m)+1))
def gb(n,k):
    r=F(1)
    for i in range(k): r*=F(2**(n-i)-1,2**(i+1)-1)
    return r

print('A. Fix P on n qubits, list x,M,y containing it directly (no dividing out)')
for n in (2,3,4):
    f=form(n); P=1
    # maximal sets containing P, built directly in the big space
    lvl={span([P])}
    for _ in range(n-1):
        lvl={frozenset(S|{v^w for w in S}) for S in lvl for v in range(1,4**n) if v not in S and all(f(v,w)==0 for w in S)}
    X=sorted(lvl,key=sorted); idx=range(len(X))
    # subspaces M containing P
    subs={span([P])}
    for m in range(1,n+1):
        if m>1: subs={frozenset(S|{v^w for w in S}) for S in subs for v in range(1,4**n) if v not in S and all(f(v,w)==0 for w in S)}
        inc=np.array([[1.0 if M<=x else 0.0 for M in subs] for x in X])
        K=(inc/inc.sum(1,keepdims=True))@(inc/inc.sum(0,keepdims=True)).T   # x -> M -> y
        assert np.allclose(K,K.T) and np.allclose(K.sum(1),1)
        w=np.linalg.eigvalsh(K); 
        print(f' n={n} m={m} |x|={len(X)} |M|={len(subs)} second={w[-2]:.12f} smallest={w[0]:+.3e} nu={float(nu(n,m)):.12f}  diff={abs(w[-2]-float(nu(n,m))):.1e}')
    if n%2==0:
        A=np.array([[1.0 if len(x&y)==2**(n//2) else 0 for y in X] for x in X]); d=A.sum(1)
        w=np.linalg.eigvalsh(A/d[0]); r=max(abs(w[0]),abs(w[-2]))
        print(f' half-overlap graph n={n}: degree {d.min():.0f}..{d.max():.0f}, loops {int(np.trace(A))}, ratio {r:.12f}, 2^-n/2 = {2**(-n/2)}')

print('B. exact scheme eigenvalues')
def scheme(N):
    """eigenvalues P[i][j] of distance-i relation on eigenspace j, for Sp(2N,2) dual polar graph"""
    q=2; br=lambda k:2**k-1
    c=[br(i) for i in range(N+1)]; b=[2**(i+1)*br(N-i) for i in range(N+1)]; k=b[0]; a=[k-b[i]-c[i] for i in range(N+1)]
    P=[[None]*(N+1) for _ in range(N+1)]
    for j in range(N+1):
        th=2**(N-j+1)-1-2**j      # eigenvalue of A_1, checked below by the recurrence closing
        u=[1,th]
        for i in range(1,N): u.append(F((th-a[i])*u[i]-b[i-1]*u[i-1],c[i+1]))
        if N>0: assert (th-a[N])*u[N]-b[N-1]*u[N-1]==0
        for i in range(N+1): P[i][j]=u[i]
    return P
X3=isotropic(3,3); r=[[3-(len(x&y)).bit_length()+1 for y in X3] for x in X3]; r=np.array(r)
P3=scheme(3)
for i in range(4):
    got=sorted(set(np.round(np.linalg.eigvalsh((r==i).astype(float)),6))); assert np.allclose(got,sorted(set(float(z) for z in P3[i]))),(got,P3[i])
print(' formulae match brute force on 3 qubits (135 maximal sets)')
ok=True
for n in range(2,41):
    N=n-1; P=scheme(N); k=[P[i][0] for i in range(N+1)]
    L=lambda t: (lambda z: z)(__import__('math').prod(2**i+1 for i in range(1,t+1)))
    for m in range(1,n+1):
        # P(y|x) at overlap rank j = [j, m-1]/[N, m-1] / (number of maximal sets above M)
        wt=[ (gb(N-i,m-1)/gb(N,m-1)/L(N-m+1) if N-i>=m-1 else F(0)) for i in range(N+1)]
        ev=[sum(wt[i]*P[i][j] for i in range(N+1)) for j in range(N+1)]
        assert ev[0]==1
        if max(abs(e) for e in ev[1:])!=nu(n,m): ok=False; print('MISMATCH',n,m)
    if n%2==0:
        rr=max(abs(P[n//2][j])/k[n//2] for j in range(1,N+1))
        if rr!=F(1,2**(n//2)): ok=False; print('graph mismatch',n,rr)
print(' second eigenvalue == nu exactly for every m, n=2..40, and graph ratio == 2^(-n/2) exactly for even n:',ok)
print('C. order of drawing. Both orders give every flag P in M in x (then y above M) one constant weight, so they agree iff the constants do')
prod=__import__('math').prod
above=lambda t: prod(2**i+1 for i in range(1,t+1))              # maximal sets on t qubits
iso=lambda n,m: gb(n,m)*prod(2**(n-i)+1 for i in range(m))        # isotropic subspaces of rank m
for n,m in ((2,1),(2,2),(3,1),(3,2),(3,3),(4,2)): assert iso(n,m)==len(isotropic(n,m))
print(' uniform M,P,x,y versus uniform P,x,M,y agree for n<=12:',all(1/(iso(n,m)*(2**m-1)*above(n-m)**2)==1/((4**n-1)*above(n-1)*gb(n-1,m-1)*above(n-m)) for n in range(2,13) for m in range(1,n+1)))
