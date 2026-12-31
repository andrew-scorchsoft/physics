"""Independent D348 RR stripped cell checks (no full string sewing simulation)."""
import numpy as np
import mpmath as m
from itertools import product
from functools import reduce

I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
kron=lambda xs:reduce(np.kron,xs)
G=[]
for j in range(5):
    G.extend(kron([Z]*j+[P]+[I]*(4-j)) for P in (X,Y))
for i in range(10):
    for j in range(10):
        assert np.array_equal(G[i]@G[j]+G[j]@G[i],2*(i==j)*np.eye(32))
C=reduce(np.matmul,G[1::2]); Ci=C.conj().T
weights=tuple(tuple(1-2*b for b in bits) for bits in product((0,1),repeat=5))
for j in range(10):
    L=C@G[j]; U=G[j]@Ci
    assert np.array_equal(L,L.T)
    assert np.array_equal(L@U,np.eye(32))
    for i,row in enumerate(L):
        ks=np.nonzero(row)[0]; assert len(ks)==1
        k=ks[0]
        assert L[i,k]*U[k,i]==1
        assert all(weights[i][n]==weights[k][n] if n==j//2 else weights[i][n]==-weights[k][n] for n in range(5))
print('Clifford cocycles: each contracted monomial contributes +1; correct charge pattern')

m.mp.dps=45
for ch in (-1,1):
    for s1,s2 in product((-1,1),repeat=2):
        rows=[(i,a) for i,a in enumerate(weights) if np.prod(a)==ch and a[0]==s1]
        assert len(rows)==8
        for th in (m.mpf('.05'),m.mpf('.7'),m.pi/2,m.mpf('2.7'),m.pi):
            avg=sum(m.exp(.5j*s2*a[1]*(th-m.pi)) for _,a in rows)/len(rows)
            assert abs(avg-m.sin(th/2))<m.mpf('1e-40')
print('All spin weights give DD-normalized sin(theta/2) factor')

# Use v argument 2pi-theta, not principal negative argument, for sqrt.
# Test radial endpoint sign from the normalized spin/fermion correlation.
eps=m.mpf('1e-18'); u=-eps; v=-1
su=1j*m.sqrt(eps); sv=1j
F=(sv/su+su/sv)/(2*(v-u))
# Here naive v-u is negative and using u=-eps, v=-1 gives negative factor;
# sqrt u times F = -i/2 + O(eps), matching 1/(2 sqrt v).
assert abs(su*F+0.5j)<1e-16
print('DD endpoint radial order sign: -i/2')

for th in (.1,.5,1.,2.,3.):
    th=m.mpf(th); a=m.mpf('1.3'); kn=2; km=3
    z=m.exp(1j*th); v=m.exp(1j*(2*m.pi-th)); rootz=m.exp(.5j*th); rootv=m.exp(.5j*(2*m.pi-th))
    Tn=-a*kn/2*(1/rootz-1/rootv); Td=-a*km/2*(1/z-1/v)
    spin=kn/km*(-.5j)*m.sin(th/2)
    # use m.mpf ratio to avoid Python rounding
    spin=m.mpf(kn)/km*(-.5j)*m.sin(th/2)
    assert abs(Tn/Td*spin-m.mpf(kn*kn)/(4*km*km))<m.mpf('1e-40')
print('Mixed RR to pure angular ratio pass')
for Q in map(m.mpf, ['-1.7','-.3','0','.2','.6']):
    val=2/m.pi*m.quad(lambda x:m.sin(x)**(-Q),[0,.5,m.pi/2])
    H=m.gamma((1-Q)/2)/(m.sqrt(m.pi)*m.gamma(1-Q/2))
    assert abs(val-H)<m.mpf('1e-16')
    print('H',Q,m.nstr(H,12))
print('Independent beta integral passes')

# Explicit branch monodromy reconciliation, for the dotted convention (+,-) or (-,+).
for s1,s2 in ((1,-1),(-1,1)):
    for first in (0,1):
        t=[s1,s2]; t[first]*=-1
        for b in weights:
            # RR first-plane charge matching: beta in the flipped plane equals the original spin.
            if b[first]!=(s1,s2)[first]: continue
            tb=(t[0]*b[0]+t[1]*b[1])/4
            is_dotted=b[0]!=b[1]
            assert tb==(0 if is_dotted else -.5)
            assert abs(np.exp(2j*np.pi*tb)-(1 if is_dotted else -1))<1e-14
# A relative D3 reflection with dotted weight +: gamma volume chirality convention.
D3=G[0]@G[1]@G[2]@G[3]
P=np.diag([int(np.prod(a)==1) for a in weights])
for j in range(10):
    for k in range(10):
        assert np.trace(P@G[j]@D3@G[k])==0
print('Exact DD branch/UHP reflection and pure D3 RR one-vector trace checks pass')
