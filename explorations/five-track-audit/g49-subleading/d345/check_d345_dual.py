"""Exact polynomial identities for Compagnin--Schachner 2612.31208 (3.21).

No string worldsheet solver: this certifies the specified local four-open
derivative contractions in their disk representative on arbitrary Maxwell
first jets, together with a separately labelled off-shell selfdual-only jet.
"""
from itertools import combinations, permutations, combinations_with_replacement
from collections import defaultdict
import numpy as np
import sympy as sp

# eta+/- conventions: eta_i,0j=delta_ij and eta_i,jk=+-epsilon_ijk.
eta=np.zeros((3,4,4),dtype=np.int64)
for i in range(3):
    eta[i,0,i+1]=1; eta[i,i+1,0]=-1
for perm in permutations(range(3)):
    eta[perm[0],perm[1]+1,perm[2]+1]=(-1)**sum(perm[j]>perm[k] for j in range(3) for k in range(j+1,3))
etam=eta.copy(); etam[:,1:,1:]*=-1

def closed_basis(eta):
    rows=[]
    for a,b,c in combinations(range(4),3):
        row=np.zeros((4,3),dtype=np.int64)
        row[a]+=eta[:,b,c]; row[b]+=eta[:,c,a]; row[c]+=eta[:,a,b]
        rows.append(row.ravel())
    B=sp.Matrix(rows)
    assert B.rank()==4
    basis=np.array([np.array(vec,dtype=np.int64).reshape(4,3) for vec in B.nullspace()])
    assert len(basis)==8
    return basis

bp,bm=closed_basis(eta),closed_basis(etam)
def jet(L,eta): return np.einsum('ai,ibc->abc',L,eta)
D=np.stack([jet(L,eta) for L in bp]+[jet(L,etam) for L in bm])

def M(a,b): return np.einsum('abc,abd->cd',a,b)
def N(a,b): return np.einsum('cez,dez->cd',a,b)
def K(a,b): return np.einsum('abc,bcz->az',a,b)
def mm(a,b): return a@b.T
def bilinear(fn,basis,i,j): return fn(basis[i],basis[j])+(fn(basis[j],basis[i]) if i!=j else 0)
def product_coeff(P,Q):
    ans=defaultdict(int)
    for indices,p in P.items():
        for jndices,q in Q.items():
            ans[tuple(sorted(indices+jndices))]+=int(np.sum(p*q))
    return {key:v for key,v in ans.items() if v}
def add(*terms):
    ans=defaultdict(int)
    for c,term in terms:
        for key,v in term.items(): ans[key]+=c*v
    return {key:v for key,v in ans.items() if v}
def coeffs(D):
    pairs=list(combinations_with_replacement(range(len(D)),2))
    P=[{(i,j):bilinear(fn,D,i,j) for i,j in pairs} for fn in (M,N,K)]
    c1=product_coeff(P[0],P[1]); c2=product_coeff(P[0],P[0]); c3=product_coeff(P[2],P[2])
    return add((-2,c1),(4,c2),(-4,c3))
def gram_coeff(B,s):
    return {(i+s,j+s):bilinear(mm,B,i,j) for i,j in combinations_with_replacement(range(len(B)),2)}
A,B=gram_coeff(bp,0),gram_coeff(bm,8)
actual=coeffs(D)
expected=add((16,product_coeff({k:np.trace(v) for k,v in A.items()},{k:np.trace(v) for k,v in B.items()})),(32,product_coeff(A,B)))
assert actual==expected
# Verify all quartic coefficients, including absent ones.
total_monomials=len(list(combinations_with_replacement(range(16),4)))
print("exact closed +/- jet identity verified",total_monomials,"quartic monomials; nonzero =",len(actual))
assert all(sum(i<8 for i in p)==2 for p in actual)

def terms(D):
    m=M(D,D);n=N(D,D);k=K(D,D)
    return (-2*int(np.sum(m*n)),4*int(np.sum(m*m)),-4*int(np.sum(k*k)))
L=np.zeros((4,3),dtype=np.int64);L[1,0]=1;L[2,1]=-1
Dp,Dm=jet(L,eta),jet(L,etam)
assert terms(Dp)==(-32,64,-32)
assert sum(terms(Dp+Dm))==128
print("paper static check",terms(Dp),"mixed same jets",sum(terms(Dp+Dm)))

# Offshell selfdual-only first jets: use arbitrary 12 entries, not necessarily F=dA.
off=np.eye(12,dtype=np.int64).reshape(12,4,3)
Do=np.stack([jet(l,eta) for l in off])
actual_off=coeffs(Do)
# Fit-independent exact identity from divergence split, confirmed by polynomial coefficients.
pairs=list(combinations_with_replacement(range(12),2))
Aoff=gram_coeff(off,0)
# Q=L^T L; C=l_i^T l_j
def colgram(a,b): return a.T@b
Qoff={(i,j):bilinear(colgram,off,i,j) for i,j in pairs}
Soff={k:np.trace(v) for k,v in Aoff.items()}
div=np.stack([np.einsum('ai,iag->g',L,eta) for L in off])
Db={(i,j):div[i]@div[j]*(1 if i==j else 2) for i,j in pairs}
Dmat={(i,j):np.outer(div[i],div[j])+(np.outer(div[j],div[i]) if i!=j else 0) for i,j in pairs}
expected_off=add((2,product_coeff(Soff,Soff)),(-4,product_coeff(Qoff,Qoff)),(8,product_coeff(Soff,Db)),(-8,product_coeff(Aoff,Dmat)),(-2,product_coeff(Db,Db)))
assert actual_off==expected_off
print("exact arbitrary selfdual-only jet diagnostic verified",len(list(combinations_with_replacement(range(12),4))),"quartic monomials")
L=np.zeros((4,3),dtype=np.int64);L[0,0]=1
print("unclosed selfdual-only jet example",terms(jet(L,eta)),"sum",sum(terms(jet(L,eta))))

# Explicit conserved complex-null 4-wave test, with two helicities each.
ks=np.array([[1,1j,0,0],[1,-1j,0,0],[-1,0,1j,0],[-1,0,-1j,0]],dtype=complex)
assert np.allclose(ks.sum(axis=0),0)
assert all(abs(k@k)<1e-14 for k in ks)
waves=[]
for i,k in enumerate(ks):
    candidates=(np.array([0,0,1,1j]),np.array([0,0,1,-1j])) if i<2 else (np.array([0,1,0,1j]),np.array([0,1,0,-1j]))
    e=next(e for e in candidates if np.allclose(np.outer(k,e)-np.outer(e,k),np.einsum('i,ijk->jk',np.einsum('ijk,jk->i',eta if i<2 else etam,np.outer(k,e)-np.outer(e,k))/4,eta if i<2 else etam)))
    F=np.outer(k,e)-np.outer(e,k); Dwave=1j*np.einsum('a,bc->abc',k,F)
    assert abs(e@k)<1e-14
    waves.append((F,Dwave))
def disk4(F,D):
    return 512*(-2*np.sum(M(D,D)*N(D,D))+4*np.sum(M(D,D)**2)-4*np.sum(K(D,D)**2))
def dbi4(F,D):
    return np.sum(F**2)**2/32-np.trace(F@F@F@F)/8
def multilin(fn,waves):
    total=0j
    for m in range(16):
        F=sum((waves[j][0] for j in range(4) if (m>>j)&1),np.zeros((4,4),dtype=complex))
        D=sum((waves[j][1] for j in range(4) if (m>>j)&1),np.zeros((4,4,4),dtype=complex))
        total+=(-1)**(4-m.bit_count())*fn(F,D)
    return total
vdb=multilin(dbi4,waves); vd=multilin(disk4,waves)
stu=[-((ks[0]+ks[j])@(ks[0]+ks[j])) for j in [1,2,3]]
print("conserved complex null waves: s,t,u",stu,"DBI coefficient",vdb,"Delta4",vd,"ratio",vd/vdb)
assert vdb!=0 and abs(vd/vdb-(-1024*sum(x*x for x in stu)))<1e-10
print("actual 3.21/3.22 conserved null-wave ratio passed")
