import itertools as it
import sympy as s
from random import Random

pairs=list(it.combinations(range(4),2)); pair8=list(it.combinations(range(8),2))

def wedge(a,b): return a*b.T-b*a.T

def pf(P):return P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2]

def dual(P):
    D=s.zeros(4)
    for i,j in pairs:
        k,l=[x for x in range(4) if x not in [i,j]]
        D[i,j]=s.LeviCivita(i,j,k,l)*P[k,l];D[j,i]=-D[i,j]
    return D

def make(seed):
    rng=Random(seed)
    r=lambda:s.Matrix([rng.randrange(-3,4) for i in range(4)])
    cols = [r() for _ in range(8)]
    T=-sum((wedge(cols[2*i],cols[2*i+1]) for i in range(4)),s.zeros(4))
    # decomposes any 4x4 skew into two simple wedges: pivot 01

    if T[0,1]==0:raise ValueError("pivot zero")
    c=T[:,1]/T[0,1];d=-T[:,0]
    R=T-wedge(c,d)
    assert all(R[i,j]==0 for i,j in pairs if i<2)
    e=s.Matrix([0,0,1,0]);f=s.Matrix([0,0,0,R[2,3]])
    cols.extend([c,d,e,f]);L=s.Matrix.hstack(*cols)
    P=[wedge(*cols[2*i:2*i+2]) for i in range(6)]
    assert sum(P,s.zeros(4))==s.zeros(4) and all(pf(x)==0 for x in P)
    return L,P

def check(seed,verbose=True):
    L,P=make(seed)
    A=L[:,:4];B=L[:,4:]
    S=(-A.inv()*B).col_join(s.eye(8))
    assert L*S==s.zeros(4,8)
    channels=[];matrix=s.zeros(28)
    for tri in it.combinations(range(6),3):
        if 0 not in tri:continue
        pp=sum((P[i] for i in tri),s.zeros(4)); p2=pf(pp)
        if p2==0: return False
        ll=sum((L[:,2*i:2*i+2]*S[2*i:2*i+2,:] for i in tri),s.zeros(4,8))
        X=ll.T*dual(pp)*ll
        x=s.Matrix([X[i,j] for i,j in pair8])
        matrix+=x*x.T/p2
        channels.append((tri,p2,x))
    # Qbar as tangent translation of Grassmann quotient; coefficient action degree2→degree1
    for b in range(4):
        v=s.Matrix([(1 if j%2==0 else -1)*L[b,(j^1)] for j in range(12)])
        assert S*v[4:,:]==v
        D=s.zeros(8,28)
        for kk,(i,j) in enumerate(pair8): D[j,kk]=v[i+4];D[i,kk]=-v[j+4]
        res=D*matrix
        if verbose: print(seed,'Qbar component',b,'nonzero',sum(bool(x) for x in res), 'max',max(map(abs,res)))
        assert res==s.zeros(8,28), ('Ward failure',seed,b)
    print('PASS exact Ward seed',seed,'channels',len(channels))
    return True

if __name__=='__main__':
    # Required negative control: pole-only representative is NOT Qbar invariant.
    try:
        check(0)
    except AssertionError as exc:
        assert 'Ward failure' in str(exc)
        print('PASS negative control: pole-only ansatz rejected.')
    else:
        raise AssertionError('Raw pole-only ansatz unexpectedly Ward invariant')
