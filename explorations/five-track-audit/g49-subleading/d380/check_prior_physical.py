from collections import Counter
from itertools import product
import math

def ribbon_decomp(chains):
    # Three paths from U to V, carrying ordered external vertices.
    # Planar reference orientation around U=(rail_0,rail_1,rail_2),
    # and V reversed. Each external attachment vertex has cyclic order
    # (previous,next,external), independent of core.
    nb={'U':[],'V':[]}; tags={}
    for i,legs in enumerate(chains):
        ids=['U']+[f'v{k}' for k in legs]+[f'e{i}']*0+['V']
        # if edge U-V, no issue other edges have vertices for these graphs
        nb['U'].append(ids[1]);nb['V'].append(ids[-2])
        for j,k in enumerate(legs,1):
            nb[ids[j]]=[ids[j-1],ids[j+1],str(k)]
            nb[str(k)]=[ids[j]]
    nb['V'].reverse()
    vs=[a for a in nb if len(nb[a])==3]
    counts=Counter(); details=[]; sidecounts=Counter()
    def canon(xs):return min(tuple(xs[i:]+xs[:i]) for i in range(len(xs))) if xs else ()
    for bits in product((0,1),repeat=len(vs)):
        r={a:list(reversed(ns)) if a in vs and bits[vs.index(a)] else ns for a,ns in nb.items()}
        perm={(u,v):(v,r[v][(r[v].index(u)+1)%len(r[v])]) for u,ns in r.items() for v in ns}
        seen=set();faces=[]
        for e in perm:
            if e in seen:continue
            x=e;w=[]
            while x not in seen:
                seen.add(x)
                if x[0].isdigit(): w.append(int(x[0]))
                x=perm[x]
            faces.append(canon(w))
        # Recover the local boundary tangent direction from the actual face
        # walk at the external leaf, independent of the algebraic sign.
        tangent=[]
        for chain in chains:
            path=['U']+[f'v{k}' for k in chain]+['V']
            for j,k in enumerate(chain,1):
                at=path[j]
                # Face entering the attachment from the previous rail
                # and leaving it via the external leaf is positively
                # oriented along the underlying U->V rail.
                plus=perm[(path[j-1],at)]==(at,str(k))
                minus=perm[(path[j+1],at)]==(at,str(k))
                assert plus != minus
                tangent.append(1 if plus else -1)
        assert len(tangent)==4
        word=tuple(sorted(faces))
        counts[word]+=(-1)**sum(bits)
        sidecounts[word]+=math.prod(tangent)
        details.append((bits,word,(-1)**sum(bits)))
    return counts,details,sidecounts
# Independent direct matrix commutator contraction; dual basis E_ij/E_ji
# avoids SU(N) completeness bookkeeping because identity decouples.
import numpy as np

def matrix_contraction(chains, ext):
    N=ext[1].shape[0]
    paths=[['U']+[f'v{k}' for k in legs]+['V'] for legs in chains]
    edges=[(u,v) for path in paths for u,v in zip(path,path[1:])]
    nb={'U':[(0,paths[i][1]) for i in range(3)],'V':[(0,paths[i][-2]) for i in reversed(range(3))]}
    for i,legs in enumerate(chains):
        path=paths[i]
        for j,k in enumerate(legs,1):
            nb[path[j]]=[(0,path[j-1]),(0,path[j+1]),(1,k)]
    tensors=[];indices=[]
    basis=np.eye(N*N,dtype=np.int64).reshape(N*N,N,N)
    for vertex, entries in nb.items():
        ordered={};labs=[]
        for j,(is_ext,who) in enumerate(entries):
            if is_ext: ordered[j]=ext[who][None]
            else:
                e=(vertex,who) if (vertex,who) in edges else (who,vertex)
                idx=edges.index(e)
                ordered[j]=basis if e[0]==vertex else basis.transpose(0,2,1)
                labs.append((j,idx))
        X,Y,Z=[ordered[i] for i in range(3)]
        value=np.einsum('aij,bjk,cki->abc',X,Y,Z)-np.einsum('aij,cjk,bki->abc',X,Z,Y)
        for j,(is_ext,_) in reversed(list(enumerate(entries))):
            if is_ext: value=np.squeeze(value,axis=j)
        tensors+=[value]
        indices+=[[i for j,i in labs]]
    args=[]
    for t,i in zip(tensors,indices):args.extend([t,i])
    return np.einsum(*args,[],optimize=True).item()

def polynomial(counts,ext):
    N=ext[1].shape[0]
    def tr(word):
        M=np.eye(N,dtype=np.int64)
        for a in word:M=M@ext[a]
        return int(np.trace(M))
    return sum(c*math.prod(tr(face) for face in faces) for faces,c in counts.items())

P=((1,2),(4,3),())
NP=((2,),(1,),(4,3))
expectedP={
    ((),(),(1,2,3,4)):1,((),(),(1,4,3,2)):1,
    ((),(1,2),(3,4)):6,
    ((1,2,3,4),):2,((1,2,4,3),):2,((1,3,2,4),):-4,
    ((1,3,4,2),):2,((1,4,2,3),):-4,((1,4,3,2),):2,
}
expectedNP={
    ((),(1,2),(3,4)):4,((),(1,3),(2,4)):-2,((),(1,4),(2,3)):-2,
    **{k:v for k,v in expectedP.items() if len(k)==1},
}
for chains, sign, expected in [(P,1,expectedP),(NP,-1,expectedNP)]:
    counts,details,sidecounts=ribbon_decomp(chains)
    reduced={k:sign*v for k,v in counts.items() if all(len(w)!=1 for w in k) and v}
    assert reduced == expected, (chains,reduced)
    # Fixed attachment rotations: two core reversals produce handle vs pants;
    # in each group, signed topology ratio is exactly minus.
    for att in product((0,1),repeat=4):
        group=[(len(faces),s) for bits,faces,s in details if bits[2:]==att]
        assert len(group)==4
        h=[s for n,s in group if n==1];p=[s for n,s in group if n==3]
        assert len(h)==len(p)==2 and h[0]==h[1]==-p[0]==-p[1]
    # All trace coefficients differ from the signed boundary integral
    # only by a single factor for each topology in this common rail chart.
    assert all(c == (1 if len(f)==3 else -1)*sidecounts[f] for f,c in counts.items())
    if chains==P:
        assert counts[((),(),(1,2,3,4))]==sidecounts[((),(),(1,2,3,4))]==1
        assert counts[((1,2,3,4),)]==2 and sidecounts[((1,2,3,4),)]==-2
    # U(1) decoupling must include singleton traces, absent in BRY SU(N).
    assert all(sum(v for f,v in counts.items() if len(f)==F)==0 for F in [1,3])
    # Check polynomial against the actual tensor contraction at N=2,3.
    for N in [2,3]:
        rng=np.random.default_rng(197+N)
        for _ in range(3):
            ext={a:rng.integers(-2,3,size=(N,N)) for a in range(1,5)}
            assert polynomial(counts,ext)==matrix_contraction(chains,ext), (chains,N)
print('BRY SU(N) planar/nonplanar routing trace polynomials, fixed core sign, independent matrix contractions and full U(1) decoupling: exact.')

# Exact Euclidean Clifford lift of six reflected coordinates, p=3.
# Integer real/imaginary entries; all matrix products here exact.
I=np.eye(32,dtype=complex)
creation=[]
for j in range(5):
    c=np.zeros((32,32),dtype=complex)
    for mask in range(32):
        if not (mask>>j)&1:
            c[mask|(1<<j),mask]=(-1)**((mask&((1<<j)-1)).bit_count())
    creation.append(c)
gam=[]
for c in creation:
    gam.extend([c+c.T,1j*(c-c.T)])
for i in range(10):
    for j in range(10):
        assert np.array_equal(gam[i]@gam[j]+gam[j]@gam[i],2*I if i==j else 0*I)
M=I.copy()
for i in range(4,10): M=M@gam[i]
assert np.array_equal(M@M,-I)
assert np.array_equal(M@M.conj().T,I)
for j in range(10):
    assert np.array_equal(M@gam[j]@M.conj().T,(1 if j<4 else -1)*gam[j])
for parity in (0,1):
    idx=[m for m in range(32) if m.bit_count()%2==parity]
    Ms=M[np.ix_(idx,idx)]
    assert np.array_equal(Ms@Ms,-np.eye(16))
    assert np.trace(Ms)==0  # eigenvalues +i, -i with equal multiplicities; det +1
    # Any closed doubled loop crosses the seam an even number of times;
    # the two transition functions are genuine inverses, not both M.
    for n in range(1,5):
        assert np.array_equal(np.linalg.matrix_power(Ms@Ms.conj().T,n),np.eye(16))
print('D3 Clifford reflection, chiral eigen multiplicities and inverse seam gluing: exact.')

# Radial degree BF: [d lambda] scales r^8, [d bar lambda] scales r^8,
# [dr] post Grassmann contraction scales r^3. Actual BM (3.19) scales
# r^(6+3-12)=r^-3. Total weight 16, radial density u^7 du at u=r^2.
import sympy as sp
u=sp.symbols('u',positive=True)
e=sp.symbols('eps',positive=True)
assert 8+8+3+6+3-12==16
assert sp.integrate(u**7*sp.exp(-u),(u,0,sp.oo))==sp.factorial(7)
tail=1-sp.exp(-e)*sum(e**j/sp.factorial(j) for j in range(8))
assert sp.series(tail,e,0,9)==e**8/sp.factorial(8)+sp.Order(e**9,e)
print('Actual genus-two pure-spinor tip cutoff weight u^7: exact incomplete gamma test.')
