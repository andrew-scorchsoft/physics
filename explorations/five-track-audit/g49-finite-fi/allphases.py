"""Test all nonzero relative block coefficients by congruence of the fermionic pencil only.
Run with rank.py in this directory, packet in original location. No numerical rank thresholds.
"""
from pathlib import Path
exec(Path(__file__).with_name('rank.py').read_text().split('for q,ll in [')[0])
M=mat(1,1)
N=null(M)
labels=[(4,0,0),(2,0,2),(0,0,4),(0,4,0),(2,2,0),(0,2,2)]
polys=[]
for mon,c in Gpol.items():
    if max(mon)>=44: continue
    lab=tuple(sum(lo<=i<hi for i in mon) for lo,hi in ((0,12),(12,36),(36,44)))
    polys.append((labels.index(lab),mon,c))
def test(seed):
    u,v=np.random.default_rng(seed).integers(-3,4,(2,44))
    values=[]
    for t in range(4):
        x=u+t*v
        grad=np.zeros((6,44),dtype=np.int64)
        for j,mon,c in polys:
            for i,m in enumerate(mon):grad[j,m]+=c*np.prod(x[list(mon[:i]+mon[i+1:])])
        rhs=np.einsum('jm,mak->ajk',grad%p,N).reshape(72,48)%p
        A=np.tensordot(x,M,axes=1)
        k,R=rankreduce(np.column_stack((A,rhs)),72)
        assert k==72
        assert np.array_equal(A@R[:,72:]%p,rhs)
        values.append(R[:,72:])
    D=values[3]-3*values[2]+3*values[1]-values[0]
    assert (D.reshape(72,6,8).sum(axis=1)%p==0).all()
    return D
D=np.vstack([test(j) for j in [314159,314160,314161]])
k,R=rankreduce(D,48)
print('stacked necessary rank',k)
for i in range(0,k,8):
    print([(j//8,(v if v<=p//2 else v-p)) for j,v in enumerate(R[i]) if v])
assert k==40
assert (R[:40,:40]==np.eye(40,dtype=int)).all()
assert (R[:40,40:]==np.tile((p-1)*np.eye(8,dtype=int),(5,1))).all()
# Four real, orientation-preserving permutations on A move A=0 through all four labels.
# Under each, the six S matrices are permuted with signs, hence a real chi
# relabelling and identical transformation of theta, lambda, bar mu and mu.
signed=[]
for b in range(4):
    perm=[a^b for a in range(4)]
    signs=[]
    for s in Ss:
        z1=s[np.ix_(perm,perm)]
        h=[sign*(j+1) for j,v in enumerate(Ss) for sign in [1,-1] if np.array_equal(z1,v*sign)]
        assert len(h)==1
        signs+=h
    assert sorted(map(abs,signs))==[1,2,3,4,5,6]
    print('A xor',b,'gives',signs)
