import numpy as np
from itertools import permutations,product
# Real octonion multiplication; Fano triples chosen consistently.
triples=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
def mul(i,j):
    if i==0:return 1,j
    if j==0:return 1,i
    if i==j:return -1,0
    for a,b,c in triples:
        for x,y,z in [(a,b,c),(b,c,a),(c,a,b)]:
            if (i,j)==(x,y):return 1,z
            if (i,j)==(y,x):return -1,z
    raise ValueError()
gam=[np.zeros((8,8),int) for i in range(7)]
for i,g in enumerate(gam,1):
    for j in range(8):
        s,z=mul(i,j);g[z,j]=s
gam.append(np.eye(8,dtype=int))
for i,j in product(range(8),repeat=2):
    assert np.array_equal(gam[i]@gam[j].T+gam[j]@gam[i].T,2*(i==j)*np.eye(8))
MV=np.diag([-1]*4+[1]*4)
MS=gam[0]@gam[1].T@gam[2]@gam[3].T
MD=gam[0].T@gam[1]@gam[2].T@gam[3]
for I in range(8):
    assert np.array_equal(MS@gam[I]@MD.T,MV[I,I]*gam[I])
print('MV,MS,MD trace',np.trace(MV),np.trace(MS),np.trace(MD))
# Build dynamical Q generators on one-particle V+S; normalized.
Q=[]
for a in range(8):
    B=np.array([g[:,a] for g in gam])
    Q.append(np.block([[np.zeros((8,8),int),B],[B.T,np.zeros((8,8),int)]]))
for i,j in product(range(8),repeat=2):
    assert np.array_equal(Q[i]@Q[j]+Q[j]@Q[i],2*(i==j)*np.eye(16))
R=np.block([[MV,np.zeros((8,8),int)],[np.zeros((8,8),int),MS]])
par=np.diag([1]*8+[-1]*8)
# eigenvectors via exact integer projector basis, scale each to unit.
ev,vec=np.linalg.eigh(MD)
U=vec[:,ev>0]
Qc=[sum(U[a,i]*Q[a] for a in range(8)) for i in range(4)]
for qq in Qc: assert np.max(np.abs(R@qq-qq@R))<1e-9
qtop=Qc[0]@Qc[1]@Qc[2]@Qc[3]
for s in [-1,1]:
    P=(np.eye(16)+s*R)/2
    print('R=',s,'dim',np.trace(P),'quadratic',np.trace(par@P@Qc[0]@Qc[1]),'quartic',np.trace(par@P@qtop))
# Opposite active angles in two NN planes. All matrices in conventions above.
K_S=gam[0]@gam[1].T-gam[2]@gam[3].T
K_D=gam[0].T@gam[1]-gam[2].T@gam[3]
K_V=np.zeros((8,8),int)
for I,J in [(0,1),(2,3)]:
    # Extract generator from differentiated triality identity
    for k in [I,J]:
        for l in [I,J]:
            K_V[k,l]=np.trace((K_S@gam[l]-gam[l]@K_D)@gam[k].T)//8
K=np.block([[K_V,np.zeros((8,8),int)],[np.zeros((8,8),int),K_S]])
K_cl=sum(K_D[i,j]*Q[i]@Q[j] for i,j in product(range(8),repeat=2))//4
assert np.array_equal(K,K_cl) or np.array_equal(K,-K_cl), (K,K_cl)
assert np.array_equal(R@K,K@R)
for q in Qc:
    assert abs(np.trace(par@K@q))<1e-10
for i,j in product(range(4),repeat=2):
    assert abs(np.trace(par@Qc[i]@Qc[j]))<1e-10
# Independent maximal winding trace parity test for the active flux generator.
def rot(i,j):
    V=np.zeros((8,8),int); V[i,j]=1; V[j,i]=-1
    S= gam[i]@gam[j].T/2
    D= gam[i].T@gam[j]/2
    for I in range(8):
        assert np.max(np.abs(S@gam[I]-gam[I]@D-sum(V[J,I]*gam[J] for J in range(8))))<1e-10
    return V,S,D
for sign in (-1,1):
    V,S,D=tuple(x+sign*y for x,y in zip(rot(0,1),rot(2,3)))
    K=np.block([[V,np.zeros((8,8))],[np.zeros((8,8)),S]])
    print('sign', sign,'D on lifted',U.T@D@U)
    assert np.max(np.abs(R@K-K@R))<1e-9
    print('pure quadratic Str K²:',[(m,np.trace(par@np.linalg.matrix_power(R,m)@K@K)) for m in (0,1)])
    for i,j in permutations(range(4),2):
        if i>j:continue
        C=Qc[i]@Qc[j]-Qc[j]@Qc[i]
        for m in (0,1):
            val=np.trace(par@np.linalg.matrix_power(R,m)@K@C)
            if abs(val)>1e-9: print('mixed',i,j,'m',m,'val',val)
            if m==0: assert abs(val)<1e-9
    for m in (0,1):
        val=np.trace(par@np.linalg.matrix_power(R,m)@K@K)
        if m==0: assert abs(val)<1e-9
print('Parity: every pure/mixed even-winding trace zero under both sign choices.')
