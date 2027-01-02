import itertools as it
import sympy as S
I=S.I
def eps(*v):
    if len(set(v))!=len(v):return 0
    return (-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
eta=[];etab=[]
for a in range(3):
    E=S.zeros(4);B=S.zeros(4)
    for i in range(3):
        for j in range(3):E[i,j]=B[i,j]=eps(a,i,j)
        E[3,i]=int(a==i);E[i,3]=-int(a==i)
        B[3,i]=-int(a==i);B[i,3]=int(a==i)
    eta.append(E);etab.append(B)
Sig=eta+[I*M for M in etab];barSig=[-M for M in eta]+[I*M for M in etab]
# Chosen dotted-scalar supercharge ξ_(1,1)=ξ_(2,2)=1; overall phase irrelevant.
xi=S.zeros(2,4);xi[0,0]=xi[1,1]=1
Q=S.zeros(6,8)
for a,b,B in it.product(range(6),range(2),range(4)):
    Q[a,4*b+B]=sum(xi[aa,A]*eps(aa,b)*Sig[a][A,B] for aa in range(2) for A in range(4))
print("Qchi rank",Q.rank(),"left null",Q.T.nullspace())
assert Q.rank()==5
v=Q.T.nullspace()[0];assert S.simplify((v.T*v)[0])==0
# Qchi term of Dχλλ, independent of Qλ; three triplet basis tensors.
Ts=[S.Matrix([[1,0],[0,0]]),S.Matrix([[0,1],[1,0]]),S.Matrix([[0,0],[0,1]])]
for t,T in enumerate(Ts):
    P={}
    for a,l,b,c,A,B in it.product(range(6),range(8),range(2),range(2),range(4),range(4)):
        tup=(l,4*b+A,4*c+B);k=tuple(sorted(tup))
        z=Q[a,l]*T[b,c]*barSig[a][A,B]*eps(*tup)
        if z:P[k]=P.get(k,0)+z
    P={k:S.simplify(z) for k,z in P.items() if S.simplify(z)!=0}
    print("triplet",t,"nonzero cubic coeffs",P)
    assert P
