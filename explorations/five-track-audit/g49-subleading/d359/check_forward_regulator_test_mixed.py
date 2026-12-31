"""Exact momentum conserving six-point regulator and forward supersum components.
Conventions as in check_forward_ward: p=λ_1∧λ_2, s=Pf p.
"""
import sympy as s
from itertools import combinations
from check_forward_ward import wedge,pf,dual,pairs
E=s.eye(4);e=s.symbols('e');I=s.I
l1=[E[:,0],E[:,2]];l2=[E[:,1],E[:,3]]
l3=[s.Matrix([1,1,1,0]),s.Matrix([0,1,1,-2])]
P4=-sum([wedge(*l1),wedge(*l2),wedge(*l3)],s.zeros(4))
assert pf(P4)==0
l4=[P4[:,1]/P4[0,1],-P4[:,0]]
assert wedge(*l4)==P4
l5=[s.Matrix([2,3,1,4]),s.Matrix([1,-1,2,-1])];l6=[I*l5[0],I*l5[1]]
ls=[l1,l2,l3,l4,l5,l6]
P0=[wedge(*l) for l in ls]
assert sum(P0,s.zeros(4))==s.zeros(4) and all(pf(p)==0 for p in P0)
# two elementary symplectic shears; distributing recoil avoids a permanently on-shell external-leg pole.
ls[4][0]=ls[4][0]+e*ls[0][0]
ls[0][1]=ls[0][1]-e*ls[4][1]
ls[4][1]=ls[4][1]+e*ls[1][1]
ls[1][0]=ls[1][0]-e*ls[4][0]
P=[wedge(*l) for l in ls]
assert s.simplify(sum(P,s.zeros(4)))==s.zeros(4) and all(s.expand(pf(p))==0 for p in P)
# Six variables per R index: ext 1 two, ext 2 two, forward η two.
# Others off, η6=iη5. Qforward=O(e).
Q_i=[s.zeros(4,6) for i in range(6)]
from random import Random
rng=Random(793)
for i in range(4):
    Q_i[i][:,:4]=s.Matrix.hstack(*ls[i])*s.Matrix(2,4,[rng.randrange(-2,3) for _ in range(8)])
Q_i[4][:,4:]=s.Matrix.hstack(*ls[4]);Q_i[5][:,4:]=I*s.Matrix.hstack(*ls[5]);
Q=sum(Q_i,s.zeros(4,6)); Dext=Q[:,:4].det().subs(e,0); assert Dext!=0
assert all(s.simplify(v.subs(e,0))==0 for v in Q[:,4:]);

pairs6=list(combinations(range(6),2));
# coefficient of δ4(Q) times X_ij η_iη_j
weights={ij:(-1)**sum(i>j for i in range(6) if i not in ij for j in ij) * s.expand(Q[:,[i for i in range(6) if i not in ij]].det()) for ij in pairs6}
def top(X):return s.expand(sum(w*X[i,j] for (i,j),w in weights.items()))

def order(poly):
    poly=s.Poly(poly,e)
    return min(x[0] for x,c in poly.terms() if c) if poly else s.oo

r=s.zeros(4);same=[];split=[];res=0
for tri in combinations(range(6),3):
    if 0 not in tri:continue
    pp=sum((P[i] for i in tri),s.zeros(4));p2=s.expand(pf(pp))
    qq=sum((Q_i[i] for i in tri),s.zeros(4,6));X=qq.T*dual(pp)*qq
    n=top(X)
    val=s.cancel(n*n/p2)
    if (4 in tri)==(5 in tri):
        same.append((tri,order(n),order(p2),s.limit(val,e,0)))
    else:
        v=s.cancel(val).subs(e,0);split.append((tri,s.factor(v)))
        K=sum((P0[i] for i in tri if i<4),s.zeros(4))
        # if tri contains 5 use +ell; 6 use -ell
        ell=P0[4] if 4 in tri else P0[5]
        DD=pf(K+ell); KK=pf(K)
        assert s.simplify(v/Dext**2-(DD-KK)**2/DD)==0,(tri,v,DD,KK)
        res+= s.simplify(v/Dext**2 - KK**2/DD)
print('same-side (channel, order per R top, denominator order, full limit):',same)
assert len(same)==4 and all(num>=2 and den==1 and lim==0 for _,num,den,lim in same)
print('split count',len(split),'cancelled-propagator sum=',s.factor(res));assert res==0
# explicit contact: per R contraction of Qi^A Qi^B, including external δ factor
# δ4(Q) measures η^6 as above, so E contraction across the R's.
U=[]
for qi in Q_i:
    uv={}
    for A,B in pairs:
        uv[A,B]=s.expand(2*sum(w*(qi[A,i]*qi[B,j]-qi[A,j]*qi[B,i]) for (i,j),w in weights.items()))
    U.append(uv)
A22=s.factor(sum(s.LeviCivita(A,B,C,D)*U[i][A,B]*U[j][C,D] for i in range(6) for j in range(6) if i!=j for A,B in pairs for C,D in pairs))
print('A22 top soft regulator order',order(A22))
assert A22.subs(e,0)==0
print('All forward-channel exact checks passed.')
