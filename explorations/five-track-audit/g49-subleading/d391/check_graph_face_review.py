"""Independent Schur-complement, positive-cone and boundary-dimension audit.
Cycle basis is constructed by exact inversion of a reduced incidence matrix.
The finite random-graph tests are checks, not a proof.
"""
import random
from fractions import Fraction
import sympy as S
from scipy.optimize import linprog
import numpy as np

a,b1,b2,u,v,w=S.symbols('a b1 b2 u v w', real=True)
b=S.Matrix([b1,b2]); D=S.Matrix([[u,v],[v,w]])
M=S.BlockMatrix([[S.Matrix([[a]]),b.T],[b,D]]).as_explicit()
r=S.Matrix([a-1,b1,b2]); schur=a-(b.T*D.inv()*b)[0]
delta=(r.T*M.inv()*r)[0]
assert S.cancel(delta-(b.T*D.inv()*b)[0]-(a-1-(b.T*D.inv()*b)[0])**2/schur)==0
# Theta: shared collapsed coordinate x; optimise positive charged edge length.
t,t2,x=S.symbols('t t2 x', positive=True)
H=S.Matrix([[t+x,x],[x,t2+x]])
r=H*S.Matrix([1,0])-S.Matrix([1,0])
dt=(r.T*H.inv()*r)[0]
assert S.cancel(dt.subs(t,1-x+x*x/(t2+x))-x*x/(t2+x))==0
# m serial subdivisions share one cross row; rank 1 but m boundary measures.
y,B=S.symbols('y B',positive=True)
z=S.symbols('z',positive=True)
for m in range(1,6):
    answer=S.integrate(z**(m-1)/S.factorial(m-1)*S.exp(-S.pi*y*z*z/B),(z,0,S.oo))
    expected=S.gamma(S.Rational(m,2))/(2*S.factorial(m-1))*(B/(S.pi*y))**S.Rational(m,2)
    assert S.simplify(answer-expected)==0
assert S.simplify((S.integrate(z*S.exp(-S.pi*y*z*z/B),(z,0,S.oo)))-B/(2*S.pi*y))==0
# Explicit strict-interior charge-two theta.
H=S.Matrix([[S.Rational(3,4),S.Rational(1,4)],[S.Rational(1,4),S.Rational(3,4)]])
n=S.Matrix([1,1]);d=H*n
assert d==n and (n.T*d)[0]==2
rng=random.Random(391)
cases=0; nontrivial=0; colcount=0; signed=0; dependent=0
for _ in range(100):
    nv=rng.randint(2,8); L=rng.randint(2,5)
    tree=[(j,rng.randrange(j)) for j in range(1,nv)]
    chords=[(rng.randrange(nv),rng.randrange(nv)) for j in range(L)]
    edges=tree+chords
    E=len(edges)
    Bmat=S.zeros(nv,E)
    for i,(p,q) in enumerate(edges):
        Bmat[p,i]-=1; Bmat[q,i]+=1
    Bt=Bmat[:-1,:nv-1]; Bc=Bmat[:-1,nv-1:]
    assert abs(Bt.det())==1
    C=(-Bt.inv()*Bc).col_join(S.eye(L))
    assert Bmat*C==S.zeros(nv,L)
    for j in range(L):
        perm=[j]+[i for i in range(L) if i!=j]
        Cj=C[:,perm]
        f=Cj[:,0]
        assert all(abs(i)<=1 for i in f)
        cols=[Cj[e,1:].T*f[e] for e in range(E)]
        essential=[e for e in range(E) if any(cols[e])]
        # Fundamental chord edge is only in its unique cycle; all essential
        # edges are in a subset of the common spanning tree (a forest face).
        assert all(e<nv-1 for e in essential)
        cases+=1
        if not essential: continue
        nontrivial+=1; colcount+=len(essential)
        V=S.Matrix.hstack(*(cols[e] for e in essential))
        if any(x<0 for x in V):signed+=1
        if V.rank()<V.cols: dependent+=1
        # Find a strict dual separator. Recover exact rational w and verify.
        # A strict witness forbids a nonnegative null combination.
        result=linprog(np.zeros(L-1),A_ub=-np.array(V.T,dtype=float),b_ub=-np.ones(len(essential)),
                       bounds=[(None,None)]*(L-1),method='highs')
        assert result.success, (edges, j, V, result.message)
        dual=S.Matrix([S.Rational(Fraction(float(t)).limit_denominator(10**5)) for t in result.x])
        assert all(t>0 for t in V.T*dual)
        # Face S with t_e=0 only for shared f/neutral edges yields exact
        # equality after setting all positive charged edge lengths to 1/count.
        positive=[e for e in range(E) if e not in essential and f[e]]
        assert positive
        tt=[0 if e in essential else S.Rational(1,len(positive)) if f[e] else S.Integer(1) for e in range(E)]
        face=Cj.T*S.diag(*tt)*Cj
        e1=S.eye(L)[:,0]
        assert face*e1==e1 and face.is_positive_definite
print('Schur and exact theta/serial boundary integrals passed; k=2 interior confirmed.')
print(f'{cases} adapted random multigraph charge cycles; {nontrivial} nontrivial forest faces, {colcount} essential rows, {signed} with signed columns, {dependent} rank-deficient cones: exact dual witnesses and saddle checks pass.')
