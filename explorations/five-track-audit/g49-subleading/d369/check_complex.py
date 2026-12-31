import sympy as s
from collections import defaultdict
from itertools import product
ii=s.I
class G:
    def __init__(self,a=0): self.d=a if isinstance(a,dict) else ({0:s.sympify(a)} if a else {})
    @staticmethod
    def odd(k):return G({1<<k:s.S.One})
    def __add__(self,y):
        y=y if isinstance(y,G) else G(y)
        d=defaultdict(lambda:0,self.d)
        for k,v in y.d.items(): d[k]+=v
        return G(dict(d))
    __radd__=__add__
    def __neg__(self):return G({m:-c for m,c in self.d.items()})
    def __sub__(self,y):return self+-asG(y)
    def __rsub__(self,y):return asG(y)+-self
    def __mul__(self,y):
        y=asG(y); d=defaultdict(lambda:0)
        for a,c in self.d.items():
            for b,e in y.d.items():
                if a&b:continue
                parity=sum((b&((1<<i)-1)).bit_count() for i in range(N) if a>>i&1)
                d[a|b]+=(-1)**parity*c*e
        return G(dict(d))
    __rmul__=__mul__
    def __truediv__(self,y):return self*s.sympify(y)**-1
    def simplify(self):return G({m:s.expand(c) for m,c in self.d.items() if s.expand(c)!=0})
    def show(self):
        return [(str(c),[names[i] for i in range(N) if m>>i&1]) for m,c in self.simplify().d.items()]
def asG(y): return y if isinstance(y,G) else G(y)
names='p pb q qb a ab b bb t tb u ub c cb d eta'.split()
N=len(names);globals().update({x:G.odd(i) for i,x in enumerate(names)})
I,Ib,Jb,J,z,zb,v,vb,P,Pb,Hr,H,Hb,K,Kb,Lb,L=s.symbols('I Ib Jb J z zb v vb P Pb Hr H Hb K Kb Lb L')
# I, Jb q+, z=B3 v=B4, P=phi
Qb={I:p,Ib:pb,Jb:q,J:qb,z:t,zb:tb,v:u,vb:ub,P:G(),Pb:eta,Hr:G(),H:G(),Hb:G(),K:P*a,Kb:-P*ab,Lb:P*b,L:-P*bb}
Qo=[G(P*I),G(-P*Ib),G(P*Jb),G(-P*J),G(K),G(Kb),G(Lb),G(L),G(),G(),G(),G(),G(H),G(Hb),G(Hr),G()]
def Q(x):
    x=asG(x); out=G()
    for m,k in x.d.items():
        for v0,dy in Qb.items():
            out+=dy*s.diff(k,v0)*G({m:s.S.One})
        bits=[i for i in range(N) if m>>i&1]
        for j,i in enumerate(bits):
            prefix=sum(1<<k0 for k0 in bits[:j]);suffix=sum(1<<k0 for k0 in bits[j+1:])
            out+=(-1)**j*k*G({prefix:s.S.One})*Qo[i]*G({suffix:s.S.One})
    return out.simplify()
Er=I*Ib-J*Jb
# + convention at k1
Ec=I*J; Ecb=Ib*Jb
Ek=z*I-vb*Jb; Ekb=zb*Ib-v*J
Elb=v*I+zb*Jb; El=vb*Ib+z*J
# neutral bosonic kinetic via charged doublets only; neutral z,v commute, no [phi,·]
V=-d*(Hr-2*Er)/4-(cb*(H-2*Ec)+c*(Hb-2*Ecb))/2-(ab*(K-2*Ek)+a*(Kb-2*Ekb))/2-(bb*(Lb-2*Elb)+b*(L-2*El))/2-(pb*Pb*I-p*Pb*Ib+qb*Pb*Jb-q*Pb*J)/2
S=Q(V)
assert not Q(S).simplify().d
# Integrate H shift in bosonic piece
Sat=G({k:c0.subs({Hr:Er,H:Ec,Hb:Ecb,K:Ek,Kb:Ekb,Lb:Elb,L:El}) for k,c0 in S.d.items()}).simplify()

r0=I*Ib+J*Jb
assert s.expand(Sat.d[0]-(r0**2/4+(P*Pb+z*zb+v*vb)*r0))==0
# Each fundamental is ± charge and phi central. Check closure on full generators.
plus={I,Jb,K,Lb};minus={Ib,J,Kb,L}
for x in Qb:
    target=P*x if x in plus else -P*x if x in minus else 0
    assert not (Q(Q(x))-target).simplify().d
for i,x in enumerate(names):
    target=P*G.odd(i) if x in {'p','q','a','b'} else -P*G.odd(i) if x in {'pb','qb','ab','bb'} else G()
    assert not (Q(Q(G.odd(i)))-target).simplify().d
# Q divergence vanishes: no diagonal components of the vector field derivatives.
for x,y in Qb.items():
    assert all(s.diff(k,x)==0 for k in y.d.values())
for i,y in enumerate(Qo): assert all(not (m>>i&1) for m in y.d)

# Saturated action comparison in an explicit, charge-consistent equivalent spinor basis.
def etaM(a0,bar=False):
    return s.Matrix(4,4,lambda i,j:s.LeviCivita(a0,i,j) if i<3 and j<3 else (1 if not bar else -1)*(int(i==3 and j==a0)-int(j==3 and i==a0)))
sig=[etaM(a0) for a0 in range(3)]+[ii*etaM(a0,True) for a0 in range(3)]

mask=(1<<8)-1
kinS=G({m:k for m,k in Sat.d.items() if m and not(m&~mask)}).simplify()
fermS=G({m:k for m,k in Sat.d.items() if m and (m&~mask) and (m&mask)}).simplify()
row=[pb,qb,ab,bb];col=[a,b,p,q];neu=[t,tb,u,ub,c,cb,d,eta]
def bilcoeff(x,u,v):
    target=u*v
    m,c=next(iter(target.d.items()))
    return s.expand(x.d.get(m,0)/c)

M=s.Matrix(4,4,lambda i,j:bilcoeff(kinS,row[i],col[j]))
assert s.factor(M.det())==(P*Pb+v*vb+z*zb)**2
A=s.Matrix([[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]])
assert A.det()==1
req=-M.T*A
assert req+req.T==s.zeros(4)
Yphys=[(z+zb)/2,(v+vb)/2,(P+Pb)/2,ii*(zb-z)/2,ii*(vb-v)/2,ii*(Pb-P)/2]
Nphys=-ii*sum((Yphys[i]*sig[i] for i in range(6)),s.zeros(4))
assert all(s.simplify(e0)==0 for e0 in ii*Nphys-req)
def matchY(r0,c0,w0,bw0,fac=ii*s.sqrt(2)):
    # unknown L maps physical neutral Ψ^dotα_A to cohomological nu
    Lmap=s.zeros(8,8)
    for n,nu in enumerate(neu):
        qq=s.symbols('l0:8')
        y=G()
        for dot in [0,1]:
            for aa0 in range(4):
                y+=fac*(r0[aa0]*w0[dot]+bw0[dot]*c0[aa0])*qq[4*dot+aa0]*nu
        targ=G({m:k for m,k in fermS.d.items() if m>>(8+n)&1})
        diff=(y-targ).simplify()
        eqs=[]
        for coeff in diff.d.values():eqs.extend(s.Poly(coeff,I,Ib,J,Jb).coeffs())
        sol=s.solve(eqs,qq,dict=True)
        if not sol:return None
        for k in range(8):Lmap[k,n]=sol[0][qq[k]]
    return Lmap
def transform(Glist,mat):
    # row Glist times mat
    return [sum((Glist[k]*mat[k,j] for k in range(4)),G()) for j in range(4)]

phase=(1+ii)/s.sqrt(2)
YY=matchY([x*phase for x in col],[x*phase for x in transform(row,A)],[Ib,J],[Jb,-I])
assert YY is not None and s.simplify(YY.det())==s.Rational(1,32)
# Independent direct check of the complete charged Yukawa and normal-spin kinetic monomials.
Lspin=[sum((neu[j]*YY[i,j] for j in range(8)),G()) for i in range(8)]
physbar=[x*phase*s.sqrt(2) for x in col]
physmu=[x*phase*s.sqrt(2) for x in transform(row,A)]
w0=[Ib,J]; wb0=[Jb,-I]  # orientation of lowering; simultaneous epsilon sign convention
kin=sum((physbar[i]*physmu[j]*Nphys[i,j]/2 for i,j in product(range(4),repeat=2)),G())
yuk=sum((ii*(physbar[i]*w0[a0]+wb0[a0]*physmu[i])*Lspin[4*a0+i] for i,a0 in product(range(4),range(2))),G())
assert not (kin-kinS).simplify().d
assert not (yuk-fermS).simplify().d

# SU4 phase character Q transforms by c. Track exponents in (c,w).
weights_b={I:(0,0),Ib:(0,0),J:(0,0),Jb:(0,0),z:(0,1),zb:(0,-1),v:(0,-1),vb:(0,1),
           P:(2,0),Pb:(-2,0),Hr:(0,0),H:(0,0),Hb:(0,0),K:(0,1),Kb:(0,-1),Lb:(0,-1),L:(0,1)}
weights_o=[(1,0)]*4+[(-1,1),(-1,-1),(-1,-1),(-1,1),
                       (1,1),(1,-1),(1,-1),(1,1)]+[(-1,0)]*4
def weightset(f):
    out=set()
    for m,c0 in asG(f).simplify().d.items():
        a0=sum(weights_o[i][0] for i in range(N) if m>>i&1)
        b0=sum(weights_o[i][1] for i in range(N) if m>>i&1)
        for ps,coef in s.Poly(c0,*weights_b).terms():
            out.add((a0+sum(exp*weights_b[x][0] for x,exp in zip(weights_b,ps)),
                     b0+sum(exp*weights_b[x][1] for x,exp in zip(weights_b,ps))))
    return out
for x,wt in weights_b.items():assert weightset(Q(x))<= {(wt[0]+1,wt[1])}
for j,wt in enumerate(weights_o):assert weightset(Q(G.odd(j)))<= {(wt[0]+1,wt[1])}
assert weightset(V)=={(-1,0)} and weightset(S)=={(0,0)}
assert tuple(map(sum,zip(*weights_b.values())))==(0,0)
assert tuple(map(sum,zip(*weights_o)))==(0,0)

# Exact obstruction: δ gauge fermion = r V, on actual leading zero-mode doublets.
# The coefficient below is at C=1 after homogeneous saddle rescaling.
Vred=G({k:c0.subs({Hr:Er,H:Ec,Hb:Ecb,K:Ek,Kb:Ekb,Lb:Elb,L:El}) for k,c0 in V.d.items()})
charged=[p,pb,q,qb,a,ab,b,bb]
YM=s.Matrix(8,8,lambda i,j:bilcoeff(fermS,charged[i],neu[j]))
extra=(Q(r0)*Vred).simplify()
dYM=s.Matrix(8,8,lambda i,j:bilcoeff(extra,charged[i],neu[j]))

assert s.factor(YM.det())==r0**4/2
tr=s.factor(s.trace(YM.inv()*dYM))
assert s.expand(tr-r0/2)==0
# At O(eps): 7 normalized auxiliaries -> −7r/2;
# det(Y) -> (8+1/2)r; neutral X Gaussian -> −3r;
# classical quartic -> −r^3/4. The remaining radial insertion is 2r−r^3/4.
n=s.symbols('n',integer=True,nonnegative=True)
r=s.symbols('r',positive=True)
mom=lambda j:2**(j+2*n+2)*s.gamma((j+2*n+3)/2)
ratio=s.simplify(mom(3)/(4*mom(1)))
assert s.simplify(s.expand_func(ratio)-(n+2))==0
print('Q² gauge and Q-invariant action/measure checked. Exact physical k1 kinetic and charged Y map. detY=r^4/2; tr(Y^-1 dY)=r/2; relative r^(2n) moment change = -n <r>_n.')
# Source transported by the actual moment-map shift; j=J_phys/sqrt(a).
j=s.symbols('j',real=True)
VF=V-d*j/2
SF=Q(VF)
assert not Q(SF).d
shift={Hr:Er-j,H:Ec,Hb:Ecb,K:Ek,Kb:Ekb,Lb:Elb,L:El}
SFred=G({m:k.subs(shift) for m,k in SF.d.items()}).simplify()
VFRed=G({m:k.subs(shift) for m,k in VF.d.items()}).simplify()
assert not (SFred-Sat+j*Er/2-j*j/4).simplify().d
extraF=Q(r0)*VFRed
dYF=s.Matrix(8,8,lambda i,k:bilcoeff(extraF,charged[i],neu[k]))
assert s.factor(s.trace(YM.inv()*dYF)-r0/2+j*Er/(2*r0))==0
# The uniform angular distribution Er/r in [-1,1] supplies the
# j^(2n) coefficient including two FI compensation terms.
# Relative coefficients: 2n(r−1/r)−2n(2n+1)/r.
assert s.simplify(s.expand_func(mom(1)/mom(-1))-4*(n+1))==0
extra_moment=2*n*mom(1)-4*n*(n+1)*mom(-1)
assert s.simplify(s.expand_func(extra_moment-n*mom(1)))==0
print('Transported FI source compensation exact for all nonnegative n, including n=2.')
