import sympy as S
I=S.I
s1=S.Matrix([[0,1],[1,0]])
s2=S.Matrix([[0,-I],[I,0]])
s3=S.diag(1,-1)
pauli=[s1,s2,s3]
unit=S.eye(2)
sigma=[unit]+[I*s for s in pauli]
barsigma=[unit]+[-I*s for s in pauli]
k=S.Matrix(S.symbols('k0:4',real=True))
K=sum((k[i]*sigma[i] for i in range(4)),S.zeros(2))
Kbar=sum((k[i]*barsigma[i] for i in range(4)),S.zeros(2))
k2=k.dot(k)
assert S.simplify(Kbar*K-k2*unit)==S.zeros(2)
# Hopf matrix identity and independent Yukawa columns.
w=S.Matrix(S.symbols('u0:2',complex=True))
wbar=S.conjugate(w)
eps=I*s2
v=eps*wbar
r=(w.conjugate().T*w)[0]
W=[(w.conjugate().T*s*w)[0] for s in pauli]
T=sum((W[i]*pauli[i] for i in range(3)),S.zeros(2))
assert S.simplify(T*w-r*w)==S.zeros(2,1)
assert S.simplify(T*v+r*v)==S.zeros(2,1)
c,d,e,f,t=S.symbols('c d e f t')
M0=S.Matrix.hstack(w,v)
M1=S.Matrix.hstack((unit+t*(c*r*unit+d*T))*w,(unit+t*(e*r*unit+f*T))*v)
assert S.simplify(S.diff(M1.det(),t).subs(t,0)-M0.det()*r*(c+d+e-f))==0
# Euclidean antisymmetric right-triplet matrices; trace identity for every triplet.
eta=[]
for a in range(1,4):
    A=S.zeros(4)
    for i in range(1,4):
        A[0,i]=S.KroneckerDelta(a,i); A[i,0]=-A[0,i]
        for j in range(1,4):
            A[i,j]=S.LeviCivita(a,i,j)
    eta.append(A)
assert S.simplify(S.trace(Kbar*K)-2*k2)==0
for A in eta:
    l=A*k
    L=sum((l[i]*sigma[i] for i in range(4)),S.zeros(2))
    assert S.simplify(S.trace(Kbar*L))==0
# Cubic numerator exact reflection and off-shell transverse comparison.
k1,k2v,k3=[S.Matrix(S.symbols(f'p{i}_0:4',real=True)) for i in range(1,4)]
e1,e2,e3=[S.Matrix(S.symbols(f'e{i}_0:4',real=True)) for i in range(1,4)]
def numerator(p,q,r,x,y,z):
    return -x.dot(z)*y.dot(p-r)/2+x.dot(q)*y.dot(z)-x.dot(y)*q.dot(z)
N=numerator(k1,k2v,k3,e1,e2,e3)
assert S.expand(N+numerator(k3,k2v,k1,e3,e2,e1))==0
YM=e1.dot(e2)*e3.dot(k1-k2v)+e2.dot(e3)*e1.dot(k2v-k3)+e3.dot(e1)*e2.dot(k3-k1)
# With conserved k and transverse e, difference is zero; no k_i^2 condition.
Ndiff=S.expand((2*N-YM).subs(dict(zip(k3,-k1-k2v)),simultaneous=True))
assert S.expand(Ndiff-(e1.dot(e2)*e3.dot(-k1-k2v)-e2.dot(e3)*e1.dot(k1)))==0
# Grade enumeration: q=1=4 weight units, no exact theta in these insertions.
# b+M even, L<=8, L>=M, gamma integer nonnegative.
rows=[]
for tau in [-1,0,1]:
  for b in range(9):
    for M in range(9):
      if b+M<2 or (b+M)%2: continue
      for L in range(M,9):
        for x in range(9):
          for m in range(5):
            if 8*tau+2*(b+x)+3*(M+L)+4*m!=4: continue
            gamma=S.Rational(x,2)+S.Rational(L-M,4)
            if gamma<0 or gamma.q!=1: continue
            p=S.Rational(b-L,2)-gamma
            assert p-m==b+M+2*tau-1
            assert p+m<=3
            if tau>=0 or b+M>=4:
                assert p-m>=1 and m<=1
            if m==2: assert tau==-1 and b+M==2 and (b,M,L,x)==(2,0,0,0)
            rows.append((tau,b,M,L,x,m,p))
assert rows
print(f'PASS: {len(rows)} allowed graded monomials; exact cubic reflection, YM check, Ramond/Hopf and self-sewing traces.')
