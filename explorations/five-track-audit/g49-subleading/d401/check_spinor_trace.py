import sympy as s
I=s.I
Z=s.diag(1,-1)
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-I],[I,0]])
E=s.eye(2)
def kron(xs): return s.kronecker_product(*xs)
gamma=[]
for j in range(5):
    gamma.extend(kron([Z]*j+[g]+[E]*(4-j)) for g in [X,Y])
D=s.eye(32)
for i,g in enumerate(gamma):
    for j,h in enumerate(gamma):
        assert g*h+h*g == (2*D if i==j else s.zeros(32))
ch=gamma[0]
for g in gamma[1:]: ch=ch*g
ch=(-I)*ch
assert ch*ch==D and ch.is_diagonal()
inds=[i for i in range(32) if ch[i,i]==1]
assert len(inds)==16
def Weyl(M): return M.extract(inds,inds)
def sl(v): return sum((c*g for c,g in zip(v,gamma)),s.zeros(32))
p=s.Matrix([1,I]+[0]*8)
k=s.Matrix([s.Rational(1,2),-I/2]+[0]*8)
r=s.Matrix([0,0,1]+[0]*7)
dot=lambda a,b:(a.T*b)[0]
assert dot(p,p)==dot(k,k)==0 and dot(p,k)==1
for a,b in [(0,0),(1,1),(2,-1),(s.Rational(1,3),s.Rational(1,2))]:
    lp=k+a*r-a*a*p/2; lk=p+b*r-b*b*k/2
    assert dot(lp,lp)==dot(lk,lk)==0 and dot(lp,p)==dot(lk,k)==1
    A=Weyl(sl(lp)*sl(p)); P=Weyl(sl(k)*sl(lk)/2)
    assert P*P==P and s.trace(P)==8
    assert s.trace(A)==16
    assert s.trace(P*A*P)==16+8*a*b
    Pr=s.eye(16)-P
    assert s.trace(Pr*A*Pr)==-8*a*b
    if (a,b)==(0,0): assert Pr*A==s.zeros(16)
    C=Weyl(sl(lk)*sl(k))
    assert C*P==s.zeros(16) and s.trace(C)==16
# For k,p themselves with references p,k, sum of projectors is identity.
assert Weyl(sl(k)*sl(p)/2)+Weyl(sl(p)*sl(k)/2)==s.eye(16)
print('exact Clifford full/projected trace and on-shell extension ambiguity pass')
