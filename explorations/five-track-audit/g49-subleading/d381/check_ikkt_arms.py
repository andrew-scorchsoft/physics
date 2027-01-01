"""Exact lowering-matrix, Hessian and exceptional-angle checks."""
import sympy as S
I, Q, kron = S.I, S.Rational, S.kronecker_product
c,s,h=S.symbols('c s h',real=True)
spin=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-I],[I,0]]),S.diag(1,-1)]
def comm(A,B):
    return A*B-B*A

def test(k,vary):
    m=(k-1)//2
    L,M=S.zeros(k),S.zeros(k)
    d=Q(2,k-1)
    for j in range(1,m+1):
        a=1 if j==1 else h if vary and j==2 else (m-j+1)*d
        L[j-1,j]=M[0 if j==1 else m+j-1,m+j]=S.sqrt(a)
    if k%2==0:
        L[m+1,-1]=M[1,-1]=S.sqrt(h if vary and k==4 else d/2)
    A=[(L+L.T)/2,(L-L.T)/(2*I),(M+M.T)/2,(M-M.T)/(2*I)]
    X=[2*I*comm(A[(i+1)%3],A[(i+2)%3]) for i in range(3)]
    Y=[2*I*comm(A[i],A[3]) for i in range(3)]
    U=[(a+b).expand() for a,b in zip(X,Y)]
    E=[(b-a).expand() for a,b in zip(X,Y)]
    assert U[0]==U[1]==S.zeros(k)
    assert (E[0]+I*E[1]+2*comm(L,M.T)).expand().is_zero_matrix
    assert (U[2]*E[2]).trace().expand()==0
    assert sum((a*a-b*b).trace() for a,b in zip(U,E)).expand()==0
    if not vary:
        assert U[2]==S.diag(-2,*([d]*(k-1)))
        assert (U[2]**2).trace()==4*k*Q(1,k-1)
    P=sum((kron(c*a+I*s*b,g) for a,b,g in zip(U,E,spin)),S.zeros(2*k))
    assert P[:,0]==-2*c*S.eye(2*k)[:,0]
    H=2*P+4*c*S.eye(2*k)+S.diag(0,0,*([0,4*c]*(k-1)))
    rows=[2,2*m+3,3,2*m+2]
    assert H.extract(rows,[i for i in range(2*k) if i not in rows]).is_zero_matrix
    G=H.extract(rows,rows).expand()
    if vary:
        assert all(x.coeff(h).coeff(c) in [-2,2] for x in G.diagonal())
        if k>=5:
            assert G[0,1].coeff(h)==0
    return G[:2,:2]

for k in range(3,15):
    test(k,False)
    if k>3:
        test(k,True)
G=test(4,True)
assert G.det().expand().coeff(h,2)==12*s**2-4*c**2
G=G.subs({s:Q(1,2),c:S.sqrt(3)/2})
a=G.det().expand().coeff(h)
assert a==-10-6*I*S.sqrt(3)
for x in G.adjugate():
    assert S.simplify(S.Abs(x.expand().coeff(h)/a)**2)==Q(1,52)
assert 16*Q(1,52)<1
u,v,U,V=S.symbols('u v U V')
Z=S.Matrix([[1,0],[h*u,0],[0,h*v]])
B=S.Matrix([[1,h*U,0],[0,0,h*V]])
A=[]
for j in (1,2):
    L=S.zeros(3)
    L[0,j]=1
    A.extend([(L+L.T)/2,(L-L.T)/(2*I)])
for i,g in enumerate(spin):
    for j,w in enumerate(A):
        D=(Z*g.T*B*w).trace().expand().coeff(h)
        if (i==2)==(j<2):
            assert list(map(S.Abs,S.Poly(D,u,v,U,V).coeffs()))==[Q(1,2)]*2
        else:
            assert D==0
print("Arm recurrences, root, covariance, exceptional spin support and margin passed.")
