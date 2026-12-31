"""Independent spin lift, rank and source tests of RESPONSE (2)-(6)."""
import sympy as s

I = s.I
x = s.Matrix([[0, 1], [1, 0]])
y = s.Matrix([[0, -I], [I, 0]])
z = s.diag(1, -1)
one = s.eye(2)
gamma = [s.kronecker_product(*([z]*i+[p]+[one]*(4-i)))
         for i in range(5) for p in (x,y)]
g12 = gamma[0]*gamma[1]
g34 = gamma[2]*gamma[3]
V = g12*g34
P = (s.eye(32)+V)/2
chir = s.kronecker_product(*([z]*5))
Q = P*(s.eye(32)+chir)/2
K = (g12-g34)/2
assert Q.rank() == 8 and K*K == -P
assert s.Matrix.hstack(*[(G*Q).reshape(1024,1) for G in gamma[:4]]).rank()==4
A, D0, b = s.symbols('A D0 b', positive=True)
D = D0*(1+b**2)
c, t = (1-b*b)/(1+b*b), 2*b/(1+b*b)
M2 = s.factor(A*A+D*D+2*A*D*c)
M = s.sqrt(M2)
response = 2*D0*b*((D-A)/M-1)
assert s.simplify(response-s.diff(M-D-A,b))==0
assert s.factor(s.diff(response,b).subs(b,0).subs(M.subs(b,0),A+D0)+4*A*D0/(A+D0))==0
assert s.factor(M2.subs(b,0)-(A+D0)**2)==0
assert s.diff(response,b,2).subs(b,0)==0
rational = -8*A*D0**2*b/(M*(D-A+M))
assert s.factor((D-A)**2-M2+4*A*D0)==0
assert s.simplify(s.limit(rational,D0,s.oo).subs(s.sqrt(b**4+2*b**2+1),1+b**2)+4*A*b/(1+b*b)**2)==0
def rotation(cosine,sine):
    R = s.Matrix([[cosine,sine],[-sine,cosine]])
    return s.diag(R,R.T)
def slash(column):
    return sum((v*G for v,G in zip(column,gamma)),s.zeros(32))
# Work on full Dirac space, restricting only test spinors to the preserved block.
id32 = s.eye(32)
for point in [(2,5,1,3),(7,2,-2,5),(1,1,0,1),(3,33,2,7)]:
    a,d0,n,l=point
    sub={A:a,D0:d0,b:s.Rational(n,l)}
    d,C,S,m=[expr.subs(sub) for expr in (D,c,t,M)]
    U = C*P+S*K-(id32-P)
    O = s.diag(-rotation(C,S),s.eye(6))
    L = ((a+d*C)*P+d*S*K)*Q/m
    N = s.diag((a-d)*rotation((a+d*C)/m,d*S/m),m*s.eye(6))
    assert (U*U.H-id32).expand().is_zero_matrix
    for i,G in enumerate(gamma):
        assert (slash(O[:,i])*U-U*G).expand().is_zero_matrix
        assert (slash(N[:,i])*L-(a*id32+d*U)*G*Q).expand().is_zero_matrix
        assert (slash(N.T[:,i])*Q-(a*id32+d*U.H)*G*L).expand().is_zero_matrix
    assert s.simplify(-N[0,1]-2*d0*sub[b]-response.subs(sub))==0
    if n:
        N[0,1]+=sub[b]**2
        assert not (slash(N[:,1])*L-(a*id32+d*U)*gamma[1]*Q).expand().is_zero_matrix
print("Clifford intertwining, both Ward rows, normalisation and bad-current test pass")
print("M^2 =",M2,"; subtracted B-response quadratic coefficient = 0")
