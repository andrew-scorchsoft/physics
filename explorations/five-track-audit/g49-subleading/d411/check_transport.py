"""Exact checks of NORMAL and RIGID. No assumptions about a protected coefficient."""
from itertools import combinations_with_replacement, product
import sympy as s

def koszul(ne, no):
    # One q and one reversed-parity antifield. Use left derivations.
    # q_i q_j = (-1)^(p_i p_j) q_j q_i. Antifields have opposite parity.
    p = [0]*ne+[1]*no
    I = range(len(p))
    C = list(product(I, I))  # q_i z*_j
    Q = [(i,j) for i,j in combinations_with_replacement(I,2) if i!=j or not p[i]]
    B = [(i,j) for i,j in combinations_with_replacement(I,2) if i!=j or p[i]]
    d = s.zeros(len(Q),len(C))
    e = s.zeros(len(C),len(B))
    for k,(i,j) in enumerate(C):
        if i==j and p[i]:
            continue
        d[Q.index(tuple(sorted((i,j)))),k] = (-1)**(p[i]+(i>j)*p[i]*p[j])
    for k,(i,j) in enumerate(B):
        e[C.index((i,j)),k] += 1
        e[C.index((j,i)),k] += (-1)**((1-p[i])*(1+p[j]))
    assert (d*e).is_zero_matrix
    assert e.rank()==len(B)==len(C)-d.rank()
    assert all(e[C.index((i,i)),B.index((i,i))]==2 for i in I if p[i])

def straightening():
    x,y,t,p,q,r = s.symbols("x y t p q r")
    z=(x,y)
    Q=s.Matrix([p+2*r,q+3*r])
    # Absorb i in the three momenta. Include one redundant spectator.
    def T(i,f):
        j=(p,q)[i]
        return j*f.diff(j)+(2+i)*r*f.diff(r)
    def deriv(i,f):
        return s.expand(f.diff(z[i])+T(i,f))
    def div(v):
        return s.expand(sum(deriv(i,v[i]) for i in range(2)))
    def curl(k):
        return s.Matrix([deriv(1,k),-deriv(0,k)])
    def rotate(k):
        return s.Matrix([Q[1]*k,-Q[0]*k])
    def J(v):
        return s.expand(v.dot(Q))
    def radial(v):
        return (x*v[0]+y*v[1]).applyfunc(
            lambda f:s.integrate(f.subs({x:t*x,y:t*y}, simultaneous=True)/t,(t,0,1)).expand())
    def zero(v):
        return all(s.expand(f)==0 for f in v)
    # A density in an arbitrary chart plus a non-flat identically
    # conserved improvement, chosen to make the naive radial formula fail.
    u=s.Matrix([x*p+x*y*r+y**3*q,y*q+x**2*p+y*r])
    v=s.Matrix([x*y,y**2-x])
    k=[x*y+y**2,3+x**3*y]
    b=[u.diff(z[i])+rotate(k[i]) for i in range(2)]
    a=[v.diff(z[i])+curl(k[i]) for i in range(2)]
    A2=p*r+2*q*p-J(u)
    A1=r+p-q-div(u)-J(v)
    A0=2-div(v)
    for i in range(2):
        assert s.expand(A2.diff(z[i])+J(b[i]))==0
        assert s.expand(A1.diff(z[i])+div(b[i])+J(a[i]))==0
        assert s.expand(A0.diff(z[i])+div(a[i]))==0
    U=radial(b)
    w=[b[i]-U.diff(z[i]) for i in range(2)]
    h=[s.cancel(W[0]/Q[1]) for W in w]
    assert all(zero(w[i]-rotate(h[i])) for i in range(2))
    V=radial([a[i]-curl(h[i]) for i in range(2)])
    actual=[A2+J(U),A1+div(U)+J(V),A0+div(V)]
    assert all(s.expand(f.diff(j))==0 for f in actual for j in z)
    assert s.expand(actual[1]-(A1+b[0][0]+b[1][1]).subs({x:0,y:0}))==0
    assert s.expand((A1+div(U)+J(radial(a))).diff(x))!=0
    print('normalised degrees 2,1,0:', [s.expand(f) for f in actual])

def rigid():
    f,R,K,E,t,a,N,H=s.symbols("f R K E t a N H", nonzero=True)
    M=f-2*f
    # Coefficients of C² and t C². E is the signed equation of motion.
    r=s.solve(M*R+K*E,R)[0]
    df=s.solve(t+2*a*f-a*f+N*r+H*E,t)[0]
    assert s.simplify(df/f+a-(N*K/M-H)*E/f)==0
    assert s.simplify((df/f+a).subs(E,0))==0
    # The discarded term is genuinely nonzero away from stationarity.
    assert s.simplify(df/f+a)!=0

if __name__ == "__main__":
    for n,m in [(0,2),(3,0),(2,3),(4,4)]:
        koszul(n,m)
    straightening()
    rigid()
    print("graded exactness, non-flat transport, rigid EOM checks passed")
