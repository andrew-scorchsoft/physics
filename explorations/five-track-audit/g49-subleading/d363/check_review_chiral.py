"""Independent exact controls for AUDIT-CHIRAL.md. Run with python -B and SymPy."""
from itertools import combinations
from math import factorial, prod
import sympy as s


def ward_test():
    # One R index. A symmetric graph gives sum lambda_i0 ^ lambda_i1 = 0.
    t = s.Symbol("t", positive=True)  # sqrt(rho)
    B = s.Matrix([[2,1,3,5],[1,7,11,17],[3,11,19,23],[5,17,23,29]])
    I = s.eye(4)
    H = I[:, :2]
    A = [t*I[:,i].row_join(B[:,i]) for i in range(4)]
    A += [H, H*s.diag(-1,1)]
    N = s.Matrix.hstack(*A)
    J = s.Matrix([[0,1],[-1,0]])
    W = N*s.diag(*([J]*6))
    assert W*N.T == s.zeros(4)
    T = (2,3,4)
    d = sum(A[i].row_join(A[j]).det() for i,j in combinations(T,2))
    K = s.diag(*[int(i//2 in T) for i in range(12)])

    def component(E):
        # Six selected odd columns of delta^4(Q) Bhat_T s_{L,2}.
        Q, Qt = N*E, N*K*E
        r = 0
        for i,j in combinations(range(6),2):
            X = sum(A[z].row_join(Qt[:,[i,j]]).det()
                    - d*E[2*z:2*z+2,[i,j]].det() for z in T)
            r += (-1)**(i+j-1)*X*Q[:,[a for a in range(6) if a not in (i,j)]].det()
        return s.expand(r*H.row_join(A[2]).det())

    E = s.eye(12)
    ext = E[:,[0,2,4,6]]
    hard = E[:,8:10] + E[:,10:12]*s.diag(1,-1)
    assert N*hard == s.zeros(4,2)
    shifted = hard - (J.inv()*H.T*W).T
    assert shifted[8:,:] == s.zeros(4,2) and not (shifted/t).has(t)
    direct = component(ext.row_join(hard))
    translated = component(ext.row_join(shifted))
    assert direct == translated == -92*t**10
    top = component(E[:,[1,3,4,5,10,11]])
    assert top == 2116*t**6
    print("p12 Ward test, two R copies: top", top**2, "trace", direct**2, "(t² = rho)")


def schwinger_test():
    x,y,z,w = s.symbols("x y z w")
    S,A,B,R,M = s.symbols("S A B R M")  # A=r.k, B=r.a, R=r², M=m²
    def simplex(f):
        return sum(c*s.Rational(prod(factorial(k) for k in deg),factorial(sum(deg)+2))
                   for deg,c in s.Poly(f,x,y,z).terms())

    # Exp[-(w-1)tP²] inserts the outer numerator by three derivatives.
    def source(f):
        return s.diff(f,w,3).subs(w,1)

    H = (1-z/w)/w**3
    C = (-x*y*S-2*x*z*A+2*y*z*B+z**2*R)/w-z*R-M
    pole = s.Poly(simplex(-source(H*C**3)/6), S,A,B,R,M)
    assert pole.coeff_monomial(M**3) == -s.Rational(5,3)
    crossed_ct = -pole.coeff_monomial(S*A*B)/4
    crossed_bare = simplex(source(H*x**2*y**2*z**2/w**3))
    assert crossed_bare == crossed_ct == -s.Rational(1,30)

    # Parallel sector, S² Taylor coefficient. h^a times a b-fold derivative
    # of h^-p exp[-W²/(4h)]; integrate by parts into a common h^-5 integral.
    def ibp(a,b,p):
        assert a-b-p == -5 and a >= b
        return (-1)**b * factorial(a)//factorial(a-b)

    moment = s.integrate((x*(1-x))**2, (x,0,1))
    bare = moment**2/2*(ibp(5,5,5)/s.Integer(2)-ibp(5,4,6))
    counter = -moment**2/2*ibp(5,4,6)
    assert (bare,counter) == (-s.Rational(1,10),-s.Rational(1,15))
    total = bare-counter+2*(crossed_bare-crossed_ct)
    normalised = total*factorial(3)*4**4/4**6
    assert normalised == -s.Rational(1,80)
    print("Mass-six pole", pole.coeff_monomial(M**3), "crossed bare/pole", crossed_bare,
          "parallel bare/pole", bare, counter, "E4 coefficient", normalised)


if __name__ == "__main__":
    ward_test()
    schwinger_test()
