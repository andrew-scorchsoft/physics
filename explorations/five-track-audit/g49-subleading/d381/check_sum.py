"""D381. Finite Gaussian test, unnormalised transfer and branch-independent conversions."""
import sympy as s

u, a, k, y, C, alpha = s.symbols("u a k y C alpha", positive=True)
pi = s.pi
P = [s.S.One]
for j in range(6):
    P.append(s.expand((u-s.Rational(3,2)-j)*P[-1]-u*P[-1].diff(u)))
    assert s.expand(P[-1]-(-1)**(j+1)*s.factorial(j+1)
                    *s.assoc_laguerre(j+1,s.S.Half,u)) == 0
S = P[5]+s.Rational(7,2)*P[4]
print("Trace kernel",s.factor(S))

# Direct Mellin integration under the 3D trace Gaussian with z=u.
def moment(poly, power=0):
    terms = s.Poly(poly,u).terms()
    return s.simplify(sum(c*s.gamma(s.Rational(3,2)+m+power)
                          for (m,),c in terms)/s.gamma(s.Rational(3,2)))
assert moment(u**2)*(4*a)**2 == 60*a**2
M = s.simplify(3*moment(S,-s.S.Half)/(2*s.sqrt(a)))
D = s.simplify((4*a)**s.Rational(3,2)*moment(1,s.Rational(3,2)))
assert s.simplify(M+315/(16*s.sqrt(pi*a))) == 0
assert s.simplify(D+512*a**2*M/315) == 0
for j in range(6):
    assert s.simplify(moment(P[j+1],s.S.Half)
                      -(s.S.Half-j)*moment(P[j],s.S.Half)) == 0
    assert s.simplify(2*moment(P[j+1],s.S.Half)
                      -moment(P[j],-s.S.Half)) == 0
print("Six Euler transfers and six differentiated trace insertions pass.")

B,J,src,b,w = s.symbols("B J src b w")
A = k/B*2*pi**2*alpha*C**s.Rational(3,2)/(8*k*C)**2/(8*alpha/s.sqrt(y))
assert s.simplify(A.subs(C,pi**3*y)-s.sqrt(k)/(D.subs(a,4*k)*B)) == 0
Mtrial = M*B*J+b
Dtrial = w-512*a**2*Mtrial/315
assert s.simplify(src+s.sqrt(k)*Dtrial/(D*B) - s.sqrt(k)*J
                  -(src+s.sqrt(k)/(D*B)*(w-512*a**2*b/315))) == 0
print("Absolute conversion and signed defects pass.")

