"""Small algebra checks for BLOCKS.md. No SFT worldsheet inputs."""
from itertools import combinations
import sympy as s

I = s.I
x, y, a, b = s.symbols("x y a b", real=True)
X = s.Matrix([x, y])
v = s.Matrix([a*x + s.sin(y), b*y + s.cos(x)*s.sin(y)])
div = lambda w: s.diff(w[0], x) + s.diff(w[1], y)
d0 = div(v).subs({x: 0, y: 0})
p, q = s.symbols("p q", real=True)
A = [s.Matrix(k) for k in [(1,1), (-1,-1), (2,-2), (-2,2)]]
C = [3*k for k in A]
B = [s.Matrix([p,p]), s.Matrix([q,-q])]
P = sum(B, s.zeros(2,1))
N = len(A)
wave = s.exp(I*P.dot(X))


def F(legs):
    # A common vacuum subtraction plus single terms and symmetric pairs.
    h = (len(legs)-1)*(div(v)-d0)
    return h + sum(I*(k+l).dot(v) for k,l in combinations(legs, 2))


def zero(t):
    assert s.simplify(t) == 0, t


zero(F(A+B+C)-F(A+B)-F(B+C)+F(B))
L = I*N*v
f = F(A)-F([])
zero(F(A+B)-F(B)-f-P.dot(L))
zero((F(A+B)-F(B))*wave + I*div(L*wave) + N*d0*wave)
zero(f+I*div(L)+N*d0)
print("Two blocks, nonpolynomial vector field: increment", -N*d0)
# A counterexample without the single/pair restriction. On delta(P),
# (iP.x)^2 integrates to d(d+1) times the Fourier normalisation.
for d in (2, 10):
    t = s.symbols("t:"+str(d))
    val = sum(s.diff(u*w,u,w) for u in t for w in t)
    assert val == d*(d+1)
    print("N*(iP.x)^2 gives", val, "per leg in", d, "dimensions")
