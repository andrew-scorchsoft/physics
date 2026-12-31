"""Exact checks of the algebra in BV.md. No worldsheet matching assumed."""
from itertools import product
from sympy import Matrix, eye, I, symbols, expand, simplify, factorial, diff


# Bit mask for an ordered exterior basis of eight lambda components.
def add(*terms):
    ans = {}
    for a in terms:
        for m, c in a.items():
            ans[m] = ans.get(m, 0) + c
    return {m: c for m, c in ans.items() if c != 0}


def sc(x, a):
    return {m: x*c for m, c in a.items()}


def mul(a, b):
    ans = {}
    for m, c in a.items():
        for n, d in b.items():
            if m & n:
                continue
            inv = sum((n & ((1 << i) - 1)).bit_count()
                      for i in range(8) if m >> i & 1)
            ans[m | n] = ans.get(m | n, 0) + (-1)**inv*c*d
    return add(ans)


def pw(a, n):
    z = {0: 1}
    for _ in range(n):
        z = mul(z, a)
    return z


def T(i, j, K):
    return add(*(sc(K[a, b], mul({1 << (4*i+a): 1}, {1 << (4*j+b): 1}))
                 for a, b in product(range(4), repeat=2)))


K0 = Matrix([[0, 3, 0, 0], [-3, 0, 0, 0], [0]*4, [0]*4])
K1 = Matrix([[0, 3, 0, 0], [-3, 0, 0, 0], [0, 0, 0, 5], [0, 0, -5, 0]])
K2 = Matrix([[0, -1, 2, 3], [1, 0, 1, 6], [-2, -1, 0, 5], [-3, -6, -5, 0]])
for K in (K0, K1, K2):
    x, y, z = T(0, 0, K), T(0, 1, K), T(1, 1, K)
    assert y == T(1, 0, K)
    detT = add(mul(x, z), sc(-1, pw(y, 2)))
    if K == K0:
        assert detT == {0x33: 6 * 3**2}
        continue
    v = [add(x, sc(-1, z)), sc(I, add(x, z)), sc(-2, y)]
    v2 = add(*(pw(vi, 2) for vi in v))
    assert v2 == sc(-4, detT)
    W = symbols('W1:4')
    W2 = sum(w*w for w in W)
    y0 = add(*(sc(w, vi) for w, vi in zip(W, v)))
    top = expand(pw(y0, 4)[255]/factorial(4))
    coefficient = top.coeff(W[0], 4)
    assert coefficient and expand(top - coefficient * W2**2) == 0
    for i in range(3):
        assert expand(mul(v[i], pw(y0, 3))[255]/factorial(3)
                      - 4*coefficient*W[i]*W2) == 0
    assert expand(mul(v2, pw(y0, 2))[255]/2 - 20*coefficient*W2) == 0
print("Four-mode det T and eight-mode v, v² insertions verified.")

# Independent direct 2 x 2 determinant. k flags the half-order perturbation.
b, c, d, e, f, g, h, k = symbols('b c d e f g h k')
J, V = Matrix(symbols('J1:4')), Matrix(symbols('V1:4'))
sigma = (Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]),
         Matrix([[1, 0], [0, -1]]))
X = J + V + k*(h*(e*J+f*V)+g*J.cross(V))
M = (h+k*(b*J.dot(J)+c*J.dot(V)+d*V.dot(V)))*eye(2)
for xi, si in zip(X, sigma):
    M -= xi*si
residues = Matrix([b-e, c-e-f, d-f])
r2 = residues.dot(Matrix([J.dot(J), J.dot(V), V.dot(V)]))
assert expand(diff(M.det(), k).subs(k, 0)-2*h*r2) == 0
D, E, F = 3*e-4*c, -b, 12*f-20*d
L = F-2*D+2*E
assert expand(L - residues.dot(Matrix([-2, 8, -20]))) == 0
assert expand(L.subs({b: e, c: e+f, d: f})) == 0
assert [x.subs({a: -1 for a in (b,d,e,f)} | {c:-2}) for x in (D,E,F)] == [5,1,8]
print("Mixed Hessian and residue projection checked, including a nonzero common stub.")

# Verify the effect of a neutral reparametrisation and its Berezinian.
z, l = symbols('z l')
L2 = L.subs({e: e-2*z, f: f+2*l-3*z})
jac = (1+z*h)**5 * (1+3*z*h) * (1-z*h)**4 / ((1+l*h)**8 * (1-z*h/2)**8)
assert expand(L2-L+3*diff(jac, h).subs(h, 0)) == 0

# Spin Cayley matrix for an arbitrary real active axis by homogeneity.
S = sum((j*m for j,m in zip(J,sigma)), Matrix.zeros(2))
assert (S**2 - J.dot(J)*eye(2)).applyfunc(expand) == Matrix.zeros(2)
T0 = I*S
R = (eye(2)+T0)*(eye(2)-T0).inv()
assert ((eye(2)-R)+(eye(2)+R)*T0).applyfunc(simplify) == Matrix.zeros(2)
u, t = symbols('u t')
kernel = (h+2*t*u)**-2
assert diff(kernel, t).subs(t, 0) == -4*u/h**3
assert diff(kernel, t, 2).subs(t, 0) == 24*u**2/h**4
print("Neutral-frame Jacobian, Cayley transform and null derivatives verified.")
