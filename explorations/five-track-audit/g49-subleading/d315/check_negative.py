"""Lower-order all-bottom configuration and remaining top-source budgets."""
import sympy as s

d = s.Matrix([[1, 0], [0, 1], [1, 1], [1, -1]])
u = s.Matrix([[-1, -1], [-1, 1], [1, 0], [0, 1]])
assert u.T*d == s.zeros(2) and u.rank() == d.rank() == 2
assert all((u[i, :].T*d[i, :]).rank() == 1 for i in range(4))


def bracket(i, j):
    return d[[i, j], :].det()


p = [(bracket(0, i)*bracket(j, k))**2
     for i, j, k in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]]
assert p == [4, 1, 1]
r = s.Symbol("r", positive=True)
mom = [s.integrate(r**i*s.exp(-r**2), (r, 0, s.oo)) for i in (6, 7)]
assert s.simplify(mom[1]/mom[0]) == 16/(5*s.sqrt(s.pi))
# Lower bounds from the singlet and chirality tests, allowing the entire
# two-eighths budget to a single photon with no theta as an adversary.
minimum = [4, 3, 0]
pairs = [(i, j) for i in range(3) for j in range(3) if i+j <= 2]
assert min(minimum[i]+minimum[j] for i, j in pairs) > 2
print("all-bottom pairings", p, "radial ratio", mom[1]/mom[0],
      "two-photon minimum theta", min(minimum[i]+minimum[j] for i, j in pairs))
