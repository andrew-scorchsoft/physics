"""Exact long-cylinder residues. Run with Python 3 and SymPy. See RESIDUES.md."""
import sympy as s

I = s.I
J, X, K, Y, A = s.symbols("J X K Y A")
cot = I*(A+1)/(A-1)
slope = cot*I/2*((Y+A)/(Y-A)-(Y+1)/(Y-1))


def dw(z, f):
    return I*z*s.diff(f, z)


def constant(f, z, pole, image, disc):
    """Constant term with the actual d(log coordinate) measure."""
    n, d = f.as_numer_denom()
    order = 0
    while d.subs(z, pole) == 0:
        d = s.cancel(d/(z-pole))
        order += 1
    # The first jet of the measure is sufficient only for simple poles.
    assert order <= 1
    weight = 1-(z-pole)/(z-image) if disc else 1-(z-pole)/(2*pole)
    if order == 0:
        return s.factor((n/d).subs(z, pole))
    return s.factor(s.diff(weight*n/d, z).subs(z, pole))


def ghost(a, b):
    # x = position of the differentiated xi, k = position of eta in X.
    f = (-2*J*X*K*b*(J-X)*(K-b)*(Y-a)**4 /
         (Y*a*(K*b*a**2+J*X*Y**2)*(J-K)*(J-b)*(X-K)*(X-b)))
    return s.factor(dw(X, f).subs(X, a))


def matter():
    return (-I*J*K*(A+1)*(Y-A)**2*(Y-1)**2 /
            (Y*(A-1)**2*(J-K)*(K*A+J*Y**2)))


def compute():
    terms = (("G1", ghost(A, 1), -2), ("G2", ghost(1, A), -2),
             ("M", matter(), 2))
    table = {}
    for name, f, scale in terms:
        for tangent, antighost in (("u", 1), ("t", -slope)):
            block = antighost*f
            raw = s.factor(scale*(dw(K, block).subs(K, Y) +
                                  dw(Y, block.subs(K, Y))))
            # Both retained endpoints are integrated, even for the xi insertion.
            # Compare the two independent local-coordinate changes.
            for dj in (False, True):
                half = constant(raw, J, 1, A, dj)
                for dy in (False, True):
                    r = constant(half, Y, A, 1, dy)
                    table[name, tangent, dj, dy] = r
    return table


def verify():
    tab = compute()
    for dj in (False, True):
        for dy in (False, True):
            row = []
            for name, u, t in (("G1", 0, int(dj)), ("G2", 4, int(dy)),
                               ("M", 0, 1)):
                U, T = [tab[name, var, dj, dy] for var in ("u", "t")]
                assert s.cancel(U-u) == 0
                assert s.cancel(T-t*cot**2) == 0
                row.append(U+T)
            assert s.cancel(8*row[2]-8*cot**2) == 0
            total = row[0]+row[1]+10*row[2]
            assert s.cancel(total-4-(10+int(dj)+int(dy))*cot**2) == 0
            print(f"disc at xi={dj}, X={dy}: transverse 8 cot², "
                  f"A.27 {10+int(dj)+int(dy)} cot² + 4")
    # A sign flip of the u-tangent alone changes a finite term of A.27
    # and is invisible to the transverse polarisation.
    assert tab["G2", "u", True, True] == 4
    print("Exact rational checks passed.")


if __name__ == "__main__":
    verify()
