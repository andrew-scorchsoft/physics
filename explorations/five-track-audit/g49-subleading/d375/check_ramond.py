"""Free displaced mixed Ramond ground block of RAMOND.md. Run with python -B."""

from sympy import I, LeviCivita, Matrix, Rational, diag, eye, symbols, zeros


def eta(a, sign):
    """SWY (A.6) with 0-based indices, sign + for eta, - for eta-bar."""
    def entry(i, j):
        if i < 3 and j < 3:
            return LeviCivita(a, i, j)
        return sign * (int(i == 3 and j == a) - int(j == 3 and i == a))

    return Matrix(4, 4, entry)


def vanishes(matrix):
    return all(entry.expand() == 0 for entry in matrix)


def main():
    x = symbols("x1:7", real=True)
    h = sum(t**2 for t in x)
    one = eye(4)
    q = Rational(1, 4)
    real = sum((x[a] * eta(a, 1) for a in range(3)), zeros(4))
    imag = sum((x[a+3] * eta(a, -1) for a in range(3)), zeros(4))
    A, B = real + I*imag, -real + I*imag
    M, N = B/2, A/2
    H = 2*I*A
    assert A.T == -A and B.T == -B
    assert vanishes(A*B - h*one) and vanishes(B*A - h*one)
    pf = H[0, 1]*H[2, 3] - H[0, 2]*H[1, 3] + H[0, 3]*H[1, 2]
    assert (pf - 4*h).expand() == 0
    assert vanishes((I*M)*H.T - h*one)
    assert vanishes((-2*I*A)*(-2*I*B) + 4*h*one)

    # All maps act on the list of basis states, one expansion per row.
    # Ranks by ghost number in the canonical basis: P, (C,E), (F,L).
    # Tilde basis: (Ptilde,U), Ctilde. No claim about Q on F or L.
    Q1 = (-h*one).row_join(N)
    Q2 = (-N).row_join(q*one).col_join((-h*one).row_join(M))
    Qt1 = (-h*one).col_join(N)
    G1 = M.col_join(-q*one)
    G2 = M.row_join(-q*one)
    assert vanishes(Q1*Q2)
    assert vanishes(G1*Q1 - Qt1*G2)
    assert vanishes(G2*Q2)
    assert vanishes(G2[:, :4] - G1[:4, :])  # b0 G Ctilde = G b0 Ctilde

    # Full BPZ pairings <Ctilde,P> and <(Ptilde,U),(C,E)>.
    p = -I*one
    d = diag(I*one, -I*one)
    assert vanishes(Qt1*p + d*Q1.T)  # Q is BPZ odd, tilde ghost one's even
    assert vanishes(G1*p.T - d*G2.T)  # G is BPZ even
    # Reconstruct both inverse pairings of MSV (5.5), before its grading.
    upper = p.inv() * p * G1.T * d.inv().T
    lower = d.inv() * d * G2.T * p.inv().T
    R = I*G2
    assert vanishes(upper - R) and vanishes(lower - R.T)
    assert vanishes(Q1 - H*R)

    # K has upper block upper and lower block -lower.
    # The extra Koszul minus in the second term acts on an odd first slot.
    assert vanishes(upper*Q2) and vanishes(Q2.T*lower)
    assert vanishes(Q1.T*upper + lower*Q1)
    # Wrong grading leaves a nonzero E tensor E coefficient at generic x.
    wrong = Q1.T*upper - lower*Q1
    assert (wrong[4, 5] - I*A[0, 1]/4).expand() == 0
    assert not vanishes(wrong[4:, 4:])
    # Retaining only the raised matter term fails even on one end.
    assert not vanishes(M*Q2[:4, :])
    # The ghost term survives at coincidence, while QP vanishes.
    origin = dict.fromkeys(x, 0)
    assert vanishes(Q1.subs(origin))
    assert G2.subs(origin) == zeros(4).row_join(-q*one)
    print("PASS: six symbolic components, Pf(H) = 4h, ordered numerator, BPZ,")
    print("Q^2 on P, [Q,G] on both tilde blocks, both placements and controls.")


if __name__ == "__main__":
    main()
