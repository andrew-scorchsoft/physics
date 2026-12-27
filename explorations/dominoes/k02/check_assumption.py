"""Assumption (A) of 2612.35637: does the inverse of F'(0) stay bounded as N grows?
Prints the row-sum norm of the inverse against N, and compares eigenvalues with the limiting symbol of PROOFS.md."""
import os; os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
pi = np.pi

def Rp(t, Y, q, om):
    """R'(omega t + Delta), with Y = exp(-2 pi i {Delta}/omega) and t an array"""
    L = int(40/-np.log(max(abs(Y), abs(q/Y))))+3; l = np.arange(1, L); t = np.asarray(t, float); e = np.exp(-2j*pi*np.multiply.outer(t, l))
    return -2j*pi/om*(e@(Y**l/(1-q**l))-np.conj(e)@((q/Y)**l/(1-q**l)))

def su_quiver(ranks, arrows, om, eta, ell=3):
    """arrows: (from node, to node, {Delta}). Bifundamental e_j(from) - e_k(to); adjoint if the nodes are equal."""
    q = np.exp(-2j*pi/om); x = [(n+1-2*np.arange(1, n+1))/(2*n) for n in ranks]; o = np.cumsum([0]+list(ranks)); M = np.zeros((o[-1],)*2, complex)
    for a, b, d in arrows:
        r = Rp(np.subtract.outer(x[a], x[b]), np.exp(-2j*pi*d/om), q, om); A = slice(o[a], o[a+1]); B = slice(o[b], o[b+1])
        M[A, B] -= r; M[B, A] -= r.T; M[A, A] += np.diag(r.sum(1)); M[B, B] += np.diag(r.sum(0))
    for a, n in enumerate(ranks): M[o[a]:o[a+1]] *= eta*om/(2j*pi*n)
    P = np.eye(o[-1])
    for a, n in enumerate(ranks): P[o[a]:o[a+1], o[a]:o[a+1]] -= 1/n
    F = np.eye(o[-1])+P@M@P                      # node averages act as the identity, which changes no other mode
    sym = []
    for l in range(1, ell+1):
        S = np.eye(len(ranks), dtype=complex)
        for a, b, d in arrows:
            Y = np.exp(-2j*pi*d/om); f, g = Y**l/(1-q**l), (q/Y)**l/(1-q**l)
            S[a, b] += eta*f*ranks[b]/ranks[a]; S[b, a] -= eta*g*ranks[a]/ranks[b]
        sym.append(np.linalg.det(S))
    return F, sym
norm = lambda F: abs(np.linalg.inv(F)).sum(1).max()

def bcd(T, N, om, eta, De):
    q = np.exp(-2j*pi/om); h = {"B": 2*N-1, "C": N+1, "D": 2*N-2}[T]; i = np.arange(1, N+1); g = 2 if T == "C" else 1
    x = {"B": (2*N+1-2*i)/(2*h), "C": (N+1-i)/(2*h), "D": (N-i)/h}[T]
    r = lambda t: sum(Rp(t, np.exp(-2j*pi*d/om), q, om)+Rp(-np.asarray(t), np.exp(-2j*pi*d/om), q, om) for d in De)
    p, m = r(np.add.outer(x, x)), r(np.subtract.outer(x, x)); M = p-m; np.fill_diagonal(M, 0)
    dg = (p+m).sum(1)-np.diag(p)-np.diag(m)+(r(x) if T == "B" else 4*r(2*x) if T == "C" else 0)
    return np.eye(N)+eta*om/(2j*pi*g*h)*(M+np.diag(dg))

if __name__ == "__main__":
    shift = lambda d, eta: d+(1+eta)/2           # {Delta} in the black hole region
    print("1. SYM with B, C, D: norm of the inverse at N = 10, 30, 90, and the limiting first eigenvalue")
    for eps, th in ((0.9, .4), (1.8, .5), (3., .3)):
        om = eps*np.exp(1j*pi*th); r = np.array([.62, .65, .73]); xi = np.array([.021+.013j, -.017+.019j, 0]); xi[2] = -xi[0]-xi[1]
        for eta in (-1, 1):
            De = shift(r*(om-eta/2)+xi, eta); q = np.exp(-2j*pi/om); Y = np.exp(-2j*pi*De/om); Y = Y if eta < 0 else q/Y; lim = np.prod(1-Y)/(1-q)
            for T in "BCD":
                Fs = [bcd(T, N, om, eta, De) for N in (10, 30, 90)]; ev = np.linalg.eigvals(Fs[-1])
                print(f"  {T} eps={eps} eta={eta:+d}", *("%.4f" % norm(F) for F in Fs), " limit %.4f%+.4fi, nearest eigenvalue off by %.1e" % (lim.real, lim.imag, abs(ev-lim).min()))
    print("2. Laufer's theory, SU(N) x SU(2N): the symbol should be (1-s^3)(1-s^7)/((1+s^4)^2(1+s^2))")
    for eps, th in ((0.9, .4), (2.5, .35)):
        om = eps*np.exp(1j*pi*th); w = om+.5; ar = [(1, 1, w/2), (1, 1, 3*w/4), (0, 1, w/2), (1, 0, w/2)]
        s = np.exp(-2j*pi*w/(4*om)); pred = (1-s**3)*(1-s**7)/((1+s**4)**2*(1+s**2))
        out = [su_quiver((N, 2*N), ar, om, -1) for N in (5, 15, 30)]
        print(f"  eps={eps}", *("%.4f" % norm(F) for F, _ in out), " symbol minus prediction %.1e" % abs(out[0][1][0]-pred))
    print("3. SU(N) x SU(N) with three pairs of bifundamentals, R-charge 2/3: the symbol vanishes when Y = sqrt(3)-2")
    om0 = 1/((3j/(2*pi))*(np.log(2-3**.5)+1j*pi/3))
    for d in (0, 1e-3, 1e-2):
        om = om0+d; w = om+.5; ar = [(0, 1, 2*w/3)]*3+[(1, 0, 2*w/3)]*3; out = [su_quiver((N, N), ar, om, -1) for N in (4, 8, 16, 32)]
        print("  omega = %.5f%+.5fi" % (om.real, om.imag), "|symbol| %.1e" % abs(out[0][1][0]), " norm of inverse at N=4,8,16,32:", *("%.3g" % norm(F) for F, _ in out))
