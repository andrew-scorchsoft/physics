"""Compare the exact formula in PROOFS.md with a direct product evaluation of the Bethe Ansatz contribution.
N=4 SYM with B, C, D gauge algebra (orthogonal coordinates). Direct side uses only infinite products and numerical Newton."""
import sys
import mpmath as mp
mp.mp.dps = 25
pi, I = mp.pi, mp.mpc(0, 1)

def setup(T, N):
    if T == "B": h = 2*N-1; x = [mp.mpf(2*N+1-2*i)/(2*h) for i in range(1, N+1)]; g = 1
    if T == "C": h = N+1;   x = [mp.mpf(N+1-i)/(2*h) for i in range(1, N+1)]; g = 2
    if T == "D": h = 2*N-2; x = [mp.mpf(N-i)/h for i in range(1, N+1)]; g = 1
    pos = []
    for i in range(N):
        for j in range(i+1, N): pos += [{i: 1, j: 1}, {i: 1, j: -1}]
        if T == "B": pos.append({i: 1})
        if T == "C": pos.append({i: 2})
    centre = {"B": 2, "C": 2, "D": 4}[T]
    return h, x, g, pos, centre

def coroot_basis(T, N):
    b = [[1 if k == i else -1 if k == i+1 else 0 for k in range(N)] for i in range(N-1)]
    last = [0]*N
    if T == "B": last[N-1] = 2
    if T == "C": last[N-1] = 1
    if T == "D": last[N-1] = 1; last[N-2] = 1
    return b+[last]

def run(T, N, om, eta, r=("0.62", "0.65", "0.73"), xi=(mp.mpc("0.021", "0.013"), mp.mpc("-0.017", "0.019"))):
    r = [mp.mpf(s) for s in r]; xi = [xi[0], xi[1], -xi[0]-xi[1]]
    h, x, g, pos, centre = setup(T, N)
    De = [r[a]*(om-mp.mpf(eta)/2)+xi[a] for a in range(3)]
    q = mp.exp(2*pi*I*om); M = int(mp.ceil(75/(2*pi*om.imag)))+2
    ph = lambda z: mp.exp(2*pi*I*z)
    def lth0(z):  # log theta_0 as a sum of logs
        Z = ph(z); return mp.fsum(mp.log(1-Z*q**k)+mp.log(1-q**(k+1)/Z) for k in range(M))
    def lG(z):    # elliptic gamma, p=q
        Z = ph(z); return mp.fsum((k+1)*(mp.log(1-q**(k+2)/Z)-mp.log(1-q**k*Z)) for k in range(M))
    def dlth(z):  # derivative of log theta_0
        Z = ph(z); return mp.fsum(2*pi*I*(-Z*q**k/(1-Z*q**k)+(q**(k+1)/Z)/(1-q**(k+1)/Z)) for k in range(M))
    val = lambda al, u: mp.fsum(c*u[i] for i, c in al.items())
    w = om-mp.mpf(eta)/2
    dP = lambda z: -2*pi*I*z/w+pi*I-dlth(z)
    lP = lambda z: -pi*I*z*z/w+pi*I*z-lth0(z)
    # gradient of sum over adjoint weights, Cartan (zero) weights drop out
    def G(u):
        out = [mp.mpc(0)]*N
        for al in pos:
            v = val(al, u); s = mp.fsum(lP(v+d)-lP(-v+d) for d in De)
            for i, c in al.items(): out[i] += c*s
        return out
    def J(u):
        m = mp.matrix(N, N)
        for al in pos:
            v = val(al, u); s = mp.fsum(dP(v+d)+dP(-v+d) for d in De)
            for i, c in al.items():
                for j, e in al.items(): m[i, j] += c*e*s
        return m
    basis = coroot_basis(T, N); two_rho = [mp.fsum(al.get(i, 0) for al in pos) for i in range(N)]
    B = mp.matrix(basis)
    def logQ(u):
        g_ = G(u); out = []
        for v in basis:
            L = pi*I*mp.fsum(a*b for a, b in zip(two_rho, v))+mp.fsum(a*b for a, b in zip(g_, v))
            out.append(L-2*pi*I*mp.nint(L.imag/(2*pi)))
        return mp.matrix(out)
    u = [om*t for t in x]
    for _ in range(12):
        f = logQ(u); d = mp.lu_solve(B*J(u), -f); u = [a+b for a, b in zip(u, d)]
        if mp.norm(f, mp.inf) < mp.mpf(10)**-24: break
    res = mp.norm(logQ(u), mp.inf)
    H = mp.det(B*J(u)*B.T/(2*pi*I))
    # simply connected group: the orbit has |Z||W| points and kappa = (q;q)^{2r}/|W|, so |W| drops out
    lZ = mp.fsum(lG(val(al, u)+d)+lG(-val(al, u)+d) for al in pos for d in De)+N*mp.fsum(lG(d) for d in De)
    lZ += mp.fsum(lth0(val(al, u))+lth0(-val(al, u)) for al in pos)
    direct = 2*N*mp.fsum(mp.log(1-q**(k+1)) for k in range(M))+mp.log(centre)+lZ-mp.log(H)
    # ---- right-hand side: PROOFS.md, equation (E)
    dim = 2*len(pos)+N; hat = [d/w for d in De]
    R3 = dim*(mp.fsum((a-1)**3 for a in hat)+1); R1 = dim*(mp.fsum(a-1 for a in hat)+1)
    poly = -pi*I/(3*om**2)*w*(w**2*R3-(mp.mpf(1)/4+om**2/2)*R1)
    t = [a/om for a in u]; dl = [a-om*b for a, b in zip(u, x)]
    qt = mp.exp(-2*pi*I/om); ch = lambda l, s: N+mp.fsum(2*mp.cos(2*pi*l*val(al, s)) for al in pos)
    tail = mp.mpc(0); Lm = 1
    while abs(qt)**Lm > mp.mpf(10)**-26 or Lm < 5: Lm += 1
    cur = [d-mp.floor(d.real-d.imag*om.real/om.imag) for d in De]
    ymax = max(max(abs(mp.exp(-2*pi*I*c/om)), abs(qt*mp.exp(2*pi*I*c/om))) for c in cur)
    Lm = max(Lm, int(-60/mp.log(ymax))+2)
    for l in range(1, Lm):
        c_ = I/(2*pi*l)-qt**l/(om*(1-qt**l)); X = ch(l, t)
        for c in cur:
            y = mp.exp(-2*pi*I*c/om); chi = c-om-mp.mpf(1)/2
            # coefficients A, A' of the source with the explicit t removed (t is held fixed by the BAEs)
            tail += X/(l*(1-qt**l))*((c_-(chi+mp.mpf(1)/2)/om)*y**l-(c_+(chi-mp.mpf(1)/2)/om)*(qt/y)**l)
        tail -= 2*qt**l/(l*(1-qt**l))*X
    quad = pi*I*eta/om**2*h*g*mp.fsum(a*a for a in dl)
    sines = mp.fsum(2*mp.log(mp.sin(pi*val(al, t))/mp.sin(pi*val(al, x))) for al in pos)
    K0 = 2*pi*I*eta/om*h*g
    ld = mp.log(mp.det(J(u)/K0))
    rhs = poly+mp.log(centre)+tail+quad+sines-ld
    diff = direct-rhs; diff -= 2*pi*I*mp.nint(diff.imag/(2*pi))
    rem = rhs-poly-mp.log(centre)
    return res, abs(diff), rem, max(map(abs, dl))

if __name__ == "__main__":
    print("type N eta eps | BAE residual | direct minus formula | remainder (beyond the closed form) | N*max|delta|")
    for eps in ("0.4", "0.9"):
        om = mp.mpf(eps)*mp.exp(mp.mpf("0.4")*pi*I)
        for eta in (-1, 1):
            for T, Ns in (("B", (2, 3, 6)), ("C", (2, 3, 6)), ("D", (4, 6))):
                for N in Ns:
                    a, b, c, d = run(T, N, om, eta)
                    print(T, N, eta, eps, "|", mp.nstr(a, 2), "|", mp.nstr(b, 3), "|", mp.nstr(c, 6), "|", mp.nstr(N*d, 4), flush=True)
