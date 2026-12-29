"""D249. Independent frozen tests using a regular power series and Tricomi U.
OpenAI Codex numerical tester. Requires mpmath. No exterior cutoff.
"""
from mpmath import mp

N = 8
CASES = (("0.03", "0.000003", "0"), ("0.05", "0.000010", "0.5"),
         ("0.08", "0.000020", "-0.5"), ("0.05", "0.000010", "1"))


def kernel(delta):
    """L(1+delta). Use the actual frequency shift throughout."""
    if delta == 0:
        return mp.one
    return (2 * mp.sinpi(N * delta) / (mp.pi * N * delta * (2 + delta)))**2


def amplitude(delta, cycles):
    """Integral in units of 1/Omega. cycles = N*delta mod integers."""
    if delta == 0:
        return mp.j * mp.pi * N
    return mp.expm1(2 * mp.pi * mp.j * cycles) / (delta * (2 + delta))


def energy(C, F, Omega, integral, alpha=1):
    return 4 * mp.pi * C * alpha * abs(F * integral)**2 / (mp.mpf("1.5") * Omega**2)


def controls():
    # With C=0, u(0)=0 gives u proportional to sinh(t*r) for t>0.
    # Its log slope t*coth(t)>0 cannot equal -t. The threshold u=r
    # is also not square-integrable. Verify the sign at three scales.
    assert all(t * mp.coth(t) > 0 > -t for t in map(mp.mpf, ("0.01", "1", "50")))
    assert energy(1, 1, 1, amplitude(0, 0), alpha=0) == 0
    k = [mp.sqrt(mp.mpf(z)**2 - 1) for z in ("0.99", "1", "1.01")]
    assert mp.im(k[0]) > 0 and mp.re(k[0]) == 0 and k[1] == 0 and k[2] > 0
    print("alpha=0: zero energy, C=0: no bound state, exterior k/m:", mp.nstr(k, 10))
    off = kernel(mp.mpf("99.03125"))
    print("L(100.03125)", mp.nstr(off, 16))
    assert kernel(0) == 1 and kernel(mp.one / N) == 0 and off < mp.mpf("1e-9")
    for delta, expected in ((mp.zero, mp.j), (mp.one / N, mp.zero)):
        integral = mp.quad(lambda t: mp.sin(t) * mp.exp(mp.j * (1 + delta) * t),
                           [2 * mp.pi * n for n in range(N + 1)])
        error = abs(integral / (mp.pi * N) - expected)
        print("normalised amplitude error", 1 + delta, mp.nstr(error, 6))
        assert error < mp.mpf("1e-10")
        assert abs(amplitude(delta, 0) / (mp.pi * N) - expected) < mp.mpf("1e-10")


def core(b, kappa):
    """psi(r)/psi(0) = sum c[n] * r**(2*n) for r <= 1."""
    c = [mp.one]
    for n in range(mp.dps // 2):
        c.append((((b*kappa)**2 - 3*b) * c[n] + (b*c[n-1] if n else 0))
                 / (2*(n+1)*(2*n+3)))
    return c


def exterior_slope(b, kappa):
    """Exterior log derivative of psi, not r*psi, at the matching sphere."""
    a, z = 1 - 1/kappa, 2*b*kappa
    return -z/2 - z*a * mp.hyperu(a+1, 3, z) / mp.hyperu(a, 2, z)


def match(b):
    def residual(p):
        k = 1 - p*b**2
        c = core(b, k)
        return (mp.fsum(2*n*v for n, v in enumerate(c))
                - exterior_slope(b, k) * mp.fsum(c)) / b

    p = mp.findroot(residual, (0, 2), tol=mp.power(10, 8-mp.dps))
    assert abs(residual(p)) < mp.power(10, 18-mp.dps)
    k = 1 - p*b**2
    c = core(b, k)
    # No interior nodes. For -1<a<0, U'(a,2,z)=-a U(a+1,3,z)>0,
    # so positivity at the match also excludes exterior nodes.
    assert mp.fsum(map(abs, c[1:])) < 1 and abs(c[-1]) < mp.eps
    assert -1 < 1-1/k < 0 and mp.hyperu(1-1/k, 2, 2*b*k) > 0
    f1 = mp.fsum(c)
    interior = mp.fsum(u*v/(3+2*(i+j)) for i,u in enumerate(c) for j,v in enumerate(c))
    # For u=r*psi the derivative of the boundary log slope wrt (b*k)^2
    # is -integral_1^infty u^2 dr / u(1)^2 by the Wronskian identity.
    exterior = -f1**2 * mp.diff(lambda t: exterior_slope(b, t), k) / (2*b**2*k)
    psi0 = 1 / mp.sqrt(4*mp.pi * (interior + exterior))
    return k, psi0, c


def solve(case):
    s, C, d = map(mp.mpf, case)
    Omega = mp.pi * s
    x = (1 + d/N) * Omega
    b = C*x**2
    k, psi0, c = match(b)
    def weight(r):
        return mp.pi * r * mp.sinpi(r)
    mean = mp.quad(lambda r: weight(r) * mp.polyval(c[::-1], r*r), [0, 1])
    F = 3 * psi0 * (mp.fsum(c) - (1-3*s**2)*mean)
    # Rationalise sqrt(1-t)-1 before subtracting the integer cycle.
    t = (C*x*k)**2
    shift = -(1 + d/N) * t / (1 + mp.sqrt(1-t))
    delta = d/N + shift
    ticks = (d-mp.nint(d)) + N*shift
    Y = energy(C, F, Omega, amplitude(delta, ticks) / Omega)
    scale = 216 / mp.pi**2 * C * b**3 * N**2
    if d == 1:
        return dict(kappa=k, Y=Y, lifted=Y/scale, shift=shift)
    Ypt = scale * kernel(delta)
    D = s**2 * (1-Y/Ypt) / b
    W = mp.quad(lambda r: weight(r)*(r**2/2-r**4/20), [0, 1])
    forecast = 2 * (mp.mpf("1.2")*s**2 + (1-3*s**2)*(mp.mpf("0.45")-W)/3)
    return dict(kappa=k, Y=Y, Ypt=Ypt, ratio=Y/Ypt, D=D,
                forecast=forecast, relative_error=abs(D/forecast-1))


def passed(r):
    if "lifted" in r:
        return 0 < r["lifted"] < mp.mpf("1e-18")
    return (mp.mpf("0.999") < r["ratio"] < 1
            and mp.mpf("0.999999") < r["kappa"] <= 1 + mp.mpf("2e-11")
            and r["relative_error"] < mp.mpf("0.01"))


def run():
    results = {}
    for dps in (40, 60):
        mp.dps = dps
        controls()
        for case in CASES:
            r = solve(case)
            print(dps, case, "PASS" if passed(r) else "MISS")
            for key, value in r.items():
                print(" ", key, mp.nstr(value, 27))
            results[dps, case] = r
    ok = all(passed(r) for r in results.values())
    for case in CASES:
        lo, hi = results[40, case], results[60, case]
        changes = {"kappa_abs": abs(lo["kappa"] - hi["kappa"])}
        for key in (("lifted",) if "lifted" in hi else ("D", "Y")):
            changes[key + "_rel"] = abs(lo[key]/hi[key]-1)
        print(case, {k:mp.nstr(v, 7) for k,v in changes.items()})
        ok &= (changes["kappa_abs"] < mp.mpf("1e-8")
               and changes.get("Y_rel", 0) < mp.mpf("1e-7")
               and max(changes.get("D_rel", 0), changes.get("lifted_rel", 0)) < mp.mpf("0.005"))
    assert ok
    return results


if __name__ == "__main__":
    run()
