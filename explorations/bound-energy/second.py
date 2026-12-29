"""D249 SECOND.md. Exact exterior tests by OpenAI Codex, no outer cutoff."""
from mpmath import mp
from match import N, amplitude, controls, core, energy, exterior_slope, solve as ground

CASES = (("0.08", "0.0002", "0"), ("0.10", "0.0003", "0.5"),
         ("0.07", "0.00012", "1"))
PRECISIONS = (40, 60)


def overtone(b):
    def residual(p):
        k = mp.mpf("0.5") - p*b**2
        c = core(b, k)
        return (mp.fsum(2*n*v for n, v in enumerate(c))
                - exterior_slope(b, k) * mp.fsum(c)) / b

    p = mp.findroot(residual, (0, 1), tol=mp.power(10, 8-mp.dps))
    assert abs(residual(p)) < mp.power(10, 14-mp.dps)
    k = mp.mpf("0.5") - p*b**2
    c = core(b, k)
    # No interior node. For -2<a<-1, U''=a(a+1)U(a+2,4,z)>0
    # by the positive integral for U with first parameter a+2>0.
    # A negative value at the surface and a positive one at z=4
    # thus imply exactly one exterior node. This check uses no Q2.
    assert mp.fsum(map(abs, c[1:])) < 1 and abs(c[-1]) < mp.eps
    a = 1-1/k
    assert -2 < a < -1 and 2*b*k < 4
    assert mp.hyperu(a, 2, 2*b*k) < 0 < mp.hyperu(a, 2, 4)
    f1 = mp.fsum(c)
    inner = mp.fsum(u*v/(3+2*(i+j)) for i,u in enumerate(c) for j,v in enumerate(c))
    outer = -f1**2 * mp.diff(lambda t: exterior_slope(b, t), k) / (2*b**2*k)
    assert outer > 0
    return k, 1/mp.sqrt(4*mp.pi * (inner + outer)), c


def solve(case):
    s, C, d = map(mp.mpf, case)
    omega = mp.pi * s
    x = (1 + d/N) * omega
    b = C*x**2
    first = ground(case)
    k, psi0, c = overtone(b)
    mean = mp.quad(lambda r: mp.pi*r*mp.sinpi(r)*mp.polyval(c[::-1], r*r), [0, 1])
    F = 3 * psi0 * (mp.fsum(c) - (1-3*s**2)*mean)
    t = (C*x*k)**2
    shift = -(1 + d/N) * t / (1 + mp.sqrt(1-t))
    ticks = (d-mp.nint(d)) + N*shift
    Y2 = energy(C, F, omega, amplitude(d/N + shift, ticks) / omega)
    ratio = Y2 / first["Y"]
    Q2 = 8 * (mp.mpf("0.25") - k**2) / b**2
    return dict(kappa1=first["kappa"], kappa2=k, Y1=first["Y"], Y2=Y2,
                ratio=ratio, Q2=Q2, ratio_error=abs(ratio*(128 if d==1 else 8)-1),
                Q2_error=abs(Q2/mp.mpf("0.8")-1))


def run():
    results = {}
    for dps in PRECISIONS:
        mp.dps = dps
        controls()
    for dps in PRECISIONS:
        mp.dps = dps
        for case in CASES:
            r = results[dps, case] = solve(case)
            print(dps, case, "one exterior node, zero interior nodes")
            for key, value in r.items():
                print(" ", key, mp.nstr(value, 27))
    within = all(max(r["ratio_error"], r["Q2_error"]) < mp.mpf("0.01")
                 for r in results.values())
    resolved = True
    for case in CASES:
        lo, hi = (results[dps, case] for dps in PRECISIONS)
        for key in ("ratio", "Q2"):
            change = abs(lo[key]/hi[key] - 1)
            print(case, key, "relative change", mp.nstr(change, 9))
            resolved &= change < mp.mpf("0.005")
    print("Exact exterior forecast", "PASS" if within else "MISS",
          "refinement", "PASS" if resolved else "UNRESOLVED")
    assert within and resolved
    return results


if __name__ == "__main__":
    run()
