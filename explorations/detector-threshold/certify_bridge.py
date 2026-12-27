"""Radial second moment and finite bridge bounds in BRIDGE.md, python-flint 0.9.0."""
from certify_mass import A, lam, kappa, nodes, l1, pi, series_disk
from flint import arb, acb


def panel(left, right, depth=0):
    assert depth < 40
    centre, half = (left+right)/2, (right-left)/2
    radius = arb(half)*3/2
    if centre-radius > arb(2)**-18 and centre+radius <= 625:
        p, err = series_disk(acb(-centre), radius)
        maximum = l1(p)+err
        lower = abs(1-p[0])-(maximum-abs(p[0]))
        if lower > abs(1-p[0])/4:
            bound = (centre+radius)*(maximum/lower)**2
            total = arb(0)
            for x,w in nodes(32):
                f = p(-x*half/radius)+acb(arb(0,err),arb(0,err))
                total += w*(centre+x*half)*(f/(1-f)).imag**2
            error = 16*bound*arb("2.5")**(-64)
            return half*(total+arb(0,error.upper()))
    return panel(left,centre,depth+1)+panel(centre,right,depth+1)


def survival_bound(L):
    # Prove P(S>1)>0.52 via the compact chain majorant.
    from math import factorial
    from check_mean import coefficients
    a = coefficients()
    M = arb("1.02")
    upper = arb(0)
    for j in range(512):
        s = arb((j+0.5)/512, 0.5/512)
        volume = (pi/24)*s*s
        f = (-volume).exp()*sum(a[i]*volume**i/factorial(i) for i in range(6))
        assert abs(f)<M
        upper += (abs(f)+M*((M*volume).exp()-1))**2
    p = 1-pi*upper/(1024*lam**2)
    print("Tail lower", p.lower().str(8))
    assert p>arb("0.52")
    q = 32*lam
    c = arb(1)/(32*L)**2
    k_weight = 1/(2*q).bessel_i(0)
    # For U,V iid Beta(1,k), lower bound P(UV<c) on 96 log panels.
    edges = [c**(arb(j)/96) for j in range(97)]
    lower = arb(0)
    for k in range(1,90):
        k_weight *= q*q/k**2
        tail = [(1-v)**k for v in edges]
        bad = 1-tail[-1]+sum((tail[j+1]-tail[j])*(1-tail[96-j])
                             for j in range(96))
        lower += k_weight*(1-(1-arb("0.52")*bad)**(k+1))
    print("Deficit lower", lower.str(8))
    return lower


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    delta = 2**-12
    small = pi*(sum(abs(a)*arb(delta)**(j-2)
                    for j,a in enumerate(A) if j>=2)+arb("1e-40"))
    small /= (kappa*arb("0.404"))**2
    outer = arb(2000)/(1-arb(2000)/512**2)
    main_part = panel(delta,512.)
    tail = (delta**2*small**2+outer**2/512**2)/2
    norm = 8*pi**3*lam**2
    print("Radial mean between", (main_part/norm).str(10),
          "and", ((main_part+tail)/norm).str(10))
    assert main_part/norm > arb("4.062") and (main_part+tail)/norm < arb("4.082")
    assert survival_bound(10)>arb("0.72")
    for L in [10,20,50,100,200,500]:
        q = lam*32
        N = 1+q*(2*q).bessel_i(1)/(2*q).bessel_i(0)
        mu = (main_part+tail)/norm
        x = mu*lam**2/L**2*(1+1/N)
        assert x<1
        deficit = mu/(L**2*32**2*(2*q).bessel_i(0))+N*x*(1-x.log())
        if L == 100:
            assert deficit < arb("0.227")
        if L == 500:
            assert deficit < arb("0.013")
        print("L", L, "deficit upper", deficit.str(8))


if __name__ == "__main__":
    main()
