import mpmath as mp
mp.mp.dps=40

def cutoff(t,C,q,D,s):
    # original angular-extracted radial integral (below fixed displacement cut).
    l=t/C
    return t**q*mp.quad(lambda r:r**(D-1)*mp.exp(-r*r)*mp.gammainc(s,0,r/l), [0,l,mp.mpf(1),mp.inf])

def tail(t,C,q,D,s):
    # Independently integrate the original H representation first over no r cutoff.
    # H=t-dependent scaled displacement; r=u/H gives the rescaled exact tail.
    l=t/C
    return t**q*l**D*mp.quad(lambda u:u**(D-1)*mp.exp(-(l*u)**2)*mp.gammainc(s,u,mp.inf),[0,1,mp.inf])

for n in range(3):
    for q,D,s in [(0,3+2*n,3),(1,2+2*n,4),(2,1+2*n,3),(1,4+2*n,3)]:
        t=mp.mpf("0.003"); C=mp.mpf("1.7")
        full=t**q*mp.gamma(s)*mp.gamma(mp.mpf(D)/2)/2
        actual=tail(t,C,q,D,s)
        direct=full-cutoff(t,C,q,D,s)
        assert mp.almosteq(actual,direct,rel_eps=mp.mpf("1e-24"))
        asym=t**q*(t/C)**D*mp.gamma(s+D)/D
        err=t**q*(t/C)**(D+2)*mp.gamma(s+D+2)/(D+2)
        assert 0<=asym-actual<=err
for D,s in [(-1,3),(-2,4),(-3,5)]:
    t=mp.mpf("0.0001"); C=mp.mpf("1.7")
    q=3-D
    expected=t**q*(t/C)**D*mp.gamma(s+D)/(-D)
    assert abs(cutoff(t,C,q,D,s)/expected-1)<mp.mpf("0.001")
for s in [3,4,5]:
    # Difference at shrinking t over many decades removes the bounded constant.
    C=mp.mpf("1.7"); q=3
    a=mp.mpf("1e-6"); b=mp.mpf("1e-8")
    slope=(cutoff(b,C,q,0,s)/b**q-cutoff(a,C,q,0,s)/a**q)/mp.log(a/b)
    assert abs(slope/mp.gamma(s)-1)<mp.mpf("1e-8")
# Neutral-density half-order with h=tr^-1 Z/kappa.
for n in range(3):
    D=2+2*n; s=4
    mean=mp.gamma(s)*mp.gamma(mp.mpf(D)/2)/2/mp.gamma(n+mp.mpf("1.5"))
    assert mp.almosteq(mean,3*mp.gamma(n+1)/mp.gamma(n+mp.mpf("1.5")))
# Displacement phase logarithm after subtracting first M-1 exact Taylor terms.
# The finite part is removed by differencing at two U values.
def log_residual(n,U):
    M=3+2*n
    integ = 2/mp.gamma(mp.mpf(M)/2)*mp.quad(lambda r:r**(M-1)*mp.exp(-r*r-U/r),[0,U,1,mp.inf])
    poly=sum((-U)**k*mp.gamma(mp.mpf(M-k)/2)/(mp.factorial(k)*mp.gamma(mp.mpf(M)/2)) for k in range(M))
    return (integ-poly)/U**M
# Need more precision for n=2 because U^7 is tiny.
mp.mp.dps=75
for n in range(3):
    M=3+2*n
    a=mp.mpf("1e-5"); b=mp.mpf("1e-7")
    slope=(log_residual(n,b)-log_residual(n,a))/mp.log(a/b)
    target=2*(-1)**M/(mp.factorial(M)*mp.gamma(mp.mpf(M)/2))
    assert abs(slope/target-1)<mp.mpf("1e-4"), (n,slope,target)
# Moving collar check: relative tail / t goes to zero for q=1.
for beta in [mp.mpf("0.2"),mp.mpf("0.8")]:
    for n in range(3):
        t=mp.mpf("1e-12"); C=t**beta
        D=2+2*n; s=4
        v=tail(t,C,1,D,s)
        expected=t*(t/C)**D*mp.gamma(s+D)/D
        assert 0 < v <= expected
        assert abs(v/expected-1)<mp.mpf("0.05")
print("PASS: 12 finite collar differences, exact bounds, singular/marginal regimes, neutral density, first phase log n=0,1,2 and moving cuts.")
