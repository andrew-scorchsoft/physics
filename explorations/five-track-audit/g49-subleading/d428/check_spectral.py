"""D428 signed spectral pushforward and protected identity angular controls."""
import mpmath as mp
mp.mp.dps=45
for s in map(mp.mpf,[".1",".3","1","2"]):
    direct=(2/mp.pi)*mp.quad(lambda th: mp.sin(th)**2/(2*(mp.cosh(s)-mp.cos(th)))**2,[0,mp.pi/2,mp.pi])
    assert abs(direct-1/mp.expm1(2*s)) < mp.mpf('1e-40')
    for b in map(mp.mpf,[".01",".001",".0001"]):
        a=mp.mpf("2")
        E0=mp.mpf("3")
        f=lambda x: 2*mp.pi*x
        lap=mp.quad(lambda x: a*mp.cos(f(x))*mp.exp(-s*(E0+b*mp.cos(f(x)))),[0,1])
        assert abs(lap+a*mp.exp(-s*E0)*mp.besseli(1,s*b))<mp.mpf("1e-40")
        inv=mp.quad(lambda x: a*mp.cos(f(x))/(E0+b*mp.cos(f(x))),[0,1])
        exact=a/b*(1-E0/mp.sqrt(E0**2-b**2))
        assert abs(inv-exact)<mp.mpf("1e-37")
        assert abs(inv/b)<1
tv=mp.quad(lambda th: abs(mp.cos(th)),[0,mp.pi/2,mp.pi])/mp.pi
assert abs(tv-2/mp.pi)<mp.mpf("1e-40")
print("D428: exact angular identity, Bessel transform and signed inverse moment agree.")
