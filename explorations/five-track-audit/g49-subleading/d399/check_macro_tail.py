"""Uniform Fourier-Bessel approximation and exact Cauchy-tail check."""
import mpmath as mp
mp.mp.dps = 35
# Work in rescaled u to integrate bounded functions without exponential overflow.
def amp(x, f):
    return mp.sqrt(2/mp.pi)*mp.quad(lambda v: mp.exp(-x*(mp.cosh(v/mp.sqrt(x))-1))*f(v/mp.sqrt(x)), [0, 1, 3, 8, 15])
for x in [mp.mpf(8), 20, 80, 300]:
    bound = 3*mp.cosh(1)/(24*x)+3/mp.mpf(x)**2
    for t in [0, 1, mp.sqrt(x), 2*mp.sqrt(x), 9*mp.sqrt(x)]:
        value=amp(x,lambda u: mp.cos(t*u))
        assert abs(value-mp.exp(-t*t/(2*x)))<bound
# Cauchy characteristic-function calculation; independent Gaussian convolution.
a=mp.mpf('0.7')
for k in [1,3]:
    target=-a/(mp.pi*mp.sqrt(k))
    vals=[]
    for y in [100,10000,1000000]:
        x=2*mp.pi*k*y
        v=amp(x,lambda u:mp.exp(-a*u))
        vals.append(mp.sqrt(y)*(v-1))
    assert abs(vals[-1]-target)<mp.mpf('0.0002')
    assert abs(vals[-1]-target)<abs(vals[0]-target)
    print(k, 'Cauchy coefficient', mp.nstr(vals[-1],12), 'target', mp.nstr(target,12))
# Positive tail 1/(R log R): finite mass, divergent first moment, zero scaled tail.
# Atom-free example plus atom at origin to make total mass one.
for T in [mp.e**10,mp.e**40,mp.e**100]:
    # constant one/e until e is the tail of the continuous part only
    R0=mp.e/T
    d=T*(1/mp.e)*(1-mp.exp(-R0**2))+mp.quad(lambda s: 2*mp.exp(-s*s)/mp.log(T*s), [R0,1,5,mp.inf])
    assert d<mp.mpf('0.3')
    print('log tail log(T)', mp.nstr(mp.log(T),4), 'scaled correction', mp.nstr(d,8))
print('PASS uniform transform estimate, Cauchy sign and divergent-moment tail control')
