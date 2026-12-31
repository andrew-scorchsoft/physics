"""D308: exact toy flat-valley scaling and numerical cross-check, not physical OSFT."""
import math
from scipy.integrate import quad
from scipy.special import gamma
def exponent(m,p,q):
    return (p+(m-1)*q-m)/(2*m)
def scaled_limit(m,p,q):
    assert p>q and p%2==q%2==0
    return gamma((q+1)/2)*gamma((p-q)/(2*m))/m
def valley(g,m,p,q):
    # u>0 and w=u*v>0; both original variables have even parity.
    # For each u integrate Gaussian w, retaining extra v^4 as cutoff.
    delta=g**(1-2/m)
    def f(u):
        if u==0: return 0.
        integ=quad(lambda w:w**q*math.exp(-w*w-delta*(w/u)**4),0,9,epsabs=2e-9)[0]
        return u**(p-q-1)*math.exp(-u**(2*m))*integ
    return 4*quad(f,0,2,epsabs=2e-8,limit=150)[0]
for m,p,q in [(4,4,0),(6,4,0),(6,6,0),(4,6,0),(5,4,2)]:
    target=scaled_limit(m,p,q)
    x=valley(1e-12,m,p,q)
    print(f"m={m} p={p} q={q}: exponent={exponent(m,p,q):+.6f}; scaled={x:.10f}; exactly {target:.10f}; rel.err={(x/target-1):+.2e}")
    assert abs(x/target-1)<.02
for m in (4,6,8):
    assert exponent(m,m,0)==0
    assert abs(scaled_limit(m,m,0)-math.pi/m)<1e-14
print('All checks passed; compare the scaled coefficient, not the total unscaled moment.')
