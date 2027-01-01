import itertools
import math
import sympy as s
from scipy.integrate import quad
from scipy.special import kve

t,a,b,c,d=s.symbols('t a b c d', real=True, nonzero=True)
L=t*b*b+c*c/t
M=t*a*a+d*d/t
assert s.expand(L*M-(a*c+b*d)**2-(t*a*b-c*d/t)**2)==0

for k in range(1,8):
    divs=[a for a in range(1,k+1) if k%a==0]
    axis=[]
    res=[]
    for a,b,c,d in itertools.product(range(-k,k+1), repeat=4):
        if a*c+b*d != k: continue
        if a*b==c*d==0: axis.append((a,b,c,d))
        if a*b*c*d>0:
            assert a*c>0 and b*d>0
            res.append((a,b,c,d))
    assert len(axis)==4*len(divs)
    if k==1: assert not res
    q=sum(4*(t*s.Rational(a*a,k)+1/(t*s.Rational(a*a,k))) for a in divs)
    assert s.simplify(q-4*(t+1/t)*sum(a*a for a in divs)/k)==0

# Exact rescaled Bessel contribution at f=1 for two mixed labels with different saddle scales.
def integrate_label(y,n,w):
    a,b=n;c,d=w;k=a*c+b*d
    ts=math.sqrt(c*d/(a*b))
    # compact smooth radial h(t), supported over [ts/2,2ts], h(ts)=1
    def h(t):
        u=math.log(t/ts)/math.log(2)
        return math.exp(1-1/(1-u*u)) if abs(u)<1 else 0
    def fun(t):
        D=t*a*b-c*d/t
        r=math.hypot(k,D)
        # exact action gap avoids catastrophic cancellation
        gap=D*D/(r+k)
        return h(t)*2*y/t*kve(0,2*math.pi*y*r)*math.exp(-2*math.pi*y*gap)
    return quad(fun,ts/2,2*ts,points=[ts],epsabs=1e-10)[0],1/(2*ts*abs(a*b))

for n,w in [((1,1),(1,1)),((1,2),(3,1)),((-1,2),(-2,1))]:
    obs,expected=integrate_label(1000,n,w)
    print(n,w,obs,expected)
    assert abs(obs/expected-1)<1e-3
print('all compact radial and axis identities pass')
