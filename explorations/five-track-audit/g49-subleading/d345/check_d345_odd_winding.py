import math
from scipy.integrate import quad
from scipy.special import zeta
# Direct oscillator sum, truncated exponentially using n*m.
def O(t):
    lim=math.ceil(55/(2*math.pi*t))
    return sum(2*n*n*m**3*math.exp(-2*math.pi*t*n*m)
      for n in range(1,lim+1) for m in range(1,lim//n+1,2))
# Analytic differentiation E2(i/t)-E2(i/(2t))/2.
def E2weightedsecond(t,a):
    # (d/dt)^2 t^-2 E2(i*a/t)
    r=math.exp(-2*math.pi*a/t)
    N=math.ceil(55*t/(2*math.pi*a))
    res=6/t**4
    for k in range(1,N+1):
        sigma=sum(j for j in range(1,k+1) if k%j==0)
        x=2*math.pi*a*k/t
        res-=24*sigma*math.exp(-x)*(6-6*x+x*x)/t**4
    return res
def modular(t):
    return 2/(2*math.pi)**2/24*(E2weightedsecond(t,1)-0.5*E2weightedsecond(t,.5))
for t in [.04,.08,.12,.2,.4,.7,1.0]:
    d=O(t); m=modular(t); lead=1/(16*math.pi**2*t**4)
    print(t,d,m,(d-lead)/lead)
    assert abs(d-m)<1e-10*max(d,1)
for h in [.02,.04,.08]:
    integ=quad(lambda t: t**-3*math.exp(-2*math.pi*h/t)*O(t),.001,10, epsabs=1e-8)[0]
    lead=15/(128*math.pi**8)*h**-6
    print('h',h,'full/leading',integ/lead,'difference',integ-lead)
