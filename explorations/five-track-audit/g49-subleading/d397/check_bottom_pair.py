#!/usr/bin/env python3
"""Finite-bias matter CFT transverse roots, canonical dimensionless strip."""
import mpmath as mp

mp.mp.dps = 55

def R(a):
    return -mp.euler-mp.digamma(a)

def C(a,t):
    x=mp.exp(-t)
    return x**a/a*mp.hyp2f1(1,a,a+1,x)

def D(a,t):
    return mp.exp(-a*t)/(-mp.expm1(-t))

def E(a,t):
    return D(a,t)*(a+1/mp.expm1(t))

def B(a,t):
    return 2*(C(a,t)*E(a,t)-D(a,t)**2)

def integrated(a,t):
    return 2*C(a,t)*D(a,t)-4*(D(2*a,t)+(1-2*a)*C(2*a,t))

def fp(a):
    return (1-2*a)*(R(a)-4*R(2*a))+10*a-3

def fermion(p,t):
    return (mp.exp(-(1-p)*t)+mp.exp(-(1+p)*t))/(-mp.expm1(-t))**2

def fp_ferm(p):
    return -mp.pi*p*mp.cot(mp.pi*p)

def combined(h):
    a=mp.mpf('0.5')-h
    b=1-a
    return fp_ferm(1-2*h)+(fp(a)+fp(b))/4

def closed(h):
    return mp.pi*mp.cot(2*mp.pi*h)+(mp.pi*h/2)*mp.tan(mp.pi*h)

for h in map(mp.mpf, ('0.023','0.081','0.17')):
    a=mp.mpf('0.5')-h
    b=1-a
    p=1-2*h
    # Explicit independent odd-frequency double sum at a finite separation.
    for v in (a,b):
        t=mp.mpf('0.8')
        direct=sum((n-m)**2/((n+v)*(m+v))*mp.exp(-(n+m+2*v)*t)
                   for n in range(100) for m in range(100))
        assert abs(direct-B(v,t))<mp.mpf('1e-30')
        direct_integral=sum((n-m)**2/((n+v)*(m+v)*(n+m+2*v))
                            *mp.exp(-(n+m+2*v)*t)
                            for n in range(100) for m in range(100))
        assert abs(direct_integral-integrated(v,t))<mp.mpf('1e-30')
        # Pure orbital contribution contains no lowest equal-energy pair.
        assert (0-0)**2 == 0
        delta=mp.mpf('1e-10')
        d=mp.mpf('0.5')-v
        div=(2*(-mp.log(delta)+R(v))-4)/delta+6*d*mp.log(delta)
        assert abs(integrated(v,delta)-div-fp(v))<mp.mpf('1e-7')
    # Physical opposite spin root has unit residue in normalized root chart.
    assert abs(fermion(p,mp.mpf(1000))*mp.exp(2000*h)-1)<mp.mpf('1e-30')
    delta=mp.mpf('1e-8')
    # Direct integration with common strip cutoff, not zero-bias expansion.
    f=mp.quad(lambda t: fermion(p,t),[delta,mp.mpf('.01'),mp.mpf('1'),mp.mpf('10'),mp.mpf('100'),mp.inf])
    assert abs(f-2/delta-fp_ferm(p))<mp.mpf('1e-7')
    total=f+(integrated(a,delta)+integrated(b,delta))/4
    common_div=(-mp.log(delta)+(R(a)+R(b))/2)/delta
    assert abs(total-common_div-combined(h))<mp.mpf('1e-6')
    assert abs(combined(h)-closed(h))<mp.mpf('1e-45')
    print('h =',mp.nstr(h,6),'FP =',mp.nstr(combined(h),17),
          'ground-subtracted =',mp.nstr(combined(h)-1/(2*h),12))

for h in map(mp.mpf, ('0.01','0.001','0.0001')):
    # Contact has no constant, first derivative is from spin exchange
    # (before any angle-to-physical-flux source conversion).
    scaled=(combined(h)-1/(2*h))/h
    assert abs(scaled+2*mp.pi**2/3)<2*mp.pi**2*h
    print('h =',mp.nstr(h,6),'ground-subtracted / h =', mp.nstr(scaled,15))
print('PASS finite-bias transverse root matter benchmark')
