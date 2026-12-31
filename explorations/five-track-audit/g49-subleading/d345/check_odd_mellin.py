"""Independent modular verification of the proposed connected lambda^8 oscillator trace."""
import mpmath as m
m.mp.dps=40
pi=m.pi
def odd_trace(t):
    # sum over n,m, odd m only. geometric n moment closed form
    q=m.exp(-2*pi*t)
    return 2*m.fsum(mm**3*q**mm*(1+q**mm)/(1-q**mm)**3 for mm in range(1,2000,2))
def E2(t):
    q=m.exp(-2*pi*t)
    return 1-24*m.fsum(n*q**n/(1-q**n) for n in range(1,1000))
def F_mod(t):
    return ((E2(1/t)-E2(1/(2*t))/2)/t**2-1)/24
def trace_mod(t): return 2*m.diff(F_mod,t,2)/(2*pi)**2
for t in map(m.mpf,['0.04','0.08','0.15','0.25','0.5','1']):
    exact=odd_trace(t)
    mod=trace_mod(t)
    leading=1/(16*pi**2*t**4)
    assert abs(exact/mod-1)<m.mpf('1e-30')
    print("closed t",t,"trace",m.nstr(exact,15),"rel to pure t^-4",m.nstr(exact/leading-1,11))
# Mellin numerator exact s=3 removable singular: Γ(3)×2×ln2×ζ(0)=−2 ln2
for delta in [m.mpf('1e-10'),m.mpf('-1e-10')]:
    ss=3+delta
    v=2*m.gamma(ss)*m.zeta(ss-2)*(1-2**(3-ss))*m.zeta(ss-3)
    assert abs(v+2*m.log(2))<m.mpf('1e-8')
print('All modular and Mellin checks passed.')
