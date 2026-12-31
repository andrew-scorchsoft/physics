"""Exact double-pole subtraction for the provisional spectator disk Gamma ratio."""
import mpmath as mp
mp.mp.dps=90
def r(a,N):
    return -N*mp.fprod(1-a/j for j in range(1,N+1))
def h(a,d,N):
    B=-N+d
    return mp.gamma(a)*mp.gamma(B+1)/mp.gamma(a+B)-B/a-r(a,N)/d
def h0(a,N):
    Hm=mp.harmonic(N-1)
    rp=mp.diff(lambda x:r(x,N),a)
    return r(a,N)*(Hm-mp.euler-mp.digamma(a))+rp+N/a
for N in [1,2,3,5,10,20,100]:
    H=mp.harmonic(N)
    H2=mp.fsum(mp.mpf(1)/j**2 for j in range(1,N+1))
    H3=mp.fsum(mp.mpf(1)/j**3 for j in range(1,N+1))
    e2=(H**2-H2)/2
    e3=(H**3-3*H*H2+2*H3)/6
    values=[1+N*H,-H-N*(H**2-2*mp.zeta(2)-3*H2)/2,
            N*(4*e3-mp.harmonic(N-1)*e2-mp.zeta(2)*H-mp.zeta(3))]
    for a,d in [(mp.mpf('0.03'),mp.mpf('1e-25')),(mp.mpf('-0.02'),mp.mpf('-1e-25'))]:
        assert abs(h(a,d,N)-h0(a,N)) < mp.mpf('1e-17')
    a=mp.mpf('1e-16')
    zero=(h0(a,N)+h0(-a,N))/2
    first=(h0(a,N)-h0(-a,N))/(2*a)
    second=((h0(2*a,N)+h0(-2*a,N))-(h0(a,N)+h0(-a,N)))/(6*a*a)
    for actual,target in zip([zero,first,second],values):
        assert abs(actual-target)<mp.mpf('1e-22')*max(1,abs(target)),(N,actual,target)
    print(N,*[mp.nstr(x,12) for x in values])
# The local two-variable limit is not contaminated by a path through the two poles.
for N in [1,4,12]:
    target=1+N*mp.harmonic(N)
    for a,d in [(mp.mpf('1e-20'),mp.mpf('-2e-20')),
                (mp.mpf('1e-12'),mp.mpf('-1e-25')),
                (mp.mpf('1e-25'),mp.mpf('1e-12'))]:
        assert abs(h(a,d,N)-target)<mp.mpf('1e-8')
print('All independent Gamma residue and finite Taylor checks passed.')
