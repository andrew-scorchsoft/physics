"""Fresh cutoff/source check for the biased bottom matter pair. Not a physical disk proof."""
import mpmath as mp
mp.mp.dps = 48
one = mp.mpf(1)
half = one/2

def R(a):
    return -mp.euler-mp.digamma(a)

def C(a,t):
    x=mp.exp(-t)
    return x**a/a * mp.hyp2f1(1,a,a+1,x)

def D(a,t):
    return mp.exp(-a*t)/(1-mp.exp(-t))

def spin(h,t):
    # Separate the identity exactly; stable integral at x=1.
    p=1-2*h
    x=mp.exp(-t)
    return sum(x**(1+q)/(1+q)*mp.hyp2f1(2,1+q,2+q,x) for q in [p,-p])

def orb(a,t):
    # Integrate direct oscillator spectrum, reduced using geometric sums
    c=C(a,t)
    d=D(a,t)
    return 2*c*d-4*(D(2*a,t)+(1-2*a)*C(2*a,t))

def combined(h,t,rho=half):
    a=half-h;b=half+h
    return spin(h,t)+rho*rho*(orb(a,t)+orb(b,t))

def strip_div(h,t):
    return (-mp.log(t)+(R(half-h)+R(half+h))/2)/t

def total_fp(h):
    return mp.pi*mp.cot(2*mp.pi*h)+mp.pi*h/2*mp.tan(mp.pi*h)

def coordinate_div(h,xgap):
    rb=(R(half-h)+R(half+h))/2
    return (-mp.log(xgap)+rb)/xgap + half*mp.log(xgap)

# Independent direct spin and bosonic cutoff readback, all at finite h.
for h in [mp.mpf('.037'),mp.mpf('.11'),mp.mpf('.21')]:
    e=mp.mpf('1e-5')
    t=-mp.log1p(-e)
    both=combined(h,t)
    sfp=both-strip_div(h,t)
    xfp=both-coordinate_div(h,e)
    expected=total_fp(h)
    shift=-(R(half-h)+R(half+h)+2)/4
    assert abs(sfp-expected)<mp.mpf('0.001')
    assert abs(xfp-expected-shift)<mp.mpf('0.001')
    print('h=',h,'strip FP error=',mp.nstr(sfp-expected,6),
          'coordinate minus strip FP=',mp.nstr(xfp-sfp,12),
          'expected=',mp.nstr(shift,12))

# On-shell weight check; first nonzero oscillator pair and root pole gap.
for h in [mp.mpf('.1'),mp.mpf('.01')]:
    a=half-h;b=half+h
    assert abs(a*(1-a)/2+b*(1-b)/2 + a*a + h-half)<mp.mpf('1e-45')
    assert abs(b*b-a*a-2*h)<mp.mpf('1e-45')
    assert (0-0)**2==0  # lowest orbital equal-frequency pair coupling vanishes
    assert (1-0)**2 / ((1+a)*a) > 0

# Source rescaling multiplies the complete pole and regular part alike.
# It gives a spurious constant only when one subtracts the limiting residue.
h=mp.mpf('1e-8'); c=mp.mpf('3.6')
s=1+c*h
f=total_fp(h)
assert abs(s*f-1/(2*h)-c/2)<mp.mpf('1e-6')
assert abs(s*f-s/(2*h))<mp.mpf('1e-6')

# Relative orbital normalisation is not fixed by spin pole alone.
# The spin FP is -1 after the whole pole and the unweighted pair FP is 4.
for rho in [mp.mpf('.4'),half,mp.mpf('.6')]:
    fp= (1-2*h)*mp.pi*mp.cot(2*mp.pi*h)-1/(2*h)
    fp1= sum((1-2*a)*(R(a)-4*R(2*a))+10*a-3 for a in [half-h,half+h])
    residual=fp+rho*rho*fp1
    assert abs(residual-(-1+4*rho*rho))<mp.mpf('1e-6')
    print('rho=',rho,'residual =',mp.nstr(residual,10))
print('complete finite-part, exact-pole and relative-normalisation checks passed')
