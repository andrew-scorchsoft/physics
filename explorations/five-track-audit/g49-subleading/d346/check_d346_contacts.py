import sympy as S
import mpmath as mp
h,L,U,s=S.symbols('h L U s', positive=True)
C=16/h**2*((1+h/(4*U))*S.exp(-h/(4*U))-(1+h/(4*L))*S.exp(-h/(4*L)))
assert S.simplify(S.limit(C,h,0)-(L**-2-U**-2)/2)==0
assert S.simplify(S.limit((C-(L**-2-U**-2)/2)/h,h,0)+(L**-3-U**-3)/12)==0
f=S.exp(-h/(4*s))*s**-3
def lap(f): return S.expand(4*h*S.diff(f,h,2)+12*S.diff(f,h))
f4=f
for _ in range(4): f4=lap(f4)
scaled=S.simplify(f4.subs(s,S.symbols('v',positive=True)*h)*h**7)
assert h not in scaled.free_symbols
print('four fixed-coordinate Laplacians, h-scaled s integration gives h^-6:',scaled)
mp.mp.dps=40
fn=S.lambdify((h,s),f4,'mpmath')
for H in [mp.mpf('0.25'),mp.mpf('0.125'),mp.mpf('0.0625')]:
    n=mp.quad(lambda t: fn(H,t),[H,2*H])*H**6
    ref=mp.quad(lambda t: fn(1,t),[1,2])
    assert abs(n-ref)<mp.mpf('1e-32')
print('nonzero scaled contact coefficient:',ref)
assert abs(ref)>mp.mpf('1e-8')
# Shift U/h by κ h: exact nonzero first correction after h^-6.
# derivative of integral w.r.t scaled upper length is f4(1,b).
a=fn(1,2)
assert abs(a)>mp.mpf('1e-8')
print('nonzero linear shift coefficient:',a)
for H in [mp.mpf('0.1'),mp.mpf('0.01'),mp.mpf('0.001')]:
    actual=(mp.quad(lambda t:fn(H,t),[H,(2+H)*H])*H**6-ref)/H
    assert abs(actual-a)<10*H
# direct six dimensional Fourier Gaussian radial normalization and finite stub test
for H in [mp.mpf('0.2'),mp.mpf('1')]:
    v=mp.quad(lambda t:t**-3*mp.exp(-H/(4*t)),[1,2])
    cv=16/H**2*((1+H/8)*mp.exp(-H/8)-(1+H/4)*mp.exp(-H/4))
    assert abs(cv-v)<mp.mpf('1e-35')
print('fixed stub entire / shrinking-stub countermodel assertions passed')
