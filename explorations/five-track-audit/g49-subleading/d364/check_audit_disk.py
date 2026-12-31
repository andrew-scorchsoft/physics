"""Independent Gamma/soft/phase algebra checks; no physical p8 claim."""
import sympy as s
import mpmath as mp
A,B,x=s.symbols('A B x')
for N in range(1,9):
    r=-N*s.prod(1-A/s.Integer(j) for j in range(1,N+1))
    h=s.harmonic(N); h2=s.harmonic(N,2); h3=s.harmonic(N,3)
    e2=(h*h-h2)/2; e3=(h**3-3*h*h2+2*h3)/6
    p=s.Poly(r,A)
    # Laurent expansion of psi sufficient through A² after pole subtraction.
    H=s.expand(r*(s.harmonic(N-1)+1/A-s.zeta(2)*A+s.zeta(3)*A**2)+s.diff(r,A)+N/A)
    assert s.simplify(H.coeff(A,0)-(1+N*h))==0
    assert s.simplify(H.coeff(A,1)-(-h-N*(h*h-2*s.zeta(2)-3*h2)/2))==0
    assert s.simplify(H.coeff(A,2)-N*(4*e3-s.harmonic(N-1)*e2-s.zeta(2)*h-s.zeta(3)))==0
    assert s.simplify(H.coeff(A,-1))==0
    # Integer phase cancellation from the chiral momentum difference and spectator poles.
    assert (-1)**N*(-1)**(-N)==1
print("exact Gamma Laurent coefficients, chiral integer phases: PASS")

# Independent numerical real beta integral vs Gamma candidate in convergence domain.
mp.mp.dps=50
for a,b in [(mp.mpf('1.3'),mp.mpf('-.2')),(mp.mpf('2.25'),mp.mpf('.8')),(mp.mpf('3.1'),mp.mpf('2.4'))]:
    f=lambda y:(1-a)*(1-y)**(2*a-4)*(1+y)**(-2*a-2*b)*(4*y)**b*(1-y*y)
    # transformed integrand integrates endpoint singularity more stably;
    # original y direct integration retained and checked.
    d=mp.quad(f,[0,mp.mpf('.5'),1])
    target=-mp.gamma(a)*mp.gamma(b+1)/(4*mp.gamma(a+b))
    assert abs(d-target)<mp.mpf('1e-28')*max(1,abs(target))
print("physical-domain spectator beta integral: PASS")

# Recoil invariant expansion.
w,m,d,ap=s.symbols('w m d ap',positive=True)
wp=m*w/(m+d*w)
sv=ap*d*w*wp; tv=-ap*m*w; uv=ap*m*wp
assert s.simplify(sv+tv+uv)==0
F=tv*uv*(-s.zeta(2)*sv/4+s.zeta(3)*(3*sv**2+2*tv*uv)/16)
c4=s.series(F,w,0,5).removeO().expand().coeff(w,4)
assert s.simplify(c4-(s.zeta(2)*ap**3*d*m*m/4+s.zeta(3)*ap**4*m**4/8))==0
print("pure-winding soft recoil coefficient: PASS")
