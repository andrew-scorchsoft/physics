# MOMENTUM data (zero metric perturbation): Q = (1/8G) int N K'_ij K'_ij, N=(R^2-r^2)/2R, K' transverse traceless with K'_rr(R)=0.
# General l (L=l(l+1) symbolic).  Shows Q-K in closed form for both parities.
import sympy as sp
r,R,L,G=sp.symbols('r R L G',positive=True); la=L-2
N=(R**2-r**2)/(2*R); s2=sp.sqrt(2)
u=sp.Function('u')(r); w=sp.Function('w')(r)
def ibp_zero(D,F,bd):   # check D == d/dr(bd)
    return sp.simplify(sp.expand(D-sp.diff(bd,r)))
# --- harmonics' divergence (1908.01800 app B): magnetic: k1 T1m + k2 T2m
k1=u/r**2; k2=(r*sp.diff(k1,r)+3*k1)/sp.sqrt(la)
print('mag transversality', sp.simplify(3/s2*k1/r+sp.diff(k1,r)/s2-sp.sqrt(la/2)*k2/r))
Q=N*r**2*(k1**2+k2**2)/(8*G)
# K = 2pi int N (1/2)(phi'^2+L phi^2/r^2), phi=pi^{1m}/sqrt(la), pi^{1m}=2 r^2 k1/kap, kap^2=32 pi G
kap2=32*sp.pi*G; phi2=4/(kap2*la)
KI=sp.pi*N*phi2*(sp.diff(u,r)**2+L*u**2/r**2)
extra=sp.pi/R*phi2*u**2
bd=N*u**2/r/(8*G*la)
print('mode I  Q-K-(pi/R)phi^2 - total derivative =',ibp_zero(Q-KI-extra,u,bd))
# --- electric: K' = a T0l + a0t T0t + b T1e + c T2e, a=w/r^3
a=w/r**3; at=-a/s2
b=sp.sqrt(2/L)*(r*sp.diff(a,r)+3*a)
c=(sp.sqrt(L)*at+ (r*sp.diff(b,r)+3*b)/1)/sp.sqrt(la)
print('div r', sp.simplify(2*a/r+sp.diff(a,r)-s2*at/r-sp.sqrt(L/2)*b/r),' div e',sp.simplify(at*sp.sqrt(L/2)/r+3*b/(s2*r)+sp.diff(b,r)/s2-sp.sqrt(la/2)*c/r))
Ph=sp.diff(w,r,2)-L*w/r**2
Q2=N*r**2*(a**2+at**2+b**2+c**2)/(8*G)
# gauge map to 1908.01800's gauge (alpha=0, gamma=-beta sqrt(la), h0l=sqrt(L/2) beta hte): find xi with 2K+L_xi in that gauge
A0,A1,B0,B1=sp.symbols('A0 A1 B0 B1')
xe=(A0*w+A1*r*sp.diff(w,r))/r**2
xr=(sp.sqrt(2*L)*xe-r*2*at)/(2*s2)      # kills T0t
h1=2*b+sp.sqrt(2*L)/r*xr+s2*sp.diff(xe,r)-s2/r*xe
h2=2*c+sp.sqrt(2*la)/r*xe
h0=2*a+2*sp.diff(xr,r)
eqs=[sp.expand((h2+sp.sqrt(la)*h1)*r**3),sp.expand((h0-sp.sqrt(L/2)*h1)*r**3)]
W=sp.symbols('w0:4'); 
def poly(e):
    for n in (3,2,1): e=e.subs(sp.diff(w,r,n),W[n]/r**n)
    e=sp.expand(e.subs(w,W[0])); return [sp.simplify(e.coeff(x)) for x in W]
co=sum([poly(q) for q in eqs],[])
sol=sp.solve([q for q in co if q!=0],[A0,A1],dict=True); print('gauge map:',sol)
P=sp.simplify((r*h2).subs(sol[0]).doit())      # P^II = d/dt(gamma r hte)
print('P^II/ (w"-L w/r^2) =',sp.simplify(P/Ph))
P2=sp.simplify(P/Ph)**2/kap2
KII=sp.pi*N*P2*Ph**2
ex=(sp.diff(w,r)**2+L*w**2/r**2)/(4*G*L*la*R)
D=sp.expand(Q2-KII-ex)
wp=sp.diff(w,r)
bd=(N*wp**2/r - L*N*w**2/r**3 + L*N*w*wp/r**2 - sp.Rational(1,2)*L*sp.diff(N/r**2,r)*w**2 + sp.Rational(1,2)*L*N*w**2/r**3)/(4*G*L*la)
print('mode II residual:',sp.simplify(D-sp.diff(bd,r)))
print('boundary term at R:',sp.simplify(bd.subs(r,R).doit()) if False else sp.simplify((bd).subs(w,sp.Symbol('wR')).doit().subs(r,R)))
print('extra in canonical norm: (Q-K)*Ph^2/P^2 coefficient:',sp.simplify(ex/ (wp**2+L*w**2/r**2)/P2), '(expect pi/R)')
