"""Check formal compactified bubble normalisation, separated threshold and forward cuts."""
import sympy as S
import mpmath as mp
eta=S.diag(-1,1,1,1)
v=S.Matrix
ks=[v([-1,0,0,-1]),v([-1,0,0,1]),v([1,0,0,1]),v([1,0,0,-1])]
es=[v([0,1,-S.I,0])/S.sqrt(2),v([0,1,S.I,0])/S.sqrt(2)]
es += [S.conjugate(es[0]),S.conjugate(es[1])]
a,b,c,d=[(k*e.T-e*k.T)*eta for k,e in zip(ks,es)]
tr=lambda M:S.expand(S.trace(M))
t8=8*(tr(a*b*c*d)+tr(a*c*b*d)+tr(a*c*d*b))-2*(tr(a*b)*tr(c*d)+tr(a*c)*tr(b*d)+tr(a*d)*tr(b*c))
s=-(ks[0]+ks[1]).dot(eta*(ks[0]+ks[1]))
K=t8/16
assert (t8,K,s)==(64,4,4)
assert K==s*s/4
assert tr(a*b)==s
# Low-energy couplings, all Mpl factors common and stripped.
lam=4*S.pi**3
pref=lam**2/2*4/(16*S.pi**2) # H=4K
assert S.simplify(pref-2*S.pi**4)==0
assert S.simplify(2*pref*S.pi/6-32*S.pi*S.pi**4/48)==0
# Optical theorem: ordered phase space times 1/2!
openCut=lam**2/(16*S.pi)
assert S.simplify(2*pref*S.pi/4-openCut)==0
# Closed forward cut: modulus-squared summed axion and dilaton.
# T3=Mpl^4/(2π)^3, κ²=π/T3². Ω5= π³.
kappa2=64*S.pi**7
phase=S.pi**3/(2*(2*S.pi)**5)
assert S.simplify(phase-1/(64*S.pi**2))==0
assert S.simplify(kappa2*phase-openCut)==0
# Compare explicit radial closed propagator result (Λ²=x integration).
u,x,Q=S.symbols('u x Q',positive=True)
res=S.integrate(u**2/(u+Q),(u,0,x))/(128*S.pi**3)
expected=(x*x/2-Q*x+Q*Q*S.log((x+Q)/Q))/(128*S.pi**3)
assert S.simplify(res-expected)==0
assert S.simplify(kappa2/(128*S.pi**2)*2-openCut)==0

# Finite zero-momentum subtraction: both poles cancel.
mp.mp.dps=60
eps=mp.mpf('1e-17'); y=mp.mpf('1.4');vol=mp.mpf('0.81'); qs=mp.mpf('0.0017')
zero=mp.gamma(eps)*(qs/2)**(-eps)*mp.gamma(1-eps)**2/mp.gamma(2-2*eps)
lim=-mp.euler+mp.log(2)-mp.log(qs)+2
assert abs(zero-1/eps-lim)<mp.mpf('1e-14')
nsec=2*mp.sqrt(vol*y/(2*mp.pi))*mp.gamma(eps-mp.mpf('.5'))*(2*mp.pi**2*y/vol)**(mp.mpf('.5')-eps)*mp.zeta(2*eps-1)
dsec=2/mp.sqrt(mp.pi)*(vol*y/2)**eps*mp.gamma(mp.mpf('.5')-eps)*mp.zeta(1-2*eps)
assert abs(zero+nsec+dsec-(mp.pi*y/3-mp.log(vol*y*qs)+2))<mp.mpf('1e-14')
print("forward t8 and identical-particle open cut normalisation, closed cut and radial propagator, and zero-sector pole cancellation pass")
