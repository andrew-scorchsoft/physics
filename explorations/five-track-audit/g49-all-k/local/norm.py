"""Independent bookkeeping of SWY sections 2-4 from annulus-normalised measure (exact)."""
import sympy as sp
k=sp.symbols('k',positive=True); C,tau,al,gs=sp.symbols('C tau alpha g_s',positive=True); V=sp.Symbol('V',positive=True) # V=Vol(SU(k)/Z_k)
R=sp.Rational; pi=sp.pi
def simp(e): return sp.simplify(sp.expand_log(sp.log(e),force=True))
# stage 1: annulus + ghost replacement; per U(k) generator: C * (2 sqrt(pi/C))/4 ; volume of U(k)
VolU=2*pi*sp.sqrt(k)*V
pre=2**(-8*k**2)*C**(-4*k**2)*(2*pi)**(-5*k**2)*(sp.sqrt(pi*C)/2)**(k**2)/VolU
pre*=2**(-6*k)*pi**(-2*k)
# stage 2: Xt=2 sqrt2 chi (6k^2) ; Xt=sqrt2 C^-1/2 a (4(k^2-1)); theta_t=C^-1/2 theta (Berezin, 8(k^2-1))
pre*=(2*sp.sqrt(2))**(6*k**2)*(sp.sqrt(2)/sp.sqrt(C))**(4*(k**2-1))*sp.sqrt(C)**(8*(k**2-1))
# stage 3: centre: Xt^0=sqrt k xt (4), theta^0=sqrt k theta_cm (8, Berezin), xt=sqrt2 x/(pi sqrt al), thetat=theta/(2 pi i)
kx,kt=sp.sqrt(k)**4,sp.sqrt(k)**(-8)
pre_nok=pre*(sp.sqrt(2)/(pi*sp.sqrt(al)))**4*(2*pi)**8
mine=(pre_nok*kx*kt).subs(C,pi**3*tau)
swy=k**R(-7,2)*2**(-3*k**2-6*k+7)*pi**(-9*k**2-2*k-3)*tau**(-R(3,2)*k**2-2)*al**-2/V
print('measure: mine/SWY(4.15) =',sp.exp(sp.simplify(simp(mine/swy))))
# amplitude: vertices, theta integral 3*2^9, tensor (computed separately: (1/576)*18->K/4 etc.), moment 2^6 k^2 C^2
gs2=2**8*pi**5*al**4/tau**2
Zref=2**(3*k**2+6*k-3)*pi**(R(9,2)*k**2+2*k-1)*C**(R(3,2)*k**2)*sp.sqrt(k)*V   # x X_k
A=mine*2**-22*pi**-3*gs2*al**2*3*2**9*2**6*k**2*(pi**3*tau)**2*R(1,576)*24*Zref.subs(C,pi**3*tau)
print('Ahat_k / [4 pi^4 al^4 tau^-2 X_k K(s2+t2+u2)] =',sp.exp(sp.simplify(simp(A/(4*pi**4*al**4/tau**2)))))
print(' (SWY print 1/k)')
# control: 10-dim closed-string count: x:k^{5}, theta:k^{-8}, vol k^{-1/2}
print('10D IIB CM exponent',R(10,2)-R(16,2)-R(1,2),'  D3 exponent',R(4,2)-R(8,2)-R(1,2))
# k=1 direct
W=sp.symbols('W',positive=True)
Z1=pi**3*4*pi**2*sp.integrate(W**2*sp.exp(-W**2/(16*C)),(W,0,sp.oo))
print('Z_1 direct/ref =',sp.simplify(Z1/Zref.subs({k:1,V:1})))
M4=4*pi**2/15*sp.integrate(W**6*sp.exp(-W**2/(16*C)),(W,0,sp.oo)); M0=4*pi**2*sp.integrate(W**2*sp.exp(-W**2/(16*C)),(W,0,sp.oo))
print('k=1 <W^4> coefficient / C^2 =',sp.simplify(M4/M0/C**2))
# cluster decomposition of full k=2 measure at separation r (X-tilde units)
r=sp.symbols('r',positive=True)
P=lambda K,Vol: 2**(-14*K**2-6*K)*pi**(-R(9,2)*K**2-2*K)*C**(-R(7,2)*K**2)/Vol
VU2=sp.Symbol('VU2',positive=True)
off=VU2/(2*(2*pi)**2)*r**2*(16*pi/(C*r**2))**9*(2*C*sp.sqrt(r**2/8))**16
print('cluster: mu_2(sep)/(mu_1^2/2) =',sp.simplify(P(2,VU2)*off/(P(1,2*pi)**2/2)))
# annulus consistency of g^2: with g^2=4h^2 as printed vs 4h
h=sp.symbols('h',positive=True)
for n,pf in (('g^2=4h^2',(2*h)**8),('g^2=4h',(2*sp.sqrt(h))**8)):
    print(n,'=> annulus integral =',sp.simplify(2**-8*C**-4*(C*h)**-5*(C*h)*C**8*pf))
# symbolic X_k from limit: X_k = I_k/(4 pi)^{2(k-1)}
lim=(16*pi*C)**(R(3,2)*k**2)*2**(2*k)*2**(-3*k**2)*VolU*pi**(3*k**2)
print('limit prefactor/ref =',sp.exp(sp.simplify(simp(lim/Zref))), ' vs (4 pi)^(-2(k-1))', sp.simplify(sp.powsimp((lim/Zref/(4*pi)**(-2*(k-1))).subs(k,2))))
