"""Bounds on noise that acts only on pairs, in SI units, against a gravity-sized scale.
K_E = (power per unit volume) / (pairs per unit volume, n^2/2), in J m^3 / s.
Inputs: Laloe, Mullin, Pearle 1409.5388 (tables I-III); Guillot et al 1901.07998;
Adler et al 1901.10963 and Tilloy, Stace 1901.05477 for the checks."""
import numpy as np
G,hb,kB,a0,u,sig=6.674e-11,1.0546e-34,1.3807e-23,5.2918e-11,1.6605e-27,5.670e-8
mn,Msun=1.6749e-27,1.989e30
print("CHECKS AGAINST SOURCES")
R,M,T=1e4,2e30,0.28e6
P=4*np.pi*R**2*sig*T**4
print(f"  Adler et al table I: P/M should be 2.85e-7 W/kg; we get {P/M:.2e}")
N=M/mn
rc=(G*hb*mn*N/(8*np.sqrt(np.pi)*P))**(1/3)
print(f"  Tilloy-Stace eq 11: r_c bound should be about 1e-13 m; we get {rc:.1e} (power {P:.1e} W)")
print("  Their text prints 'P_rad ~ 10^26 W'. That gives r_c = %.0e m, so it looks like a misprint"%((G*hb*mn*N/(8*np.sqrt(np.pi)*1e26))**(1/3)))

print("\nCOLD CAESIUM, four traps")
m=132.905*u
f=[(20.5,22.0,30.0),(14.3,15.5,21.1),(22,23.5,32),(15.5,16.4,22.6)]
aS=[232,232,250,250]; N0=[7.0e4,8.3e4,8.2e4,9.0e4]; cf=[.76,.75,.71,.82]
Rin=[(.9,.7),(1.1,.2),(.3,.2),(.2,.2)]; tauN=[17.5,28,17.2,24]; depth=[158,79,158,79]
KE=[];nb=[]
for i in range(4):
    w=2*np.pi*np.prod(f[i])**(1/3); a=aS[i]*a0; Nc=cf[i]*N0[i]; ah=np.sqrt(hb/(m*w))
    mu=.5*hb*w*(15*Nc*a/ah)**.4; g=4*np.pi*hb**2*a/m; n=4/7*mu/g
    up=(Rin[i][0]+2*Rin[i][1])*1e-9*kB
    lmin=np.sqrt(hb**2/(m*depth[i]*1e-9*kB))
    KE.append(2*up/n); nb.append(n)
    print(f"  trap {i+1}: mean condensate density {n:.2e} /m3, spacing {n**(-1/3)*1e6:.2f} um, energy/atom < {up:.1e} W, "
          f"K_E < {2*up/n:.1e}, kick stays in the trap if range > {lmin*1e6:.2f} um, event rate const < {1/(n*tauN[i]):.1e} m3/s")
n=np.mean(nb); up=(0.6+2*0.5)*1e-9*kB
Kc=2*up/n; Kg=4*np.pi/3*G*m*hb
print(f"  average 0.6+-0.5 nK/s, upper end 1.6 nK/s: {up:.1e} W/atom, {up*n:.1e} W/m3, K_E < {Kc:.1e} J m3/s")
L0=.2e-6
print(f"  one pair closer than 0.2 um: < {Kc/(4*np.pi/3*L0**3):.1e} W per pair")
print(f"  gravity-sized: rate G m^2/(hbar l) x energy hbar^2/(m l^2) = G m hbar/l^3 = {G*m*hb/L0**3:.1e} W per pair at 0.2 um")
print(f"  K_grav = (4pi/3) G m hbar = {Kg:.1e} J m3/s (no l). Bound/gravity = {Kc/Kg:.0e}")
b=1/(n*np.mean(tauN))
for l in (1e-8,5e-8):
    bg=4*np.pi/3*G*m**2*l**2/hb
    print(f"  shorter range {l*1e9:.0f} nm, use atom loss: event const < {b:.1e}, gravity-sized {bg:.1e} m3/s, ratio {b/bg:.0e}")

print("\nOLD NEUTRON STAR J2144-3933, IF single neutrons inside count as separate particles")
for R in (10e3,11e3,13e3):
    L=4*np.pi*R**2*sig*42000**4; V=4*np.pi/3*R**3; n=1.4*Msun/mn/V
    K=2*L/(n**2*V); Kgn=4*np.pi/3*G*mn*hb
    print(f"  R={R/1e3:.0f} km: L<{L:.1e} W, {L/V:.1e} W/m3, n={n:.1e} /m3, spacing {n**(-1/3)*1e15:.2f} fm, K_E<{K:.1e}, K_grav={Kgn:.1e}, ratio {K/Kgn:.0e}")

print("\nRANDOM CONSTANT xi of phi1^2 phi2^2, variance G m1 m2/(hbar c)")
c=2.998e8
for name,mm in (("neutron",mn),("caesium",m)):
    xi=np.sqrt(G*mm**2/(hb*c)); a=xi/(4*np.pi)*hb/(mm*c)
    print(f"  {name}: xi ~ {xi:.1e}, scattering length xi*hbar/(4 pi m c) = {a:.1e} m")
print(f"  Planck length/(4 pi) = {np.sqrt(G*hb/c**3)/(4*np.pi):.1e} m; caesium's own in these traps = {232*a0:.1e} m")
