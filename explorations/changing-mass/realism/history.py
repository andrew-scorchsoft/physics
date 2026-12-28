"""How much noise does a CHANGING mass add through cosmic history, if the final mass sits in the kernel and only the
difference dm2(t) = m^2(t) - m_final^2 is inserted? Exponent X = Int s dt with s = 0.2549 |dm2| l (4D links, leading order;
flat-space rate used inside each Hubble time: CONJECTURE). X<<1 means the noise never starts to grow.
Radiation era: H = 1.66 sqrt(g*) T^2/MP, t = 1/2H. Planck units. Mass switched on at Tc=160 GeV: m^2(T)=m0^2 (1-T^2/Tc^2)."""
import numpy as np
EP=1.2209e19; k=.2549; tP=5.391e-44
def t_of(T,g): return 1/(2*1.66*np.sqrt(g)*(T/EP)**2)
Tc=160.; g=106.75
print("t(160 GeV) = %.2g s"%(t_of(Tc,g)*tP))
for n,m in (("Higgs",125.2),("top mass",172.6),("electron",.511e-3)):
    tc=t_of(Tc,g); M2=(m/EP)**2
    before=k*M2*tc                      # mass zero from t=0 to tc: dm2=m0^2
    after=lambda T:k*M2*tc*np.log(t_of(T,g)/tc)   # dm2=m0^2 T^2/Tc^2 = m0^2 tc/t
    print(f"{n:9s} X before the switch {before:.2g}; after it, down to 1 GeV {after(1.):.2g}, to 1 MeV {after(1e-3):.2g}")
    # if instead all of m0^2 stays inserted: time after the switch until noise = signal at blur 1/m
    print("            all inserted instead: first e-fold (rms) at t = %.2g s, noise=signal at blur 1/m at %.2g s"%(2/(k*M2)*tP,3*np.log(EP/m)/(k*M2)*tP))
print("Uniform thermal mass dm2 = c g^2T^2 in the radiation era: X = 0.2549 c g^2 T^2 t = %.2g c g^2 per e-fold of time; from 1 MP to 160 GeV (%.0f e-folds of t): %.2g c g^2"%(k/(2*1.66*np.sqrt(g)),2*np.log(EP/Tc),k/(2*1.66*np.sqrt(g))*2*np.log(EP/Tc)))
print("A mass equal to T/x when it switches on: X = %.2g /x^2 (g*=106.75), %.2g /x^2 (g*=10)"%(k/(2*1.66*np.sqrt(g)),k/(2*1.66*np.sqrt(10))))
age=4.35e17/tP
for n,m in (("electron",.511e-3),("Higgs",125.2),("top mass",172.6)):
    s=k*(m/EP)**2*age
    print(f"{n:9s} today: X over the age of the universe if ALL inserted {s:.2g}; so a lasting offset dm2/m^2 is harmless (X<1) below {1/s:.1g}, and noise stays under signal (X<{3*np.log(EP/m):.0f}, blur 1/m) below {3*np.log(EP/m)/s:.1g}")
print("\nGLOW. Continuum field with the mass (or the difference dm2) switched on only at Poisson points = white-noise mass, strength kap=dm2^2 l^4.")
print("First order: pairs per volume per time = kap L^4/(128 pi^4), energy rate = kap L^5/(96 pi^4), L = largest momentum that feels it (PROVED for this model; infinite with no L).")
rhoc=3.7e-47/EP**4     # critical density, 3.7e-47 GeV^4
for n,m in (("electron",.511e-3),("Higgs",125.2)):
    kap=(m/EP)**4
    L=(rhoc*96*np.pi**4/(kap*age))**.2
    print(f"{n}: kap={kap:.2g}; energy made in the age of the universe reaches the critical density if L > {L*EP:.2g} GeV; with L = Planck it is {kap/(96*np.pi**4)*age/rhoc:.1g} times critical")

print("\nThe same for a Higgs-sized difference inserted only while the mass is changing (t ~ 9e-12 s, T=160 GeV):")
kap=(125.2/EP)**4; tc=t_of(160.,106.75); rho=np.pi**2/30*106.75*(160/EP)**4
print("energy made / energy present = %.1g (L/Planck)^5, so harmless only if L < %.1g GeV"%(kap*tc/(96*np.pi**4)/rho,(rho*96*np.pi**4/kap/tc)**.2*EP))
