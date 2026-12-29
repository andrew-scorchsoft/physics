"""D263 route H. Turn published limits into limits on one medium scale L (GeV). Inputs are quoted in H-FINGERPRINTS.md."""
import numpy as np
hc=1.973269804e-7   # eV m
MP=2.435e18; EPl=1.221e19  # GeV reduced / full
pr=lambda *a:print(*a)
# 1 gap for breaking the constraint: gravitational-strength Yukawa range < 38.6 um
pr('gap > %.2e eV'%(hc/38.6e-6))
# 2 graviton dispersion w^2=k^2+A k^4, GWTC-4.0 90%: -620..190 eV^-2
pr('graviton L > %.3f eV (faster) , %.3f eV (slower)'%(190**-.5,620**-.5))
# own estimate: phase A k^3 D/2 = 1 rad for 1 Gpc, 200 Hz
k=2*np.pi*200/2.998e8*hc; D=3.086e25/hc
pr('own estimate, one 1 Gpc event at 200 Hz: L > %.1e eV'%((k**3*D/2)**.5))
# 3 photon time of flight, 4 photon decay
pr('photon time of flight L > %.1e GeV'%(6e-8*EPl))
# w^2=k^2(1+k^2/L^2) decays to e+e- above k^2/L^2=4m^2/k^2; LHAASO 1.42 PeV
E=1.42e6; m=.511e-3; pr('photon decay (faster only) L > %.1e GeV'%(E*E/(2*m)))
# 5 one-scale squeeze. Crab: L/sqrt(eta)>2e16 GeV. graviton loop |d c^2|=C L^2/(12 pi^2 MP^2)
kap=6e-20; Lc=2e16
dc=.5*(Lc/MP)**2/(12*np.pi**2); pr('loop dc at Crab limit = %.1e *C ; measured |kappa|<%.0e ; mismatch %.1e'%(dc,kap,dc/kap))
pr('scale-free product dc*(1/L^2): predicted %.1e*C, allowed %.1e GeV^-2'%(1/(24*np.pi**2*MP**2),kap/Lc**2))
pr('loop alone: L < %.1e GeV/sqrt(C)'%(MP*np.sqrt(kap*24*np.pi**2)))
pr('so eta (matter bending per medium scale) < %.1e/C'%(kap/dc))
# 6 ordinary-force loops, Collins et al: dc ~ alpha/pi
pr('alpha/pi / 6e-20 = %.1e'%(1/137.036/np.pi/kap))
# 7 can matter loops pull graviton speed into line below L? shift ~ N m^2/(192 pi^2 MP^2)*2
pr('top-mass threshold shift of c_g ~ %.0e'%(100*173.**2/(96*np.pi**2*MP**2)))
# 8 dilution of the medium: Gdot/G=(-5.0+-9.6)e-15/yr
H0=67.4/3.0857e19*3.15576e7; pr('H0=%.2e/yr ; |dlnG/dlna| < %.1e (2 sigma)'%(H0,(5.0e-15+2*9.6e-15)/H0))
# 9 anomaly A11: 0.0037 dex in star speed against preferred-frame size
v=369.8/2.998e5; a1=7.2e-5; pr('A11 fractional %.1e ; alpha1*v^2/2 = %.0e ; v itself %.1e'%(10**.0037-1,a1*v*v/2,v))
# 10 Sakharov weights: contribution to 1/G ~ N0+2N_Dirac-4N1 (heat kernel, minimal scalars)
N0,ND,N1=4,45/2,12; tot=N0+2*ND-4*N1; pr('SM weights sum',tot,': scalars',N0/tot,'fermions',2*ND/tot,'vectors',-4*N1/tot,'; one neutrino species',1/tot)
