"""[referee] The allowed region of (a, c_s) for n = 8, from the sky floor, Newton's cap, fast pulsars and mergers."""
import numpy as np, floor, sky
cap = 4.5e-7*np.pi/32
lo, hi = .99, 1-1e-9
f = lambda c: floor.least(c)[0]*sky.HBC
for e in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6): print(f"c_s = 1-{e:.0e}: least a = {f(1-e):.1e} m, cap {cap:.1e} m", flush=True)
for name, r0 in (("today, 4.5e-4 at 1 mm", 4.5e-7), ("3e-5 at 1 mm", 3e-8), ("2e-6 at 1 mm", 2e-9)): print(f"Newton {name}: a < {r0*np.pi/32:.1e} m")
print("planets: 1/r^2 term r0 = 32a/pi turns an orbit by 2 pi r0/p; Einstein's is 2 pi (3GM/c^2)/p.  Ratio for the Sun %.0e, for the Earth %.0e, at the cap" % (4.5e-7/4430, 4.5e-7/.0133))
print("orbiting pairs: sound/gravitational waves ~ (8a/c_s)(2 Omega)/c_s^5; double pulsar 1.3e-4 needs c_s > %.1e" % ((1.7e-16*4*np.pi/8834.5/1.3e-4)**.2))
print("early universe: the pull is Einstein's only while H < c_s/(16 a); for c_s = 0.1, a = 0.65 nm that is H < %.1f eV, temperature below about %.0e GeV" % (.1/16/6.5e-10*sky.HBC, np.sqrt(.1/16/6.5e-10*sky.HBC*sky.MPl/(1.66*np.sqrt(106.75)))/1e9))
