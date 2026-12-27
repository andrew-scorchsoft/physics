"""The effects D21 first asked about, at lengths where gravity has been measured.  hbar, G, c SI.
Each uses the least total noise, 8 pi hbar G/(c^3 p^2) per direction, cut off at wavenumber K, and is an
order-of-magnitude estimate (factors of order 1 to 10 not kept) unless marked.
Run: python longwave.py
"""
import numpy as np
hb, G, c = 1.054571817e-34, 6.67430e-11, 299792458.; l2 = hb*G/c**3; yr = 3.156e7; mas = 4.848e-9
K = 1/52e-6; v = 370e3/c
print("speed through the cosmic frame / c:", f"{v:.2e}")
P = hb*G*K**3/(3*np.pi)                      # exact for a point mass, Newton's part only, sharp cut at K
print(f"heating at rest: {P:.1e} W/kg;  part that depends on our motion ~ v^2 x that = {P*v*v:.1e} W/kg;  copper limit 1e-10 -> short by {1e-10/P:.0e} and {1e-10/P/v/v:.0e}")
print(f"split in top speeds from the noise ~ (l K)^2 = {l2*K*K:.0e};  published limits reach about 1e-17 to 1e-19 (blurry-network/leak)")
k = 1/7.0e6; th = np.sqrt(l2*k**3*c*yr)
print(f"Gravity Probe B, one year at orbit scale: least random drift ~ {th/mas:.0e} mas; error 7.2 mas, signal 37.2 mas")
print(f"light over 1 Gpc: least random bend ~ {np.sqrt(l2*K**3*3.0857e25):.0e} rad")
print(f"alpha1, alpha2: 0 at linear order if only the noise has a frame. With a cut-off K in the average pull, corrections ~ (1/(AU K))^2 = {(1/(1.496e11*K))**2:.0e}; limits ~4e-5 and 1.6e-9")
