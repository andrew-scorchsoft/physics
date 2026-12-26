# Blind calculation: sodium-cluster interference against the LVK background limit

Blind: nothing in explorations/ligo/, registry/ or git history was opened. (CLAUDE.md was in the prompt.)

## Sources opened
- arXiv 2605.05375v2 (action, positivity, tensor spectrum); 2507.21211v1 and its SI (interferometer)
- 2608.23477v1 (LVK O1-O4c1, Table of upper limits); 2508.20721v1 (O1-O4a)
- 2511.10738v1, footnote behind the "D2 >~ 1e-71" quoted by 2605.05375

## 1. Contrast loss
The action has (1/8) dT D0 dT, D0=(8 pi G)^2 D2^-1, D2^-1 = alpha gg - beta gg. For dust this is
Lambda = (8 pi^2 G^2/c^3)(alpha-beta) Int dt d3x (Delta rho)^2, contrast factor exp(-Lambda).
Integrating out the metric adds only positive terms (paper, "effective decoherence rate"), so Lambda is a minimum.
Talbot-Lau, first fringe harmonic: separation rises linearly 0 -> hL/(mvd)=107 nm at G2, back to 0 at G3; total time 2L/v=12.3 ms.
m=172 kDa, v=160 m/s, L=0.983 m, d=133 nm, R=4.11 nm at 980 kg/m3, 7482 atoms.
- (a) Int(D rho)^2 = 2 N mNa^2/V_nuc, uniform nuclei of radius 3 fm
- (b) 2 m^2/V (1-0.75R/S)
- (c) exact infimum. For each chord of length 2q along the grating direction (2q<S), averaging over s uniform in (0,S):
  <Int(f-f_s)^2> = 2[Int f^2 - mu^2/(2S)] >= 2 mu^2 [1/(2q)-1/(2S)] by Cauchy-Schwarz.
  Minimising over how mass is shared between chords gives 2m^2/Int d2r[2qS/(S-q)]. It equals (b) to about 1e-4.
  Simplest version (discard all time with s<2R): 5% weaker, no other input.
Contrast limit: the paper's global factor 0.78 (Lambda<=0.248). Alternative: its 5% quantile tau=2.84e15 s run through its own
R_1 formula gives 0.693 (Lambda<=0.366). Averages use the paper's grating model (143-197 kDa, mean 172; sigma_v=10 m/s); effect 3-4%.
The grating model gives visibility 0.140, times 0.78 = 0.109 (measured 0.08-0.10).

## 2. Minimum D
alpha > 3 beta gives alpha-beta > 2alpha/3, so D = 1/alpha > (2/3)/(alpha-beta)_max. With beta<=alpha/4: 3/4 (12% higher).
beta -> -infinity only strengthens it. beta >= alpha/3 is outside the theory (non-positive).
Results, and all variants: bounds.out.

## 3. Maximum D
Omega = D w^3/(12 pi^2 H0^3), re-derived independently from stochastic energy injection (agrees). Index 3.
LVK O1-O4c1 at 25 Hz, 95%: 7.5e-10 uniform prior, 2.6e-10 log-uniform -> D <= 2.4e-67, 8.5e-68.
Replacing the constant friction by the cosmic history (2 H0 Int a dt = 1.06) lowers both by 6%.

## 4. Ratios: see bounds.out. Least Lambda at D_max(uniform): 8e16 (a), 238 (b,c).

## 5. Checks
Density matrix (1024^2, 60 steps per arm): ratio 0.7766 v 0.7768 predicted; 0.3780 v 0.3786.
Random-potential waves (6000 realisations): 0.1226/0.1578 = 0.777 +- 0.003 v 0.7768. kT=1 in nummc.out.
These check geometry and the exponent's shape, not the prefactor from the action.

## Ambiguities
- "V" in 2511.10738 is the wave-packet volume (d^3). The action has rho configurations, so V is the matter volume.
  With V=S^3=(107 nm)^3 the minimum is 5.7e-68, and nothing is contradicted (ratio 4.3). This choice decides (b),(c).
- Their formula also lacks the factor 8 pi^2 found here: tau there is D c^3 V/(2 G^2 M^2 ..), here D c^3 V/(16 pi^2 G^2 M^2).
- Nuclei "3 fm": as uniform radius. Radius 3.86 fm would multiply the minimum by 0.47. Nucleon structure would raise it.
- Same alpha at nm/fm and at 25 Hz (~1e7 m) is assumed. Linearised, Markovian, dust source; nuclear stresses ignored.
- In (b),(c) escape would need the mass spread over ~700-1000 times the cluster volume, or D ~700-1000 times larger at nm scales.
