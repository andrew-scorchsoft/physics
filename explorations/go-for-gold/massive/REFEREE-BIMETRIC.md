# Referee report: one massless plus one massive graviton

30 December 2026. Hostile check by an AI agent (Claude) of [BIMETRIC.md](BIMETRIC.md). No specialist has checked it. Units: graviton mass m = 1.

## Verdict

I couldn't break the calculation. The exclusion **stands with fixes**: it needs an infrared cutoff and covers only the standard bimetric action. It isn't at the project's bar yet.

| Claim | Verdict |
| --- | --- |
| Amplitudes and sum rules | STANDS |
| Nothing grows faster than s² at fixed t when β₁ = β₃ | STANDS |
| s³ rule, using only \|t\| ≤ 4m² | STANDS, but overstated at the quoted cutoff |
| β₁ = β₃ line excluded | STANDS, now with a formula |
| "Below about 130m, any mass ratio" | STANDS WITH FIXES; the number looks too cautious |
| Massless pole only delays failure | STANDS WITH FIXES: finite infrared cutoff only |
| 2311.00022's "always" is wrong | STANDS |

## 1. Infrared: the weakest point

**With no infrared cutoff there's no useful bound.** The log grows without limit as L → ∞. [2102.08951](https://arxiv.org/abs/2102.08951), section 3.7, says that in D = 4 "the action on gravity is logarithmically divergent". It then demands positivity only for b < b_max, as here with b_max = L. Resumming the eikonal phase ([2501.17949](https://arxiv.org/abs/2501.17949), section 5.2.2) replaces the log by something of order 1/(G s₀), by my estimate: far too big to exclude anything. So the claim needs a physical cutoff, such as the Hubble length.

**What survives my attack**
- *Two subtractions.* Smearing helps. The functionals fall like b⁻³, so |1 − S| ≤ 2 bounds the smeared amplitude by a constant times s. [2202.08280](https://arxiv.org/abs/2202.08280) argues this way for D > 4 and says D = 4 needs "a more careful treatment". Plausible, not proven.
- *Graviton loops.* Fixed-t rules go bad at small t. The relative size is G s₀ ln(mL), below about 10⁻⁷ whenever strong coupling lies above 130m.
- *Signs.* Massless and massive exchange both have positive, factorised residues.

Analyticity at such large |t| remains unproven (`REFEREE.md`).

## 2. The s³ rule

Crossing turns 11→11 into 1,−1→1,−1, so a₂ is a sum of two positive averages and a₃ their difference, with one more 1/s. There's no massless pole in a₃. My separate solver puts the equal-mass limit at β₋ = 0.3 between 200,000 and 260,000m² (log 140). Theirs is 229,000m².

**Overstated:** at s₀ = 16,000m² this step alone allows |β₋| up to about 1.1. The exclusion there comes from using all the rules together.

**Growth:** at β₋ = 0, all 625 helicity amplitudes have s³ to s⁶ coefficients below 10⁻¹² (`refb_growth.py`).

## 3. Independent amplitudes

`refb_amp.py` uses the full Ricci tensor, no matrix square root and no gauge fixing.
- Nine helicity amplitudes at three points match `bigamp.py` to 10⁻⁷ or better. E.g. 00→00 is 18.2726150128 in both at s = 11.3, t = −1.7, x = 0.5, β = (0.4, 0.1, 0.4).
- Six entries of the high-energy table in [2609.10760](https://arxiv.org/abs/2609.10760) agree to 0.3% at s = 4,000, up to sign conventions. A seventh, tiny one is 9% off.
- The sum rules match contour integrals at six new points to 10⁻⁹.

## 4. The exclusion, redone

**A certificate with no grid** (`refb_hand.py`; PROVED at leading order given the sum rules; no second reader). Use two functionals whose transforms are the squares (J₁(z)/z)² and (J₂(z)/z)², with z = b√T/2 and T the largest |t|. They're positive at every b. Mixed to cancel β₊, at β₋ = 0 and equal Planck masses they require

−5T²/6144 + 29T/768 + ¼[(7/4 − 6/T)ℓ − ½ − (5/4)(¾ − 6/T)] ≥ 0, with ℓ = ln(L√T) + γ − 2 ln 2.

| | dRGT | x = 0.99, log 75 | x = 0.5, log 75 | x = 0.5, log 140 |
| --- | ---: | ---: | ---: | ---: |
| This formula: fails above \|t\|/m² | 54 | 74 | 225 | 298 |
| `dual.py` | 17 | 63 | 222 | 293 |

Discretisation in `dual.py` lets through dips of relative size 10⁻⁴ only.

**Finite s₀** (`refb_finite.py`, `refb_scan.py`; NUMERICAL). This uses exact kernels, exact Wigner functions, separate s and u channels, and a first-order penalty for crossing. One functional excludes every β₁, β₂, β₃ and every mass ratio at log 140, with s₀ = 16,000m² and |t| ≤ 400m². Another does it at **s₀ = 5,000m²** and |t| ≤ 350m², about **71 graviton masses**. The 71 needs its own referee, because second-order crossing is dropped.

## 5. What is excluded

The two-derivative Hassan–Rosen action on flat, proportional backgrounds, at tree level, with a gap up to the cutoff.

**Escape routes**
1. New states below the cutoff.
2. Loss of fixed-t analyticity or of the s² bound, or infrared physics that isn't a cutoff.
3. Extra contact terms as strong as the bimetric ones. At |t| = 400m² they'd have to change the s²t growth by roughly 40%. So this tests one action, not every effective theory.
4. Curved space with m ~ H.

**Explicit completions.** I see no conflict. Kaluza–Klein gravity has more spin-2 states within a few m, DGP has a continuum, and string towers start near their first massive spin-2. That's from their spectra; I didn't compute their sum rules.

**Q ≤ 1/4** is right: Q = x(1 − x). M_f is measured after rescaling f to match g.

## Is it already known?

Not that I found (two arXiv queries, plus the papers above).
- [2311.00022](https://arxiv.org/abs/2311.00022) claims: "We prove that the scattering amplitude grows strictly faster than s² in any such theory." If so, the growth bound it assumes would already exclude bimetric gravity. But β₁ = β₃ is a counterexample, in two codes and in the leading terms of 2609.10760. I didn't find their error or open their notebook.
- [1708.05716](https://arxiv.org/abs/1708.05716) calls the bimetric case "a natural direction to pursue".

## Fixes needed

Put the infrared cutoff in the headline, add escape route 3, say step 1 is weak at s₀ = 16,000m², and use the finite-s₀ result once it's checked.
