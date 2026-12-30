# Does a massless graviton rescue a massive one? No, on these assumptions

30 December 2026. Work by Claude. [One AI referee](REFEREE-BIMETRIC.md) rebuilt the amplitudes and the exclusion with separate code, couldn't break them, and asked for the fixes made here. Nobody has re-read the fixed version and no specialist has checked it. It doesn't meet the repo's bar yet.

## The question

[2304.02550](https://arxiv.org/abs/2304.02550) says massive gravity alone (dRGT) fails at energies above about 30 graviton masses. Cosmologists mostly use the bimetric version instead: one massless graviton plus one massive one. The massless graviton adds a huge positive term to the sum rule, so it could have been the rescue.

## Answer

**Take the standard two-graviton action in flat space, with nothing else light and a physical cutoff on long distances, such as the Hubble length. It must fail below about 130 graviton masses, whatever the ratio of Planck masses.** (NUMERICAL, on the assumptions below, above all analyticity at large fixed t.) Without that long-distance cutoff there's no useful bound. The leading-order figure is about 55, but its errors aren't under control.

## Prior art

We found no earlier exclusion. I checked INSPIRE citation lists by title (all 78 for 2304.02550, and those of five related papers) and ran about 20 arXiv searches. The close papers:

- **[2311.00022](https://arxiv.org/abs/2311.00022)** (notebook not opened) says a lone massive spin-2 particle coupled to gravity always has an amplitude growing faster than s². It then *conjectures* that this is forbidden. So "it's in the swampland" is already their conclusion. Their "always" looks wrong. When β₋ = 0 (defined below), none of our 97 helicity classes grows faster than s². The referee checked all 625 helicity amplitudes with separate code and agrees. We haven't found the error in their proof or opened their notebook.
- **[2311.17015](https://arxiv.org/abs/2311.17015)** agrees with us for dRGT: the growth is acceptable at c₃ = 1/4.
- **[1708.05716](https://arxiv.org/abs/1708.05716)** and **[1610.02033](https://arxiv.org/abs/1610.02033)** (abstracts read) already select one line of couplings by forbidding time advances. Off that line they already need new physics near the graviton mass, so that part is KNOWN.
- **[2609.10760](https://arxiv.org/abs/2609.10760)** has the bimetric amplitudes and leaves dispersion relations as future work.

We add the exclusion of the surviving line, gravity's pole included, for every mass ratio.

## Set-up

Graviton mass = 1.
- The couplings obey β₁ + 2β₂ + β₃ = 1, with β₋ = β₁ − β₃ and β₊ = β₁ + β₃. In dRGT language c₃ = (1 − β₋/3)/4.
- x = M_f²/(M_g² + M_f²), so x = 1 is dRGT.
- Amplitudes are in units of 1/M_eff² = 1/M_g² + 1/M_f². Massless exchange then has strength **Q = x(1−x) = M_eff²/M_Pl²**.

The amplitudes are rebuilt from the action (`bigamp.py`). They are gauge independent and match the scouts' separate dRGT code to 10⁻¹⁰ at x = 1. Four fixed-t growth coefficients agree exactly with the published table in 2609.10760, including the x dependence (`validate.py`).

## Exact sum rules

`exact.py` fits all 97 independent helicity classes, with residuals below 2×10⁻⁸ and coefficients then turned into fractions (`exact.log`). For fixed t, a₂ is the s² coefficient and a₃ the s³ one.

- a₂(00) = (1+x−6c₃)²/(1−t) + Q/(−t) + constant + **t[3 + 3β₋² + 2(2x−1)β₋ − 8β₊]/72**
- a₂(10) has the same form, with growth **t[4 + β₋² − 4β₊]/96**
- a₂(11) has growth **tβ₋²/64**
- a₃(11) = **−β₋²/96**, with no pole at all, even at t = 0
- Nothing grows faster than s³.

## Argument

**Step 1: β₋ must be nearly zero.** The s³ term is the difference of two positive quantities whose sum is a₂, so |a₃| ≤ a₂/s₀ after averaging over t. This gives s₀ ≤ C/β₋². It needs only |t| ≤ 4m², the range that [2607.15507](https://arxiv.org/abs/2607.15507) accepts (`window.py`):

| Case | C (units of m²) |
| --- | ---: |
| dRGT, small β₋ | about 35 |
| Equal Planck masses, log = 75 | about 11,000 |
| Equal Planck masses, log = 140 | about 21,000 |

This step is weak at modest cutoffs. At s₀ = 16,000m² and log 140 it alone allows |β₋| up to about 1.1, so the exclusion there needs all the rules together.

So even inside that range, dRGT is squeezed to |1 − 4c₃| ≲ 2m/√s₀.

**Step 2: then nothing is left.** Unitarity makes a₂(−q²) an average of J₀(bq) with positive weights. Growth in t of either sign breaks this at large q, so all three growth terms must vanish. That needs β₋ = 0, then β₊ = 3/8 and β₊ = 1 together: impossible.

**Why the massless pole can't help.** It contributes only Q × log(q₁L) to an averaged sum rule, where q₁² is the largest |t| used and L is the infrared cutoff on impact parameter. The bad terms grow like q₁⁴. So the pole delays the failure to |t| ~ m²√(Q log mL), and no further. This is PROVED, as a short argument, given the fitted formulas and the assumptions.

## Numbers

The "log" is ln(mL). It is 75 for m near 1 eV and at most about 140 for any mass below the Planck mass, if L is the Hubble length. Row one is the best case for any β₊ at β₋ = 0. Row two is the largest over 16 values of c₃, for any β₊ (`dual.py`).

| | dRGT | x = 0.99 or 0.01, log 75 | x = 0.5, log 10 | x = 0.5, log 75 | x = 0.5, log 140 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Largest allowed \|t\|/m² | 17 | 63 | 93 | 222 | 293 |
| Largest s₀/m², using \|t\| ≤ s₀/10 | 242 | 656 | 931 | 2,219 | 2,928 |
| As an energy, √s₀/m | 16 | 26 | 31 | 47 | 54 |

**These s₀ values are leading order.** `REFEREE.md` (dRGT only) finds errors up to 4.2|t|/s₀ from spin and about 21m√|t|/s₀ from crossing. At |t| = s₀/10 those could swamp the result. A safer choice is |t| = 400m² and s₀ = 16,000m². The estimated errors are then about 13%, and the worst case in the last column needs an 18% departure.

**The referee's check of that choice** (`refb_finite.py`, `refb_scan.py`, NUMERICAL) uses exact kernels and Wigner functions and a first-order crossing penalty. One functional then excludes every coupling and every mass ratio at log 140, s₀ = 16,000m² and |t| ≤ 400m². Another does so at s₀ = 5,000m², about 71 graviton masses. That smaller number drops second-order crossing and nobody else has checked it, so we don't quote it as the result.

**A version with no grid.** The referee also found a closed formula that excludes β₋ = 0 at leading order. At equal Planck masses it fails above |t| = 225m² (log 75) or 298m² (log 140), next to 222 and 293 here. It has had no second reader.

Named models at x = 0.5 and log 75, leading order (`models.py`):

| Model | Largest s₀/m² |
| --- | ---: |
| β₁ only | 384 |
| β₂ only | 1,323 |
| β₁ = β₃, β₂ = 0 | 1,348 |

**Second method.** `primal.py` searches directly for positive weights instead of a contradiction. It finds the same switch from possible to impossible as `dual.py` in all six cases tried. The referee's separate dRGT code puts the switch at |t| ≈ 37m² over all couplings, and ours peaks at 34m² on a coarse grid.

**The later figures are in [Gravity 48](../../../papers/gravity/gravity-48/README.md).** With exact crossing they are 126, 71 and 30 graviton masses, and its referee made the headline conditional on a tree-level completion. Where the two differ, use the paper.

## What about weak massive coupling?

There is no regime where the dangerous growth is weaker than gravity. (That is about self-scattering only. The coupling to ordinary matter can be tiny, and some helicities can have no massive exchange at all.) The growth has strength 1/M_eff², which is at least four times gravity's 1/M_Pl², because x(1−x) ≤ 1/4 (PROVED). Spin-2 dark matter that barely touches ordinary matter has very unequal Planck masses. That puts it close to the dRGT column, the most excluded one. How it couples to matter doesn't enter.

For massive strength g² and massless strength G, exclusion at |t| = T needs roughly g²(T/m²)² ≳ 2,000 G ln(mL), read off the table.

## How it could be wrong

1. **Analyticity at fixed t down to about −400m².** This is the main weakness. Step 2 assumes it, and it's unproven, as `REFEREE.md` explains. Step 1 doesn't need it.
2. **Two subtractions in four dimensions with a massless graviton.** I assume the amplitude, averaged over t, grows slower than s². Infrared effects are handled only by a cutoff at b = L. As L grows without limit the bound disappears.
3. **Flat space.** This needs m ≫ H, so it doesn't directly exclude dark energy models with m near today's Hubble rate.
4. **Other light particles.** Scalars, vectors or more gravitons near m could change the sum rules. Extra dimensions do that, so they survive.
5. **Tree level.** The strong-coupling scale (m²M_eff)^⅓ must lie well above 130m. Otherwise the theory fails early anyway.
6. **Extra contact terms.** This tests one action, not every effective theory. At |t| = 400m², contact terms that change the s²t growth by roughly 40% would avoid the exclusion.
7. I fitted only elastic helicities. Mixed states can only tighten the bounds. The |t|/s₀ and m√|t|/s₀ corrections are estimated, not bounded.

## What it leaves open

- Which light particles repair the sum rules, and must there be an infinite tower?
- Does the bound survive in de Sitter space with m ~ H?

**Who would care.** People using bimetric gravity for heavy spin-2 dark matter would need new states within about 130 masses. **Next step:** a second check of the 71m figure, and someone who knows the infrared problem in four dimensions.
