# Scout report: cosmology

30 December 2026. One candidate worth a team, one weaker companion. Neither would be a breakthrough. Nobody has checked this.

**Our own earlier work.** Nothing done here. Candidate 1 starts from our unworked idea T13-23.

## 1. Half the "healthy" explanations of DESI have the wrong sign

**Claim.** If dark matter particles never weigh less than they did when the microwave background formed, then no dark sector, coupled or not, can look phantom to someone who takes the matter density from the microwave background. It also can't fit DESI plus that density better than the best ordinary, non-phantom dark energy, and we can compute that limit over every possible shape.

**Argument (short proof, unrefereed).** Let dark matter have mass m and number density n, and let any number of scalar fields have positive kinetic energy K = φ̇². Define apparent dark energy as total dark density minus m\*n, with m\* the mass at recombination. Energy conservation gives

d(ρ_apparent)/d ln a = −3[K + (m − m\*)n].

- If m ≥ m\* throughout, this is never positive. The model sits in the ordinary w ≥ −1 class for every distance measurement.
- If heavy fields sit at the lowest point of V(φ) + m(φ)n (the chameleon or adiabatic case), then as n falls, the mass at the minimum can only rise. This holds for any number of fields, and through jumps. So every such model is in the class.
- What is left: dark matter that **loses** mass through fields that aren't tracking their minimum, a change before recombination, changed gravity, or a data fault.

**First calculation (NUMERICAL).** DESI DR2 BAO, DESI's own compressed microwave background prior (θ\*, ω_b, ω_bc), and public supernova files. Dark energy is a free step function in 91 bins to z = 1100 that may never grow with time. Neutrino mass is 0.06 eV.

| Data | w0wa vs ΛCDM (Δχ²) | Best non-phantom, any shape |
| --- | --- | --- |
| BAO + CMB | −7.9 | **−0.5** |
| + Pantheon+ | −7.3 | −4.6 |
| + Union3 | −13.7 | −10.3 |
| + DES-Dovekie | −10.8 | −8.3 |

- DESI quotes −8.0 for our first w0wa entry, so the pipeline agrees.
- A second optimiser and 12 random starts gave the same BAO + CMB optimum. The global minimum isn't certified yet.
- In 405 fake BAO + CMB datasets drawn from the best non-phantom model, w0wa won by as much as the real data only once (p about 0.002, very rough).
- **Without supernovae, the signal is almost all in the forbidden direction. With supernovae, ordinary dark energy recovers 62 to 77% of it,** and w0wa's extra gain is only 2.4 to 3.5.
- **Which data drive it:** the z = 0.706 galaxies. Drop them and w0wa's gain falls from 7.9 to 3.9. Dropping any other redshift leaves 7.3 or more.
- **Early-universe exit:** shrinking both sound-horizon rulers by 0.4% takes ΛCDM from 15.3 to 10.9, and by 0.8% takes the non-phantom class from 14.8 to 8.0.

**Why this clashes with print.** These papers have dark matter gaining mass and use that to explain the crossing:
- Khoury, Lin and Trodden, 2503.16415 (PRL). Its equation 5 needs a mass that was lower in the past.
- The same authors, 2607.16191. Mass falls before recombination, stays put, then rises. They report Δχ² = −8.9 for BAO + CMB alone. If the bound carries over, late-time distances give at most about 0.5 of that. The rest must come from their early-universe change or from effects outside the compressed prior.
- Wang, Guo and Wang, 2610.40347. Energy flows to dark matter, with a 3.5% mass deficit at recombination and Δχ² = −7.25 with DES-Dovekie. That's inside our −8.3 limit, as the theorem says. Its crossing comes from subtracting today's dark matter mass.
- Delaunay et al., 2607.28721. Same direction.

They aren't wrong by their own definition, which measures against today's mass. Our point is that the late mass gain does none of the phantom work.

**Closest papers opened.**
- Lewis and Chamberlain, 2412.13894: null-energy inequalities on BAO distances, and the qualitative verdict that DESI pulls the wrong way. No interacting models and no best fit over all shapes. This is the main threat to novelty.
- Sapone and Arratia, 2611.12792: a phantom look needs mass loss (their equation 13), about 5 to 7%, and a coupling of at least 0.047 to 0.058. They don't treat mass gain or tracking.
- La Penna et al., 2612.17194: the mass-loss direction fits, with a 6% drop and Δχ² about −15.
- Liu, Zhu, Hu and Miranda, 2510.14957 (abstract and searched passages): ordinary axions fix the supernova part and leave the BAO–CMB part.

We found no paper with the sign theorem for tracking fields or the any-shape limit, using about 20 arXiv searches on 30 December 2026. An INSPIRE citation search failed, so citing papers still need checking.

**Who would act differently.** Model builders working on coupled dark energy: only mass loss is worth pursuing. DESI and Euclid theory groups: quote the gain over the non-phantom limit, not over ΛCDM. It part-answers our listed problem Q0523.

**How it could still die.**
- A specialist says the sign follows at once from 2611.12792. It nearly does.
- The full microwave background likelihood weakens the limit through lensing or optical depth.
- A different CMB combination (SPT, ACT) moves ω_bc. Moving it down 2σ cuts the gap between w0wa and the non-phantom class from 7.4 to 2.1.

**Fallback.** A public tool giving the best non-phantom χ² for any BAO, CMB and supernova set, ready for DESI's full-survey results in 2027. The test direction can be frozen now. If DR2's w0wa fit were true, noise-free data give χ² of 7.7 today and only 9.3 to 11.2 with BAO variances cut by 30 to 50%. So better BAO alone reaches roughly 3.1 to 3.4σ. Settling it needs a tighter ω_bc.

**Odds.** Clear answer: 80%. Changing minds among coupled dark energy specialists: 25%. Beyond them: under 5%.

**First step.** One agent reads every paper citing 2503.16415, 2611.12792 and 2412.13894 for the sign statement. If it's clear, a second builds the global certificate: fix ω_b and ω_bc, take the dual direction, and minimise over monotone densities by one-dimensional dynamic programming. A third splits the 2607.16191 gain into before and after recombination with a Boltzmann code.

## 2. Does losing mass force a visible dark force? (weaker)

Candidate 1 closes the "short-range force" exit in 2611.12792. The question left is the smallest growth or lensing signal over all mass histories that fit. But 2612.17194 finds such models viable against full-shape clustering, so a no-go looks unlikely. Fold it into candidate 1. Odds: clear answer 40%, changing minds 10%.

## Killed

- **Minimum dark force for any potential** (2611.12792) and **null-energy inequalities among BAO distances** (2412.13894): published.
- **Isolating the negative neutrino mass with the distance from z = 2.33 to recombination:** the BAO error is about 1% of that distance and the neutrino effect about 0.2%.
- **Supernova against BAO distance duality:** over 20 papers since 2025.
- **Optical depth, neutrino mass and CMB lensing:** saturated, with several papers in the last month.
- **Pulsar timing and gravitational-wave sirens:** not explored.

Scripts: `cosmology/nec_fit.py` (fits), `nec_sn.py` (supernovae and second optimiser), `nec_extra.py` (drivers and exits), `null_sims.py` (fake data). Data: CobayaSampler `bao_data` and `sn_data`.
