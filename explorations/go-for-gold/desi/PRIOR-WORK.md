# Prior work on "half the healthy explanations of DESI have the wrong sign"

30 December 2026. Search only. Claims are from candidate 1 in `../scouts/cosmology.md`.

## Verdicts

| Claim | Verdict | Who has it |
| --- | --- | --- |
| A. Sign theorem | **KNOWN** | Sapone and Arratia 2611.12792, eqs 10, 13, 14; Gallagher, Zenodo 25537633, Theorem 1. The identity is Das, Corasaniti and Khoury 2005 |
| B. Tracking fields are never phantom to a CMB observer | **PARTLY KNOWN** | Every ingredient is printed. We found nobody who states the combined corollary, or the many-field and jump versions |
| C. Best fit over all non-phantom histories | **KNOWN** | Hauptmann, Zenodo 23510035, Table 3; Chiba, Zenodo 25702933, with a computer-assisted proof |

Don't build a paper on A or C. What's left is B plus a comment on named models, and a specialist could call that one line on top of 2611.12792.

## A. Sign theorem: KNOWN

**Das, Corasaniti and Khoury, astro-ph/0510628, section II, eqs 9 to 13.** Same subtraction and same derivative, with today's mass as the reference:
> dρ_DE^eff/dt = −3H{ (ρ_DM⁰/a³)[f(φ)/f(φ₀) − 1] + (1+w_φ)ρ_φ }

Swapping f(φ₀) for the recombination value gives our formula.

**Sapone and Arratia, 2611.12792 (9 November 2026).** They make that swap. Section II: "We normalise ρ̃_c at recombination because an analysis that includes the CMB fixes the CDM density through the acoustic peaks. A normalisation today, as in [10, 29], would only change ∆ by a constant factor". Here ∆ is the fraction of mass lost since recombination.
- Section III.A, eq 10: φ'² = 3[B + Ω̃_c ∆]. Eq 14: ∆_min = (1/3ρ̃_c) dρ_eff/dN. Together these are our formula exactly.
- Introduction: "The effective dark energy can then grow only if the dark matter has lost part of its mass". That is our theorem, read the other way round.
- Scope: it "holds for any potential and any coupling function, and also for dark-energy fluids with w ≥ −1 that exchange energy with dark matter".
- They cite 2503.16415 and 2607.16191 but don't comment on their mass-gain direction.

**Gallagher, "Dark Energy: Conditions for a Phantom Crossing", Zenodo 25537633 (22 December 2026, not peer reviewed), Theorem 1.** du_inf/d ln a = −3[(u_X+P_X) + (M−M_fit)a⁻³], with many-field kinetic terms. This is our formula in full. His stated theorem assumes no exchange, but Proposition 4 treats early-anchored exchange for a vacuum component. He credits Das et al. and Petri, Marra and von Marttens, 2508.17955.

**La Penna, Notari and Redi, 2601.05235, figure 1 and section 4.** They plot the mass region "that should not be crossed in order to avoid phantom behavior". They note that mass gain means starting "with a reduced DM mass", and choose mass loss.

**The reference-point issue is printed by the mass-gain authors too.** Khoury, Lin and Trodden, 2503.16415, footnote 1: "It is possible to achieve w_eff < −1 with a decreasing DM mass [37, 40], if ρ_DE^eff and ρ_φ are chosen to coincide at an earlier redshift."

## B. Tracking fields: PARTLY KNOWN

- **Fardon, Nelson and Weiner, astro-ph/0309800, section 2** (neutrinos, one field at its minimum): "As the universe expands, the neutrino background dilutes, decreasing the source term, and m_ν is driven to larger values."
- **Das et al., section III:** the field "adiabatically shifts to larger field values, always minimizing V_eff", with a coupling that rises with the field, so the mass grows.
- **Bean, Flanagan and Trodden, 0709.1128, section III.C, eqs 3.26 to 3.30:** in the adiabatic regime, "Generically we have w_obs < −1", because V[φ_m(ρ)] > V₀ in the past. This is the today-anchored mirror image of B, for one field.
- **2507.16723 (abstract only):** screened single-field models of chameleon type have "a negligible variation of the equation of state at low redshift".

**Missing from print, as far as we found:** "anchored at recombination, a tracking field always looks non-phantom", for any number of fields and through jumps of the minimum. The maths is standard (a minimum over functions linear in n is concave), so expect "obvious once stated". It holds only where the field really tracks from recombination onwards.

**Check this before naming 2607.16191.** Section IV says "After recombination, the axion rapidly settles to the effective minimum". So the mass may still be falling after recombination, which would break the "never lighter than at recombination" premise. Dark matter that evolves before recombination also shifts the density the CMB infers (2611.12792, section III.C).

## C. Best non-phantom history: KNOWN

**Hauptmann, "Is the evolving dark energy phantom?", Zenodo 23510035 (v5, 20 October 2026, not peer reviewed).** Maximises the likelihood over every density that never decreases with redshift. From Table 3, with DESI DR2 and an early-universe CMB prior on (θ\*, ω_b, ω_bc):

| Data | Best non-phantom, formal limit with w ≤ 1 | w0wa | Ours: non-phantom / w0wa |
| --- | --- | --- | --- |
| BAO + CMB | **−0.7** | **−6.6** | −0.5 / −7.9 |
| + Pantheon+ | −7.2 | −6.9 | −4.6 / −7.3 |
| + DES-Dovekie | −8.9 | −10.0 | −8.3 / −10.8 |
| + Union3.1 (ours: Union3) | −7.2 | −9.5 | −10.3 / −13.7 |

He also has most of our side results:
- the z = 0.71 galaxies and the CMB matter density carry the signal; supernovae measure the allowed rise;
- a calibrated six-node test, p = 0.176 for BAO + CMB (not the same test as our rough p of 0.002);
- the full Planck likelihood, where non-phantom gains 0.0 for BAO + CMB and w0wa gains 12.3;
- forecasts.

**Our numbers may need fixing.** His appendix B and conclusion 6 say DESI's compressed prior "applies a mean that includes the neutrinos to ω_b + ω_c, a 0.5σ offset that raises the compressed-prior preference for w0wa from ∆χ² = −6.6 to −8.0". Our `nec_fit.py` does the same: mean 0.14208, neutrinos added on top. His limits with Pantheon+ and Dovekie are deeper than ours, probably from finer steps, so ours may not be true optima.

**Chiba, "Proofs for a criterion on dark energy that never grows", Zenodo 25702933 (28 December 2026, not peer reviewed).** For the 13 DESI DR2 distances plus the three CMB numbers: "no density that never grows brings chi-square down to 12.857. The best constant density has 13.5732, so no such density lowers chi-square by more than 0.717 below the best constant." It uses the method our scout proposed next: a dual direction and a one-variable dynamic programme, in interval arithmetic. No supernovae.

**Others**
- Singh, Zenodo 25549142 (23 December 2026; abstract only): a bound for w ≥ −1 with CMB data alone, and a numerical version with BAO and supernovae. Chiba credits it.
- Lewis and Chamberlain, 2412.13894, section II, eq 2.5, and conclusions: the density rule and the inequalities. BAO deviations are "in directions that cannot be explained by any NEC-consistent dark energy model".
- González-Fuentes and Gómez-Valent, 2506.11758: monotonic density "excluded at the ∼ 2 − 4σ CL".

**What we'd add:** only that C also covers mass-gaining coupled models, which is A plus C. Hauptmann and Chiba both assume no exchange.

## Papers that use growing mass, or energy flow to dark matter, for the crossing

∆χ² is against ΛCDM, as quoted by each paper.

| Paper | ∆χ² and data | Note |
| --- | --- | --- |
| 2503.16415 Khoury, Lin, Trodden | none | background and growth illustration |
| 2607.16191 same authors | −8.94 CMB+DESI; −14.48 +Dovekie; −14.89 +Union3.1; −15.83 +Pantheon+ | mass falls before recombination. For CMB+DESI, −5.77 is CMB and only −2.27 is DESI |
| 2610.40347 chameleon | −7.25 CMB+DESI+Dovekie | opposite sign gives −7.84 |
| 2403.14247 chameleon | −4.75 Planck+DESI DR2+Pantheon+ | −6.41 for Planck+SDSS+Pantheon++SH0ES |
| 2607.28721 axion–WIMP | none | illustrative |
| 2607.06774 Z_N axion | none | qualitative |
| 2503.10806 Chakraborty et al. | no full fit | Das et al. set-up |

Mixed or different, so not clean targets:
- 2612.40811 axion–monopole: −9.4 (Planck+DESI+Pantheon+). Flow is to dark energy first, then reverses.
- 2605.17754: −12.90 for the crossing branch, where the flow reverses.
- 2612.35494: −10.31 with Dovekie. Mass falls after recombination, then turns up.
- 2601.07361 coupled fluid and 2610.30784: flow to dark matter, but the fluid itself has w < −1, so theorem A doesn't apply.
- 2612.02202 and 2607.12283: mild preference for flow to dark matter.

## What was searched

- **Citing papers.** We read titles, and likely abstracts, from OpenAlex: 166 for 2503.16415, 18 for 2611.12792, 49 for 2412.13894, 41 for 2510.14957, 3 for 2612.17194, 25 for 2607.16191 and 3 for 2610.40347. Das et al.'s 368 were filtered by keyword. INSPIRE's counts were similar or lower, but its lists were lost in a script crash, so they weren't cross-checked.
- **Words.** 18 arXiv abstract searches and 20 OpenAlex searches.
- **Opened:** about 25 papers, by text search. 2611.12792, Hauptmann and Gallagher were read at length.
