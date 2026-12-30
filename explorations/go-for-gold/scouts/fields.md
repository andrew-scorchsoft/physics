# Scout report: fields

30 December 2026. Nobody else has checked this, and nothing meets the bar yet. Candidate 1 is worth a team.

## 1. Can the graviton have a mass? Two camps disagree, and we can say which is right

**The clash.**
- Bellazzini, Isabella, Ricossa and Riva, [2304.02550](https://arxiv.org/abs/2304.02550): the standard theory of a massive graviton (dRGT) can't work at energies above about 30 graviton masses.
- de Rham and Tolley's review, [2607.15507](https://arxiv.org/abs/2607.15507) (July 2026), section on "Bounds at negative t": that proof "can only be rigorously justified for −4m² < t ≤ 0". They call it "inconclusive at best" and say there is "as yet no proof". INSPIRE lists two papers citing the review. By title, neither answers this.

**Our claim.** The review's stated reason fails, and the conclusion holds in this form: no local, unitary, Lorentz-invariant theory has a 2→2 amplitude within about 24% of dRGT for momentum transfers up to |t| = 64m², at an energy far above that (m²≪s₀).

**Why the objection fails.**
- The sum rule only uses collisions with s > s₀. When s₀ ≫ |t|, those are ordinary physical collisions, so unitarity applies directly.
- The new branch cut they worry about starts at t = **+**4m². The argument uses negative t.
- For each fixed t < 0, Bros, Epstein and Glaser proved analyticity once |s| exceeds some radius R(t). I read this in Mizera, [2210.11448](https://arxiv.org/abs/2210.11448), app. A.1. 2304.02550 cites the 1964 original, which I haven't read.

**What I calculated** (scripts in `scouts/fields/`):
- I rebuilt the dRGT amplitude from the action. It reproduces the published forward values that I compared.
- Each sum rule has an exact form: A(t) = P/(1−t) + a₀ + a₁t, with m = 1. For two longitudinal gravitons P = 4(1−3c₃)². The fit error is below 10⁻¹¹ (NUMERICAL, then rationalised; `coeffs.py`).
- For s₀ ≫ |t|, unitarity makes A(−q²) an average of Bessel functions J₀(bq) with positive weights. I asked how far A must stray from dRGT for this to work, scanning the couplings c₃ and d₅ (`lp.py`, `simple.py`; NUMERICAL).

| Largest \|t\| used | Smallest departure from dRGT needed |
| ---: | --- |
| 4m² | below 10⁻⁹, so no practical bound |
| 25m² | below 10⁻⁹ |
| 36m² | about 0.1% or less |
| 64m² | about 25% (24% by a separate grid check without the optimiser) |
| 144m² | over 100% |

- So the review is right about its own window: with only |t| < 4m², massive gravity survives in practice. It's wrong that you must stay there.
- PROVED in outline only: in the exact limit all three growth terms a₁ must vanish. They have no common zero (c₃ = 1/4 and d₅ = −9/256 kill two, and the third is then 2.5/96).

**Who would act differently.** People building massive gravity, graviton-mass dark energy and heavy spin-2 dark matter. LIGO and pulsar graviton-mass limits would test a phase shift, not this theory.

**How it could die.**
1. R(t) has no explicit size in what I read. We need R(64m²) to be below the energy where loops matter, roughly s₀ ~ (m³M_Pl)^½, about 10³⁰ m² for a Hubble-scale mass. The margin is huge, but someone must check.
2. The theorem's extension to spinning particles needs checking. Mizera says the spinning case of crossing "does not appear to be entirely settled".
3. The 2023 authors may reply first, or experts may call it obvious. The conclusion is theirs. We add the closed loophole, exact formulas and the small |t| needed.
4. A non-local completion escapes, as the review suggests.

**The bigger extension: gravity with one massless and one massive graviton ("bimetric").**
- This is the version cosmologists still use. Herber, Flinckman and Hassan, [2609.10760](https://arxiv.org/abs/2609.10760) (September 2026), published all its 2→2 amplitudes with code. They leave positivity bounds as future work. My searches found none.
- My crude probe (`bigrav_probe.py`) suggests the massless pole could matter a lot. If the sum rule is only used for q ≥ 0.5m, nothing is excluded at |t| ≤ 64m² with 10% accuracy, even without the pole. Fixing the long-range part from known gravity should restore most of the power. This is **open**.
- Excluded would hit bimetric dark energy and spin-2 dark matter. Allowed would mean a massless graviton rescues a massive one.

**Odds (my guess).**
- dRGT part: clear answer 60%, changes minds 15%.
- Bimetric part: clear answer 35%, changes minds 20 to 25%.

**Fallback.** Exact dRGT sum rules, and a table of what each |t| range can prove.

**First step for a team.**
1. One agent gets Bros–Epstein–Glaser 1964 and Mizera, and writes down exactly what is proved for spin, and how R(t) grows.
2. Another re-derives the a₁ and P formulas blind from the 2609.10760 code.
3. A third takes the bimetric amplitudes, fixes the weight at b ≳ 3/m from tree-level gravity, and reruns the fit. **Kill test:** if positive weights fit at 10% accuracy up to |t| = 400m² for ordinary couplings, there is no bound.

## 2. Is the charged black hole's theory a "square"? Probably yes, and too small

- **Claim.** Tree amplitudes of pure gravity plus light are the square of gluon–gluino amplitudes. A photon is a gluino times a gluino of the same helicity. Godazgar and others, [2109.07866](https://arxiv.org/abs/2109.07866), call this "an open question" (Q1029).
- **Why.** Johansson and Ochirov, [1407.4772](https://arxiv.org/abs/1407.4772), table 2: the square of N=1 gluon theory is N=2 supergravity plus one matter multiplet. At tree level, photons and gravitons alone never source that extra matter or the gravitinos.
- **Check.** Four photons match exactly (`em_dc4.py`). The all-particle step is an argument, not a written proof.
- **Limits.** A black hole needs a massive charged source, which I didn't build. Experts may well know this.
- **Odds.** Clear answer 70%, changes minds 3%.

## 3. How fast can collisions grow at fixed t? (Q0423)

- **Claim.** For 0 ≤ t ≤ 4m² the power is at most 1 + √(t/4m²), not 2. So the gap seen in [2506.22546](https://arxiv.org/abs/2506.22546) is partly a real law, and it closes only at t = 4m².
- **Why.** Below impact parameter log(s)/2m each wave is at most 1. Beyond it, waves fall as e^(−2mb). Summing gives s·e^(b√t). A sketch, and probably 1960s knowledge.
- Kupsch, [0801.4871](https://arxiv.org/abs/0801.4871), reviews amplitudes that saturate the related Froissart limit but lack elastic unitarity.
- **Odds.** Changes minds 2%. Use it to update the problem page.

## Killed

- **A massive gravity bound from |t| < 4m² alone.** My first plan. Departures below 10⁻⁹ evade it.
- **Q1027, does "no early arrival" imply locality?** The source, [2412.08634](https://arxiv.org/abs/2412.08634) eqs 18 and 31, already builds a non-local amplitude that obeys the causality rule. The problem page should say so.
- **Q0437 and Q0151, finite 4D limits with gravity.** [2512.13780](https://arxiv.org/abs/2512.13780) already gives infrared-finite 4D amplitudes and bounds. Crowded.
- **Weak gravity from photon positivity.** Crowded, and Screen B already covered the electron version.
- **Q1028, Q0209, Q0149, Q0403.** Uncontrolled approximations, heavy computing, no handle, or a small audience. I didn't calculate anything.

## Searches

arXiv API, INSPIRE citation lists for 2304.02550, 2607.15507, 1804.10624 and 1706.02712, and web search, all on 30 December 2026. Terms: massive graviton, bimetric, bigravity, DGP, positivity, dispersion, cutoff, Einstein–Maxwell and Ramond–Ramond double copy, Froissart saturation. My INSPIRE abstract searches failed on syntax, so the double copy search is weak.
