# Has anyone already published the final claim?

*27 December 2026. AI work. A separate agent did this search and had no part in the claim. It didn't referee the proof. No specialist has checked anything here. It goes beyond [the first search](../SEARCH.md) and [PRIOR-WORK.md](PRIOR-WORK.md), and doesn't repeat them.*

**The claim searched.** Take a linear classical-quantum theory of gravity on flat space, where matter feels a classical record. If the record's *average* response is causal, Lorentz covariant and not zero, the vacuum makes matter at an infinite rate at order G or G². That holds for any Gaussian noise, even with a preferred frame, and for a trace-only pull.

## Verdict

**We found no earlier example of the full claim.** Four of its pieces are published, and one special case is already known.

| Piece | Status |
| --- | --- |
| If the noise is relativistic too, any glow is infinite | **KNOWN.** Pearle 1999 and 2007, Myrvold 2017, Piccione and Bassi 2025. Don't present it as ours |
| A response sets a least noise, at each frequency, with memory, and with a correction for friction | **KNOWN** for detectors (Braginsky and Khalili; Clerk and others; Miao). Known for slow masses in gravity (Fabiano and others) |
| Spacelike noise still makes pairs at second order | **KNOWN.** Pearle 1999 and 2007, for fermion pairs too |
| Record-sourced gravity must glow, because a causal response can't vanish at all timelike momenta | **Published as a tentative argument** by Caponi, 11 December 2026 |
| A relativistic *average* makes the glow infinite *whatever frame the noise has* | We found no earlier example |
| The same at order G², where the average pull sets a floor on the two-kick rate, for trace-only and mixed pulls | We found no earlier example. **The least obvious part** |

**The most honest sentence about what's added:**

> Earlier work shows that a fully relativistic classical-quantum theory either leaves the vacuum alone or heats it without limit; we add that, for linear theories with a classical record, making only the average response relativistic is enough for the infinite rate, because the average sets a floor under the noise at first order (light) and second order (massive scalars), so a preferred frame in the noise alone can't cure it.

**Don't use the short wording of the claim as it stands.** "Makes matter" is wider than the proof. The [README](README.md) covers light at order G, and elementary massive scalars at order G². It's lowest order only, and order G² needs uniform noise. Real matter with spin 1/2 isn't covered.

## The closest work, and what it lacks

"Opened" means we downloaded the text, searched it, and read the parts quoted.

### New to our notes

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Tilloy**, "General quantum-classical dynamics as measurement based feedback", [2403.19748](https://arxiv.org/abs/2403.19748), section 5.2 | **The nearest statement in the measurement-and-feedback language.** Local dissipators "generically induces an infinite spontaneous heating of the vacuum". Counter-terms "are negative and thus break the Lindblad form". They hope that feedback might cool it, though "the total amount of decoherence cannot be decreased this way" | They blame the *measurement* part and treats feedback as a possible help. They don't say that the feedback's average response forces the glow. No frame in the noise, no second order. They call it difficult, not impossible |
| **Piccione and Bassi**, "Hybrid classical-quantum Newtonian gravity with stable vacuum", [2502.04996](https://arxiv.org/abs/2502.04996), introduction. (Searched by text before, but this passage wasn't recorded) | A symmetry argument. The Minkowski vacuum is invariant, so "any mixed state developing from it should have the same property", and the only other such state is "an infinite temperature thermal state" | It needs the *whole* dynamics to be invariant. Noise with a frame escapes it. That's exactly the gap our claim fills |
| **Kurkov and Franke**, "Local fields without restrictions on the spectrum of 4-momentum operator and relativistic Lindblad equation", [0908.2415](https://arxiv.org/abs/0908.2415), section 4 | A positivity proof for a local, relativistic, memoryless equation. The rate is "proportional to the infinite volume of the hyperboloid", and "due to positivity condition we are not allowed to subtract any counterterms". The way out needs a field that annihilates the vacuum, with a "continuous tachyonic spectrum" | Response, gravity, a frame in the noise. Its fields are close cousins of our field B in Lemma 3, so cite it there |
| **Pearle**, "How stands collapse II", [quant-ph/0611212](https://arxiv.org/abs/quant-ph/0611212), sections 6.1 to 6.3 | At second order, "two space-like four-momenta of the two η propagators can add up to the timelike four-momentum of the excited fermion pair". "Thus, I have given up trying to make a satisfactory relativistic collapse model" | A pull, a floor, noise with a frame. **They already have spin-1/2 pairs from two spacelike kicks,** through a scalar coupling |
| **Clerk and others**, [0810.4729](https://arxiv.org/abs/0810.4729), equation 4.11. **Miao**, [1605.02312](https://arxiv.org/abs/1605.02312), equation 1 | The least noise of any linear detector with a response, at each frequency. Miao's form keeps the friction term that our inequality (1) has. They credit Braginsky and Khalili | Relativity. We found no version for a relativistic field, and no use of it on the vacuum. Clerk's section on evading the bound needs a reverse response that a causal record hasn't got |
| **Martín and Verdaguer**, "Stochastic semiclassical fluctuations in Minkowski spacetime", [gr-qc/0001098](https://arxiv.org/abs/gr-qc/0001098), section IV D | Pairs made by a *given* metric disturbance: the chance is the disturbance squared times the noise kernel, split into Weyl and scalar-curvature parts. They credit Sexl and Urbantke (1969) for the formula, and cite Frieman, Céspedes and Verdaguer, and Zel'dovich and Starobinsky | A classical record, a floor, boosts. **Our Lemma 2 is this result in another form.** Credit it |
| **Vaidhyanathan and Milburn**, "Lorentz invariant master equation for quantum systems", [2512.19346](https://arxiv.org/abs/2512.19346), abstract and section XIV | **The paper most likely to be raised against us.** Offers a covariant, completely positive equation in which a finite-resolution clock is "a covariant regulator, preventing the vacuum instability". Section XIV outlines a hybrid with gravity, built on Oppenheim's framework and the usual trade-off, and says it "avoids the relativistic quantum white-noise pathology discussed by Diósi" | It's an outline: section XIV works out no vacuum rate. Its clock field also gives space a direction in time, so there is a frame, made by the dynamics. We haven't worked out whether its average response is relativistic in our sense, or whether our theorem contradicts it. **The write-up has to settle that** |
| **Caponi**, "Light-cone edges of smearing kernels and vacuum pair creation in relativistic collapse models", [Zenodo 24754079](https://zenodo.org/records/24754079), v4.2, 2 December 2026, not peer reviewed | A second note by the same author, missing from our files. When a smearing kernel leaves pair creation finite. For Lorentz-invariant kernels "the boost volume makes the rate diverge" however smooth they are. Kernels that pick a frame can escape | Any gravity or pull. Its search for "gravit" and "response" came up empty |

### Opened again for the final claim

- **Caponi, [Zenodo 25095780](https://zenodo.org/records/25095780).** No newer version. The link leads to a single record, 25095781, last changed on 11 December 2026. The file is v7.9. Question 4 is as we quote it. Two things to add. Their summary says the bound "does not apply to models that ... read only the trace of the energy-momentum tensor", so our trace-only result goes where they don't. And question 5 asks "Whether any of this is already published in a form we missed".
- **Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219).** The boost argument in words: a nonzero chance for one patch of momentum "must assign the same probability to any Lorentz boost". The theory must be relativistic and memoryless.
- **Piccione, [2610.10980](https://arxiv.org/abs/2610.10980), section IX.** On gravity, they say only that their model "would likely require further modifications". No no-go.
- **Fabiano and others, [2603.26075](https://arxiv.org/abs/2603.26075).** A relativistic model is only expected to reduce to their equation. No relativistic floor. Memoryless, for the main result.
- **Carney and Matsumura, [2412.04839](https://arxiv.org/abs/2412.04839).** Lorentz-invariant scattering chances with no energy conservation. They warn that "the lack of friction ... may be fundamentally problematic". No vacuum decay rate.
- **Miki and others, [2611.17642](https://arxiv.org/abs/2611.17642),** and their [2611.31247](https://arxiv.org/abs/2611.31247). Neither discusses the vacuum making matter. The second follows an average of the conditional quantum state, so it's outside our claim.
- **Bednorz and Belzig, [2203.13187](https://arxiv.org/abs/2203.13187),** and Bednorz, [2305.12765](https://arxiv.org/abs/2305.12765). Relativistic noise and measurement. Nothing on feedback or gravity.

### Opened, with nothing on the claim

Oppenheim and Reznik 0902.2361 (says local relativistic Lindblad terms give "massive production of energy and momentum, even if the initial state is the vacuum"). Diósi 2206.05701 (a relativistic memoryless equation fails). Jones, Guaita and Bassi 1907.02370. Jones, Gasbarri and Bassi 2012.02627. Juárez-Aubry, Kay and Sudarsky 1708.09371 (the same boost remark). Muciño and others 2608.26474. Hotta, Murk and Terno 2506.15291. Salcedo 1201.4237. Barceló and others 1206.7036. Terno quant-ph/0402092. Galley, Giacomini and Selby 2301.10261. Kryhin and Sudhir 2309.09105. Grudka and others 2402.17844. Hirotani and Matsumura 2603.29230. Layton 2604.08024. Layton and Panella 2612.39828. Tomizuka and Takeda 2604.06891. Camalet 2608.07245. Colas and others 2612.26691. Barenboim and Boyanovsky 2611.10287. Piccione 2607.08955. Fedida and Kent 2611.24227. García-Moreno 2510.18419. Russo's 2025 thesis. The stochastic Schwinger effect, 2510.14468.

Zenodo, abstracts only: Haq 25555074, Petrov 21945872, Meza Dominguez and Matos 24945528 (mentions "preferred-frame cures", but for black-hole radiation), Gallagher 25579681, Botha 23853285, Cheung 24831023. None has the claim.

## How likely is "that's obvious"?

These are judgements, not measurements.

- **Order G alone: about two in three.** Someone who knows the trade-off and the boost argument could do it in an afternoon. Caponi nearly did.
- **The full claim, with order G²: about one in three.** The usual reply, "then keep the noise spacelike", fails. Showing that for any mix of spins, with signs that can't cancel, isn't a one-line step.
- **The likelier complaint is "so what?"** A theory whose noise has a frame isn't relativistic anyway. So why keep the average relativistic? The answer has to be that Oppenheim and Sajjad sketch exactly that repair ([2605.05375](https://arxiv.org/abs/2605.05375), appendix C).

## Worth a short paper? (5 is best)

| Version | Score | Why |
| --- | ---: | --- |
| As it stands, light plus elementary scalars | **3** | Useful to perhaps ten groups. A referee will say that no massive elementary scalar like this is around us, except the Higgs, and that real matter isn't covered |
| With spin-1/2 matter at order G², refereed | **3.5** | Removes that complaint, so it's a cleaner statement. The audience and the assumptions don't change, and Pearle already has the fermion diagram. It isn't a 4 |

Both scores assume that a fresh referee passes section 5 of the [proof](PROOF.md). Without that, about 2. It doesn't meet the project's bar.

**What would lower them:** a new version of Caponi's note, or a paper by Tilloy, Piccione, Diósi or Fabiano's group that joins the same two steps.

## Fixes the write-up needs

1. Say that the fully relativistic case is known, and credit Pearle, Myrvold, and Piccione and Bassi.
2. Quote Tilloy's section 5.2. Say what changes: the feedback's average response sets the floor, so feedback can't cool the glow away in this class.
3. Credit Braginsky and Khalili, Clerk and others, and Miao for the least noise. Credit Martín and Verdaguer, and the papers they cite, for pairs from a metric disturbance.
4. Credit Pearle 2007 for spin-1/2 pairs at second order.
5. Work out how Vaidhyanathan and Milburn's hybrid stands with the theorem: does it escape, and through which assumption?
6. Keep "lowest order", "uniform Gaussian noise" and "light or an elementary massive scalar" in the headline sentence.

## What was searched

All on 27 December 2026.

- **INSPIRE,** about 70 full-text, title and author queries. They covered measurement and feedback with Lorentz covariance, stochastic and classical mediators, added noise and Haus-Caves, Wightman positivity, Titchmarsh with decoherence, tachyonic noise, vacuum heating, boost volume, Lorentz-invariant decoherence, open effective field theory with positivity, Nordström gravity, khronon and Hořava with classical-quantum gravity, and recent papers by Oppenheim, Carney, Matsumura, Tilloy, Diósi and Layton. The newest records were dated 24 December 2026.
- **Lists of citing papers, read by title:** quant-ph/9902046 (44), 1709.03219 (19), 2403.19748 (31), 2402.17844 (17), 2401.05514 (15), 2404.07723 (14), 2412.04839 (11), 2603.26075 (10), 2502.04996 (9), 2511.10738 (5), 2507.06954 (4), 2611.17642 (3), 2605.05375 (2), 2203.13187 (1), 2610.10980 (0), and 1202.1239 since 2023 (11).
- **arXiv listings,** seven abstract searches, newest first.
- **Zenodo,** 15 searches, most limited to September to December 2026, plus a version check on Caponi's record.
- **GitHub,** 18 repository searches and two code searches. One repository on classical-quantum gravity (Taiantuia/cq-gravity-normalization, 14 December 2026) is about normalising path integrals. We read its description only. Nothing on the claim.
- **Web,** 13 searches, nine in the deeper mode. Nothing on blogs or forums.

**Gaps.** We saw only the abstract of Diósi's 1990 paper on relativistic continuous measurement, and didn't open Braginsky and Khalili's book, Haus or Caves, Sexl and Urbantke, Zel'dovich and Starobinsky, or Frieman. Adler, Tumulka, and Ghirardi, Grassi and Pearle were covered only through later papers that cite them. INSPIRE's full-text search misses some papers. GitHub's code search returned nothing at all, so don't read much into that.
