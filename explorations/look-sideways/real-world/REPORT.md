# Real-world consequences: what could be tested now?

27 December 2026. One agent, no referee. Nothing here is a result yet.

## Summary

**Two ideas survived, and neither meets the bar for a step forward in physics.** Both come from A03, the fault that makes older Sloan redshifts read low for galaxies full of old stars. Both ask whether published measurements of gravity's pull on light are partly a software fault. Both can be settled with public data, to a fraction of a kilometre per second.

| | Idea | Expected size | Error we'd get | Worth it? |
| --- | --- | --- | --- | ---: |
| 1 | The fault hides part of gravity's reddening of light in galaxy clusters | 3 to 6 km/s, on a published 7.7 ± 3.0 | about 0.8 | 30% |
| 2 | The claimed gravity signal between bright and faint BOSS galaxies was never checked for this kind of fault | 3.3 km/s would fake it; we expect about 1 | about 0.25 | 25% |

**Do them as one job.** They use the same method: compare Sloan and DESI redshifts of the *same* galaxies, so the galaxies' own motions cancel.

**A correction to our own notes.** [D24](../../../DIRECTIONS.md) and the [galaxies page](../../data-anomalies/galaxies/README.md) say the fault could be as big as the cluster signal. It's nearer half, because most other cluster galaxies are old too, so most of the error cancels.

**The classical-gravity results gave nothing new to test.** The strongest data have already been used, or are 20 or more powers of ten too weak.

I ran no test. I did count what kinds of galaxy sit in clusters, to size idea 1. Everything I had already seen is listed under each idea.

---

## 1. Does a redshift fault hide part of gravity's effect in clusters?

This is D24, already on our list. New here: its real size, a much sharper test, and a check that has to come first.

**In plain English.** Light climbing out of the middle of a cluster arrives slightly redder than light from its edge. The usual test compares the brightest central galaxy with the others. Central galaxies are full of old stars, and old Sloan redshifts of such galaxies read low. That works against gravity's effect, so the true signal should be bigger than published.

**Results used.** A03 and P05 (NUMERICAL).

**The calculation (NUMERICAL).** `scripts/cluster_size.py` takes 5,195 clusters from the catalogue the first paper used, with 82,355 pairs of central and other galaxies within 6 Mpc and 1,500 km/s. It gives every galaxy the average correction for its stellar age (D4000).

| Correction taken from | Change in "others minus centre" | Published -7.7 becomes |
| --- | ---: | ---: |
| DESI, by star age (P05) | -3.3 km/s | -11.0 |
| MaNGA, by star age | -5.0 | -12.7 |
| MaNGA, by star age and star speed | -6.3 | -14.0 |

- **Why it's small:** 64% of central galaxies are in the oldest group, but so are 30% of the others.
- **It hardly changes with distance from the centre:** from -2.4 in the middle to -3.7 at the edge, using DESI. So the fault didn't create the published trend with radius.

**What the papers have (all opened).**

| Paper | What it found | What it means here |
| --- | --- | --- |
| [Wojtak and others 2011](https://arxiv.org/abs/1109.6571) | -7.7 ± 3.0 km/s, using Sloan release 7 and central galaxies | Most exposed. It has no check on redshift errors by galaxy type. D24 doesn't mention this paper |
| [Kaiser 2013](https://arxiv.org/abs/1303.3663) | Expected -11.8 at 0.6 Mpc, where Wojtak saw -2.6 ± 6 | The gap is in the direction we'd expect |
| [Sadeh and others 2015](https://arxiv.org/abs/1410.5262) | -11 (+7, -5). Suspects template fitting of a few km/s when surveys are mixed | They drop the mixed pairs. Unmixed old-Sloan pairs still carry the fault |
| [Jimeno and others 2015](https://arxiv.org/abs/1410.6050) | Around -10 for two catalogues, about +5 in two bins of a third | The fault explains at most part of the +5 |
| [Rosselli and others 2022](https://arxiv.org/abs/2206.05313) | Good match using average centres. With central galaxies the inner bins come out positive, "in substantial disagreement" with theory (section 3, appendix A.1) | They blame misidentified centres and moving central galaxies. Ours is a third cause of the same sign, and too small to be all of it |

**Attempts to kill it.**

- *Already done?* No correction by star age found in arXiv, Zenodo or the web on 27 December. [A 2026 forecast](https://arxiv.org/abs/2603.25339) treats redshift errors as random scatter, which a fault like this isn't.
- *Too small?* Nearly. D24's own rule drops it below 3 km/s, and the DESI figure is 3.3.
- **Wrong redshifts? This could still kill the link to the 2011 paper.** We measured the fault in redshifts from the `idlspec2d` software. Release 7's main catalogue used different software, `spectro1d`. Release 8 [made the switch](https://arxiv.org/abs/1101.1559) (section 4). Nobody here has checked `spectro1d`.
- *Independent?* Only partly. P05 already showed the fault in DESI data, so a pass on new sky mostly tests the size in clusters.

**Data.** [DESI Data Release 1](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/) (`zpix-main-bright.fits`, 9.4 GB), [Sloan release 18](https://skyserver.sdss.org/dr18/), [Sloan release 7](https://skyserver.sdss.org/dr7/) (its search page still answers), and the [GMBCG clusters](https://arxiv.org/abs/1010.5503) on VizieR (J/ApJS/191/254). All public.

**Power.** Allowing for DESI's partial coverage, I'd guess about 1,900 central galaxies with both redshifts. Weighted by their members that's worth about 800. At the 20 km/s scatter implied by P05, the error is about 0.8 km/s, so 3.3 would be a 4-sigma result. The overlap is a guess, so count it first.

**Prediction, ready to freeze (CONJECTURE).**

> For each GMBCG central galaxy, and each other galaxy within 6 Mpc and 1,500 km/s, where both have an old Sloan redshift (release 18, plates up to 3100) and a DESI main-survey redshift, take (other minus centre) in DESI, less the same in Sloan, over 1+z. Leave out the DESI SV3 patches used in P05. **The mean is -3.3 km/s.**
> **Pass:** between -1.8 and -5.0, and at least 3 of its own errors below zero.
> **Wrong if:** above -1.8 or below -5.0 with an error under 1. Above -1.8, D24 should be closed.
> **No result:** fewer than 300 central galaxies, or an error of 1 or more.
> **Already seen:** P05's table, every published value above, and the stellar ages of the clusters' galaxies.

**Who'd do something differently.** The few teams using clusters to test Einstein's gravity against rivals. They'd correct for star age, and the 2011 result would need a note if release 7 has the fault. It wouldn't overturn Einstein: the corrected value sits near Kaiser's full prediction.

**First two steps.**

1. Compare release 7 and release 18 redshifts of the same galaxies by star age. If release 7 is clean, the 2011 paper is safe and only later papers matter.
2. Freeze the prediction, push it, then have a different agent run the DESI comparison.

---

## 2. Was the first claimed gravity signal in galaxy clustering checked for redshift faults?

**In plain English.** [Alam and others (2017)](https://arxiv.org/abs/1709.07855) split 765,000 BOSS galaxies into bright and faint halves. The two halves sat slightly offset along our line of sight, at 2.7 sigma. They called it "a first detection of gravitational redshifts distorting the large scale structure of the Universe". If BOSS's software reads bright galaxies about 3 km/s too high compared with faint ones, that alone would do it.

**Results used.** A03. It shows that the size of a redshift fault can follow galaxy type. We haven't tested BOSS spectra, and our own notes say not to apply A03 to them. So this is a check worth making, not a fault we've found.

**The calculation (NUMERICAL, approximate).** `scripts/cmass_size.py` moves one half by a fixed speed and works out what their estimator would show.

| Fault, bright minus faint | Change in their answer (0.44 ± 0.16) |
| ---: | ---: |
| 1 km/s | 0.13 |
| 1.2 km/s | 0.16, their whole error |
| 3.3 km/s | 0.44, their whole signal |

It assumes a standard clustering curve (length 8 Mpc/h, slope 1.8), and I read their error bars off Figure 6 by eye. Trust it to about 30%.

**Attempts to kill it.**

- *Did they check?* Not that I can find. Section 5.5 varies sky weights and bin widths. Their two null tests use random halves and the full sample, and **neither can see a bright-against-faint fault.** Their [companion paper](https://arxiv.org/abs/1709.07856) covers how brightness and colour affect selection, not redshift errors.
- *Did anyone later?* I listed the 50 papers citing it and opened the likeliest. None tests it. [The December 2026 DESI paper](https://arxiv.org/abs/2612.09545) does this check for its own signal, by comparing with the GAMA survey, and finds almost no effect. So the idea is known. Applying it to BOSS is what we didn't find.
- *Is 3.3 km/s likely?* Not very. Both halves are mostly old galaxies. By A03's pattern, bright ones would read about 1 km/s **low**, which hides signal instead of faking it.
- *Is there a hint?* One, and it's weak. The u-band split has no difference in clustering strength, so it should show nothing, yet their other statistic gives 2.3 sigma there.
- *Would a gap settle who's wrong?* No. It would show that BOSS and DESI disagree. A third survey would have to say which is right.

**Data.** [BOSS DR12 CMASS catalogue](https://data.sdss.org/sas/dr12/boss/lss/) and [DESI DR1 redshifts](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/) (`zpix-main-dark.fits`, 11.3 GB). Public.

**Power: decisive.** DESI has already [matched 190,277 BOSS galaxies](https://arxiv.org/abs/2411.12020) to its luminous red sample (section 9), with a scatter of 1.7e-4, or 51 km/s. That gives an error of 0.23 km/s on the difference between halves, or a bit more, since not all are in CMASS.

**Prediction, ready to freeze (CONJECTURE).**

> Take CMASS galaxies in both surveys, split at the median i-band brightness in redshift steps of 0.01, as Alam did. Drop differences over 0.001(1+z). Let δ be the mean of (BOSS minus DESI)/(1+z), bright half minus faint half. **We expect δ = -1 ± 1.5 km/s**, so the 2017 signal isn't a redshift fault.
> **Wrong if:** δ is above +2 or below -4 km/s with an error under 0.5.
> **What it means:** above +2, more than half the signal could be a fault. Between -1.2 and +1.2, the paper is cleared, which is worth saying. Below -1.2, their true signal is larger than published by more than their error.
> **Also do** the other four bands. Only i decides.
> **Already seen:** all of Alam's values, and DESI's overall mean difference (about 4 km/s, not split by brightness).

**One more use.** DESI's December paper trusts GAMA as a neutral reference. GAMA's software [matches spectra to Sloan and BOSS templates](https://arxiv.org/abs/1404.2626) (section 3.1), so it isn't fully neutral. It hardly matters for that paper: on its scales I get a change of 0.003 to 0.006 in an answer of 1.01 ± 0.24 for each km/s. It would matter for anyone trying to pull out gravity's own share of the signal, which is only about 1%. There, 1 km/s would be about a third of what they're looking for (`scripts/dipole_size.py`).

**Check on that formula.** My version gives gravity's share as 0.9%. The paper says "about 1%".

**Who'd do something differently.** Teams planning this measurement with DESI, and anyone quoting the 2017 result as a detection. It's a small group.

**First two steps.**

1. Freeze and push the prediction. Try the code on fake offsets of 0 and 3 km/s.
2. Have a different agent match the catalogues and run it once.

---

## What I tried and dropped

| Idea | Results | Why it's dead |
| --- | --- | --- |
| Redshift faults fake DESI's December dipole | A03 | They checked, and it's tiny on their scales |
| Colder detectors, neutron stars or planets as new heat limits on classical gravity | R71, R92 | **KNOWN** in substance: neutron stars in [1901.05477](https://arxiv.org/abs/1901.05477), and per a search summary neutron stars and cold cryostats in 2109.14980. We've read both papers before. Heat falls as the cube of the length, so a limit ten times better moves the length by only 2.2 |
| Momentum jitter seen in double neutron stars | R85 | For two 1.4-Sun stars a million km apart, the floor is about 4e-36 m/s² per root hertz. Hopeless |
| The tiny star XTE J1814-338 forces very fast sound | R49, P11 | **KNOWN.** [Zhou and Huang](https://arxiv.org/abs/2504.08662) get a squared speed above 0.9 of light's. A search summary also mentions a newer analysis that gives an ordinary radius |
| Reversed Sloan distances change the "too fast" flow of galaxies | A02, D25 | Not dead, but wait for the author's reply. See below |

**Notes for D25.** I opened [Watkins 2023](https://arxiv.org/abs/2302.02028), [Whitford 2023](https://arxiv.org/abs/2306.11269) and [Nusser and Tully 2026](https://arxiv.org/abs/2608.14265), and searched them for their use of the Sloan rows. All three use them.

- **Some results can't change.** Reversing one survey leaves the size of that survey's own flow the same, apart from any constant offset. Only results that mix surveys, or compare one with a map, can move.
- **The famous excess points mostly the wrong way for Sloan to matter.** It lies along negative supergalactic X (Whitford: -391 of 428 km/s). Sloan looks mostly along positive Y. So I'd expect a reversal to change Y most. That's a geometric argument, not a calculation (CONJECTURE).
- **For a fault:** Whitford finds that Sloan alone flows towards positive Y, while the full list flows towards negative Y.
- **Against it:** they also say every subset prefers negative X. If Sloan were reversed in their copy, its true X would disagree with the rest. The paper doesn't say which copy of the Sloan distances the subset test used.

**Not looked into:** the gas-core limit (P09), beyond noting that it needs published core surveys. The compactness limits (R25, R72, R169, R170) have already been compared with star data, and I found no new angle beyond XTE J1814-338.

## How far to trust this

- One agent did all of it. The sizes need a second pair of eyes before anyone freezes a prediction.
- I searched each paper for the parts about redshifts, errors and samples. I read Sadeh and the DESI December paper nearly in full, and only parts of the rest.
- "Not found" means arXiv, INSPIRE's citation list for Alam, Zenodo and about a dozen web searches on 27 December 2026.

**Scripts.** In [`scripts/`](scripts/). Run `fetch.sh`, then `cluster_size.py`. The other two need no data.
