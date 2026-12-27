# Second check: the data claims, and who got there first

27 December 2026. AI-made, by an agent that had no part in [README.md](README.md). The code in [`check-code/`](check-code/) shares nothing with `scripts/`. No specialist has checked it. All fits and scans here are NUMERICAL.

## The answer

| Claim | Verdict |
| --- | --- |
| (i) The case against sound² ≤ 1/3 depends on whose X-ray radii you use | **Holds, but the numbers move.** The gap is 7.2 with one team's radii, and 1.9 or 1.5 with the rivals' (README: 7.7, 0.8, 1.7) |
| (ii) A negative trace anomaly isn't preferred by best fit | **Holds.** The gap is 0.1 or less in most mixes. The largest we found is 0.5 |
| (ii) So Bayes factors of 5.6 to 10.9 "look like prior volume" | **Supported, but reword it.** We can move that kind of factor from 1.4 to 2.6 by changing the prior alone. We didn't rerun their analysis, and they didn't make a mistake |
| `GM/(Rc²)` above 0.312583 proves `p > eps/3` | **The number holds up, but most of the idea is KNOWN.** Bondi published 0.319 in 1964, from the density falling outwards and `eps >= 3p` alone |
| "Today's stars are nowhere near it" | **FALSE.** The README missed a NICER radius for PSR J1614-2230 from August 2026. It puts 14% of its probability above 0.3126 |

Nothing here meets the project's bar.

## Three things to fix in the README

1. **Credit Bondi.** [Bondi, "Massive spheres in general relativity"](https://doi.org/10.1098/rspa.1964.0234), Proc. R. Soc. A 282, 303 (1964). The abstract says: "if in addition the density is nowhere less than three times the pressure and nowhere increasing outwards, then u < 0.319", where `u` is `m/r`. Turned round, a star above 0.319 has pressure above a third of energy density somewhere. That's our rung, with no sound limit and no stability needed. We read only the abstract, because the paper is behind a paywall.
2. **Add J1614's radius.** [Mauviard et al. 2609.00172](https://arxiv.org/abs/2609.00172) (31 August 2026) give 10.06 (+1.25, -0.87) km at 1.937 Suns.
3. **Use Miller's real errors for J0437.** The README used 13.45 ± 1.65 km. The team's public samples have a median of 14.12 km, with 68% between 11.90 and 15.48. The long tail points down, not both ways.

## (i) The speed of sound

Each number is the lowest chi-squared over all matter searched. Nuclear theory is trusted to 1.1 times saturation, with the band from [Hebeler et al. 1303.4662](https://arxiv.org/abs/1303.4662) left free. J0740 (Salmi) and J0030 (Kini) are in every row.

| J0437 and J0614 radii | sound² ≤ 1/3 | sound² ≤ 1 | Gap | Gap with J1614's radius added |
| --- | ---: | ---: | ---: | ---: |
| Stammler, Mauviard | 10.78 | 3.54 | **7.2** | 7.2 |
| Choudhury, Mauviard | 9.43 | 3.65 | 5.8 | 6.9 |
| Miller, Miller | 6.53 | 4.63 | **1.9** | 3.6 |
| Qi, Miller | 7.29 | 5.76 | **1.5** | 4.3 |
| no J0437, Mauviard | 7.48 | 3.53 | 4.0 | 5.5 |
| Stammler, Miller | 8.46 | 2.33 | 6.1 | not run |
| Miller, Mauviard | 9.62 | 5.98 | 3.6 | not run |

- **J0437 matters most.** Swapping only J0437 moves the gap from 7.2 to 3.6. Swapping only J0614 moves it to 6.1.
- **Miller's row was too small in the README** because its errors were made symmetric. That gives 1.3 here. Their samples give 1.9.
- **Radii aren't the whole story.** In most fits, GW170817's tides add 2 to 3 to the gap whichever team you pick.
- **J1614 pulls the teams together.** With it, even the rivals' radii give gaps of about 4. One team made that measurement, so it shares the same modelling risk.
- **Other settings.** Trusting nuclear theory to only 0.6 gives 5.8 (Stammler) and 2.4 (Miller). GW170817's high-spin samples give 6.8 and 1.8. Nine layers instead of six change nothing (under 0.05).

### What a gap that size means

You can't turn it into "sigma" with a square root. The limit is an edge, the errors are lopsided and there are only six data points. So we made 4,000 fake data sets for each row, from the best star matter that obeys 1/3, and refitted each one.

| Data | Typical gap if 1/3 is true | Gap beaten 5% of the time | Real gap, same method | Fakes that do as badly |
| --- | ---: | ---: | ---: | ---: |
| Stammler, Mauviard | 1.6 | 5.8 | 8.1 | 1.2% |
| the same, with J1614's radius | 1.8 | 6.5 | 8.4 | 1.7% |
| Miller, Miller | 1.5 | 5.4 | 0.7 | 69% |

- **A gap of 7 to 8 happens about once in 30 to 80 tries even if 1/3 is true.** That's worth noticing, but it isn't proof.
- **A gap of 1 to 2 is what you'd expect anyway.** So with Miller's radii there's no case against 1/3 at all.
- **This table uses the quoted intervals as split normal curves**, which gives 8.1 where the full samples give 7.2. The refit scans a library of about 19,000 kinds of matter, so each percentage is rough.
- **It doesn't cover modelling errors.** Radii for J0437 from 11.35 to 14.12 km, from overlapping data, show those are at least as large as the quoted errors.

## (ii) The trace anomaly

Forbidding a negative trace anomaly costs 0.1 or less in most mixes. The exceptions are 0.5 (Qi, Miller and J1614), 0.3 (Qi, Mauviard), and 0.3 when J0952-0607's mass is added to Brandes and Weise's radii. None means anything at this sample size.

**What Brandes and Weise claim** ([2412.05923](https://arxiv.org/abs/2412.05923)):

> "the evidence established by analyzing Bayes factors for a negative trace anomaly measure, ∆ = 1/3 − P/ε < 0, inside heavy neutron stars is raised to strong." (abstract)

Their eq. 7 gives 5.6 without the black widow pulsar J0952-0607 and 10.9 with it. They add that without that pulsar "there is still moderate evidence". They also say that for their parametrisation the results "are driven by the empirical data sets and not by the choice of prior".

**Is the README's comparison like for like? No.**

| | Brandes and Weise | README |
| --- | --- | --- |
| Question | Does matter with a negative value fit better on average over the prior? | Does its best example fit better? |
| J0030 | Riley 2019 | Kini 2026 |
| Heavy pulsars | J1614, J0348 at 2.01, and J0952 | J1614 |
| Also used | GW190425, perturbative QCD, chiral theory to 1.3 times saturation | SLy to 1 times saturation |

So we copied their kind of analysis: six straight-line pieces in sound², their NICER choices, their mass prior, and their pulsar masses. We left out perturbative QCD and GW190425.

| Data | Bayes factor, sound² spread evenly in its logarithm | Bayes factor, spread evenly | Best-fit gap |
| --- | ---: | ---: | ---: |
| Their radii and masses | 2.6 | 1.4 | 0.0 |
| the same, with J0952 | 4.1 | 2.2 | 0.3 |
| README row 1 | 3.6 | 1.9 | 0.0 |
| README row 1, with J1614's radius | 4.6 | 2.4 | 0.1 |
| Miller's radii | 1.8 | 1.0 | 0.0 |

- **The same data give different factors under different priors, while the best fits stay equal.** That supports the README's reading.
- **Where the factor comes from.** With the logarithmic prior, only 25% of the matter that's never negative can hold up two Suns. For matter that does go negative it's 42%. The first group is marked down for its soft members, though its best members fit just as well.
- **We don't reproduce 5.6 or 10.9.** Our highest is 4.6. So the missing inputs or their exact prior add something, and we can't say how much of their number is prior.
- **Fairer wording:** "Brandes and Weise's Bayes factor answers a different question. The best matter with no negative trace anomaly fits as well as any, and in our imitation the factor changes by about two with the prior." Don't say they're wrong.

## The 0.3126 limit

We got 0.312574 for the README's candidate, and 0.31257 to 0.31260 from three random searches over layered matter (the grid is good to about 0.00002). We didn't referee the proof.

Our own scan of a `p = eps/3` core inside the stiffest allowed envelope gives the wider picture:

| What you assume, as well as `p <= eps/3` | Greatest compactness | Source |
| --- | ---: | --- |
| Density falls outwards | 0.319 | Bondi 1964, abstract |
| the same, our scan | 0.3228 | [`bondi.py`](check-code/bondi.py), two integrators |
| Sound no faster than light, stability not needed | 0.3170 | the same scan |
| Sound no faster than light, and stable | 0.3126 | README |

- **We can't match Bondi's 0.319.** We find a star at 0.3228 that seems to meet their stated conditions. Either their full text adds a condition, or their number is slightly low. Someone needs to read the paper before we say more.
- **What's left to claim is small:** adding light-speed sound and stability takes 0.319 (or 0.323) down to 0.3126, a gain of 2% to 3%.
- **0.3170 may be the more useful number**, because it needs no stability argument, so slow phase changes can't spoil it. It's the best of one family, not a proof.

**J1614 against the ladder.** These are shares of the paper's own probability, with its flat radius prior. They aren't proofs.

| Compactness above | 0.2707 | 0.3126 | 0.3170 | 0.3228 |
| --- | ---: | ---: | ---: | ---: |
| Share | 68% | 14% | 10% | 5% |

Go carefully with it. The authors say the source has "low count statistics", and that the answer sits near the compactness limit of the prior they allowed (about 0.33).

## The inputs

We opened each paper. "Lopsided" says which way the longer error goes.

| Star | Source | Mass (Suns) | Radius (km) | Lopsided | README |
| --- | --- | --- | --- | --- | --- |
| J0740 | [Salmi 2406.14466](https://arxiv.org/abs/2406.14466) | 2.073 ± 0.069 | 12.49 +1.28 -0.88 | up | right |
| J0740 | [Dittmann 2406.14467](https://arxiv.org/abs/2406.14467) | 2.07 | 12.92 +2.09 -1.13 | up | not used |
| J0437 | [Choudhury 2407.06789](https://arxiv.org/abs/2407.06789) | 1.418 ± 0.037 | 11.36 +0.95 -0.63 | up | right |
| J0437 | [Stammler 2610.41846](https://arxiv.org/abs/2610.41846) | 1.377 +0.038 -0.034 | 11.35 +0.40 -0.39 | even | right |
| J0437 | [Miller 2512.08790](https://arxiv.org/abs/2512.08790) | 1.43 ± 0.04 | 14.12 +1.36 -2.22 (samples) | **down** | **13.45 ± 1.65** |
| J0437 | [Qi 2605.05429](https://arxiv.org/abs/2605.05429) | 1.38 ± 0.03 | 13.25 +0.34 -0.35 | even | right |
| J0614 | [Mauviard 2506.14883](https://arxiv.org/abs/2506.14883) | 1.44 +0.06 -0.07 | 10.29 +1.01 -0.86 | up | right |
| J0614 | [Miller 2609.00965](https://arxiv.org/abs/2609.00965) | 1.44 ± 0.07 | 11.16 +1.61 -1.27 | up | **11.325 ± 1.445** |
| J0030 | [Kini 2602.23743](https://arxiv.org/abs/2602.23743) | 1.43 +0.20 -0.17 | 12.68 +1.31 -1.04 | up | right |
| J1614 | [NANOGrav 2306.16217](https://arxiv.org/abs/2306.16217), Table 4 | 1.937 ± 0.014 | - | even | right |
| J1614 | [Mauviard 2609.00172](https://arxiv.org/abs/2609.00172) | 1.937 +0.012 -0.013 | 10.06 +1.25 -0.87 | up | **missing** |
| GW170817 | [LIGO and Virgo 1805.11579](https://arxiv.org/abs/1805.11579) | - | tide 300 +420 -230 (low spin) | up | not checked line by line |

- **Miller's arXiv table prints a median of 13.89 km** for J0437. Their samples and [Miller's review 2609.36169](https://arxiv.org/abs/2609.36169) give 14.12. We used the samples.
- **We used public samples for everything except Qi**, where we found none.
- **The J0437 teams disagree about real physics.** Miller includes pulsed X-rays that don't come from heat, and warns that leaving them out risks bias. Stammler says Miller's version of that component is too bright to match NuSTAR data. We haven't judged who's right.
- **J0348's mass has fallen** from 2.01 to 1.806 ± 0.037 ([Saffer et al. 2412.02850](https://arxiv.org/abs/2412.02850)). Brandes and Weise used 2.01, so a rerun should change that.

## What would change the answer

- **Agreement on J0437's radius.** Near 11.4 km, the case against 1/3 stands, at roughly the 1% to 4% level. Near 13 km or more, it goes away unless J1614 holds.
- **A second team's radius for J1614.** At 10 km with an error of 0.5 km it would test the 1/3 rung with no nuclear theory: that line is at 10.6 km for its mass.
- **A rerun of Brandes and Weise's own code** with a flat prior on sound², reporting the best fit on each side. If their factor stayed near 5 to 10 under both priors, we'd drop our reading of (ii).
- **Trusting nuclear theory further.** The README finds the gap grows fast above 1.5 times saturation. We didn't test that.
- **Slow phase changes.** All our fits assume fast ones.

## Who got there first

Searched on 27 December 2026: INSPIRE citing lists of 2207.06753 (203 papers), 1807.01565 (36), 2606.25186 (none), 2412.05923 (40) and Bondi 1964 (98), by title; the reference lists of the first three; arXiv abstracts; Zenodo; and 13 thorough web searches, up to papers from the last week. We didn't open every paper on those lists, and the oldest part of the 203 got only a quick look.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Bondi 1964** (abstract) | `m/r < 0.319` when `eps >= 3p` and density falls outwards | Sound limit, stability, data |
| **[Legred et al. 2106.05313](https://arxiv.org/abs/2106.05313)**, Table III | **The closest to (i).** Ratios of best likelihoods *and* Bayes factors for sound² above 1/3, for two rival J0740 radii: 27 (Miller) and 73 (Riley). That's 6.6 and 8.6 in chi-squared. Their Bayes factors for the same rows are 1,000 and 2,450, so the two measures part company there too | J0437, J0614, J1614, the trace anomaly |
| [Essick et al. 2305.07411](https://arxiv.org/abs/2305.07411) | The warning behind (ii): Occam factors affect Bayes factors but "do not affect the ratio of maximized likelihoods", so trust what both agree on. Applied to phase transitions | The trace anomaly |
| [Kurkela and Malik 2606.25186](https://arxiv.org/abs/2606.25186), Sec. V | Sound² above 1/3 with no prior on matter, "at 1-2σ" | Rival radii: it uses one team's for J0437, J0614 and J0740. So (i) bears directly on it |
| [Biswas and Char 2507.12540](https://arxiv.org/abs/2507.12540) | X-ray modelling choices for J0030 outweigh other uncertainties in dense matter | J0437, the 1/3 test |
| [Mendes et al. 2609.00173](https://arxiv.org/abs/2609.00173) | Dense matter with J1614's radius included | Any trace anomaly test |
| [Fujimoto et al. 2207.06753](https://arxiv.org/abs/2207.06753), Fig. 3 | The mass-radius region that breaks `p <= eps/3`, given nuclear theory to 0.5 times saturation | One number, a proof |
| [Marczenko et al. 2207.13059](https://arxiv.org/abs/2207.13059) | Says one can't yet tell whether it stays positive at densities beyond the heaviest star, and that current data allow a negative value | A best-fit test |
| [Podkowka et al. 1807.01565](https://arxiv.org/abs/1807.01565) | Zero trace at 0.262 (+0.011, -0.017) over sampled matter | A limit for all matter |
| [Mendes 1412.6789](https://arxiv.org/abs/1412.6789) | The same idea earlier: 0.263 on average, over 15 models | The same |
| [Quark stars, 2612.39611](https://arxiv.org/abs/2612.39611) (24 December 2026) | Zero trace at 0.286 to 0.297 for self-bound quark matter. This shows 0.262 isn't universal | A limit for all matter |
| [Cai and Li 2307.15223](https://arxiv.org/abs/2307.15223), eq. 14 | A compactness ceiling of 0.313 from a fitted scaling. It's a different quantity that happens to land nearby | The trace link |

We found no earlier example of the 0.3126 number itself, of a best-fit test of the trace anomaly's sign, or of the 1/3 gap compared across J0437's rival radii. The method in (i) and (ii) is KNOWN.

## Is it worth it?

Scores from 1 (low) to 5 (high). For the third column, high means the assumptions are hard to dispute.

| | Specialists who'd use it | Changes what anyone does | Safe assumptions | Worth a paper alone |
| --- | ---: | ---: | ---: | ---: |
| (i) 1/3 hangs on X-ray radii | 3 | 2 | 2 | 2 |
| (ii) No best-fit preference for a negative trace anomaly | 3 | 3 | 3 | 2 |
| 0.3126 | 2 | 1 | 4 | 1 |
| All three, redone with J1614 and full samples | 3 | 2 | 3 | **3** |

- **(ii) is the most useful.** People quote "strong evidence" for a negative trace anomaly. A short note showing the best fits tie, with a proper rerun of the published prior, could change how that's reported.
- **(i) will date quickly.** The next J0437 or J1614 paper will change the numbers.
- **0.3126 is a refinement of a 1964 result.** It's worth a paragraph and a line in the ladder, not a headline.
- **A combined paper** should wait until the README's three fixes are in and someone has read Bondi in full.

## What this leaves open

1. Does Bondi's full argument give 0.319 or 0.323, and has anyone corrected it?
2. Does Brandes and Weise's factor survive a flat prior on sound², and J0348's lower mass?
3. Is J1614's small radius real? We found no second X-ray team's analysis of it yet.

## Check it

```bash
cd check-code
gcc -O3 -march=native -ffast-math -fno-finite-math-only -shared -fPIC -o libtov.so tov.c -lm
python3 trace_limit.py; python3 bondi.py              # the compactness limits
bash fetch.sh data; python3 likelihoods.py data lik.npz   # 550 MB of public samples
python3 fit.py lik.npz new.jsonl 'A;1/3;-;1.1;6;low;-;0' 'A;1;-;1.1;6;low;-;0'   # one gap, about a minute
python3 mocks.py lik.npz fits.jsonl A 20000 4000 1    # what the gap means, 8 minutes
python3 bayes.py lik.npz 100000 21 log                # Bayes factors, about a minute
```

Every number is in [`results.txt`](check-code/results.txt). `test_solver.py` checks the solver against masses and radii printed in Hebeler et al., which it matches to 0.005 Suns and 0.02 km. It also gives 0.3541 for the most compact causal star (published: 0.354).
