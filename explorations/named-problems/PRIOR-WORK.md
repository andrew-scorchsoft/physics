# Who got there first? Prior work on seven claims

Searched 27 December 2026 by one AI agent. "Opened" means we read the relevant sections of the source, not only the abstract. Nothing here is a specialist's view.

| Claim | Verdict |
| --- | --- |
| [G](#g-noise-makes-linear-fields-on-a-sprinkling-grow) Any linear, forward-stepping, order-only field rule grows on a sprinkling | **PARTLY KNOWN.** The effect was seen in simulations (Kaneko, Oct 2026). A 1+1D cousin is a published theorem. We found no earlier example of the general theorem |
| [A](#a-an-orbifold-with-seven-vector-multiplets-and-no-hypers) Q8 orbifold, 5d, no hypers, n_V = 7 | **NO EARLIER EXAMPLE FOUND** of a string construction. The same matter content is already implicit in a 6d paper |
| [B](#b-an-anomaly-that-fixes-the-parity-of-n_v--n_h) Gauged Q8 in SU(2)_R forces n_V + n_H even | **PARTLY KNOWN.** The counting rule for an ungauged SU(2)_R is published (2023) |
| [C](#c-one-weyl-fermion-in-the-doublet-of-q8) One Q8 doublet has a mod 2 anomaly | **PARTLY KNOWN.** The maths is in the topology literature. The physics statement contradicts a paper nobody seems to have corrected |
| [D](#d-a-stable-six-layer-4d-operator-and-none-with-five) Stable with six layers (L=5), never with five (L=4) | **KNOWN.** Both halves. Withdraw it as ours |
| [E](#e-growth-from-noise-alone-on-one-sprinkling) Growth from noise alone, rate about √ε | **PARTLY KNOWN.** Kaneko saw the growth. The rate law and the reason are what is left |
| [F](#f-exact-growth-rate-of-the-two-layer-sum) Exact rate of the two-layer sum | **PARTLY KNOWN.** Rate known at β = π/2. The full formula: no earlier example found |

**The biggest correction is D.** Our screen missed five Zenodo records because it searched arXiv and INSPIRE only.

## How we searched

- **INSPIRE:** all papers citing 2309.15152 (40), 2302.09112 (29), 2406.00129 (37), 0712.2867 (25), 2207.10700 (33), 1403.1622 (71), 1502.01655 (25), 2612.35925 (0), 0806.3083 (75), 1010.5514 (47), 1411.2614 (10), 1701.07212 (25), 1909.06070 (7), gr-qc/0703099 (83), gr-qc/0311055 (162), 1309.0314 (16), 2604.24812 (4), 2506.18745 (3), 1412.6723 (51), 1709.03219 (19), 1709.00064 (28), 2311.18238 (9), 2209.00327 (17), 2009.07623 (14), 2405.14059 (6), 2305.08185 (19), 2509.18042 (9) and others. We scanned every title, then downloaded about 110 papers and searched their text.
- **arXiv:** subject queries, including November and December 2026. **Web:** about 20 searches. **Zenodo:** about 40 title and text queries. **GitHub:** repository search, and public pages where the search found them.
- **Limits:** INSPIRE's full-text search can't find "Q8", so we searched downloaded text for it. We didn't have MathSciNet. The stochastic-equations literature is large and we can't claim to have covered it. We saw only 42 of one very active GitHub author's 229 repositories: the 30 most recent, and those with "causal" in the name.

## G. Noise makes linear fields on a sprinkling grow

> **Two later, fuller searches replace this section:** [for the growth theorem](final-checks/search-r100/REPORT.md) and [for the mass result](final-checks/search-r101/REPORT.md), both on 27 December 2026. They add Lifschitz and Pittel (1981), Bhatt, Kastrati and Canli. They also found a mistake here, now removed: we listed 2506.18745 as noise that grows, but it says its values get tighter as the density rises.

**Our claim.** Take φ(x) = Σ_{y≺x} U([y,x]) φ(y) + source on one Poisson sprinkling of D ≥ 2 Minkowski space. U depends only on the order in the interval, and dies off exponentially in proper time or is constant. Then the mean square grows exponentially, however weak the noise. The reason is that boosts give the noise infinitely many places to enter.

### Causal set papers

| Source | What it has |
| --- | --- |
| **Kaneko, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783), 2 Oct 2026, section 6** (not peer reviewed). **The closest** | Solves Bφ = 0 on single 4D sprinklings, for operators whose average is stable. "For ε ≥ 0.1 all kernels eventually grow." Growth is much weaker when counts are replaced by volumes, which "points to the fluctuations of the interval counts". For ε ≤ 0.03 the field decays over their window. Then: "The comparison does not identify the mechanism", and "Whether the decay persists over longer times and larger regions is not settled". Their **open problem 4** asks for the mechanism and the rate |
| Tsilioukas and others, [2612.35925](https://arxiv.org/abs/2612.35925), 21 Dec 2026 | Correlated variance on sprinklings "grows faster than linearly". Can't say whether that's a transient, diffusion or an instability |
| Sorkin, [gr-qc/0703099](https://arxiv.org/abs/gr-qc/0703099) | Poses the question. Noise in the evolved field "might" stay small, but "it remains to be demonstrated" |
| Johnston, [0806.3083](https://arxiv.org/abs/0806.3083) section 3.3 and thesis [1010.5514](https://arxiv.org/abs/1010.5514) | Small runs suggest noise falls with density. "Further work is needed" for large volumes. The thesis lists the variance of the propagators as future work |
| [1411.2614](https://arxiv.org/abs/1411.2614), [1701.07212](https://arxiv.org/abs/1701.07212), [2604.24812](https://arxiv.org/abs/2604.24812) | Averages, or averages over many sprinklings. 1701.07212: "we have not analysed the fluctuations" |
| Khedayr, [zenodo.25056533](https://doi.org/10.5281/zenodo.25056533); Agnese, [zenodo.25634202](https://doi.org/10.5281/zenodo.25634202) | The noise from applying an operator **once**. It grows as a power of the depth, not exponentially. Khedayr lists "stable discrete evolution on sprinklings" as open |
| pikaism, GitHub Causal-set-wave (updated Sept 2026; we read a summary of its page) | An exact 1+1D solve grew from order 1 to 10²⁵. Blamed on the numerics, and damped away |
| [1909.06070](https://arxiv.org/abs/1909.06070) | Zero-one laws for sprinklings. Nothing about fields |
| Boguñá and Krioukov, [2610.03247](https://arxiv.org/abs/2610.03247), Oct 2026 | Our geometric ingredient: the possible links of an element fill an infinite hyperbolic space of boosts, which is non-amenable for d ≥ 2. No fields or dynamics |

### Mathematics: stochastic wave equations

- **Balan and Ndongo, [1505.04167](https://arxiv.org/abs/1505.04167).** The 1+1D wave equation, with noise built from a centred Poisson measure multiplying the field. Theorem 1.1(c): with no drift, a constant positive start, and noise at least proportional to the field, the mean square grows exponentially **for every noise strength**. The rate goes as the square root of the noise strength. The proof is the same renewal equation as our volume-only model. **So the massless 1+1D, volume-only case is KNOWN.** They build on earlier work by Khoshnevisan and co-authors.
- Johnston's 2D massive propagator is close to this, but its noise isn't centred. That adds a drift, which their theorem excludes. The extension looks short to us. That is our remark, not theirs.
- **Dalang and Mueller, [AIHP 45, 1150](https://doi.org/10.1214/08-AIHP199).** Three space dimensions, growth with no threshold (Theorem 4.1). The noise is Gaussian, white in time and smooth in space, so it picks out a frame.
- Balan and Song [1704.02411](https://arxiv.org/abs/1704.02411), Balan [2111.14242](https://arxiv.org/abs/2111.14242), Balan and Jiménez [2504.21648](https://arxiv.org/abs/2504.21648): exact rates or other noises. None that we opened has Lorentz-invariant noise in three space dimensions, noise in the counts, or weights that depend on order only.

### How close are the collapse models?

**Close in cause, different in result.** They are the nearest cousin in physics and should be credited.

- **Pearle, [1412.6723](https://arxiv.org/abs/1412.6723) section I.** Lorentz-invariant noise that produces a particle of one momentum must produce all momenta equally, "ergo, all momenta are produced in any frame". So the energy made per second per volume is infinite, unless it is exactly zero. **This is our key idea**: boost invariance gives noise an infinite volume to act in.
- **Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219)** makes it a theorem for relativistic Markovian collapse with a stable vacuum and standard degrees of freedom.
- **Diósi [2206.05701](https://arxiv.org/abs/2206.05701), Gundhi, Diósi and Carlesso [2507.06954](https://arxiv.org/abs/2507.06954)** and [2603.15704](https://arxiv.org/abs/2603.15704) extend it. **Oppenheim and Panella [2511.10738](https://arxiv.org/abs/2511.10738)** find that a wave equation with added white noise has a variance that grows **linearly**.
- **What they don't have.** Their trouble is an infinite *rate* at once, a short-distance divergence. Ours is a finite mean square that grows exponentially because the noise multiplies the field and feeds back. None that we opened has that, or a discrete spacetime.

Swerves (gr-qc/0311055 and its citers) spread a particle's momentum, not a field. Lorentz-invariant defects ([1309.0314](https://arxiv.org/abs/1309.0314), [1703.10585](https://arxiv.org/abs/1703.10585)) act as sources or give masses. We found no exponential growth in either. Searches for branching walks or percolation on the Lorentz group, de Sitter space, property (T) and random retarded Volterra equations found nothing relevant.

### What is left for us

1. A proof, for every D ≥ 2 and every weight in the class, sharp or smeared.
2. The step showing that noise in the counts can't cancel noise in the positions, because the steps can be boosted apart.
3. An answer to Kaneko's open problem 4: amplification by the random weights is enough on its own, and their decay at small ε can't last in mean square.
4. The way out: fields defined as kernel times source.

**A tension to test.** Kaneko reports a growth rate that rises "roughly linearly with ε" above an onset near ε = 0.03 to 0.05. We have a lower bound that goes as √ε with no onset. Their runs are short and average only 3 to 8 sprinklings, so both can be true. **Work out our bound for their two kernels (exact coefficients in their section 6) and compare with their table 8.** That tests us on someone else's data.

**Verdict: PARTLY KNOWN.** Say "Kaneko saw this growth and asked why. We prove it for a wide class." Don't say we discovered it.
**What would change our mind:** a paper on wave equations with Lorentz-invariant Poisson noise in 3+1 dimensions, or a theorem on random kernels over non-amenable groups that contains this one.

## A. An orbifold with seven vector multiplets and no hypers

**Our claim.** A perturbative type II asymmetric orbifold of T⁵ by Q8, giving 5d supergravity with 8 supercharges, no massless neutral hypers and n_V = 7. On a circle: 4d, n_V = 8, no hypers.

| Source | What it has |
| --- | --- |
| [2309.15152](https://arxiv.org/abs/2309.15152), section 3 | "We only find even ranks in 5d and odd ones in 4d". Table 3: ranks 2 to 22, all from cyclic groups. States the puzzle and leaves it open |
| [2406.00129](https://arxiv.org/abs/2406.00129) | All hyper-free examples even. **Suggests non-cyclic orbifolds may give odd ranks**, but builds none. The idea of looking there is theirs |
| [2403.05650](https://arxiv.org/abs/2403.05650), [2404.12962](https://arxiv.org/abs/2404.12962), thesis [2602.22354](https://arxiv.org/abs/2602.22354) | Freely acting cyclic orbifolds. Even only |
| [0712.2867](https://arxiv.org/abs/0712.2867) | 4d, no hypers, n_V = 1, 9 and 15. All odd. No 5d uplift for 9 |
| [1310.4116](https://arxiv.org/abs/1310.4116), [1710.00853](https://arxiv.org/abs/1710.00853); [hep-th/9505105](https://arxiv.org/abs/hep-th/9505105) | 4d, no hypers, n_V = 3; and 24 vector fields, which is n_V = 23 once the graviton's partner is taken out. Odd again |
| [2607.15349](https://arxiv.org/abs/2607.15349), [2612.19257](https://arxiv.org/abs/2612.19257) | Asymmetric orbifolds by Q8. The aims are zero vacuum energy and world-sheet anomalies. We found no count of 5d vector multiplets |

**We found no 4d hyper-free string model with even n_V, and no 5d one with odd n_V.**

**But the matter content isn't unheard of.** A 6d theory with T tensors and no neutral hypers, put on a circle at a generic point, has n_V = T + rank + 1 in 5d. (This is our counting. It gives the right n_V for the four 6d models in Table 2 of 2309.15152.) Applied to published models:

| 6d model | String construction? | n_V in 5d | Neutral hypers |
| --- | --- | --- | --- |
| E6 with 351′ or 351, T = 0: [2311.00868](https://arxiv.org/abs/2311.00868) eq. (5.9), 351′ also in [2506.05173](https://arxiv.org/abs/2506.05173) and [2603.17713](https://arxiv.org/abs/2603.17713) | None known | **7** | **0** |
| SU(8) with 336; SU(6)×SO(8); SU(4)²×E7 | None known | 8, 10, 14 | 0 |
| SU(4)×SU(12) | None known | 15 | 1 |
| Heterotic models of [2611.25101](https://arxiv.org/abs/2611.25101), eq. (4.56) | Yes | 19, 19, 20 | 1, 1, 0 |

- The E6 theory cancels all the 6d anomalies those papers check, and would give n_V = 7 with no hypers, exactly our spectrum. None of the three papers says so. **Cite it.** It means "odd and hyper-free" already passed the known low-energy tests. What was missing is a string construction.
- In the three heterotic models, "no neutral hypers" holds at the 6d point. On the Coulomb branch the first two gain one neutral hyper each, from the zero weight of (5,5) and (3,3). We counted those weights by hand.

**Verdict: NO EARLIER EXAMPLE FOUND** of a string construction. This is only as good as the orbifold itself.
**What would change our mind:** a model in a table of spectra that nobody commented on. Old free-fermion and covariant-lattice scans are the likeliest place, and we haven't read them all.

## B. An anomaly that fixes the parity of n_V + n_H

**Our claim.** If Q8 inside SU(2)_R is gauged at a vacuum of 5d N=1 supergravity, a mod 2 anomaly forces n_V + n_H to be even, with charged massless states counted. With 16 supercharges the same argument makes n_V odd.

- **Sacchi, Sela and Zafrir, [2305.08185](https://arxiv.org/abs/2305.08185) section 3.1, 2023. The closest.** For 5d theories without gravity, SU(2)_R has a Witten anomaly "whenever the number of vectors is odd". Hypers don't count, because their fermions are neutral under SU(2)_R. They cite Intriligator, Morrison and Seiberg, [hep-th/9702198](https://arxiv.org/abs/hep-th/9702198), for the basic rule. **So the core count is KNOWN.** Because SU(2)_R is only a global symmetry there, an odd number is allowed.
- 2309.15152, after Table 3, looks for a symmetry behind the even ranks: "we are not aware of any such symmetry". It doesn't mention this anomaly.
- Thesis [2602.22354](https://arxiv.org/abs/2602.22354), sections 4 and 7.2: with 16 supercharges n_V is always odd in 5d, and a physical reason is listed as an open question.
- [2008.11729](https://arxiv.org/abs/2008.11729) fixes ranks with 16 supercharges in higher dimensions using reflections. A different mechanism.
- [2509.18042](https://arxiv.org/abs/2509.18042) (global anomalies and 5d supergravity) and [2511.09613](https://arxiv.org/abs/2511.09613) (discrete gauge symmetries in supergravity): searched, no parity rule for n_V.

**What is left for us:** the step to gravity, where the symmetry must be gauged; the gravitino's share; the fact that the finite group Q8 already detects the anomaly; hyperinos counting at a point fixed by Q8; the 16-supercharge case.

**Verdict: PARTLY KNOWN.** Credit 2305.08185 for the count. Our rule is conditional, and if it uses the Q8 five-manifold it stands or falls with C.

## C. One Weyl fermion in the doublet of Q8

**Our claim.** A single 4d Weyl fermion in the doublet of Q8 (Spin × Q8) has a mod 2 anomaly. So SL(2,3) also needs an even number of doublets. We have an explicit closed flat spin five-manifold with one zero mode.

- **Davighi, Gripaios and Lohitsiri, [2207.10700](https://arxiv.org/abs/2207.10700) section 4.2, says the opposite:** "All Q8 representations are anomaly-free in 4d." The reason given is that the eta invariant vanishes on the generators, citing Botvinnik and Gilkey. Section 4.3 carries this over to SL(2,3). We searched the full text of the 30 citing papers that are on arXiv (33 cite it in all) and found no correction. Crossref lists no erratum, and arXiv's latest version (v2, October 2022) still has the line. Searched 27 December 2026. That includes [2611.24725](https://arxiv.org/abs/2611.24725) (Nov 2026), which computes with BQ8.
- **The even-number rule is an old rule of thumb.** Frampton and Kephart, [hep-ph/9409330](https://arxiv.org/abs/hep-ph/9409330) section III, and Frampton and Rasin, [hep-ph/9910522](https://arxiv.org/abs/hep-ph/9910522), ask for an even number of doublets, because the finite group should sit inside a gauged SU(2) and avoid Witten's anomaly. They don't claim an anomaly of the finite group itself. Luhn, [0807.1749](https://arxiv.org/abs/0807.1749), says the same for SL(2,3) and the binary dihedral groups, then adds that it doesn't limit the light particles because one doublet could get a Majorana mass. For Q8 we checked that the invariant pairing of two doublets is antisymmetric, so a single doublet can't have that mass. 2207.10700 cites neither Luhn nor Frampton and Kephart.
- **A possible cause.** The paper cited for the vanishing is titled "An analytic computation of ko_{4ν-1}(BQ8)", which suggests dimensions 3, 7, 11 and so on. The step needs dimension 5. Appendix B also gives no calculation for the second generator, which is where we find the anomaly. We haven't been able to open the cited paper.
- **The mathematics is effectively known.** Our Q8 referee opened Bayen and Bruner (Trans. AMS 348, 1996, 2201). It quotes Stolz and Rosenberg: quaternionic representations each give a Z2 in KO₅(BG). So some Q8 five-manifold has an odd index. We relied on the referee's reading.
- [1808.02881](https://arxiv.org/abs/1808.02881) and [2506.19710](https://arxiv.org/abs/2506.19710) treat cyclic groups, which can't see this.
- [zenodo.23985065](https://doi.org/10.5281/zenodo.23985065) (Nov 2026) has a flat ten-manifold with a nonzero spin invariant. Similar in spirit, no gauge group.

**What is left for us:** the statement as physics, the result for SL(2,3), and the explicit flat manifold.

**Verdict: PARTLY KNOWN.** This is a disagreement with a published paper, so quote its scope exactly.
**What would change our mind:** a missing sign or a wrong spin structure in our manifold, or an argument in Botvinnik and Gilkey that covers dimension 5. The paper cited there treats dimensions 4ν − 1.

## D. A stable six-layer 4D operator, and none with five

**KNOWN. Both halves were published before us.** 1403.1622 asked, the review [1903.11544](https://arxiv.org/abs/1903.11544) called it open, and these records answered it. None is peer reviewed.

| Date | Source | What it has |
| --- | --- | --- |
| 2 Oct 2026 | **Kaneko, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783)** | Explicit stable operators with 6 and 8 layers. None in a random search with 5. NUMERICAL |
| 23 Nov 2026 | **Khedayr, [zenodo.24459340](https://doi.org/10.5281/zenodo.24459340)**, later [25056533](https://doi.org/10.5281/zenodo.25056533) | Computer-assisted proof for another six-layer operator and, later, for Kaneko's. Bounds the averaged Green function at all times |
| 2 and 4 Dec 2026 | **Umemoto, [zenodo.24782221](https://doi.org/10.5281/zenodo.24782221)** (we opened the 4 Dec version) | "No quartic layer function is stable, and a stable layer function of degree 5 exists (both by computer-assisted proofs), so the minimal degree is five." **That is our whole claim** |
| 6 Dec 2026 | [zenodo.24885634](https://doi.org/10.5281/zenodo.24885634) | Another certified example, L = 5, and others up to 14. The listed author is an AI system |
| Dec 2026 | GitHub, arhancanli/quantavane-stable-causal-set-dalembertian (we read a summary of its page) | Stable operators in every dimension, by hand. The page says nothing is proved about a single causal set |
| 24 Dec 2026 | Khedayr, [zenodo.25580591](https://doi.org/10.5281/zenodo.25580591) | Two extra layers are never enough in 6 to 11 dimensions |

Our certificate is a further independent check. Our bound on the averaged evolution overlaps with Khedayr's Theorem 2.

**Do now:** mark claims 1 and 3 in `q0031/solve/REPORT.md` KNOWN, credit Kaneko, Khedayr and Umemoto, and add this to the README.

## E. Growth from noise alone on one sprinkling

**Our claim.** With such an averaged-stable operator, the field's variance on single sprinklings grows exponentially, from Poisson noise alone. The rate goes as √ε in the volume-only model.

- **The growth itself is KNOWN as a numerical fact:** Kaneko, section 6, for two other averaged-stable operators, two to three months before us. They also ran the comparison that points to noise in the counts.
- **The mechanism and the square root are KNOWN in 1+1D** in the stochastic wave equation literature: Balan and Ndongo, under G.
- 2612.35925 saw faster-than-linear growth and left the cause open.

**What is left for us:** the 4D volume-only theorem for every ε > 0, its constant, and the lower bound for the full operator. Our data differ from Kaneko's reading of their own ("roughly linearly" in ε, with an onset). See the test proposed under G.

**Verdict: PARTLY KNOWN.** Best told as part of G, not as a separate result.

## F. Exact growth rate of the two-layer sum

**Our claim.** Counting each two-layer causal set once, the path sum grows like exp(rn²) with r = ¼ log max(|1+z²|^(1/2), |1+z³|^(1/3)) for π/3 ≤ β ≤ 2π/3. The proof has a gap at the two couplings where the terms tie.

- **Anonymous, [zenodo.24751936](https://doi.org/10.5281/zenodo.24751936), 2 Dec 2026. The closest.** Theorem 1 has the rate at β = π/2, (log 2)/8, which our formula reproduces. Theorem 3 has growth for infinitely many n on a set of couplings of positive size. Its proof gives (log 2)/8 as an upper limit across the window. **Conjecture 7** is that growth holds at every coupling. It uses Burnside's lemma, as we do. No general rate formula.
- **Kaneko, [zenodo.23128024](https://doi.org/10.5281/zenodo.23128024), 7 Oct 2026:** the idea that rare sets carry the sum, for labelled layers.
- [2311.18238](https://arxiv.org/abs/2311.18238) and [2009.07623](https://arxiv.org/abs/2009.07623) say their results carry over to unlabelled sets. [1709.00064](https://arxiv.org/abs/1709.00064) warns the difference needs care.
- GitHub, arhancanli/quantavane-causal-set-sum and -lower-bound (Dec 2026; we read summaries): bounds for sums over all orders, including unlabelled ones. No two-layer rate formula.
- **Combinatorics:** [1705.01800](https://arxiv.org/abs/1705.01800) and [2407.07870](https://arxiv.org/abs/2407.07870) count unlabelled two-coloured graphs with weight 1. Every edge has weight 1 in both. The second shows that symmetric graphs are rare when counted, which is the opposite regime to ours. We found nobody weighting edges by a complex phase and getting a growth rate.

**What is left for us:** the formula, the switch between the 2-cycle and 3-cycle regimes, and a proof of Conjecture 7 except at the ties.

**Verdict: PARTLY KNOWN.** No earlier example found of the formula itself. This is a fast-moving corner, with six records in ten weeks. Search again just before publishing.

## Lessons for the next search

- Search Zenodo and GitHub at the screening stage. arXiv and INSPIRE alone missed all of D.
- Look for the follow-up to each open question by its own words ("stable", "d'Alembertian"), not ours.
