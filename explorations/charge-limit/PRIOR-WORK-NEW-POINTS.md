# Prior work on two new points: big throats, and the light-scalar turnover

Search run on 27 December 2026. Every paper quoted here was opened. Quotes are from the arXiv source unless stated; TeX markup is lightly tidied. "We found no earlier example" means only that this search, listed at the end, turned up nothing.

## Short answer

| Point | Verdict |
| --- | --- |
| **A.** The size of a big throat is set outside it, because a slowly fading l = 2 distortion gives the bare hole a static scalar mode before the round throat goes unstable | **We found no earlier example** of this mechanism, or of any charged-scalar threshold computed on a hovering or non-round extremal AdS hole. The ingredients are KNOWN separately: the small exponent, instability before the AdS2 bound, and a lattice lowering the critical charge of a rippled hole at finite temperature (1302.6586, the closest paper). Claim the combination and the numbers, not the ingredients. |
| **B1.** The smallest charge peaks at 0.982 to 0.986 q_W, then falls | **We found no earlier example.** Nobody reports a peak below q_W or a turnover, and nobody has corrected the curve. |
| **B2.** Smooth solutions end at a fold with finite curvature | **Partly KNOWN.** A 2019 paper shows this for a different (dilaton) theory and says it does not seem to happen in ours. Quote it. |
| **B3.** A DeTurck reference metric squeezes the grid and produces a false singularity | **We found no earlier example** of anyone saying this about this set-up. That the method can give steep gradients and false solutions is KNOWN, and people close to the original authors have said so. |

## A. What sets the size of a big throat

### What is already known

**1. The l = 2 exponent close to zero is KNOWN.** Horowitz, Kolanowski and Santos, "Almost all extremal black holes in AdS are singular", arXiv:2210.02473, section on spherical black holes, eq. (n_spherical in the source). With sigma = 1 + 6 r^2 and l = 2, their formula gives gamma = 0.0456 at r = 1.43 (our arithmetic). That matches the 0.045 in the referee report. They write: "the larger r_+/L, the stronger the divergence". They also apply it to our objects, in the introduction: "Although it was not noticed at the time, the current analysis shows that these 'hovering' black holes also have diverging tidal forces on their horizon."
- They do mention charged scalars, but only as a known instability of the round hole: "Depending on (m,q), there may be a range of r_+ in which the extremal black hole is unstable to turning on the scalar field". They do not ask whether the distortion moves that range.
- Chen, de Rham and Tolley, arXiv:2408.05549, give the same exponent in general dimension: "the critical exponent for gravitational scalar modes can become arbitrarily small in magnitude and even negative". No charged scalar threshold.
- The flat version goes back to Maeda, Okamura and Koga, arXiv:1107.3677, which 2210.02473 credits.

**2. "The AdS2 bound is sufficient, not necessary" is KNOWN.** Several papers say it, each for a different cause:

| Paper | What makes the instability come before the AdS2 bound | Quote |
| --- | --- | --- |
| Faulkner, Horowitz and Roberts, 1008.1581, section "Non-zero density and stability conditions" and introduction | Changed boundary conditions at infinity (double-trace) on a round or flat hole | "this argument is sufficient but not necessary"; "one can still have phase transitions which turn on psi at larger radius" |
| Iqbal, Liu and Mezei, 1108.0425 | The same, named: a "bifurcating" critical point is the AdS2 bound; a "hybridized" one "occurs when the bulk extremal black hole geometry allows for certain kinds of scalar hair" | as given |
| Basu and others, 1003.3232 | Superradiance of a small round hole in global AdS; the mode is spread over the whole AdS box | "the leading unstable mode of a small charged black hole" is "a small deformation of the lightest scalar mode in global AdS" (five dimensions) |
| Durkee and Reall, 1012.4805 | Gravitational modes of rotating holes | "our conjecture supplies a sufficient, but not necessary, condition for instability" |
| Dias and Santos, 2005.03673 | Gravitational modes of charged de Sitter holes | "a sufficient (but not necessary) criterion" |

In the language of 1108.0425, ours looks like a "hybridized" point with ordinary boundary conditions, caused by shape. That is our reading, not theirs.

**3. For round holes the two thresholds agree, and this is KNOWN.** Dias, Monteiro, Reall and Santos, arXiv:1007.3745, introduction and section "Stability results", is the paper our result has to be set against: "For planar, hyperbolic or sufficiently large spherical black holes, our energy functional is positive definite at extremality if, and only if, the near-horizon 'effective mass' satisfies the AdS_2 BF bound." They add that "Small spherical extreme RN-AdS black holes are an interesting exception". Denef and Hartnoll, 0901.1160, found the same numerically for the flat case. So:
- our round check (no effect for exactly round holes) agrees with a published argument for large ones. Cite it.
- the interest of our result is that **large** holes, where the published result says the throat decides, stop obeying it once they are out of round.

**4. Hovering holes with a charged scalar were discussed but not computed.**
- Horowitz, Iqbal, Santos and Way, 1412.1830, "Discussion & Outlook": "at low temperature, the scalar field will condense around the charged black holes. This is just a localized version of the instability resulting in the holographic superconductor". No threshold, and no comparison with AdS2.
- Crisford, Horowitz and Santos, 1709.07880, "Final comments": "one should ask if hovering black holes could form as we slowly increase the amplitude on the boundary."
- Crisford's thesis (Cambridge, 2019): "It seems likely that some critical charge to mass ratio is necessary for these hovering black holes (which have an extremal horizon) to form".

### Condensed-matter side

**The closest paper to point A is Horowitz and Santos, "General Relativity and the Cuprates", arXiv:1302.6586, section "Backgrounds".** They build rippled charged holes with a periodic chemical potential and "look for a static normalizable mode of the scalar field" on them, treated as an eigenvalue problem for the charge squared. That is essentially our method for the bare hole. Their figure of critical charge against temperature shows the critical charge **falling** as the lattice gets stronger. Their explanation is a local one: "one raises the maximum value of mu which induces the scalar field to condense at a higher temperature. It then leaks into the regions where mu is smaller."

What it does not have:
- a zero-temperature threshold. We looked at the figure: the curves stop at small positive temperature, and there they close up on one another
- a comparison with the AdS2 bound. For their scalar (mass squared -2) even the uncharged field breaks that bound, so their set-up cannot show the effect
- a slowly fading distortion. In a flat extremal hole a ripple of fixed wavelength fades with a finite exponent. A localised, spherical hole and its l = 2 exponent do not appear

For the rest, uneven chemical potential changes where condensation starts. None finds a zero-temperature critical charge that differs from the bound set by its own throat, or uses a slowly fading deformation.

| Paper | What it has | Difference from ours |
| --- | --- | --- |
| Kim, Kim and Park, 1501.00446 | Zero-temperature critical charge with momentum relaxation, read from "the Breitenlohner-Freedman(BF) bound" | The throat itself changes and still decides the answer |
| Ganguli, Hutasoit and Siopsis, 1205.3107 | "inhomogeneity enhances the critical temperature relative to its value for the uniform system", with the response of the metric included | Finite temperature; expansion in small modulation |
| Arean and others, 1308.1920 and 1507.02280 | Disorder: "the critical temperature for superconductivity is enhanced"; then "islands where the superconducting order is enhanced" and a metal | Finite temperature |
| Zeng and Zhang, 1411.3955 | One impurity: "a decreasing critical temperature T_c of the host superconductor" | Opposite sign; finite temperature |
| Ling and others, 1410.6761 | Q-lattice: it "suppresses the condensate" | Opposite sign to 1302.6586, so "a lattice lowers the critical charge" is not general |
| Ling and Wu, 2009.00510 | Q-lattices shrink the unstable region of a charged hole | Modulated order, not a localised source |
| 2612.09725 (December 2026), the most recent we found | Charged disorder with screening in a holographic superconductor; suppresses pairing through a neutral field | Uses a z = 2 background, not AdS2 |

### What we would add
- a charged-scalar threshold on a non-round **extremal** AdS hole. We found no other (1302.6586 does it above zero temperature)
- a case where a **large** hole fails the "if and only if", with ordinary boundary conditions, because of its shape
- the consequence: the end of the star-in-a-throat family depends on the boundary profile, not just on the scalar

### Cautions
- Do not present the small exponent, or "the AdS2 bound is not necessary", as ours.
- 2210.02473 says that for large enough holes the l = 2 perturbation "is not even a weak solution". At r = 1.43 gamma is far below 1/2, so say plainly what is being assumed about the horizon when the bare hole is used as a background.
- Our result is NUMERICAL and the slow-decay explanation is ARGUED. Changing gamma while holding the outside field fixed, if possible, would separate "slow fading" from "strong local field". 1302.6586's explanation, a higher local potential, is the obvious rival and a referee will raise it.

## B. The light-scalar curve turning over

### B1. The peak below q_W: we found no earlier example
Checked again this round: everything listed by INSPIRE since 2019 for Santos, Horowitz and Yong-Qiang Wang, and everything for Crisford. The last papers with this curve are 1709.07880, 1901.11096, 1906.00235, 2008.02513, 2207.11703 and 2401.07866. No later paper from either group revisits it, and none reports a peak, a turnover or a correction.
- The only change by the authors is version 3 of 1709.07880 (July 2019), marked as one plot corrected, after a comment from Yong-Qiang Wang. It alters the small-amplitude end, not the large one. We found no erratum. The journal's own page would not open.
- No paper questions the match with q_W for this theory. The nearest is Horowitz and Santos, 1901.11096, for a **dilaton** theory with strong coupling: "It is possible that the singular curve will eventually approach q/q^W = 1 at much larger amplitudes, but if not, cosmic censorship is preserved in these theories for charges slightly less than the weak gravity bound."
- 2401.07866 comes closest to a warning: results are "highly sensitive to changes in q", and precise values are hard to get at very large amplitude. It does not doubt the trend.

### B2. Folds with finite curvature: partly KNOWN, quote it
Horowitz and Santos, 1901.11096, section "The Dilatonic Case", for dilaton coupling alpha = 1 and a = 10: "for a small range of q, there is a two-fold non-uniqueness." And: "This maximum value is finite at q_min, but then grows rapidly on a second branch of solutions at slightly larger q." They suspect a spiral.
- This is the same behaviour as ours: the smallest charge is a turning point, not a singularity.
- They then say: "This is a new feature which does not seem to occur for alpha = 0". Alpha = 0 is our theory. **So our fold directly disagrees with a published sentence.** Say so openly and politely. "Does not seem" is a careful phrase, not a proof.
- 1906.00235 also describes a second branch near the maximum amplitude, in Born-Infeld theory, and says a finer mesh is needed there.

### B3. A false singularity from the reference metric
We found no paper that says this about this set-up. All the follow-ups we opened keep the 2017 choice: pure AdS, in the same (x, y) coordinates. So their agreement with one another is **not** an independent test of the coordinates.

General warnings that do exist, and should be cited:

| Source | Quote |
| --- | --- |
| Markeviciute's thesis (Cambridge, 2019; supervisor J. E. Santos), section 2.4 | "Sometimes, at a fixed resolution, Newton's method will converge to spurious solutions. It is important to perform convergence tests, especially in the regions of parameter space where the functions exhibit large gradients." |
| Biggs and Santos, 2407.00151, on designing a reference metric | "this introduction of non-analyticities slows down the numerics and also can cause large gradients in the solutions" |
| Figueras and Tunyasuvunakool, 1412.5680 | a reference metric chosen to work "without introducing excessively large gradients into various functions" |
| Dias, Santos and Way, review, 1510.02804 | steps for getting past a turning point; the method "relies on a choice of the reference metric" and "There is much freedom in choosing this metric, but there are still some restrictions." |
| 2406.10333, spinning binaries | solutions get hard to find because of "very large gradients and/or a hierarchy of scales", yet no curvature singularity is seen |
| 2008.02513 (one of the follow-ups) | uses non-uniform grids to refine "some high gradient regions which become more important as we approach singular solutions" |

- 1610.06178 and others use "spurious solutions" for something different: solutions where the gauge condition fails (Ricci solitons). Ours is an under-resolved grid, not a soliton. Keep the two apart in any write-up.
- A useful, fair precedent: Santos, 2610.02305 (October 2026), re-examines a 2014 result by a group that included the author. It traces an old crossing to how the data were processed, which "produces spurious zeros around the quoted value".

### What we would add
- the peak and the fall for the original theory, on four profiles, with three codes
- a fold at alpha = 0, where 1901.11096 saw none
- a specific cause for the published rise, which others can test by changing the reference metric

### Cautions
- The published grids are finer in places than a reader might assume (200x300 and 420x300, non-uniform). "Under-resolved" needs a direct demonstration: reproduce the published numbers on their grid, then show them move in better coordinates.
- Our unexplained mismatch (peak curvature about 765 against 407 in the 2017 figure at a = 8.5) will be the first question. The cause given for the published curve is ARGUED until that is settled.

## What we could not open
- The journal pages for 1709.07880 (access refused). Its erratum status rests on Crossref and INSPIRE.
- 28 citing records of the five main papers that have no arXiv version, and 1905.02736, which has no readable text.
- Web Archive copies and Semantic Scholar (blocked or rate limited).
- INSPIRE's full-text search does not cover every paper, so its zero results are weak evidence.

## Searches, all on 27 December 2026
- **Citing papers, listed with INSPIRE:** all of 1412.1830 (49), 2210.02473 (57), 1604.06465 (97), 1702.05490 (104) by title; 1012.4805 (82), 1302.6586 (154) and 1510.02804 (263) by title filter. All arXiv citers of the first two, and those of the last two that passed the filter, were downloaded with the earlier set and searched by pattern: 656 papers in all. Patterns: AdS2 bound "sufficient", "not necessary" or "not violated"; charged scalar near "deformed", "hovering", "nonspherical", "inhomogeneous", "multipole", "lumpy"; exponents close to zero; DeTurck or reference metric near "spurious", "artefact", "gradient", "stretch", "squeeze", "breaks down". Most were searched this way, not read in full.
- **INSPIRE full text:** 19 queries, including "hovering black hole" with "charged scalar" (6 results, all checked), "sufficient but not necessary" with "AdS2" and "BF bound" (14), "critical charge" with "inhomogeneous" and "AdS2" (23, by title), and DeTurck with "spurious", "coordinate singularity", "large gradients", "poor choice" and "bad choice of reference metric" (13, 11, 11, 0, 0).
- **arXiv, newest first:** 52 abstract queries on hovering, lumpy, distorted and multipole holes, extremal scaling dimensions, holographic superconductors with lattices, impurities or disorder, charged-scalar thresholds, DeTurck, and weak gravity with cosmic censorship. These include papers up to December 2026.
- **Zenodo:** 25 queries. No relevant record. **GitHub:** 7 repository queries. No relevant code.
- **Web search:** 3 queries. Nothing beyond the above.
- **Theses opened:** Crisford, Markeviciute, Tunyasuvunakool, Carrigan Banks, Hickling, Mefford (searched by pattern).
