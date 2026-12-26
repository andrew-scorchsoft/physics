# Third referee: the draft paper

26 December 2026. AI referee, not the author. No specialist has read this. I read `paper/note.pdf` cold and worked out my own answers before opening the README, `verify.py` or the earlier reports.

My code: `scripts/referee3_theorem.py`, `scripts/referee3_factor.py`, `scripts/referee3_nuisance.py`. None of it imports the authors' code. `verify.py` also passes.

## Verdict

| Part | Verdict |
| --- | --- |
| Theorem 1, rigid body | **Correct.** |
| Theorem 1, moving parts, as stated | **FALSE.** "Its starting value" is the wrong ceiling. One change of wording repairs it, and the use made of it survives. |
| Factor of 640 | **Confirmed.** I get 643, and 1,855 with the log-uniform prior. |
| Range 560 to 980 | Right for the choices listed. It leaves out the uncertainty in the no-loss contrast. |
| Check with no interferometer model | **Logic right, title wrong.** I get 49 and 139. It does use the three-grating geometry. |
| Quotations | All found in the versions cited. Two are cut in ways that matter, and one passage is missing. |
| Recommendation | **Not yet.** Ready for a specialist once the seven required fixes are made. None changes the main number. |

## 1. Theorem 1

### What is wrong

The contrast is |Tr B|. The proof bounds the trace norm of B. At the end that's fine, because |Tr B| is at most the trace norm. At the start it goes the wrong way: the trace norm of B(0) can be much larger than |Tr B(0)|.

**Counterexample.** A uniform ball has N = M^2/V exactly. Give it one internal label that doesn't change its density. Let the two paths start with opposite labels, so B(0) = |up><down|/2 and the contrast is 0. Let H1 = 0 and let H2 flip the label. The contrast rises from 0 to exp(-E). The theorem says it must stay at 0. In my run it goes from 0.000 to 0.549 with a claimed ceiling of 0.

The hypotheses allow this: "any Hamiltonian", and nothing about how the inside starts.

### Corrected statement

> Let the inside of the body start in the same state on both paths. Then \eqref{rate} leaves the contrast at no more than its starting value times exp(...). For any other start, replace "its starting value" by the trace norm of B at the start, which is never more than the contrast of a perfect superposition with the same weights.

If both paths share an internal state rho, then B(0) = c rho with rho positive, so the trace norm equals |Tr B(0)|. In this interferometer the pairs of paths start together, so the condition holds. In 400 random cases with time-dependent Hamiltonians, different on each path, the corrected ceiling was never passed (largest ratio 0.992).

### The other steps

| Step | Result |
| --- | --- |
| Trace of B is the contrast | Right, for a readout of the centre alone. |
| Split into left and right terms | Right. The density operators all commute, and the cross term is the integral of m1 B m2, which vanishes when the supports don't meet. Coefficients check: K(NB + BN) gives 2KM^2/V in all. |
| Contraction with H1, H2 unbounded or time-dependent | Right, if each H generates a unitary evolution. Write B(t) = W1 B W2*. Then d\|\|W psi\|\|^2/dt = -2 kappa <W psi, N W psi>, so the norm of W falls at least at the stated rate. N is bounded because the density is bounded, so there's no domain problem. |
| N well defined | Right. It multiplies by a function of the part positions, and that function is at least M^2/V in every configuration inside the ball. It needn't commute with H. |
| Schur step while s <= 2R | Right. The Gaussian is an inner product of coherent states, so the multiplier has norm at most 1 on the trace class. Splitting time into short steps converges because the loss part is bounded. |
| Point-like nuclei | Harmless. The theorem assumes a bounded density. For sharper and sharper nuclei the loss grows without limit and the contrast goes to 0, which respects the bound. |
| Everything stays inside the ball | An assumption about H, not a result. The paper says so ("always stays"). |

### Are two given paths a fair picture of a Talbot-Lau interferometer?

Yes, and it can be made exact. The third grating reads one Fourier part of the density, exp(2 pi i x/d). Followed backwards in free flight, that operator is a displacement by s = h tau/(M d), where tau is the time before the third grating. The loss multiplies it by a number that depends only on s. So s = hL/(Mvd) = 107 nm at the middle grating, whatever that grating does. The middle grating can only change the momentum by whole steps of h/d, and a beam that is incoherent across a grating period keeps only the path pairs that start together. The paper should say this in a sentence.

This also covers moving parts in free flight, where the centre and the inside separate. It needs the middle grating to act on the centre in the same way for every internal arrangement.

## 2. The factor

| Quantity | Mine | Paper |
| --- | --- | --- |
| Radius, gap, flight, clear fraction | 4.11 nm, 107.2 nm, 12.29 ms, 0.923 | 4.1, 107, 12.3, 0.92 |
| Allowed loss at the mean cluster | 0.3385 | 0.34 |
| 1/alpha, uniform and log-uniform | 2.44 and 0.847 x 10^-67 | 2.4 and 0.85 x 10^-67 |
| **Beam average, any mass** | **643 and 1,855** | **640 and 1,850** |
| Mean cluster | 668 | 670 |
| All at 143, all at 197 kDa | 791, 591 | 790, 590 |
| Density 5% lower | 612 | 610 |
| Speed width of 4.2 m/s (reading the supplement's 10 m/s as a full width) | 640 | not given |
| No weighting by the gratings | 674 | not given |

- I re-derived the wave formula from the published propagator and got the same factor of 12 pi^2.
- LIGO's two limits are in the Bayesian table of 2608.23477v1 for index 3, at 95%.
- My model predicts a contrast of 0.128 with no fitted scale. The experiment saw 0.10 and 0.08.
- The noise strength alpha is dimensionless, since (8 pi G/c^4)^2 T^2 d^4x has no units. "We follow [2] in giving these values without units" sounds like an evasion. Say it's dimensionless.

**What the range leaves out.** 560 to 980 covers which published value to use. It doesn't cover the uncertainty in the contrast expected with no loss. I drew the grating powers, waists, polarisability and the measured 0.10 +/- 0.01 from the experiment's own 1-sigma errors, and blamed all the missing contrast on gravity. The factor was above about 450 in 95% of draws, with a middle value near 1,000. So the headline is safe, but the range isn't an error bar and shouldn't read like one.

**Table 1 uses an undefined "spread".** It's 133 nm, the grating period, which follows the 2025 paper. The paper's own gap is 107 nm. With 107 nm, "1.5 to 6 left" becomes 0.8 to 3.2 left, "11 left" becomes 5.8, and "short by 23" becomes 29. The table must say which it uses. It should also say that rows 3 and 5 include the authors' factor N^(2/3), and the others don't.

**"Point-like nuclei" isn't what row 1 calculates.** 10^17 is for nuclei of 3.4 femtometres. For point-like ones it would be infinite.

## 3. The check with no interferometer model

- A fitted sine wave under non-negative counts has an amplitude of at most twice its mean, so 2 is right for the fit. The usual (max - min)/(max + min) of a raw pattern can't pass 1. "No pattern of counts can have a contrast above 2" will confuse a specialist.
- Each cluster's fringe is at most 2 times its loss factor. A weighted average of 0.08 therefore needs at least one loss factor of 0.04. Right.
- The factor needs the least loss any cluster in the beam could suffer, which means the fastest. The cut at 180 m/s is 2 sigma, and the 2% beyond it could carry over half of the 0.08. Letting them do so gives 49 at the best cut, so **50 stands**.
- 0.4 to 1 MDa: 139. This is fragile. At 170 m/s it falls to 33 if clusters reach 1.1 MDa and to nothing by 1.2 MDa, because the gap is then no wider than the cluster. The source beam does reach beyond 1 MDa. The paper gives the condition, but not how sharp it is.
- It isn't free of a model. It uses three equally spaced gratings and an incoherent beam.

## 4. Quotations, attributions and fairness

I searched the source and PDF of each version cited. 2603.29230v2, 2605.05375v2, 2611.38148v1, 2507.21211v1, 2608.23477v1, 2402.17844v3 and 2511.10738v1 are the latest versions.

| Quotation | Result |
| --- | --- |
| [hm] "are naively combined..." | Exact, right section. |
| [os] "viable given current..." | Exact. |
| [os] "the map on matrix elements is a Schur multiplier" | Words exact. **Cut:** the sentence starts "In the Markovian limit", and it's about the action after one field has been integrated out. |
| [os] "preliminary" | Right. |
| [br] both | Exact. |
| [oswd] "one imagines that using a filter..." | **Cut:** the source says "**In most cases**, one imagines that...". Dropping the hedge makes the authors sound more certain than they were. |
| [oswd] others, [gr] four, [op] | Exact, spelling included. |
| [ped] 160 to 350 fm | In arXiv v1. An automated reading of the journal version didn't find it. |

**The main unfair omission.** Section 5 quotes only the 2024 paper on noise growing at short distances. The authors have gone further, about the exact assumption this paper rests on:

- 2605.05375v2, after its Figure on the trade-off, for a different argument (the total wave energy): "With scale-independent couplings, this would rule out the theory. However, asymptotic freedom causes the coupling to run".
- 2511.10738v1, on its own estimate: it "relies heavily on simplicistic assumptions, which are unlikely to hold", among them "that the constants of the theory do not run with energy".

So the authors already say that the equal-strength version is in trouble, and don't believe in it. A reader must be told that near the front.

**A disagreement that isn't flagged.** 2605.05375v2 says that with transverse positivity alone "a further 10.9 orders" stay open for the scalar noise. The paper says alpha >= 3 beta is enough to tie the two experiments together. I agree with the paper, because the decoherence depends on alpha - beta, which is at least 2 alpha/3. But it should say that it differs from [os], and why.

**A small slip.** "Holding a cluster to the size of a nucleus would spread its speed by more than 180 m/s" is true for 10^-15 m, the size the 2024 paper uses. A sodium nucleus has a radius of 3.4 x 10^-15 m, which gives about 54 m/s.

## 5. Missing citations

- **The journal version of the experiment:** Pedalino et al., "Probing quantum mechanics with nanoparticle matter-wave interferometry", Nature 649, 866 (2026), doi 10.1038/s41586-025-09917-9. An automated reading of the open copy found the same masses, contrasts and limit.
- **Collapse models.** Equation (1) is their mass-density loss with no smearing length, and limits on it from Talbot-Lau fringes are an established method: Toros, Gasbarri and Bassi, arXiv:1601.03672. A specialist will look for this first.
- **Fabiano, Fujita, Matsumura and Carney,** "Minimal noise in non-quantized gravity", arXiv:2603.26075. It maps limits on the same local theory's two noise strengths.
- **Heating.** Local noise with no smearing heats matter without limit as the density sharpens. 2511.10738v1 expects heating to give "the most stringent bound", and 2611.38148v1 quotes a smearing length of at least 5 angstroms, for a different noise. The paper never mentions heating. One sentence is enough.

## 6. Earlier work, searched again

Searched on 26 December 2026 for the final claim (sodium fringes plus LIGO against the local two-constant theory, with a bound that holds for any mass arrangement): arXiv (seven listing queries), three web searches, and Semantic Scholar's citing papers for 2203.01982 (first 300), 2402.17844, 2605.05375, 2511.10738 and 2507.21211. I read titles, not every paper. The citing list for 2603.29230 was refused each time.

**I found no earlier example of either.** The Cauchy-Schwarz step is elementary, so claim its use here and not the inequality.

## Required fixes, with wording

1. **Theorem 1.** After "under any Hamiltonian." add: "Let the inside start in the same state on both paths." In the proof, after "Its trace is the contrast.", add: "At the start $B$ is a number times the shared internal state, so its trace norm equals the contrast. Without that condition the contrast can rise from zero, and the starting trace norm takes the place of the starting contrast."
2. **Two paths.** Before equation (3) add: "The third grating reads one Fourier part of the density. Followed back in time, that is a fixed gap between two positions, so treating the fringe as pairs of paths is exact for free flight."
3. **Abstract.** Replace "The bound itself is a theorem." with: "The bound is a theorem about the loss in the theory's linearised action. The authors don't expect equal strength at every scale: they argue that the noise changes with distance."
4. **Earlier work, or Section 5.** Add: "Oppenheim and Sajjad already say of the total wave energy that `With scale-independent couplings, this would rule out the theory', and look to running couplings to avoid it~\cite{os}."
5. **Two quotations.** Use "``In most cases, one imagines that using a filter...''" and "``In the Markovian limit the map on matrix elements is a Schur multiplier''".
6. **Table 1.** Row 1: "In nuclei of their real size (3.4 fm)". Under the table: "`Spread' is the 133 nm grating period, as in~\cite{op}. With our 107 nm gap the last two rows become 0.8 to 3 left and 6 left. Rows 3 and 5 include the authors' factor $N^{2/3}$."
7. **Section 3 check.** Title: "A check with no model of the gratings' strength". First sentence: "A sine wave fitted to counts can't have a contrast above 2, because counts can't be negative." After the 140: "This one is fragile: it vanishes if clusters reach 1.2~MDa."

## Suggested, not required

- "How firm is 640?": "This range covers our choices. It isn't an error bar. Blaming all the missing contrast on gravity, and allowing for the experiment's stated errors, still leaves a factor above about 450."
- Replace "We follow~\cite{os} in giving these values without units" with "$\alpha$ has no units".
- "to the size of a nucleus" becomes "to $10^{-15}$~m, the size used in 2024,".
- After "a limit on one is a limit on the other": "Reference~\cite{os} leaves the scalar noise open under this condition alone. We differ because the clusters test $\alpha-\beta$, not the scalar noise."
- Say that the cluster is assumed compact and round, at the experimenters' density.
- Add the citations in part 5, and one sentence on heating.
- The abstract never says why more noise means less blurring. Add: "In this theory, quieter gravity must blur superpositions more."
- Update the status box once these are in.

## What would change my mind

On the factor: a derived loss that depends on the packet, or a calculation of 1/alpha growing by about 640 between LIGO's wavelengths and 100 nm. On the theorem: a case with a shared internal start that beats the ceiling. I looked for one and didn't find it.
