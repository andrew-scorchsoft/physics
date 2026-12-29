# Referee: the matter rule in every dimension, and three credits

**29 December 2026.** One hostile AI referee that hadn't worked on the claims. It read the proof in [link/REPORT.md](../link/REPORT.md) and then rederived the result by a different route. No specialist has seen this. "G37" is [the manuscript](../../../papers/gravity/gravity-37/manuscript.tex), version 4.

> **Correction, 29 December 2026, from [a later reader](../../../papers/gravity/gravity-37/reviews/check-5.md).** This report says that what's left for tensor waves above four dimensions is *exactly the trace term* for a massless scalar. That's FALSE. It's exactly what such a scalar *leaves*, once you compare with the vacuum's K. The trace term has a second piece, over the slice, that belongs to K. Texts 1 and 3 below were corrected before they went into the paper.

## Verdicts

| Claim | Verdict |
| --- | --- |
| 1a. Traceless matter obeys the rule at first order, any size and profile, flat space | **STANDS, for every D ≥ 3.** PROVED twice, by different routes |
| 1b. The written proof in link/REPORT.md | **STANDS WITH A FIX.** One wrong sign and one wrong "n ≠ 2", both in the remark after the proof |
| 1c. "Gauss–Bonnet isn't a separate reason for D = 4. Conformal gravitons are" | **STANDS WITH A FIX.** Proved for matter only. For gravitons it's an argument, and "conformal" isn't enough by itself |
| gaps.md already has the traceless statement in every dimension | **STANDS.** It's one line there, and it's right |
| 2a. Credit Bianchi | **WARRANTED** |
| 2b. Credit Chirco, Haggard, Riello and Rovelli | **OPTIONAL.** Half a sentence at most |
| 2c. Credit Erices, equation 4 | **WARRANTED** for tiny balls, and it covers matter with a trace too |

## Claim 1a: a shorter proof, which gives more

Write D = n + 2 and F = (R − |t|)² − r². G37's own proof of its eq. (matter) works in any D once one number changes:

    ∂_a∂_b F − η_ab □F = 2(D−1) η_ab − 4R δ(t) q_ab.

1. Use coordinates in which the edge and both cones stay put. Then F = 0 on the cones and h(l,l) = 0 there, so no boundary term survives. This gives 8R δV_(D−1) − 4(D−1) δV_D = −∫F R₁.
2. The trace of Einstein's equation is R₁ = −16πG T/(D−2). So the right side is (16πG/(D−2)) ∫F T, and it vanishes for traceless matter.
3. On the slice, ∂_i∂_jβ = −δ_ij/R and the constraint is R₁[slice] = 16πG T₀₀. Two integrations by parts give −(δA − (n/R) δV_(D−1))/4G = 2π∫βT₀₀, in every D.
4. Combine them. The multiplier is (n/R)(D−1)/2R = n(n+1)/2R², as claimed, and

    **−δA/4G at fixed V_D = 2π∫βT₀₀ − (π/2R²) ∫F T, with the same coefficient in every D ≥ 3.** ∎

So G37's formula holds word for word, trace term included. The light-cone proof isn't needed in the paper. D = 2 has no area to speak of, and Einstein's equation says nothing there.

**The light-cone proof, line by line.** Raychaudhuri, the equation for θ_k, the slide of the conformal boost, both volume terms and the matching of powers all check by hand. The script's algebra is right.

**What I tried to break**

| Attack | Result |
| --- | --- |
| Boundary terms at the cones and the edge | None. See step 1 |
| Moving the edge | Costs nothing at first order: the round edge is stationary in space, and in time by symmetry |
| Averaging over directions | Fine. A linear, rotation-invariant quantity sees only the average, and the average is still conserved and traceless. My test doesn't average the source |
| Tracelessness on the cone and on the slice | It matters. With a trace the two energy integrals differ (table below). Without one they agree exactly |
| D = 3, where aθ_k doesn't vanish at the tip | Harmless. Only its change matters |

**Independent tests**

- **[general-metric-check.py](general-metric-check.py), exact fractions.** Random metric perturbations with every component, no symmetry and any time dependence, in D = 3 to 7. It finds the null cones directly, and uses no slide, no Raychaudhuri and no conformal current. The formula above held exactly for all 35 sources with a trace, and the traceless rule for all 35 without. One of each:

| D | Source | −δ(A − cV_D) | Energy | Trace term | Flux through the cone |
| --- | --- | --- | --- | --- | --- |
| 5 | Traceless | −1/12 | −1/12 | 0 | −1/12 |
| 5 | Any trace | −25/336 | −5/192 | 65/1344 | 11/1680 |
| 6 | Traceless | 1/5 | 1/5 | 0 | 1/5 |
| 6 | Any trace | 2/45 | 2/63 | −4/315 | 1/63 |

- **[small-checks.py](small-checks.py), part D: not linearised.** A closed radiation universe at its turning point, against the flat ball of the same V_D. The ratio of the two sides tends to 1.0000 in D = 3, 4, 5 and 6 as the density falls. NUMERICAL.

## Claim 1b: two slips to fix in link/REPORT.md

Both are in "What it shows about Gauss–Bonnet". Neither touches the proof.

- The curvature term changes by **+**n(n−1)(n−2)uⁿ⁻³ρ, not minus. (ρ is negative for positive energy.)
- "For n ≠ 2" should be "for n ≥ 3". For n = 1 the edge is a circle, and its curvature is zero.

## Claim 1c: is the consequence fair?

**For matter, yes.** Above four, the change in total curvature is cancelled by the volume term.

**For gravitons, it's worded too strongly.** Three points:

- **"Only there" has a good source.** Farnsworth, Hinterbichler and Hulík ([2110.10160](https://arxiv.org/abs/2110.10160), abstract) show that linearised gravity is conformal in D = 4 at the level of correlation functions, and "scale but not conformally invariant" above. That's better than the reading of tables in link/REPORT.md.
- **The waves shown to fail aren't a clean example of it.** G37's tensor waves in D > 4 are ordinary massless scalars. That scalar's vacuum is the vacuum of a conformal field, and K is taken from it. What fails is the area side: the stress tensor that bends the light has a trace. I checked that the leftover in G37 §Limits, n(n+2)/128GR², is **exactly** the trace term above for that scalar ([small-checks.py](small-checks.py), part C). The same scalar fails in D = 4 too. So being conformal isn't enough: the area must also respond to the traceless stress tensor.
- **G37 §Limits points at the wrong cause.** "Gauss–Bonnet no longer fixes the curvature term. So the rule is FALSE" reads as if Gauss–Bonnet were the reason. In the cone calculation the extra curvature is what supplies part of the wave's energy, and the trace is what's left over.

Nobody has shown that conformal symmetry is the only thing standing in the way above four. So the paper shouldn't say so.

## Replacement text for Gravity 37

**1. "Why it works".** Change "Three facts do the work." to "Three facts do the work in the proof." Then replace "The last two are special to $D=4$." with:

```latex
Fact~1 holds in every dimension. Gauss--Bonnet is special to four and keeps the proof short, but matter without a trace doesn't need it: in flat space such matter obeys the rule at first order in every $D\ge3$ (\S\ref{sec:entropy}). What sets four apart for gravitons is fact~3. Above four they're scale invariant but not conformal~\cite{fhh}, and the rule fails for some of their waves (\S\ref{sec:limits}). Being conformal isn't enough on its own. An ordinary massless scalar shares its vacuum with a conformal field, but the stress tensor that bends the light rays has a trace, so it fails even in four.
```

**2. "The vacuum is the maximum", Matter.** After "So for traceless matter fixing $V_4$ and fixing $V_3$ are the same at first order. \lab{PROVED.}" add:

```latex
The same steps work in any $D\ge3$, with $V_D$ and $V_{D-1}$ in place of $V_4$ and $V_3$, and $(D-1)(D-2)/2R^2$ as the multiplier. The first formula becomes $8R\,\delta V_{D-1}-4(D-1)\,\delta V_D=\frac{16\pi G}{D-2}\int_{\Diamond}F\,T\,\D^Dx$, and the second keeps its form and its coefficient. \lab{PROVED.} For a tiny ball this is Erices's eq.~4~\cite{erices}, trace term included.
```

**3. "Limits", first item.** Replace "Gauss--Bonnet no longer fixes the curvature term. So the rule is \lab{FALSE} there, taking $K$ pattern by pattern as before." with:

```latex
So the rule is \lab{FALSE} there, taking $K$ pattern by pattern as before. These waves obey the equation of an ordinary massless scalar, and what's left is exactly the trace term of~\eqref{matter} for that scalar.
```

**4. "What was already known", Gravitons elsewhere.** Before "None of these is about a ball", add:

```latex
For a flat (Rindler) horizon, Bianchi~\cite{bia} argued in 2012 that a low-energy disturbance of the vacuum changes the entanglement entropy by $\delta A/4G$, counting gravitons as well as matter (eqs.~7--16). Chirco, Haggard, Riello and Rovelli~\cite{chrr} set this beside Jacobson's 1995 derivation, and note that the link between area and energy ``requires the Einstein equations'' (\S V). Both work at first order in the change of state.
```

**5. Bibliography.**

```latex
\bibitem{bia} E. Bianchi, ``Black hole entropy from graviton entanglement'' (2012), \arx{1211.0522}.
\bibitem{chrr} G. Chirco, H. M. Haggard, A. Riello and C. Rovelli, ``Spacetime thermodynamics without hidden degrees of freedom'', Phys. Rev. D 90, 044044 (2014), \arx{1401.5262}.
\bibitem{fhh} K. Farnsworth, K. Hinterbichler and O. Hul\'ik, ``Scale vs.\ Conformal Invariance at the IR Fixed Point of Quantum Gravity'', Phys. Rev. D 105, 066026 (2022), \arx{2110.10160}.
```

Texts 1 and 3 contain my own reading, the exact match with the scalar's trace. Only I have checked it.

## Claim 2: what the sources say

All opened on 29 December 2026. Authors, titles and journal details are from the papers and their arXiv pages.

**Bianchi, [1211.0522](https://arxiv.org/abs/1211.0522).** Warranted.

- **Has:** the vacuum of matter and gravitons is thermal beyond a Rindler horizon (eqs. 8 to 10). At first order in δρ, δS = 2πTr(Kδρ) (eq. 12). Raychaudhuri turns the energy flux into area (eq. 7 and footnote 2), so δS = δA/4G (eq. 16). It holds "even in the absence of matter fields".
- **Scope:** D = 4 and a small patch of a flat horizon, extended to black-hole and de Sitter horizons near the horizon. It's a letter, and its action is "schematically" written. There's no ball, fixed volume, second-order area of a wave or maximum. Its area is the late-time event horizon. The starting patch keeps its area, whereas G37 compares edges.
- **Caution:** Varadarajan, which G37 already cites, argues that Bianchi's match doesn't seem to extend to finite coherent states. Say "argued", not "showed".

**Chirco and others, [1401.5262](https://arxiv.org/abs/1401.5262).** Optional.

- **Has:** Jacobson's 1995 derivation split in two (section IV, eqs. 28 to 31), then Bianchi's result quoted and used (section V, eqs. 32 to 34).
- **Scope:** local flat horizons. The graviton area result is Bianchi's, credited as such. Their own part is how to read Jacobson's derivation, which G37 isn't about. If space is short, cite Bianchi alone.
- [quiet-principle](../../quiet-principle/README.md) is right that the pair join its steps 4 to 6. That's a reason to cite them there more than here.

**Erices, [Zenodo 25606173](https://zenodo.org/records/25606173), "Fixed volume by counting", eq. 4.** Warranted.

- **Has:** for a tiny ball with n space dimensions, δA/A at fixed ball volume is −G_uu l²/n(n+2). Fixing the diamond's volume adds −(n−1)R l²/2n(n+2)(n+3). For traceless matter R = 0, so the two rules agree.
- **Scope:** first order in curvature, tiny balls, any dimension. The coefficients come from one conformally flat metric and a symmetry argument, tested by Monte Carlo in d = 3 and 4. Balls of any size with uneven matter aren't covered.
- Our formula with a uniform source gives eq. 4 exactly, for every n ([small-checks.py](small-checks.py), part B).

**[gaps.md](../../most-entangled/checks/gaps.md).** Under "Gap 1: matter" it says the same steps give 8RδV_(D−1) − 4(D−1)δV_D in D dimensions, "so the traceless statement holds in every dimension". That's right, and it's the route above. It tested D = 4 only, and doesn't write out the right side.

## What I didn't do

- I didn't search for earlier work on the any-size statement in every D. Don't call it new.
- I didn't re-referee Theorem 1 of G37, or look at Λ ≠ 0 for claim 1.
- D > 4 gravitons other than tensor waves are still untested, by anyone here.
