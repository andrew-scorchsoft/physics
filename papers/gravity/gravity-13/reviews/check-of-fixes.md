# Check of the fixes: did the changes work, and is the new part right?

27 December 2026. A fresh AI referee who took no part in the paper or its first reviews. No specialist has checked it.

**Version.** `noise.tex` with md5 `a588b1fd…`. The PDF in the folder is exactly what that file builds.

## Verdict in short

**The new mathematics is right.** I tried to break Proposition B3, the new text on potentials that bind, the new range of δ, and the reworded Theorems 2, 7 and 8 and Corollary 3. I found no error and no counterexample.

Nearly every change asked for was made, and made correctly. One was done wrongly: the sentence in Section 8 on separate programs. One tiny one was skipped, and two were declined for good reasons. Another sentence in Section 8, on opening every source, became untrue when later references went in. A few other sentences need a small fix. They're listed at the end, with old and new text. None of them touches a theorem.

## 1. Was each requested change made?

### Referee 1

| Request | Verdict |
|---|---|
| 1. Theorem 2, "isn't identically zero" | DONE |
| 2. Corollary 3, three repairs | DONE |
| 3. M bounds both U and k | DONE |
| 4. Summary, point 1 | DONE |
| 5. Summary, point 2, small m²/ρ | DONE |
| 6. Summary, point 3 | DONE, in different words that also meet referee 2's point |
| 7. Order of the sentences on Johnston and Boguñá–Krioukov | DONE |
| 8. 12.9 to 12.6 | DONE |
| 9. 4.7 to about 4.6 | DONE |
| 10. Kaneko's roughly linear rate | DONE |
| 11. Volume rates, and the claim about position noise | DONE. The proof is now written out as Proposition B3. The sentence that uses it should say "in mean square" (fix 3) |
| Small wording points: weak noise, m𝓁 small, "one point", "can only stay small", "What we add", "main step", D = 2 directions, E > max(1, β), odd K, the Minkowski product, the star | DONE, all of them |
| Rename the letters used twice (M, K, λ) | DECLINED. Reasonable: referee 1 said it misleads nobody for long |

### Referee 2

| Request | Verdict |
|---|---|
| Theorem 6(b), range of δ | DONE |
| Theorem 6(b), only large τ matters | DONE |
| Theorem 6(b), optional weaker condition | DECLINED. Reasonable: it would be a new proof that nobody has refereed |
| Theorem 7, say what U is | DONE |
| Theorem 7, λ = 1/f(0) is undefined | DONE |
| Theorem 8, factor ρ | DONE |
| Theorem 8, limit the sentence after it | DONE |
| Potentials that bind, Section 7 and Appendix E | DONE. The arithmetic is right (section 2 below) |
| "About 0.61" to √6/4 | DONE. I solved for the pole again and got 0.6471, 0.6264 and 0.6134 at m𝓁 = 0.2, 0.1 and 0.02. The limit 0.6124 fits |
| Overclaims 1 to 9, 11 and 12 | DONE |
| Overclaim 10, separate programs | **DONE BUT WRONG.** The new sentence says that the programs agree "on the numbers within their errors". Table 1 gives no errors, and its caption claims only the same pattern (fix 2) |
| Confined; ball of one metre; non-increasing; n! orderings; 0 and x as stops; \|u\|; size at τ = 0; F renamed; H² and P² | DONE |
| β renamed in Appendix D | DONE |
| "Unit Jacobian" in D2 | NOT DONE. It's a change of variables any reader will see, so leaving it out is fine |

### Source check

| Request | Verdict |
|---|---|
| Fixes 1 to 17 | DONE, all of them, including the README and the bibliography details |
| Rates for volume weights in the other windows | DONE |
| Citation for "agree with ordinary wave equations" | DONE |
| Sentence on noise from one application of an operator | DONE, with two of the three papers. "For example" covers the third |
| Dalang and Mueller; Benincasa and Dowker | DONE |

**One side effect.** Section 8 says that an agent "opened every source in the list, except the one marked". That was true of the old list. Benincasa and Dowker was added afterwards, and the source check says it wasn't opened. The two papers by Boguñá and Krioukov were quoted from other agents' searches. I've now opened the arXiv PDF of Benincasa and Dowker and checked its journal details against Crossref. I've also opened the arXiv or Zenodo pages, but not the full papers, of both Boguñá–Krioukov papers and Agnese. All four say what the paper says they do, and the titles are right. Fix 1 mends the sentence.

## 2. The new mathematics

### Proposition B3 (weights that depend on the true volume): CORRECT

- **The mean square is finite.** |φ| ≤ M(1+M)^N with N Poisson, as in Theorem 2, so formula (3) applies.
- **The averages factorise exactly.** φ is a sum over chains, and each chain's product isn't random. The n-fold difference keeps only the chains through every z. Their average is the product of g over the steps. If the z's aren't a chain, it's zero.
- **g exists and is measurable.** On a bounded interval the k-fold term is at most M^k times a power of the volume divided by factorials, so the series converges uniformly there. g is a bounded measurable function of τ on bounded sets.
- **g isn't zero almost everywhere.** If it were, w = g − g∗w would be too.
- **The set of steps.** The set {|g| ≥ κ} has positive measure for some κ > 0 and some range [α, β]. The condition depends only on proper time, so the cones keep their mirror symmetry and their rotation about ê. For each τ in the range, the hyperboloid piece grows without limit, uniformly in τ. So W tends to infinity.
- **Local limit theorem.** χ₊∗χ₋ is continuous, with compact support, and isn't zero. Divided by W², it's a density of at most 1/W with a full-rank covariance and mean (m₀, 0). So its N-fold convolution is at least CN^(−D/2) at every point a bounded distance from the mean. That gives a bound for *all* large τ, although w is only measurable.
- **Powers.** 2N steps give κ^(4N)W^(2N) = (κ²W)^(2N). Right.

Two points of wording. "Not zero almost everywhere" has two readings, which is why referee 1 had it removed from Corollary 3 (fix 4). And "the steps in B3", inside the proof of *Proposition* B3, sends the reader to the wrong place (fix 5).

**The proposition covers a unit source.** Kaneko's starting layer isn't one. The paper says so for counts, and fix 3 carries it over to volumes.

### Potentials that bind (Appendix E): CORRECT

- **Formula for w(r).** With s = t² − r², dt = ds / (2r√(1+s/r²)). The constants combine to √(ρ/6), and the exponent to πρs²/48. Right.
- **It increases**, because (1+s/r²)^(−1/2) does. Its limit is √2, which agrees with the bound on S in Section 7.
- **w(2𝓁) = 1.16351**, by two different integrals. To three decimals that rounds to 1.164, not 1.163. The proof isn't affected, because 1.163 is a lower bound and that's the way it's used. "At least 1.163" would be exact.
- **The binding step.** For an eigenvalue −k² ≤ 0, the Green function is e^(−kr)/4πr ≤ 1/4πr. For bounded P, ψ is bounded, so taking the largest |ψ| on both sides gives sup ∫|P|/4π|x−y| ≥ 1.
- **The split.** Inside r < 2𝓁 the integral is at most p₀∫₀^(2𝓁) r dr = 2p₀𝓁². Outside, w ≥ w(2𝓁). So S ≥ w(2𝓁)(1 − 2p₀𝓁²).
- **0.07.** The bound passes 1 at p₀𝓁² = 0.0703. At 0.07 the product is 1.0006, or 1.0002 with 1.163. So it's true, with almost nothing to spare. Splitting at 2𝓁 is close to the best choice.
- **"A very narrow, very deep well can bind with S < 1."** True. For wells that just bind, of radius 0.01, 0.1, 0.5, 1 and 2 𝓁, I get S at the centre = 0.012, 0.12, 0.49, 0.81 and 1.18.

"Binds" is defined only in the appendix. The link kernel describes a *massless* field, so a bound state of −∇²+P means that the averaged field itself grows. It isn't a stable atom. A physicist will ask, so Section 7 should say what it means (fix 6).

### Appendix D, the range of δ and the new letters: CORRECT

- The ring needs (1+δ)/2 < 1−2δ, which is δ < 1/5. The new range, δ < 1/10, is safe. The statements |B| < 1, |uwt| > 1+δ and the radius (1+2δ)R/|u| all hold.
- β is gone from Appendix D. v₀ is the volume in all five places, and B_j, B(w,t) are used consistently. In Appendix B, β is still a proper time, and nothing there was renamed by mistake.
- v₀ is chosen first, then E, and W still grows with v₀ fixed. The order of choices is right.
- The new last sentence is right. By the reversed triangle inequality, τ is at least (n+1) times the shortest step.
- B is also a constant in (9) and an operator in Section 2. No reader will be misled.

### The reworded statements

| Statement | What I tried | Result |
|---|---|---|
| Theorem 2 | U = 0; weights with zero average; averages that vanish at some τ; D = 2 | Holds. The first two are excluded, the third is allowed |
| Corollary 3 | Sources that change sign; past-pointing n̂; sources whose average field is zero somewhere | Holds. If the average field were zero almost everywhere, so would J be |
| Theorem 7 | f(0) = 0; f that never takes one value; λ = 1/f(0); polynomials | Holds. In the exceptional case F is entire, so the rule is quiet by Theorem 6(a) |
| Theorem 8 | The factor ρ; D = 2; other sheets | Holds. Each matrix product brings one ρ, so the transform is F(ρ × average)/ρ |

## 3. The whole paper, read twice

### Plain statements that must be there

| Statement | Where | Verdict |
|---|---|---|
| Flat space only | Status box, Section 8 | Plain |
| Classical field | Status box, Section 8 | Plain |
| Mean square, not a typical value | Status box, Section 4 | Plain |
| √ε law: a lower bound, in the limit, not tested by simulation | Theorem 4 and "Limits" | Plain |
| No claim that laboratory forces are safe | Section 7, in bold | Plain |
| AI did the work, no specialist has checked it | Status box, Section 8, README | Plain |

### Proofs, priority words and cross-references

- Every claim labelled PROVED has a proof in the paper: Theorem 1 (A), Theorem 2 (B1 to B5), Corollary 3 (B6), Proposition B3 (B7), Theorem 4 (C), Proposition 5, Theorems 7 and 8 (in the text), Theorem 6 (D) and Theorem 9 (E).
- "First", "new" and "novel" are never used to claim priority. The paper says "we found no earlier example", with where and when.
- The cross-references are right, with one exception. Section 1 twice points at "Section 3" for the renewal equation, which is in Appendix A (fix 7).

### As a causal set physicist

- **Kaneko's onset is never given.** Kaneko puts it at ε of about 0.03 to 0.05. The paper says "there is no onset", so it should quote theirs (fix 8).
- **One of our own results is left out.** `a.out` also has single elements in the smaller region at ε = 0.03. With counts they rise (+0.053 and +0.017, in 23 and 17 of 24 sprinklings). With volumes they rise for 6 layers (+0.014) but *fall* for 8 layers (−0.017, in 18 of 24). The bullet above it says that single elements rise with volumes "in all three sprinklings" of Kaneko's run. A fair account gives both (fix 9). It doesn't threaten the theorem, which is about late times.
- **Binding** needs its definition (fix 6).
- The treatment of Gupta, Kaneko, Sorkin, Johnston and the others is fair. I checked the Gupta quotations against the report, and the Kaneko quotations against the LaTeX source. All are right.

### As a curious non-specialist

- The opening paragraph works. "Compact source" in point 1 isn't explained. "A source of limited size and duration" would do (optional).
- Theorem numbers, names and tables are easy to follow. The figure is clear.
- The author is "Andrew Ward" in the paper and "Andrew Lee Ward" in the README. Pick one (optional).

### Section 8, "How it was checked"

- "They found no gap in a proof, and one false remark" is slightly generous. Referee 2 also found that the proof of Theorem 6(b) used a range for δ that was too wide (fix 1).
- The `%FINAL` marker is still in the source, and the sentence about this check is still missing (fix 1).

### Typography

I built the PDF with no warnings, no overfull lines and no undefined references, and looked at all 22 pages at reduced size. Nothing is broken.

### Small points outside the paper

- **README, "What to try to break".** As worded, both challenges have trivial answers. U = 0 stays bounded, and a series with zero radius isn't covered (fix 10).
- **`final-checks/kaneko-definitions/README.md`** still contains the placeholder `@@ROWS@@`, and `d0.out`, `e0.out` and `e1.out` are empty. Those runs were still going when I looked. Fill or remove them before publishing.

### Something that could be added later, not now

With volume weights the mean square can be worked out exactly. It's the sum of ρⁿ times the (n+1)-fold convolutions of g², so its rate σ solves ρ∫g²e^(−σt)d^Dx = 1. For smeared weights, σ/2 tends to ½s∗√ε at weak noise. So for volumes the square-root law looks exact, not just a lower bound. My numbers for the rate of the root mean square (NUMERICAL, integral cut at τ = 7):

| ε | 6 layers, exact equation | 8 layers | less 0.75/τ at τ ≈ 8.75 | our runs with volumes, last four windows |
|---|---|---|---|---|
| 0.1 | 0.334 | 0.287 | 0.25, 0.20 | +0.232, +0.183 |
| 0.3 | 0.520 | 0.452 | 0.43, 0.37 | +0.435, +0.361 |

The correction 0.75/τ is my estimate for the power of τ that goes with the exponential in D = 4. The agreement is encouraging. But I only sketched the argument, the starting layer isn't a point source, and nobody has checked this. It needs its own referee before it goes in the paper.

## 4. The bullet "We get the same signal from our own program"

**Every number is right.**

| ε, n_k | Layers | Our output | Paper | Kaneko's table | Paper quotes |
|---|---|---|---|---|---|
| 0.1, 3000 | 6 | +0.372, scatter 0.035 | +0.37 ± 0.04 | +0.38 | +0.38 |
| 0.1, 3000 | 8 | +0.254, scatter 0.054 | +0.25 ± 0.05 | +0.29 | +0.29 |
| 0.3, 3000 | 6 | +0.964, scatter 0.072 | +0.96 ± 0.07 | +0.91 | +0.91 |
| 0.3, 3000 | 8 | +0.816, scatter 0.059 | +0.82 ± 0.06 | +0.78 | +0.78 |
| 0.03, 1000 | 6 | −0.166, scatter 0.032 | −0.17 ± 0.03 | −0.24 | −0.24 |
| 0.03, 1000 | 8 | −0.181, scatter 0.072 | −0.18 ± 0.07 | −0.30 | −0.30 |

- "Three or four batches of Kaneko's size" is right: 3 of 8, 4 of 4 and 4 of 6 sprinklings. Those are the sizes in Kaneko's run scripts.
- "About two errors higher" is fair: 2.3 and 1.7.
- `rerun.py` uses the same tube, time bins, medians, windows and fit as Kaneko's `retard_analyze2.py`. I read both and ran neither.
- The heading is true for ε = 0.1 and 0.3. At ε = 0.03 the sign agrees and the size is a little off, and the text says so.

## 5. The draft email to Kaneko

I checked every sentence against the paper and the LaTeX source of Kaneko's paper. **Nothing in it is false about their data. One sentence contradicts our own paper, and the link doesn't work yet.** It's respectful. At about 270 words it could lose a third.

| Sentence | True? | Fair, and worth their time? |
|---|---|---|
| Subject line | Yes | Good. It says exactly what and where |
| "I think there's a partial answer to open problem 4 … and your own published run already hints at it." | Yes. Problem 4 in Section 7 is the right one | Fair. "Already hints at it" could sound like "you missed this". "There's a hint of it in your published run" is kinder |
| "In data/win/… take the rms of single elements in your central tube, instead of the median signal." | Yes. The file and the path exist | Good. They can check it in minutes |
| "Over your last four windows it rises in all three sprinklings, for both K = 5 and K = 7, by 0.07 to 0.15 per 𝓁_k." | Yes: 0.065 to 0.153 | These are rates, so say "at rates of". They call the unit the nonlocality scale. It's the unit of their Table 8 |
| "Your median signal falls, and I get your −0.08 and −0.12 from the same file." | Yes | Good. It shows we did their calculation first |
| "The rise is smaller if you leave out the last window, and close to zero for K = 7 over all seven." | Yes | Good. Keep it |
| "We think the reason is that the random weights are enough on their own." | Yes, as an opinion | Better placed after the proof, in their own words: "amplification by the random weights" |
| "We have a proof that, for a point source or a compact source in flat space, the mean square over sprinklings grows exponentially at every ε, even when the averaged operator is stable." | Yes (Theorem 2 and Corollary 3) | Add "in the end". Their runs fall at weak noise |
| "So in the mean square there would be no onset." | Yes | Fair, once it's clear that their onset is for a different quantity |
| "It doesn't give the rate … or how it depends on region size, and it doesn't cover a starting layer exactly like yours." | Yes | Good. Keep it |
| The link, "Section 5 is about your runs, and Theorem 2 is the proof" | **Not yet.** The folder isn't on `main`, so the link fails today. The proof is in Appendix B | Merge first, then open the link and check it |
| "I'm not a physicist. AI did the work, including the checking, and no specialist has looked at it." | Yes | Good and plain. "I should be plain about what this is" can go |
| "Your paper is credited as the source of the effect and the question." | **Not quite.** Our paper also credits Gupta, a week earlier | Say "Your paper is credited for the simulations and the question", or cut it |
| "Have we read your signal and your open problem correctly?" | — | A good question, easy to answer |

It should also say that nothing in Kaneko's results is wrong. A shorter version, with every fact checked:

> Subject: Your open problem 4: single elements grow in your ε = 0.03 run
>
> Dear Shigeo Kaneko,
>
> Open problem 4 in your causal set d'Alembertian paper (zenodo.23091783) asks what drives the growth on sprinkled causal sets. I think we have part of the answer, and there's a hint of it in your published run.
>
> In data/win/retard_3000_0.03_16.npz, I get your −0.08 and −0.12 for the median signal. But take the rms of single elements in the same tube. Over the last four windows it rises in all three sprinklings, for K = 5 and K = 7, at rates of 0.07 to 0.15. The rise is smaller without the last window, and close to zero for K = 7 over all seven.
>
> We have a proof that, for a compact source in flat space, the mean square over sprinklings grows exponentially in the end at every ε, even when the averaged operator is stable. So amplification by the random weights is enough on its own. This doesn't contradict your results, which are for a different quantity. It doesn't give the rate at a given ε or how it depends on region size, and it doesn't cover a starting layer exactly like yours.
>
> Paper: [link] (Section 5 is about your runs, and the proof is in Appendix B.)
>
> I'm not a physicist. AI did the work, including the checking, and no specialist has looked at it.
>
> Have we read your signal and your open problem correctly?
>
> Best wishes,
> Andrew Ward

## 6. Further changes needed

"Needed" means a sentence is wrong, ambiguous or incomplete as it stands. Old and new text are in LaTeX.

**1. Section 8, "Proofs" and "Earlier work" (needed).**
- Old: `They found no gap in a proof, and one false remark, about potentials that bind. They also asked for missing conditions and more careful wording. %FINAL`
- New: `They found no error in a theorem. They found one constant with too wide a range, in the proof of Theorem~6(b), and one false remark, about potentials that bind. They also asked for missing conditions and more careful wording. A further agent checked the changes made after that, including the new proof in Appendix~B7, and found no error in the mathematics.`
- Old: `A third opened every source in the list, except the one marked, and asked for 17 corrections.`
- New: `A third opened every source then in the list, except the one marked, and asked for 17 corrections. Sources added after that were checked by other agents, some of them from the abstract only.`

**2. Section 8, "Simulations" (needed).**
- Old: `AI agents wrote separate programs for Table~1 and for the binding well. They agree on the pattern, and on the numbers within their errors where both were run.`
- New: `AI agents wrote separate programs for Table~1 and for the binding well. For Table~1 they agree on the pattern. For the well they agree on the numbers within their errors, where both were run.`

**3. Section 5, volumes (needed).**
- Old: `But position noise is enough on its own in the end. \lab{PROVED}`
- New: `But for a unit source, position noise is enough on its own to make the mean square grow in the end. \lab{PROVED}`

**4. Proposition B3 (needed).**
- Old: `and $w$ is bounded, measurable and not zero almost everywhere.`
- New: `and $w$ is bounded, measurable and non-zero on a set of positive measure.`
- Old: `Since $w=g-g*w$, $g$ isn't zero almost everywhere. So for some`
- New: `If $g$ were zero almost everywhere, so would be $w=g-g*w$. So for some`

**5. Proof of Proposition B3 (needed).**
- Old: `Let $C_\pm$ be the steps in B3 whose proper time lies in that set.`
- New: `Let $C_\pm$ be the steps defined under ``Boosting neighbours apart'' above, but only those whose proper time lies in that set.`

**6. Section 7, what "binds" means (needed).**
- Old: `Any potential that binds has $S>1$, as long as it's nowhere stronger than $0.07/\ell^2$ (Appendix~E).`
- New: `Any potential that binds, in the sense that $-\nabla^2+P$ has a bound state, has $S>1$, as long as it's nowhere stronger than $0.07/\ell^2$ (Appendix~E).`

**7. Section 1, two pointers (needed).**
- Old: `Their argument is the renewal equation we use in Section~3.`
- New: `Their argument is the renewal equation we use in Appendix~A.`
- Old: `and the algebra of Section~3 with weight $+1$ at each step gives their rate.`
- New: `and the algebra of Appendix~A with weight $+1$ at each step gives their rate.`

**8. Section 5, Kaneko's onset (needed for fairness).**
- Old: `the signal grew when $\eps\ge0.1$ and fell when $\eps\le0.03$.`
- New: `the signal grew when $\eps\ge0.1$ and fell when $\eps\le0.03$, with an onset at about 0.03 to 0.05.`

**9. Section 5, our own single elements (needed for fairness).** Add before the final `\lab{NUMERICAL}` of the bullet "We get the same signal from our own program":
- New: `In that smaller region, over the last four windows, single elements rise on average with counts, at $+0.05$ and $+0.02$. With volumes they rise at $+0.01$ for 6 layers and fall at $-0.02$ for 8.`

**10. README, "What to try to break" (needed).**
- Old: `Find a rule in the class whose mean square stays bounded.`
- New: `Find a rule in the class, with an average that isn't zero everywhere, whose mean square stays bounded.`
- Old: `Find a power series with a finite radius of convergence whose noise doesn't grow.`
- New: `Find a power series with a finite, non-zero radius of convergence whose noise doesn't grow.`

**11. Appendix E (optional).**
- Old: `and $w(2\ell)=1.163$ by numerical integration.`
- New: `and $w(2\ell)=1.1635$ by numerical integration.`
- Old: `So $S\ge1.163\,(1-2p_0\ell^2)$`
- New: `So $S\ge1.1635\,(1-2p_0\ell^2)$`

## 7. What I didn't check

- The parts of Appendices A to E that didn't change, beyond reading them. The two earlier referees covered those.
- Table 1, the figure's simulation points and the well simulations. I read the output files for the figure and the well, but didn't rerun anything.
- The runs at ε = 0.03, n_k = 3000 and at ε = 0.01, which hadn't finished.
- The full text of Agnese and of the two Boguñá–Krioukov papers, and any version of Dalang and Mueller.
- Whether someone else already has these results. I ran no new search, including for Proposition B3.

## Added by the author after this check

All the changes asked for in section 6 were made. Then three simulations finished, so one bullet was added to Section 5, "Single elements rise in our own runs too, but not at the weakest noise". Its numbers come from `a.out`, `d0.out`, `e0.out` and `e1.out` in `explorations/named-problems/final-checks/kaneko-definitions`. Section 5's title was shortened too. No referee has read that bullet.
