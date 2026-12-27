# Referee report 3: the exact rate with volume weights (Proposition B4)

27 December 2026. A fresh AI referee who took no part in the paper or its earlier reviews. No specialist has checked it.

**Version.** `noise.tex` with md5 `983c6c3e…`.

**Scope.** Proposition B4 and the "Smeared operators" paragraph in Appendix B7, two new bullets in Section 5 ("With volumes the rate is exact" and "Their run can't show that the growth is exponential"), the bracket after CONJECTURE in Section 5, item 2 of "What we add", and item 5 of "What this leaves open".

## Verdict in short

| Item | Verdict |
|---|---|
| Proposition B4, statement | CORRECT, once $g$ is written out for density $\rho$ |
| Proposition B4, proof | CORRECT. Two steps need a clause each. No counterexample found |
| $K_1$ formula | CORRECT |
| $s_1/\sqrt\varepsilon\to s_*$ | CORRECT. True without either of the two conditions the paper puts on it |
| The eight rates | CORRECT to all three figures, by a method written from scratch |
| The rate against direct simulation | AGREES at four values of ε, to 1% or better |
| "Their run can't show…" bullet | ONE FIX. The narrow-tube result needs its condition |
| "What we add", item 2 | FIX. The form of the rate is standard elsewhere and needs a credit |
| Section 5, last paragraph | FIX. It still says we don't have the exact rate |
| Email sentences | TRUE, but not yet fair. They need Kaneko's own number beside them |

## 1. Proposition B4, line by line

**Set-up.** Appendix B takes $\rho=1$, and Proposition B3 writes $g=w+w*w+\cdots$. B4 is for any $\rho$, where $g=w+\rho\,w*w+\cdots$. The proof uses the right one ("$g=w+\rho\,w*g$") but the statement never says so. **Fix 1.**

**The equation.** $\phi(x)$ depends only on the elements in one bounded interval, and $|\phi|\le A(1+A)^N$ with $A=\sup|w|$ and $N$ Poisson. So it is square-integrable and (chaos) applies. Adding an element leaves every volume alone. So the averaged difference is $\prod g(\zeta_i)$ if the $z$'s form a chain, and 0 if not. The $n!$ orderings cancel $1/n!$, which gives $\sum_n\rho^n(g^2)^{*(n+1)}$. Correct for every $x$, not only almost every $x$.
A second route gives the same series. Write $\phi^2$ as a sum over pairs of chains and cut it at the elements the two chains share.

**Measurable and bounded, no decay.** Enough. $\int|w|e^{-sx^0}d^Dx\le\sup|w|\int e^{-sx^0}d^Dx<\infty$ for $s>0$, because a slice of the cone at time $t$ has volume of order $t^{D-1}$. Measurability is used only for the integrals.

**$G$ is finite for large $s$.** Correct, but the step from $\int|w|e^{-sx^0}$ to "$|g|$ is at most exponential" is left out. Pick $s_0$ with $\rho\int|w|e^{-s_0x^0}<1$ and sum the series. Then $|g(x)|\le Ce^{s_0x^0}$. In the rest frame $x^0=\tau$, and the bound on $|g|$ depends only on $\tau$, so $|g|\le Ce^{s_0\tau}$. **Fix 2.**

**$s_1>0$.** Correct. $G(s)$ increases to $\int g^2d^Dx$ as $s\to0$ by monotone convergence. That is infinite for every $D\ge2$, because the hyperboloid of steps of one length has infinite volume, and it does in $D=2$ too.

**A jump at the abscissa of convergence.** I looked hardest here. $G$ can be infinite below some $s_c$ and jump to a value with $\rho G<1$. Then no $s$ solves $\rho G(s)=1$. The definition by an infimum covers it:
- for $s>s_1$, strict decrease gives $\rho G(s)<1$ strictly, which is all the upper bound uses;
- for $s<s_1$, $\rho G(s)>1$, perhaps infinite, and the cut-off at $x^0\le L$ brings it down to a finite $q>1$.

So the theorem holds, with $s_1=s_c$. This isn't an idle case. The Benincasa–Dowker operator in $D=4$ does it. Its averaged field grows at $\kappa=0.3756$. I find that $\int\hat r^2e^{-2\kappa x^0}$ converges, to about 21. So for $\varepsilon$ below about 0.047, $s_1=2\kappa$ exactly, and position noise doesn't change the late-time rate at all. (Numerical, by extrapolating a tail that falls like $\tau^{-1/2}$.) It would help to say "perhaps infinite" in the proof. **Fix 3.**

**Upper bound.** Correct. Cauchy–Schwarz puts $w^2$ and $g^2$ in separate factors, each with its own share of $e^{-sx^0}$. The integral of $w^2$ converges because $w$ is bounded. Then $(g^2)^{*m}e^{-sx^0}\le\sup(g^2e^{-sx^0})\,G^{m-1}$, and the geometric series has ratio $\rho G<1$.

**Lower bound and the local limit theorem.** Correct.
- The cut-off function, over $q$, is a bounded density with compact support. It is absolutely continuous, so its covariance is non-degenerate.
- It is symmetric under rotations (reflections in $D=2$), so its mean is $(a,\vec0)$ with $a>0$.
- For a bounded density the local limit theorem is uniform in the end point, for all $N\ge N_0$. The end point misses the mean by $\tau-Na\in[0,a)$, which is $O(1)$ against a width of order $\sqrt N$. So the bound $CN^{-D/2}$ holds for every large $\tau$, not only along a sequence.
- The exponential factors multiply along a chain, so $M\ge\rho^{-1}e^{s\tau}q^N\times CN^{-D/2}$.

**The $K_1$ formula.** With $d^4x=\tau^3\sinh^2\!\eta\,d\tau\,d\eta\,d\omega$ and $\int_0^\infty\sinh^2\!\eta\,e^{-z\cosh\eta}d\eta=K_1(z)/z$, correct. $\rho g^2=\varepsilon\hat r^2$ is right too.

**The limit $s_1/\sqrt\varepsilon\to s_*$.** The paper asks that $\hat r$ grows more slowly than any exponential and that $s_*$ is finite. Neither is needed. Put $P(s)=4\pi\int_0^\infty\tau\,(s\tau)K_1(s\tau)\,\hat r^2d\tau$. Because $zK_1(z)$ increases to 1 as $z$ falls to 0, $P(s)$ increases to $s_*^2$, finite or not. At $s=c\sqrt\varepsilon$, $\varepsilon\int\hat r^2e^{-sx^0}d^4x=P(c\sqrt\varepsilon)/c^2\to s_*^2/c^2$. For $c<s_*$ that is above 1 in the end, so $s_1\ge c\sqrt\varepsilon$. For $c>s_*$ it is below 1, so $s_1\le c\sqrt\varepsilon$. Hence the limit is $s_*$ in every case. This makes the bracket in Section 5 ("With volumes in place of counts it's proved") true with no condition. **Fix 4.**

## 2. The numbers

**Coefficients.** From Kaneko's exact $a_k$, $b_k=a_k/F_0$ with $F_0=3\sum_ka_kH_k$. That gives $F_0=0.9925375$ (6 layers) and $1.1992137$ (8 layers). The three moments that must vanish do.

**Method.** I wrote new code and used a different route from the earlier check. $\hat r$ came from a numerical inverse transform of $F^2/(1-F)$ up to $\tau=40$, where $F$ is the transform of $\bar f$. Two contours agree to $2\times10^{-10}$. Then I found the root.

| ε | 6 layers | 8 layers |
|---|---|---|
| 0.01 | 0.11974 | 0.10039 |
| 0.03 | 0.19830 | 0.16786 |
| 0.1 | 0.33422 | 0.28661 |
| 0.3 | 0.52036 | 0.45194 |
| $s_*/2$ | 1.2593 | 1.0398 |

All eight match the paper.

**Direct simulation.** I also wrote a new program that sprinkles a $D=4$ diamond, applies the volume rule from a unit source at the bottom, and averages $\phi^2$ over elements at each proper time. I compared it with $M$ from the inverse transform of $G/(1-\rho G)$. Nothing was fitted.

| ε | Sprinklings | Largest τ compared | Simulated $M$ over exact $M$ | Slope of $\ln$ rms $+\frac34\ln\tau$ for $\tau>4$, 6 layers: simulated, exact | Same, 8 layers |
|---|---|---|---|---|---|
| 0.03 | 180 | 7.25 | 0.994 to 1.006 | 0.2272 ± 0.0012, 0.2274 | 0.1998 ± 0.0010, 0.1998 |
| 0.1 | 300 | 9.75 | 0.995 to 1.001 | 0.3407 ± 0.0005, 0.3408 | 0.2951 ± 0.0005, 0.2953 |
| 0.3 | 2,400 | 9.75 | 0.997 to 1.004 | 0.5227 ± 0.0003, 0.5224 | 0.4554 ± 0.0003, 0.4550 |
| 1 | 18,000 | 8.25 | 0.991 to 0.998 | 0.8114 ± 0.0006, 0.8124 | 0.7152 ± 0.0005, 0.7157 |

Single-bin errors are 0.2% to 0.8%. The equation for $M$ is confirmed. The slopes confirm the rate itself at the larger ε: 0.3342, 0.5204 and 0.8144 for 6 layers. At ε = 0.03 the runs stop too early to reach the late-time rate, but they follow the exact $M$. (The ¾ ln τ takes out the power of τ that comes with the exponential.)

**"Rates fitted over a short run are lower."** True for a unit source. Over 2.5 to 11.25, about the span of Kaneko's windows, a straight-line fit to the exact $\ln$ rms gives:

| ε | 6 layers | 8 layers |
|---|---|---|
| 0.01 | 0.043 | 0.035 |
| 0.03 | 0.109 | 0.087 |
| 0.1 | 0.230 | 0.188 |
| 0.3 | 0.408 | 0.342 |

These numbers are worth printing, since a reader will compare 0.334 with Kaneko's 0.12.

**Kaneko's own signal.** I ran Kaneko's starting layer, tube, median and windows with volume weights at ε = 0.1, for 48 sprinklings in 12 batches of four. The signal rate is 0.155 (6 layers) and 0.102 (8 layers), with a scatter of 0.05 and 0.06 between batches. Kaneko reports at most 0.12. For 8 layers that agrees. For 6 layers it's within one batch's scatter, though our average is a little higher. In the same runs single elements rise at 0.184 and 0.136 over all seven windows, and at 0.245 and 0.199 over the last four. So Kaneko's 0.12 and our 0.334 don't conflict.

## 3. The bullet on what their run can show

Checked against `kaneko-run.md`, and rerun on the published file.

- "An AI agent who hadn't seen our result": matches the record.
- Fixed, wider and narrower tubes, largest values dropped, whole region: matches.
- "A power of time fits nearly as well": fair for late times only. For proper time above 6 the exponential fits better (χ² of 68 against 107 for 6 layers, 87 against 116 for 8 layers). Above 7 the two are close (48 against 56, and 58 against 65). The variable is proper time from the bottom tip.
- "With very narrow tubes the rise is lost in one or two sprinklings": true **only if the last window is left out as well**. Over the last four windows single elements rise in all three sprinklings at every fixed radius from 0.3 to 1.5. Without the last window the rise is lost or reversed in one sprinkling at radius 0.8 (8 layers), in two at 0.5 and in one at 0.3. As printed, the sentence overstates the weakness. **Fix 6.**

## 4. Earlier work on this formula

**Verdict: we found no earlier example for causal sets, or for a sum over chains on a sprinkling. But the formula's shape is well known, and the paper should say so.**

What the closest papers have, from opening them:

| Paper | What it has | What it doesn't have |
|---|---|---|
| Foondun and Khoshnevisan, 0805.0557, Theorem 2.7 and Corollary 2.8(3) | For heat-type equations with white noise times $\lambda u$, the exact second-moment rate is $\Upsilon^{-1}(\lambda^{-2})$, with $\Upsilon^{-1}(t)=\sup\{\beta:\Upsilon(\beta)>t\}$. By their Lemma 3.1, $\Upsilon(\beta)$ is the Laplace transform of the squared kernel. **That is our formula for $s_1$ in another setting** | Poisson points, Lorentz symmetry. There growth can have a threshold |
| Caravenna, Sun and Zygouras, 1805.01465, eq. (3.5) | The second moment of a pinning model is $\sum_k(\sigma^2)^{k-1}\sum u(n_1)^2u(n_2-n_1)^2\cdots$. **That is our series for $M$, with their $u$ in place of $g$** | Spacetime, sprinklings, signed kernels |
| Balan and Ndongo, 1505.04167, proof of Theorem 1.1(c) (already cited) | Poisson-type noise in 1+1 dimensions: the same step from the isometry to a renewal equation with the squared Green function | An exact rate for general kernels |
| Balan and Song, 1704.02411 | Second-moment rates for wave equations through Laplace transforms | Poisson noise |
| Comets and Cosco, 1805.10899 | Survey of polymers among Poisson points | I found no second-moment renewal equation in its text |
| Johnston, 0806.3083, Section 3.3 (already cited) | Fluctuations of the chain sum, by simulation only | Any formula |
| Moradi, Yazdi and Zilhão, 2407.03395 | Variances of causal set quantities, mostly the action | Chain sums or propagators (text search) |
| Bacry and Muzy, 1401.0903 | Covariances of linear Hawkes processes through a resolvent | A renewal equation with the squared resolvent (text search) |

What's ours, as far as we can tell: the use for sprinklings, the fact that $s_1>0$ always, because of the boosts, and the numbers for Kaneko's operators.

**Searched on 27 December 2026.**
- *arXiv listing search*, on abstracts: "causal set" with fluctuations and propagator, variance, Green function, second moment, sprinkling and noise, instability; "second moment" with renewal equation and Poisson, random connection model, Hawkes, directed polymer and Poisson, number of increasing; wave equation with Poisson and Lyapunov exponent; Lévy with wave equation and intermittency; discrete spacetime with multiple scattering. Most of the ones outside causal sets returned nothing, so they are weak evidence.
- *Zenodo and INSPIRE*: "causal set" with variance, noise or fluctuations and propagator, Green function or d'Alembertian; with "second moment"; with renewal; and sprinkling with mean square and growth. Zenodo's 14 hits on the first were looked at by title only.
- *GitHub*: repositories on causal set propagators, fluctuations and d'Alembertians, by name. I also searched the notes of the ones already downloaded for this paper.
- *Web*: seven searches, on chain sums, directed polymers among Poisson points, increasing chains, wave equations with Lévy noise, Volterra equations with Poisson noise, Hawkes processes and random connection models, and causal set noise.
- *Not covered*: MathSciNet, and last-passage percolation beyond the search on increasing chains.

## 5. The two email sentences

> "If you use true volumes in place of counts, as in one of your comparisons, we also get the exact late-time rate for a unit source: 0.33 for K = 5 and 0.29 for K = 7 at ε = 0.1. For the count weights we only have a lower bound in the weak-noise limit."

**True, but not fair as they stand.** Three problems:
1. They don't say what grows at that rate. It's the root mean square over sprinklings.
2. Kaneko's paper gives at most 0.12 for this same comparison. Without a word on that, the sentences read as a correction. The two are different quantities over different times, and they don't conflict.
3. Kaneko's table has 0.29 for K = 7 at ε = 0.1 **with counts**. Our 0.29 is with volumes. The match is chance, and the reader could easily take one for the other.

Suggested wording:

> If you use true volumes in place of counts, as in one of your comparisons, we can work out how fast the root mean square over sprinklings grows at late times, for a unit source. At ε = 0.1 it's 0.33 for K = 5 and 0.29 for K = 7, per nonlocality length. That doesn't conflict with your 0.12 or less, which is for the median signal over a finite run. Fitted over about the same stretch of time as yours, our formula gives 0.23 and 0.19. (Our 0.29 matching your count-weight rate for K = 7 is a coincidence.) For count weights we only have a lower bound, in the limit of weak noise.

## 6. Changes needed

**Fix 1. Say what $g$ is at density ρ.** In Proposition B4:
- Old: `\emph{Let $U$ be as in Proposition~B3, at any density $\rho$. Let $G(s)=`
- New: `\emph{Let $U$ be as in Proposition~B3, at any density $\rho$, so that $g=w+\rho\,w*w+\rho^2\,w*w*w+\cdots$. Let $G(s)=`

**Fix 2. Fill in one step.**
- Old: `So $|g|$ is at most exponential in $\tau$, and $G$ is finite for large $s$ and tends to 0.`
- New: `Choose $s_0$ so that $\rho\int|w|e^{-s_0x^0}d^Dx<1$. Summing the series gives $|g|\le Ce^{s_0\tau}$. So $G$ is finite for large $s$ and tends to 0.`

**Fix 3. Cover the infinite case in words.**
- Old: `Let $0<s<s_1$, so that $\rho\,G(s)>1$. Restrict`
- New: `Let $0<s<s_1$, so that $\rho\,G(s)>1$, and it may be infinite. Restrict`

**Fix 4. Drop two conditions that aren't needed.**
- Old: `If $s_*$ is finite too, $zK_1(z)\le1$ and $zK_1(z)\to1$ as $z\to0$ give $s_1/\sqrt\eps\to s_*$ as $\eps\to0$.`
- New: `In every case $s_1/\sqrt\eps\to s_*$ as $\eps\to0$. To see this, put $s=c\sqrt\eps$. The left side is $c^{-2}\,4\pi\int_0^\infty\tau\,zK_1(z)\,\hat r^2d\tau$ with $z=s\tau$. As $z$ falls to 0, $zK_1(z)$ rises to 1, so the left side rises to $s_*^2/c^2$. That's above 1 if $c<s_*$ and below 1 if $c>s_*$.`

**Fix 5. Credit the form of the rate.** In "Neighbours in other fields":
- Old: `Their argument is the renewal equation we use in Appendix~A.`
- New: `Their argument is the renewal equation we use in Appendix~A and in Proposition~B4. The form of the exact rate in Proposition~B4 is standard too. Foondun and Khoshnevisan~\cite{fk} found the same one, from the Laplace transform of the squared kernel, for heat equations with white noise. The same sum over squares gives the second moment in models of polymers~\cite{csz}. What we add there is the use for sprinklings, and that the rate is never zero.`
- New entries: `\bibitem{fk} M. Foondun and D. Khoshnevisan, \emph{Intermittence and nonlinear parabolic stochastic partial differential equations}, Electron. J. Probab. \textbf{14}, 548 (2009). \arx{0805.0557}, Corollary 2.8.` and `\bibitem{csz} F. Caravenna, R. Sun and N. Zygouras, \emph{The Dickman subordinator, renewal theorems, and disordered systems}, Electron. J. Probab. \textbf{24}, 1 (2019). \arx{1805.01465}, eq. (3.5).`

**Fix 6. Give the narrow-tube result its condition.**
- Old: `But a power of time fits nearly as well as an exponential, and with very narrow tubes the rise is lost in one or two sprinklings.`
- New: `But at late times a power of proper time fits nearly as well as an exponential. And with very narrow tubes, if the last window is left out too, the rise is lost in one or two sprinklings.`

**Fix 7. Section 5's last paragraph is out of date.**
- Old: `We don't have their other quantities: the exact rate at a given $\eps$, or how it depends on the size of the region.`
- New: `We don't have their other quantities: the exact rate at a given $\eps$ when the weights use counts, or how it depends on the size of the region.`

**Fix 8. Put Kaneko's volume rate beside ours.** In "With volumes the rate is exact":
- Old: `These are late-time rates for a unit source. Rates fitted over a short run are lower. `
- New: `These are late-time rates for a unit source. Rates fitted over a short run are lower: from $\tau=2.5$ to 11.25 at $\eps=0.1$, the exact root mean square gives 0.23 and 0.19. Kaneko's signal, over a finite run, gave at most 0.12 there with volumes.`

**Fix 9. "How it was checked", first item.** Proposition B4 came after the check described there.
- Old: `A further agent checked the changes made after that, including the new proof in Appendix~B7, and found no error in the mathematics.`
- New: `A further agent checked the changes made after that, including Proposition~B3, and found no error in the mathematics. Proposition~B4 was added later. Another fresh agent found no error in it, and its own simulation matched the formula for $\E\,\phi^2$ within about 1\%.`

**Smaller, and optional**
- "What we add", item 2. Old: `and the exact rate when true volumes replace counts (Proposition~B4)`. New: `and the exact rate, in mean square, when true volumes replace counts (Proposition~B4)`.
- `README.md`, "Limits to know about". Old: `The square-root law for weak noise is proved only as a lower bound, in the limit.` New: `The square-root law for weak noise is proved only as a lower bound, in the limit, when the weights use counts. With true volumes it's exact.`

**No change needed** to the bracket after CONJECTURE, or to item 5 of "What this leaves open". Both are right.

If Fix 4 or Fix 5 goes in with different words, a fresh agent should check them. Nobody but me has checked the argument in Fix 4.
