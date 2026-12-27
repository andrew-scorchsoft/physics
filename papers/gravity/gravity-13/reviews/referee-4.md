# Referee report 4: the late corrections

27 December 2026. A fresh AI referee who took no part in the paper or its earlier reviews. No specialist has checked it.

**Version.** `noise.tex` with md5 `d1dc3646…`, compared with the version before the corrections (commit `853bbea`).

**Scope.** Only what changed: the angle bound in Appendix C3, the last step of Appendix D4, variance in place of mean square in Theorem 2 and Corollary 3, the remarks on $(-1)^n$ and on the variance of $K$, and the comparison with Kaneko's run in Section 5. I didn't referee the rest of the paper again. I read the parts of Appendices A to D that the changes rest on.

## Verdict in short

**The corrected mathematics is right.** I tried to break each step and found no error and no counterexample. The new wording about Kaneko's run in Section 5 is accurate but leaves out something the reader needs. That should be fixed.

| Item | Verdict |
|---|---|
| C3, old angle bound | FALSE for every obtuse angle |
| C3, new angle bound | CORRECT. δ → 0 follows, and Theorem 4 stands |
| D4, old argument | Right but terse. Not an error |
| D4, new argument | CORRECT for every δ in (0, 1/10). One sentence could be clearer |
| Theorem 2, variance | CORRECT |
| Corollary 3, variance | CORRECT, including sources that act on added elements |
| $(-1)^n$ example | CORRECT |
| Variance of $K$ | CORRECT for small $m\ell$, away from zeros of $J_1$ |
| Kaneko's smeared count weights | In the class of Theorem 2 for every 0 < ε ≤ 1 |
| Section 5, signal over the last four windows | NUMBERS RIGHT, ACCOUNT INCOMPLETE. Fix |
| Section 5, "because of what the signal is" | Out of date. Fix |

## 1. Appendix C3

For steps with energies $a,b$ and spatial parts $p,q$ at angle χ, the product is $ab-|p||q|\cos\chi$, with $|p|<a$ and $|q|<b$.

- **Old bound**, $ab(1-\cos\chi)$. If cos χ < 0, the product is $ab+|p||q||\cos\chi|$, which is less than $ab(1+|\cos\chi|)$. So the bound fails for every obtuse angle. In a million random pairs it failed in all the obtuse cases and none of the acute ones.
- **New bound**, $ab[1-\max(0,\cos\chi)]$. True in both cases. No failures in the same million pairs.
- **δ → 0.** The bracket is zero only at χ = 0, which has probability zero, and its law doesn't change with σ. Each energy is about $w/\sigma$, with $w$ drawn from a density that has no weight at 0. So the product passes any fixed Ω with probability tending to 1. The cut-off Λ = σ⁻² doesn't matter, since σΛ → ∞. Sampling with a flat $\hat r$ gave δ falling from 0.27 to 0.00004 at Ω = 100, as σ went from 0.1 to 0.001.
- **The rest of Theorem 4.** The other steps use an angle of at least 120°, or of at least 15°. Neither used the false bound, and both hold as written. The requirement $s>0$ is needed, because σ = s√ε must be positive.

So the theorem was never wrong, but one line of its proof was. The earlier referees missed it.

## 2. Appendix D4

Put $z=uw/R$ and $T(z)=s(w)/R$. I checked every constant over the whole range 0 < δ < 1/10.

| Needed | Why it holds |
|---|---|
| The annulus lies where τ(w) is defined | that ring is (1+δ)/2 < \|z\| < 2, and (1+δ)/2 < 0.55 < 0.65, while 1+2δ < 1.2 |
| T(z) − z is below δ/4 there | (near) gives $T(z)-z=z\big[\frac{1+\epsilon_1}{1-\epsilon_2}-1\big]$, and both ε's are as small as we like, uniformly for \|w\| ≤ 3R/\|u\| |
| Same winding number on the inner circle | \|z−ξ\| > 0.70 − 0.65 = 0.05, and δ/4 < 0.025 |
| Same winding number on the outer circle | \|z−ξ\| > (1+2δ) − (1+δ) = δ > δ/4 |
| One simple preimage | z − ξ winds once on the outer circle and not at all on the inner one |
| Agreement with the transfer relation near \|ξ\| = 0.72 | the preimage has \|z\| within 0.025 of 0.72, and the relation holds for (1+δ)/2 < \|z\| < 1−2δ, where 1−2δ > 0.8 |
| The right side reaches \|z\| = 1+2δ | A is analytic for \|z\| < 1/(1−2δ), which is more than 1+2δ |

The right side of the transfer relation, composed with this inverse, is analytic on 0.70 < |ξ| < 1+δ. It equals F(Rξ) near |ξ| = 0.72, so it does on the whole ring inside the circle of convergence, which is connected. So F continues past radius R. That is the contradiction claimed.

The inverse can be analytic without $c$ being non-zero. (It is non-zero, because the zero is simple.)

I also ran a model: $B=wt(1+at)+bw^2t^2+cw^3t$ with small complex $a,b,c$, and δ = 0.09. The transfer relation held to 10⁻¹⁴ for a pole, a square root and a gap series cut at 12 terms. All 40 random values of ξ in the ring had winding numbers 1 and 0.

**Was the old argument wrong?** No. A small derivative of T(z) − z does give one-to-one on an annulus, because two points in it can be joined by a path at most π/2 times as long as the distance between them. It didn't say that, or show that the image covers the ring. The new version is better.

## 3. Variance in Theorem 2 and Corollary 3

The sum over n ≥ 1 in the chaos formula is the variance exactly. The proof of Theorem 2 uses only n = 2N−1 ≥ 1. The powers match: $\big[\frac12(\kappa/2)^{2N}\big]^2W^{2N}=\frac14(\kappa^2W/4)^{2N}$. So the old proof already gave the variance.

In Corollary 3 the point $z_1$ is always added, so n ≥ 1 there too. An added element inside the source also feels the source. That is covered, because $\bar\phi(z_1)$ includes $J(z_1)$. The starting value κ′ and the energy $E_1$ depend on J, but the growth comes only from the later steps, so σ doesn't.

As a test I took D = 2, density 1, constant weight −0.6, and J = 1 on a small diamond. The terms with n ≥ 1 sum to a variance of 0.7357 at one point. Direct sampling of 3 million sprinklings gave 0.7358 ± 0.0013.

Propositions B3 and B4 still say "mean square". They're true as they stand, and the proof of B3 gives the variance too.

## 4. The two side remarks

- **$(-1)^n$.** One more element changes it by $-2(-1)^n$, whose average is $-2e^{-2\rho V}$. Summing the Poisson series agrees. The old text said that one more element "hardly changes" a count weight, which is false for this one. The proof never used that. It uses the averaged change, which is at most $M/\sqrt{\rho V}$.
- **Variance of K.** By Theorem 1(ii) it is $\frac14\sum_{j\ge1}\frac{\mu^j}{j!}J_j(m\tau)^2$, which starts with $\mu J_1(m\tau)^2/4$. Exact Poisson sums give a ratio of 1.000 to 1.016 for $m\ell$ from 0.05 to 0.3. At a zero of $J_1$ the leading term vanishes and the next one takes over. At $m\ell=0.1$ and $m\tau=2.35$, near the first zero of $J_0$, the standard deviation is 1.3 times the mean. The old text, that the noise is smaller than the average by about $m\ell/\sqrt2$, is right for the overall size of the oscillations but not at each τ.

## 5. Section 5 and Kaneko's run

**The class.** For 0 < ε < 1, $\binom nk\varepsilon^k(1-\varepsilon)^{n-k}$ is a probability, so $|U_\varepsilon|\le\varepsilon\sum|b_k|$. At ε = 1 the weight is $b_n$ for n < L and zero after that. Both are bounded functions of the count. The average is $\varepsilon\bar f(V)$, which isn't identically zero. So Theorem 2 covers them all.

**The published run.** I read the published file with new code and got these slopes.

| Count weights, three sprinklings | All seven windows | Last four | Windows 4 to 6 |
|---|---|---|---|
| Median signal, 6 layers | −0.08 | +0.22 | +0.10 |
| Median signal, 8 layers | −0.12 | +0.16 | 0.00 |
| Single elements, 6 layers | +0.04 to +0.06 | +0.11 to +0.15 | +0.10 to +0.11 |
| Single elements, 8 layers | about zero | +0.06 to +0.10 | +0.05 to +0.08 |

With volume weights the signal falls over the last four windows, at −0.35 and −0.09, while single elements rise.

Every number in the paper is right, and it no longer sets different windows against each other. But two things are missing.

- **The late rise of the signal leans on the last window.** Without it, the rise halves for 6 layers and vanishes for 8. The paper says what dropping that window does to single elements, but not to the signal.
- **Kaneko had already reported that rise.** The caption of their Figure 1 says that the signal rises in the last window in every sprinkling, and puts it down to the narrowing region. The paper should say so.

Also, "The two fit together, because of what the signal is" led into an explanation that has been taken out. The paper now has no explanation for where Kaneko's onset falls, and should say that.

The abstract and Appendix B say nothing that the corrections made false, and neither does the README. None of them claims that typical values must grow.

## Changes asked for

**Worth telling someone who already has the PDF: 1 and 2.** They're about fairness to Kaneko, not about any theorem. The rest are for the next version.

1. Section 5, first bullet.
   - Old: "It's the median of $\phi$ over the elements in a central tube and a short time bin, averaged over sprinklings. For count weights at $\eps=0.03$, fitting just the last four windows gives positive rates even for this signal ($+0.22$, $+0.16$)."
   - New: "Kaneko's signal is the median of $\phi$ over the elements in a central tube and a short time bin, averaged over sprinklings. In their published run, with count weights at $\eps=0.03$, fitting just the last four windows gives positive rates even for this signal ($+0.22$, $+0.16$). But that leans on the last window. Kaneko had already pointed out the rise there, and put it down to the narrowing region. Without it, windows 4 to 6 give $+0.10$ and $0.00$. With volume weights the signal falls over the last four windows ($-0.35$, $-0.09$). \lab{NUMERICAL}"
2. Section 5, opening paragraph.
   - Old: "The two fit together, because of what the signal is."
   - New: "The two don't conflict: the runs are finite, and their signal isn't a mean square. But we don't explain why the onset falls where it does."
3. Section 5, last paragraph.
   - Old: "We don't have their other quantities: the exact rate at a given $\eps$ when the weights use counts, or how it depends on the size of the region."
   - New: "We don't have their other quantities: the onset of their signal, the exact rate at a given $\eps$ when the weights use counts, or how it depends on the size of the region."
4. Section 8, "Proofs". Add at the end: "A later review found a false inequality in the proof of Theorem~4, for obtuse angles, that all of these had missed. The theorem stands. A further agent checked that correction, and the others made with it, and found no error in the mathematics."
5. Section 3. The sentence before this one used to be about the quiet field, so "too" now has nothing to refer to.
   - Old: "The noisy one is quiet too until $\tau$ is of order $\rho/m^3$."
   - New: "The other field, $G$, also starts out quiet, until $\tau$ is of order $\rho/m^3$."
6. Section 4, step 2.
   - Old: "For count weights the \emph{averaged change} vanishes."
   - New: "For count weights the \emph{averaged change} tends to zero as the interval grows."
7. Appendix D4.
   - Old: "This analytic inverse agrees with (\ref{transfer}) near $|\xi|=0.72$, so it extends $F$ across the entire circle of convergence."
   - New: "Put this analytic inverse into the right side of (\ref{transfer}). The result is analytic for $0.70<|\xi|<1+\delta$ and equals $F(R\xi)$ near $|\xi|=0.72$, so it extends $F$ across the entire circle of convergence."

## What I didn't check

- The parts of the paper that didn't change, except where a change rests on them.
- Our own simulations in Section 5, beyond reading their saved output.
- Whether the source files quoted elsewhere in the paper say what it claims, apart from Section 6 of Kaneko's paper and the caption of its Figure 1.
- Whether anyone has published these results before.
