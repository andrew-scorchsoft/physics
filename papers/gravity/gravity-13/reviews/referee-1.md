# Referee report 1: summary, Sections 1 to 5, Appendices A to C

27 December 2026. An AI referee, given the paper and nothing else about this topic from the repository. No specialist has checked it.

**Version.** `noise.tex` with SHA-256 starting `f155043b`. The paper was edited while I was reading. I compared the two versions: Appendices A to C and every theorem statement in my half are the same in both. Section 1 and the Kaneko part of Section 5 changed, and the comments below are on the later text.

## Verdict in short

I tried to break Theorems 1, 2 and 4 and Corollary 3, line by line, and couldn't. I found **no gap and no false step in the proofs**. Two statements need a small repair, and several sentences outside the proofs say more than the theorems do.

| Item | Verdict |
|---|---|
| Theorem 1 (i), (ii), (iii) | CORRECT |
| Theorem 2 | CORRECT AFTER A SMALL FIX (wording of the condition on the average) |
| Corollary 3 | CORRECT AFTER A SMALL FIX (false as worded for a past-pointing direction; two unclear phrases) |
| Lemma B1 | CORRECT AFTER A SMALL FIX (one bound is used without being stated) |
| Section B2 and recursion (7) | CORRECT |
| Lemma B2 | CORRECT |
| B4 (induction) and bound (8) | CORRECT |
| B5 (counting) | CORRECT |
| B6 (proof of Corollary 3) | CORRECT |
| Theorem 4 | CORRECT |
| Lemma C1 | CORRECT |
| Lemma C2 | CORRECT |
| C3 (counting, limits, constants) | CORRECT (say "odd" once more) |

## Theorem 1

**Checked by hand.**
- (i) The weights give $(\frac12)^{j+1}(-m^2/\rho)^j=\frac12(-\mu)^j$. The chain probability $1/j!$, the Laguerre sum and the Poisson average are right.
- (ii) The classical bound holds for $\mu\ge0$, which is all that's needed. The derivative formula and the sum are right. $\sup_x xJ_j(x)^2$ grows like $j^{1/3}$, so the $\mu^j/j!$ weights allow the term-by-term limit. The even and odd parts sum to $e^\mu+e^{-\mu}\sin2m\tau$, as claimed.
- (iii) The renewal equation, the transform, the pole, the residue $c/2\sqrt{4m^4+c^2}$, the weight on the cut and the bound $\frac14$ are all right, for every $m^2/\rho$. The transform vanishes at infinity, so no extra term is missing.

**Tested numerically.** I wrote a separate simulation and a separate evaluation of the formulas.

| $\tau$, $m^2$, $\rho$ | $\E G^2$ exact | simulated | $\E K^2$ exact | simulated |
|---|---|---|---|---|
| 6, 1, 1 | 0.09163 | 0.0918 ± 0.0003 | 0.017247 | 0.01728 ± 0.00002 |
| 12, 1, 1 | 0.2861 | 0.2885 ± 0.0025 | 0.007256 | 0.00727 ± 0.00002 |
| 24, 1, 1 | 3.910 | 3.87 ± 0.07 | 0.003952 | 0.00395 ± 0.00002 |
| 40, 1, 1 | 158.8 | 158 ± 5 | 0.002083 | 0.00207 ± 0.00001 |
| 2, 10, 1 | 3106 | 3219 ± 400 | 2.4090 | 2.4116 ± 0.0022 |

At $m^2/\rho=10$ and $\tau=4$ the $G$ simulation is too heavy-tailed to test anything, but $\E K^2$ agrees (1.053 ± 0.002 against 1.056).

## Theorem 2

**The condition on the average.** "With an average $\bar U$ that isn't zero at every $\tau$" can be read as "is zero at no $\tau$". The proof needs only that $\bar U$ isn't identically zero. Required wording: *"whose average $\bar U$ isn't identically zero"*. The condition does matter: $U=0$ is in the class, and the proof says nothing about a non-zero order-dependent weight whose average vanishes.

**Lemma B1.** The count part uses $|k|\le M$, but B starts with only $|U|\le M$. Fix: "Let $M$ bound both $|U|$ and $|k|$." (It's finite, because $|k|\le\sup|U|+A$.) Everything else holds: $\lambda$ can only grow, the diamonds along the axis are ordered and independent, $m!\le m^m$ gives the stated bound, and the Poisson identity is used correctly with $v^m$ as the volume of $m$ points. The bounds decrease with $\tau$ and are uniform over the positions of $A$.

**B2 and (7).** I checked:
- Only chains for which every $z_i$ is a member or lies inside a link survive. Flipping any other $z_i$ changes nothing.
- The regions partition the members, including $z_{i-1}$ itself. The atom sits only at the start of a region, so $G_i=1+g*$ never meets it twice.
- The first line of (7) counts $m$ jumped points from region $i-1-m$, and the second from region $i-m$. Both counts are right, and no chain is counted twice.
- At the last point, region $n+2$ is just the atom at $x$, and its norm is the plain absolute value.

**Lemma B2.** I checked:
- $m=1$: the ranges $0\prec p\preceq\zeta_i$ and $0\prec q\preceq\zeta_{i+1}$ cover the atoms at both ends. The bounds on $p\cdot\zeta$ and the rapidities are right, and they're uniform in the step.
- $m=2$: only $p$ needs a lower bound on its length.
- $m\ge3$: with $k=m-1$ whole steps there are $\lfloor k^2/4\rfloor$ pairs of opposite parity. That is at least $k^2/5$ for every $k\ge2$, and $\sqrt{2/5}\,(m-1)\ge0.42\,m$.
- $D=2$: the only directions are $\pm\hat e$ and the angle is $180^\circ$. Nothing breaks. It's worth saying so in B3.

**B4.** The order of the induction is right: the ratio of the $c$'s is bounded first, then $r_{i+1}$. The factor 2 covers $1+\theta$. $E$ depends on $\kappa,\alpha,\beta$ and the class constants only, never on $n$.

**B5.** The volumes ($\ln E$ in $D=2$, $E^{2(D-2)}$ above) are right. The density is bounded with compact support, so the local limit theorem applies. The offset of $x$ from the mean is less than $m_0$. The mean has no spatial part, by the mirror symmetry and the rotations about $\hat e$. The powers of $\kappa$ and $W$ match.

**Tested numerically.** In $D=2$ with a count weight that mixes signs, I solved (7) on a grid and compared it with brute-force simulation of $\E D_{z_1}\cdots D_{z_n}\phi$. "Product" is the value with no jumps.

| Steps (length, rapidity) | (7) | Simulation | Product |
|---|---|---|---|
| (1.2, 0.8), (1.3, −0.8) | 0.1465 | 0.1447 ± 0.0041 | 0.374 |
| (1.2, 0), (1.0, 0) | 0.0651 | 0.0651 ± 0.0046 | 0.407 |
| three steps, rapidity ±0.6 | 0.0259 | 0.0246 ± 0.0066 | 0.275 |
| four steps, rapidity ±0.4 | −0.0117 | −0.017 ± 0.005 | 0.230 |

So the recursion holds, atoms and last point included, where the jumps are large. For four steps with alternating rapidity $\pm h$, the ratio of the true value to the product is −0.01, 0.11, 0.77, 0.977, 0.9993 and 0.9999997 at $h=0,1,2,3,4,5$. That's the mechanism the proof claims.

## Corollary 3

**False as worded.** For a past-pointing timelike $\hat n$, $\phi(y_0+\tau\hat n)=0$ once $\tau$ is large, because the point is before the source. Say *"each future-pointing timelike unit vector $\hat n$"*.

**"The $\sigma$ of Theorem 2".** Theorem 2 only says that some $\sigma$ exists. The proof gives the same rate for both if $E$ is chosen with the stricter target $\theta/2$, and that choice doesn't depend on $J$. Say *"with a $\sigma$ that doesn't depend on $J$, and that also works in Theorem 2"*.

**"Not zero almost everywhere"** has two readings. Say *"non-zero on a set of positive volume"*.

With those changes the proof is complete. I checked that chains which start neither at nor before $z_1$ drop out, that region 1 has bounded volume, that $\E\phi$ solves $J=\bar\phi-\bar U*\bar\phi$, that later jumps are controlled uniformly in $E_1\ge E$, that jumps out of region 1 vanish term by term as $E_1\to\infty$ with a tail that is summable at fixed $E$, and that the first two steps shift the end point by a bounded amount.

## Theorem 4

**Lemma C1.** Correct. I also checked $K_A=\varepsilon^{1+m}\bar f^{(m)}(V)$ to 10 digits for four layers, $m=0$ to 4 and $\varepsilon=0.2,0.5$.

**Lemma C2.** Correct. $m-2\ge m/3$ for $m\ge3$. The constants depend only on $\alpha,\beta,\kappa,\theta$ and the $b_k$. The count of factors, $(1-\theta)^{n+1}$ and one more, is right.

**C3.** I checked:
- The powers of $\varepsilon$: $\varepsilon^{-n}\varepsilon^{2(n+1)}=\varepsilon\cdot\varepsilon^{n+1}$, which matches the bound at the start of C3.
- **Parity.** A block of $K$ steps has $K-1$ links. One link at each end goes into $T1_{C_\pm}\ge c_0$, which leaves $T^{K-3}$. That's an even power exactly when $K$ is odd, so the parity matches. $K=3$ gives the trivial power.
- **Limits.** $\int\sinh^2\!\eta\,e^{-\sigma\tau\cosh\eta}d\eta\sim(\sigma\tau)^{-2}$ gives $\sigma^2\mathcal N\to4\pi\int\tau\hat r^2d\tau$. The cut at $\Lambda=\sigma^{-2}$ costs nothing, because $\sigma\Lambda\to\infty$.
- **Constants.** $(1-\cos15^\circ)\cdot\frac12\cdot60=1.02\ge1$. The cone always keeps a set of positive measure after the $15^\circ$ cap is removed. $c_0$ and $K$ are chosen after $\varepsilon$, which is allowed because $C$ may depend on $\varepsilon$.
- **Joining blocks, mean, order of choices.** All right. $\Omega$ is fixed before $\varepsilon\to0$.
- The case $s_*=\infty$ works.

Clarity only: write "Choose an **odd** $K$ so that $Z>1$".

**The two numbers.** I took Kaneko's published coefficients, found $\hat r$ from its spectral integral, and checked $\hat r(0)=b_0$ to 10 digits. I get $s_*/2=1.2593$ and $1.0398$, in agreement with 1.259 and 1.040.

## Section 5 and Kaneko's data

I opened the paper and its published run, and re-analysed the run with my own script. All the quoted rates are right: −0.08 and −0.12 are the published signal rates; the last-four-window rates are +0.106 to +0.153 and +0.065 to +0.103 with counts, and +0.071 to +0.090 and +0.042 to +0.053 with volumes; the seven-window and windows-4-to-6 rates with counts are also right. The description of the signal matches the code.

Three things aren't yet fair:

1. **Kaneko's own scaling is left out.** The text says "No simulation has tested the square-root law". But Kaneko reports that above the onset the rate "rises roughly linearly" with $\varepsilon$. From $\varepsilon=0.1$ to 0.3 their rates go from 0.38 to 0.91 and from 0.29 to 0.78, which is a power of about 0.8 and 0.9, not 0.5. That's a different quantity, at stronger noise, so it doesn't contradict the theorem. A reader should be told.
2. **The volume bullet doesn't get the caveats the count bullet now has.** Over all seven windows the volume rates are +0.02 to +0.035 for 6 layers and −0.003 to −0.016 for 8 layers. In windows 4 to 6 they are +0.06 to +0.075 and +0.02 to +0.05. So the run alone doesn't show that "position noise is enough on its own" for 8 layers.
3. **But the claim can be proved.** Volume weights are outside the class of Section 2, so Theorem 2 doesn't cover them. The proof is easier, though. Let $U=w(V(y,x))$ with $w$ bounded and not zero almost everywhere. An added element changes only the chains through it, so $\E D^n\phi=\prod g(\zeta_i)$ exactly, with no jump terms, and $g$ isn't zero almost everywhere. B5 then applies: choose a set of lengths of positive measure with $|g|\ge\kappa$, and $E$ with $\kappa^2W>1$. So the mean square of the response to a unit source grows exponentially for volume weights too. This is the author's argument with one step removed. Say this in place of leaning on three sprinklings.

## Required changes, with replacements

1. **Theorem 2.** "with an average $\bar U$ that isn't zero at every $\tau$" → "whose average $\bar U$ isn't identically zero".
2. **Corollary 3.** → "Let $J$ be bounded, with compact support, and non-zero on a set of positive volume, and let $J$ act on every element in its support. Then for each point $y_0$ and each future-pointing timelike unit vector $\hat n$, $\E\phi(y_0+\tau\hat n)^2\ge Ce^{\sigma\tau}$ for large $\tau$. Here $\sigma$ doesn't depend on $J$, and also works in Theorem 2."
3. **Start of Appendix B.** "Let $|U|\le M$." → "Let $M$ bound both $|U|$ and $|k|$."
4. **Summary, point 1.** It leaves out the condition on the average, and doesn't say what the weights die off in. → "Let the weights depend only on the causal order in between, and be bounded functions of the number of elements in between, or die off exponentially with the longest chain in between, or be a sum of the two. If their average isn't identically zero, the mean square of the response to a compact source grows exponentially in proper time."
5. **Summary, point 2.** "at a rate close to $m^3/4\rho$, where $\rho$ is the density of points" holds only for small $m^2/\rho$. At $m^2/\rho=10$ the true rate is a quarter lower (1.84 against 2.5 for $m=1$). → add "when $m^2$ is much smaller than $\rho$".
6. **Summary, point 3.** Theorem 6 also needs a weight that isn't zero when nothing lies between, and a radius above zero. → "If the response is a power series in one such weight, and the weight isn't zero when nothing lies between, its noise grows exponentially exactly when the series has a finite (non-zero) radius of convergence."
7. **Section 2.** "The local d'Alembertian of Boguñá and Krioukov is built differently and isn't covered. So are Johnston's sums over chains" now reads as if Johnston's sums aren't covered either. Put the Johnston sentence first, as "Johnston's sums over chains … and over links … are covered too", and the Boguñá and Krioukov sentence last.
8. **Section 4.** "the root mean square of $G$ is 12.9" → "12.6". Theorem 1 gives 12.60, and 12.9 is a sample value. My median agrees with 5.0.
9. **Section 3.** "multiplied the root mean square by 4.7" → "by about 4.6". Two runs of mine, with 16,700 sprinklings in all, give 4.53 ± 0.06 and 4.62 ± 0.05. If 4.7 is kept, give its error. "About 280" is fine: the exact ratio is 276.
10. **Section 5, Limits.** "No simulation has tested the square-root law." → "No simulation has tested the square-root law in the mean square at weak noise. For the median signal, above its onset, Kaneko found a rate that rises roughly linearly with $\varepsilon$."
11. **Section 5, volumes.** Add the seven-window and windows-4-to-6 rates, and replace "but position noise is enough on its own. That's the noise our proof uses." with "but position noise is enough on its own. That can be proved: with volume weights the jump terms in Appendix B vanish, and the rest of the proof goes through."

## Smaller points of wording

- Section 1, "What we add", item 2: "A lower bound on how fast it grows for smeared operators in $D=4$" → add "in the limit of weak noise". The paper itself says the theorem gives no bound at any particular $\varepsilon$.
- Section 3: "The noisy one is quiet too until $\tau$ is of order $\rho/m^3$" also needs small $m\ell$. Start the sentence before it with "When $m\ell$ is small," and drop the later "when $m\ell$ is small". At $m=\rho=1$ the noisy field is already 2.3 times the quiet one at $\tau=6$.
- Section 4, step 3: "one copy for each boost" → "one point for each boost".
- Section 4, step 1: "To stay quiet, a rule needs the two to cancel" → "The noise can only stay small if the two cancel".
- "What is new here" and "The new step is": the paper's own standard is "we found no earlier example". "What we add" and "The main step" would do.
- B3: add "In $D=2$ the only directions are $\pm\hat e$" and "Take $E>\max(1,\beta)$".
- C3: "Choose $K$" → "Choose an odd $K$".
- $M$ means a mean square in Appendix A and a bound in B. $K$ is a kernel, a jump average ($K_A$) and a block length. $\lambda$ is a chain length, a transform variable and a spectral variable. None of this misleads for long, but renaming the block length would help. $\ell_k$ looks like the length of layer $k$.
- $\zeta\cdot\zeta'$ is never said to be the Minkowski product, positive for timelike pairs, and $*$ is never defined. One line each in Section 2.

## The quotations and credits

I opened these sources and checked the quotation or the attribution against them: Kaneko, Sorkin, Johnston (paper), X–Dowker–Surya, Tsilioukas and others, Canli, Kastrati, Hinrichsen–Kastrati eq. (46), Bhatt Prop. 10.1, Balan–Ndongo Thm 1.1(c), Hossein–Starr Section 2.3, Last–Penrose Thm 1.1, Pearle Section I and Zanchin eq. (12). All are quoted correctly and fairly. The algebra of Section 3 with weight +1 does give $2\sqrt{2+\sqrt5}\,\sqrt n$, the rate stated in Hossein–Starr.

## What I did not check

- Sections 6 to 8 and Appendices D and E (the other referee has them). I read the statements of Theorems 6 and 7 only to compare them with the summary.
- The search for earlier work. I can't say whether someone else has these results.
- The sources added in the later version: Dalang–Mueller, Khedayr, Agnese, Boguñá–Krioukov and Benincasa–Dowker. For Gupta I saw the growth figure in the repository's front page only. I skimmed Myrvold and Pierrat, and only part of Johnston's thesis.
- The simulation dots in Figure 1 at $\tau=60$, and the author's code.
- I didn't test Theorem 2 or 4 by direct simulation in $D=4$, or the local (longest chain) class numerically. Those rest on the written proofs.

## Proved, and only tested

**Checked as proofs, by hand:** everything in the table of verdicts, and the volume-weight statement above.
**Tested numerically only:** the comparison tables, the two values of $s_*/2$, the ratio 4.6, the medians, and all rates from Kaneko's run.
