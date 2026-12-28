# Referee report on ERRORS.md

27 December 2026 · AI-assisted, no specialist review. Written by a separate agent that did not write [ERRORS](ERRORS.md). It refers to the version of 22:22 that day. Every proof was rederived line by line. The key numbers were recomputed with separate code that shares nothing with `check_errors.py`.

**Overall.** Theorems 1 to 4 stand, with their constants. No counterexample was found. One step in Theorem 3(b) needs a one-word repair. Three summary sentences claim more than the theorems say. One table understates the tests it describes.

## Verdicts

| Item | Verdict |
|---|---|
| "Give Bob the list" reduction | Stands |
| Information lemma | Stands, and is stronger than stated |
| Theorem 1, both bounds | Stands |
| Theorem 2, both displays, averaging, $V_cV_d/n$ rule | Stands, for two *perpendicular* axes only |
| Lattice term $0.6/M$ | Stands |
| Theorem 3(a) | Stands |
| Theorem 3(b) | Stands with correction 1 |
| Joining (a) and (b) | Stands. Constants are not explicit, as the file says |
| Mean-square lemma | Stands |
| Theorem 4 | Stands, given the cited theorem. One missing sentence, correction 2 |
| Loss: Bob told, Bob not told, Bob's own loss | Stand |
| Heralding remarks | Stand |
| Bob's errors: necessary, sufficient | Stand. The sufficient side can be eased slightly, see below |
| Bob's circuit needs about $n^{-3/4}$ | Unchecked. The arithmetic of the estimate is right. It is correctly labelled a conjecture |
| Numbers table | Stands with correction 4 |
| "About $\sqrt n$ bad pairs in total" | Fair only as an order of growth, see below |

## Exact corrections

1. **Theorem 3(b), rounding.** "Rounds to the nearest possible value" is not right as a proof step. Clipping at the two ends of the range makes the noisy parity effect $\kappa(J_z)\Pi$, not $\kappa\Pi$. For five qubits and $s=0.3$ the factor is $0.904$ at the ends and $0.809$ elsewhere. The formula for $S$ then fails, because $\kappa(J_z)$ need not commute with $g_n(J_x)$. Say instead: round to the nearest point of the unbounded lattice $\mathbb Z+n/2$ and return its parity. Then the factor is exactly constant. The stated bound on $\kappa$ and everything after it hold. For even $n$, use a fair coin when the $x$ count is zero. This keeps $g_n$ odd and the formula for $S$ exact.
2. **Theorem 4, rare event.** The proof uses SPIN's bound when $M<\eta n/2$, but SPIN is about perfect pairs. Add: Bob can dephase his own half, so the dephased experiment is local processing of the perfect one.
3. **Short answer, last sentence.** "The rule covering both is a product rule for the noise on the two best axes" is more than is proved. Theorems 2 and 3 cover two *perpendicular Pauli* axes that Alice has fixed. The file admits this under "Weakest points". The summary should say it too. The table row "Two Pauli rates, perfect counter" needs the same words.
4. **Numbers table.** The entries are not the best of the square-wave family. They fix the phase and try three periods. For odd $n$ a shift of a quarter period is better, so that the sign changes at zero. Corrected lower bounds are below. The conclusion that the family fails between $0.1$ and $0.2$ holds at $n=101$ and $201$, but not at $n=21$ or $51$.
5. **"All Bell evidence vanishes."** Say "the evidence in one run of $n$ pairs tends to zero". Theorem 1 does not say it is zero at any finite $p\sqrt n$. Repeated runs add up.
6. **"What others have."** Add the two papers under Originality. The first shows that the $n^{-1/2}$ limit is about independent Bell pairs, not about counting as such.

## What was checked, step by step

**The list.** For question $a$ the true law is an average over $R_a$ alone. The channels are Pauli channels, so each answer on axis $a$ is replaced independently at rate $p_a$, whatever the other axes do. Bob's record may therefore carry any joint law of the lists with the right marginals and with independence from the question. The local model sees the same lists on every trial. For depolarising noise there is one list for all axes, because the state really is a mixture over that list. So one model serves every axis at once. The same choice, $R_a=R$, works for equal readout flips on all axes.

**Information lemma.** The binomial law of the count given $(j,z)$ and the independence of $z$ from Bob's answer given $(j,m)$ both follow from SPIN. The two laws share the marginal of $(j,m,z,B)$, and the divergence is the stated mutual information. The function $W$ need *not* be the same on every axis. Alice knows her own question. If $W_a$ varies, the bound becomes the average over $a$.

**Theorem 1.** The chain rule, concavity, the posterior $k/(M+1)$ and $h(x)\ge4x(1-x)$ are right. So are $2\mathbb Ej\le\sqrt{3n}$ and $\mathbb E[1/(M+1)]\le1/((n+1)p)$. The combined bound needs only $12\ln2/\sqrt3=4.80>0.58$.

**A free extension (our suggestion, not refereed).** The proof covers more than depolarising noise. Take any unital one-qubit channel that shrinks every Bloch vector by at least a factor $1-p$. Give Bob one common list at rate $p$. On each axis the remaining noise is extra independent flipping of the other answers. That is a random function of the count, because the law of the new count depends only on the old one. So $K\le\sqrt3/(p\sqrt n)$ for all axes together. The channel may tilt Alice's axes, which does no harm. This uses only the smallest noise rate, so it is weaker than a product rule.

**Theorem 2.** The Kraus measurement multiplies matrix entries by a positive definite sequence with value one at zero. This is a random rotation, by Herglotz's theorem. The pairing gives $1\pm\epsilon$ times the average, exactly. The cost identity needs no commutation: the cross term vanishes on summing over $y$ because $b$ is centred and commutes with its own argument. The mean-square trace is $(1-\cos\phi)/2$ per rotated spin. Joint convexity is used in the right direction. The supports match, since a rotated count has the same spectrum. The four cases of $V_cV_d/n\to\infty$ are complete, and hold for any question weights. In the lattice term the coefficients from fourth order on sum to $\ln2-\tfrac12=0.1931$, and the total is $0.597$.

**Theorem 3(a).** Both angles tend to zero and both $n\theta^2$ diverge. The one-qubit traces are right for all four cases of $k+h$ and $l+q$. The limiting floor is $(9-e^{-2})(1-0.2\sqrt{2/\pi}/\pi)/4=2.1036$.

**Joining.** Define $v_1$ with $c=\delta_0^2/16$ first, then shrink $c$. There is then no circularity. The limit in (b) is uniform because $p_x$ stays in a compact set below one.

**Mean-square lemma.** The inequality $-\ln\int G\,h\le\int G\,(-\ln h)$ is operator Jensen for the compression given by Naimark's theorem. Multiplying by a positive operator inside a trace keeps the order. The normalised trace then gives $v+\varepsilon_a^2$ exactly.

**Theorem 4.** [Fang, Su, Wang and Wang](https://arxiv.org/pdf/2610.35354), "Sharp Fourth-Moment Wasserstein CLT Bounds", Theorem 2.1, was opened. It allows independent summands with different laws. For range one in one dimension, (2.1) gives squared distance at most $4/n$ for the scaled sum, hence $4$ for the sum. The parts $0.354+0.205\le0.56$ and $2+0.43\le2.5$ are right. The second moment of the direction measurement, the cross term and the $j/3$ were rederived.

**Loss.** With $x=k/(h+1)$, the triangular sum is at most $\operatorname{Var}(x)/(q^2(1-q)^2)$, which is the stated $1/((h+1)\ell(1-\ell))$. Two half steps cost a factor four. The tail bound for $j>n/4$ is right. The statement that other conventions change only the constant is plausible and was not proved.

**Bob's circuit.** The union bound is right for faults that happen with a given probability. It does not cover small coherent errors in every gate. The gate count in [CIRCUIT](../counts/CIRCUIT.md) is $O(n)$ for the adder tree. The $n\log n$ comes only from a crude final lookup. A comparison on a register of $O(\log n)$ bits should bring the sufficient rate to order $1/n$.

## Attempts to break it

All NUMERICAL.

* **Theorem 1.** Exact cost of the simulator, against the information and the final bound, for $n$ from 5 to 200 and eight pairs $(n,M)$. The order held each time. Example: $n=200$, $M=100$ gives $0.0197\le0.0675\le0.1485$ bits.
* **Theorem 2.** Exact operator cost with full matrices for $n=3$ to $6$ and random lists. The largest ratio to the bound was $0.148$. The largest $M\,D(b_M\Vert\gamma)$ up to $M=399$ was $0.0655$.
* **Exact Bell values against Theorem 2.** For $n\le5$, fixed error lists of every size and overlap, sign rules for Alice, the best Bob, and question weights $\tfrac12$, $0.2$ and $0.05$. All sign rules were tried for $n\le4$ and a random sample for $n=5$. The local maximum is exact for these win-or-lose games. The evidence shown never passed $0.42\%$ of the bound. The bounds are safe but loose at small sizes.
* **Theorem 4's lemma.** Exact operators for up to three undephased pairs and three dephased ones, five cases with axes at angles from 0 to $\pi/2$, including small tilts. All were below the bound.
* **Loss step.** The two inequalities held for $h\le60$ and loss from $5\%$ to $95\%$.
* **Dephasing table.** All five limiting values were reproduced: 2.828, 2.498, 2.290, 2.097, 2.006.
* **Parity at $s=0$.** At $n=51$ and $p\sqrt n=0.05$ a rule that mixes in parity reaches $2.381$, against $2.319$ for the square wave. The gain comes from the factor $(1-p)^n=e^{-p\sqrt n\sqrt n}$, so it dies as $n$ grows. It does not threaten Theorem 1.

**Better values for the table.** Square wave with period and phase tuned, perfect counter, best Bob:

| $p\sqrt n$ | $n=51$ | $n=101$ | $n=201$ |
|---|---|---|---|
| 0 | 2.597 | 2.597 | 2.596 |
| 0.05 | 2.319 | 2.286 | 2.253 |
| 0.1 | 2.161 | 2.125 | 2.097 |
| 0.15 | 2.057 | 2.033 | 2.021 |
| 0.2 | 2.011 | none above 2 found | none above 2 found |

We also improved Alice's rule step by step over *all* sign rules, from up to 81 starts. At $p\sqrt n=0.25$ and above nothing passed 2, for $n=21$, $51$ and $101$. This search can miss the best rule. It suggests, but does not show, that CHSH has a finite cut-off near $0.2$. That bears on the file's open question 1.

## Is "about $\sqrt n$ bad pairs in total" fair?

As an order of growth, yes. It is the right headline for this experiment. Four things must travel with it.

* **It is a scaling, not a count.** The proofs leave a wide gap. A violation is proved for large $n$ up to $0.005\sqrt n$ bad pairs. The evidence is proved to be below $0.01$ bits only past $173\sqrt n$. The best tests found stop near $0.15$ to $0.2\sqrt n$. For a million pairs that is 5, 173,000 and 150 to 200.
* **It is per run.** Fading evidence is not a local state. The pairs stay entangled.
* **It is for noise on every axis,** from independent errors on independent Bell pairs. With one clean and known axis she can afford a fixed fraction.
* **It is for one total count.** It is not a limit on counting in general, as the next section shows.

Suggested wording: "For noise that hits every axis, the number of bad pairs a single run can absorb grows only like $\sqrt n$."

## Originality of Theorem 1

Searched on 27 December 2026 with eight web searches: multi-pair Bell tests, intensity-only tests, visibility and loss scaling, macroscopic locality with noise, bright multiphoton singlets, and joint measurability of noisy collective spins. These papers were opened.

* [Bancal et al., "Testing a Bell inequality in multi-pair scenarios"](https://arxiv.org/pdf/0810.0942), §II C and Fig. 2(b). Both sides vote on their totals. For all the votes they tried, the tolerable white noise falls as $M^{-1}$. This is numerical, with no upper bound over strategies and no joint measurement on one side. §II E finds no violation in the cases tried, up to 50 pairs, when one particle is lost on each side. ERRORS.md describes the $1/n$ law fairly.
* [Poh et al., "Experimental many-pairs nonlocality"](https://arxiv.org/pdf/1704.00969), (7) and (11). Parity binning needs $V\ge1-0.14/n$. Their majority figures, 97.35% at 21 pairs and 99.12% at 64, give $n(1-V)=0.56$ both times. So "about one bad pair" should read "a fraction of one bad pair". They treat particular rules and give no general bound.
* [Patrick and Cabello, "Bell nonlocality with intensity information only"](https://arxiv.org/pdf/2004.13443), §II B. Not cited in ERRORS.md and should be. Both sides read only intensities. White noise removes the violation for large $N$. They compute $V=0.95$, $0.97$ and $0.99$ and report a violation up to about 15 particles. No scaling law and no bound over all tests.
* [Gallego and Dakić, "Macroscopically nonlocal quantum correlations"](https://arxiv.org/pdf/2104.03988), robustness section and Appendix C, (C5)–(C9). **This one limits the message.** For their collectively entangled states, independent depolarising noise or loss at a *fixed* rate only widens the readout by a constant. They expect the violation to survive when the widening is small enough, with both sides counting to order $\sqrt N$. [PRIOR](PRIOR.md) already says this. ERRORS.md does not.
* [Bene Watts, Yunger Halpern and Harrow](https://arxiv.org/pdf/1911.09122) accept errors with variance proportional to the system size for products of singlets. They limit how particles interact and say plainly that they do not rule out local models. There is no conflict.
* [Scala and Lupo, "Recovery-Free CHSH Nonlocality with Particle Loss"](https://arxiv.org/pdf/2608.26407), abstract. Up to $O(\sqrt n)$ deletions with a special code state. ERRORS.md describes it fairly.

We found no earlier example of a bound of order $1/(p\sqrt n)$, or of the $n^{-1/2}$ rule, for this one-sided experiment. The step from SPIN is short: noise on the pairs acts as noise of variance about $np/2$ in the count, and SPIN's scale then gives $p\sim n^{-1/2}$. The content that is not automatic is the perfect-counter case, where parity had to be excluded, and the two-axis rule. This is a useful extension of the existing draft, not a separate breakthrough. The search was not a full citation search.

## What remains open

1. Is there a finite $\lambda$ such that no two-outcome test violates CHSH at $p=\lambda/\sqrt n$ for large $n$? The search above points to about $0.2$.
2. Does the product rule hold when Alice may tilt her axes slightly away from the cleanest one, with a perfect counter?
3. Can both sides counting reach $n^{-1/2}$, or is the $1/n$ law of Bancal et al. a real limit? Theorem 1 covers that case from above but does not match it.
