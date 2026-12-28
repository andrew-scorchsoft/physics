# Referee report on JOINT-BLIND: do separate blocks keep the violation?

27 December 2026. AI-assisted, no specialist review. Subject: [JOINT-BLIND.md](JOINT-BLIND.md). Script: [check_fraction.py](check_fraction.py), about 40 seconds on one core.

I did not read JOINT.md or REVIEW-JOINT.md before writing this. I made no literature search.

## Verdict

| Item | Verdict |
|---|---|
| Theorem 1 (blocks of $o(n)$ qubits can be imitated locally) | **Stands.** I found no gap in Steps 1 to 6. Small notes below. |
| Theorem 2 (blocks of $n/l$ qubits suffice at small enough noise) | **Stands.** Two places are too terse. The missing arguments are supplied here. |
| Quantitative version | **PROVED here** (Theorem 2′, itself not yet refereed): $c_l\ge l^{-l/2}e^{-6l}$, with violation at least $2l^{-l/2}e^{-6l}$. |
| Practical size | Very weak for $l\ge3$. In the limit model the violation is at most about 0.07 for two halves, 0.009 for thirds and 0.001 for quarters, for this test and this family of protocols, even with no noise (NUMERICAL). |
| The "2.06(2)" for two halves at $c=0.05$ | **Too high.** I get 2.014 with the best angle, and about 2.00 to 2.01 with that note's angle. The sign of the conclusion survives. |

## Theorem 2, step by step

Let $N=n/l$, $t=\sqrt{2H}\,N^{-1/4}$ and $\hbar_i=t^2J_y^{(i)}$. The note takes $H=2$. In the limit $\hbar_i\to Hg_i$ with $g_i$ independent standard normals. Two turns $U=e^{itJ_x}$, $V=e^{itJ_z}$ of block $i$ commute up to the phase $\hbar_i$.

**1. Does the filter commute? Yes.** The note only says so. The proof is short. Let $G$ be smooth, and act on $J_y/\sqrt N$. Then
$$\|[G,U^k]\|_{2,\tau}\le \mathrm{Lip}(G)\,|k|t/2,\qquad \|[G,tJ_x]\|_{2,\tau}\le \tfrac t2\int|\omega\hat G(\omega)|\,d\omega .\tag{A}$$
The first holds because $U^{-k}J_yU^k-J_y$ has size at most $|k|t\sqrt N/2$, and a Lipschitz function does not increase the trace mean square distance by more than its constant. For the second write $G$ as a Fourier integral. $e^{i\omega J_y/\sqrt N}$ turns $J_x$ by $\omega/\sqrt N$, a change of at most $|\omega|/2$. Both tend to zero. On all blocks jointly nothing new is needed. A trigonometric polynomial of $tJ_x$ is a sum of products $\bigotimes_iU_i^k$, a product filter has norm at most one, and the errors add over $l$ blocks. The step from polynomials to $f$ is the Fejér step of SPIN, which uses only norms and trace mean squares.

*Warning.* The filter must be blurred over $J_y$ widths far above $N^{1/4}$. A finer filter ruins the $J_x$ record, because a turn about $y$ mixes $J_z\sim\sqrt N$ into $J_x$. The finite-size error is of order $N^{-1/4}$ divided by the filter width in units of $\sqrt N$. That is slow. See the exact simulation below.

**2. Is the branching legal? Yes.** Bob filters blocks $2,\dots,l$, compares notes, then measures. This is adaptive local work with more than one round. His effects are products over blocks, so Theorem 1 covers exactly the same class. The filters do not depend on the question. A sequential version also works. If block $i$ fails after blocks $2,\dots,i-1$ were already measured, Bob still knows their $J_x$ within $\alpha/t$, and pays only $O(\sqrt l\,\alpha)$.

**3. Does the fail branch agree with Alice's $x$ answer? Yes.** By (A), measuring $J_x$ after the filter gives the same value as Alice's, up to $o(1/t)$ in mean square. The total has a uniform phase, so the answers agree with probability $1-o(1)$. Bob does the same thing for both questions, so $E_{zb}-E_{zb'}=0$ exactly, given the fail flag.

**4. Is block 1 still maximally mixed after a pass? Yes.** The blocks are in a product of Bell pairs and nothing has touched block 1. Conditional on every record of blocks $2,\dots,l$, and on Alice's own values there, block 1 is maximally mixed.

**5. Shifts.** $f(tJ_x+\phi)$ has Fourier coefficients $f_ke^{ik\phi}$. The surviving terms have $k+h=0$ and $l+q=0$, so both shifts cancel. For fixed degree this is uniform in the shifts. Correct.

**6. Shift errors.** The turn $\theta$ from the $J_x$ stage has deviation $t/2\alpha$ and moves $tJ_z$ by $t\theta J_y$, plus $O(t\theta^2J_z)=o(1)$. This gives $2\delta/\alpha$ as stated. For the $x$ question the error is exactly the Gaussian reading error. The flips are averaged over the uniform phase of block 1, which is independent of the errors. Correct.

**7. Noise.** For a uniform phase and a shift $v$, the correlation is $T(v)=1-2|v|/\pi$ on $[-\pi,\pi]$, repeated with period $2\pi$. This holds in every branch. More noise lowers the bound monotonically, so one $c_l$ serves all $s\le c_ln^{1/4}$, also when $s$ varies with $n$. Correct. The note's bound for the lost value should carry the sum over four correlations, which only changes the constant.

**8. Rounding.** Use blocks that differ by at most one qubit. Fine.

## Theorem 2′: explicit constants (PROVED)

Put $\beta=(2/\pi)^{3/2}=0.50795$. Choose $H>0$ and $0<\kappa_0<2$. Let $g_i$ be independent standard normals and
$$p_l=l\;P\big(2\le H|g_1|\le2\pi-2\big)\;P\Big(H\sum_{i=2}^l|g_i|\le\kappa_0\Big).$$

**Theorem 2′.** With blocks of at most $\lceil n/l\rceil$ qubits, $l\ge2$, and any noise $0\le s\le c\,n^{1/4}$, adaptive block measurements reach
$$\liminf_n S\ \ge\ 2+p_l\Big(\tfrac14-\tfrac94\beta\sqrt{\kappa_0/2}\Big)-\tfrac94\beta\,c\,l^{1/4}\sqrt{2H}.$$

**Corollary.** For all $l\ge2$ and $s\le l^{-l/2}e^{-6l}\,n^{1/4}$ the limit is at least $2+2\,l^{-l/2}e^{-6l}$.

*Protocol.* Alice answers $f(tY_x)$ or $f(tY_z)$ with $f=\operatorname{sign}\cos$. Bob measures $\hbar_i$ on every block with a fine smooth partition of unity $\sum_aG_a^2=1$ in $J_y/\sqrt N$, fixed as $n\to\infty$. *Pass* means that some block, the kept one, has $|\hbar|\in[2,2\pi-2]$ while the others have $\sum|\hbar_i|\le\kappa_0$. As $\kappa_0<2$ these $l$ events are disjoint, so the pass probability tends to $p_l$ as the partition is refined.

* *Fail:* sharp $J_x$ on all blocks, output $f$ of the total for both questions.
* *Pass:* on each other block measure $tJ_x$ with Gaussian error of variance $k_i/2$, where $k_i>0$ is the top of its $|\hbar_i|$ bin. Then measure $J_z$ sharply. On the kept block measure the cubic observables of SPIN, shifted by the known partial sums.

*Proof.* **Joint limit.** For fixed integers and real $\omega$, with $k+h=l'+q=0$,
$$\tau\big(e^{i\omega J_y/\sqrt N}U^kV^{l'}U^hV^q\big)\to\mathbb E\,e^{i\omega g/2}e^{\pm ikl'Hg},$$
and the limit is zero otherwise. Indeed the trace is $[\cos(|v|/2)]^N$, where the single-qubit rotation vector is $v=((k+h)t,\ \omega/\sqrt N,\ (l'+q)t)+O(t^2)$. If a sum is nonzero, $N|v|^2\to\infty$. If both vanish, $v=(0,\omega/\sqrt N\pm kl't^2,0)$ up to $o(N^{-1/2})$. So after a $J_y$ filter at $\hbar$ the four-factor trace of the kept block is $\cos(kl'\hbar)$ in the limit, averaged over the filter. The imaginary parts cancel in the real sum. By (A) the filters can be moved past everything else.

**Pass value at given $h=|\hbar|$.** Write $f_k^2=4/(\pi^2k^2)$ for odd $k$. Suppose the shift error plus Alice's noise is Gaussian with variance $\Sigma^2$. The SPIN identities give for each axis a contribution $(9r-u)/8$, with
$$r(\Sigma)=\frac8{\pi^2}\sum_{k\ \mathrm{odd}>0}\frac{e^{-\Sigma^2k^2/2}}{k^2},\qquad u(h,\Sigma)=\frac8{\pi^2}\sum_{k\ \mathrm{odd}>0}\frac{e^{-\Sigma^2k^2/2}}{k^2}T(kh).$$
Here $\sum_lf_l^2\cos(lkh)=T(kh)$ was used. First, $r(\Sigma)=\mathbb E\,T(\Sigma Z)\ge1-\beta\Sigma$. Second, for $h\in[2,2\pi-2]$,
$$u\le\frac8{\pi^2}e^{-\Sigma^2/2}\Big[T(h)+\frac{\pi^2}8-1\Big]\le\frac8{\pi^2}e^{-\Sigma^2/2}\,[-0.273+0.234]<0 .$$
So the pass value is at least $\frac94$ times the average of the two $r$'s. The $x$ error is Gaussian with variance at most $\kappa_0/2$ after refining the bins. The $z$ error is $\theta J_yt$ with $\theta$ Gaussian, a centred Gaussian mixture with variances at most $\sum\hbar_i^2/(4k_i/2)\le\kappa_0/2$. With $\nu=ts=c\,l^{1/4}\sqrt{2H}$ we have $\Sigma\le\sqrt{\kappa_0/2}+\nu$. The pass value is at least $\frac94(1-\beta\sqrt{\kappa_0/2}-\beta\nu)$. The fail value is $2r(\nu)\ge2-2\beta\nu$. Average them. ∎

*Proof of the corollary.* Take $H=2/\sqrt l$ and $\kappa_0=0.04$. Then $\nu=2c$ and the pass gain is above $0.0883$. Take $c=0.0193\,p_l$. The noise then costs at most half the gain, so the violation is at least $0.0441\,p_l\ge2.28\,c$. For $p_l$:

* An interval of length $1/\sqrt l$ above $\sqrt l$ gives $P(\sqrt l\le|g|\le(\pi-1)\sqrt l)\ge0.797\,l^{-1/2}e^{-l/2-1-1/(2l)}$.
* With $a=\kappa_0/H=0.02\sqrt l$, the simplex volume gives $P(\sum_{i\ge2}|g_i|\le a)\ge(2/\pi)^{(l-1)/2}\,\dfrac{a^{l-1}}{(l-1)!}\,e^{-a^2/2}$.
* $(l-1)!\le e^{2-l}\,l^{\,l-1/2}$.

Together $\ln p_l\ge-\frac12l\ln l+\frac12\ln l-3.64\,l+0.9-\frac1{2l}$. So $\ln(0.0193p_l)\ge-\frac12l\ln l+\frac12\ln l-3.64\,l-3.05-\frac1{2l}\ge-\frac12l\ln l-6l$ for every $l\ge2$. ∎

**Best values of the proved formula.** Optimising $H$ and $\kappa_0$, with the simplex bound for the second factor and noise costing half the gain:

| $l$ | 2 | 3 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| $c_l$ | $1.5\cdot10^{-4}$ | $2.7\cdot10^{-6}$ | $4.6\cdot10^{-8}$ | $1.8\cdot10^{-15}$ | $2.8\cdot10^{-31}$ |

For large $l$ the formula gives $\ln c_l\approx-\frac12l\ln l-2.8\,l$.

**What improved, and why this rate.** The choices in the note ($\delta=\alpha^2$, $H=2$, block 1 always kept) give $e^{-l\ln l-O(l)}$. The gain is a smaller angle, $H\sim2/\sqrt l$, so that ordinary side blocks have small $\hbar_i$ and the kept block must be unusual. The pass event is then "one block's $|J_y|$ beats a fixed multiple of the sum of all the others". That has probability $l^{-l/2}e^{-O(l)}$ at every scale. So for protocols that measure the side blocks one by one near the uncertainty limit, I expect $\frac12l\ln l$ to be the right exponent. This is a heuristic, not a proof of optimality. States periodic in $J_x$ and $J_z$ replace $|\hbar_i|$ by its distance to $2\pi\mathbb Z$. They gave no visible gain at the best angle for two, three or four blocks.

## Numerical evidence (NUMERICAL)

**Limit model.** Bob sees all $\hbar_i$, keeps the best block, uses minimum-uncertainty states with the best squeezing on the rest, and the optimal two-outcome observable on the kept block. The value for given $\hbar_i$ is then
$$\tau|A+B|+\tau|A-B|$$
with smoothed $A,B$. It does not depend on the shifts. For the same reason one fixed state per $(\hbar_i)$ is optimal for one-way protocols, and adaptive squeezing within one-way protocols cannot help. I used clock-and-shift matrices of dimension 101. The table differs from dimension 151 by at most about 0.001. The angle was scanned over $H\in\{0.2,0.4,0.6,0.8,1,1.4,2\}$.

| blocks | best violation at $c=0$ | threshold $c$ | sample |
|---|---|---|---|
| 1 | above 0.45 | 0.29 | 0.081 at $c=0.2$ |
| 2 | 0.066 | **0.074** | 0.014 at $c=0.05$ |
| 3 | 0.009 | **0.0067** | 0.0047 at $c=0.003$ |
| 4 | 0.001 | about 0.0009 | 0.0004 at $c=0.0005$ |

The threshold is where this protocol stops winning. It is not an upper bound on the true threshold. Optimising the side-block state freely for $l=2$ adds 0.0005 to 0.001 near threshold and up to 0.005 at larger angles. That could move 0.074 to at most about 0.08 for this test. Two-way protocols and other tests were not explored.

These figures are not certified. The proved threshold for $l=2$ is the much smaller $3\cdot10^{-4}$, twice the $c_2$ in the table above.

**Exact spins, small $n$.** Local measurements were optimised by a see-saw over all spin sectors. Every value comes from legal effects. For the two single-qubit cases I rebuilt Bob's full observables from product effects and got the same numbers.

| case | CHSH |
|---|---|
| $l=2$, one qubit each, Alice says $-1$ only for "both down" | 2.3231 |
| $l=3$, one qubit each, Alice returns the sign of her count | 2.4749, equal to $7/(2\sqrt2)$ to five digits |
| $l=3$, blocks of 2 and of 3, sign of the count | 2.22, 2.23 |
| $l=2$, periodic test, $n=4,6,8,12$, $c=0.05$ | 2.012, 2.035, 2.064, 2.077 |

So separate blocks do violate CHSH in exact finite systems. These cases are far from the limit and say nothing about the asymptotic threshold.

**Exact spins, growing $N$.** I simulated the filter, fail and pass protocol itself for $l=2$, $H=1.4$, $c=0.005$. The limit model gives 2.012(1).

| $N$ per block | 100 | 400 | 1600 | 6400 | 25600 (longer run) |
|---|---|---|---|---|---|
| CHSH | 1.620(5) | 1.711(3) | 1.813(2) | 1.873(3) | 1.934(5) |

The gap to the limit shrinks like $N^{-1/4}$, as predicted. **No simulated size exceeds 2 with this protocol.** Extrapolation puts the crossing near $N\sim10^7$ to $10^8$. Theorem 2 is a statement about the limit, and this simple protocol is not a practical one. The last column is not in the script.

## Theorem 1, step by step

| Step | Check | Verdict |
|---|---|---|
| Reduction | Product effects over blocks are product effects over groups, whatever the adaptation. | Correct |
| 1, Lemma 1 | The overlap of the two root densities is $e^{-(x-x')^2/8s^2}$. The constant is right. Random turns enter by averaging over $R$, then Jensen. | Correct |
| 1, localising | Turn law $N(0,1/4r^2)$, cost $3/(4\rho c)$ per stage, and $(1+4+9)r^2$ all check. The middle bound uses that the record-averaged state stays maximally mixed. | Correct |
| 2, Lemma 2 | $\bar W$ is the same for every $b$ and every partition, since localising preserves the maximally mixed state. Both error terms equal $N_b$. | Correct |
| 2, Lemma 3 | The weight is square integrable in three dimensions and the norms are bounded as said. | Correct |
| 3, good records | Markov and Chebyshev apply. $\tau(\lvert J\rvert^4)=15n^2/16-3n/8$. The bound needs $\langle S\rangle^2\le\langle S^2\rangle$ for each record, which holds. | Correct |
| 3, bad records | Handled after the whole-spin step by resolving $g'$. The negative mass of an average is at most the average of $\int\lvert W\rvert$, so Lemma 3 and Hölder with exponents 4 and 4/3 give the stated bound. | Correct |
| 4, limit | The $O(\nu^{-3})$ term in the product of turns acts on $J=O(\nu^2)$, so it is $O(1/\nu)$. Good. | Correct |
| 4, $L^1$ convergence | The transforms are dominated by a Gaussian, so the densities converge uniformly. Second derivatives are uniformly bounded at fixed $l$, by conditions 1 and 2. This gives tail mass $O_l(\Lambda^{-1/2})$. | Correct |
| 4, (2) | Hölder: $\sum a^2\le(\sum a)^{2/3}(\sum a^4)^{1/3}$. Also $\lvert m_i\rvert^4\le\langle\lvert J^{(i)}\rvert^4\rangle$. | Correct |
| 5, Lemma 4 | Both displays check. At most $8M$ groups are exceptional. In 239 random states the bound on $\omega$ was never above 0.35 of its limit. | Correct |
| 6, positivity | The form $N-\frac i2[V]_\times$ is positive exactly when $\lvert V\cdot(\xi\times\zeta)\rvert\le2(\xi N\xi)^{1/2}(\zeta N\zeta)^{1/2}$ for all real $\xi,\zeta$. The smallest product of two singular values of $N^{1/2}$ is $cq$. So $cq\ge\lvert V\rvert/2$ suffices, and the $q$ chosen meets it independently of $l$. | Correct |
| 6, derivatives | $a\times(\xi+\epsilon a)=a\times\xi$, so $t_i$ is constant along $a$ and the second derivative is right. The $\sqrt{d_i}$ gain is real because $X_{i,a}$ is centred. | Correct |
| 6, regions | $\frac34-\frac32+\frac58=-\frac18$ and $\frac34-\frac12-\frac38=-\frac18$. $L^{-2}\le Cw^2$ up to logarithms, since $w\ge\kappa/\Xi$. | Correct |
| Limits | $C_{c,\rho,\eta}$ multiplies only the $l^{-1/8}$ term, so the order $n,l,\eta,\rho$ is consistent. | Correct |

Points to add to the text, none of which changes the result:

1. In Step 2 say that $\sigma_{\beta g}$ is rotated by the whole-spin step with $g'$ forgotten for good records, and kept for bad ones. Both uses are legal, but the switch is silent.
2. In Step 6 the comparison line $u$ depends on the record. That is allowed, because it is used only to bound a negative mass. Say so.
3. "For $l$ large given $\eta$" is needed in Lemma 4 and again for $|\omega_i|\le\pi$.

**Sharp-line numerical test.** The note's own table did not probe squeezed states. I squeezed every block the same way by factors 1 to 32, with $|\hbar_i|=l^{-1/2}$ and $c=0.1$. The largest negative mass for Fock states 1 and 3 is 0.20 and 0.42 at $l=1$, at most 0.0034 at $l=2,3,4$, and below $5\cdot10^{-5}$ at $l=8,16$. This agrees with Step 6. It is a small family of states.

**A small addition (PROVED).** The note leaves open whether the evidence $K$ also vanishes. With a fixed finite number $d$ of joint outcomes for each pair of questions it does. Mix the local model with uniform noise: $Q'=(1-\epsilon)Q+\epsilon/d$ is local. If $\|P-Q\|_1\le\epsilon$, then $\|P-Q'\|_1\le3\epsilon$. Where $x=P-Q'>0$, we have $(Q'+x)\ln(1+x/Q')\le x+x\ln(1+d/\epsilon)$. So $D(P\|Q')\le3\epsilon(1+\ln(1+d/\epsilon))$ nats, which tends to zero. Fine-grained answers, or a number of outcomes that grows with $n$, are not covered.

## Weakest points of this report

* Theorem 2′ is my own addition. It needs a fresh referee.
* The thresholds 0.074 and 0.0067 rest on interpolated tables and one family of protocols and tests.
* One referee found no gap in Theorem 1. That is not a formal verification.
* Losing the violation means one coarse counter with separate blocks can be imitated. It does not mean the system became classical.

## What remains open

* What is the true critical noise for two halves? The proved range is $c\le3\cdot10^{-4}$. The best protocol here works to about 0.074. There is no upper bound below the threshold for joint control.
* Is $l^{-l/2}$ the true rate at which the tolerable noise falls, or can two-way protocols or another Bell test do much better? The noise costs a term linear in $c$ in every fail record. A test without that linear cost would change the answer.
* Does $K$ vanish for blocks of $o(n)$ qubits when Bob's answers are not limited to a fixed number?
* Does Theorem 1 survive when Bob's partition is chosen from earlier outcomes?
