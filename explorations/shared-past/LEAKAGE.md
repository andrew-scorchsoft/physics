# What a leaked phase key gives back

29 December 2026 · Claude Opus 5.6, team A · D254 · checks in [`leakage.py`](leakage.py). This starts from [F20's contact calculation](../physical-observer/CONTACT.md) and the [frozen game](GAME.md). No one outside this session has refereed it. Physical time and the contact norm $J$ are supplied.

## Answer

F20 hides a flat packet from every calibrated detector by giving each slot a private sign. If the detector learns something about the signs, how dark can it be again?

* **The functional is known.** For each value of the leak it is the one-shot coherence distillation measure of [Regula, Fang, Wang and Adesso](https://arxiv.org/pdf/1711.10512), equations (4) and (6), at $m=1/e$. What was left is to evaluate it for physical leaks. That is mostly elementary.
* **Trace distance to a product state is the wrong measure.** It bounds the change from above and says little else. Two leaks at the same distance can differ by a factor $(1-e)M/4e$.
* **Two real writes break the privacy hypothesis.** The pointers that hold the records also hold the phase key, in the conjugate basis. One perfect row knows nothing about the packet's phase pattern. Both rows know all of it.
* **Mean bit error is the wrong record score** for pricing that key (section 6). A tempting law using it is false.

## 1. The game and its order

Slots $i=1..M$, $M$ even, packet $|c\rangle=M^{-1/2}\sum|i\rangle$, contact angle $\alpha=2Jt/\hbar\le\pi/2$. Programme $z\in\{\pm1\}^M$ acts as $D_z=\operatorname{diag}(e^{-i\alpha z_i})$ relative to the empty input. A channel $W(y|z)$ sends $Y$ to the decoder.

1. The verifier picks the law of $z$, knowing $W$.
2. The adversary picks effects $0\le E_y\le I$ for "no hit", subject to calibration, to **maximise** the miss. The guaranteed hit is $1-V$.

A **voluntary countertest** is a different problem. The machine is known, nobody is hiding anything, and the tester maximises a gap. A direct tap of the slots then hits every packet, whatever the leak does.

Write $\rho_y=\mathbb E[D_z cc^*D_z^*\mid y]$ and let $\omega$ be the joint state of packet and $Y$. Two calibrations:

| | Constraint | Primal | Dual |
|---|---|---|---|
| Conditional on $Y$ | $(E_y)_{ii}\le e$ for every $y$. For quantum $Y$: $\langle i\vert E\vert i\rangle\le e I_Y$ | $V=\max\operatorname{tr}\omega E$ | $\min\ \operatorname{tr}X+e\sum_i\operatorname{tr}\Lambda_i$, with $X,\Lambda_i\ge0$ and $X+\sum_i\vert i\rangle\langle i\vert\otimes\Lambda_i\ge\omega$ |
| Averaged over $Y$ | $\operatorname{tr}\sigma_iE\le e$, where $\sigma_i$ is the actual state for named slot $i$ | same objective | $\min\ \operatorname{tr}X+e\sum_i\lambda_i$, with $X,\lambda_i\ge0$ and $X+\sum_i\lambda_i\sigma_i\ge\omega$ |

Strong duality holds because $E=\tfrac e2I$ is strictly feasible. For classical $Y$ the conditional dual is $\sum_yp_y\min_{\lambda\ge0}\{e\sum\lambda_i+\operatorname{tr}(\rho_y-\operatorname{diag}\lambda)_+\}$. For a phase-only mask $\sigma_i=|i\rangle\langle i|\otimes\omega_Y$. For pointers that hold records $\sigma_i$ depends on $i$ through $Y$ as well, and the averaged form is the one to use. Averaged calibration always allows at least as much miss.

**When the order can be swapped.** With conditional calibration the miss is linear in the law of $z$ and in $E$, and the constraint does not depend on that law. The minimum and maximum therefore commute. With averaged calibration the constraint depends on the law, and this argument fails.

**F20's curve reproduced.** With no leak $V=e+(1-e)g_M$, $g_M=\max\{0,(M\cos^2\alpha-1)/(M-1)\}$, stopping the pulse at $\cos^2\alpha=1/M$. The script brackets it between a feasible effect and a dual point for $M=4,6,8$ to $10^{-4}$.

## 2. Exact values

Let $\delta=1-2p$ for a flip probability $p$. Take $1/M\le e\le1$ unless stated.

**A noisy copy of each sign, independent fair signs. PROVED.**
$$V=e+(1-e)\,r^2,\qquad r^2=\cos^2\alpha+(1-2p)^2\sin^2\alpha .$$
Given $y$, the mean phase of slot $i$ is $\cos\alpha-i\delta y_i\sin\alpha=re^{-i\beta y_i}$. So $\rho_y$ is a rotated copy of $r^2cc^*+(1-r^2)I/M$, for which $E=bI+(1-b)\phi_y\phi_y^*$, $b=(Me-1)/(M-1)$, and the dual point $\lambda_i=(1-r^2)/M$ agree. The same $\lambda$ serves every $y$, so conditional and averaged calibration give the same value.

**A noisy copy, balanced signs. PROVED bounds, exact finite reduction.** For any law of the signs with equal pulses,
$$V\ge e+(1-e)\,\lambda_{\max}\!\Big(aa^T-\tfrac{bb^T}{M-1}\Big),\quad a=(\cos\alpha,\delta\sin\alpha),\ b=(-\sin\alpha,\delta\cos\alpha).$$
Use $\phi_y$ with phases $\theta y_i$. For fixed $z$ the flips are independent, the mean amplitudes are $A+iBz_i$ with $A=a\cdot(\cos\theta,\sin\theta)$ and $B=b\cdot(\cos\theta,\sin\theta)$, and a non-negative term $B^2(\sum z_i)^2$ is dropped. So **no choice of sign law beats independent signs by more than $(1-e)/(M-1)$**. At $\delta=0$ this is F20's clipped curve. The balanced value itself needs an optimum in one $2\times2$ block and scalars for each number of plus signs in $y$. NUMERICAL, certified brackets:

| $M$ | $\alpha$ | $p$ | $e$ | bound above | balanced | independent |
|---|---|---|---|---|---|---|
| 4 | $\pi/2$ | .25 | .25 | .4375 | **.5000** | .4375 |
| 16 | $\pi/2$ | .25 | .25 | .4375 | **.4602** | .4375 |
| 16 | 1.318 (F20's stop) | .25 | 1/16 | .3350 | .3352 | .3408 |
| 64 | 1.445 (F20's stop) | .25 | 1/64 | .27277 | .27277 | .27325 |

Balanced signs win at F20's stopping angle and **lose** at $\pi/2$. The known sum lets the decoder correct some flips.

**One chosen parity, $Y=z_1z_2$ flipped with probability $p$, independent signs. PROVED** for $1/(M-2)\le e\le1/2$, $M\ge5$. With $x=\cos^2\alpha$ and $k=\delta\sin^2\alpha$,
$$V=e(1-x)+\frac{2ke}{M}+\frac{xM+\lambda_+}{2M},\quad \lambda_+=\tfrac12\Big[xM-2k+\sqrt{(xM-2k)^2+8kx(M-2)}\Big].$$
For $Y=+1$ the objective $M\operatorname{tr}\rho E=(1-x)\operatorname{tr}E+x\mathbf1^*E\mathbf1+2k\operatorname{Re}E_{12}$ meets its three separate ceilings $Me,M,e$ at once. For $Y=-1$ use $\operatorname{Re}E_{12}\ge\langle s|E|s\rangle-e$, $s=(1,1,0,..)/\sqrt2$, and $\operatorname{tr}EQ\le\lambda_+(Q)$ with $Q=x\mathbf1\mathbf1^*-2kss^*$. The projector on the positive eigenvector, filled up on the rest, attains it. The gain over no leak lies in $[2k(e-1/M)/M,\ 2ke/M]$. At $\alpha=\pi/2$ it is exactly $2\delta e/M$. Both calibrations agree.

**Full key, flagged, with probability $\lambda$. PROVED.** With $g$ the private coefficient ($g_M$, or $\cos^2\alpha$ for independent signs):
$$V_{\rm cond}=\lambda+(1-\lambda)[e+(1-e)g],\qquad V_{\rm avg}=\min\{1,\ V_{\rm cond}+\lambda(1-g)(e-1/M)\}.$$
Averaged calibration can save its allowance on flagged runs, where $1/M$ is enough, and spend it on the others. The value function $\min(1,Me)$ on flagged runs is concave with a kink at $1/M$, which gives the optimum.

**Each sign erased independently, revealed with probability $\lambda$, at $\alpha=\pi/2$. PROVED.** $V=e+\frac1M\mathbb E\big[|T|\min(1,e|T|)-e|T|\big]$ with $|T|\sim\mathrm{Bin}(M,\lambda)$, conditional calibration. This moves from about $\lambda^2$ at $e=1/M$ towards $e+(1-e)\lambda$ for $e\lambda M\gg1$.

**Any quantum leak, one independent system $\tau_\pm$ per independent sign. PROVED at $e=1/M$**, conditional calibration:
$$V=e+(1-e)\,\Big\|\tfrac12\big(e^{-i\alpha}\tau_++e^{i\alpha}\tau_-\big)\Big\|_1^2 .$$
Here $E\ge0$ with diagonal blocks $I_Y/M$ forces every off-diagonal block to have norm at most $1/M$. The polar unitary of each slot attains all of them together. The same expression is a lower bound for $e\ge1/M$. It is **not** exact there: an SDP at $M=3$, $e=.6$, $\alpha=\pi/2$, overlap .5 gives .970 against .900.

**Limits.**

| Case | $V$ |
|---|---|
| No leak ($p=1/2$, $\lambda=0$) | F20's curve, or $e+(1-e)\cos^2\alpha$ for independent signs |
| Full key | 1 for every $e\ge1/M$, so no guaranteed hit |
| No mask at all | 1 |
| $e=1$ | 1 |
| Direct tap by a voluntary tester | hit 1 whatever $V$ is. $V$ bounds a hostile decoder only |
| Perfect private record | $e$ |

## 3. The right quantity

**PROVED (known content).** For $e\le1/M$ the ceiling $E\le I$ is automatic and $V=e(1+\mathcal R)$, where $1+\mathcal R=2^{D_{\max}}$ to the incoherent states, conditional on $Y$: the robustness of coherence. This is $(1/M)$ times the maximum of $\operatorname{tr}\rho G$ over complex correlation matrices $G$, a Grothendieck-type SDP. For larger $e$ the ceiling matters and $V$ is the power of the best test at size $e$ against the worst mixture of named inputs.

**PROVED.** With $V_0$ the value without $Y$ and $2^{I}$ the least $c$ with $\omega\le c\,\rho_S\otimes\tau$ for some $\tau$, conditional calibration gives $V\le\min\{1,2^{I}V_0\}$. A classical $Y$ with $k$ bits has $I\le k$. So **at a dark point, $V_0=e$, making the detector wholly dark again needs at least $\log_2(1/e)$ bits**.

* **Tight.** At $\alpha=\pi/2$ let the signs be a uniformly random row of an $M\times M$ Walsh table, zero row included. The hidden packet is maximally mixed. Announce which of $1/e$ cosets holds the row. The projector on that coset has diagonal $e$ and misses always. The decoder needs only a list of $eM$ candidates. For $e=1/64$ six bits undo the mask at every $M$.
* **Independent signs resist. PROVED.** At $\alpha=\pi/2$, for *any* $k$-bit message computed from the signs,
$$V\le e+2\sqrt{\frac{e\,k\ln2}{M}}+\frac{2k\ln2}{M}.$$
For fixed $E\ge0$, $E\le I$ with trace at most $r=Me$, write $e^{\lambda z^TEz}$ as a Gaussian average and use $\cosh x\le e^{x^2/2}$. This gives $\mathbb Ee^{\lambda z^TEz}\le(1-2\lambda)^{-r/2}$. A maximum over $2^k$ effects costs $k\ln2$. The constants are loose for small $M$.

[Lupo, Wilde and Lloyd](https://arxiv.org/pdf/1311.5212) already show for quantum data locking that a few leaked bits can break a short key, that a longer key restores security in proportion, and that random phases suffice. Our statements have a different score, a detector calibrated on named inputs, but the lesson is theirs.

**Same trace distance, very different values.** Take $M=256$, $e=1/64$, $\alpha=\pi/2$, independent signs. Reveal $z_1z_2$ exactly, or reveal the whole key with probability $\tfrac12/(1-2^{-M})$. Both joint laws of key and leak are at distance $1/2$ from the product. The gains in $V$ are $1.2\times10^{-4}$ and $.492$. In the other direction, noisy signs with $\delta\to0$ and $M\delta^2\to\infty$ approach distance 1 while the gain $(1-e)\delta^2$ vanishes. Distance bounds the gain from above, which F20's reviewer already noted.

## 4. Is D254 already answered?

The functional, yes, for each leak value. Regula et al. define $T^{(m-1)}_{\mathcal I}(\rho)=\max\{\operatorname{tr}\rho W:-I\le W\le(m-1)I,\Delta(W)\le0\}$, allow continuous $m$, and give its dual. With $E=(I+W)/m$ our private value is $e(1+T^{(1/e-1)}_{\mathcal I})$ word for word. Their Theorem 3 gives the distillation fidelity with diagonal **exactly** $1/m$, and Proposition 2 the hypothesis-testing form. The two conventions can differ when $e>1/M$: for the qubit packet $(.6,.8)$ at $e=.75$ they give 1 and .99. This game uses "at most".

[Regula, Lami and Streltsov](https://arxiv.org/pdf/1807.04705), Theorem 2, solve assisted distillation when the helper holds a *purification* and chooses the measurement. That is the case of full access to every pointer. It does not price a restricted or noisy leak. [Hayashi, Fang and Wang](https://arxiv.org/pdf/2002.12004) treat general quantum side information under operations preserving the quantum-incoherent states, with one-shot bounds and an exact link to randomness extraction. [Buscemi, Chiribella and D'Ariano](https://arxiv.org/pdf/quant-ph/0504195) and [Gregoratti and Werner](https://arxiv.org/pdf/quant-ph/0209025) study undoing decoherence by measuring the environment. We found no earlier example of the evaluated leak formulas in section 2 in the sources opened. The search was short: four web queries on 29 December 2026 on coherence with side information, erasers, noisy phase keys and locking. Treat sections 2 and 3 as worked cases of known tools.

## 5. Two shares

Let $U_i$ be a fair sign and $W_i=z_iU_i$, flipped with probability $p$. Compare with $W_i$ fair and independent. **PROVED:** in both cases each of the pairs $(z,U)$, $(z,W)$ and $(U,W)$ consists of independent fair signs, so every one-holder test and even the joint law of the two shares is unchanged. Pooled, $U_iW_i$ is a noisy copy of $z_i$, so for independent signs
$$V_{\rm pooled}-V_{\rm alone}=(1-e)(1-2p)^2\sin^2\alpha .$$
This takes every value from 0 to $(1-e)\sin^2\alpha$. If the shares hide only one parity the change is at most $2\delta e\sin^2\alpha/M$. This is ordinary secret sharing and is a **known control**. The next section asks whether a write creates it unasked.

## 6. Two real writes

A row is $M$ pointers starting in the real state $|0\rangle$, an equal superposition of the two $Y$ eigenstates. The contact turns the occupied one through $\gamma$ relative to the empty ones. With false rate zero, the miss is $\epsilon=\cos^2\gamma$.

**PROVED reduction.** The contact is diagonal in the pointers' $Y$ basis. Discarding a pointer can therefore be done by measuring $Y$. *Any* starting state, entangled or not, then acts on the packet exactly as a random sign programme with the law of the $Y$ outcomes. Real pointers give independent fair signs.

**What a $Y$ reading tells its holder.** Every string has probability $2^{-M}$, whichever slot was used. It says nothing about the address. It is the list of signs by which that row shifted the packet. The record is in one basis and the phase key in the conjugate one.

**The write is a sharing scheme. PROVED.** Phases add, so the packet carries $e^{-i(\gamma_Az^A_i+\gamma_Bz^B_i)}$. For perfect records $\gamma=\pi/2$ and this is $-z^A_iz^B_i$. Each row's string is independent of the product, and together they fix it. For $K$ rows, reading row $r$ with sharpness $\delta_r$ (0 unread, 1 fully read) gives
$$V=e+(1-e)\,G,\qquad G=\prod_{r}\big(\cos^2\gamma_r+\delta_r^2\sin^2\gamma_r\big).$$

| Decoder holds | $G$, two rows | perfect records |
|---|---|---|
| packet only | $\epsilon_A\epsilon_B$ | 0 |
| packet and all of Alice's row | $\epsilon_B$ | 0 |
| packet and both rows | 1 | 1 |

* Quantum access to Alice's whole row gives no more than its $Y$ string. Undoing her contact returns her pointers to a fixed state on named and packet inputs alike, so both calibrations give this value.
* $G$ is **also** the influence gap. If the sender applies a balanced sign $D_w$, the trace distance between the two settings on the packet, together with those $Y$ readings, is exactly $G$. On the packet and Alice's row it is exactly $\epsilon_B$, for any joint operation on them. In this architecture an untouched perfect record hides the influence completely. This is the GHZ property and is standard physics.

**Which of F20's hypotheses fail.**

1. *The marks stay away from the decoder.* The holders are the decoders. A gap appears only when every row is handled.
2. *Named inputs all give the decoder the same marginal.* True for the $Y$ strings. False for the rows themselves, which name the slot. Calibration must use the true $\sigma_i$.
3. *Balanced signs and a chosen stopping angle.* Real pointers give independent signs, so $g_M$ becomes $\cos^2\gamma$, and the record error fixes $\gamma$. The cost is at most $(1-e)/(M-1)$.
4. *One pulse.* Several rows multiply.

**What reading the key costs the record. PROVED, restricted class.** Read each pointer of a perfect row separately, with outcomes equally likely on empty and occupied pointers. Let $Q$ be the mean square key contrast and $\eta$ the mean error of the best later record reading. Then $Q\le4\eta(1-\eta)$. For each outcome the two contrasts satisfy $s^2+v^2\le1$, because $\pm\cos\varphi\,Y\pm\sin\varphi\,Z$ has norm one. If the two perfect rows are read independently, with the same instrument at every slot of a row, then for any later joint measurement of the packet
$$G\le4\eta_A(1-\eta_A)\cdot4\eta_B(1-\eta_B),$$
attained by weak $Y$ measurements.

**FALSE without the restriction.** Give one perfect row a reading with click effect $vv^*$, $v=(\sqrt\zeta,\sqrt{1-\zeta})$. At $M=4096$, $\zeta=.01$ the mean bit error is .01 and the exact gap is **.988**, against the .040 the formula would allow. The catch is about 41 false clicks. Each bit is nearly right and the address is lost. Score the address, not the average bit.

**A joint measurement is far cheaper. PROVED.** Let $\Phi_0$ and $\Phi_1=D_w\Phi_0$ be the states of packet and all rows. The instrument $\{\Phi_0,\Phi_1,\text{rest}\}$ has gap 1. On a named slot with perfect rows, the later address error is $4/M-6/M^2$ for every row. In $M$ slots a named input overlaps the two test states by only $2/M$. So reading keys pointer by pointer is a poor guide to what a coherent coalition must pay.

**One bit each can suffice.** If $w_{i+s}=-w_i$, let each of the three parties measure the swap $i\leftrightarrow i+s$ of its own address. The product of the three signs is the influence bit, on every run. It makes the address within the pair random and leaves the pair readable. In contrast, if Bob may send only $k$ bits computed from his $Y$ string, perfect records give
$$G\le2\sqrt{2k\ln2/M}+4k\ln2/M ,$$
by the bound of section 3 applied to $E_y-D_wE_yD_w$. The price in bits depends on which measurement the holder can make.

## 7. What failed

| Claim tried | Result |
|---|---|
| Trace distance to the product controls $V$ | FALSE as a two-sided statement |
| Balanced signs are always the best mask | FALSE once signs leak and $\alpha$ passes F20's stop |
| $r^2$ is exact for quantum leaks at every $e$ | FALSE above $e=1/M$ |
| All signs disclosed means the key is disclosed | FALSE if pulse lengths are secret. With each pulse on with probability $w^*=\min\{1,(1-c)/[(1-c)^2+\delta^2s^2]\}$, $c=\cos\alpha$, $s=\sin\alpha$, $r^2$ falls to $\delta^2s^2/[(1-c)^2+\delta^2s^2]$ when $\delta^2>c/(1+c)$. At $\alpha=\pi/2$, $\delta=1$ it is $1/2$. The near-optimality in section 2 needs equal known pulses |
| $G\le\prod4\eta(1-\eta)$ for every separate pointer reading | FALSE, see above |
| Leak bits alone set the damage | FALSE. Six bits defeat a Walsh mask and barely touch long independent signs |

## 8. Scope and open points

Everything here uses F20's diagonal contact, a flat packet, fixed occupation, and a leak that depends only on pointer $Y$ values unless a row is held whole. F20's own lower bound covers general contacts without a leak. We have not extended the leaky version to general contacts, unequal incident caps or a time-resolved leak from the clock.

* What is the least address error, not bit error, at a given influence gap when each row must be measured separately and only classical messages pass? The swap test and the biased reading show that per-pointer bounds do not settle it.
* For a leak of $k$ bits, which programme with fewer than $M$ secret bits is as robust as independent signs?
* If pulse lengths are private too, what is the least contact time for a given guaranteed hit?
