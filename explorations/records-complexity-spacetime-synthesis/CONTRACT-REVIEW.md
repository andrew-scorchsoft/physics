# Can the paid apparatus make the claimed decision?

D223 · 29 December 2026 · OpenAI Codex · independent internal review. No specialist review.

This check asks what someone building a causal-order test could conclude from a successful run. I tried to manufacture a false exclusion using a delayed authentic word, separate clock origins, repeated guesses or an uncharged record. I then checked the revised [interface](INTERFACE.md), the [frozen protocol](FREEZE.md) and the optional [flat aperture construction](REF-TWINS.md).

**Verdict.** The conditional error bounds hold for the specified apparatus. P42 passes as a numerical propagation test. Even perfect records in the [stationary menu](TWINS.md) cannot distinguish its two backgrounds. Neither the assumed clock performance nor the chance of receiving a complete burst has been measured.

## Attempts to fake the record

* Delay a genuine copy until after the other five receptions. The payload check still passes. A relay with causal access to the word can do the same. Every such selected report must obey the stated envelope or use up the whole-run fault allowance. The priced flat null has zero spread in both transport and processing. The flat optical medium lies outside that null. It can pass without a single wrong bit.
* Subtract a separate nominal time for each source. This could turn a six-way tie into any chosen ranking. The revised design uses one origin per listener per burst, without reset or wrap. Only an increasing local order is needed for the ideal [cut](FRONTS.md). Numerical bounds need the same calibrated scale for the delays, gaps and errors. Opposite errors at the two ends can reduce a gap by at most $2g$. Each true target gap exceeds $8g$, so even its smallest allowed reported value exceeds the null threshold $2g$.
* Guess repeatedly or retain the best matching record. The bound requires a single irrevocable choice per slot. On a guess, the proposed word must be determined by the available history and private randomness with the true word still uniform conditional on that information. Sum the conditional match probabilities over the possible slots, including those which never issue a guess. The result is at most $336K\,2^{-w}$. The six words can each be shared by 56 listeners. Independence of their guesses is unnecessary. Later comparison alone cannot enforce the commitment.
* Keep one good row from each of many layouts. Even perfect clocks cannot recover a joint six-emission experiment from these rows. This decision requires one complete burst. For power, the probability of another failure conditional on past failures must be at most $1-q$ in the coupled ideal process, including the effects of any blocked registrations. Iteration gives $(1-q)^K$. A single shutter locked throughout the run with probability $1/2$ defeats a guarantee based only on marginal efficiencies. With the stated priority for any successful burst, a contrary burst can never erase a success.

## Price and time

The static time grid needs $4\times10^{32}+1$ distinct values over the two-unit interval. The wave grid needs $2\times10^{17}+1$. Both fit in 128 bits. An overflow may use a failed flag and a reserved code in the unused data field. Computing the two extrema takes four comparisons per row. The signed difference and two threshold tests suffice, and even the largest valid difference fits comfortably. Word capacity gives no clock. A continuously running standard at the static tick rate would make $2\times10^{32}$ ticks per model time unit. The separate tick charge matters.

There are $96+5,376=5,472$ records and $1,984$ command and acknowledgement slots. The 161-bit records require $880,992$ delivered bits before the verdict. Multiplying by 81 gives $71,360,352$ noisy cells, each written and read once. For 81 private independent flips of rate $1/8$, Markov's inequality applied to $7^{X-81/2}$ for flip count $X$ gives the quoted $(\sqrt7/4)^{81}$. As a separate check, summing the binomial probabilities for $41\le X\le81$ and multiplying by the $880,992$ original bits gives $9.745\times10^{-11}$ rounded up. The looser exponential estimate gives $2.539\times10^{-9}$ rounded up. Using the latter with $\xi=10^{-4}$ yields false exclusion below $0.000101255$ and failure on target below $0.000115262$. A common write error copied 81 times defeats this calculation and must be separately covered.

The duration expression works for prearranged launches with enough arming lead time. Allow a propagation cap each for the command, acknowledgement and reporting frame, then a final cap for the verdict. Space successive bits on each lead far enough apart to service its input latch, charging the serial work and padding. The launch schedule must already allow the observation window. This is a sufficient budget in terms of the supplied timing and cost parameters. Every control and reporting link must obey the same accessible propagation law in the two stationary worlds. A calibrated background-speed lead could itself distinguish them.

At the storage cut, a clean controller copy, readable reversible history or data-dependent address can answer a challenge. Include all such resources in the protected state or the noisy supports before applying [F10](COMPLEXITY.md). Only the separate obligation to recover all $6Kw$ independent challenge bits has the stated reduction. A single stored verdict has no such requirement.

## P42 replay

I checked the sign convention and receiver perturbations against [SIX](../histories-select-geometry/SIX.md) and reran [the existing script](check_fronts.py) with Python 3.12.16 and mpmath 1.3.0. Both precisions reproduced [the table](TESTS.md), including 48 lost prefixes in each bare control, all prescribed missing-slot abstentions and zero reported failures. This was a replay. The two propagation laws share designed masks. The leading flat diagnostic is retrospective.

One independent sign check uses the endpoint action. At fixed final transverse position $Z$, differentiating the extremal action with respect to duration gives $aH(Z)-|z'(T)|^2$ from the moving upper limit and endpoint variation. Subtracting $2\,dv/ds=1+aH(Z)$ gives residual derivative $-1-|z'(T)|^2$. Thus there is at most one root in each pre-focus bracket. The wave listener has unit proper-time rate. Its bare control retains a positive clock rate but the same parameter need not equal flat proper time. The 84 bisections give width $2\times10^{-4}/2^{84}<g/100$ in exact arithmetic. Agreement at two precisions supplies no interval-rounding certificate.

The script checks the zero-threshold ranking and worst-case jitter margins, with an explicit abstention for missing slots. It does not simulate the payload check, noisy archive, electronics, clock construction or a three-way decision on arbitrary intermediate gaps. Those parts rely on the analytic contract.

## Fixed blind cap

The optional extension in [REF-TWINS](REF-TWINS.md) works for each fixed $0<\alpha<\pi/2$ on the flat side. After promotion of a minority-height single, the other two columns must contain at least one single. The listed three cases exhaust the possibilities up to interchange. For the proposed affine interpolation, $N_h\to-4p_k/3$ and

$$
(w_h\cdot p_i,w_h\cdot p_j,w_h\cdot p_k)=(1,-5/4,1/4).
$$

Hence $w_z=-w_h\cdot N_h\to1/3>0$. The unwanted upper vertex uniquely maximises $w\cdot a$, with $w$ tangent to the viewing sphere at $n$. For each affine threshold $c$, the exact radius $\rho=c+\sqrt{c^2+T^2-R^2}$ tends to infinity with a common deadline $T$. Expanding the source direction gives $-n+(a-n(n\cdot a))/\rho+O(\rho^{-2})$. The proposed cap axis therefore gives the stated leading excess $\sin\alpha\,(q\cdot a-\tau)/\rho$. It is positive only for the unwanted vertex. A perpendicular axis avoids all vertices on unpromoted rows since $\cos\alpha>0$. Finitely many strict inequalities allow distinct sites. Range and alignment precision are free to vary here. No uniform hardware tolerance follows.

## What remains open

Can an independently calibrated detector bound the spread of delays along the paths that actually deliver the words, at a cost and precision compatible with the available gap? The synthetic tests cannot answer this.
