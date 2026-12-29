# How much an influence test must cost the records: a blind derivation

29 December 2026 · Claude (Opus 5.6), working without the other teams' files · checks in [`tradeoff_blind.py`](tradeoff_blind.py) (about 10 seconds) · no literature search was done, so nothing here is claimed as new · no second reader has checked the proofs.

Labels: PROVED means the argument is written here. NUMERICAL means a search or solver only. CONJECTURE and OPEN mean what they say.

**Corrections after [review](REVIEW.md) and [the message protocols](MESSAGES.md).** (1) Theorem 3 needs $m$ to be the fully resolved branch, **including all shared randomness**. With only the *public* transcript address-blind it is FALSE: a secret shared key gives gap 1 at error 0.141 for $M=8$. (2) The $\log_2M$ in Q4 is a private correlation, quantum or classical. It is **not** an entanglement cost. (3) $\delta$ in Theorem 3 is the mean of two holders' errors. In the stability line add the named probability $\eta$ of branches that break the ratio. (4) The question marked OPEN in 2d is answered: messages alone reach $G=M\delta$ at small $\delta$, so $G/\delta$ is unbounded when influence runs are not shifted. (5) Theorem 1 restates this repo's [R413](../record-survival/CALIBRATION.md).

## Notation

$|i_L\rangle=|i\rangle_S|i\rangle_1\cdots|i\rangle_n$, packets $|\chi_x\rangle=M^{-1/2}\sum_i z_i^x|i_L\rangle$, $u(G)=\sqrt{1+G}+\sqrt{1-G}$, $F_n(\delta)=[4\delta(1-\delta)]^{n/2}$, and $\widehat F_n$ is the smallest concave function above $F_n$ on $[0,\tfrac12]$, equal to 1 beyond $\tfrac12$. "Swap" is the map that exchanges each $+$ slot with a chosen $-$ slot.

An instrument followed by the best audit is a joint measurement $\{E_{gk}\}$ of a guess $g$ and an address $k$. Any joint measurement can be realised this way: write $k$ back into every latch.

## Which audit? This decides Question 2

| Audit | What it asks | Can a report repair a latch? |
|---|---|---|
| Unflipped, repair allowed | all labels equal, read address | yes |
| Unflipped, address-blind | as above, but the public transcript $m$ has $p(m\mid i)$ independent of $i$ | no address to send |
| Original latch, worst case | labels may differ; holder $j$ must return its own value; error at most $\delta$ on every configuration | partly |
| Original latch, average | the same, averaged over uniform independent labels | partly |

"Own latch, no repair" is made precise by the second or third row. They turn out to be different for large $M$.

## Q1. Coherent policy

**Theorem 1 (PROVED).** For balanced $z$, and more generally any unit-modulus $z_i$ with $\sum_i z_i=0$,

$$\boxed{\;\delta_{\rm co}(G;M)=1-\Big[\frac{M-2+u(G)}{M}\Big]^2\;}$$

$G=1$: $\delta=\frac{2(2-\sqrt2)}M-\frac{(2-\sqrt2)^2}{M^2}\approx1.17/M$. Small $G$: $\delta\approx G^2/2M$. For $M=2$: $G=2\sqrt{\delta(1-\delta)}$. At large $M$ the influence is visible perfectly at vanishing cost.

*Lower bound.* Split $|k\rangle$ into its parts along $\chi_0,\chi_1$ and the rest $R$ of the code space, with squared norms $1/M,1/M,1-2/M$. Let $A_g=\sum_kE_{gk}$, $p(g|x)=\langle\chi_x|A_g|\chi_x\rangle$, $r_g={\rm tr}(RA_g)$, so $\sum_gr_g=M-2$. Cauchy-Schwarz on each part, then on the sum over $k$, gives
$1-\delta=\frac1M\sum_{gk}\langle k|E_{gk}|k\rangle\le\frac1{M^2}\sum_g\big(h_g+\sqrt{(M-2)r_g}\big)^2$ with $h_g=\sum_x\sqrt{p(g|x)}$. The triangle inequality bounds this by $\frac1{M^2}(\|h\|+M-2)^2$. Here $\|h\|^2=2+2\sum_g\sqrt{p(g|0)p(g|1)}\le2+2\sqrt{1-G^2}=u(G)^2$.

*Attainment.* $E_{gk}=|\psi_{gk}\rangle\langle\psi_{gk}|$ with $\psi_{gk}=\tfrac1{\sqrt2}\big[R|k\rangle+\sum_x w_{gx}|\chi_x\rangle\langle\chi_x|k\rangle\big]$, $w_{00}=w_{11}=\sqrt{1+G}$, $w_{01}=w_{10}=\sqrt{1-G}$. Summing over $k$ removes every cross term, so the total is the identity. $\langle k|\psi_{gk}\rangle=(M-2+u)/(M\sqrt2)$ for every $g,k$. The error is the same for every slot. ∎

**More phases (PROVED, same proof).** For $d$ mutually orthogonal flat packets and any test with outcome law $p(g|x)$,
$1-\delta_{\min}=\big[(M-d+\|h\|)/M\big]^2$, $h_g=\sum_x\sqrt{p(g|x)}$. It is attained by using $r_g\propto h_g^2$. For identifying the phase with probability $S\ge1/d$, $\|h\|=\sqrt d\,(\sqrt S+\sqrt{(d-1)(1-S)})$. At $S=1$, $\delta\approx2(d-\sqrt d)/M$. So the test is free only when $d\ll M$. At $d=M$ the address is lost completely ($1-\delta=1/M$). A test living in any $r$-dimensional subspace costs at most $2r/M$ (project onto it or its complement).

**Packets that are not orthogonal (PROVED for signs).** Let $a$ slots have $+$ and $b$ have $-$, $a+b=M$, $s=(a-b)/M$, $\gamma=G/\sqrt{1-s^2}\le1$. Then
$$1-\delta_{\min}=\max_{\alpha+\beta=\arcsin\gamma}\frac1M\Big[\frac{(\cos\alpha+a-1)^2}{a}+\frac{(\cos\beta+b-1)^2}{b}\Big].$$
*Proof.* Average over permutations inside each class and over $D_z$ with $g$ flipped. This leaves four inequivalent blocks: the two class-flat vectors and the two zero-sum spaces. The two seeds then have weights $\cos^2\alpha,\sin^2\alpha$ and $\sin^2\beta,\cos^2\beta$ on the class-flat vectors; Cauchy-Schwarz gives the bracket and $G=\sqrt{1-s^2}\,\sin(\alpha+\beta)$. Large $M$, fixed $s$: $\delta\approx\frac2M(2-u(\gamma))$. General complex $z$ with $\sum z_i\ne0$: only the $4/M$ upper bound is proved.

**Coarse audit: which of $J$ blocks of size $L$ (PROVED).**
* Sign constant inside each block: $\delta_{\rm block}=\frac1L\,\delta_{\rm co}(G;J)$. Pinching between the $J$ block-flat vectors and the rest changes neither score, and the rest identifies the block freely.
* Sign with block means $s_b$: at zero block error the best gap is exactly $\frac1J\sum_b\sqrt{1-s_b^2}$, because zero error forces the test to commute with every block projector. If the sign is balanced inside each block, the whole influence is free. A record coarser than the interfering alternatives puts no limit on it.

## Q2. Classical policy

For a separable instrument $E_m=\bigotimes_jE^j_m$. Write $X_m,Y_m$ for the probability of branch $m$ under $\chi_0,\chi_1$ and $q_m$ for its mean probability on named runs. All three sum to 1, and $G\le1-\sum_m\min(X_m,Y_m)$.

### 2a. Unflipped audit, repair allowed: no gap at all

**Theorem 2 (PROVED).** LOCC attains $\delta_{\rm co}(G;M)$ for every $n$ and $M$. Every holder measures in the Fourier basis and reports the result. S undoes the phase and now holds the packet alone. S applies the measurement of Theorem 1 and broadcasts $k$; every holder writes $k$. The records that pass are substitutes.

### 2b. One holder: no gap either

**PROVED.** For $n=1$ S makes the Fourier measurement and the holder applies Theorem 1 to its own latch, with Kraus operators $K_g=\sum_k|k\rangle\langle\psi_{gk}|$. Nothing is repaired and the transcript is address-blind. The answer is $\delta_{\rm co}(G;M)$, on every latch configuration too. A cost of $1/M$ therefore needs no joint quantum control when only one record must survive.

### 2c. Two or more holders, address-blind transcript

**Theorem 3.** Take $n\ge2$, any even $M$, any separable instrument with an address-blind transcript.

* PROVED: $G\le4\delta(1-\delta)$ for $\delta\le\frac14$, and $G\le\min(1,\frac14+2\delta)$ for $\delta\ge\frac14$. So $G\le4\delta$ always, whatever $M$ is.
* PROVED: LOCC attains $\widehat F_n(\delta)$ for every $n$ and $M$. For $n=2$ this is $4\delta(1-\delta)$, so the answer is exact up to $G=\frac34$.
* PROVED: for $M=2$ the answer is exactly $\widehat F_n(\delta)$ for every $n$ and $\delta$ (from the per-branch inequality used for Theorem 4).
* CONJECTURE, supported NUMERICALLY for $n=2,3,4$ and $M\le6$: $\widehat F_n$ is exact for all even $M$. Unrestricted searches over each branch's product vectors reached it and never passed it.

*Attainment.* Each holder applies $K_\pm=(\cos\theta\,1\pm\sin\theta\,{\rm Swap})/\sqrt2$, S measures Swap, and the guess is the product of the signs. Then $\delta=\sin^2\theta$ and $G=\sin^n2\theta=F_n(\delta)$. Public coins give the concave hull. Every branch is address-blind.

*The hull.* $F_1,F_2$ are concave. For $n\ge3$, $F_n$ is convex near zero and time-sharing with "do nothing" wins below $\delta_*=\frac{n-2}{2(n-1)}$:
$$\widehat F_n(\delta)=\kappa_n\delta\ (\delta\le\delta_*),\qquad \kappa_n=\frac{2(n-1)}{n-2}\Big[\frac{n(n-2)}{(n-1)^2}\Big]^{n/2}.$$
$\kappa_3=2.598$ with $\delta_*=\frac14$, $\kappa_4=2.370$ with $\delta_*=\frac13$, and $\kappa_\infty=2$, which is just "wreck everything with probability $2\delta$".

*Upper bound.* Extra holders can be merged with S, so take $n=2$. In branch $m$ let $v^j_i$ be holder $j$'s normalised output for slot $i$ and $e_{ji}$ its probability of a wrong reading. Move the norms into S's effect $\sigma$. Blindness makes the diagonal of $\sigma$ the constant $q_m$, so $|\sigma_{ki}|\le q_m$. Put $c_i=\sqrt{(1-e_{1i})(1-e_{2i})}$ and $s_i=\sqrt{e_{1i}e_{2i}}$, so $c_i+s_i\le1$ and $c_i^2-s_i^2=1-e_{1i}-e_{2i}$. Test the output against $\sum_kw_k|kk\rangle$ with S's components attached, $0\le w_k\le W$. From $\|A\|^2\ge2{\rm Re}\langle T,A\rangle-\|T\|^2$ and Cauchy-Schwarz over the common wrong reading $k$,
$$\frac{X_m}{q_m}\ge\frac1M\sum_i\big[2w_ic_i-w_i^2-2Ws_i\big].$$
Take $w_i=\min(c_i,W)$ with $\frac12\le W\le1$. Each bracket is at least $2W(c_i^2-s_i^2)-W^2$. If $c_i\ge W$ this is $(c_i-s_i)(1-c_i-s_i)\ge0$. If $c_i<W$ the claim is $W^2-2Ws_i(1-s_i)-(2W-1)c_i^2\ge0$; its worst case is $c_i=1-s_i$, where it equals $(W-1+s_i)^2$. So $X_m\ge q_m[2W(1-2\bar e_m)-W^2]$, with $\bar e_m$ the mean error of the two holders in the branch, and the same for $Y_m$. Sum over branches: $G\le1-2W(1-2\delta)+W^2$. Choose $W=1-2\delta$ if $\delta\le\frac14$, otherwise $W=\frac12$. Discarded local systems are covered: the test vector carries, for each $k$, the matching environment state. ∎

**Stability (PROVED).** If the transcript leaks a bounded amount, $p(m|i)/p(m|k)\le R^2$, the same argument with $w_i=c_i$ gives $G\le2(1+R)\delta$. The bound needs a leak that is large, not merely non-zero, before it fails.

So the $1/M$ price disappears as soon as two records must each survive on their own: $\delta_{\rm co}\sim G^2/2M$ against $\delta\ge G/4$.

### 2d. Original-latch audit

**Coherent, worst case (PROVED).** Exactly $\delta_{\rm co}(G;M)$. First measure jointly whether all labels agree. If not, just read them, with no error. If so, use Theorem 1. The audit makes no difference to a joint instrument.

**Coherent, average (PROVED).** Exactly $M^{-n}\delta_{\rm co}(G;M)$, since a fraction $M^{-n}$ of configurations have equal labels and the rest cost nothing.

**Theorem 4 (PROVED). $M=2$, separable or LOCC, $n$ holders.** The largest gap is $\widehat F_n(\delta)$, for the worst-case audit and for the average audit alike. No assumption about the transcript is needed. In a branch, holder $j$ contributes $|\langle v_0|v_1\rangle|$ with unnormalised outputs. If $\bar\sigma_j$ is its mean weight and $d_j$ its own weighted error, Cauchy-Schwarz gives $|\langle v_0|v_1\rangle|\le2\bar\sigma_j\sqrt{d_j(1-d_j)}$; S contributes at most $\bar\sigma_S$. Independent labels make the branch weight the product of the $\bar\sigma$'s, so $G\le\sum_mp_m\prod_jF_1(d_{jm})\le\sum_mp_m\frac1n\sum_jF_n(d_{jm})\le\widehat F_n(\delta)$. The swap protocol attains it with the same error on every configuration.

| Largest $G$ at $M=2$ | $n=1$ | $n=2$ | $n=3$ |
|---|---|---|---|
| Coherent, worst case | $2\sqrt{\delta(1-\delta)}$ | same | same |
| Classical, unflipped, repair allowed | $2\sqrt{\delta(1-\delta)}$ | same | same |
| Classical, original latch | $2\sqrt{\delta(1-\delta)}$ | $4\delta(1-\delta)$ | $2.598\,\delta$ for $\delta\le\frac14$, then $[4\delta(1-\delta)]^{3/2}$ |

**Theorem 5 (PROVED). For large $M$, separable instruments beat this without bound, even in the worst case.** For $n=2$ there is a separable instrument with gap $G$ and worst-case original-latch error
$$\delta=t\,[1+(M-3)c],\quad t=\frac{\sqrt{1+G}-\sqrt{1-G}}M,\quad c=\frac{2-u(G)}M ,$$
(checked for $M=2$ to 32). So $\delta\approx G/M$ at small $G$ and $\delta\to2.24/M$ at $G=1$, against $1.17/M$ for the coherent policy. **$G/\delta$ is not bounded independently of $M$.**

*Construction.* S measures in the Fourier basis and reports. Take the real vectors $\psi_{gk}$ of Theorem 1 and split each amplitude between the latches: $a_i={\rm sgn}(\psi(i))|\psi(i)|^{1/2}\phi_i$, $b_i=|\psi(i)|^{1/2}\phi_i^*$, with random local phases $\phi_i$. The product effect $|a\rangle\langle a|\otimes|b\rangle\langle b|$ acts on the equal-label space exactly as $|\psi\rangle\langle\psi|$. Averaging over $\phi$ removes everything else except diagonal terms on unequal labels, of total weight at most 1. The remainder is diagonal, so reading the two labels completes the measurement, with no error. A latch is moved from $l$ to $k$ only with weight $|\psi_{gk}(l)|=O(1/M)$, and only when the other latch already sits at $k$. The same construction for $n\ge3$ holders gives $G=1$ at $\delta=O(M^{-2/n})$ once $M$ is large enough for the weight on unequal labels to stay below 1 (checked for $n=3$, $M=4,8,16$).

This does not contradict Theorem 3. Its transcript names a target $k$ far more likely than any other slot, so $R$ is at least of order $M$.

*Upper bound (PROVED).* Restrict labels to one $+$ slot and one $-$ slot and use Theorem 4 on each such pair: $G\le\frac M2\widehat F_n(\delta)$. For $n=2$, $G\le2M\delta$, so the construction has the right power of $M$ and is within a factor 2 at small $G$.

**OPEN: LOCC for $M\ge4$, $n\ge2$, worst case.** The remainder in Theorem 5 looks like a comparison that cannot be done by messages alone, and I have no LOCC version. Known to me: LOCC reaches $\widehat F_n(\delta)$, and cannot exceed $\frac M2\widehat F_n(\delta)$. One attack, in which S first leaks a biased guess of the address and the holders drift towards it, gave only $G=O(\delta)$. Whether $G/\delta$ is bounded for LOCC is the main thing not settled.

**Average original-latch audit (PROVED).** Here LOCC is already unbounded. S measures which swap pair it is in, and the sign, and reports both. Holders apply $K_\pm$ only inside that pair. A random latch is in the pair with probability $2/M$, so $G=F_n(x)$ at $\delta_{\rm avg}=2x/M$. For $n=2$, $G/\delta_{\rm avg}\to2M$. An average audit is therefore too weak to protect records at large $M$; its worst case is still $x$.

## Q3. One untouched row

**PROVED.** With overlap $v$ between every two distinct pointers and everything else held by the coalition, $\rho_0-\rho_1=v(|\chi_0\rangle\langle\chi_0|-|\chi_1\rangle\langle\chi_1|)$. So $G_{\max}=|v|$, whatever $M$ is (times $\sqrt{1-s^2}$ for unequal classes). LOCC attains it: others measure in the Fourier basis and S makes the final test. Perfect pointers give zero.

The untouched row's own best reading error is $\delta_v=1-\big[\big(\sqrt{1+(M-1)v}+(M-1)\sqrt{1-v}\big)/M\big]^2$ for $v\ge0$ (KNOWN form for symmetric pure states), about $v$ at large $M$. For any pointers, $G=\frac2M\|B\|_1$ with $B$ the $+/-$ block of overlaps, and
$$G\le2\sqrt{\delta(1-\delta)}$$
for every readout of error $\delta\le\frac12$, by inserting the readout projectors for the two classes in $B$. Pointers that overlap only within swap pairs reach it. So an untouched original protects against the influence test at a rate independent of $M$; a handled one ($n=1$) protects only at $\sqrt{2M\delta}$.

## Q4. Entanglement needed

**Enough (PROVED).** One $n$-party GHZ state of dimension $M$, or $(n-1)\log_2M$ ebits, matches $\delta_{\rm co}(G;M)$ on the unflipped audit with a blind transcript. All but one holder measure in the Fourier basis, the last applies Theorem 1, and the state is copied back coherently (measure the difference with the shared state and announce it). For the original-latch audit, teleporting the latches in and out uses $2(n-1)\log_2M$ ebits and gives the coherent worst-case value. With dimension $K$ (even, dividing $M$), working inside balanced blocks of size $K$ gives $\delta_{\rm co}(G;K)$.

**Needed (PROVED, blind transcript).** If the shared state has Schmidt rank $K$ across a cut separating two holders, then
$$G\le1-\big[1-2\delta-\sqrt{K\delta}\big]_+^2 .$$
The step that changes is the sum over common wrong readings: it is now a trace norm of a rank-$K$ block, at most $\sqrt{K\min(e_{1i},e_{2i})}$. Matching the coherent policy at $G=1$ needs $K\ge(1-2\delta)^2/\delta\approx0.85M$, that is at least $\log_2M-0.23-o(1)$ ebits. So for two holders $\log_2M$ is right to within a fraction of an ebit, and the resource grows with the size of the record. For the original-latch audit without blindness I have no lower bound; Theorem 5 shows that a separability argument cannot give a growing one.

## What this leaves open

1. Is $G/\delta$ bounded for LOCC under the worst-case original-latch audit when $M\ge4$ and $n\ge2$? If yes, there is a gap between LOCC and separable instruments that grows with $M$.
2. Is $\widehat F_n$ exact for blind transcripts when $n\ge3$ and $M\ge4$?
3. The exact separable optimum for the original-latch audit between $G/2M$ and $t[1+(M-3)c]$.

## Checks

The script solves an SDP over all joint measurements for Q1, attacks the branch inequalities of Theorem 3 with gradient searches and random uneven slots, runs the swap protocol from its Kraus operators, checks Theorem 4's inequality by random and direct search, builds Theorem 5's instrument and verifies its completeness and worst error on every configuration, and attacks the bounds in Q3 and Q4. The $S=1$ comparison for three phases allows for the solver's $10^{-6}$ tolerance, because the law has infinite slope there.
