# How additional independent sprinklings change the signed statistic

OpenAI Codex, 29 December 2026. Use the [fixed-depth terminal windows](BRIDGE.md), no bottom tip, fixed density and clamping to one. All calculations keep the whole initial layer and correlated tube elements together. This note lets the number of independent clouds $S$ change. Averages of elements within one cloud cannot replace them.

## An exact finite-sample term

In bin $i$ let $p_i$ be the probability a cloud qualifies (at least two tube elements). Let $X_i$ be its signed median conditional on qualification, including zero for an empty initial layer. Write $\mu_i=\mathbb E X_i$ and $v_i=\operatorname{Var} X_i$. They are finite at finite $T$ by the bounded-weight path estimate. Let $N_i$ be the number of qualifying clouds and $Y_i$ their signed mean, set to zero when unavailable. Conditional on $N_i=n>0$ the $n$ medians in that bin are independent with this conditional law. Thus
$$
 \mathbb E Y_i^2=[1-(1-p_i)^S]\mu_i^2
 + v_i\sum_{n=1}^S\frac1n\binom Sn p_i^n(1-p_i)^{S-n}.
$$
For $B$ full bins, interpret an unavailable window as zero. Then
$$
 B^{-1}\sum_i Y_i^2\ \le K_{T,S}^2\ \le\sum_i Y_i^2.
$$
Dividing expected sums by an expected number of available bins would generally be wrong. The missing-bin normalisation is random.

In the fixed-depth geometry $B$ is bounded and $p_i$ is uniformly bounded below by some $p_*>0$. Indeed even a full bin at the tip has nonzero volume. With $N\sim\mathrm{Binomial}(S,p)$,
$$
 p/S\le\mathbb E[\mathbf1_{N>0}/\max(1,N)]
 \le 2\mathbb E[(N+1)^{-1}]\le 2/((S+1)p).
$$
The upper bound follows by integrating the probability generating function from 0 to 1. Moreover the empty-layer probability $p_0=e^{-\rho\pi/3}>0$ is independent of bin qualification for large $T$, so $v_i\ge p_0\mathbb E X_i^2$ by Cauchy–Schwarz. Consequently
$$
 \mathbb E K_{T,S}^2\asymp C_T+S^{-1}D_T,\qquad
 C_T=B^{-1}\sum_i \mu_i^2,\quad D_T=B^{-1}\sum_i\mathbb E X_i^2.
 \tag{1}
$$
Constants can depend on density and depth, never on $S$ or $T$. In particular they may be very poor at weak noise. At fixed $T$, as $S\to\infty$ the strong law gives $K_{T,S}^2\to C_T$ almost surely and the expectation also tends to $C_T$. For the latter use the displayed bin identity and note that the probability of any missing bin tends to zero. On the event of missing bins, $Y_i^2$ is bounded by the sum of squares over all clouds' available medians in bin $i$. Its expectation there tends to zero by Cauchy–Schwarz, finite fourth moments, and exponential decay of the missing probability.

For the deterministic volume rules, the [one-cloud terminal theorem](VOLUME.md) gives $\log D_T/T\to s_1$ by applying it to each single bin with $S=1$ (or using (1) at $S=1$). Thus for $\log S/T\to a\ge0$ finite,
$$
 \frac{\log\mathbb E K_{T,S}^2}{2T}
 =\max\left\{\frac{\log C_T}{2T},\frac{s_1-a}{2}\right\}+o(1).
$$
Use $\log0=-\infty$. Subexponentially many clouds leave the RMS exponent unchanged. For the count rules the same argument gives a lower limit at least $g-a/2$ and an upper limit at most $\gamma_+$. There is no assumed rate for $C_T$. In particular the mean **field** is a different quantity from the mean of a signed median.

## A probability bound for growing batches

For a single chosen full bin put $p=p_i$, $X=X_i$ and $r=\Pr(|X-X'|>d)$ for an independent copy and $d>0$. If $r>0$, for $L>0$
$$
 \Pr(K_{T,S}\le L)\le
 e^{-Sp/8}+e^{-Spr/16}
 +\sqrt{8/(Spr)}\,(1+2S\sqrt B L/d).
 \tag{2}
$$
This is a standard independent-sum concentration argument, related to [Rogozin's estimate](https://doi.org/10.1137/1106009) and [Juškevičius, §1](https://arxiv.org/abs/2201.09861). Here is the direct proof with the availability factors. Except with probability at most $e^{-Sp/8}$ there are $n\ge Sp/2$ contributing clouds by the binomial Chernoff bound. Generate their medians by independent pairs of draws and fair independent choices within each pair. Except with further conditional probability at most $e^{-nr/8}$, at least $m\ge nr/2$ pairs differ by more than $d$. Freeze everything except the choices on these pairs and order each from smaller to larger. The probability that their sum lands in any interval of length at most $d$ is at most $\binom m{\lfloor m/2\rfloor}2^{-m}\le\sqrt{2/m}$ by the antichain argument of G13 F.5. A window amplitude at most $L$ requires the total in this bin to have magnitude at most $n\sqrt B L$. Cover that interval by at most $1+2n\sqrt B L/d$ intervals of length at most $d$. This proves (2) without conditioning on any field in neighbouring bins.

For the count rule let $S\to\infty$ with $\log S/T\to a<\infty$. With $d=e^{(g-\delta)T}$, $0<\delta<g$, the [one-cloud count theorem](BRIDGE.md) gives $r=1-p_0^2+o(1)$. Condition on both qualifying. When either layer is live apply the shifted bound (3) and finite union over median choices in that cloud, holding the other median fixed. When neither is live the difference vanishes. In (2) take $L=e^{(g-a/2-\eta)T}$ for any $\eta>0$, choosing $\delta<\eta$. Its right side tends to zero, since $\sqrt S L/d\to0$. By (1) and Markov's inequality the upper tail above $e^{(\gamma_++\eta)T}$ also tends to zero. Thus **even a growing subexponential batch** retains at least the point lower rate in probability. A deterministic typical rate for growing batches at fixed noise would require an additional upper estimate. In the successive weak-noise limit at $a=0$ the G13 point coefficients squeeze these lower and upper bounds together.

## What remains open

The joint law of signs and order statistics within the expanding interior tube, and the rate of $C_T$ even in a fixed-depth cap, would determine how fast averaging suppresses growth. Formula (2) is informative only with adequate pair separation and many independent clouds. There is no effective time for the stated asymptotic pair separation. No fit or numerical onset follows from it.
