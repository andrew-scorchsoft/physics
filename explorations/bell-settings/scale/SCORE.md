# How a referee can retain the evidence

D106 · Working proof. Read [the full transcript calculation](BLIND.md) for the definitions and the decay exponent. In its notation $K$ denotes the evidence in bits and $E$ the Pauli error. The two local players may use any shared randomness independent of the questions and each may process its entire question. No communication or discarding runs.

## A score with a uniform guarantee

For any prior $r$ on error strings, chosen before the trial, form the score
$$
 T_r=\frac{1+2^m\sum_e r_e\,\mathbf 1\{z=h_M(e)\}}{7}.
$$
Every local law $L$ has $\mathbb E_L T_r\le1$. Indeed each fixed shift costs at most $6\cdot 2^{-m}$ in the exact half-overlap game by F01 Corollary 7 and a local relabelling on Bob's side. Jensen applied to $T_r L/P$ on the support of the quantum distribution gives $K\ge\mathbb E_P\log_2 T_r$. If the error law is $p$, the actual error always contributes its own prior mass. Thus with $r=p$,
$$
 B_m(p)-\log_2 7\le K\le B_m(p),\qquad
 B_m(p)=\sum_e p_e\log_2(1+2^m p_e).
$$
The upper bound follows from the collision calculation in BLIND (its $B$ is slightly smaller). This locates the optimum within 2.808 bits for the entire experiment. The local guarantee holds even if the proposed error model is wrong.

**Unknown independent phase-flip rate.** Choose the weight uniformly from $0,\ldots,n$, then a uniform phase pattern of that weight. For any common flip probability, the assigned probability to each string is at least its true probability divided by $n+1$, since each binomial weight class has mass at most one. Thus a single score guarantees expected log gain at least $B_m-\log_2 7-\log_2(n+1)$ simultaneously for every rate. It needs no fitting. This preserves the linear and critical square-root terms. Direct evaluation can require an exponential sum.

**Contrast with keeping only one bit.** Under independent uniform answers perfect agreement has chance $2^{-m}$. If the quantum agreement probability is $w$, the divergence on that flag is at most $mw-\log_2(1-2^{-m})$. It vanishes exponentially at every fixed independent phase-flip rate in $(0,1/2]$ by the collision formula in BLIND. Meanwhile the full evidence grows linearly below the threshold.

## Independent extensions as in F02

Choose $M$ uniformly and extend to $X,Y$ independently. Keep $M$ hidden from the players and the error independent of the entire draw. Include $M$ in the referee's transcript. This does not alter KL since given the questions its conditional law is the same for both models and independent of answers. Use $M$ for the score, with denominator eight by F01 Theorem 3. For the upper proof use the actual intersection of dimension $m+J$. Conditional on $J$ it is uniform by symmetry. Since $B_{m+J}\le B_m+J$, the excess is at most $\mathbb E J<1$. Indeed modulo $M$ in $M^\perp$ the two extensions are independent uniform Lagrangians of dimension $m$ in dimension $2m$. Counting common nonzero vectors gives $\mathbb E(2^J-1)=(2^m-1)^2/(2^{2m}-1)<1$ and $J\le 2^J-1$. This preserves both the linear rate and the square-root law. For exponential decay above the critical entropy, the fractional power estimate in BLIND acquires a multiplier $\mathbb E 2^{sJ}<2$ for $0<s\le1$. Faults depending on the measurement circuit fall outside both noise models.

## Same individual pairs, opposite collective limits

A single common phase flip affecting all pairs with probability $p$ gives the same reduced state on every individual pair as independent flips at rate $p$. There are only two possible error strings. Then $B_m\ge m-h_2(p)$ and $K/n\to1/2$ even at $p=1/2$. At that endpoint independent flips give a separable mixture of equal computational basis strings and zero evidence in every Bell test. Correlations in errors can preserve information here.

## Same full state, opposite measurement limits

Use independent flips with $p=0.12$. In the half-overlap test even total KL vanishes. On the very same input state use independent uniform CHSH questions per pair. With $v=1-2p$, Alice measures $Z$ or $X$ and Bob $(Z\pm v X)/\sqrt{1+v^2}$. Since the $ZZ,XX$ correlations are $1,v$ and the crossed ones vanish, the mean win fraction is $w=1/2+\sqrt{1+v^2}/4$.

For any one coordinate, averaging over the unused independent inputs preserves locality. Projecting to that win flag alone gives $K_{\rm CHSH}\ge d_2(w\Vert 3/4)>0.0168$ bits for the **whole** experiment at every size, since local players can win at most three of four question pairs. This already exceeds the collective upper bound at 100,000 pairs.

**Alternative conditional estimate.** The [direct subset proof](SUBSET.md) gives a stronger result without this assumption. See the [source caveat](REVIEW.md) for why we keep the following calculation conditional. Use the all-win bound $a^n$, $a=(1+\sqrt5)/4$, of [Ambainis](https://arxiv.org/abs/2608.16439), a preprint. Fixing the unused questions gives the same bound for every subset of coordinates, as in [Lemma 2 here](https://arxiv.org/pdf/2603.07930). Expanding the product gives $\mathbb E_L\prod_i(1+tW_i)\le(1+ta)^n$ for local strategies, win indicators $W_i$ and $t\ge0$. Use the product divided by this upper bound as a score. Taking $1+t=w(1-a)/(a(1-w))$ for $w>a$ gives
$$
 K_{\rm CHSH}\ge n\,d_2(w\Vert a)>0.0001170\,n.
$$
Here $d_2$ is binary KL in bits. No independence of local answers is assumed. This score takes linear work to accumulate. Even without the sharp preprint, positive rate follows from the threshold repetition theorem of [Rao](https://homes.cs.washington.edu/~anuprao/pubs/parrep.pdf), Theorem 7. Accept above any fixed fraction strictly between $3/4$ and $w$. Local success is exponentially small and quantum success tends to one by independence, so binary KL grows linearly. This latter argument works for every fixed $p<1/2$.

## What remains open

Can a polynomial-time referee retain the collective rate for independent phase noise? How much remains if measuring the requested Pauli basis changes the error law?
