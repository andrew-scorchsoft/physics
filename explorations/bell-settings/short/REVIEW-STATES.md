# D50 · Review of the entropy and shared-information extensions

27 December 2026 · Independent AI-assisted mathematical check. No specialist review.

**Verdict.** I found no mathematical defect in [STATES.md](STATES.md) through (B) as of `c6d40ab`, or in its input [SHARED.md](SHARED.md) as of `a031c1c`, assuming [the main proof](PROOF.md). I checked the sampling argument separately, taking F01 Theorem 10 as given. The final section below proposes a further bound that removes the growing cost of the Schmidt classes. See [the subsequent independent check](CONSTANT-CHECK.md).

## What could have broken the proof

* Reversal could change the tilted law, or the first step could charge the entropy of one whole question. I checked the step weights also when the two marginal laws differ, some pairs never occur and the path has only two steps.
* A Schmidt decomposition into maximally entangled pieces might only control a mixture. Large rank at fixed entropy could then hide an uncontrolled contribution from coherent cross terms. I checked both uses of the decomposition, including score zeros and arbitrarily small positive block weights.
* The sampled game might reveal a list index, or a local strategy could adapt to the published list. I checked that the referee keeps the index private and the probability bound is uniform over strategies.

## Shared information

Let $f_i=I_P(Z;X_{i+1}|X_i)$, $g_i=I_P(Z;X_i|X_{i+1})$. The reference transition and its reverse satisfy detailed balance between the two marginal vertex measures. Multiplying these identities along an even path shows that its probability equals that of its reverse, including paths crossing the same edge multiple times. The reversal preserves the endpoint modulus and the product of the scores in Alice–Bob order. For $L>0$ this proves equality of the first and last mean log scores. If $L=0$, the desired moment vanishes by (3).

The projection to the initial pair of settings costs $D_1$. For later transitions, conditioning on the setting history instead of just its last setting costs at least $f_i$ by the chain rule, since that history includes $Z$. Thus $\sum_{i=1}^{t-1} f_i\le D_0-D_1$. Also $g_i-f_i=I_P(Z;X_i)-I_P(Z;X_{i+1})$. Under $\mu\le2^u\nu_X\nu_Y$, this gives
$$
 \sum_{i=1}^{t-1}(f_i+g_i)\le D_1+u+2(D_0-D_1)\le u+2D_0.
$$
Counting the last term again at most doubles the bound. This works for $t=2$ when there is only one surviving term. The other costs in (5) are at most $2D_0+k$ separately for each edge, by (6)–(7). The average therefore has coefficient $2+4/t$ on $D_0$, leaving $2k/t$ on the left after cancellation. The consequence needed in STATES is the inequality **before** Jensen,
$$
 (2t+4)\log\mathbb E_{\mu p}[s F^{1/(2t+4)}]\le1+2u/t .
$$
It holds for every admissible score, including after local refinement, and every integer dimension. Jensen costs $(t+2)(\log d-M)$, as stated in (A).

For the information density $\ell$, integrating $-z\log_2 z$ for $0<z<1$ against the product law costs at most $1/(e\ln 2)$. A class of weight $p_j$ has density ratio at most $2^{j+1}/p_j$ against the original product law. This adds $H(J)$ to the average exponent. Choosing an independent shared class for the local mixture costs another $H(J)$ in divergence. These charges occur in different places in (S) and (B). Neither player needs access to the true class. Zero-weight classes can be discarded.

**Sampling.** In [F01 Theorem 10](../../../papers/foundations/foundations-01/conspiracy.tex), the referee multiplies a uniform sign vector by an independent random sign pattern. Both vectors induce marginally uniform cosets, each with $d$ answers. Replacing hidden acceptance choices by conditional probabilities is valid for both models. With $N=md/8$ draws the union bound on excessive degree is $(2/d)(e/4)^d$. The union bound on excessive classical success is at most $\exp((2\ln 2-8)mn)$ for large $n$, since $N\tau\ge8mn$ and $e\omega/\tau\le e^{-1}$. Repeated edges can only reduce the number of distinct partners. The variance bound for the fixed quantum strategy is $1/(4N)$. Finally $D_2(w'\Vert q')\ge w'\log(1/\tau)-1$ for the empirical quantum success $w'$ and any local success $q'\le\tau$. This gives the stated rate. The sampled list provides no short marginal descriptions.

## Rank and coherence

Write $A=2t+4$, $B=1+2u/t$, $r=(t+3)/(3(t+2))$. On the positive-overlap support,
$$
 (sF^{1/A})^{2/3}(F/s^2)^{1/3}=F^r .
$$
Dividing the probability formula by $s^2$ leaves dimension times the product law, restricted to a subset. Nonnegativity and the local score bound give the second Hölder factor. Compressing a POVM preserves its sum on the subspace. Refining labels and giving all sublabels their old score preserves the local mean bound.

The coefficient of $|ii\rangle$ in the sum of entangled vectors is $\sum_{j\ge i}(c_j-c_{j+1})=c_i$. Apply $T^{1/2}$ before taking norms. The $j$th norm contributes $j^{1/6}$ on top of the factor $\sqrt j$. Summation by parts therefore yields increments of $j^{2/3}$. Their squared sum is at most $\int_0^d(4/9)x^{-2/3}\,dx=(4/3)d^{1/3}$. Squaring costs $4/3$ once.

For the second use, $\sigma=\sum q_j|\psi_j\rangle\langle\psi_j|$ has the entire pure vector in its support, including its relative phases. In the orthonormal block basis,
$$
 D(|\psi\rangle\langle\psi|\Vert\sigma)=-\langle\psi|\log\sigma|\psi\rangle=-\sum p_j\log q_j .
$$
Measuring the joint POVM $\{\mu(x,y) M_{a|x}\otimes N_{b|y}\}$ gives exactly $P,Q$. The comparison state need not be local. Classical nonnegativity of divergence to the probability law $Z(F')^r Q$ then yields the variational inequality in §2. In particular the two $\log Z$ terms cancel **before** taking the limit, even when some unregularised moments vanish. The score stays positive on the finite target support. Tiny block weights and huge, finite Schmidt ranks cause no limiting interchange.

The coefficients after dividing by $r$ are $2/(3Ar)=1/(t+3)$ and $1/(3r)=(t+2)/(t+3)$. The class rank bound costs at most one extra bit after this division. Both remaining logarithms have multiplier $1/r\le3$. The geometric bound is valid also at zero entropy, when the class is fixed. For a mixed state the same measurements and setting law apply to every component. Mixing local comparison models gives convexity, and the remaining entropy dependence is increasing and concave, so taking the infimum indeed gives entanglement of formation for the whole input.

For $I\le CS$, division by $S$ at fixed $t$ gives the stated rate. At deficit $O(\log S)$ and $I<S^2$, the sum of that deficit and the additive terms outside the fraction is $O(\log S)$. Taking $t$ even near $cS/\log S$ with sufficiently small fixed $c$ leaves $2(a+1+h)/t\ge S/2$ for large $S$. This recovers the claimed order.

## What the literature covers

I searched arXiv and indexed full text, the web and indexed GitHub and Zenodo records, including recent December results, for combinations of statistical strength, relative entropy of nonlocality, entanglement of formation, input distribution, entropy of questions, positive Bell functionals, Schmidt rank, truncation, fractional moments and interpolation. I also searched for later uses of the decomposition of Junge and Palazuelos and the entanglement tests below. This supplements the [broader search](FINAL-SEARCH.md). I found no earlier example in the sources checked of a superlinear cost in mutual information between the settings at evidence approaching the entanglement of formation. That assessment could change with a general simulation theorem under different terminology.

* [Junge and Palazuelos, §4.2, Lemma 5.6 and Theorem 5.7](https://arxiv.org/pdf/1007.3043) already use maximally entangled components and positivity. Their comparison loses a factor $4\log d$ for positive functionals. Their low-entropy examples concern violation ratios. The extra ingredients here are the dimension-dependent fractional moment and a bound on the mean log score.
* [Horodecki and Murta, Theorem 2 and Appendix A](https://arxiv.org/pdf/1407.6999) bound asymptotic relative entropy of nonlocality by relative entropy of entanglement. [Sun et al., (4), Theorem 1 and Table 1](https://arxiv.org/pdf/2312.02588) relate distances from local correlations to distances from separable states. The direct bound $E\le E_R$ also follows immediately by measuring a separable competitor. It can be stronger for mixed states. On a pure state it gives the same ceiling at every setting budget.
* [Arnon and Yuen, Theorems 1–2](https://arxiv.org/pdf/1712.09368) certify linear entanglement of formation in threshold repetitions and give an entanglement-cost bound from game advantage. [Ercan, Theorem A](https://hexagonmath.org/pdf/2612.05407v1) studies increasing entanglement cost at shrinking failure probability in a fixed game. Its binary Bob answer alone caps the present evidence at one bit by the product comparison.
* [Corollary S1 and (S83)–(S84) of the study on conversion without communication](https://zga-arxiv.unionpdf.com/pdf/2612.36987) compare optimal game values with arbitrarily many pure-state copies. This removes the resource budget relevant here. [Dinitz, Kortsarz and Raz, Lemma 2.1](https://arxiv.org/pdf/1203.0224) already use edge sampling and control of every classical labelling.

## Further bound proposed for independent checking

The logarithmic Schmidt-class term in (B) appears removable. This is **a separate argument**, outside the verdict above. It applies directly to the coherent vector. With $\mu\le2^u\nu_X\nu_Y$ put
$$
 \alpha=\frac{t+2}{t+3},\qquad \beta=\frac{B}{t+3}.
$$
I obtain
$$
 E\le\beta+\alpha(S+6+4\sqrt3/\ln 2)\le\beta+\alpha(S+16). \tag{C}
$$

Use the optimal score and the isometry $V$ whose transcript component is $\sqrt{\mu(x,y)}(M_{a|x}\otimes N_{b|y})^{1/2}$. Thus $\|(V\psi)_z\|^2$ is the transcript probability at $z$. Let $W=(\log F-\beta)/\alpha-6$ act diagonally on these components. Set $W=-\infty$ at score zeros and use $2^{W/6}=0$ there. The target assigns these zeros no mass. Since $r=1/(3\alpha)$ and $r\beta/2=B/(3A)$, the maximally entangled moment in STATES §1 gives
$$
 \|2^{W/6}V\Phi_j\|\le j^{1/6}/2 .
$$

With the Schmidt amplitudes in decreasing order let $R=\log i$ with probability $c_i^2$. Then $\mathbb E R\le S$ as $ic_i^2\le1$. For $y\ge0$ let $v_y$ be the unnormalised part of $\psi$ with $i\le 2^y$, and $P_y$ the projection onto outputs with $W>y$. We have
$$
 \Pr(W>y)-\Pr(R>y)
 =\|P_yV\psi\|^2-\|V(\psi-v_y)\|^2
 \le 2\operatorname{Re}\langle P_yV\psi,P_yVv_y\rangle
 \le 2 a_y b_y ,
$$
where
$$
 a_y=2^{-y/6}\|2^{W/6}Vv_y\|,\qquad
 b_y=\|P_y2^{(y-W)/6}V\psi\|.
$$
In $b_y$ the multiplier is defined only on $W>y$ and is zero elsewhere. The first inequality drops $-\|P_yVv_y\|^2-\|(1-P_y)V(\psi-v_y)\|^2$. Thus even constructive interference is charged.

Integrating in $y$ at each output gives $\int_0^\infty b_y^2\,dy\le3/\ln 2$. For $a_y$, set $c(x)=c_i$ on $(i-1,i]$, zero beyond the rank. Apply the summation-by-parts step of STATES §1 to the truncated vector, stopping before the last Cauchy–Schwarz step. Since the increments are integrals of $(2/3)x^{-1/3}$,
$$
 a_y\le\tfrac13 2^{-y/6}\int_0^{2^y} c(x)x^{-1/3}\,dx .
$$
Consequently, with $z=2^y$,
$$
 \int_0^\infty a_y^2\,dy
 \le\frac1{9\ln 2}\int_0^\infty z^{-4/3}
       \left(\int_0^z c(x)x^{-1/3}\,dx\right)^2 dz
 \le\frac4{\ln2}.
$$
Indeed the square is at most $6 z^{1/6}\int_0^z c(x)^2 x^{1/6}\,dx$ by Cauchy–Schwarz. Interchange the nonnegative integrals and use $\int_x^\infty z^{-7/6}\,dz=6x^{-1/6}$ and $\int c^2=1$.

Integrating the tail difference therefore gives $\mathbb E W\le \mathbb E W_+\le S+4\sqrt3/\ln2$. This proves (C) for pure inputs. Convexity gives the same affine bound for mixed inputs.

One can also replace the setting-class entropy by a constant at the cost of doubling the leading input coefficient. Use $J=\lfloor\ell_+/(a+1)\rfloor$. Its mean is at most one, so comparison with $2^{-j-1}$ gives $H(J)\le2$. The average conditional domination exponent is at most $(a+1)(\mathbb E J+1)+H(J)\le2a+3$. Mixing as in SHARED gives
$$
 E\le 2+\frac{1+2(2a+3)/t}{t+3}+\frac{t+2}{t+3}(S+16).
$$
For $\Delta=S-E=o(S)$ this would imply $I=\Omega(S^2/(\Delta+1))$. Indeed $S\le(t+3)(\Delta+18)+1+(4a+6)/t$, and one may take the largest even $t\le S/[4(\Delta+18)]$ for sufficiently large $S$. This is a necessary cost. Whether such deficits can be attained, and which smaller mixed-state resource could replace formation in the cost bound, remain open.
