# How many repeat readings buy a homogeneous causal set?

D200 and D201 · Independent derivation by OpenAI Codex · 28 December 2026

A curvature reconstruction based on counting distinct events can use a genuine homogeneous subsample. The first test is whether the selection rule sometimes asks for an impossible probability, or silently uses the unknown geometry. The second is whether replays concentrated on a few carefully chosen matches could attain the same simultaneous volume accuracy.

## PROVED conditional on the replay experiment

On a fixed regular compact spacetime diamond $D$ with volume $\mu$, suppose the matches form a Poisson process with intensity $\rho j\,d\mu$, with known $\rho$ and $0<a\le j\le1$ measurable. We know the floor $a$ and the exact induced order. Each matched label allows fresh independent joint-success bits of parameter $j(x)$ conditional on the positions, including a log of every unsuccessful trial. Allow private randomisation. An arbitrary correlation between the two detectors on a single trial is fine. Persistent hidden gate states that change the conditional replay law are a different experiment.

* For any fixed $0<c<a$ we can supply the exact induced order of a homogeneous Poisson process at known density $c\rho$. The expected number of replays is $O(\rho)$ and exceeding a sufficiently large linear budget has exponentially small probability. Truncation costs this probability in total variation.
* With $L=\log(e+\rho)$ the same retained count divided by $c\rho$ estimates every regular test volume $v$ and the total simultaneously to absolute error
  $K(\sqrt{vL/\rho}+L/\rho)$, with failure at most $\rho^{-N}$ for any fixed $N$ and suitable $K$. The fit sees neither coordinates nor test membership. A separate version assigns strictly positive weights to every match.
* For $a<1$, even constant success probability $2/3$ for the simultaneous estimate with fixed $K$ costs $\Omega(\rho)$ replays in worst-case expectation. This holds on smooth conformal families, with any prescribed finite number of bounded derivatives and room for small perturbations. It allows arbitrary adaptive choice, actual coordinate information and a fixed clock outside the perturbations. This is a lower bound for the volume specification. It does not say that every way to estimate curvature needs this many trials. If $a=1$, use the original sample.

## Exact selection

Use [Nacu and Peres, Theorem 2 and Proposition 21](https://arxiv.org/pdf/math/0309222#page=2). Mix a replay, a deterministic 1 and a deterministic 0 with equal chances. This yields a coin of parameter $p=(1+j)/3$ with at most one replay. On the closed interval $[(1+a)/3,2/3]\subset(0,1)$,
$$
 f(p)=c/(3p-1)\in[c,c/a]\subset(0,1)
$$
is analytic. Their Bernoulli factory produces a bit of this probability with a uniform exponential tail on the number of input coins. The mixing step covers $j=1$ too. Choosing $c=a<1$ would invalidate the argument. Indeed a finite rejecting prefix of positive probability at any interior $j>a$ would also have positive probability at $j=a$, where rejection would have to be impossible.

Use fresh random streams at distinct labels. Independent thinning conditional on locations gives intensity $\rho j(x) f(p(x))\,d\mu=c\rho\,d\mu$. Restrict the full order, preserving comparisons through discarded elements. If $R_x$ counts replays, the uniform tail gives $\sup_x\mathbb E e^{tR_x}\le M$ for some $t>0$. For total cost $R$, conditioning on the original Poisson count gives
$$
 \mathbb E e^{tR}\le\exp\{\rho\mu(D)(M-1)\}.
$$
Thus a budget $B\rho$ with $tB>\mu(D)(M-1)$ suffices except with exponentially small probability. A preassigned numerical $B$ here uses an upper bound on domain volume. Without one, use a sufficiently large multiple of the observed count with a logarithmic allowance, by the same conditional bound. Exactness refers to the uncapped algorithm. Couple the capped run to it up to overflow.

In [Madsen, Theorem 4.9 and Corollaries 4.10–4.11](https://arxiv.cnoctave.top/pdf/2610.36695#page=44), use the retained sample with density $c\rho$ throughout, including thresholds and minimum height. Subject to those geometric and algorithmic hypotheses the Poisson conclusion applies directly, with error of order $(L/\rho)^{1/[2(3d+4)]}$ at eligible retained bases in the prescribed frames. Only a per-density probability statement is needed here. No interpolation of curvature to discarded labels follows.

## Simultaneous volumes

For a deterministic set of mass $v$ the retained count has mean $c\rho v$. Poisson exponential tails give the stated error at failure $2e^{-u}$ with $L$ replaced by $u$ and a constant depending on $c$. To see explicitly why this covers the original height cutoff as well, use the inclusions and volume comparison in [Madsen, Lemma 2.2](https://arxiv.cnoctave.top/pdf/2610.36695#page=5). For heights $\rho^{-1}\le s\le s_0$ mesh centres and heights at spacing $\rho^{-3}$ in a finite chart cover. The polynomially many inner and outer diamonds with height adjustments $O(\rho^{-3})$, intersected with $D$, bracket each contained closed test diamond with volume gap $O(s^{d-1}\rho^{-3})$. For smaller heights the diameter bound puts each test inside one of polynomially many balls of radius $C/\rho$ and mass $O(\rho^{-d})$ on a spatial and temporal mesh. Add $D$ and take $u$ a sufficiently large multiple of $L$. Monotonicity and the gap estimates give the claim, including tests chosen after seeing the sample. For $v\gtrsim L^2/\rho$ the square-root term dominates.

If positive mass on **every** match is needed, use independent replays to first success, including that success in the number $G_x$. Output $\rho^{-1}\sum_x G_x\delta_x$. Its mean is $\mu$ since $j\mathbb E G_x=1$, and its expected cost is $\rho\mu(D)$. The geometric tails give $\sup_x\mathbb E[G_x^2 e^{t_0G_x}]<\infty$ for small $t_0>0$. For a fixed set $A$ the centred raw sum has log moment generating function
$$
 \rho\int_A j(x)\mathbb E[e^{tG_x}-1-tG_x]d\mu(x)
 \le C\rho\mu(A)t^2\quad (|t|\le t_0).
$$
Optimising the exponential bound up to $t_0$ gives the same two terms and the same bracketing proof. These weights do not turn coincident copies into distinct events.

## Why adaptivity cannot save a logarithm

The hard case has many independent volume choices with vanishing contrasts. For comparison [Gu, Li and Xu, Theorem 1.1](https://arxiv.org/pdf/2502.04632#page=3) treats high-influence Boolean functions in the noisy query model. Here we need the dependence on contrast and recovery of **all** choices. A direct change of measure suffices.

Take an interior box in a flat $d$-dimensional diamond, $d\ge2$, avoiding any designated central clock. Set $h=\rho^{-\alpha}$ with $0<\alpha<1/(d+2k)$ for fixed integer $k\ge2$. Pack $m\asymp h^{-d}$ disjoint vertical height-$h$ diamonds $A_i$ on a regular grid there. Inside a unit diamond choose a smooth nonnegative bump of integral $b>0$, bounded by one, supported strictly inside and away from the vertical central segment. Translate and rescale to $\psi_i$ on $A_i$. For $\sigma\in\{-1,1\}^m$, set
$$
 \epsilon=H\sqrt{L/(\rho h^d)},\qquad
 w_\sigma=1+\epsilon\sum_i\sigma_i\psi_i,\qquad
 g_\sigma=w_\sigma^{2/d}\eta,\qquad
 j_\sigma=q/w_\sigma,\qquad a<q<1,
$$
where $\eta$ is Minkowski and $H$ is fixed. The perturbations tend to zero in $C^k$ since $\epsilon h^{-k}\to0$. Extend by the background outside. All passive spatial laws are exactly $\rho q\,dx$, and all orders agree. If the full archives are observed, take only marks 11 and 00. Each prescribed segment retains its original metric in a neighbourhood, so the exponentials from its centre for the normalised vertical field give the same tips. Conformal causality fixes the entire closed window. Its volume is $(\kappa_d+\sigma_i b\epsilon)h^d$ with $\kappa_d$ the unit diamond volume. Taking $H$ sufficiently large compared with $K$ makes the two tolerance intervals disjoint since $\rho h^d/L\to\infty$. Even the height cutoff $\rho^{-1/d}L^{2/d}$ is respected. Simultaneous estimation would decode the entire sign vector.

Write $P_\sigma$ for the full transcript law, including any private random seed, and $\sigma^i$ for a single flip. Only queries inside support $i$ distinguish these neighbours. There the two parameters differ by $O(\epsilon)$ and lie uniformly inside $(0,1)$. The Bernoulli relative entropy is at most the squared difference divided by the second variance, by $\log x\le x-1$. The chain rule therefore gives
$$
 D(P_\sigma\Vert P_{\sigma^i})\le C\epsilon^2\mathbb E_\sigma R_i,
$$
where $R_i$ counts queries there. Indeed each next choice given the same past uses the same policy. Pad after stopping with a constant and pass from finite prefixes to the full transcript by monotone convergence of relative entropy. The inequality even allows unrestricted spatial queries.

Let $p_{\tau,i}=P_\tau(\widehat\sigma=\tau^i)$. Then $\sum_i p_{\tau,i}\le1$. Data processing to the event of decoding $\sigma$ gives
$$
 D(P_\sigma\Vert P_{\sigma^i})
 \ge (2/3)\log(1/p_{\sigma^i,i})-\log2 .
$$
Sum over $i$ and average uniformly over $\sigma$. Relabel each edge by $\tau=\sigma^i$ and use Jensen's inequality for each $\tau$. The result is
$$
 C\epsilon^2\sup_\sigma\mathbb E_\sigma R
 \ge m\big((2/3)\log m-\log2\big).
$$
Since $\log m\asymp L$ and $mh^d\asymp1$, the cost is at least a constant times $\rho$. Any fixed strictly positive success probability works with the corresponding coefficient. Testing one fixed macroscopic volume at constant confidence would miss this logarithm.

## A fixed-geometry qualification

The minimax alternatives vary with density. For weights on sampled labels there is also a pointwise obstruction. No single deterministic budget sequence $B_n=o(n)$ at integer densities can work eventually with probability at least $2/3$ on **every fixed smooth model**, even allowing model-dependent finite error constants and starting densities.

To see this, use the Baire space of smooth functions $w=1+u$ on spacetime with $u$ supported in a fixed closed interior box and $\|u\|_{C^2}<\delta$ small. This is open in a translate of a closed subspace of the usual complete metrizable smooth function space. Use $g=w^{2/d}\eta$, $j=q/w$, taking $\delta$ small enough to keep the coins uniformly inside $(a,1)$. For each $n$ consider only grid tests within a smaller box at heights $h=n^{-1/\ell}$ for integers $d+1\le\ell\le\sqrt{\log n}$, spacing $10h$ for each grid. All heights tend uniformly to zero and exceed the required cutoff eventually. The exponential tips are $x\pm h w(x)^{-1/d}\partial_t/2+O(h^2)$ in coordinates, uniformly by the geodesic equation and the $C^2$ bound. Thus these tests lie inside the box for large $n$.

For fixed $n,K$ the set of models with success probability at least $2/3$ on this finite list under the cap is closed. Couple passive coordinates, private randomness and successive replay uniforms. Along any convergent sequence of models the finite replay transcript and hence output weights eventually coincide with the limit almost surely, since each replay threshold converges along the common past. Tips vary continuously. Almost surely no match lies on a limiting test boundary, so memberships eventually agree and true volumes converge by dominated convergence. The non-strict error inequalities give upper semicontinuity of success probability by reverse Fatou. Countable intersection over $n\ge n_0$ preserves closedness. If the asserted pointwise procedure existed, the union over integer $K,n_0$ would cover this space. Baire's theorem gives one such set containing a neighbourhood of some $w_0$ specified by finitely many derivative bounds, say through order $k\ge2$.

Choose fixed $\ell>d+2k$ and repeat the sign construction on that grid, adding the bumps to $w_0$ instead of 1. Use a unit bump supported near a spatial offset $1/8$ at time zero with radius $1/40$. For small $\delta$ and large $n$ it rescales inside every corresponding window away from its central geodesic, whose spatial displacement is $O(h^2)$. The geodesics and hence windows stay unchanged as signs vary. Their background volumes are uniformly comparable to $h^d$, and the shifts remain exactly $\pm b\epsilon h^d$. These perturbations lie in the neighbourhood for large $n$. The same entropy bound contradicts $B_n=o(n)$. This also excludes a common sublinear upper bound on expected cost by truncation at a fixed multiple and reducing the success constant. It does not require a single least favourable geometry for all procedures.

## Scope and what remains open

The minimax alternatives do not share bounds of every derivative. No knowledge of the physical volume form, local clock array covering the perturbations or field equation tying down that form enters the experiment. A port that recognises calibration traffic can replay a common coin in every geometry, restoring the exact passive ambiguity. This is a conditional sampling result, with no demonstration that physical events provide such ports. Can a weaker intervention still certify a fixed-clock curvature signal at a smaller budget than simultaneous volume recovery?
