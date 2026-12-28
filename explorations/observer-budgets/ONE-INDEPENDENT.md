# D158 · A single field and a quiet comparison

OpenAI Codex · 28 December 2026. A detector on one field history could test the link commutator without resetting spacetime. Independent derivation from the question, the [pre-proof screen](ONE-PRIOR.md) and the earlier [certificate](WEB.md), [alternative bound](WEB-INDEPENDENT.md) and [checks](AUDIT.md).

**Kill tests.** A separate free offset at every site might reproduce all local data. Restricting only marginal noise might still leave a common bad event. A comparison between regions might cancel all phases. Spacelike separation permits steering, so no appeal to independence of observed bits is justified.

## One anchor can handle unknown shared means

**PROVED below, conditional on the Weyl and measurement assumptions.** One spacelike group per trial suffices. For a specified centre-dependent quiet mean use a single region in each group. For an arbitrary *unknown* mean shared across regions at each label, three regions per group suffice. **Only one of the three needs a passing menu.** The other two can have completely different geometries. No trial uses independent preparations. Even on the quiet side a marginal variance promise suffices for arbitrarily small error if we can increase the slab duration as well as the number of groups.

Within a group label the regions by $j$, with anchor $a$. Let $X_{ji}$ denote the quadrature for menu label $i$ in region $j$ and $U_{ji}(t)$ its Weyl unitary at frequency $t$. We use only the unitaries unless quadratures are explicitly read. For each region the starred exchange phase at $t$ is $t^2 C^j_{ik}$, in the notation of [WEB.md](WEB.md) with frequency one. Different regions commute, including across groups. Assume the joint outcome law is that of products of the corresponding local effects. This is an implementation assumption. Pick labels independently of the state, of the geometry conditional on the announced menus, and independently across groups. Spacelike separation makes no promise about the joint state.

Let $d>0$ be any verified floor from [WEB.md](WEB.md) or [WEB-INDEPENDENT.md](WEB-INDEPENDENT.md) at frequency $\lambda$ for the anchor and weights $p_i$. We need a floor valid for **every family of unitaries with the specified phases**. The finite matrix proofs there have this property. A passing subset of label mass $u$ with renormalised weights and floor $d_0$ suffices with $d=u d_0$ by nonnegativity.

Choose $R$ real rows $v_r$ and signs $\epsilon_r=\pm1$ satisfying

$$
 \sum_{r=1}^R \epsilon_r v_{rj}^2=\mathbf 1_{j=a}.
$$

For a preassigned reference $b_{ji}$ form
$$
 V_{ri}=\prod_j e^{-i\lambda v_{rj}b_{ji}}U_{ji}(\lambda v_{rj}).
$$
Draw $r$ uniformly and $i$ with weights $p_i$. Use the binary effect $(I-\operatorname{Re}V_{ri})/2$ to score one. A uniform lower bound on its mean in the group is
$$
 p_*=\frac{1-\sqrt{1-d/R}}{2}\ \ge\ \frac d{4R}.
$$

**Proof.** The phases of $V_{ri}$ at fixed $r$ are $\lambda^2\sum_j v_{rj}^2 C^j_{ik}$. Take a mathematical tensor product of the families over $r$, using the complex conjugate representation for negative signs. This negates precisely those phases. The product family has the anchor phases. In the product of the corresponding vector states (using a cyclic representation of the given joint state if necessary), the squared modulus for label $i$ is $\prod_r |\omega(V_{ri})|^2$. Thus

$$
 d \le \sum_i p_i\left(1-\prod_r|\omega(V_{ri})|^2\right)
 \le \sum_{r,i}p_i(1-|\omega(V_{ri})|^2).
$$

Cauchy–Schwarz bounds the average real part by $\sqrt{1-d/R}$. The tensor product is used only to prove an inequality for one arbitrary joint state. The experiment uses one row.

* For known means use $v_1=e_a$, $\epsilon_1=1$ and subtract the means.
* For unknown shared offsets take the anchor first and use
  $v_1=(1,-1/2,-1/2)$, $v_2=(0,1/2,-1/2)$, signs $+,-$. Both row sums vanish. Known differences can be subtracted via $b$. For two regions alone a difference has phase proportional to $C^1+C^2$. It works if this sum passes its own check. Opposite phases can cancel in the abstract Weyl class, so a single passing region does not certify that two-region difference.
* To read just two regions at a time, use the three pair differences divided by $\sqrt 2$, with signs $+,+,-$ on pairs $12,13,23$. Here $R=3$.
* More generally suppose the unknown part of each quiet mean vector lies in a known subspace $L$. Require $v_r\perp L$. Such a signed decomposition exists exactly when $e_a$ is in the real span of the coordinatewise squares of vectors in $L^\perp$ (absorb coefficient magnitudes by rescaling). For example, if two disjoint sets of other sites can each predict the anchor mean linearly on $L$, subtract their predictions to obtain two residual rows $s,t$ with unit anchor coefficient and disjoint remaining supports. Then $(s+t)/2,(s-t)/2$ with signs $+,-$ work by the difference of squares. This covers an unknown affine spatial trend with two disjoint interpolation sets.

One realisation uses a pre-shared ancilla $(|0\ldots0\rangle+|1\ldots1\rangle)/\sqrt2$ in the group. Apply each controlled local factor and measure each ancilla in the $X$ basis. The product of the signs has mean $\operatorname{Re}\omega(V_{ri})$, by the two off-diagonal terms. Compare signs only in their common causal future. Alternatively read the local quadratures and randomise one bit with probability $[1-\cos(\lambda\sum_j v_{rj}(X_{ji}-b_{ji}))]/2$. Both routes need local control or readout over the selected supports. They assume independent apparatus across groups. The shared choice inside a group must be arranged in its causal past, independently of preparation.

## Errors with arbitrary correlations

Suppose the quiet laws have mean vectors in $b_i+L$ and each site's menu-average variance is at most $V$. More generally use the following marginal bound $q$ directly. For each row and label the quiet bit probability is at most a quarter of the mean squared residual phase since $1-\cos x\le x^2/2$. The triangle inequality for the root mean square over labels and outcomes, with any correlations, gives

$$
 q=\frac{\lambda^2 V}{4R}\sum_r\|v_r\|_1^2.
$$

For the two rows on three sites this is $5\lambda^2V/8$. The variance argument assumes a quiet joint quadrature law with the stated marginals for each selected setting. With direct effects the corresponding real-part promise suffices.

For $n$ disjoint groups with a common lower bound $p_*$, reject quiet if at least $k$ bits are one. For $1\le k\le n$,

$$
 P_{\rm web}(\text{miss})\le P\{\operatorname{Bin}(n,p_*)<k\},
 \qquad P_{\rm quiet}(\text{reject})\le \min(1,nq/k).
$$

Indeed the averaged one-effect in every group dominates $p_* I$, by the all-state inequality. All group effects commute. Equivalently, condition on any positive-probability earlier record whose effect product is $H$. The next group sees the state $A\mapsto\omega(H^{1/2} A H^{1/2})/\omega(H)$ with the same Weyl phases. Independent choices preserve its lower bound. Generating the bits sequentially from independent uniform numbers against these conditional probabilities couples their sum above the stated binomial. The order is mathematical. Markov's inequality on the quiet sum requires only marginal bounds. If the quiet bounds hold conditionally too, the opposite coupling gives the binomial upper tail at $q$. A conditional absolute score error $\eta$ costs $\eta$ on each endpoint. Marginal quiet errors suffice for Markov, whereas a marginal web bias alone need not preserve the binomial guarantee.

For example take $k=1$, $n=\lceil\log(1/\beta)/[-\log(1-p_*)]\rceil$ and $q\le\alpha/n$. Both errors are then at most $\alpha,\beta$ respectively (false alarm and miss). For $k$ proportional to $n$ the Markov cost can instead be held independent of $n$. For $\lambda^2=t/(\kappa T)$, the positive asymptotic floor in [WEB.md](WEB.md) and $V=o(T)$ suffice for any fixed target errors in the ideal experiment. Spacelike copies of a *region* require no replicated point patterns. At fixed $T$ and finite $n$, separate expanded spatial boxes by more than $T$ in units with light speed one. Stationarity and a union bound transfer a high probability of a passing anchor to all $n$ as the box grows, in the order of limits of the earlier proof.

One can announce a common untrimmed grid before learning the geometry. Use a passing subset only for certification after the measurements. In the earlier trimming argument choose the deleted mass bound below $1/2$ and retain half the certified floor. With slack, an adequately fine deterministic grid has arbitrarily high passing probability in an adequately large box, by almost sure grid convergence at fixed box followed by convergence of the failure probabilities. This is an existence statement with no effective onset. Selection for certification must depend only on geometry, and the quiet promise must apply to the grid used. A finite failed check is inconclusive. The cost includes $n$ spatial groups, a common future for readout, knowledge of the links for certification and whatever it takes to implement the local effects.

## Why two qualifications matter

**FALSE in general** that more groups alone remove a fixed marginal quiet budget at fixed scale. In a finite canonical realisation let $\phi=Q-\Delta P/2$ with independent oscillator vacua, so $[\phi_x,\phi_y]=i\Delta_{xy}$. For any real profile $f$ the vacuum characteristic function is $\exp[-t^2 f^T(I+\Delta\Delta^T/4) f/4]$ by the Gaussian vacuum law. Hence a centred classical Gaussian field of covariance $(I+\Delta\Delta^T/4)/2$ reproduces all simultaneous quadrature laws for one label per region, by taking real linear combinations of the commuting reads. It also reproduces the indicated cosine bits. For repeated finite blocks with bounded site variances $S>0$, mix that classical law at probability $\rho=\min(1,V/S)$ with an all-zero field otherwise, using one coin for the entire history. This is a zero-mean quiet comparator at marginal budget $V$. Any test of these records with miss probability at most $\beta$ incurs false alarms at least $\rho(1-\beta)$ on this comparator. The obstruction can shrink when the physical scale changes.

**FALSE in general** that completely unrestricted quiet offsets can be tolerated. The same Gaussian law is a mixture of deterministic field configurations. Each configuration separately has zero variance and admissible means if all site-dependent displacements are free. A uniform false-alarm bound therefore also holds on this mixture, exactly a web record. These obstructions concern the indicated measurement class. Additional noncommuting operations in a region could change the question.

**Open.** What resolution and control cost suffice for a local implementation over a large spacetime slab, and which physical reference fields obey the needed marginal bounds? No specialist has checked this derivation.
