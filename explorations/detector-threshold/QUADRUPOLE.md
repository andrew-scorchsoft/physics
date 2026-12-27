# How large a quadrupole can the cube detector tolerate?

D80 · 27 December 2026 · Working proof for review · [Prior work](PRIOR80.md)

Use the [cube experiment](LOCATION.md), its logarithmic band $X=T/L\asymp\log T$ and its **nominal** count tables and normalisation. Change the Poisson intensity on the causal hull to
$$
 \rho(1+sQ),\qquad Q(y,z)=4(z^2-y^2)
$$
in transverse window coordinates. Write $S_s,\mu_s,\sigma_s$ for the reading, mean and standard deviation. Let $U=|s|$. All limits below take $T$ to infinity. Constants may depend on the fixed separation and band.

**Stability estimate.** If $U=o(X^{-11/4})$ then
$$
 |\mu_s-\mu_0|\le C U,\qquad
 |\sigma_s/\sigma_0-1|\le C U X^{11/4},\qquad
 (S_s-\mu_s)/\sigma_0\ \Longrightarrow\ \mathcal N(0,1).
 \tag{1}
$$
In particular at any fixed offset from the homogeneous unit-noise crossing one can still centre at the original mean. The limiting recovery probability there is unchanged. Far below the crossing the mean estimate alone need not be small in units of noise. In the score convention of [D78](DENSITY.md), the sufficient range here is $|a|=o(L^3 X^{-3/4})$ because $\sqrt\rho=L^3X^2$. It includes every relative change $O(L^{-\delta})$ for fixed $\delta>0$. The power $11/4$ is a bound from the proof. It does **not** locate the first effect.

**Follow-up.** The conjecture at the end of this note is now treated in [the joint response proof](RESPONSE.md), including its dependence on the receiver gain. This earlier argument records the intermediate range.

## 1. Cancel the zero-frequency term before bounding the inverse

Work in boosted smearing units as in [REDUCTION](REDUCTION.md), writing $y,v$ for the whole earlier and later events. Extend $Q$ with a smooth cutoff in all four coordinates. More precisely choose a smooth compactly supported $\chi$ equal to one on a neighbourhood of the rescaled hull. Set
$$
 A(v,y)=\chi(v/T)\chi(y/T)
 \left[Q((v+y)/(2T))+\tfrac1{20}Q((v-y)/T)\right],
 \qquad q(y)=A(y,y),\qquad m=1+s q .
$$
Here $Q$ ignores the first two coordinates. On relevant diamonds $A$ is exactly the average of $Q$. In the centred diamond of duration one the spatial section at time $t$ is the ball of radius $1/2-|t|$. Weighting by its volume gives $\mathbb E t^2=1/60$ and each spatial second moment $1/30$ (the conditional value is the squared radius divided by five). Boost and dilate to displacement $w=v-y$. The centred second moment tensor becomes $ww^\top/20-w^2\eta/30$ with $\eta=\mathrm{diag}(1,-1,-1,-1)$. The metric term cancels in the transverse difference. Outside the hull these extensions are only devices for estimating causal kernels. Every vertex and interval of a contributing chain is in the hull, so the extensions need not describe the same density there.

Use $K,P$ and the two choices of time damping from [DENSITY §1](DENSITY.md#1-recompute-the-ordinary-propagator), with $d=\lambda/l$, $l=L$ or $T$. Put $K_s(v,y)=e^{-d w^0}k(V(w)(1+s A(v,y)))$ on the future cone, zero elsewhere. We need the combined difference
$$
 D_s=P(K_s m-K),\qquad P_s=(I-D_s)^{-1}P .
$$
The key estimate is $\|D_s\|\le C U$ for small $U$, uniformly in the damping scale. It also holds with any fixed number of scaled Sobolev derivatives, on scales between $L$ and $T$ in each direction. We use only finitely many such norms.

For an incoming real frequency $\xi$ set $Z=(d+i\xi_0)^2+|\boldsymbol\xi|^2$. By [MEAN §2](../smearing-limit/MEAN.md#2-a-stability-check-for-these-exact-numbers),
$$
 |1-F(Z)|\asymp \min(1,|Z|),\qquad
 |Z|^2=(d^2+(|\boldsymbol\xi|+|\xi_0|)^2)(d^2+(|\boldsymbol\xi|-|\xi_0|)^2).
$$
The first estimate uses the simple zero, the absence of other zeros including the lips, and decay at infinity. The second shows that moving $\xi$ by $\eta/T$ changes $|Z|$ by at most a factor $C(1+|\eta|)^2$ in either direction. Thus for modulation $M_\eta$ by $\exp(i\eta\cdot v/T)$,
$$
 \|P M_\eta P^{-1}\|_{2\to2}\le C(1+|\eta|)^2 .
 \tag{2}
$$
In scaled Sobolev norms of order $j$ the extra factor is at most $C_j(1+|\eta|)^j$. This argument uses the full space without an intermediate time cut.

Let $f_n$ be the convolution kernel with the same damping and radial part $V^n k^{(n)}(V)/n!$. Dilation for real $r$ near zero gives its multiplier
$$
 F_n(Z)=[r^n]\,(1+r)^{-1}F(Z/\sqrt{1+r}) .
$$
Uniformly,
$$
 |F_n|\le C^{n+1},\qquad
 |F_n-(-1)^n|\le C^{n+1}\min(1,|Z|).
 \tag{3}
$$
Indeed on a fixed small complex circle in $r$ the radial Taylor coefficients are bounded by $C^{n+1}e^{-cV}$ by the finite polynomial times exponential formula. For the multiplier use the continuation of $F$ slightly beyond either lip in MEAN, continuing each side separately. The small-argument expansion gives $F(z)-1=O(|z|)$ there, the rotated integral bounds large arguments, and the intervening compact region is bounded. Choose the circle so that rotation by $(1+r)^{-1/2}$ stays in these sectors. Cauchy's estimate gives (3). The multiplier identity follows by analyticity at fixed damping.

In the expansion of $K_s m$ the $n$th radial term is multiplied by $s^n A(v,y)^n m(y)$. Replace $f_n$ by $f_n-(-1)^n I$ and account for the removed delta terms. Their sum is exactly
$$
 m(y)\sum_{n\ge0}(-s A(y,y))^n I=I .
$$
It cancels the corresponding identity in $K$. This is why estimating the vertex and diamond perturbations separately can lose two powers of $L$.

Each $A^n$ is a sum of separated smooth factors $b(v/T)c(y/T)$ whose products of weighted Fourier $L^1$ norms sum to at most $C_j^n$, for any fixed polynomial weight $(1+|\eta|)^{j+2}$. This follows by expanding the finite separated formula once and using convolution and submultiplicativity. Constants allow a point mass at frequency zero. For each summand move $b$ past $P$ by (2), then apply (3) to $P(f_n-(-1)^n I)$. Multiplication by $c$ and $m$ is bounded in the same norms. The remaining order-zero difference carries $m-1$. The resulting geometric sum proves the claim for $D_s$, including in reverse time by symmetry of $A$. In particular $(I-D_s)^{-1}=I+O(U)$. The formal inverses agree with time-ordered causal sums on finite slabs by the Volterra identity.

With $l=T$ the tilted source and receiver each have norm $O(T^2)$, $\|P\|=O(T^2)$ and the final pairing has prefactor $O(T^{-6})$. Comparing $mP_s$ with $P$ gives the mean bound in (1).

## 2. Price the count changes without a loss of $L$

Use [DENSITY §2](DENSITY.md#2-compare-every-fluctuation-order) for the exact ordered expansion with intensity $m$ and its definitions of visits, changed edges and contacts. For this comparison set $\beta^2=1-1/X$ instead of $1-(\log L)^{-2}$. By [COUNTS §6](../typical-smearing/COUNTS.md) the damping $d=\lambda_L/L$ then has $\lambda_L=\lambda_*+O(1/X)$, so undoing it costs at most a fixed multiple of $e^{\gamma X}$. All homogeneous bounds used here are uniform in this compact damping range. Put $\Lambda=\log(2L)\asymp X$.

First compare deterministic kernels in the same Hilbert space, absorbing one factor $\sqrt{m(z)}$ per mark $z$, as well as the usual $1/L$. This gives the correct norms by isometry. It does not yet compare the distributions. Write $\Delta$ for the difference of these operators, with old marks carried as parameters. In the notation of [COUNTS §5](../typical-smearing/COUNTS.md), the bounds needed are
$$
 \|\Delta\bar V\|+\|\Delta\bar B_1\|\le C U,\qquad
 \|\Delta\bar B_j\|\le C^j U\Lambda L^{1-j}\ (j\ge2),\qquad
 \|\Delta\bar C_j\|\le C^j U\Lambda L^{-j}\ (j\ge1).
 \tag{4}
$$

* For a visit at $y$ the new propagation column is $(I-D_s)^{-1}[\mathcal R+P(K_s-K)]\delta_y$, where $\mathcal R=P-I$ denotes convolution. To bound $P f_n\delta_y$ use $P=I+\mathcal R$. The direct column has norm at most $C^{n+1}L$ by the radial Gaussian bound and the damped cone integral. The other term has the same bound by (3), Plancherel and $\|\mathcal R\delta_y\|_2=O(L)$. The separated factors of $A^n$ cost only another exponential in $n$ by (2) and bounded evaluation at $y$. This gives $O(UL)$ for the unscaled column difference uniformly in $y$.
* An ordinary single count change has radial terms $g_n(p)=V^n k^{(n+1)}(V)/n!$, $V=\pi p^2/24$. They are bounded by $C^{n+1}e^{-c p^2}$ and $\int_0^\infty p^2g_n(p)\,dp=0$ by differentiating the zero moment of $k'((1+r)V)$ under dilation. For each separated term move the multiplier at the later endpoint through $P$ by (2). The multiplier at the earlier endpoint acts on the incoming field. The [interior estimate](../smearing-limit/INTERIOR.md) and its [direct term](../smearing-limit/PROOF.md#3-a-bound-for-every-intermediate-operation) now give a cost $C^{n+1}L$ before the mark factor. Sum the series and use $(I-D_s)^{-1}=I+O(U)$ and $m=1+O(U)$.
* For ordinary groups of at least two marks and atom groups of at least one, the absolute overlap estimates in [COUNTS §4](../typical-smearing/COUNTS.md) already cost $C^j L\Lambda$ before mark factors. In the difference, $k^{(j)}(V(1+sA))-k^{(j)}(V)$ is bounded by $C^{j+1}U e^{-cV}$. This follows by differentiating the polynomial times exponential, absorbing polynomial powers of $j$ in $C^j$. Apply the same estimates before the bounded inverse correction. The extra mark on an atom group accounts for the last power of $L$ in (4).

Factors $\sqrt m$ preserve these bounds since their products on $j$ marks differ from one by at most $C^j U$. All operations use full-space estimates. Only the completed chain is restricted by its physical source and receiver.

## 3. Keep track of the powers of $X$

Put $A_*=\sqrt{I(a_0,X)I(a_1,X)}$ from [LOCATION](LOCATION.md). The tilted inputs have $L^2$ norm $O(T^2 A_*)$, also with derivatives through order five scaled by $L$ in the two longitudinal coordinates and $T$ transversely. To see this use [PROFILE §2](PROFILE.md#2-the-two-longitudinal-faces) for a face factor $f(d)=\exp[-\log^2(d(1-d))-a_iXd]$. On $d\le1/2$ the ratio $|f^{(j)}|/f$ is at most $C_j[X+(1+|\log d|)/d]^j$. In the saddle variable $d=e^{-v-y}$, $e^v=a_i X/(2v)$, division by $X^j$ leaves at most $C_j(1+|y|)^j e^{j|y|}$ for large $X$. Its square has bounded expectation by the domination in PROFILE. The other half contributes exponentially little by flatness and the tilt. The boost is fixed and the transverse factors are fixed smooth functions. Changing $\lambda_*$ by $O(1/X)$ changes the undifferentiated weight by a bounded factor.

The initial propagated norm is therefore $O(L^2 T^2 A_*)$ and its difference gains $U$. The backward field $\psi_s$ has the same bounds in the scaled derivative norm by §1. In particular
$$
 \int(1+L^2|\xi|^2)|\widehat\psi_s(\xi)|\,d\xi
 \le C (LT)^{-1}L^2 T^2 A_*= C L^2 X A_* .
$$
Use Cauchy–Schwarz in the two frequencies scaled by $L$ and two by $T$, leaving three inverse powers in dimension four. Its difference gains $U$ as well.

In units $L^2 X A_*$ the sum of terminal costs including marks is $O(X/L)$ and the sum of differences is $O(UX/L)$. Here are the details.

* The last visit costs $O(1/L)$ by the supremum bound. For a single ordinary changed edge, use the same separated expansion as in §2, now absorbing the later multiplier into the backward field. On durations up to $L$ use [TERMINAL](../smearing-limit/TERMINAL.md) with scale $L$. On $2^{k-1}L<t\le 2^k L$ use scale $2^k L$, with the temporal restriction allowed in that lemma. The weighted Fourier norm costs at most another $2^{2k}$ and the damping supplies $e^{-c2^{k-1}}$. The sum costs $O(\log(2L)/L)$ including the mark.
* For $j\ge2$ ordinary changes on one final edge, the [absolute terminal bound](../smearing-limit/PROOF.md#4-stop-at-the-detector) on duration at most $H$ is $C^j H\sqrt{\log(2H)} L^{-j}$. For a visit and $j\ge1$ changes on the edge from that atom it is $C^j H L^{-1-j}$. Use the same duration decomposition and damping. These estimates use only the supremum of the backward field. All differences gain $U$ as in §2.

For prefixes remove operations from the right as in [REDUCTION](REDUCTION.md#the-cost-of-an-interior-count-change). A last $\bar B_1$ is grouped with its predecessor unless alone, when it is an optional initial operation of bounded cost. The repeatable one-mark block has cost at most $\beta+CU$. At length $j\ge2$ the summed cost is at most
$$
 C^j\Lambda^2 L^{-\max(j-2,1)}
   + C^j U \Lambda^{\mathbf 1_{j\ge3}} L^{-\max(j-2,0)} .
$$
The first term is the homogeneous product bound. For the second, (4) costs $O(U)$ for the two exceptional products $\bar B_1\bar V,\bar B_1^2$ and for other blocks one can absorb $\Lambda/L$ into a constant. The same second term bounds differences. For $j\ge3$ the extra $\Lambda$ allows a group of length $j-1$ before $\bar B_1$. Its sum is still $O(U)$.

Choose a common nonnegative cost sequence $d_j$ bounding each experiment (summed over block types of that length) and set $d_0=0$. Even after weighting length $j$ by $e^{c_0j/X}$ for small fixed $c_0>0$, its sum is at most $1-c_1/X$ since $U=o(1/X)$ and $\Lambda^2/L=o(1/X)$. All optional initial and terminal bounds above hold with this weight. The corresponding sum of repeatable block differences costs $O(U)$. With this weight included, $p=\sum_{k\ge0}d^{*k}$ for discrete convolution satisfies
$$
 \|p\|_1=O(X),\qquad \|p\|_\infty\le1,\qquad \|p\|_2=O(\sqrt X).
$$
Indeed $p_0=1$ and the renewal recursion bounds every later entry by the preceding maximum. Telescoping a sequence at one changed block costs $O(UX^{3/2})$ in $\ell^2$ by using $\ell^1$ on one side and $\ell^2$ on the other. Optional initial terms and final operations use $\ell^1$. The decomposition is unique when read from the right, and bounds on concatenations use submultiplicativity with all earlier marks as parameters.

Use the triangle inequality within each order and orthogonality between orders. Write $F_{s,n}$ for the centred ordered kernels including the square roots of the mark densities, in common Lebesgue norms. With $\|F\|_w^2=\sum_{n\ge1}e^{2c_0 n/X}\|F_n\|_2^2$, this proves
$$
 \|F_s\|_w\le C T^{-6} e^{\gamma X}
 (L^2 T^2 A_*)(L^2 X A_*)(X/L)\sqrt X
 \le C \sigma_0 X^{7/4},\qquad
 \|F_s-F_0\|_w\le C\sigma_0 U X^{11/4}.
 \tag{5}
$$
Here $\sigma_0\asymp e^{\gamma X} A_*^2/(T X^{9/4})$ by LOCATION. Removing the weight and taking the reverse triangle inequality proves the standard deviation estimate.

## 4. Transfer the law by coupling

Couple by the extra uniform coordinate in DENSITY §2. In that enlarged isometry each $F_{s,n}$ acquires a factor $\prod_{i=1}^n \mathbf1_{r_i\le m(z_i)}/\sqrt{m(z_i)}$, with $0\le r_i\le2$. This preserves its norm. The squared distance between that factor and its nominal version in the extra coordinates is
$$
 2\left(1-\prod_i\frac{\min(1,m(z_i))}{\sqrt{m(z_i)}}\right)\le C n U .
$$
For $n\le X^2$ apply this bound to the nominal kernels, whose total squared norm is $\sigma_0^2$. The cost divided by $\sigma_0$ tends to zero since $X^2U\to0$. For larger orders either nominal embedding costs at most $C X^{7/4}e^{-c_0 X}\sigma_0$ by (5). The change of kernels themselves is $o(\sigma_0)$ by (5). Thus the two centred readings differ by $o(\sigma_0)$ in coupled mean square norm. The [homogeneous normal limit](GAUSSIAN.md) proves (1).

## Checks and scope

A separate AI review checked the two transform lips and scaling, count and terminal bounds, powers in (5), order weights and coupling against the cited proofs. A second calculation without this note recovered the exponent $11/4$ from the operator bounds. These checks rely on the homogeneous results in the repository. No external specialist has verified the argument. This is a proposed extension to G21 v5.

## Where this stops

Interchanging $y,z$ preserves both cube pulses and the causal order and sends $Q$ to $-Q$. The law is therefore even in $s$ at every finite density. A scalar first derivative cannot settle the question. The symmetry also explains why the following **conjecture** has a quadratic leading response.

For $s=b/X$ with fixed $b$, test the proposed limit
$$
 \frac{\sigma_s^2}{\sigma_0^2}
 \ \stackrel{?}{\longrightarrow}\
 \frac{\int p(\zeta)^4\exp(\gamma bQ(\zeta)/2)\,d^2\zeta}
      {\int p(\zeta)^4\,d^2\zeta}.
$$
The transverse pulse $p$ is from LOCATION. The formula would match the [constant control](DENSITY.md#4-a-control-that-really-moves-the-transition) for $Q=1$. At $b=0$ its quadratic coefficient is $\gamma^2\int p^4 Q^2/(8\int p^4)>0$. It assumes that the leading paths effectively sample one transverse position, weighted by the fourth power of the pulse. The homogeneous endpoint calculation alone does not imply this for the perturbed inverse.

A decisive test is to freeze the density in each damped visit column, prove that the error in its squared step measure is $O(U/X+U^2)$ in total variation and propagate those errors **relative to** the small endpoint overlap. One must also keep the exceptional two-operation products small uniformly in the changed density. A plain norm sum loses that overlap in (5). Until those estimates hold, neither the proposed limit nor the visibility of a quadrupole at $1/X$ follows. This question concerns a mathematical detector in a prescribed Poisson model. It supplies no observational prediction for a physical gravitational wave.

### Tests for the next calculation

These are possible proof steps, all unverified at the proposed response scale.

1. For a column starting at $z$, try commuting the slow multipliers past the damped inverse to freeze $Q$ at $z/T$. Bound the commutator with the logarithmic derivative of the multiplier. Use half the damping to control displacement moments. Check the signed first variation of the step mass against the homogeneous derivative $1/2$.
2. Work in the weighted spatial frequency norm of [COUNTS §5](../typical-smearing/COUNTS.md) to retain the saving on $\bar B_1\bar V$ and $\bar B_1^2$. The $O(U)$ bound in (4) for their differences could otherwise accumulate an order-one error.
3. Expand the squared path into stretches of homogeneous steps separated by changed steps. Condition on a fixed number of changes. Keep a long homogeneous stretch for the [local density bound](CENTRE.md) and integrate the other stretches from the two ends. Control the sum over the number of changes before passing to a limit. A bound only on total mass can miss the small longitudinal overlap.
4. Independently check the final one-count and two-count edges by reversing them with the preceding visit, as in [REDUCTION](REDUCTION.md). This might improve (5) even if the proposed limit fails.
5. As an independent check, optimise the damping separately for each order $n$. Near $n=\gamma X$ try $\lambda-\lambda_*=c(n-\gamma X)/X$, capped on a compact interval. Verify Gaussian suppression away from that order after accounting for the changing face weights. This would reduce the number of orders that matter in (5).
