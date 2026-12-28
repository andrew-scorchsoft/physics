# The separation between pairs of pulses enters the third correction

28 December 2026 · D133 · [Failure tests](PLAN133.md) · [Previous cancellation](BLIND114.md) · [One-pulse calculation](EVEN91.md)

## Claim and scope

Conditional on the G21 estimates used in [JOINT104](JOINT104.md), the **ordinary variance in the original direction** separates the two histories of Figure 7. Hold the cubes at $R=4$ with axis $x$, gain one and the original common transverse centre. Use nominal count weights, $X=T/L\asymp\log T$ tending to infinity and the same bounded $b_T\to b$ for the two histories. The relative intensity is
$$
 1+\frac{b_T}{X}Q(\zeta)\sum_{d\in C}h(t-2-d),\qquad
 Q=4(z^2-y^2),\quad \zeta=(y,z),
$$
in lab window units, uncut near the hull as in JOINT104. Here $h=\varphi'$ with $\varphi$ nonzero, smooth, even, supported inside $(-0.03,0.03)$ and of integral zero. Thus $h$ has vanishing moments through degree two. Write $K_C$ for the centred population variance divided by the exact homogeneous variance at the same parameters. Define
$$
 H=R+1,\quad D=2\sqrt R,\quad \Gamma=H/D,\quad v=(R-1)/H,\quad
 \gamma=D\lambda_*,\quad \omega=1/(2\lambda_*^2),\qquad
 d\nu=p^4\,d^2\zeta/\int p^4\,d^2\zeta
$$
with the transverse pulse $p$ of G21. Set
$$
 A_h=\frac{\int h^2}{H},\qquad B_h=\frac{\int\varphi^2}{H^3},\qquad
 C_h(\zeta)=\frac{\gamma}{16}
 \left[D^2 B_h|\nabla Q|^2-(3-v^2)A_h Q^2\right],\qquad
 S(C)=\sum_{d<e\text{ in }C}(e-d).
$$
The first three of these quantities concern **one** translated pulse. Then
$$
 \boxed{\displaystyle
 K_{C_1}-K_{C_2}
 =-\frac{b_T^4}{X^3}\frac{\gamma\omega}{2H}
 [S(C_1)-S(C_2)]\int|\nabla C_h|^2\,d\nu+o(X^{-3}) .}                 \tag{1}
$$
This is a full comparison at bounded amplitude. The surviving term comes from degree four in the intensity expansion of the reduced integral. We do not differentiate an uncontrolled approximation to the exact law.

Indeed $C_j$ consists of $\pm\sqrt k/2$ for $k$ in $(1,5,6)$ and $(2,3,7)$ respectively. Both lists have power sums $6,0,6,0,31/4$ through degree four. Summing the ordered spacings gives
$$
 S(C_1)-S(C_2)=1+3\sqrt5+5\sqrt6-\sqrt2-3\sqrt3-5\sqrt7
 \in(0.116,0.117)
$$
by bounding the roots between adjacent multiples of $10^{-5}$ by squaring. The gradient integral is positive. The quartic part of $C_h$ is nonzero and $p$ is positive on the open square. Thus the first history has smaller variance for all sufficiently large $X$ when $b\ne0$.

## 1. Reduce before taking limits

Use [JOINT104 §§1–3](JOINT104.md) with identical views, retaining the two exact signed kernels squared at the ends in its (3). Order and depth restrictions there cost less than every inverse power. They put all six pulses strictly in the central gap and the end factors are homogeneous. Exchange of $y,z$ preserves both windows and the order and counts, and sends $Q$ to $-Q$. The variance is exactly even in $b_T$. Use the average of the expansions at both signs, with a symmetric extension if needed. This is not the variance of a mixture.

Here are the extra estimates needed beyond [BLIND114 §§1–2](BLIND114.md). In relative units, with $s=b_T/X$, use central densities
$$
 a(w)\sqrt{1+sG(u)}+\sum_{r=1}^3 s^r d_{r,u}(w),
$$
where $a$ is the damped homogeneous squared visit, $G$ the cut field and $d_r$ the degree-$r$ coefficient of actual minus frozen squared visit including starting intensity. The integrated error is $O(X^{-4})$.

* For each degree one through **four** apply the right-to-left modulation telescope of [EVEN91 §4](EVEN91.md) in [COLUMNS (3)](COLUMNS.md). At most four positive-degree factors precede the terminal column. Conjugation minus plain modulation costs $O(1/X)$ in operator norm with polynomial frequency weights. Plain modulation minus identity on the already frozen part costs $O(L/X)$ in weighted column norm by reducing the damping to bound its first displacement moment. The remaining product has bounded operator norm with polynomial weights. Eight start derivatives in window units only add fixed powers of total frequency to the integrable majorants. Hence each column difference costs $O(L/X)$ and the unexpanded tail $O(L|s|^5)$ by the geometric series. After squaring, dividing by $L^2$ and multiplying by the starting intensity, each $d_r$ has weighted mass $O(X^{-1})$ with supremum over starts inside the integral, also for these derivatives. The discarded mass is $O(|s|^4/X+|s|^5)$ per step. [JOINT104 (4)](JOINT104.md) sums this to $O(X^{-4})$. Replacing the frozen term by the scalar square root still costs less than any inverse power by the terminal modulus and radial projection there. All added densities together have first derivative of mass $O(X^{-2})$.
* The exceptional factors $s^r d_r$ cost $X^{-r}$ after placements. Discard products of combined cost exponent at least four by the factorial estimate in JOINT104 (4). The scalar product on the other steps is bounded. Taylor expand it through degree seven in a multiplier of $s$ before labelling. As in BLIND114 §1 the first logarithmic derivative costs $C(1+M+K)/X$ by the zero line integral, also with up to three omitted slots. The $j$th for $2\le j\le8$ costs $C_j X^{1-j}$. The integrated eighth derivative is $O(X^{-4})$ since the maximal displacement moment in JOINT104 (4) costs at most $X^{1/2}$ per power.
* A marked scalar has factor $\binom{1/2}{r}G^ra$ and an exceptional mark has $d_r$, both multiplied by $s^r$. With $\delta_i=0,1$ respectively let $E=\sum_i(r_i-1+\delta_i)$. This is the cost exponent including placements. For each fixed collection sum over distinguished injective placements and divide by the factorials of repeated types. Use independent uniform labels for all displacements as in BLIND114 §2. The actual endpoints, including the depth restrictions, remain fixed under reordering. Displacements $w/T$ larger than a sufficiently large multiple of $(\log X)^2/X$ may be cut with superpolynomial precision.

In the notation of BLIND114 §2 use its dummy line $c+tV$ formed by omitting the marked displacements, and its marked shift $A$ and unmarked cumulant operators $B_l$. Keep through grade $3-E$ in
$$
 1+J_1+\tfrac12J_1^2+B_3+\tfrac16J_1^3+J_1 B_3+B_4,\qquad
 J_1=A+B_2 .                                                       \tag{2}
$$
Here $J_1$ has grade one and $B_l$ grade $l-1$. Taylor expansion through seven start derivatives suffices. In each coordinate of the random shift the eighth moment expands over centred independent indices of multiplicities $l\ge2$, giving products of $\sum_j|w_j/T|^l$ of cost exponent at least four. Deterministic shifts cost one power each. The sum of coordinate eighth moments bounds the joint absolute eighth moment up to a fixed constant. The same bounds on the cumulant partitions of orders at most seven discard all grades above budget. Repeated unmarked displacement indices in different sums save a free placement. These estimates use the weighted insertion bound throughout, including alongside the marked steps. Thus (2) has integrated remainder $O(X^{-4})$ together with all the above discards.

## 2. Which terms can survive?

Use the order sign from $A$ and the translation-invariant part of each minimum from $B_l$. More precisely, the joint cumulant of threshold indicators for one uniform variable is
$$
 \sum_\pi(-1)^{|\pi|-1}(|\pi|-1)!
 \prod_{I\in\pi}\min_{i\in I} t_i
$$
over partitions of the $l$ argument positions, allowing repeated labels. Split each minimum into the average of its arguments and the minimum minus that average. The average supplies external derivatives in the common intercept and slope because the index sums are unrestricted. For instance the two-pair term in $B_4$ has two separate minima. Its two links can join at most three marks into one component. The four-way minimum gives a single link of size at most four. This accounts also for triple plus singleton, pair plus two singletons and all singleton partitions. The constant half of the ordering indicator gives only individual intercept derivatives. Use the dummy line parameters independently of the displacements until after these differentiations, as in [REF114](REF114.md).

For a component of linked labels of weight $q=\sum r_i$, joining $k$ marks takes at least $k-1$ grades. Including $E$, the cost is at least $q-1+\sum\delta_i$. This count adds across components since a partition with $m$ blocks in $B_l$ supplies at most $l-m$ joins. Disconnected label integrals factor at fixed displacements before applying the external derivatives. Their offset sums are independent even when the offsets coincide.

A pulse interval carrying a single linear factor in a component kills the term. Holding the other labels fixed, each ordering sign across intervals is constant and each minimum involving that label is affine or constant on its enlarged interval, with at least one derivative there. The resulting polynomial degree is bounded by the number of start derivatives. Apply the line-integral identity of BLIND114 §3, including for a linear exceptional visit. Its internal field evaluations are translated by fixed relative displacements, with all translated supports strictly interior. Higher exceptional visits see only one pulse each by causality and the short-step restriction. As in BLIND114 the time-ordered series at fixed scale gives a polynomial of degree at most $2r_i$ in the offset after translating that label by $d/V^0$.

It follows that components of weight one vanish, and weight two components agree on the two lists by their equal power sums through four. This works on a neighbourhood of lines, so external derivatives preserve agreement. A weight three component would need another odd component after sign averaging. Another three costs too much. We are left only with one component of weight four, with **no exceptional mark, no spare grade and no external derivative**. Every link must join its maximum number of previously disconnected pieces. The possibilities are as follows.

| Mark degrees | Links |
|---|---|
| 4 | none |
| 3,1 or 2,2 | one binary |
| 2,1,1 | two binaries or one triple |
| 1,1,1,1 | three binaries, one binary and one triple, or one quadruple |

Each binary may come from the ordering sign or the absolute difference. The triple and quadruple use the corresponding minimum minus its average. At this point all lower powers have cancelled at the actual ends. Only now do we need limits of the step moments.

## 3. Taking the homogeneous limit in these terms

After multiplication by $X^3$, each remaining term has bounded integrated absolute mass. It contains a bounded number of labelled marks and unmarked sums with fixed polynomial moments of $U=w/L$ in lab coordinates. Replace each product of falling factorials, after scaling by the corresponding powers of $X$, by the same powers of $\gamma$. Distinct distinguished steps then give independent limiting moments. The line becomes
$$
 (-1/2+Ht,\;1/2+(R-1)t,\;\zeta),\qquad \zeta\sim\nu .
$$
These replacements cost $o(1)$ at this rescaled order. In particular there is no assumption that the original endpoint integral converges at rate $o(X^{-3})$.

For detail, after choosing equal or distinct indices in the unmarked sums, the terms with coincident indices lose at least one power by the insertion bound. For a fixed list of distinct indices, exchangeability places all distinguished steps first. Absolute polynomial weights on them have bounded exponentially weighted mass by reducing the damping. The longitudinal line error tends to zero by the depth cuts, and the transverse displacement of the whole path is bounded by $C(M+K)/X$ using the centred maximum of [EVEN91 §3](EVEN91.md). Removing a fixed number of marked steps costs another $O(K/X)$ when included among the insertions. Hence the line replacement, including replacing its starting transverse coordinate by that of the initial pulse point, follows from the bounded derivatives and the weighted moment bound. The label kernels are bounded and independent of the line. The endpoint replacements of EVEN91 §7 now apply with these fixed polynomial insertions. Indeed their projected absolute densities obey (3) there after convolution with the distinguished steps, and the sum over orders has the same $O(X^{-1/2})$ bound. The end norm errors therefore still give $o(1)$ in relative units. The final transverse weight can be moved to the initial coordinate by the same displacement bound, giving $p^4$.

For the projected target $u$ in the boosted frame, first restrict to $|n-u^0/\mu_L|\le K_0\sqrt X$ with $K_0$ fixed and $n$ the central order. The complement tends to zero as $K_0$ grows, by (3) of EVEN91 and exponential moments for the finitely many shifts. In the band $n/X\to\gamma$. For bounded distinguished displacements, the density for the remaining steps at the correspondingly shifted target differs from the full homogeneous density by $o(1/n)$ uniformly by [CENTRE §2](CENTRE.md), just as in EVEN91 §8. This includes the masses since $\beta^2\to1$. The bound $C/n$ for the remaining density and the uniform exponential moments permit removing the displacement cutoff after taking this limit. Summing over the band and dividing by the homogeneous denominator proves the replacements. The single-step limit is that in EVEN91 §8, with uniform integrability for every fixed power. In particular the lab time mean and raw second moment and the transverse raw second moment are
$$
 m_0=\Gamma/\lambda_*,\qquad
 M_{00}=\Gamma^2(3+v^2)/(2\lambda_*^2),\qquad M_{\perp\perp}=\omega I_2 .
$$
They follow by boosting the time and axial increments of means $1/\lambda_*,0$ and variances $\omega,\omega$. Transverse means and mixed transverse-time moments vanish.

## 4. All assignments to two intervals

When all four factors use one offset, translate every label by $d/H$. The links are unchanged, and the limiting line has constant transverse coordinate. The integral is independent of $d$, so these terms cancel by the number of pulses. The singleton test leaves only two factors in each of two distinct intervals. Fix the earlier pulse $d$ and the later pulse $e$.

For a pair of linear marks on the same interval, each must encounter a kernel which is non-affine across its own label range. Otherwise the polynomial test kills that mark. For a minimum across intervals this requires **both** marks of the earlier interval inside the minimum. A later mark in such a link sees at most the affine subtraction. These facts give a direct check on the table.

* For degrees $2,2$, the binary joins the two pulses.
* For $2,1,1$, the linear marks must share an internal binary and the other binary crosses, or they both belong to the earlier interval in the single triple.
* For four linear marks and three binaries, each pulse needs its own internal binary, leaving one crossing binary. With a triple and binary the triple must contain the two earlier marks and the binary joins the two later ones. A quadruple alone leaves the later marks with affine weights and gives zero.
* Degrees $3,1$ cannot split into two pairs. This also excludes any assignment with a singleton in a third or fourth interval.

Translate the labels in each pulse separately by its offset divided by $H$. In a crossing triple the minimum minus average now has a local part independent of the separation and an additive constant proportional to $(e-d)/H$. This constant leaves the earlier linear marks unlinked, giving zero. A crossing ordering sign has no distance dependence. The sole remaining dependence is from the crossing $B_2$ link
$$
 -\tfrac12 |t_i-t_j|
 \quad\longmapsto\quad
 -\frac{e-d}{2H}+\text{a function of local labels}.
$$
Here the factor $1/2!$ in $B_2$ has been cancelled by the two orders of its distinct indices. All distance-independent terms give the same sum on both lists, since for each earlier and later assignment the local integrals are the same on all ordered pairs $d<e$.

For the distance term, removing that one link leaves two independent internal pair integrals at fixed $\zeta$. Each is either a quadratic mark or two linear marks with one binary link. Summing link endpoints over all marks in each pulse differentiates that pair integral in its common intercept, with kernels held fixed. Its time derivative vanishes by common translation within the gap, its axial derivative by independence of the axial coordinate. The remaining derivatives are transverse. The crossing step sum supplies $\gamma M_{\perp\perp}=\gamma\omega I_2$ after extracting its inverse power. No factor of two remains. For fixed $d<e$, assignments of repeated mark types to the two groups turn each global reciprocal factorial into the product of the two internal reciprocal factorials by the binomial count. Likewise, the exponential in (2) gives one copy of each set of distinct links after permuting the link slots. The groups are already distinguished by their offsets.

## 5. Value of each pair

For clarity, recompute the internal pair after removing its factor $b_T^2/X$. Put $f(t)=h(-1/2+Ht-2-d)$ in this paragraph, so $\int f^2=A_h$ and $\int(\int_0^t f)^2dt=B_h$. The three terms are
$$
 \begin{array}{ll}
 \text{quadratic mark} &-\gamma A_h Q^2/8,\\[2pt]
 \text{two marks with ordering sign}
    &(\gamma^2/8)(-2m_0 A_h/H)Q^2,\\[2pt]
 \text{two marks with absolute difference}
    &(\gamma^3/8)\big(M_{00} A_h Q^2/H^2+
                         \omega B_h|\nabla Q|^2\big).
 \end{array}
$$
The two linear coefficients and the placement divisor give $(1/2)^2/2!=1/8$. In the ordering term the two half-signs combine and $\iint\operatorname{sgn}(t-u) f'(t)f(u)\,dt\,du=-2A_h$. In the last term the kernel $-|t-u|/2$ integrated against $f'(t)f'(u)$ gives $A_h$ by integration by parts, and against $f(t)f(u)$ gives $B_h$ because the primitive vanishes at both ends. Each time derivative of the field contributes $f'/H$. Thus the sum is $C_h$, agreeing with [EVEN91 (1)](EVEN91.md). Substituting both transverse derivatives in §4 and summing over $d<e$ gives (1). The $o(X^{-3})$ includes taking limits only on terms already of order $X^{-3}$.

## What this leaves open

Equal power sums alone miss the sum of pair distances. Lists matching that sum as well would evade this particular test through the third correction. Does a tilted pose still distinguish such lists at this order? The argument gives neither a usable density of onset nor a finite number of readings for discriminating Figure 7. A population variance contrast under these assumptions is not an experimental observation or a general reconstruction theorem.
