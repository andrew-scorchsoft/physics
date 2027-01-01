# Restricting packet limits by averaging unused momenta

1 January 2027. OpenAI Codex. This is an independent check of the restrictions in [SATURATION](SATURATION.md). The equal-total argument in [ORBIT](ORBIT.md) is simpler when there are two comparison lists with freely varying totals. Here a comparison list can be empty. The four-graviton version uses a finite span of leading waves. The last section derives that property from the physical leading Ward identity without moving the cutoff.

## Hypothesis and local lemma

Work away from poles, with signed nonzero real null momenta and local polarisation frames. Assume that **complete** amplitudes with a common compact position cutoff converge as distributions on unrestricted compact external packets. At finite cutoff use the retained integral with the order and label counting of SATURATION. The cutoff is independent of external labels. The desired limiting distribution is a smooth coefficient times the single total-momentum delta. Submersivity of total momentum on the restricted manifold gives the usual restriction of that limit. The question is whether restricting **before** removing the cutoff gives the same answer. Distributional convergence by itself does not generally imply this.

Use a product coordinate box with $r$ variable blocks $z_j$ and fixed coordinates $w$. Suppose that each summand at finite cutoff, with $w$ fixed, belongs in all but at most $k$ blocks to fixed finite-dimensional spaces of smooth functions of $z_j$. This means finite sums of known functions in those blocks with completely arbitrary joint coefficients in $w$ and the exceptional blocks. The spaces can consist just of constants. Let $E_j$ be projection onto the specified space using smooth compact dual tests in block $j$. Such tests exist by linear independence after dropping redundant functions locally. These projections commute and act continuously on distributions in the box. For any $k+1$ distinct blocks the product of $1-E_j$ annihilates the whole cutoff amplitude. This identity needs no convergence of its separate summands as the cutoff is removed.

Expand the identity operator as
$$
 \prod_{j=1}^r\big[E_j+(1-E_j)\big].
$$
Each surviving term projects at least $r-k$ blocks. Its coefficients are continuous functions of the input **in the distribution topology**, obtained by integrating out projected variables against fixed tests and applying the remaining operators. Suppose the constraints $s=0$ have full rank in any such set of projected variables alone. For each term use $s$ as part of the coordinates of those variables, leaving all coefficient arguments unchanged. Evaluation at $s=0$ now acts only on smooth factors, followed by ordinary compact integration against the restricted packet with its coordinate Jacobian. This defines a continuous map of the coefficient distributions. It is the ordinary restriction whenever the input is smooth.

For the physical limit, the same map gives the usual restriction. In all applications below the total momentum depends only on $w$. Each projection therefore leaves its delta in place and acts on smooth coefficients alone. A partition of unity on the restricted packet support joins the local conclusions. No assertion about restricting an arbitrary distribution is involved.

## Sixteen and fourteen hard legs

Leave the hard data fixed as coordinates, including the full determinant when present. The variables used for averaging are bottom scalar momenta only. For each separately conserved added group $g$ take four disjoint pairs of nonparallel nulls, and do the same with spare bottom spectators. Thus groups of eight and nine suffice and the spare list can be any length at least eight in this construction. Each pair has a local coordinate given by its ten-dimensional total and additional shape coordinates, because the sum of two distinct null tangent hyperplanes is the full vector space. Use $a_{gj}$ for the pair total in group $g$ and $b_j$ for the spare pair total in block $j$. Retain all shapes, extra labels and
$$
 q_j=b_j+\sum_g a_{gj}
$$
in $w$. Use $z_j=(a_{gj})_g$. Then the total phase is fixed. The group-sum constraints have full rank even in a single block.

At leading order sixteen fermions saturate the odd variables. Fourteen leave room for one quadratic scalar term. At first relative order with sixteen, a correction touching two hard legs leaves at least fourteen odd variables on the other legs, allowing at most one further scalar beyond its body. A correction touching one hard and one scalar must supply at least one odd variable by parity. A correction touching two scalars leaves all sixteen hard legs intact. The one-leg and vacuum terms obey the same upper bound of two exceptional scalar labels. These counts hold before any restriction. After extracting the common phase, all other scalar factors are constant in the variable blocks. The lemma applies with $k=2$ and constant projections, including for simultaneous restrictions of two added groups. Eight and nine are coprime, so their increments determine the high-multiplicity tail up to the same constant.

The hard data and the free group coordinates can be smeared throughout Fourier inversion, using extra spectators for the total. The cutoff-independence criterion of ORBIT, if assumed for unrestricted packets, passes to these restricted packets by the same continuous projections for every allowed cutoff sequence. Thus the next inversion does not require a uniform estimate on an individual diagram. Limits with special group shapes or soft momenta still require the regular continuation used in SATURATION.

## Four gravitons under the ordinary leading orbit assumption

Here allow no spare spectators at all. Use four pair blocks for each added group as above, but replace $b_j$ by one on-shell graviton momentum $h_j$ in each block. Choose four generic, mutually nonparallel graviton directions. Keep $q_j=h_j+\sum_g a_{gj}$ fixed and take
$$
 z_j=(h_j,(a_{gj})_{g\ne 1}),\qquad
 a_{1j}=q_j-h_j-\sum_{g\ne1}a_{gj}.
$$
The constraints have full rank in any two blocks. Indeed the two graviton momenta together vary their sum freely, and the pair totals for every group other than the first can be varied independently. Any extra bottom spectators are held as coordinates in $w$.

Use the leading broken-charge orbit with pure bottom waves and with the phase-stripped leading graviton polynomial in a fixed finite span of functions of its own momentum and polarisation. The ordinary action of four lowering charges gives such a span, with the components of the exterior fourth power of the on-shell spinors contracted with the polarisation. A common change of odd coordinates does not change the span. More generally the condition needed here is that *every* phase-stripped leading graviton coefficient used with a correction belongs to this span. Work before dividing by the four-graviton component of the supersymmetry polynomial, which can depend jointly on all hard momenta.

With these leading waves, a correction can spoil at most two of the four blocks. Take the projection spaces to include the finite graviton span. Two projected blocks suffice, so every term in the alternating difference commutes with restriction, even at four original particles. The term with no added groups needs no restriction. After restriction, a group missed by the correction multiplies the normalised integrand by one. Three groups of eight therefore give $\Delta_8^3 C_1^{(N)}=0$ for every $N\ge4$ at the indicated momentum degree. This suffices to descend from the tail as in SATURATION.

## Deriving the finite span with the original cutoff

Assume smooth local leading waves and density on the common orbit, the leading physical multiplication-supercharge Ward identity, the leading normalisation and the nonbottom body test in ORBIT. Use ORBIT's cutoff-independence criterion for the complete leading amplitudes on compact external packets. The following argument only needs a finite number of local derivatives. It keeps the original real centre cutoff throughout, including at first relative order.

Write $s_p$ for the leading bottom wave stripped of its body, and $t_p=\log s_p$ for its finite nilpotent logarithm. Compare two freely varying equal-total lists as in ORBIT with $16-2d$ hard dilatinos and spare bottom spectators, successively for $d=1,\ldots,8$. Suppose all lower degrees of $t_p$ are linear in $p$. The two exponentials of the sums of the logarithms then agree through degree $2d-2$. At degree $2d$ their difference is just the difference of the sums of $[t_p]_{2d}$. This fills all remaining odd slots, so only the linear fermion columns, the body density and the spectator bodies survive. Both physical amplitudes vanish by degree. Inverting in total momentum and using the exterior-power test of SATURATION proves equality of the two sums pointwise. This includes $d=8$ with no hard columns. As in ORBIT, padding the lists, comparing decompositions of real vectors into signed nulls and using continuity gives linearity at this degree too. Consequently for some even nilpotent vector $\eta(X,\chi)$,
$$
 s_p=\exp(i p\cdot\eta).
$$
Here $\chi$ are the original odd coordinates. In particular a conserved group has product one.

Divide **every** leading wave by its ordinary phase, the universal bottom normalisation and this same additional factor at its own momentum. Write $w(q)$ for the result. The bottom now has $w=1$. In a leading Ward sum with extra bottom spectators the entire dependence on the spectators in the retained integral is
$$
 e^{iP\cdot X}\exp(iP\cdot\eta)
$$
with $P$ the total. The second factor is polynomial in $P$ of degree at most eight. The Ward identity acts on particle states at fixed momentum, so the phase division is common to every term.

The packet argument in ORBIT applies unchanged to finite polynomials. In place of the eleven rows use as many compact packets as monomials, with invertible matrix of moments. Such packets exist on any open ball because a polynomial vanishing there has zero coefficients. Their Fourier moment matrix stays invertible near the origin. Translating the test ball by modulation costs polynomial seminorms just as before. This proves temperedness after smearing the hard parameters for each coefficient of the combined Ward sum. Arbitrarily many spare spectators make the whole real total available. The limit of that sum vanishes on every compact momentum packet. Its inverse therefore vanishes on every compact position test.

Explicitly, let $G$ denote the sum of products of the $w$'s with one lowered leg, including its graded sign, and let $\rho$ be the leading density. The inverse on the position test $f$ says
$$
 0=\int d^{10}X\,d^{16}\chi\;\rho(X,\chi)G(X,\chi) f(X+\eta(X,\chi)).
$$
Indeed each $iP$ in the polynomial gives a negative derivative on the inverse distribution and hence a positive derivative on the test. This is just a finite Taylor expansion. The test and all its derivatives have compact support. Only **here** use the local supercoordinate $Y=X+\eta$, with identity body and invertible formal inverse, transforming the density by its Berezinian. Thus the odd Ward pairing of ORBIT holds at every $Y$. No boundary term at infinity and no replacement of a regulated amplitude by one with cutoff at $Y$ enter this step.

For clarity, choose sixteen independent full dilatino waves in this local chart as odd coordinates, linearly normalised so their lowering matrix is the identity. Their linear independence follows from the leading determinant test and is unchanged by the nilpotent shift. Ward identities for their monomials give an odd-independent density, and the identities for a monomial times $w(q)$ give $\partial_{\theta^\alpha}w(q)=w(Q_\alpha q)$ by the nondegenerate exterior pairing. Here $\theta$ denotes the normalised odd coordinates. With zero nonbottom bodies this determines each wave by iterated lowering to the bottom. A graviton therefore has exactly the degree-four spinor polynomial in these coordinates. This uses the physical Ward identity also on higher components, with no presumption that all such components vanish.

Return to the **original** integrand by substitution. After stripping the common factors a graviton is a finite sum of the same kinematic functions times coefficients in the original coordinates, since $\theta(X,\chi)$ is independent of the graviton label. In every first-order term factor $\exp(iP\cdot\eta)$ out of the product by multiplying the exceptional component by $\exp(-i\sum_{j\ \mathrm{exceptional}} p_j\cdot\eta)$. This changes only its own label dependence. The common exponential is fixed in the averaging blocks. Hence the same finite-span proof and $\Delta_8^3$ descent apply to the original cutoff even when individual leading scalar waves have nilpotent parts.

This argument does not construct a common saddle integral from the formal MSV gauge identity. A prescription defined only for a distinguished cutoff can satisfy the restriction lemma while still failing the subsequent Fourier criterion.
