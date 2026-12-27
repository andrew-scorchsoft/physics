# What even a full set of separate views can miss

D103 · 27 December 2026 · Conditional on the estimates of [EVEN91](EVEN91.md) · [Prior work](PRIOR103.md)

A quarter turn separates [the particular histories in Figure 6](TURN103.md). Here is a different pair that resists even oblique views. The extra issue is the term **linear** in the change. At a general angle the profile need not be odd under the reversal in [ODD91](ODD91.md), even if its temporal factor is odd.

## Statement and ways the argument could fail

Use the G21 cubes and logarithmic band. A view consists of any fixed common spatial rotation and translation of both windows, a fixed separation $R\ge4$ and, optionally, a common time translation with the entire temporal support still strictly inside the gap. Each view uses its own homogeneous comparison. We compare population covariances **within** each view for arbitrary fixed smooth transverse gains. We do not rotate the laboratory perturbation. This result excludes neither higher-order information nor cross covariances of different views on the same point process.

Write $s=t-2$ in lab units. For a fixed spatial polynomial $P$ of degree at most $m$, take the change
$$
 G(t,\mathbf r)=H(s)P(\mathbf r),\qquad
 \int_{\mathbb R}s^k H(s)\,ds=0\quad(0\le k\le m),                \tag{1}
$$
where $H$ is smooth with compact support in $(-3/2,3/2)$. Use nominal relative intensity $1+bG/X$ as in [BULK](BULK.md). Use one common smooth cutoff equal to one near all relevant hulls for any finite collection of views. Equivalently clamp the argument $bG/X$ smoothly outside $[-1/2,1/2]$ to keep the intensity positive and bounded everywhere. On each fixed compact hull and a neighbourhood, this eventually makes no change. All limits are pointwise in the chosen view.

**Claim.** The leading covariance is homogeneous. The first correction for a *single* fixed sign is exactly the sign average specified by [EVEN91, equation (10)](EVEN91.md#9-extension-to-a-profile-that-vanishes-on-the-whole-family-of-segments). In particular for $P=4(z^2-y^2)$ two disjoint time profiles can agree for every such view through this order.

A straight segment gives zero average by (1) because its spatial position is affine in $s$. This alone cannot justify the claim. A nonzero linear contribution could arise from random wandering, incomplete endpoint convergence or a linear error in freezing a visit. We test these terms before using the even formula.

## The linear part on the full inverse

Use the restricted expansion of EVEN91 §§2–6, including its exact squared endpoint factors in (2). In this note $L$ means the smearing scale of those estimates. The relative unit for a path integral is $\mathcal V$ there. The step count $n$ is of order $X$ and $\epsilon=b/X$ denotes the intensity coefficient here. With no exceptional step, the difference of the products of frozen scalar factors, divided by two, is
$$
 \tfrac12\bigg(\prod_i\sqrt{1+\epsilon G_i}-
                     \prod_i\sqrt{1-\epsilon G_i}\bigg)
 =\frac{\epsilon}{2}\sum_i G_i+o(X^{-1})
$$
in integrated relative error. The exponent is bounded, and the errors are bounded by a constant times
$n|\epsilon|^3+|\epsilon\sum G_i|^3+n\epsilon^2|\epsilon\sum G_i|$.
Apply (3) and (5) there. With one exceptional density $\epsilon d_x$ from (4), replace the other scalar factors by one with error $o(X^{-1})$ by the same bounds, since that insertion already costs $O(X^{-1})$. Two such insertions or the remainder in (4) cost $O(X^{-2})$. It remains to eliminate the displayed linear sum and the single exceptional density.

### Permute the unchanged steps before moving either end

With $n$ homogeneous steps, write $U_j$ for the displacement in $L$ units as in EVEN91, followed here by the fixed inverse boost and spatial rotation. The lab displacement in window units is $U_j/X$. Let $p(a)$ interpolate between the **actual** two central endpoints in lab units. Under the endpoint restrictions the lab time interval contains the support with a fixed margin and its slope is bounded away from zero. All straight interpolants are in a common compact set. The endpoint factors, order cutoffs and total displacement are unchanged by permuting these $n$ steps. Every intermediate point stays causal between the same endpoints.

Average over permutations at fixed steps. At fraction $a=i/n$ the displacement $W_i$ from the interpolant has mean zero. Sampling without replacement gives
$$
 \mathbb E_\pi W_i W_i^\top
 =\frac{n}{(n-1)X^2}a(1-a)
      \sum_{j=1}^n(U_j-\bar U)(U_j-\bar U)^\top .
$$
This follows by counting inclusion of one index and of two distinct indices. The third-order Taylor remainders in the sum over $i$ cost $O(n X^{3/2}/X^3)=o(1)$ after integration by EVEN91 (3), since the deviation times $X$ is bounded by twice the centred maximum up to the fixed coordinate change.

The zeroth-order sum $\sum_i G(p(i/n))$ is $O(1/n)$ by the composite trapezoid bound, compact support at both ends and (1). The linear Taylor term vanishes by permutation. The quadratic term uses
$$
 \int_0^1 a(1-a)\,\nabla^2 G(p(a))\,da=0 .
$$
Indeed with $r$ time derivatives and $2-r$ spatial derivatives the integrand is $H^{(r)}$ times a polynomial of degree at most $m+r$ in lab time. Integrate by parts $r$ times. Zero spatial derivatives of a constant polynomial pose no problem. The grid sum is again $O(1/n)$ uniformly. The matrix multiplying it is bounded, even by the deterministic bound $\sum |U_j|\le C X$ for future causal steps with bounded total lab duration. Thus the entire linear sum integrates to $o(1)$ before multiplication by $\epsilon$.

### Translate the exceptional visit along the same line

In the integral with one exceptional step of displacement $w$, replace its start by $p(i/n)$. Here a subscript on $d$ in lab units is converted back to the starting coordinates of EVEN91 (4). The distance costs $C(M_{n-1}+K_1)/X$ in those lab units, by subtracting the linear interpolation as in (5). The translated derivative bound of (4), the one-insertion bound of §3 and the factor $\epsilon$ give integrated cost $O(X^{-3/2})$. Now put the distinguished step in a fixed slot and sum the densities over all its former places. This works because the interpolant depends only on the endpoints and the remaining factors depend on the unchanged list and total displacement, independently of the slot.

For $|w|/L\le(\log X)^2$ we have exactly
$$
 \int_0^1 d_{p(a)}(w)\,da=0 .                                      \tag{2}
$$
The linear column coefficient in [COLUMNS §1](COLUMNS.md#the-term-of-degree-one) is linear in the field and its diamond averages inside that single visit. All intermediate tips and diamonds are within the causal interval by retarded support. The displacement from the visit start there is $O((\log X)^2/X)$ in lab units. Thus for every fixed such relative displacement $r$, $\int_0^1 G(p(a)+r)\,da=0$ by (1), including the full support with room to spare. One may enlarge the flat part of the cutoff over the compact set of interpolants and a fixed neighbourhood. Translation leaves every homogeneous operator unchanged. The integral therefore kills the true linear coefficient as well as the frozen one. Equivalently integrate the translated Volterra series term by term on the bounded time slab at each fixed $X$, where the factorial bound from time ordering permits this. The square introduces only a homogeneous multiplier and linear starting term at this degree.

The tail omitted from (2) is superpolynomially small by (4). For the grid average in (2) the Riemann error has a displacement majorant of weighted mass $O(1/(nX))$, by the translated derivative bound in (4) and bounded speed of the interpolant. The **supremum before integration** in that estimate allows dependence of the interpolant on $w$. Restoring the sum over places and $\epsilon$ costs only $O(X^{-2})$ in the relative integral. This eliminates the last linear term. The even formula now gives the claim for variances and polarisation gives it for every covariance.

## An explicit ambiguity at every angle

For the quadrupole take a nonzero smooth even function $\varphi$ of half-width 0.03 with zero integral, for instance a second derivative of a smooth even compact bump. Put $h=\varphi'$. Its moments through degree two vanish by integration by parts and evenness. Take the two lists of offsets
$$
 C_1=\{\pm\sqrt j/2:j\in\{1,5,6\}\},\qquad
 C_2=\{\pm\sqrt j/2:j\in\{2,3,7\}\},
 \qquad H_C(s)=\sum_{d\in C} h(s-d).
$$
Their twelve supports are disjoint inside the gap. The power sums of the two lists agree through degree four. Indeed the triples have the same sum 12 and sum of squares 62, and reflection kills odd powers.

Here is why the power sums control the **whole** first correction for each view. Use $g,l,h_\perp$ for the line field, boosted axial derivative and transverse gradient in EVEN91 (10). In the local coordinate $r=s-d$ on one translated pulse, each is a polynomial in $d$ of degree at most two with coefficients depending on $r$, the pose and the transverse coordinate. Every pulse has zero integral for each of $g,l,h_\perp$ separately by (1) and integration by parts. Their primitives therefore have disjoint supports too. In the axial bridge term the variance of the primitive subtracts its squared mean. In fact each axial primitive has zero mean. Integrate by parts against the affine time fraction. Each spatial derivative lowers the degree by one and the time derivative transfers to the polynomial, leaving degree at most two.

Consequently the local square and the two primitive squares in (10) integrate to sums of a common polynomial of degree at most four evaluated at the offsets, pointwise across the aperture. Matching power sums makes all three equal. This establishes agreement for a single physical sign and for all the specified separate views. For a spatial polynomial of degree $m$, the same argument needs individual pulse moments through $m$ and matched offset powers through $2m$. The equal-power construction is classical. The issue here is why it suffices for the sampled inverse with both endpoint count factors.

## What remains open

Do mixed covariances between different window pairs on the same sample reveal the separation at these orders? An experiment that moves an endpoint into the support, or a non-polynomial spatial modulation, need not have the moment cancellation above. This argument does not give identical finite laws, full time reconstruction or any physical sensitivity forecast.
