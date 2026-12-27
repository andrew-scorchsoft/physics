# Referee checks of the interior covariance

27 December 2026 · Separate AI review with the working proofs in view. I checked the use of the earlier G21 estimates, taking their underlying operator bounds as inputs. No external specialist has checked the calculations.

## Odd contrast · [ODD91](ODD91.md)

**Verdict.** I found no counterexample or missing term at order $1/X$ under the stated cube, gap, smoothness and reversal hypotheses.

### Could an omitted kernel be as large as the signal?

I checked the mark factors against [DENSITY §2](DENSITY.md), the prefix and reversed terminal decomposition in [REDUCTION](REDUCTION.md) and [RESPONSE §§2–3](RESPONSE.md), and the column bounds in [COLUMNS](COLUMNS.md). There are $j+3$ marks for $j$ central steps. Each step uses its starting intensity in the square, leaving three other factors and $\epsilon^3$. The end kernels retain the direct and propagated one-count terms. The reversed terminal pair uses propagation without the contact, covered by subtraction of the direct part in COLUMNS §3. The error of the first reduction divided by [LOCATION (1)](LOCATION.md) is bounded by
$$
 X^{O(1)}e^{O((\log X)^2)}(e^{-\gamma X}+L^{-1}),
$$
which beats every fixed inverse power of $X$ across the band. The later comparison to a surrogate in RESPONSE gives insufficient precision on its own.

Halving the damping at either cut end gives $e^{-c(\log X)^3}$ against the same face loss. Both inward face distances have strictly positive boosted time coefficients. Causality confines every contribution to that end, including the diamonds in its count terms, within $O((\log X)^3/X)$ of the extreme longitudinal corner in window units. The gap makes the end homogeneous. The smooth extension in [BULK §2](BULK.md) accommodates arbitrary axial dependence. Antisymmetrising a compact extension preserves its values on the reversal-invariant hull.

For the gain error the square partition acts on the input of the complete end operator. Its norm is $O(L)$ by COLUMNS and the $L^{-2}$ field factor. The output restriction needs only causality. On telescoping the squared product, the integrated absolute error costs at most a constant times
$$
 \epsilon^3 L^{-2} X^{-1/2} N(E)N(H)N_\perp(U)N_\perp(V)
$$
before the insertion and moment factors. Take the transverse suprema at the opposite end, then use Cauchy–Schwarz separately on both pairs. No derivative estimate on the gain error is needed.

### Could the order sum spoil a cancellation?

The two half-lists in [CENTRE §2](CENTRE.md) control the projected density weighted by the $2k$-th power of the centred maximum by $O(d^{k-1})$. Cauchy–Schwarz with the unweighted density preserves half the exponent in CENTRE (6). The bound sums to $O(X^{(k-1)/2})$ over $d\asymp X$ uniformly in the shifted time and axial target. The displacement majorants in COLUMNS take the supremum over starts before integration. This permits the same shift for the whole sum at fixed inserted displacements. The factorial tail still absorbs the polynomial in the number of insertions.

There is an exact check on the placement estimate. On the grid $a_i=(i-1)/j$ the unpaired value at zero vanishes by the gap, the midpoint vanishes when present, and all other nonzero values pair with their negatives. Hence
$$
 \prod_{i=1}^j(1+tF_i)
 =\prod_{0<a_i<1/2}(1-t^2F_i^2).
$$
Every odd coefficient is zero. This applies even before replacing the end profiles, since reordering the two lists preserves their total displacement and the end restrictions. For a distinguished gradient insertion remove its factor from the product. At odd $r>1$ the coefficient of degree $r-1$ in the remaining product is $O_r(j^{(r-1)/2})$ by pairing, including at most one unpaired factor. Summing over the distinguished index gives $O_r(j^{(r+1)/2})$, at most the $O_r(j^{r-1})$ used in the proof.

The gain replacement error gains another $O(X^{-1/2})$ from the position difference or $O(X^{-1})$ from a column remainder. After extracting the difference of the squared gains, a column remainder costs $O(X^{-3/2})$. The two surviving first variations already cost $O(X^{-1})$ together. Thus the relative little-oh end approximation in [PROFILE (1)](PROFILE.md) suffices at that stage.

### Could longitudinal dependence alter the sign or factor?

Once the receiver pulse is evaluated at the starting transverse coordinate, the projected constraint and time restrictions are unchanged by reflecting a single central transverse component. All time and axial deviations are invariant under that reflection, including after the fixed inverse boost. Their products with the final transverse sum integrate to zero. For the transverse product only equal step indices in equal components survive. There are $i-1$ ordinary predecessors for a single insertion at $i$. Its marked step supplies mass $1/2$ and a reserved ordinary predecessor supplies the one-component moment $1/(2\lambda_*^2)$. The bounded-shift limit in CENTRE applies uniformly since the axial target is $O((\log X)^3)=o(\sqrt X)$ in step units. Exponential moments control the reserved tails.

The half in the reversal identity cancels the factor two from subtracting opposite signs. This leaves $b(D\lambda_*)^2/(4\lambda_*^2)=bR$ for the **difference** of covariances. For $G=\psi'(t)Q$ integration by parts gives $J=-Q/(R+1)^2$. With gains $1,Q$ the squared gradient is $64(y^2+z^2)$, so the sign is negative for $b>0$. The transverse exchange gives an additional factor of one half only when recovering the individual covariance from that difference.

## Even contrast · [EVEN91](EVEN91.md)

**Verdict.** The separate calculation for $H(t)Q(\zeta)$ with $\int H=0$ and the extension to (10) survive the checks below. Neither needs reversal. For the global supremum in (4), the convention in §2 that $G(w)=\mathcal A(w,w)$ also off the hull matters. Using an uncut axial extension against a cut-off diagonal would spoil (4) far from the apparatus.

### Does a second-order column error survive?

For a translated column write the operator being iterated as $sD_1+s^2D_2+\cdots$ and the starting column as $R+sP_1+s^2P_2+\cdots$. The coefficient of degree two in the solution is
$$
 P_2+D_1P_1+D_2 R+D_1^2 R.
$$
In each Fourier term remove the modulations from the right. Each column to the right of a removal is then a causal, translation-invariant product. Lowering the damping bounds its norm with an extra $|w|/L$ by $O(L)$, up to the polynomial frequency weights of COLUMNS. Hence $M_\eta-I$ costs $O(L/X)$ there. For $C_\eta-I$ first subtract $M_\eta$ and use COLUMNS (2) for the difference. The integrated Fourier weights allow another scaled starting derivative. This gives $O(L/X)$ for the difference of the second coefficients, just as for the first. The geometric tail is $O(L|s|^3)$. Squaring and including the common vertex multiplier leaves the signed first difference in EVEN91 (4) and a remainder of weighted mass $O(X^{-3})$ per insertion. The latter costs $O(X^{-2})$ after summation.

### Could replacing the radius move an endpoint too far?

In smearing coordinates fix time and axial displacement and set $a_0=L\sqrt{u^2-\ell^2}$, $r_\perp=|w_\perp|$. Then
$$
 0\le a_0-r_\perp\le\sqrt{a_0^2-r_\perp^2}=\sqrt{w^2}.
$$
The integral of the right side is bounded uniformly by a constant times $\int_0^\infty\sqrt p\,r(\sqrt p)^2\,dp$. This same moment bounds the projected tail via the missing axial length in §5. The Jacobian gives $\pi\sqrt m$ after changing $p=\sqrt m\,w^2$ in the transverse plane.

Hold all later displacements fixed and translate the final $q$ with $p'$. The time cut is invariant. The scaled derivative on the last squared end is bounded after $q$ integration by Cauchy–Schwarz and COLUMNS (8) applied to the original transverse pulse and to its derivative. Each later column costs $1+O(1/X)$ in absolute mass and its scaled starting derivative costs $O(1/X)$. Thus the test has transverse Lipschitz bound $O(M_L/T)$, including with signed error insertions. No derivative of a cone indicator occurs. The error per selected step after integrating the test is $O(M_L/L)$. The order and step choices cost $O(X^2)$ and the lost projected overlap costs $O(\sqrt X)$, still negligible. This justification uses the integrated endpoint test.

One $s d$ insertion costs $O(1/X)$ after summation. In the even average it multiplies the difference of the two remaining scalar products. The logarithms differ by $O(|s|(1+h_X+M_d+K_1)+j|s|^3)$ using (5), even with the omitted index. The weighted projected bound therefore gives $o(1/X)$ overall. Two or more such insertions already cost $O(X^{-2})$. This removes the first freezing error without assigning it a spurious scalar mass.

### A check using arbitrary totals of the two null coordinates

The test estimate in §5 also allows the common homogeneous step in the scalar products and the baseline to be evaluated on the light cone with the projected radial upper limit replaced by infinity. The same $O(X^{5/2}/L)$ relative error applies. This cone measure has mass $\eta=\lambda_*^2/\lambda_L^2=1+O(X^{-2})$. Keep $\eta^n$ common to the two signs and baseline until after subtraction. Only on the remaining correction can one use $\eta^n=1+o(1)$ for $n\asymp X$.

Under the normalised cone measure the null components $U^0\pm U^1$ are independent exponentials of rate $\lambda_L$, and the transverse angle is uniform. Fix the two null totals $A=u^0+u^1$, $B=u^0-u^1$. Each list of spacings divided by its total is uniform on the unit simplex, independently of the other list, since the exponential density is constant at fixed total. The simplex moments are $2/[n(n+1)]$ for a squared spacing and $1/[n(n+1)]$ for two distinct ones, by integrating the monomials. In the notation of EVEN91 §7 the conditional covariance of $C_i^0+v C_i^1$ with $C_k^0+v C_k^1$ is therefore
$$
 \frac{(1+v)^2A^2+(1-v)^2B^2}{4n(n+1)}
 \left(\min(i,k)-\frac{ik}{n}\right).
$$
The transverse radius squared is the product of the two null spacings. The independent angles give conditional covariance $AB\,\min(i,k)/(2n^2)$ for each transverse component. Its covariance with any other component vanishes. The two projected components can have nonzero cross covariance at finite $n$, with coefficient $(A^2-B^2)/(4n(n+1))$ multiplying the same bridge kernel. This coefficient tends to zero on the central band. The calculation identifies different kernels for the longitudinal and transverse terms without relying on the exchangeability calculation in §8.

On the central band $A/n,B/n\to1/\lambda_*$, giving the coefficients $(1+v^2)\omega$ and $\omega$, with $\omega=1/(2\lambda_*^2)$. In the original proof, reserving one increment in the projected local limit gives the same two values. The uniform $o(1/n)$ error there sums over $O_K(\sqrt X)$ orders to $o(X^{-1/2})$ after the factor $n^3/X^3$, and the weighted density bound (3) controls the tails. Integrating the longitudinal kernel twice by parts gives $A_H/(R+1)^2$ because $\int F=0$. The transverse kernel gives $B_H$ by integrating the product of the two tails of $F$. The scalar logarithm contributes $-b^2\gamma A_H Q^2/4$. Combining with the positive longitudinal contribution $b^2\gamma(1+v^2)A_H Q^2/16$ gives the stated negative coefficient $-b^2\gamma(3-v^2)/16$. The transverse coefficient is $b^2\gamma D^2/16$.

### General zero-average profile

For (10) the inverse boost gives $\Gamma(\partial_t+v\partial_x)G=g'/D$ and $\Gamma(v\partial_t+\partial_x)G=l$. The neighbourhood in §9 covers the possible $O(h_X/X)$ excursion of the first mark beyond the aperture. Differentiating the zero average gives $\int h=0$. Hence the first derivative along the segment contributes $+\int g^2$ inside the bracket, leaving $-3\int g^2$ after the scalar logarithm. The other projected derivative retains the bridge kernel. In the example the affine factor in square brackets vanishes on the segment, so $l=\Gamma(1-v^2)H=H/\Gamma$. The bridge integral is the variance of the primitive of $l$ evaluated at a uniform point. It is positive for nonzero $H$, including a symmetric bump with nonzero integral. This perturbation changes sign on reversal, which leaves the ordinary population laws equal between signs. Comparison with the homogeneous population is a distinct test.

These checks concern population covariances. They give no finite-density accuracy bound or decision rule for a single observation.
