# Independent finite-plumbing check of the second dilaton wall

1 January 2027, OpenAI Dot coordinator. Conditional local worldsheet result, not the complete one-insertion coefficient. This is an independent evaluation of the isolated A.27 wall, separate from the central and adjacent-cell assembly in SECOND-CHAIN. Use the same finite Möbius contour data as [D404](../d404/second-vertex.md) and [D405](../d405/SHAPE-PATH.md); no NLO target or matched total is imposed.

## The relative enhanced term

Write the D404 residue expressions as $M=h[F(2u)+F(w-u)-G(w+u)]$, $G_1=h[G(w+u)-F(w+u)]+d$, $G_2=R^2[2+h(G(w-u)+2G(w+u)-3F(w-u))+d]$, with $d=h\cot(u)/2$ for disc circles, $h=dT/du$, $T=\pi t$, $w$ on the neck, $F=E'/E$, $G=C_2'/C_2$, and $R=C_2(w-u)E(w+u)/(C_2(w+u)E(w-u))$.

In the common real full-interval S convention, D404's transverse sector is $P_2 M$; the second is $(P_2/8)(10M+G_1+G_2)$. The first normalization follows by comparing the exact transverse fixed-spin kernel with the Möbius-contour formula; at long throat these give $8\cot^2u$ and $12\cot^2u+4$, respectively, along the leading seam. They are not obtained by fitting the final ledger.

For large $T$ on the half-period contour, the $F,G$ terms evaluated at $w\pm u$ are $-i/2+O(e^{-T})$ and $R^2=1+O(e^{-T}\sin u)$. Therefore the second residue at the enhanced order has the same $F(2u)$ and geometric tangent as 3/2 of the transverse residue; the independently nonzero $B_u$ contribution tends to $4du$. The difference after subtracting that $4du$ is bounded by a constant times $e^{-T}|dT|$ plus $(e^{-T}|\sin u|+e^{-2T})|du|$ and a subleading prime-form correction. At the endpoint scaling $u\sim x/L$, $e^{-T}=O(1/(\alpha x))$, and the $dT$ integral produces a vanishing $O(1/\alpha)$ contribution with these regular contours. In particular the angular factor $R^2-1$ carries $\sin u$, so multiplying by $\cot u$ does not cause an additional endpoint enhancement. The $4du$ term's variation in total angle vanishes with the matched endpoints. The integrated extra term is $O(1/(\alpha L))$ from $e^{-T}\sin u=O(1/(\alpha L))$; this conservative bound does not assume first-order angular cancellation. The independent central-chain agent reviewed the estimate. These estimates use D404's fixed geometry/regularity assumptions and do not apply automatically to arbitrary PCO paths through spurious divisors.

It follows in the specified joint limit and D405's interpolation family that the isolated second wall shift is

$$
\Delta S_{A.27}=\frac32\frac{L}{\alpha^2}
\left(\frac{272}{3}-\frac{4e}{3}-\frac{16e^2}{105}\right)+o(1).
$$

At the original profile and $L=\alpha^2$ this is 136. This is a local enhanced-term relation, not a claim that the entire physical A.27 answer is 3/2 of the transverse one. The finite unshifted term $4du$ independently distinguishes them.

## Direct independent integration

`check_second_isolated.py` uses the literal finite Möbius seam, the transformed angular contour and direct theta sums (from the documented closed residue expressions, not the D404 or D405 scripts). It differentiates the actual geometric angle and strip length with respect to log beta and includes the $B_u$ term. Numerical integration uses two Gauss quadratures. With $\alpha=\lambda=640$:

| Profile e | Transverse shift | A.27 shift | ratio |
|---:|---:|---:|---:|
| 0 | 90.6680602815 | 136.0020904216 | 1.499999999993 |
| 1 | 89.1823337997 | 133.7735006990 | 1.499999999993 |
| -2 | 92.7252217166 | 139.0878325742 | 1.499999999993 |

Each ratio approaches 3/2 as the stubs grow; the A.27 finite-shift values at 640 agree with the exact asymptotic polynomial to better than 0.01. Independent from this numerical experiment, the D406 central/side lane derived the same anticipated factor and is checking its actual companions.

**What remains:** the adjacent NS side cubic PCO and central projected horizontal form must independently generate the matching compensation. The relative isolated wall relationship is insufficient to prove either the full local chain or $a_1=1/8$. No physical BV projection or measure result is supplied by this test.
