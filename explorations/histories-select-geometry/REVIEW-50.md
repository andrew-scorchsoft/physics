# Independent adversarial check of the 50-event reduction and P37 explanation

OpenAI Codex. I checked the written arguments against TILTED, BOOST, TUBES and PLANE-FREEZE. The reduction matters if one wants a smaller certificate for failure of local conformal flatness from comparisons alone. I looked for flat placements with degeneracies, a change of singleton across frames, a late witness escaping the convex-hull argument, or a local causal shortcut. None defeats the stated result under the specified assumptions. I did no numerical work or prior-art assessment.

## Flat obstruction

**Pass.** A realisation uses distinct events. For a finite chronological realisation, a small positive contraction of all times makes null nonedges spacelike and keeps all timelike edges. For a finite causal realisation, a small expansion makes null edges timelike and preserves every spacelike nonedge. Either step preserves the temporal orientation of each edge. Subsequent boosts preserve strictness.

For each finite boost, the transformed spatial columns equal an invertible linear transformation of the columns $x_j-vt_j$. A dependence of their affine lifts has coefficients adding to zero. If both supports have size at most three, all necessary witnesses are still present. With the two supports denoted by $S,T$, the weighted difference of squares in TILTED is affine in the witness time, with slope $2(t_S-t_T)$. The two witnesses to $S$ give negative values on either side of $t_S$, since they precede or follow every member. A singleton instead gives a zero self-square minus a strictly positive average. The reverse inequalities apply to $T$. Thus $F(t_S)-F(t_T)<0$, contradicting $2(t_S-t_T)^2\ge0$. This works even if $t_S=t_T$.

Any dependence with a zero component has both support sizes at most three. A kernel of dimension at least two has a nonzero vector annihilated by a prescribed coordinate functional. Hence the matrix has rank four everywhere. Its signed maximal minors form a continuous generator with every coordinate nonzero throughout the connected open velocity ball. A switch in singleton index would require a zero. Only the one-against-four split remains, so the same anchor lies in the spatial convex hull of the others at every velocity.

Testing the hull inequality against $-n$ at $v=rn$ and letting $r$ increase to one uses continuity only of five finite linear expressions. No limiting Lorentz transformation or boundedness of boosted events enters. The retained late witness $(T,X)$ for the complementary four has $T-n\cdot X>t_j-n\cdot x_j$ for each such $j$ and each unit $n$. For the excluded anchor $i$, $n=(X-x_i)/|X-x_i|$ reverses this inequality strictly. This contradicts the hull bound, regardless of the sign of $T-t_i$. The witness exists for every possible singleton. Exactly $10+10+5+10+10+5=50$ events remain. Minimality does not follow.

## Geometry and sampling

**Pass with the cited scope.** Restrict the full induced realisation in TUBES, including every earlier-to-later comparison. The partial table in TILTED or the P37 labels alone would not establish that stronger assertion. Distinct same-branch rapidities and opposite-branch times give the required strict leading signs. Small rapidity perturbations preserve the finite list of signed coefficients and allow distinct absolute rapidities to separate wave $u$ coordinates. In BOOST the screen curvatures need only differ. Their difference supplies the second cosine coefficient and the fixed transverse shift supplies the sine one. The boost is fixed before the normal-coordinate limit. Restriction creates no new geodesic or path requirement.

Use the ambient relation in a smooth time-oriented strongly causal four-manifold. On the flat side take the smaller Minkowski diamond inside the image of an ambient causally convex neighbourhood as in TUBES. Causal convexity in the original space alone does not ensure that a chart image contains flat straight segments. On the curved side use an ambient causally convex neighbourhood within a convex normal one. Occurrence arbitrarily near a point excludes an entire conformally flat neighbourhood there, and need not imply nonzero Weyl at that point. Claims for arbitrary global charts or a detector with untrusted negative comparisons would go too far.

Deleting five tubes can only increase the minimum retained volume. With the same lower bound $v_*$ the union bound becomes $50\exp(-\rho p_0v_*)$, or $50\exp(-Np_0v_*/V)$ for the conditional count. The latter follows from $\int_{U_j} p/\int_{\rm window}p\ge p_0v_*/V$ and independent retained draws. Only the prefactor and associated logarithm change, with no gain in the established exponents or guarantee of a uniformly useful scale.

## P37 post-test projector

**Pass.** Set $y_i=\sin(2\theta_i)$ for the frozen angles. The five equally spaced samples give $y^\top y=5/2$ and orthogonality to the constant, both first modes and the second cosine. The anchor shift contributes $4s x_i h_i/3=2s y_i/3$, double the desired $s y_i/3$. The real second coefficient agrees, and the three lower modes have already been fitted. Thus $d-mf=(s/3)y=m(2/5)yy^\top f$, since $m\operatorname{Im}Z=s/3$. For $P=2yy^\top/5$, $2P-I$ is orthogonal. The frozen $f_i=\pm1$ give
$$
 f_i d_i/m=3/2+f_i((2P-I)f)_i/2\ge(3-\sqrt5)/2>0.
$$
This uses the specific unit magnitudes in P37. It proves strict first-order sign preservation and leaves the frozen derivative equality false. It does not certify reported finite-scale margins or the full induced order independently.
