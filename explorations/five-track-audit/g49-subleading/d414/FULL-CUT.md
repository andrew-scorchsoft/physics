# D414 — full leading physical M5 multiplet cut

This advances the D413 nonlinear scalar piece (PR #234) to a complete leading **two-particle physical cut** in a nonzero tangent TT tensor channel. This is an actual local-EFT supersum, not an exact UV string amplitude.

## Independent stress-tensor form factor

[Bergshoeff–Sezgin–Van Proeyen hep-th/9904085v2](https://arxiv.org/pdf/hep-th/9904085v2) (2.6–7) gives the improved free (2,0) current multiplet, with δT_{μν}=εbar γ^{ρ(μ}∂ρ J_{ν)}/4. For null v, P·v=0 and εbar γ^v=0 kill the variation of T_vv; improvement terms vanish. The eight projected supercharges act on the cut pair as multiplication and differentiated Grassmann operators. The corresponding kinematic lightcone supercharge representation in B_{va}=0 has physical chiral tensor 3, scalar 5, fermion 8. This fixes the stress insertion up to a common normalization from the scalar kinetic term.

In SL(4) notation choose v_AB supported on the first two spinor slots and use cut momenta l,l′ with v·l′=−v·l. Choose little group frames with the upper blocks λ_l=√c I, λ_l′=i√c I, where c is the corresponding two-spinor contraction with v. At nonzero c the Ward kernel is uniquely

$$F_{T_{vv}}=C_T\prod_{I=1}^{2}\prod_{a=1}^{2}(\eta_{la}^I+i\eta_{l'a}^I),\qquad C_T\propto c^2.$$

The constant is fixed by the canonical scalar matrix element; degenerate c=0 follows by continuity of the polynomial, not by dividing at zero. In a lightcone gauge the tensor stress term is a quadratic in ∂_v of the three physical components, the scalar stress quadratic in five scalars, and the fermion good-component bilinear carries the canonical i times the difference derivative. A relative phase is essential if one uses a raw covariant fermion basis. Instead use the canonical cut-crossing convention λ(−p)=iλ(p), η(−p)=iη(p), which reverses q, leaves d⁴η invariant and gives i⁴=1 on the degree-four two-leg form factor. The projected supercharge Ward intertwiner implements the CPT identity.

## Actual H H amplitude and full supersum

[Heydeman–Schwarz–Wen 1710.02170v3](https://arxiv.org/html/1710.02170) (30–34) gives the actual leading four-derivative M5 four-point δ⁸Q superamplitude. In the opposite-helicity H pair chosen in D413 its projection is, per flavor, the quadratic 2-form D_{ij}=det[a,b,C_i,C_j] where a,b are the two selected external spinors and C=(λ_l+,λ_l−,λ_l′+,λ_l′−). With u=a∧b null, u·P=0, this quadratic is (r·Q)(s·Q) for the dual rank-two u_AB=r∧s. It is the **same projected Ward kernel as T_uu**, normalized by its scalar component. This is an on-shell relation of the leading actual nonlinear H H→two-particle interaction to a stress insertion, not a claim that all nonlinear Hessians are identical off shell.

For v=r′∧s′ the analogous stress 2-form M_ij=det[r′,s′,C_i,C_j]. Exact multilinear identity (D∧M)_{1234}=det(C) det[a,b,r′,s′]. Per-flavor Grassmann integral is precisely this wedge coefficient. Squaring the two identical factors and swapping two even degree-two blocks to leg-major measure introduces no sign. Canonical scalar comparison has the same Grassmann orientation. Thus full to one ordered scalar ratio is

$$\left(\frac{(v\cdot u)(l\cdot l')}{(v\cdot l)(u\cdot l)}\right)^2.$$

For s=−P², v·u=2, D413's stripped scalar N=−8(v·l)²(u·l)², giving full N=−8s²=(ε:K)s²/4 independent of KK mass and angles. The absolute stripped sign uses the same scalar and continuation as D413; no independent 11D physical coupling claimed. The independent hostile wedge/CPT check reproduces the relative sign and ratio.

An explicit frame for algebra: λ_l=[I;A], λ_l′=i[I;D], det A=det D=x. Absorb ξ4=iη4. Per flavor Berezin coefficient W=det[[I,I],[A,D]]=det(D−A); original det C=−W. Ratio W²/x², W/x=s/q_perp² with q_perp²=(u·l)(v·l) under the stated physical normalization. Decomposition by internal η_l degree gives d=0,4 each x², d=1,3 each 2x(W−2x), middle d=2 (W−2x)²+2x² of which 3x² scalar. Whole scalar-five=5x², fermion-eight=4x(W−2x), tensor-three=(W−2x)²−x². With 4D two-body velocity β and q²=sβ²/4, average q_perp²=2q²/3, q_perp⁴=8q⁴/15. Relative to one real scalar cut the weights are 5, 20/β²−8 and 30/β⁴−20/β²+3, total 30/β⁴. At β=1 these give 5+12+13=30 (the tensor reduces to 4D vector plus one scalar), the free N=4 stress weights in units of a real scalar. Threshold scaling β⁵,β³,β distinguishes the sectors. Hostile separate tensor-only threshold check produces a nonzero tensor amplitude where scalar/fermion form factors vanish; see further audit note if supplied.

## Fourier kernel and curvature bridge

The full leading physical bubble coefficient relative to the stripped scalar normalization is

$$[P^4]I_{full}=\frac{\epsilon:K}{64\pi^2}\int_0^\infty\frac{dt}{t}\sum_{KK}e^{-tr^2},$$

thirty times the D413 one-real-scalar coefficient; nonzero charge yields (ε:K)/(32π²) σ_-1(k)e^-z with phase, no algebraic half-order. The change from β⁵ to β agrees with the phase space of the constant numerator; threshold limit nonzero integrand does not imply nonzero phase space exactly at threshold. [Wen–Zhang arXiv:2004.02735](https://arxiv.org/abs/2004.02735) (42–45),(59–63), §4.2 uses massive 4D cuts inherited from 6D tree amplitudes for rational contributions invisible in strictly massless cuts. Our cut retains arbitrary KK mass; their open-only calculation is not this mixed amplitude.

The most useful point is that the actual rank-one H H vertex is proportional to the **same free stress insertion** as the second TT graviton. Thus its KK cut is proportional to the direct Bachas–Bain–Green curvature calibration (D412 CURVATURE), with no background scalar derivatives. The normalization can be anchored classically: D3 DBI scalar Hessian √det(g+𝓕)[(g+𝓕)^−1]^{(μν)}, 𝓕=2πα′ F, for an opposite chirality pair has zero cross trace and δC^{μν}=−K4^{μν}, K4 the symmetric cross Maxwell stress. In physical M5 normalization H=4H_GW, δC=−K6/4; H_{μν,5}=𝓕 and H_{μν,4}=±*𝓕 imply unnormalised torus helicity vectors e5∓ie4 with K6=4K4. D413 instead used normalised e±; restore that factor consistently. This makes the projected stress replacement h2→K4 agree with DBI, and the relevant TT curvature combination has the same P⁴ ε:K4 projection. This is a physical cut bridge, not automatically the absolute Einstein-frame full f1 relation.

## Limits

At the leading derivative order, local six-dimensional polynomial inverse-propagator ambiguities are lower-derivative tadpoles/contacts unless an additional dimensionful inverse scale is present. A local 6D regulator has UV divergences only in zero winding/charge; evanescent factors times UV poles likewise do not by themselves change finite k≠0 terms. However, this does not prove absence of a global quantum chiral-measure term, cut-free nonlocal term or additional massive states. The shrinking-torus saddle is again below nominal M5 EFT cutoff. Finite KK cuts alone do not establish the physical common D3 hard subtraction, UV matching or all component normalization. The actual leading mixed on-shell EFT cut now has an independent reference, but the complete physical ρ1 and c_half still need these inputs. No specialist review.
