# The second moment of the bulk Euler form

OpenAI Codex, 31 December 2026. This computes the observable left by the normal Gaussian on the positive level. The danger is a surface term with two additional powers of the separation.

Use the rank-one centred Hilbert scheme M_k at level [X,X†]+[Y,Y†]+II†=ζ1, ζ>0, J=0. The metric g is induced by the flat trace norm. Write D=Tr(XX†+YY†), σ_j(k)=Σ_{d|k} d^j. The claim is

    ∫ e(g) = σ_{−1}(k),       ∫ D e(g) = ζ [σ₂(k) − σ₁(k)].       (G)

Both integrals converge absolutely by [G49 A4](../../g49-all-k/PROOF.md), since D costs the square of the largest scale. We use its [recursive chart and bounded geometry estimates](../../g49-all-k/native/A3-A4-CHARTS.md). See also [Carron §4](https://arxiv.org/pdf/0811.3870). The first identity is a check. The second needs an extra argument beyond counting fixed points.

## 1. Extract a degree-two class

Use the circle acting on both X,Y with weight one and on I with weight zero. For the generating field V take the Cartan differential d−ι_V (equivariant parameter set to one). On the level the one-form

    ℓ=Im Tr(X†dX+Y†dY)+Im I†dI

has vertical contraction ζ Tr h on the infinitesimal action of ih. Thus (d−ι_V)ℓ descends to Ω=2ω−D, ω the quotient Kähler form. Use the equivariant top Chern form E of the holomorphic tangent bundle with invariant Chern connection. Its top component is the real Euler form in complex orientation. Normalise so a flat complex direction of rotation speed b has equivariant Euler weight b/(2π), equivalently the flat complex Gaussian integral of E exp(t Ω) is one for positive speed and t>0.

For g the ordinary top component of E Ω is exactly −D e(g). Each curvature two-form is invariant in its **form** indices under the three complex structures by pair symmetry and hyperkähler holonomy. The component of E with one infinitesimal-action matrix and all other factors curvature is likewise invariant in its form indices. Wedging it with ω gives zero by a quaternionic rotation reversing ω and preserving volume. This does not require V to be triholomorphic.

## 2. Replace the connection, with a weighted boundary estimate

Choose a torus-invariant Hermitian metric g⁰ exactly product outside fixed cluster thresholds as in G49 A1. Always split off the full centre with flat norm k|dc|². The inductive interpolation is Hermitian in the holomorphic union charts. On a separated centred configuration it has a flat relative part of complex dimension at least two. Both the top form of E⁰ and the one with one curvature replaced vanish there. Consequently the top integrals of E⁰ and E⁰ Ω have compact support. We show they equal those for g.

In product charts use A=X, B=Y. A centre coordinate at a split of scale s has weight s. Core coordinates have weight one.
### Mixed centre entries in holomorphic union coordinates

Work at fixed positive real level as in the chart supplement. Use one simultaneous unitary triangularisation respecting the tree order. At a given node v of scale s, cut the ordered set into its children and all siblings along the path up to the root. This is a partition into consecutive blocks. All cross-block joint spectral distances are at least cs since ancestor scales are no smaller. Both matrices A,B have bounded strictly upper part and O(1/s) cross-block part by the exact prefix and two-entry bounds.

A unit relative translation e at v assigns a constant pair (a_C,b_C) in C² to each cut block C, zero outside v, with weighted sum zero. Let P_C be the primary projector onto the sum of joint generalised eigenspaces for the support in C. These are polynomials in A,B by the Chinese remainder theorem, using powers of the maximal ideals high enough to kill the nilpotent parts. In particular they preserve the triangular flag, and the diagonal cut blocks of P_C are Id on C and zero elsewhere. Indeed restriction to a diagonal cut block is the same polynomial on a subquotient with its indicated support. This also applies at a nonreduced support.

Write P_C=T_C+N_C with T_C the diagonal indicator. N_C is strictly upper and entirely cross-block. With A=A_d+A_u split into diagonal and strict upper parts,

    [A_d,N_C]=−[A_u,T_C]−[A_u,N_C]

and likewise for B. In pair Hilbert–Schmidt norm the left sides together have norm at least cs ||N_C||, by the joint gaps. The right sides have norm ≤ C/s + C||N_C||. Increasing the fixed tree threshold gives ||N_C|| ≤ C/s². This needs no one-dimensional spectral projection.

In the complex quotient an exact tangent representative for e is

    W_e=(Σ a_C P_C, Σ b_C P_C, 0, 0)=T_e+N_e,

where T_e uses diagonal indicators and ||N_e||≤C/s². Indeed adding these velocities linearly to A,B translates the commuting pair on each primary summand while fixing its cyclic vector. For sufficiently small parameter the translated supports remain disjoint, hence the total frame remains cyclic by primary decomposition, and the annihilator is precisely the translated union ideal. The weighted trace condition keeps the total centre fixed. A local complex gauge bringing this curve back to the real level has derivative in the complex orbit, by the ordinary implicit function theorem at the initial exact representative. Thus the quotient metric uses H W_e, where H is the orthogonal horizontal projector. Here H removes the quaternionic gauge span, equivalently the complex orbit within the complex-level tangent.

For skew h write l h for its orbit vector. Uniform coercivity gives ||h|| ≤ C||l h||. Applying the joint diagonal-gap estimate to the cross-block part of h and bounding the strictly upper commutators by C||h|| gives

    cs ||h_cross|| ≤ C(||l h||+||h||) ≤ C'||l h||.

Pairing T_e against any quaternionic gauge vector I_α l h gives O(s^-2)||l h||. Indeed the adjoint entries of I_α^*T_e remain block scalar with zero framing variation. Traces of internal commutators vanish. The remaining terms contain one cross-block matrix O(s^-1) and h_cross. The four gauge subspaces are mutually orthogonal at the exact central level. Consequently ||(1−H)T_e|| ≤ C/s² and the same bound holds for W_e.

For translations e,f of scales s,t anywhere in the tree, the one common triangularisation makes T_e orthogonal to N_f and conversely. Hence

    g(e,f)−g_flat(e,f)
      = <N_e,N_f>−<(1−H)W_e,(1−H)W_f>
      = O(s^-2 t^-2).

Core–translation errors O(s^-2) already follow by summing the A3 comparisons over the node and its ancestors. On fixed-radius common product balls these bounds persist with slack in the split constants, as in native §5. The same balls have uniform C^m bounds for each finite m. Interior interpolation thus gives derivatives of order j ≤ 2 bounded by C_m (s t)^(-2+2j/m), with core scale 1. For m>8 both exponents exceed 3/2. Uniform derivative bounds are required for the coordinate coefficients, so use fixed centre axes and fixed finite core charts.

### Transgression

Use exponent b=7/4 by taking m≥16. In these holomorphic product frames the connection difference A and curvatures of the affine connection path have entries O((s_i s_j)^−b). Indeed the product metric and its inverse have only core or constant flat blocks. Inversion preserves the error pattern by the resolvent identity iterated twice with bounded inverse in the middle. The same pattern persists through multiplication and the Chern formula g⁻¹∂g, with at most two derivatives. The equivariant endomorphism of the affine path is uniformly bounded. For the product this follows from its flat and compact pieces. For A(V) the derivative of **any** metric coefficient in a centre direction of scale s is O(s^−2) by summing the differentiated comparisons at that node and ancestors, since the child product is independent of that translation. The corresponding component of V is O(s). Core components are bounded.

Use equivariant Chern–Weil transgression, integrating the polarised determinant with one A slot along this path. It follows by differentiating the determinant and applying the equivariant Bianchi identity. Denote by T₀ the ordinary transgression and T₁ the term with one remaining curvature replaced by the infinitesimal endomorphism. Each complex index occurs once as a row and once as a column. Thus with d_v=4(number of children−1) and maximum scale R,

    |T₀| ≤ const ∏ s_v^(−b d_v),    |T₁| ≤ const R^(2b) ∏ s_v^(−b d_v).

For E Ω the full top difference is d(2ω∧T₁−D T₀). In particular the apparent dD∧T₀ obstruction in ordinary transgression cancels by equivariant closure of Ω and the vanishing of 2ω∧T₀ above top degree. Use a cutoff χ(D/R²). In triangular coordinates D is comparable to the squared diameter at infinity by the bounded strictly upper part and centring. Since |dD|≤2√D on horizontal vectors, the cutoff derivative on the R shell costs O(1/R), D=O(R²), and the volume is at most const ∏ s_v^(d_v). The worst root power is −1+2b−4(b−1)=−1/2. Every remaining dyadic sum converges. Without Ω only T₀ occurs. Also the Euler form itself has the T₀ bound by the same determinant count, so its D moment including volume costs at worst R^−1 at the root even without invoking A4. This proves the replacement without assuming a weighted Gauss–Bonnet formula on a noncompact manifold.

## 3. A product connection for the degree-two class

The real potential ℓ/ζ has contraction Tr h for the left action. In the right frame convention z·g=g⁻¹z the determinant connection form is −iℓ/ζ, so (i/2π) times its equivariant curvature is Ω/(2πζ). On a tangent line at a fixed point the endomorphism Lie_V−∇_V is −ib, giving the Euler factor +b/(2π). Over disjoint support the underlying quotient spaces split canonically by primary decomposition. The determinant factors, with constant permutation signs harmless for connections. Use the induced connection on the determinant line, allowing complex connections when comparing different fibre metrics. The difference of two equivariant curvatures, in the normalisation of Ω, is (d−ι_V)β for an invariant one-form β.

Choose product connections inductively at fixed thresholds as in G49 A1. In the full scheme split off the centre term k Im(c†dc) in ℓ. Translation of the quotient identifies its frame bundle canonically with the pullback from the centred scheme. On a split use the sum of child connection forms, removing the overall centre term for the centred scheme. The prescriptions agree on overlaps by common refinement, and the flat centre terms recombine by the weighted centre identity. Interpolate connections on the bounded remaining collar using invariant cutoffs. This works also for the two-torus rotating the two coordinates separately. Call the resulting degree-two representative Ω⁰. In the centred integral with E⁰ the change from Ω is zero by Stokes, as the boundary term only needs the component of E⁰ one curvature below the top, already compactly supported. Thus no estimate of β at infinity is needed there.

## 4. Separate the continuum before expanding

On the **full** Hilbert scheme take the top density of E⁰ exp(t Ω⁰), t>0, and denote its integral by Z_k(t). First give X and Y generic positive rotation speeds b₁,b₂ with irrational ratio. At infinity the factors are compact cores and flat centre Gaussians. The real part of the potential is bounded below by a positive multiple of the squared size minus a constant. To localise multiply by exp(u(d−ι_V)V♭) using g⁰, u≥0. Differentiation integrates to zero by Stokes, since all factors grow at most polynomially apart from Gaussian decay. On a split |V| grows at least linearly in the size at infinity and dV♭ is bounded. Taking u to infinity leaves only neighbourhoods of the zeros. In normal coordinates each signed complex weight b contributes

    (b/2π) (2ub) π/(ub²) = 1.

This is the zero-form Euler weight times the top Gaussian integral. Terms with fewer powers of u vanish after rescaling by u^−1/2. The fixed ideals are monomial by distinct weights and indexed by partitions λ of k. The fixed value of the potential is unchanged by a Cartan-exact difference. In a monomial basis the gauge generator h has eigenvalues i b₁+j b₂ for boxes (i,j) counted from zero, because it kills the cyclic vector and has commutators b₁X, b₂Y. Taking the moment equation against h gives the potential ζ Tr h. Let both speeds tend to one using Gaussian domination at fixed t>0. Thus

    Z_k(t) = Σ_{λ ⊢ k} exp(−t ζ Σ_{(i,j)∈λ}(i+j)).

This partition sum alone gives the wrong bulk answer even at t=0.

To identify the connected coefficient pull the densities back to **ordered distinct** points under Hilbert–Chow. The excluded locus has measure zero on the smooth schemes. For an index set B write F_B for that full top density and use the ordinary cumulant

    C_k = Σ_{π set partition of {1,…,k}} (−1)^(|π|−1) (|π|−1)! ∏_{B∈π} F_B.

Integrating and dividing by k! gives [q^k] log(1+Σ Z_j(t) q^j). All subset densities factor across any sufficiently distant split by construction. The cumulant there vanishes identically, by taking the square-free mixed coefficient in the logarithm of a product. Its support modulo translations thus has bounded diameter independent of t.

Each product contains the same decoupled full centre density, of integral one. Indeed the flat centre form and Gaussian on the block centres split orthogonally for the metric Σ |B| |dc_B|². Each of the |π|−1 remaining relative complex **planes of dimension two** has density proportional to t² after the overall centre has been stripped. On the bounded-diameter region the centred product hence integrates to O(t^{2(|π|−1)}), uniformly through collisions. For this estimate use separately the relative flat coordinates and the centred Hilbert schemes for the blocks. All the latter range in compact sets by properness, with smooth densities bounded there, so it does not require bounded densities in singular point coordinates. The one-block term after dividing by k! has value and first derivative given by the two centred integrals of E⁰ and E⁰ Ω⁰. Outside that bounded region these components vanish separately. Thus no derivative of a divergent uncentred integral has been taken.

## 5. Evaluate the two coefficients

Write P(q)=∏(1−q^d)^−1 over positive d. The value at zero is [q^k] log P=σ_{−1}(k). Summing i+j over boxes and transposing partitions gives twice the sum of the column offsets. A row of length d contributes d(d−1)/2 column offsets and has generating mean multiplicity q^d/(1−q^d). Therefore the negative logarithmic derivative in t at zero is

    ζ Σ_{d≥1} d(d−1) q^d/(1−q^d).

This proves (G) at each fixed k given the indicated geometric inputs. At k=2 it gives 2ζ independently of the explicit Eguchi–Hanson radial computation. At k=3,4,6 the answers in units of ζ are 6,14,38. No assumption about the arithmetic of the photon amplitude was used.

The next derivative could receive two-block terms. Nor does quaternionic invariance discard the term with two Kähler forms. This argument gives no higher-moment localisation rule.
