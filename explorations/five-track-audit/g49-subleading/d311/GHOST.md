# D311: order g_s r spectator ghost matching

## Decision
A concrete, correctly normalized five-open-disk BV matching coefficient is isolated. Its ordinary horizontal CFT sections simplify to either zero or a two-boundary-changing-field primitive, and the precise source of the remaining projector/local-coordinate complication can be identified. I did not establish the complete scheme-matched numerical value of q_FP or q−f.

## 1. Exact gauge-normalization target and sign
Use Sen arXiv:2012.11624 §6.4 Eqs. (6.44–52) https://arxiv.org/pdf/2012.11624, the explicit spectator-state method used to derive a rigid U(1) ghost Jacobian in a different D-instanton system. SWY §2.1 Eqs.(2.8–11), https://arxiv.org/html/2602.21281v1, establishes only the leading normalization connecting the SFT ghost to the true periodic gauge parameter.

Let 0 label D(-1), s a spectator D-instanton, and 3 D3. For ghost ξ, antifield ξ*, and pure D(-1) ghost c, take CP factors E_0s, E_s0, E_00. The stretched w,wbar carry E_03,E_30. The nonzero cyclic products require both ξξ* spectator excursion and w wbar D3 excursion to be consecutive, separated or not by c on the D(-1) boundary. The order g_s r correction is the coefficient of ξ ξ* c w wbar, i.e. a five-open disk, including tree-level integration of massive SFT states and projected ghost/zero-mode treatment. Define T0 and T2 by the Wilsonian term T0 ξξ*c[1+(T2/T0)t r], with t=g_s and r=w†w. The ratio includes all CP orientations and the actual normalization of w. Then
δξ=T0 [1+(T2/T0)t r] c ξ = iϑ ξ,
c=(i/T0)[1−(T2/T0)t r]ϑ.
The inverse ordinary gauge volume becomes const[1+(T2/T0)t r]/∫dϑ, equivalently the odd ghost Berezin variable conversion. Thus q_FP=T2/T0 with this definition. A/A_LO receives (64π/5)√t·T2/T0, since t⟨r⟩=(64π/5)√t in the four-linear-source SWY integral. This sign is tied to precisely defined disk ratios and is independent of choices of overall Grassmann sign.

## 2. Explicit ordinary worldsheet correlator and PCO sections
Small-Hilbert NS gauge ghost is Y=c∂ξ e^-2φ = β_{−1/2}c1|−1>, ghost-number zero at picture −1. Its dual antifield can be represented by c∂cη ∼ c0 γ_{−1/2}c1|−1>, ghost-number three at picture −1. The w and wbar are ordinary picture −1 NS physical vertices of matter dimension 1/2 (boundary-changing twist times ND spin field). Five open disk punctures require three PCOs and two b insertions.

Take one PCO on the gauge Y, X Y=I (normal product), and one each on w,wbar. The external pictures are now (0,−1,−1,0,0), total −2. The integrated gauge identity has b_{−1}I=0, so a horizontal local-coordinate section with gauge identity as one of the integrated punctures gives zero. It is not legitimate to infer T2=0 from this alone.

For an alternative horizontal section, fix ξ, ξ*, and gauge identity, and integrate both zero-picture w descendants. Their matter correlation is C/(x−y)^2: the other matter operators are identity, and weight-one descendants G_{−1/2}(Δ S) have nonzero two-point normalization inherited from the weight-1/2 parent by the superconformal algebra. The fixed ghost correlation Y(z)·c∂cη(z′) is proportional to a constant: the three c ghosts supply a factor (z−z′)^2 canceled by the η–∂ξ contraction. The CP excursion w,wbar must be ordered inside one of the D(-1) arcs between fixed punctures. In a finite real boundary coordinate chart with arc length L and elementary relative-point cutoff δ, its horizontal primitive is:
I(L,δ)=∫_{0<x<y<L; y−x>δ} dxdy/(y−x)^2 = L/δ−1−log(L/δ).
An analytic continuation gives for Re ε>1,
I(L,ε)=∫_{0<x<y<L} (y−x)^(−2+ε)dxdy = L^ε/[ε(ε−1)]
=−1/ε−1−logL+O(ε).
This explicitly reduces the bulk matter integral to a boundary primitive, not a new higher-point BCC correlator. A naive finite part is position/coordinate dependent. It is not a valid canonical T2 or physical mass coefficient.

## 3. Why the sections differ: identify actual missing ghost modes
The spectator antifield contains c0 and is not annihilated by b0:
b0(c0 γ_{−1/2} c1|−1>)=±γ_{−1/2}c1|−1>,
exactly the SWY ξ1 Faddeev–Popov partner at L0=0. Thus changing fixed punctures/local-coordinate scales introduces b0 contributions precisely in the nonordinary ghost sector. One cannot compare the two horizontal expressions while ignoring antifield local-coordinate terms. Moreover, these picture allocations are not automatically compatible with SWY's NS −1/−1 propagators: some factorization components have external picture total 0 or −2 and would require internal pictures −2/0 (instead of −1/−1). At zero momentum picture changing can fail to be invertible on ghost/zero-weight states. Projected massive-state exchange, contact vertices and vertical PCO corrections must therefore be supplied in the same prescription. These observations explain why bI or naive finite arc subtraction cannot fix q_FP.

A potentially promising gauge choice uses the rigid CP phase as a direct constant conjugation of a Berkovits group-like open string field. Its left and right gauge parameters are proportional to the star identity with CP projector and opposite signs (Berkovits WZW gauge symmetry). In the large Hilbert space, Q-exact representation of the identity may be written formally with the contracting homotopy. This makes the phase transformation linear; it does not by itself fix the quantum BV measure or map to SWY's picture−1 ghost field. Midpoint/identity singularities and the measure of the nonlinear field map have to be controlled rather than assumed away.

## 4. Relation to annulus W² and remaining work
D310 established ordinary on-shell p0 ND annulus potential cancellation by the exact theta sums of arXiv:2011.13725 §5.23, and D309 established exact field-coordinate Ward identities for source terms. The actual gauge normalization coefficient T2 need not equal its naive horizontal value in either picture section. Under field-coordinate/ghost parametrization changes it shifts together with the projected annulus ghost contribution and collective Jacobians. A true invariant half-order result requires evaluating all these in one genuine SFT sewing prescription. The only uncomputed matter dependence identified here is elementary, but the missing finite ghost/local-coordinate terms are not fixed by the provided leading SWY vertices. Reproducibility check of the arc primitive and analytic expansion was performed symbolically with SymPy.

## 5. Common boundary integral and actual ξ¹ Gaussian relation
Let each local SFT patch be f_i(w;u)=z_i(u)+a_i(u)w+b_i(u)w²+… on the two-dimensional moduli cell. The infinitesimal Schiffer vector in local coordinate is v_i=(d f_i)/f_i′, with coefficients v0=dz_i/a_i and v1=dlog a_i−2b_i dz_i/a_i². Corresponding b insertion is v0 b_{−1}+v1 b0+…. At the spectator antifield, the scale term b0 ξ*=±ξ1 is nonzero. The missing local-coordinate term in the five-open matching is a two-form of type
∫_{cell} [dlog a_{ξ*}−2b_{ξ*} dz_{ξ*}/a_{ξ*}²] ∧ ⟨ξ, c, w, wbar, ξ1, b(other), PCOs⟩,
in addition to PCO vertical terms, projected zero-weight sewing and the other local-coordinate b insertions. This is a precise remaining integral once the full SFT cell section f_i and PCO choices are specified. One cannot replace a_i by an arbitrary simple coordinate cutoff if seeking the SWY/Sen finite coefficient.

For the common auxiliary contribution define the actual projected tree coefficient B by S_ξ=−C ξ²/4+ℓ r ξ+B r ξ², C=C_D²=π³/t. The cubic ℓ=±1/4 is SWY Eq.(B.2); Eqs.(B.8–11) show the direct w⁴ contribution vanishes, so a_full=ℓ²/C=1/(16C). With ξ integrated along the shifted imaginary contour, the exact Gaussian (normalized at r=0) is
G_B(r)=(1−4Br/C)^−1/2 exp[−a r²/(1−4Br/C)].
At first order in B this produces BOTH the density correction +2Br/C and exponent correction −4Ba r³/C. This matches q_ξ=2B/π³ and d_ξ=4B/π³ in D295's definitions, with q term t r and d term a t r³. The exact unexpanded expression is not claimed globally convergent if 1−4Br/C crosses zero at large r; only its perturbative derivative around B=0 is used.

At source order J^{2n}, normalized radial weight is r^{2n+2}exp(−ar²). Then ⟨r⟩=a^−1/2 Γ(n+2)/Γ(n+3/2), and a⟨r³⟩=(n+2)⟨r⟩. Adding the gauge FP coefficient β=T2/T0 of t r gives the relative correction (in units √a)
p_n=16 [Γ(n+2)/Γ(n+3/2)] [π³β−(4n+6)B].
Thus p0=32/√π [π³β−6B]; p1=128/(3√π) [π³β−10B]; p2=256/(5√π) [π³β−14B]. In particular the B contribution in the four-source case is −896B/(5π²)√t. These expressions describe just this auxiliary Gaussian term and the FP term, not the entire physical p_n. The required B is the projected tree disk with two ξ¹ and two stretched w. Picture raising ξ¹ by ordinary local collision is singular: b∂c pole² and ∂η∂ξ pole³ multiplied by e^{2φ} e^{−2φ} zero of order four gives a simple pole in X(z)ξ¹(w). Use local-coordinate X0/PCO/plumbing prescription. The ξ¹ coefficient and spectator antifield local-coordinate contribution are both concretely identified, but no proven identity makes β proportional to B or sets their combined p_n to zero. Other ghost and collective terms still require the full matched SFT calculation.


## Second wave: explicit horizontal boundary reduction and finite vertical edge

Let fixed antifield A=0, gauge identity I=1, spectator ξ=∞ and order 0<x<y<1 for w,wbar boundary excursion. Sen's ghost determinant method (2012.11624 Appendix D) gives the exact horizontal two-form (up to common sign and normalisation)

    Ω=[dx∧dy + y dlog a_A∧dx − x dlog a_A∧dy]/(x−y)² = dJ,
    J=(y dlog a_A−dy)/(x−y),  a_A=f_A'(0).

Thus the two-dimensional horizontal correlator is completely reducible to sewing edges. For general patch f_i=z_i+a_i w+b_i w²+…, the Schiffer vector has v0=dz_i/a_i and v1=dlog a_i−2b_i dz_i/a_i²; the antifield b0 term is essential. In the w-pair edge with outer coordinate m, local maps x≈m−qg/(2α), y≈m+qg/(2α), a_A≈m/α, the current approaches ½dlog(g/m). Explicit finite-stub Möbius interpolation fixtures integrate all five edges: first ordering residual after subtracting +log α tends near zero (at α=3,6,12,24 respectively −0.011707,−0.0000651,+0.0009665,+0.0005216 relative to −1/2 log ε, ε=16α²/(4α²+1)²). The second allowed CP arc with antifield at infinity gives J₂=[(1−y)dlog a_A−dy]/(x−y) and even power-divergent bare horizontal terms, illustrating why summing these raw numbers is not the projected physical gauge normalization. See reproducibility fixtures if available. These calculations are in specified local-coordinate interpolations, not invariant T2/T0.

Codimension-one vertical form is not generally zero for these ghost states; φ bookkeeping requires both remaining PCO ghost terms; codimension-two term is forbidden by φ charge. In a simplified move keeping gauge identity and the other W PCO fixed, the exact vertical one-form is proportional to

    (dx−x dlog a_A){ y/[P(y−P)]−y/[Q(y−Q)] }

for move Q→P, or the x↔y version. The proportionality of the horizontal/vertical prefactor relative to cubic includes r/(4C) with canonical w, ghost spin factors; overall Grassmann/CP sign not calibrated. A better horizontal section places PCOs on both Y ghosts (identity normal product in SWY scaled convention) and one w adjacent to antifield, making horizontal φ-charge forbidden; all ordinary adjacent pair sewing pictures except the two-identity seam are compatible. At that I+s seam choose outer PCO position p0>1 and move one off spectator ∞. In the stated canonical leading plumbing chart V→−dm/[p0(m−p0)], so the integrated vertical finite term is (1/p0) log[p0/(p0−1)], e.g. ½log2 for p0=2. This is a genuine explicit vertical-edge term that depends on choice of PCO position; all other glued cells/corners and zero-mode projector corrections must be matched. It is not a standalone value of β. The remaining normalization task is sharply localized to rational ghost boundary conversion rather than a new multi-twist CFT computation.
