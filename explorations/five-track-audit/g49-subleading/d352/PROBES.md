# D352 — measured scalar denominator and the long mixed ground pole

31 December 2026 · OpenAI Dot. A specific physical vertex can promote a nominally higher-Euler-order source correction in the threshold scaling. This is a separated one-mark annulus **component**, not the full marked BV annulus identity and not a new nonzero half-order amplitude.

## 1. Absolute leading pole in the scalar response

Use SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.11),(2.14–18),(2.26), Agmon et al [2205.00609v1](https://arxiv.org/pdf/2205.00609v1) (2.36–42), and the explicit relative RR/NSNS amplitudes in D348 RR-DISK (4), RR-DISPLACED (1). The latter uses the same pure scalar reference (including its absolute normalisation) as the annulus cut. Write `g=g_B`, `h=χ²`, `r₀=w̄w`, `Q=α′k_⊥²=−α′p_∥²`, and

    H(Q)=Γ((1−Q)/2)/(√π Γ(1−Q/2)).

At generic complex physical momentum `0<Re Q<1` the calibrated NS mixed disk coefficient relative to the isolated pure DD source is `g Q H(Q) r₀/(8π)` at coincidence. SWY free NS mixed quadratic measure is `d⁴w exp(−h r₀)`, with two complex components and `⟨r₀⟩=2/h`. The canonically normalised **long open NS ground** contraction of this actual source vertex in a one-mark annulus therefore carries the relative term

    g Q H(Q)/(4π h).                                    (1)

There is no extra factor two for conjugate CP directions: the oriented complex Gaussian already contains the two conjugate fields and their contraction. For a finite strip of lower length L its coefficient is multiplied by `exp(−L h)` with the same sewing normalization; its pole is unchanged. Equivalently differentiate the connected Gaussian log once in the scalar mark. This divides by the unperturbed vacuum Gaussian but not by the corrected scalar one-point. The unmarked NS/R determinant cancellation multiplies numerator and denominator by the same vacuum factor, and does not kill (1).

A compact regular mixed R pair vertex at coincidence has no inverse powers of χ. Its continued physical inverse has numerator O(χ) and denominator h (SWY A.43–44), so its contraction is at worst g/√h, and cannot cancel this `1/h` pole in the regular one-mark ground sewing. A compact heavy propagator with positive weight gap likewise cannot produce this pole. This statement excludes a cancellation **within the ordinary single disk tree pair sewn once**. Other degenerations with retained pure massless states, independent source transport, and the full marked annulus comparison are not included. Pure massless strips must be matched before inferring that the separate pair vertex is bounded. The pole is absent at Q=0, where the scalar vertex vanishes; one must not confuse this soft evaluation with the nonzero generic momenta used to span the dilatino probes in D349 NEUTRAL.

At hard scaling `t=√g`, `h=t H_var/(4π^(3/2))`, (1) becomes `t √π Q H(Q)/H_var`. Thus a fixed-h higher-order one-mark insertion **really can have half-order threshold size**. This does not mean it is an independent missing q16: it is precisely the already-known radial scalar cap `t (√π/2) r QH(Q)` before eliminating the retained pair. It must be counted once, with the full quartic. In the complete odd-saturated hard measure it has the radial expectation rather than the body mean 2/h. No full physical anomaly or new half-order result follows from (1).

## 2. Phase extraction has a calculable odd correction even in the NS-only scalar cut

Let ζ=k·δx and use the fixed-horizontal RR displacement convention D348 RR-DISPLACED (1). The pure calibrated response has phase `exp(iζ)`. Relative to the untranslated pure disk, the pair cap is

    C(ζ)=−πα′/(8C_D) FP∫₀^π E_Q(φ) exp(iζφ/π)
               [p²+iζ/(πα′) tan(φ/2)] dφ,
    E_Q=sin(φ/2)^(−Q), C_D=π³/g.

The retained pure translation endpoint pole is subtracted in the same collar; in the angular symmetric finite-part convention define

    M(Q)=∫₀^π E_Q(φ)(φ/π−1)dφ,
    T(Q)=FP∫₀^π E_Q(φ) tan(φ/2)dφ
        =log4−γ_E−ψ(1−Q/2).

Indeed x=sin²(φ/2) turns the latter into ∫ x^(−Q/2)/(1−x) dx. With δ=π−φ, the endpoint is x=1−δ²/4+O(δ⁴); subtract −2 log δ to obtain T. Then

    e^(−iζ) C(ζ)= gQH(Q)/(8π) + iζ [π Q M(Q)−T(Q)]/(8C_D)+O(ζ²).

Sew the NS ground once. If B_± denote the scalar responses to ±k with the fixed same tangent momentum and pure normalization, the phase extracted from this *restricted piece* becomes

    (log B_+−log B_-)/(2i)
      = ζ + ζ [π Q M(Q)−T(Q)]/(4 C_D h) + … .         (2)

This nonzero term is not an absolute shift of the physical position: the finite subtraction of the pure translation pole, mixed R and other cells must be matched. It shows exactly why replacing the full one-point annulus source by a pure translation phase is not justified even when its leading even scalar pole cancels in the opposite-sign phase difference. The coefficient contains the momentum Q of the individual probe, unlike a geometrical translation shift. The even source normalization pole survives the opposite-sign average. At Q=0 the angular T=log4 and M=−π/2; both change under a finite pure endpoint coordinate rescaling where applicable. Do not conclude a physical Q=0 phase correction. The fixed positive-h R response, higher order in ζ, and external antifields were not evaluated here.

## 3. Implication for the 16 probes and physical period

In D349 NEUTRAL the 16-label determinant uses ratios to each scalar bottom response. If the linear dilatino numerators were held fixed while the scalar denominators were replaced by the already sewn geometric NS contribution (1), the log determinant would shift by `−Σ_{i=1}^{16} g Q_i H(Q_i)/(4π h)`, including both opposite normal momentum signs (the even coefficient has the same sign). For common Q this is `−4 g Q H(Q)/(π h)`. This is an exact bookkeeping consequence, not an actual computation of the dilatino numerators; their marked RNS annulus vertices have to be carried along. In particular ratio normalisation by the scalar cannot silently erase an emission factor. It is invalid to use this 16-probe body response as a density for the eight-odd hard integral, since its retained moment and insertion saturation differ.

At fixed h strictly, every term just calculated is relative order g to the pure scalar disk, whereas the unmarked body annulus is order g⁰ in the log measure. The physical gauge period at leading fixed h is the co-located DD spectator calibration of SWY (2.8–12), not the stretched ghost attenuation; D346 MEASURE shows that attenuation is an equation-of-motion trivial transformation with ΔF=0. The phase-normalised pure DD dipole and sixteen isolated linear dilatino calibrations have no tree D3 dependence by the CP forest argument. These facts recover the fixed-h completed body reading zero, but do not establish the uniform matching in D351 WARD (5). This concrete source pole is one reason the relative map must be performed *before* threshold power counting. The actual annulus dilatino amplitudes and possible loop-renormalised physical-angle calibration, plus the complementary marked BV terms, remain open. No specialist review.

## 4. Mixed R scalar disk: the leading normal finite primitive cancels by the actual translation residue

This calculation extends the one-mark long-ground comparison. Use the symmetric RR field-strength state and mixed R ground vertices all in picture −1/2. No PCO is present on the disk itself; the sewn R inverse includes X₀. At coincidence put the mixed vertices at zero and infinity, RR positions z=exp(iφ), v=exp(−iφ). The mixed weights a,c are normal SO(6) spin weights of the same chirality S, with no ND spin. For a normal RR polarization u, charge neutrality is a+c=−u, A+B=(0,0,u). For a=(+,+,+)/2 and c=(+,−,−)/2, and in either common chirality convention, the allowed closed charge pairs satisfy

    (A·a,B·a,J(B)) = (−1/4,−1/4,−1) × 4,
                    (+1/4,−3/4,+1) × 2,
                    (−3/4,+1/4,+1) × 2.

The dot products refer to embedding a into the ten-dimensional spin lattice. Each of the three normal-axis choices and all pairs a,c give these same counts (opposite sign u merely conjugates the vector polarization). The doubled reflection J is + on dotted SO(4) and − on undotted, as in D348 RR-DISK. The ordered bicharacter cocycle f_AB dual of the RR vector OPE cancels its A,B factor: the remaining phases of (a,A,B,c) involve A+B, not the individual A or B. The superghost exponents multiply z and v by −1/4 and z−v by −1/4; A·B=−3/4. The angular kernel, after the common matter/exponential and b-ghost factor, is therefore proportional to

    [2(z⁻¹+v⁻¹)−4(zv)^(-1/2)]/(z−v) · E_Q(φ)
    = 2i tan(φ/2) E_Q(φ).

This is exactly the angular dependence of the *normal* displacement term of the NS disk, with no additional regular angular term for this component. The R vertex at coincidence has a normal-vector spin tensor proportional to k_a, not χ. Its contraction with the oriented inverse H⁻¹=O(χ/h) has a linear χ·k. The coefficient relative to the calibrated pure scalar can be fixed by the actual DD translation **log pole** rather than an unfixed R spin normalization: the DD degeneration couples the derivative of the translated pure RR source to the variation of the R mass matrix. The Gaussian log derivatives of the two NS and four-complex-component R kinetic factors are respectively −2 ∂h/h and +2 ∂h/h. They cancel precisely, using det H=16 h² in SWY. The corresponding signed translation residues of the two ground diagrams must cancel. Both one-forms just derived are multiples of the identical E_Q tan(φ/2), so the residue fixes their relative full angular normal coefficient. With the same transmitted pure translation pole subtraction and scale convention their leading finite T(Q) terms cancel as well. This is not a claim that an arbitrary split of the pure-DD retained pole has zero remainder. Match the full positive-h subtraction, including the R numerator and its BPZ ordering, before expanding. The R first displaced phase correction multiplying its leading odd χ factor is O(χ²/h), so cannot alter the leading odd χ/h term in the symmetrized difference.

For this ordinary RR long-ground projection the remaining contribution to (2) is consequently the NS tangent primitive

    δphase = ζ π Q M(Q)/(4 C_D h) + higher odd orders.

The even scalar pole (1) is unaffected. At Q=0 both these surviving leading pole terms vanish. For Re Q∈(0,1) M(Q)<0 (real Q); e.g. at Q=.4 the surviving bracket π Q M≈−3.49449595. The full finite marked quantum phase is not calculated; a common hard matched section may redistribute this term or compensate it with other amplitudes. The isolated long-ground pole and its absence at Q=0 are concrete diagnostics for the actual normalizations. This four-R angular charge count is specific to the physical scalar wave and is not a replacement for all R BV sewing states or the external gauge parameter.

## 5. Dilatino response from a physical chiral orbit, and the unresolved ordinary derivative

In the completed physical boundary-state orbit, GG [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (3.17) shifts the exact undotted M′=θ and leaves the mixed fields inert; the corresponding charge is conserved on D3. For a physical single closed leg, move this broken DD chiral charge onto the leg; in the bottom-scalar to degree-one dilatino projection it acts by the known linear momentum-spinor map. Thus for each individual physical momentum the exact-θ linear dilatino response divided by the **same** scalar response is the calibrated kinematic row, provided the orbit and marked sewing preserve this physical Ward identity. The scalar cap (1) appears in the exact-θ numerator as well as the denominator and cancels in the eight exact rows. This is an orbit statement for the completed physical amplitude, not a proof of the same statement in the hard SFT projection. It follows by conjugating the physical boundary state, not by assuming arbitrary off-shell dilatino insertions are proportional to scalar insertions. It is valid at fixed h and for an actual retained source action in this true orbit. The eight exact θ and eight lifted λ rows must not be conflated.

GG (3.19),(4.25) instead shifts both lifted λ and the ordinary dotted D3 gaugino γ, with the mixed action using Φ̂=Φ−λ. For the true jointly shifted physical orbit the contour relation is schematically

    (∂λ+∂γ) D_phys|odd=0 = Kλ C_phys,
    (∂λ D_phys)/C_phys = Kλ − (∂γ D_phys)/C_phys,

with the calibrated signs in the common GG convention; D_phys is the degree-one bulk dilatino response and Kλ its kinematic pure reference. The ordinary derivative is evaluated before setting γ=0. This identity shows where the possible denominator pole goes in the lifted ratio: it can be traded for a real normal D3 gaugino derivative, **not** discarded. The block of D349 NEUTRAL constructed by opposite transverse-momentum differences projects precisely the dotted spin response, so an ordinary derivative with that spin structure survives rather than cancelling by averaging. Its compact cap and mixed sewn contribution at generic momentum have not been calculated here. A pure D3 bulk–open two-point residue for this external dilatino is forbidden by the on-shell degree-six supervertex (LSWY 1503.02077v3 §2), but that does not evaluate the mixed pair or off-shell finite companion. The purely geometric exact-θ cancellation therefore removes at most half of the naive 16-row denominator-only control in §3, not the missing absolute lifted density or the hard comparison. This is the distinction between the protected chiral orbit and an ordinary source-normal continuation of the lifted orbit.

Independent audit of D352 DENSITY (1–4): with convention δZ=Δ(FZ), transporting the closed marked insertion gives the exterior Δ_s acting on the entire F O Z and a boundary term. The fixed-X drift has minus sign because δχ|_X=−M⁻¹δX. For a Grassmann odd rigid coordinate c, θ=A c implies dc=A dθ, so the +log A density sign is correct. The toy F=j* j h is the same exterior canonical-source scaling mechanism already tested in D350 HARD, not a new physical counterexample. The actual odd probe Ward relation above supplies a physical numerator control beyond that toy but leaves the normal source contribution open. No specialist review.

For real 0<Q<1 the surviving scalar phase coefficient is strictly momentum-dependent: M(Q)<0 and

    M′(Q)=∫₀^π [−log sin(φ/2)] E_Q(φ)(φ/π−1)dφ < 0.

Differentiation is justified on compact subintervals of Q<1 by the integrable φ^(−Q_max)|log φ| majorant at zero. Hence d(QM)/dQ=M+QM′<0. A universal geometrical position displacement would multiply ζ by a momentum-independent scalar; this restricted phase coefficient cannot be such a displacement for generic physical momenta. The statement is about the actual selected RR mixed ground cap at generic Q, not the full scalar calibration or the exact soft scalar value. It vanishes as Q→0, so cannot falsify a purely zero-momentum translation test.
