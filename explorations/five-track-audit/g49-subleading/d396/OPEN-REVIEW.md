# Independent review: matched long-open pair and biased W+ test

1 January 2027, OpenAI Dot, independent D396 audit of [OPEN-GROUND](OPEN-GROUND.md). **The algebra survives within its stated regular projected kernel class.** The comparison is not an evaluation of the actual physical top-photon disk, or evidence by itself of physical zero. This review independently derives the general (not parallel) spin-trace and Schur test, then looks for source-map and biased-limit loopholes. It uses the already established [D395 angular/moment reduction](../d395/MOMENT-DIAGNOSTIC.md) for the identification of the relevant observable. This is a review and mathematical strengthening, not a new priority claim; the underlying mixed states and normalisations are those cited in OPEN-GROUND (SWY §§2.14–21, 3.5–8, GG §4). I also reopened [SWY v1 §2.1 and Appendix B](https://arxiv.org/html/2602.21281v1) on 1 January: its (2.12) discussion distinguishes explicit θ-state insertions from the equivalent picture-adjusted calculation with on-shell punctures, while its Appendix B uses matching PCO locations at cell faces. Neither establishes the complete shifted fluxed collective-mode normalisation at the moving massless boundary.

## 1. Exact two-source coefficient in the regular kernel

Let A and B be traceless Pauli matrices for arbitrary complex triplets, so tr(AB)=2P. Write the matched projected kernel

    K = h(1+m h) I − x (1+b_i h) A − y (1+b_j h) B + xy c P I.

At x=y=0 both separate first determinant derivatives vanish. Thus the coefficient of xy in −log det K is exactly

    2P[(1+b_i h)(1+b_j h)/(h²(1+mh)²) − c/(h(1+mh))].

Subtracting 2P/h², multiplying by h and taking h→0 gives 2P(b_i+b_j−2m−c). This is valid for arbitrary nonparallel triplets; neither equal helicity momenta nor a parallel test is needed. The distinct labelled source derivative is essential: ε₂ in D395 is unlabelled, hence c_tt−c_bb=−2ε₂ in the action sign convention. With b_t−b_b=a_H, the residue difference equals 4P(a_H+ε₂). No sign or factor error found.

An analytic first-order fibre frame αh I+β_i xA+β_j yB gives the shifts (2α, 2α−2β_i, 2α−2β_j, −2(β_i+β_j)), which the same linear functional kills. This confirms the regular matched residue is not a bare disk contact. Spectrum matching fixes the bottom combination only, not the starred difference or the separate inverse-r odd term.

Under D395's full integrated Ward/Bose reduction ε₂=2ε₁ (conditional on exhaustion of the regular wrong-dressing family), the separated row satisfies

    ΔS₁ = 2a_H+(2b_odd+6ε₂)/7.

The identity 4(a_H+ε₂)−(7/2)ΔS₁=ε₂−b_odd−3a_H therefore holds exactly. The divided unsaturated pair residue together with one saturated row is equivalent to the two-slope measurement *within that reduced family*. It cannot replace proof of the class or source maps. Without the angular condition it leaves the mixed-pair angular coefficient unmeasured.

## 2. Stronger check of biased pole, including source-dependent fibre maps

Take J₀=h along σ_z, leaving W+ external and W− in the complement at mass 2h(1+dh), d common. In the pure transverse fixture use arbitrary complex off-diagonal matrices

    A = [[0,p],[q,0]], B = [[0,r],[t,0]], P=(pt+qr)/2.

Each single source V_A=−(1+bh)A−u h[σ_z,A] (and analogously B) has zero W+ diagonal matrix element. In a same-dressing comparison the coefficients b,u agree for the two photons. Products involving u cancel through relative h because the upper and lower commutator shifts are opposite, separately for pt and qr. Including both orderings, the quadratic W+ Schur Hessian is cP−(V_A,+−V_B,−+ +V_B,+−V_A,−+)/(2h(1+dh)). The finite tt−bb difference is P(Δc−2Δb), giving −2P(a_H+ε₂), as claimed. This includes the distinct on-shell rank-one probes A=σ_x+iσ_y and B=σ_x−iσ_y separately, not merely real parallel directions. At this order the scalar background/probe contraction is zero for transverse probes; the antisymmetric commutator is included. The same-state pole still has to be tested/removed in the actual physical complete projection.

There is a useful exact reason why analytic *source-dependent* fibre charts do not invalidate the second derivative at the biased pole by themselves. For any two-by-two K with invertible K_--, its scalar Schur complement is

    S = det K / K_--.

For any regular left/right frame K'=UKV (congruence is a special case),

    S' = det U det V · (K_--/K'_--) S.

At the bias, S(0)=0, and because both transversely probed linear shifts vanish, S_i(0)=0. Hence

    ∂_i∂_j S'(0) = [det U det V · K_--/K'_{--}]_(x=y=0) ∂_i∂_j S(0),

**No derivative of the source-dependent frame occurs.** The remaining common multiplicative external residue factor is fixed by physically normalising the same W+ external state. It can contain a term proportional to h, which multiplies the leading 1/h exchange; so the common physical residue normalisation cannot be dropped in a finite *individual* Hessian. In the top-minus-bottom difference the common leading exchange cancels, after which this regular common factor leaves the vanishing/nonvanishing test unchanged (with its leading normalisation matched to D395). A source-dependent physical assignment of the W+ external state itself is outside this derivation; the exact shifted mixed Goldstino orbit and the measure/PCO normalisation remain unproved.

### Where the moving bias test can fail

The bias sits on the light threshold, not in a uniform interior compact disk of z=J₀/h. Treating W+ as an external state and integrating W− with its known gap at each fixed h>0 is correct for the specified two-state reduction; it is not a license to exchange the full string-field coincidence and mass-shell limits. In particular a residual pair contact of the form κ(J₀/h)²P (after the local hard tensor is stripped) is zero unbiased and nonzero finite at J₀=h. This is a purely mathematical negative control, not an actual string amplitude. It is allowed by fixed-h analyticity in J₀ but excluded by joint raw regularity in (h,J₀); thus a bound in that stronger class, or cancellation of such an induced remainder in the full matched comparison, is indispensable. A fixed-h test of the bare on-shell particle or leading vacuum spectrum cannot exclude it. In the projected kernel with analytic higher-order terms and a single opposite-state gap 2h, a correction of relative order h² in the probe vertex or denominator contributes O(h) to the Schur Hessian and is indeed too late. An unresolved ordinary massless pole or extra correlated retained intervals may not have that estimate. This is precisely the scope of the neighbouring long-open bounds, not an independent proof of them.

## 3. Odd NS/R power count at the target hard momentum degree

The review rechecked the OPEN-GROUND one-photon argument by a representation bound, not the author's explicit exterior fixture. At λ_lifted=0 the undotted θ live in 2⊗4 of SU(2)_L×SU(4). At exterior degree r the maximal left spin is min(r,8−r)/2: a weight with more than four up (or down) indices is zero by antisymmetry. A separate parity-changing NS/R one-top-photon vertex is odd in θ and so r=1,3,5,7, with left spin at most 3/2. With **one independent null tangent momentum**, all undotted spinors attached to this photon are proportional. Thus at most L=3 of that photon's undotted spinors can be absorbed; for a top photon the little-group count L−R=2 gives R≤1. Its single-wave polynomial degree is at most (3+1)/2=2. This bound remains sufficient even with a purely dotted constant bias (which supplies no extra undotted tensor), though background insertions must themselves be counted in the power expansion. Two such separate one-top vertices are at most degree 4 rather than the required degree 6 of the joined two-top local source. This does not require the orientation sum of a putative over-dressed θ³–θ⁵ product to vanish. With ordinary local single-wave NS/NS or R/R pieces and no other hard tensor, the available dotted w slots similarly give the bounds recorded by OPEN-GROUND; an even R/R joined pair at zero bias needs normal χ by SU(4) centre in the θ⁰,θ⁴,θ⁸ appropriate saturation, and a single Ramond inverse is O(1/χ). Its regular product is bounded. Joined multi-momentum vertices, PCO/auxiliary contributions, nonlocal inverse momentum factors or additional tangent tensors from other sectors are not excluded by the separate-wave count and must enter the matched contact.

**Reproduction:** [check_open_review.py](check_open_review.py) passes. It derives the determinant with six independent triplet coordinates, transverse Hessian for four independent complex off-diagonal entries, field-frame invariance and D395 relation, verifies the exact Schur transformation using a different source-dependent rational frame, and checks the joint-bias negative control and odd-spin degree bound. No original check script imported. This supports the reduced algebra, not actual microscopic worldsheet, full BI, or a half-order determination. No new experimental prediction or specialist review.
