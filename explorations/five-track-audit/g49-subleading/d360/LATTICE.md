# How the two compact terms cancel

**Claim within the specified sewing prescription.** For a single leading abelian tensor multiplet, the degree-eight four-photon coefficient reconstructed from the complete forward openings vanishes at two loops at every fixed positive area and shape. Each cancelling term has a nonzero charge-one Fourier coefficient in a common subtraction.

## Quadratic denominators

Use the [trace](TRACE.md) and [sewing assumptions](SEW.md). Suppress λ³δ⁸Q with λ=1/(2T₃) in D358 conventions. For two external null momenta set S=(k_i+k_j)². Write ∫_r for the sum over both signed KK integers with d⁴r/(2π)⁴ on continuous components. All squares include compact masses. In Euclidean continuation define

    B(S) = ∫_r 1/[r²(r+k_i+k_j)²],      J = ∫_q 1/q²,
    O(S) = ∫_r ∫_q (r²)² / [(r−k_i)²(r+k_j)² q²(q+r)²].

Here r is the total momentum through the doubled edge up to orientation. Opening both parallel edges in O gives Z², while opening one outer and one parallel edge gives X² or Y². These are precisely the H numerators. There are three unordered partitions for the chain, six choices of which two photons share a vertex for O, and eight oriented labelled openings of a double tadpole. With its weight 1/8 we obtain

    Σ_{S=s,t,u} [ ¼ S⁴ B(S)² + S² { O(S) − J² } ].                  (1)

The two orientations of O have weight ½ each. The −8 in the trace supplies −1 here. This is quadratic graph reconstruction. An unweighted sum over possible cut edges would overcount. A change of numerator by an inverse propagator must change the lower graphs with it. In particular O(0)=J² follows formally by cancelling both outer denominators and making the unimodular integer change (q,r)→(q,q+r). Replacing r² with an expression valid only on an outer cut loses this entire term. Keeping the bare graph while discarding the traced polynomial makes the opposite error.

## Complete lattice

Use area v, τ=x+iy, M²=4π²|m−τn|²/(vy). Take positive S before continuing each channel. Set α,β for the two outer edges, c,d for the parallel edges and h an auxiliary coefficient of r². Define

    U = [[α+β+d+h,d],[d,c+d]],   R = α+β+h+cd/(c+d),
    G(U) = (4π)⁻⁴ (det U)⁻²
           Σ_{m,n∈ℤ²} exp[−4π²((m−xn)ᵀ U(m−xn)+y² nᵀ U n)/(vy)].

Each two-vector runs over both loops. Integrating the continuous momenta shifts the r mean by (αk_i−βk_j)/R and gives

    O(S) = ∫ dα dβ dc dd  ∂_h² [G(U) exp(−Sαβ/R)] at h=0.        (2)

The chain kernel before squaring is the one-loop analogue with U=R=α+β, determinant power −2, prefactor (4π)⁻² and the same exponent. For J use just one parameter and no external exponent. More generally for l=1 or 2 let H=4πU/v. At charge +1 the lattice factor in each kernel is

    y^(l/2) / √det H  Σ_{n,w∈ℤ^l, n·w=1} exp[−πy(nᵀ H n+wᵀ H⁻¹ w)].

This follows by Poisson summation of m. The derivatives in (2) act on the **whole** kernel. For products use block diagonal U or convolve all signed charges. Only their sum is fixed.

## Boundaries and thresholds

First keep c,d≥ε>0, also on the two J lines, and leave the outer lines uncut. Use a positive lower proper-time bound on the chain. Combine the terms at degree eight before removing ε. Take homogeneous local subtractions on the combined expression, with the leading canonical coupling held fixed. This defines our test only at the target order.

At S=0 the operator ∂_h² is exactly ∂_α∂_β. Integrate the entire positive quadrant in α,β. Only G at α=β=h=0 remains. Its two independent lattice variables after the above unimodular transformation are the J variables. Thus at every c,d>0 the full boundary cancels the double tadpole, also after projecting on any total charge. With cutoffs on **every** edge one must reinstate the missing α,β strips or perform the same regulated collapse in the contact diagram. Cutting off α,β independently but retaining an unmodified contact is a different boundary prescription.

The potential infrared problem is that setting S=0 inside (2) could change the result. At fixed ε the following bound covers every large-parameter corner and all KK sectors, including both zero modes. Write u=α+β and g=cd/(c+d). At h=0, for Re S≥δ|S|, δ>0, the differentiated kernel is bounded in absolute value by

    C(ε,v,τ,δ) (c+d)⁻² (u+g)⁻⁴.

Each h derivative of the determinant costs 1/R, those on the exponential yield polynomials of Sαβ/R times its decay, and the compact quadratic form bounds R times the squared compact r momentum by completing the q square. Absorb these powers into half the Gaussian. The remaining lattice trace is bounded by two heat traces at ε/2 in the integer basis (q,q+r). This holds uniformly for x∈[0,1] at fixed v,y. Finally

    ∫₀^∞ u du (u+g)⁻⁴ = 1/(6g²),

so the remaining majorant is proportional to c⁻²d⁻². The large α or β boundaries vanish and dominated convergence applies. The same proof bounds the difference by a constant times |S|^ν for 0<ν<1, using |exp(−t)−1| ≤ Cδ |t|^ν and αβ/R≤R, with g^ν≤min(c,d)^ν. The chain grows at most as log² S after its S⁴ is factored out, by isolating its massless bubble and integrating the Feynman-parameter endpoint logarithms. Neither can lower the external order. Analytic continuation defines the local coefficient from this Euclidean sector.

For the UV faces the α,β integration already includes either collapsed edge, their simultaneous collapse and arbitrary ratios to c or d. Its exact answer at this order cancels **before** integration in c,d. Thus either small c or d, both small, and mixed UV/IR corners give zero in this prescription. There is no residual saddle to approximate by an interior expansion of [D358](../d358/THETA.md). The proof does not permit dropping a boundary in a single graph. A strictly six-dimensional covariant final local counterterm on this flat torus has no shear Fourier mode for canonical neutral photons. Finite subvertex changes require matching. The quartic residue is fixed, and an independent eight-derivative four-leg counterterm proportional to δ⁸Q times the symmetric invariant square has no ordinary soft constant with two hard six-null legs. These facts do not cover compact nonlocal inputs or different subtractions of unknown short-distance states.

## Nonzero check with the contact deleted

Take the zero-winding local part out of each J in the same way. The finite piece is J_f=E(2)/(4π³v), using the unnormalised Epstein sum over all nonzero pairs in [D359](../d359/LATTICE.md). The factor follows from integrating v(4π)⁻³ t⁻³ exp(−|W|²/(4t)). Write e_k for the Fourier coefficients of E(2). Poisson summation gives

    e₀=2ζ(4)y²+πζ(3)/y,
    e_{±k}=2π² k σ_{−3}(k) exp(−2πky) [1+1/(2πky)],   k>0.

Consequently

    [J_f²]₁ = [2 e₀ e₁ + 2 Σ_{n≥1} e_n e_{n+1}]/(16π⁶v²) > 0.

With the traced polynomial deleted the integral retains this entire contribution. A common local shift J_f→J_f+C changes each charge-one term by 2C[J_f]₁, with their difference still zero. Run `python check_lattice.py` for checks of the collapse and Fourier coefficient.

## Limit of the result

Any additional hard degree-eight input outside (1) still needs physical matching. The fixed-cutoff bound deteriorates when removing the cutoff and gives no uniform estimate for the small-area, weak-coupling or infinite-state limits. The exact cancellation concerns this coefficient of (1). Higher derivative orders can survive.
