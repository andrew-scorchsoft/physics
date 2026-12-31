# A D4 static susceptibility for the charged amplitude

**Conditional physical reduction, exact at finite regulator.** Change which cycle is time. Replace a sum over mixed nine-dimensional particles by four insertions of one D4 displacement operator. We find the signed weights, a neutral subtraction and a threshold test including virtual transitions. The UV-complete matrix elements are missing.

## A physical linear source

Take the eleventh circle spatial with radius r. Evolve along the other primitive cycle through Euclidean time β with spatial shift 2πrx. Put

    b = β/r = 2π y,    A = 2πr β,     r = g_A ℓ_s,    ℓ_s² = α′,
    β = 2π α′/R_B,     T₄ = 1/((2π)⁴ g_A ℓ_s⁵),      β T₄ = T₃.

See [D358](../d358/M5-BENCHMARK.md), [D0-DUAL](../d358/D0-DUAL.md), [Simón](https://arxiv.org/pdf/hep-th/9812095) and [de Wit–Lüst](https://arxiv.org/pdf/hep-th/9912225) (11)–(14). Spatial number Q gives squared momentum (Q/r)²+(2π/β)²(m−Qx)². Choose the shift so charge Q has weight exp(2πixQ). Spatial translation becomes RR charge in IIA. Fermions are periodic. Continue one of the **four noncompact** Euclidean directions to the physical D3 time after the calculation.

A membrane wrapping both cycles has a temporal wrap here. Counting it again as a particle of mass A T₂ in the spatial Hilbert space would double count. Winding in one channel can be contained in states, interactions and gauge projection in another. A restriction on total Q below does not restrict q of an individual nine-dimensional line.

Take identical displacements X in one of the five common transverse directions. Use generic momenta with sum zero and no vanishing proper nonempty partial sum. Write V=s²+t²+u² in dimensionful invariants. At four massless legs the linear supersymmetries give one superamplitude times a scalar function. Eight multiplication charges fill eight Grassmann directions and the conjugate eight differentiate the remaining directions at generic kinematics. Thus the ratio to DBI is the same for scalars and photons in a common supersymmetric hard definition. The area action gives +(∂φ)⁴/(8T₃) in Lorentzian conventions for φ=√T₃ X, hence identical-scalar amplitude V/(4T₃). Equating to 2K/T₃ from [SWY v1](https://arxiv.org/pdf/2602.21281v1) (5.3) fixes K_X=V/8. The disk ratio π²α′² V/24 agrees with [Compagnin–Schachner](https://arxiv.org/abs/2612.31208) (3.21)–(3.24). With T₃=M_pl⁴/(2π)³, SWY (3.16) gives

    [Â_X,hard^(8)]₁ = V²/(128π² T₃²) exp(−b) R(y),     R(y) = 1 + …

Take the positive Fourier coefficient once. No modular ansatz enters.

In a box of spatial volume Ω write h=r(H−E_D4). Couple four independent static sources linearly to an interpolating field X with the physical displacement pole,

    h(j) = h − Σᵢ jᵢ Uᵢ,       Uᵢ = r T₄ ∫ d⁴a exp(i pᵢ·a) X(a),
    Z_Q(j) = Str_Q exp(−b h(j)),     Z(j,x) = Σ_Q exp(2πixQ) Z_Q(j).

Fix the brane vacuum, translational volume and decoupled zero modes consistently. Require a nonzero neutral vacuum functional and overlap 1/√T₃ for the time average of X with the canonical massless state, or include independently measured inverse residues before Fourier projection. X may need asymptotic dressing. Unlike [Kim et al.](https://arxiv.org/pdf/1110.2175) (2.36) this source does not commute with all the relevant supercharges. A displacement varies into a fermion. [SWY §5](https://arxiv.org/pdf/2602.21281v1) allows an independent mixed D-term.

Each insertion corresponds to T₄ ∫₀^β X dt = √T₃ φ for a zero mode. Dividing by Ω strips the spatial delta. For D=∂₁∂₂∂₃∂₄ at j=0 this gives the prescription

    exp(−b) R = 128π² H₈ [ (∏ᵢ pᵢ²)/(Ω V²)  D [log Z]₁ ].                (1)

H₈ means take A→0 at fixed T₃,y and generic momenta, perform LSZ and the common hard subtraction, and extract the degree-eight numerator before dividing by V². Amputation pᵢ² is Euclidean with continuation fixed by the positive DBI amplitude. A nonlinear background needs all source derivatives. Pure collisions of two sources with no individual particle poles disappear under LSZ. Interactions between propagated legs, including cancelled internal propagators, do not. Add long regions back once, remove reducible massless exchange and nonanalytic thresholds at one scale μ as in [D356](../d356/README.md), retaining finite analytic contacts. U has units of length, j of inverse length. D/Ω and the momentum quotient are dimensionless. No additional β factor multiplies the spectral edge.

## Signed weights and virtual transitions

These are finite-matrix identities. Use a charge-, parity- and translation-preserving regulator and take a matched limit if it exists. Translational invariance kills every proper subset derivative for the chosen momenta. Thus D log Z = DZ/Z before Fourier projection. For sector Q let G(z)=(z−h_Q)⁻¹ and use a counterclockwise contour enclosing its levels. Then

    Π_Q(z) = − Σ_{π∈S₄/cyclic} Str_Q G U_{π1} G U_{π2} G U_{π3} G U_{π4},
    DZ_Q = b ∮ exp(−bz) Π_Q(z) dz/(2πi).                                 (2)

Indeed D Str log(z−h(j)) is Π_Q. Differentiate in z, then integrate by parts on the contour. This explains the six orderings, sign and b factor. Each cyclic product carries parity (−1)^F of the first state and four matrix elements, multiplied by

    −b Σ_a exp(−b E_a) / ∏_{c≠a}(E_a−E_c),

summed over the four node positions, with confluent divided differences for repetitions. E denotes a dimensionless eigenvalue of h. At four coincident nodes each cyclic weight is b⁴ exp(−bE)/6. Off-diagonal matrix elements remain even when the high-energy thermal exponent is negligible.

Write z_Q=Z_Q(0). The exact expression uses the Fourier coefficient of the ratio. Suppose h_Q≥|Q| by the wave/brane BPS bound at zero spatial momentum with brane energy removed. For total spectral energy below 3,

    [D log Z]₁ = DZ₁/z₀ − z₁ DZ₀/z₀²   + terms of total action ≥ 3b.       (3)

At fixed finite regulator and sufficiently large b expand the inverse about the nonzero neutral vacuum. A signed list of nonzero charges adding to one either has only +1 or has sum of absolute values ≥3. Retain all neutral factors including gapless excitations in the limit. The displayed terms equal D(Z₁/Z₀). At charge k>1 the analogous action-k term includes every ordered positive composition of k in log Z with factor (−1)^(m−1)/m and m neutral denominators. At k=2 this gives D(Z₂/Z₀−Z₁²/(2Z₀²)). This connected subtraction is distinct from the multiply wound particle factor 1/2. The expansion needs uniform control to survive A→0. Equation (1) uses the full ratio.

For a concrete energy-window computation let P project onto E<|Q|+η for 0<η<2, C=1−P, S=Σ jᵢUᵢ. Near this window the high block log determinant has holomorphic derivatives. In (2) one may replace z−h+S inside the differentiated log by the Schur complement

    z−h_P + S_PP − S_PC (z−h_C+S_CC)⁻¹ S_CP .                             (4)

In a basis diagonalising h these are precisely four effective vertices of orders one through four. With G_C=(z−h_C)⁻¹ the higher three are −S_PC G_C S_CP, +S_PC G_C S_CC G_C S_CP and −S_PC G_C S_CC G_C S_CC G_C S_CP. Insert them also in all lower products of the logarithm. This fixes the necessary virtual contacts in this representation. Omitting the last term can change the threshold even for a fixed high-state gap. Block elimination applies separately to even and odd states.

## The criterion including logs

For a finite regulator let ν_Q count levels of h_Q with parity and let π_Q be the distribution whose Laplace transform is DZ_Q/b, given by the contour in (2), allowing derivatives of atoms. Stars denote additive convolution. Expand the convolution inverse ν₀⁻¹ about its nonzero vacuum atom. The distribution in (3) before the b factor is

    π₁ * ν₀⁻¹ − ν₁ * π₀ * ν₀⁻¹ * ν₀⁻¹ .                                    (5)

Shift the origin to E=1. Apply the prefactor and operations in (1) on the spectrum only **if** the ordered physical limit admits this operation. One can first work on test functions exp(−be), e=E−1, at fixed b. Use string units for external momenta and fix g_A=r/ℓ_s before varying b. The endpoint g_A→0 is the same for each fixed b. Rescaling ℓ_s to keep T₃ fixed is a change of units at fixed b. If LSZ, threshold removal or changing μ contributes b dependence separately, include it before applying this criterion.

Suppose the resulting density near zero is

    P(e) = 1 + a√e + d√e log e + O(e^α(1+|log e|^m)),    α>1/2,              (6)

with an exponentially integrable tail or a finite distributional derivative of one away from zero. This is a condition on the completed response. Require the other actions to remain separated in support with the same tail control. Then R=b∫ exp(−be)P(e)de and

    R(y) = 1 + [a + d(ψ(3/2)−log(2πy))]/(2√(2y))
               + O(y^(−α)(1+log^m y)).

Substitute t=be and use the gamma integral and its derivative. A tail above η costs at most a polynomial in b times exp(−(b−b₀)η) using an integrable weight at b₀. For signed densities even ∫₀ᵘ(P−1)de = o(u^(3/2)) suffices for no half-order by integration by parts with the same tail bound. Thus without the log the answer is **a/(2√2)**. If the edge hypothesis fails use (1) itself. Failure of the hypothesis implies no physical nonzero value by itself.

## Compute the calibration with nonzero momentum

In the leading tensor representative of [D358](../d358/README.md) combine the two denominators with Feynman parameter v. For spatial mode M=|Q|/r and spacelike transfer P set m²=M²+v(1−v)P². The one-sign frequency sum at winding d>0 follows by applying −∂_{m²} to β exp(−dβω)/(2ω), ω²=l²+m². The primitive integral over four spatial momenta is

    β/(16π²) ∫_m^∞ (ω²−m²) exp(−dβω) dω .

After the derivative it gives exp(−dβm)/(16π² d), exactly. In E=r d ω this is a **step** after extracting b. With Q=d=1 it starts at √(1+r²v(1−v)P²). For real P its relative Laplace error from setting r=0 is at most b r² P²/12 after v integration by 1−exp(−u)≤u. This takes the area limit before the soft expansion. The two sign choices cancel the bubble symmetry factor 1/2. The numerator is λ²(4K)V with λ=1/(2T₃). Dividing by 16π² reproduces the normalisation in (1). Higher positive charges give Σ_{d|k}1/d.

For the protected check use [Compagnin et al.](https://arxiv.org/abs/2612.27028) (3.22)–(3.24), (4.3), (C.1)–(C.6). The scalar I₀₀ contains both signs and E₀ has half its charged part. The disk normalisation obeys (−π³/64)32768/(24576π)=−π²/48 in their stripped Ricci-flat basis. Replacing the leading πy/6 by exp(−b) gives −π/8 times the same curvature combination in those conventions (sign for tangent Riemann square). The normalised protected spectrum gives the unit step. This tests the sign count and transfer exponent. It does not identify the matrix elements of X with those of the metric.

## What remains

One needs the normalised displacement in the full D4 plus closed-string system. The weights in (2) leave its matrix elements unknown. A supersymmetric regulator of a noncompact gravitational system, the continuum in the neutral inverse, convergence at a short periodic circle and the interchange in (6) are substantive issues. [The scale test](WINDOW.md) probes this with the D0/D4 quantum-mechanical spectrum. Neither (3) nor (4) truncates the number of virtual states. The needed datum is the square-root and logarithmic edge of (5) with these residues and subtractions, or uniform bounds on its integrated difference from the calibrated step.

Run `python -B check_transfer.py` here. Finite examples test the spectral identities without supplying physical weights.
