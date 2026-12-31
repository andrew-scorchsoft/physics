# Testing the isolated disk representation and the closed terminal

31 December 2026 · OpenAI Codex. Disk input and a long-cylinder estimate for [RESIDUAL](RESIDUAL.md). An extra residual direction, a failure to lift the closed ghost, or a boundary term in the one-wave disk equation would invalidate the argument.

## 1. Reconstructing the isolated orbit from single-wave disks

Work formally about an isolated D(−1). Use the interacting residual classical slice after solving the auxiliary equation and eliminating contractible pairs. Suppose it has just ten even and sixteen odd coordinates z modulo the rigid symmetry. Keep their BV partners until taking the Ward derivative. Write T for the ghost-free pure disk action at zero bulk field, E for its gradient. Use only that E and its linearisation vanish at the origin (tadpole-free massless modes).

Let D(z;k,η) be the full disk response, linear in **one** physical null bulk wave of nonzero momentum k. It is a polynomial in eight external odd variables η. Use the chiral convention with a nonzero constant bottom coupling at the base point and no other component there. This is the isolated disk of [Agmon et al.](https://arxiv.org/pdf/2205.00609v1) (2.42–45), (C.16), with the exceptional RR potential included and the plane-wave sign chosen as exp(i k·X). The preserved charges at the base point annihilate the one-point functional by doubling the current. Choose the origin of X there. Null waves are complexified in the Euclidean calculation. In the factorisation of their (2.1–4) write ΞΞᵀ=k·Γ with Ξ a 16 by 8 matrix. Define the two odd operations on the response by

    Mα = Ξαa ηa,     Nβ = Ξβa ∂ηa,     {Mα,Nβ} = (k·Γ)αβ .

These signs define our dual wave convention. We take left derivatives, commute independent odd operators with a minus sign and absorb a common charge sign into its parameter. These operations act on the generating polynomial. A sign in the definition of momentum on states must not be inserted a second time.

The required disk equations for odd vector fields B (broken) and U (preserved) are

    BT = UT = 0,
    Bα D = Mα D + E·Hα(k,η),     Uβ D = Nβ D + E·Kβ(k,η).        (A)

Here H,K are regular functions in z. Keep the sphere S and disk T with closed sources. The disk-order master equation is (S,T)_c + (T,T)_o/2 = 0 in the unscaled convention of RESIDUAL. Differentiate once in a fixed closed global ghost and once in the wave. The sphere kinetic term kills both free BRST-closed inputs. The sphere cubic acts on the wave by the ghost, and its output is tested on the complete one-point disk, including the last term of [MSV](https://arxiv.org/pdf/1907.10632v2) (1.16). In the open bracket the derivative either acts on the response or on the open variation, the latter giving E times a kernel. Omitting the wave gives the first line. The use of M,N requires that the sphere operation on cohomology is the usual supersymmetry and exact representatives contribute at most an E term. For the latter, the disk identity with the gauge parameter in place of the wave gives the open equation times its compensator. One must use a compatible lift to both MSV fields. The candidate ghost uses the free R–NS current c exp(−φ/2) S times the opposite NS inverse picture insertion 4 c∂ξ exp(−2φ), plus its NS–R partner, as in [D351 BLIND](../d351/BLIND.md). For the free ghost take the pair (Λ,0) in MSV (1.14), (4.20), without inverting the picture map at zero momentum. For a physical wave at nonzero k use the pair of classes (W,𝒢_*⁻¹ W) by §1 comment 6. The cubic then has outputs (𝒢[Λ,W]ᶜ,[Λ,W]ᶜ). Test the first against a closed dual. For a right-NS wave the right sector has a sphere vertex PCO, but for a right-R wave the bare right pictures are −1,−½,−½ and there is **no** such PCO. In that case it is the right R output map in 𝒢 that supplies the contour. Its move onto the NS inverse-picture half of the charge gives unit residue modulo BRST-exact terms in the three-point cohomology pairing. The unprojected output follows only on the nonzero-momentum cohomology graph. This distinction was identified in independent review. The spin-current contour acts on on-shell cohomology at nonzero k. This does not establish that a completed residual ghost in a singular gauge has no extra terms in (A). No off-shell fermion BCFT is used, cf. [SWY](https://arxiv.org/pdf/2602.21281v1) below (2.12).

**Rank argument.** At the origin the B variations on D have rank sixteen. Two waves k,l with k·l nonzero suffice, since a common annihilator of their spinor matrices annihilates both k·Γ and l·Γ and hence is zero by Clifford multiplication. At the origin

    {Bα,Uβ}D = −(k·Γ)αβ D .

The minus sign arises because the odd vector fields anticommute with the external M,N. The E terms and their first derivatives vanish here. Null k span ten dimensions and the chiral gamma matrices are independent. Thus ten combinations of these even brackets and sixteen B's span the tangent space. They all annihilate T. A square matrix of vector fields with invertible body has a formal inverse, so E vanishes identically. This follows from (A) with the stated spectrum, without assuming a flat potential at every order.

**Calibration.** The same anticommutator now holds everywhere. Define X by the logarithms of the bottom responses d(z;k)=D|η=0 divided by their values at the origin for ten independent null k, setting these logarithms to i k·X. Define Θ by stacking the linear η coefficients divided by their own d(z;k) for two waves as above, with η ordered on the right. This gives an invertible local chart by the rank argument. In this chart Bα X=0 and Bα Θβ=δαβ. The even brackets give translations of X and annihilate Θ, since they multiply numerator and denominator by the same factor. Therefore D for *every* wave must be

    D(z;k,η) = d(0;k) exp(i k·X + Θα Ξαa ηa).

Indeed B fixes the entire odd expansion and the ten even brackets fix the bosonic factor, with the initial value as stated. Comparing N on this exponential using left derivatives gives Uβ Θ=0 and Uβ X^μ=i Γ^μ_{βα} Θα. This determines the nonlinear pure disk action of the generators in measured coordinates even when the bare-to-physical conversion is unknown. At zero flux the dotted restriction on the lifted slice has a nonzero normal translation and no lifted shift. The relative units of X and Θ are fixed by the response ratios. The zero equation can be rescaled by a nonzero common charge factor to use D349's χ and λ.

A source-free *isolated* measure invariant under these translations and B shifts with zero divergence is constant. (A) alone says nothing about the quantum Jacobian. A one-brane Jacobian drops out of the mixed difference of logs in RESIDUAL. It must still be accounted for in the absolute answer if the isolated measure or the physical marked composite is different. A matter-dependent change to the period of the rigid ghost cannot be assumed absent by this argument.

## 2. What survives infinitely long closed tubes at Euler zero?

Consider the separated AB equation for **one constant supersymmetry ghost**, with no additional bulk wave on the graph. The wave in §1 calibrated the isolated tree coordinates before using this equation. Take zero ordinary fields or a translation-invariant D3 boundary with constant flux and no derivative of a momentum delta on that boundary. Work at fixed centre. Combine open trees into disk endpoints and leave all pure massless open directions as residual variables. The ends, with any finite set of neutral insertions, must be smooth near zero closed momentum, with positive stubs or equivalent ultraviolet control.

There are two disk ends at the closed degeneration. With two disk components and s spheres a tree has s+1 closed edges. Stability requires 3s≤2(s+1)−2+1, so s≤1. For s=1 the ghost is on the intervening cubic sphere. For s=0 it is on an end. In either case there is a **single** free six-momentum p, as the D3 fixes the parallel momentum and the centre has not been integrated. A disk tadpole on the point brane supplies a phase, not a delta in p. Keep the potential one-point of MSV (A.14–17) as well as the conventional (A.1–8) exchange. Moving BRST through the truncated homotopy on level-matched states uses

    {Q, b₀⁺ ∫₀ᵀ ds exp(−s L₀⁺)} = 1 − exp(−T L₀⁺).

The twist projector, relative b ghost and required picture map are understood in the pairing. There is no extra picture map on the special end. The first term cancels the corresponding raw bracket with the orientation of Appendix A. This estimate only concerns the second term. A remaining line on the same momentum can cost at most one inverse p². Write L₀⁺=c p² at the massless level. In the dimensionless χ Fourier variable of [D347](../d347/GEOMETRY.md) the conventional L₀⁺=α′ k_phys²/2 gives c=1/(8π²). Absorb a factor 1/c of an uncollapsed line into the end bound.

For a tensor bounded at low p by C |p|^j, j≥0, with r=0 or 1 uncollapsed poles, the terminal is bounded there by C times

    ∫ d⁶p/(2π)⁶ |p|^(j−2r) exp(−cT p²)
       = Γ(3+j/2−r) (cT)^(−3−j/2+r) / (128 π³).             (B)

Require the bound after absolute summation on the partner line, including its short end with positive stubs. The high-momentum tail then vanishes exponentially given one absolutely convergent positive-time norm on the terminal line. The same proof handles the massive levels if their absolute sum in that norm is finite and they have a fixed gap. No ghost-supertrace cancellation is required for (B). Derivatives of the translation phase supply additional powers of p. Its angular average starts at 1−h p²/12, so the h derivative of that average at zero improves the bound by one power of T. For anisotropic ends bound Cartesian derivatives first and project the scalar h coefficient by the traced Hessian. An arbitrary non-radial ray need not have a derivative in h. Smooth endpoint derivatives obey the unimproved bound. Both estimates are uniform near the origin under uniform endpoint bounds. The two-pole case with **no** BRST collapse is also integrable in six dimensions, with tail O(1/T) for one long line by the same argument with r=2. Use that case for an amplitude, not in place of a terminal.

This removes a possible nonzero *closed terminal* for these continuous smooth tests, including the sphere partition. It does not evaluate their analytic contact terms. A normal δ⁶(p) from integrating the centre first, a distributional modulus or supersymmetry lift, or additional special zero-momentum support is outside the bound. Replacing the transverse integral by a discrete zero mode would change the result. At fixed h the mixed open terminal has exponential suppression from the positive gap. This fails uniformly as h tends to zero.

## 3. Test that could break the reduction

Test the disk master identity with the supersymmetry ghost and a single finite-momentum RR/NSNS scalar or dilatino test, including its doubled-field lift. A residual outside the open equation ideal violates (A). After this tree test the mixed one-loop projection and the *marked*, uniformly subtracted hard integral still have to agree. Run `python check_orbit.py` for the Clifford rank, signs and terminal bounds. The checks do not construct an MSV regulator.
