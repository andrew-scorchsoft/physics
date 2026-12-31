# D363 · Which physical cuts can survive decompactification?

**Result and scope.** A transfer average of the actual **unitary** scattering amplitude gives an absolute bound on a whole class of omitted states, without inserting a scalar bubble or assuming a bulk helicity trace. In the ordered limit, no cut with a real intermediate particle of diverging mass supplies the fourth divided difference defined below. This includes arbitrarily large mixed towers. There is also no independent quartic subtraction polynomial in the **full** amplitude if an ordinary fixed-transfer dispersion with some finite number of subtractions exists in the sense specified here. We have no derivation of that analyticity hypothesis for the nonperturbative brane system. Neither result bounds the effect of virtual heavy states on finite-energy transitions or determines the explicit subtractions converting the full amplitude to the requested local one.

## 1. A probe with the SWY normalisation

Use one identical real transverse scalar X in the brane vector multiplet and all four-dimensional Mandelstam variables dimensionful, with s+t+u=0. Write F(s,t) for the full connected elastic amplitude in physical LSZ units at fixed torus area A, D3 tension, x and y. We need a unitary asymptotic S matrix with the usual four-dimensional rotation symmetry for its brane two-body channels. Bulk states and brane recoil are allowed as inelastic channels. If only a regulated version exists, all partial-wave statements require a unitary regulator retaining these properties and a matched limit. Unitarity of a truncation at fixed worldsheet genus, fixed instanton order, or of an amputated hard remainder alone would not suffice.

Assume the four massless brane legs obey the unbroken sixteen-supercharge Ward identity with the same scalar form factor in each component. For four generic legs the eight multiplicative supercharges saturate eight Grassmann variables and the other eight remove the rest. Thus the relative component ratio is fixed by one nonzero vertex. Expanding the one-scalar induced volume gives the quartic `(∂X·∂X)²/(8T₃)`, with stripped amplitude `V/(4T₃)`, V=s²+t²+u². Since the leading supervertex is `2K/T₃` in [D358](../d358/README.md), K_X=V/8. We require the hard subtraction to preserve this comparison, or its finite conversion to be supplied. The leading positive first Fourier mode [SWY (3.16)](https://arxiv.org/pdf/2602.21281v1) then has

    F_X,1^(8) = (π⁴/2) M_pl⁻⁸ exp(−2πy) V² ,
    [s⁴] F_X,1^(8) = 2π⁴ M_pl⁻⁸ exp(−2πy)          (fixed t).

Use h=−t and choose a smooth real test ψ of integral one, supported inside 0<a<r<b<∞. Smear h=εr, where ε has units of mass squared. Take z_j=i j ε for j=1,…,5, and form

    L_ε(F) = ∫ dr ψ(r) Σ_j F(z_j,−εr) / ∏_{l≠j}(z_j−z_l).

This kills every cubic in s at each fixed t and returns one on s⁴. For a hard expansion with remainder o(ε⁴) uniformly on the indicated compact rays, the desired ratio is

    R(y) = M_pl⁸ exp(2πy)/(2π⁴) lim_{ε→0} lim_{A→0} [L_ε(F − B)]₁ .

Here B stands for the known or separately required conversion to the common hard prescription, including reducible exchanges, nonanalytic terms and poles, with finite contact assignments kept fixed. It may have to be defined **after** A→0, in which case subtract it just before the ε limit. The Fourier notation takes ∫₀¹dx exp(−2πix) at fixed y. Existence of these limits, or integrable domination to move a projection across the physical limit, is required for the full expression. The bound below is uniform in x for the particular escaped cuts. There is no real-axis Taylor expansion through overlapping massless cuts in this prescription.

## 2. Physical partial-wave estimate with arbitrary inelastic states

For physical energy squared v>εb, use identical-boson normalisation

    F(v,−h) = 32π Σ_{J even} (2J+1) f_J(v) P_J(1−2h/v),   S_J=1+2i f_J .

This is the elastic diagonal entry, with the identity in S_J understood on the full channel space. Exact unitarity gives |f_J|≤1. Any rotationally invariant subset of physical final states gives a nonnegative contribution to Im f_J bounded by one, by summing the squared entries of (S_J−1)/(2i) in the initial column. This includes sums over arbitrarily many polarisations and continuous transverse momenta. One can partition events disjointly, or project on the union once. A coherent interference separated *inside* a single transition probability need not satisfy this positivity. The Fourier coefficient of the resulting function is bounded by its absolute average, as in [D361](../d361/UNITARITY.md).

The transfer smearing is essential. For v≥max(2b,1) ε let δ=ε/v and set

    D_δ = −∂_r r(1−δr) ∂_r,     P=P_J(1−2δr).
    D_δ P = δ J(J+1) P .

For a compactly supported weight g_v(r), let B₀ and B₂ bound its L¹ norm and that of D_δ² g_v uniformly in v. Two integrations of this self-adjoint operator by parts and |P|≤1 give

    |∫ dr g_v P| ≤ min(B₀, B₂/[δ J(J+1)]²)                 (J>0).

Use B₀ up to J₀=ceil(δ⁻¹ᐟ²). Above it the series telescopes since (2J+1)/[J(J+1)]²=J⁻²−(J+1)⁻². Including odd spins for the bound gives

    Σ_J (2J+1) |∫ dr g_v P_J(1−2δr)| ≤ (9B₀+B₂) v/ε .      (1)

This estimate controls the sum **after** transfer smearing. No growth law for the number of heavy species or for individual vertices enters. In particular (1) applies on the real positive axis to the full amplitude and to the cut for any of the above subsets. It is not a bound on the unsmeared forward amplitude.

## 3. Fourth divided difference on either UV cut

Consider the high-energy part of a Cauchy reconstruction from discontinuities with physical channel energy squared v≥Λ, where Λ≥max(2b,1) ε. One can define this integral independently of whether the full amplitude admits such a reconstruction. By the divided-difference identity on 1/(v−z), the right-cut kernel is `1/∏_j(v−z_j)`. On the left change to the **physical crossed energy v first**. The left cut is at s=h−v, and its reversed discontinuity gives kernel `1/∏_j(v−h+z_j)`. This step avoids assuming smoothness of a partial wave as a function of energy. Identical X has trivial crossing. Fixed finite-energy overlap of massless cuts is outside this estimate.

For the right and crossed weights take respectively

    g_v = ψ(r) ∏_j (1−i j δ)⁻¹,    ψ(r) ∏_j (1−δr+i j δ)⁻¹ .

All derivatives up to order four are bounded on the support, uniformly for δ≤min(1,1/(2b)). Use the larger B₀ and B₂. Each physical-channel discontinuity enters as Im F/π. Therefore the two tails together, also after any Fourier projection, satisfy

    |L_ε^cuts(v≥Λ)| ≤ 64 (9B₀+B₂) / (3 ε Λ³).               (2)

One precise prescription pairs the spectral distributions first with smooth cutoffs at finite **physical** energy in each channel. At finite support the Legendre sums are distributions paired against smooth transfer tests. The bound gives absolute convergence of the integrated partial waves as the UV cutoffs are removed. No Fubini assumption on an unsmeared high-spin series is needed.

For a mixed state or a pure torus wave of nonzero momenta (p,q), the BPS inequality in the asymptotic bulk implies

    M² ≥ 4π² |p−qτ|²/(A y) ≥ c(y)/A ,    c(y)=4π² min(y,1/y).

Use the bound only where this dispersion is valid for an actual asymptotic constituent. Even one such constituent in an event costs v≥c(y)/A by energy positivity. All events containing one or more such states have a joint contribution of order A³/(ε c(y)³) or smaller to (2). For a conjugate pair use 4c(y)/A. The conclusion includes all oscillator levels obeying the bound, every w including w of order 1/A, spectator particles and transitions producing these states through several joined vertices. It does not require existence of stable poles for every BPS label. An unstable resonance decaying into exclusively light particles belongs to the light cut.

For pure KKB momenta w/R_B, `1/R_B=√(2π T₃ A)`. The union with |w|≥C/A for fixed positive C also has v≥2π T₃ C²/A. Modes with |w| of order A⁻¹ᐟ² give finite transverse momentum and remain. Singly wrapped strings of finite tension, low-energy continuum and virtual corrections to light transitions remain. After A→0 at every fixed ε,y the bound is zero. Taking ε→0 and only then multiplying by √y exp(2πy) and sending y→∞ still gives zero. This argument gives no comparable conclusion along an arbitrary joint path. As a diagnostic, a finite loop of massive particles with a pointlike growing coupling can evade (2) if it is used beyond partial-wave unitarity. The formal leading compact bubble in D358 cannot by itself be interpreted as a finite surviving **on-shell heavy-production** dispersive moment of a unitary completion.

## 4. Can a quartic polynomial escape the cuts?

Here is a distinct conditional statement. Assume a fixed-transfer dispersive representation **with an arbitrary finite number of subtractions** for the full amplitude on each such transfer patch. More precisely, after smearing in r the reconstruction from the two physical high-energy cuts and fixed compact-energy singularities may differ by a polynomial of finite degree in z. Allow the compact piece to be a compactly supported jump distribution and poles, represented by a Cauchy transform decaying at infinity after polynomial division. No uniform degree as A shrinks is needed. We assume crossing on the high-energy cuts, the physical partial-wave hypotheses of §2 and boundary values of the representation in the distributional sense. This excludes an extra entire function with unbounded growth in complex directions. Unitarity on the real axis alone would not exclude it.

**Under these hypotheses the polynomial remaining after a twice-subtracted UV reconstruction is at most affine.** To see this, take a fixed smooth high-energy partition, equal to one above a sufficiently large Λ, and write the tail with kernels

    K₂(z,a') = z²/[a'²(a'−z)] ,
    a'=v on the right,     a'=εr−v on the left (with a minus sign).

For fixed nonreal z these converge by (1), since the weights, including their first four r derivatives, are O_z(v⁻³) at infinity. Changing from any larger finite subtraction count to this one changes only a polynomial: all required moments starting at v⁻³ converge by (1). Any finite subtraction points can equally be moved off the cuts, adjusting the polynomial. If initially given fewer than two subtractions, subtract the affine interpolant through two nonreal nodes at finite high-energy cutoff. This makes the high kernels converge absolutely with two denominators in addition to the original Cauchy denominator. Take the cutoff limit on this difference. No one-subtraction moment needs to converge separately. This manipulation concerns the high-energy piece only.

To control the boundary value on the right cut take a smooth, nonnegative, nonzero χ supported in 1<u<2 and integrate the upper boundary at z=R u+i0 against χ(u) du. The boundary of the **full** transfer average is O_ψ,χ(R/ε) by (1) with g_v=ψ, using |f_J|≤1 and no estimate on the negative-energy boundary. The averaged K₂ equals

    R Φ(a'/R)/a'²,     Φ(w)=∫ du χ(u) u²/(w−u−i0).

The principal value and iπ times the test function are smooth with bounded derivatives on compact w intervals. For derivative order l, Φ^(l)(w)=O_l(|w|^(−1−l)) outside |w|≤3. The averaged kernel times ψ and its first four r derivatives are therefore bounded by constants times R/v² up to v=4R, and R²/v³ beyond, for sufficiently large R. For the second bound on the crossed channel use R≥εb. This argument is also valid with a smooth physical-energy cutoff before taking the boundary value, so the distributional pairing is well defined. Applying (1) now gives

    O_ψ,χ( (R/ε) [1 + log(4R/Λ)] )

for the averaged UV reconstruction. The compact part decays. A polynomial of degree n≥2 would contribute a nonzero multiple of Rⁿ, because ∫χ(u)uⁿdu>0. This contradicts the two estimates. Hence no such polynomial survives. The fourth divided difference kills the affine remainder.

This is a subtraction-count argument, not a pointwise bound on a complex semicircle. It does **not** prove that the hypothesised dispersive representation exists for a string defect, nor that the explicitly removed B has no analytic term. A polynomial in the hard effective action is compatible with this theorem because it can arise from finite-energy cuts or the matching prescription. A full reconstruction of F in this class requires the compact discontinuity as well: fixed negative t can place part of a massless cut outside either physical scattering region.

## 5. What an independent calculation still needs

For the prescribed test, first fix ε and y. The high cut can be taken at a common finite Λ to any specified absolute accuracy by (2), uniformly in A and x. Subject to §4, the necessary input is the **full finite-energy spectral response** of this one elastic scalar channel and its crossed channel, including continuation through the compact overlap region and pole residues, then the conversion B. The input must be uniform or actually convergent under A→0 at fixed finite energy. Taking ε small or resolving an exponentially small Fourier coefficient may require an arbitrarily large Λ. In particular, the bound does not isolate an index or a finite number of low-lying states. If §4 fails, independent nonpolynomial analytic matching may also remain. Neither absence of a real mixed-state tail nor its arithmetic character determines a physical square-root coefficient.

The approach uses the transfer-smearing principle of [Häring–Zhiboedov](https://arxiv.org/pdf/2202.08280) §V, especially (5.6) and the change of variables in §V.A. Their gravitational clustering assumptions and pointwise bounds are not imported. Compare [2211.05795](https://arxiv.org/pdf/2211.05795) §2 and App. C for photon partial waves, low-energy logarithms and large arcs. A recent helicity comparison [2612.07900](https://zga-arxiv.unionpdf.com/pdf/2612.07900) uses dispersive subtraction hypotheses. The initial abstract-only screen of [2611.04505](https://papers.cool/arxiv/2611.04505) was followed by a [full-text comparison](PRIOR-FORWARD.md) including [2612.25308](https://arxiv.org/abs/2612.25308) App. D, which already has the paired product kernels. Our use is a smooth compact transfer test on the complete unitary amplitude with a moving real production threshold. Repository bridges are [D361](../d361/SEARCH.md), the [smeared tree sum-rule study](../../../wave-2/t02-102/PROOF.md) and [D360](../d360/SCOPE.md) for the physical order of limits. No priority claim.

Run `python -B check_asymptotic.py` here for algebraic and numerical checks of the probe, both kernels, angular estimates and averaged boundary argument. These tests do not establish the dispersive or S-matrix hypotheses.
