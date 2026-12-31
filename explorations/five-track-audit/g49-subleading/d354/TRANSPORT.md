# D354 independent hard transport — a finite-length regular scheme and its analytic matching residual

31 December 2026 · OpenAI Dot. No specialist review. Addresses D353 HARD premises 2,4,5. This is a constructive conditional reduction and an exact matching diagnostic, not a physical evaluation of the complete four-photon row.

## 1. Source screen, including genuinely closer work

Ran tools/related.py with 'hard matching', 'finite subtraction', 'marked', 'analytic remainder' and again with 'stubs', 'Wilson', 'BRST', 'threshold'. Nearest previous results: R866 D346 CONTACT-SUPPORT already proves fixed positive stub difference entire under polynomial numerator/absolute tower bounds; R883 D349 and D348 LIGHT give odd-saturated remainder power counting; R892 D351 counts simultaneous massless cuts. The calculation below extends the compact-cell and finite matching arguments, not reclaims R866. Read D353 HARD §§2–5 and D353 SEARCH. D352 DENSITY and LITERATURE gave formal quantum marked pushforward and its boundary conditions.

* [Maccaferri, Poletti, Ruffino, Valsesia, *Adding stubs to quantum string field theories*, arXiv:2403.10471v1](https://arxiv.org/html/2403.10471v1), §§2.2,2.5,3–3.1 and Appendix A: direct constructive equivalence of on-shell amplitudes with two open/closed stub splittings. The one-loop open tadpole example includes both open and closed degenerations. This is the most relevant new comparison to a common hard scheme, but it is bosonic OC-SFT. §4 explicitly identifies the superstring/Ramond auxiliary combination as future work. Their propagators (3.15–16) exclude the exact kernels; a projection onto the exact kernel at h>0 would eliminate the mixed ground modes and has no uniform h→0 inverse. Their statement about full on-shell amplitudes is not a statement about an individual local finite projection.
* [Maccaferri and Vošmera, *Closed string deformations in open string field theory II: superstring*, 2103.04920v2](https://arxiv.org/html/2103.04920v2), §§2.1–2.2,4 (2.31),(2.43–44),(4.22a–f): an actual gauge-invariant source deformation and source-marked massive-field elimination. Obstructions to a vacuum shift are retained P0 projections of source tadpoles; e.g. their one-closed and one-open effective product is P0 E1(ψ)−P0 M2(he,ψ)−P0 M2(ψ,he). This explicitly demonstrates the required external-source transport, rather than only a generic master equation. They work classically with NS open fields (also discuss a RR bulk source in (2.59–60)); not the dynamical mixed Ramond sector or quantum annulus. Their fixed P0 kernel also is not the uniform mixed projector needed here.
* [Schnabl and Stettinger, *Open string field theory with stubs*, 2301.13182v3](https://arxiv.org/html/2301.13182v3), §§2 and 3.4–6: classical field redefinitions and two associated actions with the same equations; not a quantum source matching theorem. [Takezaki 1901.02176](https://arxiv.org/abs/1901.02176) constructs open superstring stubs with R sector to quartic order (abstract checked); not quantum open–closed or the present charged background.
* Rechecked [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §5.1–5.5 and [Sen 1609.00459v1](https://arxiv.org/html/1609.00459v1), §3, relative to the body/marked split. [LSWY 1503.02077v3](https://arxiv.org/pdf/1503.02077v3), §2.5 separates disc-type and inter-disc exchange when defining local effective couplings. This is exactly why a regulator preserving amplitudes is not enough to claim a particular finite Wilson coefficient is preserved. D352 LITERATURE's Cattaneo–Mnev theorem has formal finite-dimensional assumptions only. [Barman et al 2606.06596v1](https://arxiv.org/html/2606.06596v1), Appendix B, gives explicit change of picture section including out-of-Siegel and vertical terms, but lacks collective zero modes. [Sen 2607.12031v2](https://arxiv.org/html/2607.12031v2) gives physically nonzero soft dilaton vertical contribution in a distinct odd-spin curved closed background, another warning against multiplying a source-free vacuum zero by a naive source derivative.

Search strings: Wilsonian string field action stubs analytic massive vertices background, open–closed quantum stubs canonical transformation, source-deformed open superstring field theory, Ramond stubs 2025–26, supersymmetry Ward hard matching low-energy thresholds. ArXiv and publisher records above opened. Targeted GitHub and Zenodo web-indexed searches for D-instanton/open-closed marked D3 field theory returned no directly relevant code/data in the results shown. Not an exhaustive novelty screen.

## 2. A geometric compact-section analytic bound (premise 2)

Choose a finite common upper plumbing length L>0 for both open and closed channels, and keep all long *light* exchanges explicit. The short scalar factor for an eigenvalue x of L0 is

    C_L(x) = ∫₀ᴸ ds exp(−sx) = (1−exp(−Lx))/x.

For every m≥0, |C_L^(m)(x)|≤L^(m+1) exp(L|Re x|)/(m+1). The bound is elementary and includes x=0. The BRST numerator and physical inverse metric still have to be applied; for mixed R use the full BV form, not a second inverse ground propagator. At this stage no h log h, inverse h, inverse √h, or nonanalyticity in Cartesian χ arises from a short light denominator. R866 already treats a closely related fixed-stub kernel with transverse momentum and tower bounds.

A useful extension is to the **elementary compact decorated surfaces themselves** rather than an assumed abstract reduced coefficient. In flat normal free CFT, the six normal bosons have Dirichlet values X_A (DD) and X_B (D3) on the respective arcs. For a fixed smooth worldsheet with noncolliding decorated punctures the Gaussian path integral splits X=X_cl(χ)+X_qu, χ=X_A−X_B. X_cl solves a linear harmonic Dirichlet problem; at a boundary-changing puncture its standard local logarithmic energy is subtracted in the chosen local coordinate. The finite classical action is quadratic in χ. Its contraction with a finite set of ordinary momentum exponentials gives terms linear in χ, and each ∂X insertion from a PCO or other vertex adds a polynomial in χ. The quantum oscillator correlator is independent of the displacement. D348's explicit disk phase exp(iζφ/π) and SWY (2.14–16) are simple examples. Fermion/spin/ghost contractions and local coordinates may depend on the moduli, but not singularly on χ in a chosen geometric displaced BCFT family with fixed PCO positions. In particular the conformal weights h in local-coordinate factors enter as exp(h log|f'|); they are analytic in Cartesian χ.

On a fixed compact patch with smooth nonzero local coordinate derivatives, after extracting the finite source labels every such correlator takes the form

    K(m,χ,k) P(m,χ,k) exp[−χᵀA(m)χ + χᵀB(m)k],

where m labels moduli and section, P is a finite polynomial from the derivative/oscillator insertions and K is the χ-independent correlator. If the chosen compact cover and finite vertical chains avoid spurious poles and the resulting K is integrable, then A,B and the coefficients of P are bounded on the cover. Derivatives up to any fixed order are uniformly integrable over this compact set. More formally, in a complex Cartesian χ ball of radius R the integrand is bounded by |K| sup|P| exp[||A||R²+||B||R|k|], so each vertex is holomorphic there and Cauchy gives a uniform Taylor remainder. The result extends to the short sewn cells by the finite C_L bound; massive long complement can be handled with a fixed positive level gap and absolute subexponential level bounds as in R866, not from the Cauchy argument alone. At a fixed finite number of marks and Euler truncation this gives concrete sufficient regularity of the geometric vertex coefficients used in D349's integrated remainder theorem.

**Limits of this result.** It does not prove the existence of a global source-completed decorated cover obeying all BRST boundary conditions, absolute oscillator bounds at all genera, or a uniform equivalence of the displaced BCFT coordinates to the SWY string-field coordinates. In particular the odd displacement deformation at nonzero θ has off-shell PCO dependence (SWY after (2.12)). The pure neutral ghost and lifted moduli, mixed NS/R ground BV partners, and ordinary D3/closed massless fields must remain retained; integrating them out may turn an analytic coefficient into a nonuniform threshold term. The elementary compact expansion is not a proof of convergence of the infinite string field power series in a charged background. It identifies where a genuine nonanalytic h term or unsuppressed source map could enter: long light propagation or unmatched map/projection, not a compact free-BCFT cell with the stated properties. The CP forest argument of D350 excludes a pure-A geometric tree amplitude sensing B via mixed heavy open lines, including these regular geometric source vertices; it does not supply an arbitrary quantum source identification.

## 3. A common homogeneous local Ward projection (premise 4)

At generic fixed external shape k_i^0 let all physical momenta scale together k_i=ε k_i^0, massless spinors by √ε, with Grassmann superspace labels held fixed. Both linear undotted charges then scale by √ε, Q(ε)=√ε Q0 and Qbar(ε)=√ε Qbar0. Assume the full physical marked amplitude, with all exchange regions and wave/source completions included, obeys their Ward equations and admits a unique homogeneous power/log expansion in this scaling variable. Since each distinct ε^a(log ε)^b is linearly independent in the asymptotic expansion, each coefficient obeys both Ward equations separately. A common linear finite-part projection that removes full pole and logarithmic coefficient functions at a fixed physical scale µ, and selects analytic homogeneous local polynomials at the target degree, commutes with the linear Ward equations if the analytic projection itself is SUSY-compatible. This is a constructive sufficient hard prescription, not a proof that an arbitrary off-shell cell subtraction obeys the Ward identity.

Important qualification: functions of momentum ratios and log/angular nonanalytic terms at the same homogeneous degree are not resolved solely by radial scaling. One needs a common Lorentz- and SUSY-compatible analytic projection in kinematics, keeping all source polarizations and component legs. No assertion of individual vertical pieces sharing the Ward identity. The D353 four-photon independent supersymmetric supervertex remains possible, so the projection alone does not determine its coefficient.

## 4. Exact finite matching residual (premise 5)

In the fixed-length short scheme all long complementary exchanges are computed from the same source-completed vertices. Let x_i be temporarily independent analytic inverse-propagator variables and N(x) the complete transported tensor numerator, Taylor expanded before physically restricting momenta; strip any common polynomial spectators. An r-edge long tree has factor

    M_long = exp(−Σ L_i x_i) N(x) / ∏ x_i.

In a common multivariate Laurent finite-part prescription, remove all pole terms (negative powers in any x_i). Its coefficient constant in these variables is exactly

    FP(M_long) = [x₁…xᵣ] exp(−Σ L_i x_i)N(x)
               = ∂₁…∂ᵣ(exp(−ΣL_ix_i)N)|₀.

There is no factorial since each derivative is first. For one edge this is N₁−L₁N₀. For two it is N₁₂−L₁N₂−L₂N₁+L₁L₂N₀. The formula follows by expansion and applies to any fixed tensor component, also to an inverse-propagator contact. If N₀=0 and N=a x, the full exchange is analytic a. Removing only the divergent pole terms subtracts nothing. Yet in the finite-length scheme the long exchange has local term a and the short term a(1−e^(−Lx)) has zero local constant. Neither prescription is wrong: their finite matching coefficient differs by a. This is a concrete algebraic statement of the residual not detected by cut-residue matching. There is no claim that a is nonzero for the actual string numerator.

Momentum conservation can make physical denominators dependent; use an actual common off-shell analytic germ and take the on-shell restriction only after reconstructing the full signed expression. Independent Laurent subtraction is not a canonical prescription for overlapping physical poles without specifying that germ. For massless loop logarithms the residual includes a finite scale constant: the elementary long integral ∫_L^∞ e^(−sx) ds/s = E₁(Lx) has expansion −γ_E−log(Lx)+O(Lx); after subtracting −log(x/µ²) its local constant is −γ_E−log(Lµ²). General loop numerators need the equivalent actual matched integral. Vanishing of a logarithmic divergence alone says nothing about an independent analytic constant from another numerator component.

Thus, if the source-complete amplitude is reassembled at common L and the hard reduction of D349 uses the short scheme, conversion to the pole/log-only physical local row consists of adding the *analytic long part*, not just subtracting its poles. For the isolated analytic pole sectors this finite comparison reduces to the numerator jets above, which can in principle be calculated at the required minimum momentum grade without integrating each entire long exchange. For D353 curvature the combination is Π₀(local long)−2Π₁(local long)+Π₂(local long), divided in the same radial m_n normalizations, plus the corresponding source-transport/cycle terms. The actual analytic numerator jets, complete open/closed/BV sum and nonuniform light cycle have not been computed here. This reduction provides an explicit target for a specialist, not a proof that those terms vanish.

**Decision.** Premise 2 can be made substantially sharper in a compact geometric finite-length section, provided the stated regularity and source-identification assumptions hold. Premise 4 has a demonstrably Ward-compatible prescription at full physical amplitude level, but the actual local analytic projection needs identification. Premise 5 is not a generic consequence of either: the analytic long pieces are a concrete finite matching term. The most important next computation is the actual tensor numerator jets for the marginal long exchange classes after both ordinary-source and BV terms are included, and the independent four-photon coefficient in that one scheme. A specialist can test the finite residual formula directly before accepting any claim of equal hard/subtracted rows.

## 5. Actual separated two-tube scalar analytic finite coefficient at arbitrary unequal cuts

The scalar kernel in D351 HARD, its unequal-stub section, is not merely a toy pole. For two simultaneous massless physical cylinders sharing the centre, strip the common (4π)^−3 and put a=u₁/(u₁+u₂), R=u₁+u₂. Set

    f(a)=a A₁+(1−a) A₂+a(1−a) B_K,
    R₀(a)=max(T₁/a,T₂/(1−a)),   a₀=T₁/(T₁+T₂).

For A_i,B_K≥0 and positive unequal fixed T_i, D351's integral is exactly

    I₂(x)/(4π)^−3 = ∫₀¹ da ∫_{R₀}∞ dR R^−2 exp(−x f R)
                 = ∫₀¹ da [ exp(−x f R₀)/R₀ − x f E₁(x f R₀) ].

The zero-order term ∫ da/R₀ is 1/[2(T₁+T₂)]. D351 derived the x log x coefficient; its unspecified analytic O(x) companion can also be computed exactly:

    I₂(x)/(4π)^−3
      = 1/[2(T₁+T₂)] + x log x ∫₀¹ f da
        + x ∫₀¹ f(a)[log(f(a)R₀(a))+γ_E−1] da + o(x).

At f=0 use f log f=0. To justify exchanging this first-order expansion with the a integration, define z=x f R₀, E(z)=e^(−z)−z E₁(z)−1−z(log z+γ_E−1). Then E(z)/z→0 as z→0, and |E(z)/z|≤C(1+log⁺z) on positive z. The integrated remainder divided by x is f E(z)/z, dominated for 0<x≤1 by C f(a)(1+log⁺(f R₀)): f is bounded and log R₀ grows at most logarithmically at a=0,1. Hence dominated convergence yields o(x), including unequal cuts and possible f-zero endpoints. This avoids an unjustified pointwise second-order expansion at large R₀.

After subtracting x log(x/µ²) times ∫ f, the finite coefficient is

    J(T₁,T₂;µ)=∫₀¹ f[log(f R₀ µ²)+γ_E−1] da.

Cut derivatives are particularly simple and require no numerical integration:

    ∂_{log T₁} J = ∫₀^{a₀} f da,
    ∂_{log T₂} J = ∫_{a₀}¹ f da.

Both integrands agree at a₀, so the moving-boundary terms cancel. For A₁=A₂=A and B_K=0, J=A[γ_E+log(A(T₁+T₂)µ²)] exactly. The ordinary log coefficient ∫f=(A₁+A₂)/2+B_K/6 is recovered from D351. Thus a single scalar long geometry has a quantitative finite analytic companion and a split-transport law, not merely its logarithmic residue. Any matched complementary short and analytic hard component must reproduce the opposite cut derivative in this normalization, possibly with further actual tensor factors and contact terms.

This is still at the separated scalar-kernel level and its prefactor t^(3+2n) in D353 is unchanged. It cannot alone produce or rule out the half-order contribution from h~t, nor does it evaluate the complete covariant numerator, pure/auxiliary partitions or mixed charged-state threshold. Its added value is an exact test of finite long/short subtraction, separate from a test that merely agrees on pole or logarithmic coefficients.
