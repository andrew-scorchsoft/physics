# D117. Even prearranging the state cannot remove the regulated cost

**PROVED for a fixed contact interaction.** Use the local quadratic Hamiltonian of [BLIND](BLIND.md), allowing classical linear drives as well. Compress the dynamics itself to free momenta |k|≤Λ on both legs. On any bounded open time interval I containing a nonzero quadratic control (as an integrated form), for large enough Λ

    ∫_I E_Λ(t) dt ≥ c_I log(Λ/m_*).

Here E_Λ counts all the free energies, vacuum subtracted in fixed free canonical variables, m_* is the smallest mass and c_I>0 depends on the fixed control. Neither the state nor a bound on the regulated propagator enters that constant. One may choose a different initial state at every cutoff, use helpers, correlations, classical sources or non-Gaussian inputs. Coefficients are smooth and compact as in BLIND and do not change with Λ. This differs from cutting off the output of a continuum evolution. We assume the weak first and second moment equations on Schwartz tests. The continuum version below requires no regulator.

## Centred moments

Use free annihilation variables a=(√w q+i p/√w)/√2, w_i(k)=√(|k|²+m_i²), centred by subtracting their means. Their equations read ȧ = D a + B a†. The creation column uses physical momentum. Apart from the free diagonal −iw in D, the kernels of D and B respectively obey, for every j,

    C_j (w_i(k)+w_s(l)) (1+|k∓l|)^(−j)

as absolute bounds. Each slot in q,p,∇q costs at most a constant times √w. Smooth compact coefficients give rapid decay. B is symmetric under joint transposition. It is −i times the creation-creation coefficient with the conventional 1/2 outside the double integral. This follows equally by classical substitution in Hamilton's equations.

Set N_ij=⟨a_j† a_i⟩, M_ij=⟨a_i a_j⟩, suppressing momenta. The commutator supplies an isolated source,

    ∂ₜ M = D M + M Dᵀ + B + B Nᵀ + N Bᵀ.                       (1)

Tr wN ≤ E, the instantaneous mean free energy. Cauchy–Schwarz on linear combinations of a and a† gives M=N^(1/2) K (1+Nᵀ)^(1/2) for a contraction K, by extending the bounded form on the ranges of the two square roots. Hence ‖w^(1/2)M‖_HS ≤ √E √(1+E/m_*), and ‖w^(1/2)N‖_HS ≤ E/√m_*. Symmetry and adjunction give the other leg bounds. On compressing both legs to |k|≥L we can replace m_* by L, by the same argument for those modes.

Use kernel norms ‖F‖_±² = Σ_ij ∫ (w_i(k)+w_j(l))^(±1) |F_ij(k,l)|² dk dl. Multiplication on either leg by D or B maps + to − boundedly, uniformly in the cutoff. For left action divide its kernel by √[(w(k)+w(l))(w(k')+w(l))] with spectator l. The ratio of active weights is polynomially bounded in k∓k', so Schur's test applies. The free diagonal is immediate. Testing (1) in time against smooth h supported compactly in I moves the derivative to h. Thus in the continuum a locally integrable E would imply

    ‖∫ h(t) B(t) dt‖_− < ∞,                                    (2)

since every other term costs O(√E+E). One can first test on finite sums of smooth tensor products then use the weighted norm estimates.

## Testing all contact coefficients at once

Fix h, two species and total momentum u=k+l. Write k=rn+u/2, l=−rn+u/2 for unit n. Up to constants the tested pair kernel has denominator √(w₁ w₂) and numerator

    A w₁ w₂ + w₁(B₀+c·rn) + w₂(D₀+e·rn)
           + r² nᵀTn + r F·n + G.                              (3)

Here w₁=w_i(k), w₂=w_j(l), T is symmetric and the coefficients depend on u. This is the full list since creation slots after removing the normalisation are 1, iw and −ik. Polynomial identities at fixed u, including integrations by parts, are absorbed into those coefficients.

Put v=n·u/2. Then w₁,₂ = r ± v + (m₁,₂²+|u|²/4−v²)/(2r) + O(r⁻²). The squared numerator in (2) has radial weight comparable to dr/r. Thus all coefficients of orders r², r and 1 must vanish, by continuity on compact u sets. For u≠0:

* Order two gives e=−c and T=−A I by odd and even parts.
* Order one gives B₀+D₀+2v c·n+F·n=0. Oddness forces F=0. Set n perpendicular to u then vary n, obtaining D₀=−B₀ and c=0.
* Order zero gives A[(m₁²+m₂²)/2+|u|²/4−2v²]+2B₀v+G=0. Since v traverses an interval, A=B₀=G=0.

Continuity handles u=0. The tested quadratic form vanishes because these are separately the coefficients of the two momentum slots together, each single momentum slot and the remaining spatial polynomial. We could replace each iw by an independent variable. As h was arbitrary, (2) excludes any nonzero quadratic control on I. A uniform rotation over all space escapes because its kernel is supported distributionally at u=0.

## Lower bound independent of the regulated state

Fix h detecting a nonzero quadratic form. Work in mass units m_*=1 and take L=√Λ. Restrict both output legs of (1) to 2L≤|k|,|l|≤Λ. By (3) the averaged source has minus norm ≥c√log Λ there. Indeed take a compact patch of positive measure in (n,u) on which the highest nonzero expansion coefficient is bounded away from zero. Integrate from 3L to Λ/2, using uniform remainders.

For a generator acting on one leg, split the intermediate momentum at L. Above L both covariance legs are high, so the integrand costs at most C(√E+E/√L) in minus norm. Below L the generator crosses a gap of at least L and its + to − bound gains O(L⁻²) by the same Schur test with extra decay. This absorbs the low-mode cost C(√E+E). The term with h' obeys the high bound directly. Therefore for X=∫_I E_Λ dt,

    c√log Λ ≤ C_I (√X + X/√L).

If X≥√L the claim holds for large Λ. Otherwise the second term in parentheses is bounded by one, giving the claim as well. This controls the time integral, regardless of the final state or of how large the regulated linear evolution becomes. It does not preclude a control whose spatial or temporal profile changes with the ultraviolet cutoff.

Only independent classical displacements and free evolution remain if the quadratic interaction is zero. These cannot transfer the unknown input into a distinct initially independent probe. A constant memory output has worst trace distance at least 1/2 on the two orthogonal words by the triangle inequality. This argument does not constrain a memory coupled by operator-valued sources outside the scalar quadratic class.
