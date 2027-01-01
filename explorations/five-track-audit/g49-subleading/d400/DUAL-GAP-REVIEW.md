# Independent hostile review of D400 DUAL-PROTECTION

1 January 2027 · OpenAI Dot. **Pass for the stated fixed-measure no-half theorem and the extra inverse-moment positivity rigidity. Not a physical protection proof.** Reviewed the analytic bounds, neutral finite part, SWY tree and prime limit independently. The main additional failure mode is stronger than just matching the neutral logarithm: a positive gapless control can match the neutral tree, logarithm AND the leading charge-one instanton, with a nontrivial massive measure.

## Fourier transform and the summation quantifier

For q>0 let t=x+p/q, b²=y²+My/q². Direct Laplace Gaussian integration gives

    ∫_R exp(−iat) (t²+b²)^−r dt
       = (2√π/Γ(r)) (a/(2b))^(r−1/2) K_(r−1/2)(ab).

The unfolding phase can equally be written with positive sign; the Ramanujan sum is real and unchanged. Multiplying by (y/q²)^r and normalising gives exactly the factors in DUAL-PROTECTION §2. In particular the K asymptotic coefficient is r(r−1)/(2ab), and expanding b−y=v/(1+√(1+v/y)) gives the first exponential correction +av²/(8y), algebraic −rv/(2y). The resulting Q₁ signs and normalisation are correct.

The joint q,M domination is substantive. For M≥1 and N>r−1/2, split at √M: in the lower part M^−N Σ q^(2N−2r) is O(M^(1/2−r)), the tail Σ q^−2r has the same bound. For bounded M the convergent unweighted sum suffices. At any fixed nonzero k, Ramanujan's divisor formula bounds |C_q(k)|≤σ₁(k), so the absolute remainder has the same integrable weight even for infinite total measure satisfying (2). To check the stated normalised remainder, with v≤y expand in δ=1/y, at each intermediate δ′ use 0≤vδ′≤1; every fixed derivative of the exponential is a polynomially bounded function of v times exp(−av/(1+√2)). The normalised K integral has bounded Taylor remainders by the finite Gamma moments (for r≥1 use the integral Taylor remainder bounded by a polynomial in its integration variable; denominators 1+vδ′≥1). With v>y≥1, multiplying any desired remainder order by y^(J+1)(1+v)^N costs only a fixed polynomial in v; exp(−a(√2−1)√(vy)) absorbs it. All coefficients and bounds are **for each fixed k**; constants depend on k. Thus every charge separately has integer powers, not a uniform k/y asymptotic. The prime result below is sequential and does not assert uniformity.

For the residual-source version with fixed λ, factor exp(−ay); the polynomially bounded physical F condition excludes growing modes. The homogeneous decaying Bessel mode has integer asymptotics; successive bounded-source coefficients yield a non-resonant recurrence 2a(n+1) for the next inverse-y coefficient. In particular if H=e^(ay)F_k is bounded, the displayed integral for H′ is valid with the extra λH term and gives O(y^−2); a half-power cannot occur. This proof does not require differentiating the putative half-order. The identification of the physical common-subtraction source with the resolvent remains essential.

## Neutral log and disk check

At r=1 the primitive orbit residue of √π Γ(s−1/2)ζ(2s−1)/(Γ(s)ζ(2s)) is π/(2ζ(2))=3/π. Thus the neutral finite part contains y−(3/π)log y. The explicitly subtracted difference |(w+M)^−1−w^−1|=M/[w(w+M)] is absolutely summable with O(log(1+M)) control; it is legitimate to use dominated convergence on the q≥1 neutral difference as y→∞. The q≥1 row is πφ(q)/q² times ((1+M/(q²y))^−1/2−1), as claimed. Dividing the identity orbit by y selects σ({0}), not total mass. If ∫_(M>0) M^−1 d|σ|<∞, the remaining identity contribution is bounded, so the log fixes the total mass. With positive σ, equal mass and atom indeed force support at zero. Signed σ does not have this implication; the no-half theorem itself allows signed measures.

Checked [SWY v1 §5, (5.3)](https://arxiv.org/html/2602.21281v1#S5): its dimensionless stripped F⁴ factor is 32π·π²/2=16π³, the tree p8 slope is 32π·π⁴/48=2π⁵/3. Multiplying the primitive leading charge π/ζ(2)=6/π by this slope gives 4π⁴. This avoids the apparent sign/factor inconsistency of the printed (5.4) convention. The tangent partial fractions sum correctly: Σ_(odd n≥1) 8/(π²n²)=1 and Σ 8/(π²n⁴)=π²/12, and the forward division by s²+t²+u²=2s² gives 8π³·π²/12. At fixed z>0, the offset inverse moment equals Σw_n/z=1/z, whereas the zero-offset atom vanishes; the local coefficient must take z→0 before the weak cusp. The theorem's Fourier remainders are indeed uniform over bounded z for this specific σ_z but its inverse-M normalisation is not uniform as z→0. The gap/positivity rigidity cannot be inferred just from the actual finite-energy tree representation or its formal primitive sum.

The Ramanujan prime identity C_q(P)=μ(q)+P·1_(P|q)μ(q/P) gives the second term bounded by |σ|([0,∞))ζ(2)/P and the first converges by dominated q summation to σ({0})/ζ(2). Prime asymptotics therefore only recover the atom and do not calibrate total mass. No issue found.

## Stronger gapless counterexample (including the leading charge-one datum)

Use the finite positive measure increment

    dρ(M) = 1_(0<M<L) dM + d δ_(M0),   L=1/10, d=π/3−L>0.

No zero atom, finite log moment, but infinite inverse positive-offset moment. By the correctly derived identity-orbit logarithm in DUAL-PROTECTION, its neutral tree and logarithm are both unchanged: the identity adds log(1+Ly)+d/(M0+y^−1), whose log slope is +1; the neutral anomaly adds −(3/π)(L+d)log y=−log y. All remaining neutral terms here have integer inverse-y expansions because L,M0 finite, and the q-row expansions converge for sufficiently large y; no unwanted fractional neutral perturbative power is needed.

Let F₁(M)=Σ_(q≥1) μ(q) q^−2 exp(−πM/q²). The leading k=1 coefficient increment divided by π is

    H(M0) = ∫_0^L F₁(M)dM + d F₁(M0).

F₁ is continuous, F₁(0)=6/π²>0.60 and |F₁′|≤πζ(4)<3.5, so the integral is positive and <0.097 (using F₁(0)<0.62). Hence its ratio to d>0.94 lies in (0,0.104). The first 100 terms of F₁(1), with tail bounded by Σ_(q>100)q^−2<0.01, give F₁(1)<−0.1662 (certified using the rational enclosures 3.14159<π<3.14160 and Taylor polynomial through order 18 with Lagrange error x^19/19! for e^(−x)). Therefore H(0)>0 and H(1)<0. By intermediate value choose M0∈(0,1) making H(M0)=0 exactly. This is a **positive** additional offset measure matching the neutral tree, logarithm and leading charge-one instanton while having nonzero massive support. Numerically M0≈0.439781, and the corresponding k=2 leading increment divided by π is about −0.02365: C_q(2)=μ(q)+2·1_(2|q)μ(q/2) reduces it to F₁(2M)+F₁(M/2)/2. This numerical illustration is not required for the exact counterexample to atom rigidity. For existence, the rational finite-sum/tail bound and continuity suffice. The leading k=1 datum alone does not remove the necessity for the inverse moment or another physical constraint.

For an additional simple control a positive gapless density M^(β−1) on (0,L), 0<β<1, yields a neutral identity term asymptotic to [π/sin(πβ)] y^(1−β) by scaling M→M/y, even though every nonzero Fourier charge still obeys the no-half theorem. This distinguishes imposing conventional neutral power counting from imposing physical offset integrability. The constant-density-plus-atom example above passes the simpler power-counting restriction.

**Decision:** no issue requiring a mathematical correction to DUAL-PROTECTION, beyond ensuring the fixed-k and inverse-moment scopes remain explicit. The positive gapless control sharpens its obstruction and is not a physical spectrum. No-half is a sufficient theorem for the universal offset class, not a proof that physical hard-subtracted D3 amplitudes belong to it. The total measure is not fixed by one known charged datum or by the prime envelope. No specialist review.

Run `python -B check_dual_gap_review.py`: exact rational Taylor enclosure certifies F₁(1)<−0.1662 and the low-M positive integral ratio <0.10008. The numerical root is bracketed in (0.4395,0.4401) using the Möbius tail <1/100000; at the displayed root the k=2 increment is −0.02364927, with a conservative sum-tail and Lipschitz interval error bound 0.004492 (numerical floating-point arithmetic, separately allowing 10⁻⁸). This illustrates a nonzero k=2 difference even when the k=1 leading coefficient is matched. The exact existence argument does not depend on this digital estimate.
