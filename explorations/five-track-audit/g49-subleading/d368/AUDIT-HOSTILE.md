# Independent audit of the moving infrared continuum counterfamily

31 December 2026 · OpenAI native agent. Audited [HOSTILE](HOSTILE.md) against [D363 FORWARD](../d363/FORWARD.md), [D363 ESCAPE](../d363/ESCAPE.md) and the SWY v1 (3.15)–(3.16) normalization. **Pass as a signed-measure counterfamily; not a physical amplitude or a claim of a newly computed string threshold.** The positivity reserve must be available in each conditional axion distribution, not merely its neutral average. An independently derived transform below strengthens the moving-scale test.

## 1. Normalization, energy and local limit

D363 FORWARD (1) reads

    R(y) = (2 M_pl⁴/π) exp(2πy) ∫ v⁻² exp(−2πix) dμ_y(x,v),

with the common infrared cutoff after Fourier projection. Put q=(α′v)², α′²=y/M_pl⁴, as in ESCAPE. Then v⁻²=y/(M_pl⁴ q), giving exactly

    dτ_y(q) = (2y/π) exp(2πy) ∫ exp(−2πix) dμ_y(x,q),
    R(y)=∫ q⁻¹ dτ_y(q).

The normalized second moment is the total probability, with uniform x marginal, so ∫dτ_y=0. HOSTILE's dΔτ_y=A_y f(q/s_y)dq has total mass A_y s_y∫f; its inverse-q moment has no factor s_y. Thus a density tending to zero in total variation can still change the local coefficient by A_y=c/√y. This does not change the leading benchmark, and does not predict a nonzero physical half-order.

## 2. Independent transform and exact scale test

For f(u)=u^N e^(−u) L_M^(N)(u)/Γ(N), the moments can be derived directly by expanding the associated Laguerre polynomial. Integrating the coefficients using the terminating Chu–Vandermonde sum gives

    ∫₀∞ u^k f(u) du
      = Γ(N+k+1)/Γ(N) · (−k)_M/M!  (k≥−1).

Here (b)_M=b(b+1)…(b+M−1). In particular k=−1 gives one and k=0,…,M−1 gives zero. The integral converges absolutely even at k=−1 for N≥1. Thus there is no formal regularisation of the local inverse moment.

For t>0 integrate Rodrigues' expression by parts M times against 1/(u+t). Every surface term vanishes and there is an exact positive integral *despite* the original signed f:

    H(t)=∫₀∞ f(u)/(u+t) du
        = Γ(N)⁻¹ ∫₀∞ u^(N+M) e^(−u)/(u+t)^(M+1) du.           (A)

By dominated convergence H(0)=1. H(t) strictly decreases to zero. In particular

    0 < H(t) ≤ Γ(N+M+1)/(Γ(N)t^(M+1)),
    lim_(t→∞) t^(M+1) H(t)=Γ(N+M+1)/Γ(N).

The exact perturbation transform is ΔS_y(a)=A_y H(a/s_y). This independently verifies HOSTILE's fixed-positive-a suppression, including the M+1 power, without numerical cancellation of low moments. Conversely at a=t₀s_y with fixed 0<t₀<∞, the perturbation is **exactly** A_y H(t₀): a fixed positive fraction of the local half-order is visible. At a=o(s_y) the entire half-order is recovered. Therefore the counterfamily represents a sharp moving infrared scale, not merely a formal noncommutation. The archived exact and numerical checks test (A) for three separate N,M choices and multiple t.

The sign of ΔS at positive a is the sign of c by (A), even while the perturbation signed density has zero integrated mass. There is no conflict with positivity of μ_y because the first harmonic need not be positive. If M=0 the protected mass would not be zero; the M≥1 hypothesis matters.

## 3. Positivity, threshold degree and feedback

Undoing the normalization multiplies by π exp(−2πy)/(2y). Adding 2 cos(2πx) times that density has exactly the intended first harmonic and zero neutral average. Its mass at each x is zero. The comparison holds provided the baseline conditional density at every x has unused reserve β_y exp(−q) (or a common wider exponential). A bound on the axion-averaged density alone would not suffice. For s_y≤1/2, the cosine perturbation is bounded by π exp(−2πy)|A_y|K_NM exp(−q)/y, with K_NM finite. Hence a polynomially small reserve indeed ensures positivity for sufficiently large y. HOSTILE explicitly includes this condition, so there is no hidden negative conditional probability. This embeds a pair of competing **abstract** probability measures, not a pair of scattering matrices.

The physical measure density transforms by

    dμ/dq = ρ(v,0;x,y)/(π a₂ α′² v⁴),

using dv/dq=(2α′²v)⁻¹. Thus a charged extra density O_y(q^N) produces δρ=O_y(v^(4+2N))=O_y(p_ext^(8+4N)). The degree-eight charged cut and logarithm remain absent. The normalized inverse-q density near q=0 changes by an integrable function only. The neutral reserve β_y exp(−q) has a forward v-log slope 2α′² β_y, allowing the constant Einstein-frame slope with β_y∝1/y; the perturbation does not change it. The neutral weak-limit calibration is compatible with the reserve tending to zero. Pointwise threshold matching at fixed y is not a uniform threshold coefficient bound as y→∞: the q^N coefficient grows like A_y s_y^(−N), as stated.

The feedback scaling also checks dimensionally. The four-open two-particle cut interference between degree-four leading amplitude proportional to a₂ and degree-eight charge-one amplitude proportional to M_pl⁻⁸ exp(−2πy)R gives ρ₁=O(a₂M_pl⁻⁸ exp(−2πy)R v⁶). Via the preceding density formula and charge rescaling its first q slope is O(R/y), and a change c/√y changes that slope by O(c y⁻³/²). The feedback test density q exp(−q)(1−2q+q²/2) has zeroth and inverse-q moments zero, derivative one at zero. It can change that single stipulated slope without shifting R. This does not enforce all channel correlations, interference normalizations, crossed kernels or modular covariance of a physical S matrix. HOSTILE's caution is necessary, and its conclusion is appropriately limited.

## 4. Uniform estimate

For a>0, the difference kernel is a/[q(q+a)]. The bounds in HOSTILE follow by integrating q^(N−1)/(q+a) on the first interval and bounding (1+q)/q² by its value at q_* on the complement. The former is log(1+q_*/a) for N=1 and at most q_*^(N−1)/(N−1) for N>1. The resulting sufficient moving-a estimate requires that the *same physical* S_y(a(y)) has been computed uniformly there, not just at fixed positive a. Equation (A) shows explicitly why a bound at fixed a is inadequate.

No major issue found in the stated abstract counterfamily. The physical input needed to exclude it remains an actual uniformly controlled charged discontinuity or a genuine physical source calculation bridging the shrinking infrared region. No specialist validation. Run `python -B check_audit_hostile.py` for independent checks of the moment and moving transform.
