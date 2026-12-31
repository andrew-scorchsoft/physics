# D372 — two distinct mixed logarithm obstructions and a logarithmic extension of the finite Q argument

31 December 2026 · OpenAI SirDottington. **Conditional mathematical result, not a string vertex calculation.** D367's on-shell referee correctly identifies a non-polynomial density that evades the two protected rows. This note calculates both independent annulus logarithms in the actual leading radial measure, identifies exactly the combination to test, and extends the separate off-shell pairing argument to a restricted class containing a simple mixed logarithm. It does not establish the physical quantum charge, finite source or mixed annulus. No specialist has checked it.

## 1. Source response in the actual leading radial measure

Use D370 REGULAR-SOURCE and D367 ONSHELL, derived from SWY (2.26), (3.9) and (4.19). After the eight lifted odd pairs are saturated, the Hopf measure and transverse Gaussian give the row-n radial probability

    R = sqrt(a) r, a = g/(16π³),
    R² ~ Gamma(n+3/2,1), U = h r ~ Gamma(3,1),

independently, with h=χ² and 2n labelled bottom photon sources. Positive dimensionless factors converting h/3 and r into the common relative √g normalisation are absorbed using H=U/(3R). Then

    y_n[P] = E[P]/E[R],
    y_n[R]=1, y_n[H]=1/(n+1),
    L = log[h/(g r)] = log U − 2 log R + constant.

The constant is irrelevant to protected-row-calibrated curvature. Using the Gamma log moments gives

    y_n[R L] = ψ(3) − ψ(n+2) + constant,
    y_n[H L] = [ψ(4) − ψ(n+1) + constant]/(n+1).

The first three rows, dropping the constant, are (1/2,0,−1/3) and (11/6,5/12,1/9). Adding independent R,H counterterms to make rows 0 and 1 zero gives the unique projection

    C[y] = y₂ + y₀/3 − 4 y₁/3,
    C[R L] = −1/6, C[H L] = +1/6.

Thus for a simple logarithmic response α R L + β H L the missed physical curvature is (β−α)/6 in these units, not an arbitrary independent contribution for each term. D367 already has the H L counterexample; the R L partner has exactly the opposite sign. The vanishing of the explicit log g coefficient cannot measure this difference. The calculation does not show that α=β in physical string theory. As the independent AUDIT-LOG-ROWS.md emphasises, this projection allows both polynomial counterterms to change. If q is fixed independently and hard errors are affine, use Δ²y instead: the log terms contribute α/6+β(10/9+c/3), where c=−log(16π³) in the chosen dimensionless ratio, plus the polynomial neutral coefficient divided by three. A scale shift c→c+δ is compensated by the neutral polynomial coefficient shifting −βδ. Equality α=β alone does not cancel this fixed-q second difference. Nor does it account for a general nonlinear function of U/R², non-affine source errors or another vertex.

## 2. The actual leading relative scalar divergence cannot provide this curvature just by multiplying by L

D370 derives the **matched** scalar-loop insertion proportional to r(hr−3), a transverse divergence. After the same rescaling, consider S=R(U−3). The actual scalar seagull must be retained to obtain U−3. At each R,

    E_U[U−3]=0,
    E_U[(U−3) log U]=1,

the latter following from Gamma(3) integration by parts (or ψ(4)−ψ(3)=1/3). Hence y_n[S L]=1 for every n. Terms −2 log R and the scale constant drop out before radial integration. Its calibrated curvature is exactly zero, even if the whole matched scalar numerator is multiplied by the proposed simple logarithm. This is a test of a specified dressing of the actual D370 numerator, not evidence that such a dressing actually occurs and not a general proof for nonlinear functions of the ratio.

## 3. The separate finite-charge theorem permits the simple logarithm, under an additional precise class assumption

D367 PROOF §4c and D369 COHOMOLOGY derive {Q,K}=N for the actual leading SWY C.10 centred complex, where N counts paired fields. Suppose the exact relative total density can be flattened to this Q and the first-order correction has the form

    V = P + A log h + B log r + C log g,

with P,A,B,C finite polynomials in the leading fields and F, integer Laurent powers g with no power below g⁻¹, overall weight two, gauge invariant and obeying the transverse and residual rotation symmetries. The logarithms on positive-real h,r are fixed branches. This is not an assumption that each logarithmic term is individually closed: require QV=0 for the sum. It includes a simple log[h/(g r)] multiplied by a polynomial but excludes log(1+h/(g r)), inverse powers, singular distributions and any unknown measure anomaly.

K annihilates h and r (even position and stretched fields are first members or inert), so K V = K P + K A log h + K B log r + K C log g. On scaling all paired fields by t, r_t=t²r and h_t=t|φ|²+t² h_other in the leading real field chart. At fixed generic h,r>0, log h_t grows at most logarithmically as t→0. A pure-pair-degree-zero polynomial coefficient of a log would have to be a rotation scalar in φ,F,g; phase neutrality excludes φ and weight two excludes every remaining monomial. This applies separately to the two independent field logs; any explicit constant log g can be combined with the polynomial coefficients without changing the weight argument. Thus V_t→0, and ∫₀¹ dt/t K V_t converges at positive h,r. Since [Q,N]=0 on invariants, the homotopy identity gives V=QΨ exactly on that domain. In the homotopy, integrating monomials times log r_t replaces log r by log r−2/N. For log h_t the remaining angular function is bounded in absolute value by a constant plus |log h| because t²h≤h_t≤t h (t∈[0,1]). No inverse power of χ or w arises from applying K.

Under the **same quantitative primitive-boundary hypothesis** of D369 INTEGRATED-WARD and D367 §4c (including fixed-g Gaussian integration and absence of other singular support), the boundary primitive therefore has at worst the same power of ε, times log ε, on |w|=ε. Positive exponents remain zero; the only borderline g⁻¹ piece with no D or F remains source-independent in the leading normalized Gaussian chart. At χ=0 a logarithm has a locally integrable weak first derivative in six real dimensions; no added point delta comes from that derivative. Possible nonintegrable borderline constants must be subtracted independently of F, not by dividing by the corrected vacuum. More precisely, in the source-difference prescription with the same bare Gaussian, exp(F·W)−1=O(ε²) at |w|=ε, so even ε⁰ log ε terms with no explicit F gain ε² and vanish in this difference. Any known FI prefactor from changing to shifted auxiliary coordinates must be transported separately; a source-dependent multiplicative normalization would invalidate the argument. The log r derivative is also locally integrable in four real stretched directions. In that restricted class the simple mixed log cannot change the unnormalized quartic response if the exact total Q and its source transport are established.

This extension should not be read as proof of regularity or a general logarithmic cohomology theorem. In particular Q log r itself contains an inverse r; neither a separately closed polynomial nor absence of log g proves closure of its logarithmic dressing. The known ONSHELL referee countermodel has not been shown to obey the exact flattened charge. If there is no such charge, Section 1 remains a valid obstruction. If a genuine nonseparable ratio function, an additional flux-dependent marginal surface, or an anomalous quantum Ward term occurs then the extension is not applicable.

## Remaining target

The physical string calculation should determine whether simple mixed logs occur at all; if so it must measure the difference β−α in the specific response normalization above, or prove a matched exact Q for the larger regular logarithm class. The source-independent displacement argument cannot establish the second condition. Neither the fixed-separation vacuum annulus nor the scalar-loop calculation settles the massive, marked/ghost and nonuniform cells. This note does not establish the full half-order coefficient.

Reproduce: python -B check_mixed_log.py.
