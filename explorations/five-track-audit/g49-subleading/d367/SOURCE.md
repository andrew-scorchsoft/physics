# Audit of the source: PROOF §§1, 5, input I1 and the D4 frame

31 December 2026, Claude Opus 5.6, same-session audit agent. No specialist check. Sources opened: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) §§2–5, App. A; [LSWY 1503.02077](https://arxiv.org/pdf/1503.02077) §§3–4 in part. Run `python -B check_source.py`. b=2πτ₂=2π/g; f=2πα′F₁₂=2πα′F₃₄.

**Verdict.** Section 1 survives after one repair. Section 5 is right in substance and needs a precise statement (§4). The step "(2) leaves only |u|³ and |u|" in PROOF §4 is **FALSE** as written. The leading 4π⁴ can be rederived without SWY's measure.

## 1. Four photons see constant flux — holds, one repair

* **The slice.** "The density at (0,0) is annihilated by Q̄" is not exact in general. Q̄ may move the slice (x,θ)=0 by amounts depending on the internal modes, so Q̄P=q·X+P_μX^μ. This is harmless: δ⁴(P)δ⁸(q) kills both terms. Only the linear Ward identity of the integrated S-matrix is needed. Off-shell legs, nonlinear D3 supersymmetry and closure of field variations do not enter.
* **Kernel.** Q̄=Σλ̃_i∂/∂η_i, 16 η's, generic complex momenta. The kernel factorises over A with dimension 4⁴=2⁸, spanned by functions of q. Checked by rank in the full one-flavour algebra and in the 16-η algebra to degree three. δ⁸(q) removes all but the constant. **PROVED**, elementary.
* **𝓕 is well defined.** A constant dotted F is invariant under P (up to gauge) and under undotted Q. So (x,θ) are exact zero modes at every order in F and 𝓕(F) does not depend on the slice. PROOF should say this; it is what makes "constant flux" legitimate.
* **Components.** The Bose-symmetric rotation singlet in four triplets is unique, X=[12]²[34]²+[13]²[24]²+[14]²[23]². δ⁸(q)X/4 gives K(s²+t²+u²) for all six ++−− photon choices, zero for the other helicities, and (s²+t²+u²)²/8 for four identical scalars, as TRANSFER uses. SWY's tensor (3.14) reduces to (3.15) with its coefficient. **NUMERICAL**, random complex momenta.
* **Direction of the limit.** An extra homogeneous function of s/t would escape constant flux. It needs a massless pole. For purely dotted F the DBI quartic term (F₊)²(F₋)²/(8T₃) induces no field, there is no cubic, and the bulk line is integrated over six momenta. None appears.
* **Which variable is F.** 𝓕 must be differentiated in the linear field strength, not the angle θ=2arctan f. A constant shift F→F+cF³ is not a gauge-invariant local change of A.

## 2. The leading coefficient, twice

*Gaussian.* SWY (3.7), (2.24), (A.35) give exp(κF^cF^c) with κ=32π⁴α′². Independently, b(1−cos 2arctan f)=2bf²+… from the BPS energy with the DBI kinetic term gives the same κ exactly.

*SWY measure.* (2.26) after λ, μ, χ and w gives N₀=16π⁻⁴α′⁻²τ₂⁻². The ratio (3.8)/(3.7) is s⁴∏_A(θ^Aλ) with |s⁴|=α′/64. Then N₀s⁸κ²/2 polarised is 4π⁴α′⁴τ₂⁻²K(s²+t²+u²). The prefactor 2⁻⁶ printed in SWY (3.4) is inconsistent with (2.26) and (3.9). It should be 2⁻². The final (3.16) is unaffected.

*Without SWY's measure.* One D0–D4 bound multiplet of mass M, Mβ=b. Its free centre gives (M/2πβ)². Its eight broken charges obey {Q,Q}=2(H+Z)=4M, so eight goldstinos give (4M)⁻⁴ (the 16-state trace of eight normalised Clifford elements is ±1). On static photons {Q,Q̄}=2p·σ, so s⁸=2⁴. Therefore

    (M/2πβ)² (4M)⁻⁴ · 2⁴ · δ⁸(q) · [κ²(F·F)²/2] e^(−b)  =  4π⁴ α′⁴ τ₂⁻² K (s²+t²+u²) e^(−b).

Inputs: one bound state, the BPS mass, T₃, supersymmetry. Not used: any annulus normalisation. The two calculations share only the DBI normalisation and T-duality. The phase was not tracked. My first draft had 2M here; I corrected it to 4M from the algebra after seeing a factor-16 mismatch, so a blind repeat would be worthwhile.

## 3. Reducible graphs

Power counting in Einstein frame with analytic regularisation. A charge-one vertex with n dotted photons has degree at least 4+n.

| Graph with one charge-one vertex | Degree | Effect at degree eight |
|---|---|---|
| n=4 contact | 8 | the answer |
| n=2 on one external leg of DBI F⁴ | 8 | the vertex carries (k²)², zero on shell for any τ₂ dependence; no residue change |
| n=2 inside a D3 loop | ≥10 | none |
| Row n=1 (D²RF²) joined to an F² disk by a bulk line | 6+2+4=12 | none |
| Row n=0 (R²) joined to two F² disks | 4+2(2+4)=16 | none |
| F² disk to F² disk | 2+2+4=8 | charge zero: the classical logarithm |

So an uncancelled half-order in the n=0 or n=1 light integral cannot enter the degree-eight photon coefficient. This is by momentum degree, **not** by powers of g. No charge-one logarithm of the cutoff arises either. The mixed Einstein-frame count is an EFT argument, not a string field theory proof.

**I5 as worded is FALSE.** Contributions "outside the light sector" do give separate half-orders: the D3-boundary annulus with a mixed pair (∝w̄w), the D(−1)–D3 closed exchange linear in χ² or w̄w, tree photon exchange between disks. At fixed flux each is √g relative when χ², w̄w ~ √g. They belong to 𝓕(F), so they must be covered by I2 and I3. Replace I5 by the table.

## 4. The D4 frame

At (x,θ) the source X^{AB} acts as an effective flux,

    F_{α̇β̇}(x,θ) = θ^α_A θ^β_B ∂_{αα̇}∂_{ββ̇} X^{AB} + … .

Four insertions therefore use exactly eight θ's and multiply the quartic term of 𝓕. The four U_i do not commute with Q because each is a θ² component. Setting

    e^(−b)𝓕(F) = Str_{Q=1,F} e^(−b(h−h_{D4,F})) / Z₀(F),  centre volume and eight goldstinos stripped,

the D4 with flux keeps 16 supercharges, 8 of them unbroken on the dissolved D0. Its bound state has h=cosθ=(1−f²)/(1+f²). Matching to the decompactified D3 needs β→0 at fixed b. The circle is shorter than the string length, so string states never decouple. Only supersymmetric cancellation can remove them.

* **Leading P(e).** The centre continuum in four dimensions gives density ∝e; two powers of b from (2bf²)²/2 differentiate it twice. P=1. The unit step is centre-of-mass phase space, not a new threshold.
* **Exact energy alone.** The f⁴ coefficient 2b²−2b gives R=1−1/b, P=1−e. At fixed angle one would wrongly find 1−1/(3b). No √e arises, because the energy is even and the count is constant.
* **CONJECTURE, integer order only.** With flux, {Q,Q}=2A(1+cosθ) and kinetic mass A/(1+f²) suggest a prefactor (1+f²)², hence R=1+1/b+1/(2b²) if nothing else contributes. It has not been tested on the protected rows. It is even in f.
* **Where a √e could come from.** At f≠0 the undissolved D0 has a continuum from e=0, *above* the bound state by 2f²+…. At f→0 the two meet. If boson and fermion densities in that continuum differ, their contribution relative to the bound state is e^(−2bf²) times a power.

"A square root is precisely an odd power of |D|" is only a heuristic for the light w integral, where e scales as D².

## 5. The gap in PROOF §4

Equation (2) is an expansion at fixed f. It is blind to relative terms e^(−κu²). Write φ in the six-term grading, y_n=Y+p₂n+L/(n+1). With μ the scaled |u|, φ is smooth and at large μ

    φ = p₂μ³+(Y+p₂)μ+(Y/2−p₂/4+L)/μ+O(e^(−μ²)).

(Y,p₂,L)=(1/2,1,0) is smooth, has no 1/|u| term, and has nonzero quartic y₂=5/2. So smoothness plus the absence of inverse powers does **not** give φ=0. One must also show that the undissolved branch contributes exactly nothing at relative order √g. That is I3 at next order.

**A repair with weaker input.** If the protected rows give y₀=y₁=0 (D347's reading of LSWY, with its common-scheme caveat), then Y=−L, p₂=L/2 and the inverse coefficient is 3L/8. The vanishing of one number, the 1/|f| term in the order-g correction about the dissolved vacuum, then gives L=0 and c_half=0 without any statement about e^(−κu²). This holds within the six-term grading only. It is the cleanest finite test I found.

## 6. First matrix elements that matter if cancellation fails

In 𝓕, all fully saturated in λ, μ: the disks (w̄w)³, (w̄w)w̄Fw and (w̄w)F²; the mixed annulus terms linear in w̄w and χ² (with their λ⁸ completions); the χ² slope of the neutral measure. Only the combination L matters once rows 0 and 1 are fixed: c_half=16L/(15√π). In the trace: the bound-state expectation of these operators and the boson minus fermion density of the undissolved continuum.

**Unproved in PROOF after this audit:** I2, I3 (now including the relative e^(−κu²) term), I4, and that the constant-flux string path integral equals the zero-momentum limit of the hard amplitude beyond the EFT count above.

Leaves open: is the order-g, 1/|f| coefficient about the dissolved D(−1)–D3 vacuum zero?
