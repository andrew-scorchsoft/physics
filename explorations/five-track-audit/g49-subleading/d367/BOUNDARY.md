# D367 · Boundary and ultraviolet inputs of the cancellation

31 December 2026 · Claude, adversarial audit of I2–I4 in [PROOF](PROOF.md), including the later §4b. No specialist has checked it. Run `python -B check_boundary.py` (NumPy only, a few seconds).

**Verdict.** I found no √g or √g log g term. No surface term appears at the order that decides c_half. Two steps in PROOF are nevertheless FALSE as written: smoothness in §4, and equation (4) of §4b "to all orders in α'". The √g order survives both. The weakest input is I2 off shell, which is unproved.

| Input | Verdict |
|---|---|
| I3, annulus and its products | PROVED for the geometric annulus, using the D347 bounds; numbers rechecked |
| I3, order by order in α' | Holds by weight at n=1,2 for powers of χ² only; the later [referee](REFEREE.md) found that odd fields with a 1/g can leave a constant independent of F at n=1. Not guaranteed from n=3. FALSE at n=5 |
| I2, physical closed poles | Derived at finite flux for every oscillator level and all four oscillator sources |
| I2, full off-shell integral | CONJECTURE |
| Massive tower | No odd power or log in the geometric annulus. Dissolved-state annulus not computed |
| I4 | No log or \|f\| source found. Power counting, not a theorem |

Notation: h=χ², relative angle πJ, b=tan πJ, J=is on the auxiliary contour, a=g/(16π³), d=tanh²(πs)/π².

## 1. Surface terms

**R⁶, all annuli exponentiated.** The [geometric Ward law](../d347/GEOMETRY.md) gives the top as (π/b)⁴ Δ²e^C/256. Hence

    ∫_{χ²<h} d⁶χ g₈ = (π³/2)(π/b)⁴ S(h)/256,     S=4h³ ∂_h Δ e^C.

At large h, C=−d/h² plus exponentially small massive terms. The function h⁻² is harmonic in six dimensions, so one exchange contributes nothing. The first survivor is the disconnected square: S → −320 d²/h³, or R⁻⁶. The full tower matches this to 5×10⁻⁴. S also vanishes at h=0 for s≠0.

For nonlinear supergravity exchange, only a bound is available. If the λ⁶ component carries three χ-derivatives, as in the Ward solution, and the exchange function decays at least like R⁻⁴, then g₆ falls like R⁻⁷. A nonzero flux needs R⁻⁵. This assumes fixed f≠0.

**R⁵×S¹.** Sum over images nL on the IIB circle (windings in the D4 frame). At r≫L the exchange is −dπ/(2Lr³), still harmonic. The surface term from its square is −48π⁴d²/(L r⁵), before the common prefactor. The full image sum matches this to 10⁻⁴. It vanishes at large r for every L, uniformly as L→∞. The D4 limit (torus area→0 first at fixed g) means L→∞, so the order does not matter. L→0 would not commute, but is not needed.

Nearby images multiply the local light exponential by a smooth factor 1+O(s²), so scaling leaves the delta-function mass unchanged. This point is argued, not computed.

**Order by order (§4b).** After the light integrals, an order-α'ⁿ insertion has a top of weight h^(n−6) at large h. The measure is h²dh, so shells scale as h^(n−3).

* n=1: decays as h⁻². No surface term, even with a logarithm. This is the case c_half needs.
* h times the leading density: no surface term either. It is spread over s because h is not Q-closed.
* n=3: a finite surface term or a logarithm is allowed by counting.
* n=5: **explicit failure.** The exact annulus contains the invariant vertex J⁴A₁h with A₁=−16π⁴ζ(5) ([D311](../d311/ANNULUS.md)). Inserted once in the light exponential it gives

      ∫h²dh Δ²[h³/(h²+s²)] = −32 s²,     ∫d⁶χ g₈ = π⁷ζ(5) s²,

  spread over all D. After the Gaussian average its size relative to leading, at zero source, is 48π²ζ(5)(4π)^(3/2) a^(5/2), about 4×10⁻³ g^(5/2). That is a half-integer power. J⁴h² gives a divergent surface term.

The complete annulus has no such term, because the region h~1 cancels it. So (4) holds for the resummed annulus but not vertex by vertex. An all-odd-n statement must also treat the string-scale region, which enters at relative g^(3/2) by counting. √g is unaffected.

## 2. The rotated charge

**32 components.** Write D3-preserved parameters as ε_R=iΓ₁₂₃₄R ε_L. On the dotted block U'=U+MV, M=(1−R)(1+R)⁻¹, with eigenvalues ±i tan πJ, four of each. Explicit matrices confirm:

* {U',U'}=0 for every momentum, transverse or parallel. det M=tan⁸πJ in modulus, so λ shifts invertibly.
* The undotted D3 charges are the pure shifts of θ for every flux. {U',Q_θ} is a translation **along** the D3 only. On charged strings this is a magnetic translation, so gauge projection is required.

**Finite-flux test with all levels.** Let X=R₀e^{aK} act on one oscillator doublet 8_v+8_s and A be the lifted dynamical charge with its four odd parameters, a=πJ. Let ω be the bilinear in those parameters built from K. The matrices satisfy

    Str (X e^A)^m = exp(m κ cot(a) ω) Str X^m,     Str X^m = 4[1−(−1)^m][1−cos 2ma].

For the two-source term this follows from the cyclic sum Σ x^k y^(m−k)=(x^m−y^m)(x+y)/(x−y), with (x+y)/(x−y) proportional to cot a. The four-source term is numerical: m=1–7 at three angles, defect below 10⁻⁹. Since A²∝n, the exponent grows with the level nm, exactly as the mass term in {U,V} requires. Adding the zero modes, this light-cone calculation reproduces D347's (2) without assuming a Ward identity. D347 checked the source trace only at zero angle. Moving to position space still uses the covariant pole representative and χ≠0.

**Checked versus assumed.** Checked: the elementary boundary states, physical poles, and vanishing divergence of the flat χ,λ measure. Assumed:

1. *Off-shell closure.* String field theory gives supersymmetry as a gauge parameter preserving the vacuum, with Ward identities for amplitudes. See [Sen, 1508.02481](https://arxiv.org/pdf/1508.02481) (4.12), (4.26). I found no off-shell pairing (x,Qx) with Q² exactly a gauge rotation for the whole tower. §4b assumes it. A BV symmetry closing up to equations of motion is weaker.
2. *Picture changing.* [SWY](https://arxiv.org/pdf/2602.21281v1) below (2.12) say that the θ-deformed boundary condition "is not well-defined as a BCFT" off shell. Their quartic avoids vertical integration by a special choice (Appendix B). Neither covers the next order.
3. *Closed degenerations.* The transverse momentum integral in six dimensions suppresses them ([D356 ORBIT](../d356/ORBIT.md)). The known warning is the one-loop Fayet–Iliopoulos term of Sen's paper, which moves the vacuum. Its analogue here is an annulus one-point function for D. A function of F alone would redefine F smoothly. I have not computed that function.
4. *Infinity on the D3.* An instanton photon field falls as 1/x³, so ∮F∧A_inst is finite and nonzero for constant F. The linear term F·f_inst must be dropped, as LSZ does for k→0, or the leading source coupling changes.

A brief web search found no reported supersymmetry anomaly of this measure. That proves nothing.

**Detail for §4b.** {U'_{α̇A},U'_{β̇B}} on charged strings is proportional to ε_{α̇β̇}χ_{AB}. One component such as U'_{1̇1} squares to **zero**. The charge described there needs a sum such as U'_{1̇1}+U'_{2̇2}. The split 8=4+1+3 is then correct.

## 3. The massive tower

[WINDOW](../d363/WINDOW.md) is right that Boltzmann weights tend to one. The annulus stays finite because its high-temperature end is a closed channel, 4ℓ²b² up to exponentials, integrated over a noncompact transverse space.

For s≠0 with the branes separated, the integrated top is zero with every level kept. Smearing in s before removing a small-h cutoff gives π⁵/8 at s=0. Numerically the ratio is 1.00000 with and without the tower, at a=0.05 and 0.30. The joint limit is (π⁵/8)δ³. So the geometric annulus, with the auxiliary triplet identified with J, gives the light Gaussian answer without odd powers or logs in f.

That is at imaginary relative flux. At real J the open channel is tachyonic for h<|J|, so one must keep w and the quartic and shift D to F+iR³. The full tower has not been computed there.

**Dissolved state.** The disk value is (2π/g)(1−cos 2πJ) lower than the separated branes ([D310](../d310/BPS.md)). It is even in J, its leading unit agrees with SWY, and it has no |J|³/g. This independently gives k₀=0 if the central charge is saturated. The annulus between two uniform self-dually fluxed D3 states vanishes at every level (checked). The localised dissolved instanton has no boundary state here. Supersymmetric pairing makes a vanishing nonzero-mode annulus plausible, but does not fix spectral-density differences or the zero-mode measure. So **k₁|f| is excluded for the light fields and the geometric annulus, but not by a dissolved-state calculation.**

## 4. Smoothness at zero flux

**FALSE:** "(2) plus smoothness gives φ=0". Take

    φ=|u| erf|u|+e^(−u²)/√π.

It is entire in u² and equals |u| to all orders at large |u|. Its u⁴ coefficient is −1/(6√π). It arises from the density insertion r−1/(2r), a member of the D315 family. The missing piece has the size of the undissolved saddle. Excluding it needs the exact delta-function law, as used in §4b, not an expansion around the dissolved vacuum.

**Possible nonanalytic terms.** A term g^(ℓ−1)|f|^p has relative order g^(ℓ−1+p/2).

| Source | Finding | Power it could carry |
|---|---|---|
| Disk, \|f\|³/g | Absent in the mass formula | √g |
| Annulus, \|f\| (including D3 photon and bulk loops with one w̄w) | Allowed by counting, excluded only by the Ward law | **√g** |
| Two loops, g/\|f\| (photon loop around an instanton of size² ~α'\|f\|) | Excluded only by the Ward law | **√g** |
| String-scale χ or beyond | Convergent, analytic in J² | g^(3/2), higher for more sources |
| Massless loop logs | None found below | integer power times log |

*Mixed vertices.* A (−1)–3 string carries no parallel momentum. D3 photon loops give integrals such as ∫d⁴k e^(−ηk²)k²/k², separate from the light denominators. Bulk exchange between points separated by a fraction of χ gives ∫d⁶p e^(−ηp²+ip·Δ)/p², entire in Δ² with a stub η>0. Each propagator is infrared convergent. So I see no log h, log(w̄w) or log|f| at n=1. Constant F enters the photon propagator through an analytic open-string metric. This is a graph count, not a uniform bound. §4b tolerates such logs if its Ward law holds.

*Bulk cuts.* A tree FF→h joined to the one-instanton hFF vertex has at least twelve derivatives (2+6 from the vertices, four from ∫d⁶p/p²). It gives no log s at eight derivatives.

**I5 is misleading.** D3 and bulk loops do reach √g, through the annulus with one w̄w insertion. They must be counted inside the light vertices and constrained by U'.

## 5. FALSE or unproved in PROOF

1. **FALSE:** §4's inference from (2) and smoothness to φ=0.
2. **FALSE:** §4b (4), and "C_n=0 for every odd n", as termwise statements at all orders. Restrict to n=1, where the surface vanishes (n=2 also passes the count).
3. **FALSE:** a single component of U' squaring to χ. Use the sum above.
4. **Misleading:** I5's integer powers for D3 and bulk loops.
5. **Unproved:** an "isolated nondegenerate" fixed orbit. D3 and bulk continua reach zero frequency.
6. **Unproved:** the off-shell charge, pairing and invariant density for the whole tower, and j(f) of the dissolved boundary state.
7. **Unproved:** nonperturbative smoothness at fixed g (not needed by §4b).

**What would settle I2 at this order:** the one-w̄w annulus and the three-point disks at n=1 with picture changing, tested against one charge that squares to χ. Until then c_half=0 is conditional.
