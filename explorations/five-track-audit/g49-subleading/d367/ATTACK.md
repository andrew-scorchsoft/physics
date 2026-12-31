# D367 hostile review

31 December 2026 · Claude, separate audit agent. Target: [PROOF](PROOF.md) §4b in its corrected version, then §§1–5. No specialist has checked this. Run `python3 -B check_attack.py` (3 s).

**Later note.** This review predates PROOF §4c. Its statement that vertex rules plus a charge are enough missed two things: D368's unpaired modulus, and the constant surface term in [REFEREE](REFEREE.md). Its §2 sketch is not a proof (D369).

**Verdict.** I could not build a half-order that obeys the exact Ward identity **and** the vertex rules at first order in α′. The reduced algebra holds at n=1. The claim for every odd n does not. The physical result is still conditional: nobody has shown that the string pushforward has the charge, or the vertex rules, that §4b uses.

## 1. The best counterexample: a term in F alone

Add to the action

    δS = −ε √g (F·F)²/g².                                                         (A)

It contains no integration variable, so it is invariant under any Q, Q_* or U', with any measure. It has no surface term. It changes R by 2ε√g/κ², where the leading exponent is κF²/g. It is the freedom shown by H_{1/2} in [SYMMETRY](../SYMMETRY.md).

**So supersymmetry does not give c_half=0.** It only reduces the response to C(F,g). What excludes (A) is that C is a sum of integer powers of g with polynomial coefficients in F. At fixed F the worldsheet expansion supports this: powers are g^(2h+b−2). But it is an assumption about the *scaling* region F~√g, where that expansion was not derived. PROOF should call it an input of equal weight to I2. In (4) the words "polynomial in F·F at each power of g" carry the whole result.

**Status: survives, with an extra hypothesis:** *integer powers of g and polynomial F for every vertex of the reduced light action, including those made by integrating out the D3 and bulk continua.*

## 2. Corrected §4b, step by step

**Off-shell pairs — needs an extra hypothesis, probably weaker than stated.** At leading order the pairs exist: [SWY](https://arxiv.org/pdf/2602.21281v1) (C.8)–(C.11), with K and L as partners of half of μ. For the corrected theory, "Q_*² is still a gauge rotation" is not automatic. Integrating out strings generically gives closure up to equations of motion, and defining ψ_*=Q_*x does not repair that.

*A possible replacement (sketch, not refereed).* Keep antifields and a constant even ghost for the one charge. Let S_ext obey the quantum master equation including that ghost, then set the ghost to one. At leading order the differential is s₀=Q+(terms lowering antifield number). On the pairs Q has a polynomial homotopy, N⁻¹K, where N counts paired fields. The rest lowers antifield number, so the perturbation series for the homotopy stops. Hence a first-order deformation obeys

    δS = s₀Ψ + c₁(F,g),

with Ψ polynomial, modulo the U(1) gauge sector. The first term, with its Jacobian, integrates to a surface term. The response is c₁, the value at D=F with every pair zero. At n=1 its weight is 2, one power of F. A rotation-invariant polynomial has none, so c₁=0. This removes the need for off-shell closure. It still needs a master equation for the reduced theory with a regular pushforward. [Losev–Lysov](https://arxiv.org/pdf/2312.13999) is the nearest worked framework we opened.

**Is Q_* available on the reduced modes? — open.** Integrating out needs an inverse on the rest. Massive strings have a gap. D3 and bulk massless modes do not. This is the first missing physical step, and [D356](../d356/RESIDUAL.md) already warned that it has no uniform version at h=0.

**Charged fields, λ or μ in the corrections (the old N_m) — survives.** This killed the induction. In the new version such terms go into ψ_* and the Jacobian. They are not dropped.

**Smearing at D_*=F — survives at n=1.** The light integral depends on ξ=D_*−F apart from polynomial factors, so a test function can be translated and F-smoothness follows. Finite parts are needed. For example, w̄w gives |ξ|⁻⁴, the Fourier transform of |W|. Could the extension at ξ=0 be ambiguous? A rotation-invariant term of order n has degree n−3 minus an even number. Contact terms ∂^{2j}δ³ have degree −3−2j. These match only for even n. **So there is no contact ambiguity at odd n**, at χ=0 or elsewhere. One charge breaks the rotations, so average over its choice first.

**Contour — wording.** On the convergent cycle F is imaginary. For real F the support lies off the contour. Do (4) at imaginary flux, then continue the polynomial C.

**Surface term — FALSE for all n, true at n=1.** With the leading top F₀=∂_h⁴(h²+s²)⁻¹/16 and measure π³h²dh/2, inserting hⁿ gives

| n | ∫d⁶χ hⁿF₀, s≠0 |
|---|---|
| 0 | 0 |
| 1 | 3π³/(16 s²) |
| 2 | 3π⁴/(8 s) |
| 3 | diverges as (15π³/4) log R² |

A surface term scales as R^(2n−6). It vanishes for n=1 and 2 only. At n=3, relative order g^(3/2), the region χ~1 enters. Delete "to all orders in α′" and "for every odd n".

**log h, h log h — survives if the charge does.** At n=1 a term h log h still falls off. If it is part of a Q_*-invariant density it changes only C, where weight 2 needs |F| or |F|log|F|. Charged strings carry no D3 momentum, so photon exchange between w bilinears at one point has no light denominator. I found no source for such a log, but that is a graph argument.

**An explicit |W| or |D| — |W| is legal, |D| is not.** w̄w=|W| is a smooth vertex, and w̄w alone gives a half-order. Q_* must supply companions. A bare |D| or |F| would need a massless singular exchange. None was found.

## 3. The D347 countermodel

Its density factor is a function of a|W₀|² supported between 1 and 2. That is order one in scaled variables, so it is *inside* the light region and not a tail. It moves the moments by (0,0,λ/3). An invariant deformation can only give a C(F,g). Reproducing the u⁴ shift needs C∋√g F⁴/g², which is example (A).

**Outcome:** excluded if Q_* and the vertex rules both hold. Not excluded by either alone.

## 4. Other attacks

**§4, truncation plus smoothness — BROKEN.** φ=|u|erf|u|+e^(−u²)/√π is smooth, and its large-u form is |u| with no other power. It is the response to r−1/(2r), and its quartic response is 5m₂/6. It hides the undissolved branch in e^(−u²). [SOURCE](SOURCE.md) and [RESPONSE](RESPONSE.md) found the same function independently. Use §4b, not §4. The leading model has a similar error function in [DHK](https://arxiv.org/pdf/hep-th/0011247) (2.53).

**D309 §3 toy — survives.** There the fourth moment is 3a². Written with the shifted charge, a change of a is a Q-exact term plus a function of F alone, again class (A). In the toy with Qζ=D−F, the deformation W→W+εx³ leaves Z independent of F and ε to 10⁻¹⁵. A non-invariant x² weight does not. Q does not protect the coefficient of F². The disk action fixes it.

**Deformed charge at order √g — survives** if S, charge and measure change together (§2). A corrected action with the old charge proves nothing.

**Noncompact χ — survives at this order** (table above).

**Mixing with integer orders — survives.** Leading vertices have weight zero, so there is no g^(−1/2) in the light region. Two n=1 vertices give order g. The region χ~1 starts at g^(3/2).

**Only |u|³ and |u| — BROKEN as an argument.** 1/|u| is also allowed by counting. A finite sum of odd powers is never smooth. An infinite one, or one with e^(−u²), can be.

**Reducible graphs — survives.** A 2+2 split over a massless line gives F²–F² at charge zero, or a loop. The pure D3 vertices are even in F. [SOURCE](SOURCE.md) §3 has the table. Constant flux must be the zero-momentum limit *after* removing the bulk cut.

**Scheme — needs a sentence.** A charged counterterm e^(2πiτ)√g D⁴F⁴ is allowed by every symmetry and is class (A). "Hard coefficient" has meaning only if the subtraction uses integer powers of g. I found no charge-one p⁸ logarithm, so changing μ between string and Einstein frame does not create one.

**I1 — survives.** A homogeneous function of s/t would need a massless pole. None is available.

## 5. The test the argument sets itself

If C is a finite polynomial, the next order is exact too. Write the relative one-loop factor as 1+j₂b²+j₄b⁴+…, with disk action 2πy(1−b²)/(1+b²). Then

    R = 1 + (j₂−1)/(2πy) + j₄/(8π²y²).

* Green–Gutperle's log η needs j₂=1, j₄=0.
* The conjecture in SOURCE §4, a factor (1+b²)², gives j₂=2, j₄=1.
* A trivial factor gives R=1−1/(2πy). Its tower 1, 4πy, 8π²y²−4πy matches the protected charge-one h₀, h₁, h₂ of [2612.27028](https://arxiv.org/pdf/2612.27028) (3.69)–(3.71) exactly. The operator map is **not** derived.

These cannot all hold. The D²RF² row of [LSWY](https://arxiv.org/pdf/1503.02077) should fix j₂ once its scalar insertion is transported. **If no j₂ reproduces the protected rows, the constant-flux functional is not the string amplitude and D367 falls.** I would do this next.

## 6. What to change

1. Restrict §4b to n=1. Drop §4 or mark it FALSE.
2. Promote "integer powers of g, polynomial F, in the scaling region" to a named input, with (A) as what it excludes.
3. Replace off-shell closure by a master-equation statement, or say it is assumed.
4. Credit SWY footnote 8, DHK and Green–Gutperle (4.28) for the leading step.
5. Report "c_half=0 if the reduced string measure has one exact charge and regular vertices". Not "vanishes".

**Open:** does integrating out the massless D3 and bulk modes at charge one leave a light action polynomial in F, w and χ at first order in α′, with one exact charge? The first data are the h term of the neutral λ⁸ density and its companion w̄w mass, in one scheme.
