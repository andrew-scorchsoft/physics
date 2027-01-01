# D391 calibration: the 1/y term of one bound D0

> **Corrected after [REVIEW-LOOP](REVIEW-LOOP.md), 1 January 2027.** The one-loop result and its 4π⁴ survive a blind recalculation. These statements below do not stand as written:
>
> - "Worldline locality alone excludes 1/√b" is **FALSE** as physics. A contact coefficient growing as √b gives 1/√b, and the bound state's size allows that by counting. Supersymmetry is what removes it, and only given K1 and one short multiplet.
> - The source map is **CONDITIONAL**, not PROVED. It needs full covariance, not only the mass shell.
> - The R² row omits a closed–closed contact, which vanishes only because h is the Kähler normal coordinate.
> - K3 is incomplete. Loops dressed by an extra photon or bulk line are not covered.
> - "Nothing fitted" holds for continuous constants only. Some choices were made with the known answers in view, so this is a consistency check.
> - At charge two this loop gives 3/2 where SWY print 1. G49 argues conditionally for 3/2.

1 January 2027 · Claude (Opus 5.6), separate agent. No specialist and no second agent has checked this. Run `python3 -B check_one_over_y.py` (about 6 s).

**Verdict: outcome (ii), with limits.** All three rows come out as exactly e^(−2πy) at fixed Einstein scale. There is no 1/y term in R², D²RF² or D⁴F⁴. One number, 1/(16π²), also gives the absolute size of all three. Nothing was fitted. This is CONDITIONAL on one short multiplet carrying the charge, and on the premises K1–K3 below. It agrees with D379's harmonic form at every order in 1/y. It does **not** prove c_half=0, because it cannot see states other than the bound multiplet.

REVERSE's n₁=3, −1, −5 and the literal constant-flux value 1+2/b were all artefacts. The source map that removes them is derived in §3.

## 1. The particle in flux

Units M₀=1, b=2πy, p₊=E+M₀.

* The 32×32 charges give {Q,Q}=p₊ for the eight broken Q, at **every** P and f. So θ=Q/p₊, and θ⁸ costs p₊⁻⁴. NUMERICAL; the same block form holds for any P.
* Shortness of the multiplet at every P means exactly

      P² + M₀² − E² = f² p₊².                                        (1)

  There is no f⁴ term and no separate f²P² term.
* The closed-string leg follows from the D(−1) action in flux at fixed Einstein metric and fixed photon potential. With iδτ/(2y)=h/(1+h), flux and axion-dilaton enter only as U=h+f²:

      2πiτ + 4πy·f²/(1+f²)  →  −b(1−U)/(1+U).    **PROVED** (algebra)

  So no contact h·f² is left over. Here f² changes with τ because the photon potential is held fixed.

## 2. The amplitude

Promote h and f to on-shell superfields on θ. The eight Q only shift θ, so (1) becomes P²+M₀²−E² = p₊²U(x,θ). Each leg has one derivative and each θ half of one. At degree eight, four photons must therefore use exactly eight θ. Two insertions of U do this. Each gives t·p₊²U, and the θ⁸ trace gives p₊⁻⁴:

    weight = (t²/2)·p₊⁴·p₊⁻⁴·U²,   so a=2 for every row, K_(5/2−a)=K_(1/2),

    Γ₁ = e^(2πiτ)/(16π²) ∫d⁴x d⁸θ ½U²,     U = h(x,θ)+f(x,θ)².        (2)

The cross and square terms are the rows: h² (R²), hf² (D²RF²), f⁴ (D⁴F⁴). D0 charge m and winding n give e^(−nmb)/n, the divisor sum of LSWY.

**Second method, with no off-shell input.** Take the Hamiltonian supertrace over the 16 states with exact energies. Both ways of sharing the θ (4+4 and 0+8) give e^(−b)/(16π²) to numerical accuracy. The reason is a total derivative: ∫X dX g″(X)=g(0), with X=P² and g=e^(−βE). The four-momentum integral collapses to P=0. At finite constant flux the same trace is exactly e^(−bM(f)/M₀)/(16π²).

**Premises, beyond one multiplet.**

* K1. The Q act linearly on photons and by a shift on the particle (the usual undeformed kinematical charges). I did not derive this from string vertices.
* K2. f=2πα′F with F the linear field strength. F→F+cF³ is not a local change of the potential. The tree that would mimic it carries (k²)²/k² and vanishes ([SOURCE](../d367/SOURCE.md) §3).
* K3. The soft limit inside the loop is regular. Form factors in α′P·k only raise the degree. Charge-one massless cuts start above degree eight, by SOURCE's counting.

## 3. The source map, photon contacts included

I confirm the referee's finding ([REVIEW-COUNT](REVIEW-COUNT.md) §2). The literal trace, with weight p₊⁻⁴ put in at one time, has quartic row 1+2/b+…, for powers −4, 0 and 4.

It is not the photon amplitude. Equation (1) is quadratic in E=i∂_t, and p₊ contains ∂_t. Photons at the same worldline time therefore have contact terms. Keeping them replaces

    p₊⁻⁴ e^(−βE)  →  β∫_E^∞ dE′ p₊(E′)⁻⁴ e^(−βE′) = Σ_j β^(−j) (∂_E^j p₊⁻⁴) e^(−βE).

The first correction is −4/(2b)=−2/b. The quartic row is then 1+0/b+0/b². **PROVED** given (1). The map has only integer powers of 1/b. So the referee's 1/b clash with D379 disappears, within K1–K3.

SOURCE §4's trial values, 1−1/b and 1+1/b+1/(2b²), are also superseded.

## 4. Calibration

| Row | Instanton / classical term, from (2) | Known | 1/b term |
|---|---|---|---|
| R² (τ,τ̄ part) | (π/4)(α′²/y) p∥²q² | same | 0, matches |
| D²RF² (τ̄FF part) | (π/4)(α′²/y) s² | same | 0, matches |
| D⁴F⁴ | (π/4)(α′²/y)(s²+t²+u²) = 4π⁴K(…) | SWY (3.16), same | 0, **prediction** |

The known R² and D²RF² values use ζ(2)y→πe^(2πiτ) from [LSWY](https://arxiv.org/pdf/1503.02077) (3.11). The trees are [Hashimoto–Klebanov](https://arxiv.org/pdf/hep-th/9604065) (26) and [Basu](https://arxiv.org/pdf/0808.2060) (1), (6). LSWY prints the R² disk term as 2ζ(3)τ₂. Basu (52) has 2ζ(2)τ₂, which Z₁ needs, so I read that as a misprint. Phases were not tracked.

The dual circle drops out at fixed b. No extra decompactification Jacobian appears.

**How many tests?** No constant was fixed from row 0. Suppose the picture were wrong by a goldstino power p₊^s, a kinetic term ξf²P², a closed-open contact κhf², or a contact c₄f⁴. The 1/b terms would be

    R²: s/2      D²RF²: s/2+ξ+κ/2      D⁴F⁴: s/2+2ξ+c₄.

* Rows 0 and 1 give two size checks and two 1/b checks. The sizes also test SOURCE's factor (4M)⁻⁴·2⁴, which had been corrected after a mismatch.
* The D⁴F⁴ size is a third size check.
* The zero 1/y term in D⁴F⁴ rests on c₄=0. That comes from (1) and K2. No known amplitude tests it. If the flux *angle* were the photon field, c₄ would not vanish.

LSWY's exactness itself assumes soft scalar = τ-derivative, plus SL(2,Z). So these are not tests independent of D379's background premise.

## 5. Can a contact carry 1/√b?

**No, for the bound multiplet.**

* Shortness at all P fixes c₄(E,P)=0 to all orders in g_A. K1 then removes its superpartners. A polarisation term −f⁴/ω from the light D0–D4 states would change the BPS mass, so it cancels.
* Drop shortness and keep only worldline locality and covariance. A contact is then analytic in E and P² at threshold. Its Laplace transform has only integer powers of 1/b. **PROVED** (Watson's lemma). Terms odd in P vanish by rotation.
* A local coefficient may depend on g_A and α′, but not on β. Its effect is c₄(g_A)·g_B/(2π). To give √g_B it must grow as g_A^(−1/2), and so diverge as the D3 decompactifies. Only a non-uniform resummation could avoid that.

Locality alone does the parity part. Four dimensions do something stronger: they make the series stop.

**What would generate one physically?** Something non-analytic at threshold, where |P|~(E−M₀)^(1/2):

1. **D0 leaving the brane.** It moves in five more dimensions, an odd number. Its thermal phase space is b^(−5/2) relative to the bound state. A boson–fermion mismatch in that continuum gives functions like erf(f√b).
2. A change of overall weight, such as 1+c/√b in the string measure. That is not a contact.
3. An open channel with a marginal long-distance tail.

For case 1, let the spectral count be 1+y^(−1/2)(i₁w+i₂w²), w=bf². Its effects are 0 in R², i₁/2 in D²RF² and i₁+i₂/2 in D⁴F⁴. The LSWY rows force i₁=0. Then **c_half=i₂/2**, which they do not see. That is the quantity the count I(f)=1 in [REVERSE](REVERSE.md) sets to zero. A common weight (case 2) would multiply every row, so LSWY excludes it, given LSWY's own premises.

## 6. What changes

* The referee's C4 (no √g in the source map) now follows from K1–K3 for the bound multiplet. c_half=0 then rests on C0–C3: unit weight, continuation, no surface term, one multiplet.
* (2) is the same integral as the [D358](../d358/README.md) M5 bubble, which already gave 4π⁴ and e^(−b) formally. New here: its constant numerator is derived from the D0's charges, which [D0-DUAL](../d358/D0-DUAL.md) §6 lacked. The constant-flux part of D358's feared contact with two massive and four photon legs is zero.
* This does not control loops with further charge-one states, which is where i₂ lives.
* If 𝓦 depends on h and f² only through U, D⁴F⁴ follows from the two LSWY rows with no trace: row 2 = row 1²/row 0. This is a compact way to state what has to be shown.

**Strongest objection.** K1 and "one multiplet" carry everything. At the IIB point the dual circle is shorter than the string length. The exact e^(−b) may say only that a protected multiplet gives a protected-looking answer. Rows 0 and 1 cannot tell this from the truth at order f⁴.

**Best next calculation.** Compute i₂: the f⁴ term of the boson–fermion spectral mismatch of the undissolved D0, including the first α′ corrections in the light region |χ|~y^(−1/4). The i₁ term must vanish, which is a check built in.

Opened: LSWY §§2–3; SWY §§3, 5; Hashimoto–Klebanov; Garousi–Myers (11); Basu §2, (52). No prior-art search was made, so no priority is claimed.
