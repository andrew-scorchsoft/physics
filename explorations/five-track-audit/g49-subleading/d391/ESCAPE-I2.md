# D391 · The undissolved-D0 number i₂

1 January 2027 · Claude (Opus 5.6), separate agent. No specialist and no second agent has checked this. Run `python3 -B check_escape_i2.py` (about 4 s).

**Verdict.** i₂ is not computed from the full string amplitude. It is reduced further than before.

* At relative order √g, only **one** long-distance term could carry index flux to infinity: a flux-dependent potential F²/R². The exact cylinder has no such term, and the known R² row forbids it separately.
* If the charge-one functional is a D0 trace with exact charges, i₂=0 follows **without** assuming one bound multiplet, an integer count, or unit weight (§3). This is CONDITIONAL on T1–T3.
* The step from constant flux to hard photons (REVIEW-COUNT's C4) is untouched. Given T1–T3, it *is* c_half. So c_half is still open.

## 1. Definition

Let w=bf², and let the trace density be e^(2w)[1+y^(−1/2)(i₀+i₁w+i₂w²)], from e^(−b(M(f)/M₀−1)). The half-orders of the rows are

    R²: i₀      D²RF²: i₀+i₁/2      D⁴F⁴: i₀+i₁+i₂/2.

R² fixes i₀=0, then D²RF² fixes i₁=0, and **c_half=i₂/2**. PROVED (algebra), if the closed legs carry no correction. Otherwise:

* A field-independent factor on each leg drops out.
* An operator factor 1+c√g·r does not. It gives c_half=i₂/2−4c/(3√π).

**Polynomial class.** PROVED (algebra), from D309's rows:

    i₀=2p₀/√π,   i₁=(−4p₀+8p₁+8p₂)/(3√π),   i₂=(12p₀−16p₁+48p₂)/(15√π).

With both rows clean, i₂=64p₂/(15√π). So yes: in this class i₂ is one p₂-type number, the |F|³/g term in the dissolved energy. The BPS mass has none. This restates [ONSHELL](../d367-onshell/ONSHELL.md) route B. Functions of χ²/(g w̄w) lie outside the class, and need §§2–3.

## 2. What can reach infinity

Notation: h=χ², s=D−F in angle units. With exact charges, the eight-λ density is Δ² of the body e^C ([GEOMETRY](../d347/GEOMETRY.md) (1)). A body term h^m then has flux

    S[h^m] = 16 m(m+2)(m−1) h^(m+1).

At relative √g the body can contain g^k h^(1−2k−2j) s^(2j), up to logs:

* j≥1, because the body is trivial at s=0;
* k≥0, because a pure D(−1) disk does not see χ.

**Only s²/h survives (S=32).** A Coulomb tail s²/h² gives exactly zero, and every other term decays. PROVED for this expansion. It covers functions of χ²/(g w̄w) too, if they expand this way at large χ after w is integrated out. That the top is Δ² of the body is proved for the cylinder, and CONDITIONAL for joined surfaces.

Two separate facts remove the survivor:

1. **The cylinder.** The s² term of the exact annulus is −1/h², with no s²/h and no massive piece (D347; rechecked to 10⁻⁹ with every level kept).
2. **The R² row.** An s²/h term leaves a density ∝1/|D−F|². Its rows are in the ratio 1 : 2/3 : 8/15, the same as a χ² insertion. A clean R² row forces its coefficient to zero.

A source-only term, such as ε√g(F·F)²/g², carries no flux. This section cannot see it.

**The parallel flux notes.** [ASYMPTOTIC-FLUX](ASYMPTOTIC-FLUX.md) and [REVIEW-FLUX](REVIEW-FLUX.md) bound a different current: the axion Page current at a bulk point, not the supercurrent in the relative D0–D4 coordinate. Their bounds cannot be imported. The warning does have an analogue, and it is milder here. Losing one of two decaying segments leaves a Coulomb tail, which Δ² kills. The dangerous case is two Coulomb segments in series, 1/q⁴, which gives R^(−2)=1/h. That is the survivor above.

## 3. Index argument without counting states

Keep the D3 on a transverse circle. In the D4 frame ρ=β/l_s and y=ρ/(2πg_A).

* **T1.** After stripping the eight Q, the functional is e^(−βM(f))·I. Here I is a trace whose Hamiltonian does not depend on β, and H−M(f) is the square of exact charges. A β-independent weight is allowed.
* **T2.** There is no surface flux at any β, including as β→0.
* **T3.** The D3 limit at fixed y and f exists, uniformly enough to take four f-derivatives at zero.

T1 and T2 give I=I(g_A,f). The D3 limit at fixed y has g_A=ρ/(2πy)→0, so I→I(0,f), which **does not depend on y**. A term y^(−1/2)i(w) must then have i∝√w=|f|√b, which is not smooth at f=0. Hence i₀=i₁=i₂=0. **PROVED given T1–T3.**

Any failure is measured by the flux. In this limit y∂_yI equals the surface term, with coefficients

    (S₀,S₁,S₂) = (−i₀/2, i₁/2, 3i₂/2)·y^(−1/2),   so i₂=(2/3)S₂.

This drops C3 (one multiplet) and weakens C0. Fugacities h(y) and the contact ε√g(F·F)²/g² both violate T1.

**Is a hypothesis the answer in disguise?**

* In the strict limit T1 says that a zero-momentum dilaton insertion at constant flux is classical. That is stronger than i₂=0.
* At finite radius it says something else: lengthening the circle at fixed g_A inserts g₉₉, which is H, which is {U,U}. So a dilaton Ward identity is traded for a metric one. That is a real gain, but it is not derived for the SWY string measure.
* T2 is checked only for D0 escape, through cylinders. [BOUNDARY](../d367/BOUNDARY.md) §1 finds no flux for that sector at any circle size. Photons and bulk particles are still only counted.
* T3 is not checked beyond the annulus.

## 4. The cylinder in flux, integrated

**Correction to the brief.** The potential is zero only for the duality that exerts no force. For the triplet that couples to w̄σw, the D0 binds, and the massless numerator is 16 sin²θ, already of order f². With transverse rapidity 2u, the no-force case gives 16 sinh²u(cos²θ+sinh²u). The dependence on f and velocity is analytic, with no half-power. NUMERICAL (characters).

Integrate the exponentiated annulus with the leading measure:

    ∫_(χ²<h) = (mass)·δ³(s) + K₀(h)+K₁(h)s²+K₂(h)s⁴+…

* For the light modes K₀=−40/h³, K₁=168/h⁵, K₂=−432/h⁷. With the full tower at large h they become −20/h³, 28/h⁵ and −(56π²/3)/h⁵−18/h⁷. All vanish as h→∞.
* So the annulus part of (i₀,i₁,i₂) is **(0,0,0)**. This relies on D347's bounds, and on identifying D with a geometric angle.
* A cut at fixed h leaves y^(−3/2) in R² and y^(−7/2) in D⁴F⁴. Inserted singly, the massive vertex J⁴h is also half-integer, at g^(5/2) (BOUNDARY). So "constant F gives only integer powers" is **FALSE** term by term. What holds is that the whole sum vanishes.
* **h term:** zero at s=0, exactly, by the character identity.
* **r=w̄w term:** the separated annulus cannot see it. It needs a D3–D(−1) mixed annulus with one w̄w pair, or the two-loop surface. Within the polynomial class the R² row fixes it.

## 5. The collapsed-edge mechanism

[GRAPH-SADDLES](GRAPH-SADDLES.md) and [THETA-CHARGE-ONE](THETA-CHARGE-ONE.md) find 1/√y from a one-sided face.

**The trace contains this graph.** The collapsed edge is the D0 between emitting and reabsorbing a neutral quantum, and the one-sided variable is the time between the two. The dictionary is

    y·a₀ = εM₀²/π,   so 1/√(y a₀) = √π/(M₀√ε).

Their half-order is therefore a proper-time cut ε held fixed **in units of the torus area**. With ε∼l_s² it is a power of g_A, not √g_B. With ε∼l_p² it would be g_A^(2/3).

**Test at constant flux.** I computed the bosonic exchange for a D0 linearly coupled to the field strength.

* *Static D0.* The half-line integral of ∂_T²G vanishes at every neutral length B. What is left is a total derivative in B, equal to the contact 1/(32π²ε²). There is no half-order. PROVED.
* *First recoil.* The result is 3/(20π^(5/2)ε^(5/2)), an odd power of the cut and **not zero**. An exact BPS mass requires the photino and scalar partners to cancel it. I did not check that. By power counting it is of relative order g_A, so it would vanish in the D3 limit even uncancelled.

**So the index argument does not exclude the face graph by graph.** It requires the full multiplet sum to cancel. D360's complete degree-eight cancellation, faces included, is consistent with this. The surviving formula in THETA is at degree ten, not a constant-flux response, so the index says nothing about it. There is no contradiction, and only a partial test.

## 6. Overall weight (C0)

A weight 1+c/√b multiplies every row equally. In [LSWY](https://arxiv.org/pdf/1503.02077), (3.8), (3.11) and (3.16) make the R² and D²RF² functions harmonic. The charge-one mode of any such Laplace equation has only integer powers of 1/y, so modularity is not needed for this. Hence **c=0**, CONDITIONAL on LSWY's soft-scalar premise. The two rows also kill c together with a common closed-leg factor, scalar or ∝r.

What the rows cannot exclude is a factor that first depends on flux at order f⁴: 1+εy^(−1/2)w². That is not a normalisation of the measure. It is a four-photon contact. So C0 adds nothing beyond C4 at this order.

## 7. Summary

| Statement | Label |
|---|---|
| c_half=i₂/2, with the leg formula | PROVED (algebra) |
| Only s²/h can carry flux at √g | PROVED for the stated expansion |
| Its coefficient is zero | NUMERICAL (exact cylinder); also follows from a clean R² row |
| i₂=0 from T1–T3, with no state count | CONDITIONAL |
| Annulus part of i₂ is zero | CONDITIONAL on D347's bounds and the D-angle identification |
| Overall weight 1+c/√b | excluded, CONDITIONAL on LSWY |
| Physical c_half=0 | **not shown** |

**Strongest objection.** T1 is assumed for the string functional. The contact ε√g(F·F)²/g² has no flux, leaves both protected rows clean, and passes every check in §§2, 4 and 6. Only T1, or C4 for the hard photons, removes it.

**Best next calculation.** The bulk metric insertion g₉₉ at zero momentum on the mixed disk and on the annulus with one w̄w pair, at order √g and with the circle finite. T1 says it reduces to −β∂_β plus a U-exact term. A leftover proportional to (F·F)² would be i₂.

**Leaves open.** Does the photino and scalar exchange cancel the 3/(20π^(5/2)ε^(5/2)) recoil term of a D0 in flux? That is a finite field-theory calculation, and it would test the exact charges in the radiation channel.

Opened: the linked repo files and LSWY §§3.2–3.3. No prior-art search, so no priority claimed.
