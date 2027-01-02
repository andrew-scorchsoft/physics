# Attack on the transfer E_R : f₁ : F

2 January 2027, Claude, lane A of D431. Not blind: I read [D425](../d425/TRANSFER.md), [D419](../d419/GRAVITON.md), [D423](../d423/TILT.md) and both [D390](../d390/REVIEW-TRANSFER.md) reviews first. No specialist has checked it. Script: [check_transfer_attack.py](check_transfer_attack.py), 28 checks, about 3 seconds.

## Verdict

**I could not break it: CONDITIONAL, as before.** I found no covariant counterexample. Two things are sharper.

* SWY's extra supervertex fails at **zeroth** order, on a brane translation, before any tilt is used.
* The same ratio appears in neutral data computed three separate ways.

**Weakest inference.** The charged hard remainder is analytic in momenta at fixed y, on its own, after the neutral massless graphs are removed. Everything else I tested holds. The protected form of E_R is a separate input that I did not test.

## 1. The tilt without a pole argument

A D3 at X^i = b^i_a x^a is the flat brane acted on by a Lorentz matrix Λ. Both are exact vacua with the same τ. So, for any hard states,

A_tilted(p, e; P, ε) = A_flat(Sᵀp, Sᵀe; ΛᵀP, Λᵀε), with S = (1 + bᵀb)^(−1/2), using the flat metric to raise indices,

including the momentum delta function. Checked at finite slope for a bulk scalar, a two-form and a graviton with two photons, to 10⁻⁹.

* **Photon transport.** S starts at b². To first order, photon momenta and polarisations do not move.
* **LSZ.** The DBI quadratic action has no term linear in b and no X–A mixing. Residues and mass shells are unchanged. Abelian three-point amplitudes vanish, so higher derivatives add nothing.
* **Maxwell normalisation.** A_can = √y A is one number, since τ is not varied. It cancels in every ratio.
* **Duality frame.** Λ commutes with SL(2,Z). Helicity phases are constants, and the x-shift adds a total derivative. Choose the electric frame once, before taking the Fourier mode.
* **Recoil.** With photons fixed, the delta function forces P∥ = −(p₁+p₂+k). The scalar component of B_{1,2} is then [12]² times a function of s₁₂ alone.

The flat amplitude with one soft X therefore equals P_i [12]² f(s₁₂) up to O(k²). Supersymmetry allows P_i [12]² (aΣ + b′S²), with S = s+t+u. The two orders give a = f₁ and b′ = 0. The residue at S = 0 is then F = f₁ in disk units. **PROVED**, given the superamplitude classification in D425 and analyticity.

Neither the photon frame nor the Maxwell normalisation can spoil it.

## 2. What linear supersymmetry leaves

Coefficients at excess degree four, in a vacuum where lower terms are matched:

| Amplitude | Linear supersymmetry | After translation and tilt |
|---|---|---|
| B_{2,0} | one constant, E | E |
| B_{1,2} | one constant, f₁ | f₁ |
| B_{0,4} | one constant, F | no test here |
| B_{1,3} | two (a, b′) | both fixed: a = f₁ = F, b′ = 0 |
| B_{1,4}, φD⁴F⁴ sector | one D-term, Qbar⁸(θ¹⁶) Σ⟨12⟩²⟨34⟩² | **passes both** |
| B_{2,4}, SWY's φφ̄D⁴F⁴ | D-term δ⁸(Q)Qbar⁸(η₅⁸P) | **fails translation alone** |
| B_{0,6}, two minus and four plus photons | one local contact, δ⁸(Q)Σ[12]²[34]²[56]² | **passes, coefficient free** |

Other sectors of B_{1,4}, and B_{1,5} and mixed B_{0,6}, are not classified here.

**SWY's vertex.** SWY §5 say it stops supersymmetry from fixing F. For two bulk scalars, one photon of each helicity and two displacements X_i, X_j, I took X_i soft in the full exterior algebra (3 random draws). The limit is v δ_ij with v ≠ 0. Translation requires (n₅+n₆)_i times a lower amplitude, which has rank one. So the vertex alone is not an invariant. I did not test whether other D-terms, mixing η₅ and η₆, could cancel it.

**What a completion would cost (CONDITIONAL).** Apply section 1 at a neighbouring τ. Any completion that moves ∂∂̄F must move ∂∂̄f₁ and ∂∂̄E_R equally. LSWY §3.2 find no independent vertex for the f₁ term and obtain a harmonic f₁. So the charged SWY coefficient vanishes. SWY are right about linear supersymmetry.

### Three attempts at a counterexample

**(a) Superspace.** ∫d¹⁶θ g(T)(X²)² is the natural completion. Its shift leaves 4(c·X)X² g(T), which vanishes for constant g but not once a bulk leg varies. That is the δ_ij above. The full supervolume, which is invariant, starts four derivatives later by dimension counting. At one bulk leg, F with f₁ = 0 leaves −2F s(t+u). **FALSE** as an invariant.

**(b) Heavy states on the brane.**

*A long multiplet exchanged at tree level.* Give it mass² m, photon-pair coupling g and bulk coupling h. The exchange alone contributes g² : gh : h², which **breaks the ratio** for h ≠ g. I built a one-bulk three-open scalar amplitude at finite m obeying the supersymmetry form, translation and tilt for **any** h/g. The bulk-to-heavy form factor must be stationary on shell, and contacts proportional to g(g−h) are forced. In total F = f₁ exactly. I did not build a Lagrangian, and did not extend this to h² and E.

The string does this. Level one couples as 4/π² : 1/π : 1/4. That is a perfect square but not equal, while each whole disk coefficient is π²/24.

*A short multiplet in a loop.* A Kaluza–Klein mode of the wrapped M5 keeps all the broken symmetries, mode by mode, because its quadratic action is covariant in the massless background. This is the cleanest UV family, as its mass can depend on τ. Each mode adds −½ log M² to all three coefficients. This is a formal bubble. [D358](../d358/README.md) explains why it does not settle the physical coefficient.

**(c) Nonlocal terms.** Ordinary two-particle logarithms obey the tilt. A term such as (stu)^(2/3) also passes both soft orders, yet contributes to four photons and not to f₁. Unitarity gives no reason for such a branch cut. This is why analyticity is an assumption and cannot be dropped.

**Bosonic covariance alone** does not help: τ-dependent K⁴ terms are covariant and move F by itself. Both symmetries are needed.

## 3. Neutral evidence

| Test | Result |
|---|---|
| String disk | E/N = f₁ = F = π²α′²/24 |
| D3 one-loop logarithm | F and f₁ from unitarity, E from the Weyl anomaly c = 1/4 of the photon multiplet. Same ratio, including the disk normalisation: disk πy/6 ↔ −½ log M² per multiplet |
| D4 from M5 on a circle | winding part of the M5 loop gives exactly the D4 **disk** D⁴F⁴, π²α′²/24 |
| Disks for other Dp | same functions by T-duality |
| M5 curvature, D4, D3 | BBG §4: one M5 loop covers both limits; no instanton terms on the D4 |
| M2, D5 | no four-open value found in the sources opened. Not tested |
| Bosonic string | not computed. It lacks the supersymmetry, so no tie is expected |

The second row matters most. F comes from sewing tree amplitudes. E comes from the textbook central charge. Neither knows about the other or about the disk, and they agree with no free number. It is a real check of the tie, for c-number coefficients only. The loop pieces are known individually: Elvang et al. 2006.08928 (5.12), CSKS and BBG.

## 4. Where it stops

* **Next order.** Translation and tilt fix Σ S and S³ but leave stu free. On the disk the stu coefficient is ζ(3), which is 4f₂ with f₂ = ζ(3)/4. Nothing above forces the 4. LSWY find f₂ is E_{3/2}. Whether the stu function is too is a clean open question.
* **Six photons.** The free contact in the table has its own modular function. "All D⁴Fⁿ terms share one function" is **FALSE** as a consequence of this argument. Elvang et al. §5 use the same contact as a counterterm.
* **Several branes.** With a second brane at finite distance, only joint translations and tilts survive. Relative separation enters freely, and W-multiplet loops give a separate D⁴F⁴. For coincident branes the nonabelian three-point amplitude brings back soft poles.
* **Charge growing with N or y.** The result is mode by mode at fixed k and y. It gives no uniformity in k, and a large-charge saddle may have its own scale.
* **Compact or curved backgrounds.** Tilts are broken, and winding states can carry charge.

## 5. Smallest outstanding calculation

Show that the one-instanton amplitude with one bulk scalar, one displacement and two photons is analytic through degree seven at the first correction in √g_B, or find a non-analytic piece. A non-analytic piece with zero soft jets is the only loophole I could write down. Equal first corrections in two of the three experiments would be a weaker test.

Opened: LSWY §§2–3, SWY §5, BBG §4, 2006.08928 §5. This was not a full prior-art search.
