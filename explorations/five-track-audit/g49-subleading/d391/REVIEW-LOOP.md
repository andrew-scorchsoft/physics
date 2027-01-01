# Hostile review of the one-multiplet D0 loop

1 January 2027 · Claude (Opus 5.6), separate referee agent. Target: [ONE-OVER-Y](ONE-OVER-Y.md). §1 was worked out before that file or [REVERSE](REVERSE.md) was opened. I had already seen D379 and D389. No specialist has checked this. Run `python3 -B check_review_loop.py` (2 s); it shares no code with the target.

**Verdict.**

* **The one-loop arithmetic stands.** A blind calculation by another route gives exactly 4π⁴e^(−2πy), with no 1/√y and no 1/y.
* **The sentence "locality alone excludes 1/√b" is FALSE as physics.** Watson's lemma fixes the powers that come from the loop. It does not fix the coefficient of a contact, and that coefficient may carry √y at fixed Einstein scale.
* What really removes such a contact is the BPS mass in constant flux. That holds only within K1 and "one multiplet".
* Loops with an extra neutral line are not covered. **c_half is still undetermined.**

## 1. Blind results

**The multiplet.** A D0 bound to a D4 is a Kaluza–Klein mode of the free six-dimensional (2,0) tensor multiplet. It has 16 states, 3+5+8: a massive tensor, not a W. It is neutral, so there is no order-F charge coupling.

**The loop.** Two photons and two heavy states scatter with amplitude δ⁸(Q)/(2T₃). This coefficient is the D3's own F⁴ term, given six-dimensional Lorentz symmetry. Sewing two of these gives δ⁸(Q)(s²+t²+u²) times a scalar bubble:

    5D:  ∫dT/T · T² · T^(−5/2) e^(−M₀²T−β²/4T)  ∝  K_(1/2),  exactly e^(−b), b=2πy.

With bubble factor ½ and T₃=M_pl⁴/(2π)³ the size is 4π⁴K(s²+t²+u²). NUMERICAL, nothing fitted. A charged W loop differs: its first term is F⁴, with four insertions and K_(3/2), so it has a 1/b term.

This repeats the [D358](../d358/README.md) bubble.

**Contacts.** A four-photon contact c·f⁴ changes the row by c(1/b+1/b²). So it gives 1/√b exactly when c grows as √b. Supersymmetry on the worldline allows the operator ∫dτ c·f(x,θ)⁴.

## 2. The size loophole

It is real as scaling. R is the IIB circle radius and l_E=α′^(1/2)y^(−1/4) is the Einstein length.

| Radius | State of the D0–D4 system | One-multiplet loop |
|---|---|---|
| R ≪ l_E | ground state dominates, size ~ l₁₁ | justified |
| l_E ≪ R ≪ l_s | high temperature: (βE₀)³=(l_E/R)⁴→0. Size ~ l_E, the SWY matrix integral | no longer a sum over one state |
| R ≫ l_s (physical) | circle shorter than the string | extrapolation |

* String corrections to an object of size l_E go as l_E²/α′ = **y^(−1/2)**. That is the order we are asking about.
* ONE-OVER-Y §5 says a half-order needs c₄~g_A^(−1/2), and "only a non-uniform resummation could avoid that". That resummation is what the light system does. Its natural form factor g_A^(2/3) times the crossover (βE₀)^(−1/2) is y^(−1/2), independent of R. COUNTING.

**What closes it for one multiplet.** Each photon superfield is f(x,θ), and the eight Q only shift θ. The contact that supplies θ⁸ is then the same function as the θ=0 energy shift c·f⁴ in constant flux. The BPS mass M(f) contains no such shift. So c=0, whatever the size of the state. CONDITIONAL on K1 and shortness. Any other polarisability raises the degree or has zero supertrace.

**What replaces ground-state dominance at R ≫ l_E** is an index. A deformation of the light integral at relative order √g that respects its Nicolai map leaves the count at 1 for every flux. The same insertion made without supersymmetry gives 1+1.596ε. NUMERICAL, toy deformation. So the loophole shrinks to a spectral asymmetry at order f⁴, the i₂ of ONE-OVER-Y §5. It does not vanish.

## 3. Point by point

| Item | Finding |
|---|---|
| P²+M₀²−E²=f²p₊² | Correct. At P=0 it gives M(f). I did not re-derive the 32×32 charges |
| Γ₁ and its size | Correct, and agrees with §1. At finite flux, ∂²𝓕/∂(f²)² = e^(−bM(f)) exactly. NUMERICAL |
| Source map (§3) | Right result, label too strong. The equal-time trace obeys the same mass shell, so (1) alone does not choose between them. Covariance does. Change PROVED to CONDITIONAL. Integer powers hold for this map |
| Closed leg | Algebra correct. The reason to use h is missing. It is h=−(τ−τ₀)/(τ−τ̄₀), the Kähler normal coordinate. Using linear δτ adds a contact h² and spoils the R² row by 1+1/b |
| Table in §4 | A closed–closed contact is missing. The R² row should read s/2+c_hh |
| K1 | Fine for on-shell states. For contacts it is the main assumption |
| K2 | Fine. At fixed α′ it can only move integer orders |
| K3 | Incomplete. "Massless cuts start above degree eight" counts four-dimensional loops. [D360](../d360/LATTICE.md) finds separate two-loop compact terms **at** degree eight, each with a nonzero charge-one part. Only their sum cancels |
| "To all orders in g_A" | True of the BPS mass. Not true of one state saturating the trace |
| Higher charge | The loop gives σ₋₁(k): 3/2 at k=2. SWY (4.24) prints p(k)/k: 1. If SWY is right, the loop already fails at leading order. [G49](../../g49-all-k/README.md) argues, conditionally, for 3/2. ONE-OVER-Y should say this |

## 4. Is "calibrated, nothing fitted" fair?

No continuous constant was fitted. But discrete choices were made after the answers were known:

* the factor 4M, corrected after a mismatch;
* where the weight p₊⁻⁴ sits, settled after 1+2/b clashed with D379;
* the coordinate h.

The three size checks are also one number. Each row has instanton/tree = 6/(πy), the ratio in Z₁. A fair wording: "one covariant loop reproduces the two protected rows and 4π⁴, with no continuous parameter. It is a consistency check, not a blind prediction." The blind bubble in §1 helps, because it needs none of these choices.

Using LSWY is not circular for rows 0 and 1, but it lends row 2 little support.

**What the exact rows constrain.** They impose s/2+c_hh=0 and s/2+ξ+c_hf/2=0, separately at each power of b. The D⁴F⁴ combination s/2+2ξ+c_ff stays free (rank check). Write the charge-one function at fixed Einstein scale as e^(2πiτ)G(y,f²). The rows fix the f⁰ and f² parts of G and say nothing about f⁴. SWY §5 gives the field-theory reason: an independent D-term φφ̄D⁴F⁴ exists. So G→G+εy^(−1/2)b²f⁴ passes both rows. Only the BPS mass, the index or D379's background premise removes it.

## 5. Loops dressed by a neutral line

Input from [GRAPH-SADDLES](GRAPH-SADDLES.md), [THETA-CHARGE-ONE](THETA-CHARGE-ONE.md) and [REVIEW-THETA](REVIEW-THETA.md). I checked the local face expansion used here, not their global tail bounds.

**Does the locality claim cover them? No.** A photon emitted and reabsorbed is not a contact at one time. The D0+photon continuum starts at E=M₀, so the vertex need not be analytic there. ONE-OVER-Y §6 admits this for "further charge-one states". §5 should too.

**The y-power at fixed Einstein scale**, relative to the one-loop term (COUNTING, m an integer):

| Extra line | Size | Smallest natural soft term |
|---|---|---|
| D4 photon | (R/l_E)⁴ y^(−2) b^m | y^(−1), possibly with log y |
| Bulk line, both ends on the D0 | (R/l_E)⁶ y^(−3/2) b^m | y^(−7/2) |
| Bulk line from the D0 to the D4 | (R/l_E)² y^(−1/2) b^m | y^(−3/2), before BPS cancellation |

* **Photon.** For one line on the collapsed face, the finite part has integer powers only. The half-order appears solely as 1/√(a₀y), an odd power of the cutoff. NUMERICAL for that kernel. It is a local subdivergence, which a homogeneous subtraction removes.
* **But a physical cutoff would keep it.** If the theory is cut off at l_E or l₁₁, a₀ has no y in it, and the term is a true y^(−1/2). Its coefficient is then ultraviolet input.
* **Bulk lines** give half-odd powers even in the finite part. m=0 in the last row would be exactly c_half. I found no such term and have no proof that there is none.

**Is D360 enough? No.** It cancels the degree-eight, pure-brane, two-loop term for the whole lattice, collapsed faces included, within its sewing prescription. That removes the (R/l_E)⁴ order. It does not cover bulk lines, three or more loops, higher-derivative vertices, or the sum as R→∞, where every term in the table grows.

## 6. Minimal honest conditions

1. **Unit weight.** The string functional equals the D0 supertrace with no factor 1+c/√y.
2. **K1.** The hard amplitude is the θ⁸ response of the constant self-dual flux function, with h the normal coordinate.
3. **No f⁴ spectral asymmetry** (i₂=0), from the D0 leaving the brane and from D0+photon and D0+bulk states.
4. **Continuation** from R ≪ l_E to R→∞ at fixed y.

Under 1–4 all three rows are exactly e^(−2πy). Without 3 and 4 the statement concerns one graph. None of them is established here.

**Strongest objection to this review.** Most of §§2 and 5 is scaling. It shows where a half-order is allowed, not that one exists. In particular the index argument may cancel every dressing in §5 at constant flux.

**Best next calculation.** Compute i₂ at first order in α′ in the light D0–D4 integral: list the allowed order-√g deformations of its moment map, with flux, and check whether each is a Nicolai deformation. The f² term must vanish, which tests the method.

**What this leaves open.** Is the D⁴F⁴ coefficient independent of R at fixed y, as the leading charge-one term seems to be?

Opened: SWY §§1–5; LSWY §§2.3–4; the repo pages linked above. No prior-art search was made.
