# Hostile review of the transfer E_R : f_1 : F

2 January 2027, Claude. AI check only, no specialist. Target: D425 TRANSFER and REFERENCE, with D419 and D423. Conventions as there: y = 1/g_B, Q_k = exp(2πikτ), *e* = derivative degree above leading, R⁴ = the bulk coupling.

## Criteria, written before calculating
* **FALSE**: an explicit local, supersymmetric, Ward-consistent charged amplitude, or a real channel, that moves one ratio and not the others, or algebra that fails a brute-force solve.
* **GAP**: a step neither proved nor derivable by me from the listed inputs.
* **CONDITIONAL**: follows from a named physical input unproved for D(-1)-D3.
* **HOLDS**: I rederived it my own way.
* The transfer and the absolute input are graded separately. "No relative √g_B" needs both.

## Verdict
**I could not break it.** No step is FALSE. The equality of ratios is **CONDITIONAL** on ordinary local low-energy matching. The zero is conditional on that *and* on the protected E_R, which has been argued three ways but never computed from the D-instanton beyond leading order. So: physical c_half = 0, conditionally. This does not show that a given string-field prescription gives zero.

| Step | Grade | My reason |
|---|---|---|
| Soft graviton poles | HOLDS, given leading vertices are neutral | census below |
| Regular symmetric R through the tip | HOLDS, on reading only | not recomputed: rank 11 off the tip, positive depth of the cokernel, so no tip-supported remainder |
| S(0)=0 and J=0 | HOLDS | brute-force solve |
| B_{2,1}: curvature → f_1 | HOLDS | brute-force count, 12 → 6 → 0 |
| B_{1,3}: f_1 → F | HOLDS | rank 6 of 6, without Bose symmetry |
| No charged continuum at degree o+4 | HOLDS | count, plus an independent microscopic tail check |
| Same F as D379 and SWY | HOLDS | same definition, no charged mixing possible |
| E_R has no half-power at charge one | CONDITIONAL | duality, M5 loop, superamplitudes |

## 1. Soft graviton
**Solve.** I took unknown R₀ (55), J (24), S(0) (6) and imposed the Ward identity on random complex null q. The kernel is one-dimensional: R₀ ∝ η, J = 0. Dropping the symmetry of R₀ leaves all 24 J free. Using tangent rays alone also leaves J free. So the symmetry of R and the normal part of q carry the whole argument.

**Channels tried:**
* *Charged B_{1,1} or B_{1,0}.* Excluded for a second reason. Integrating the eight broken supercharges puts δ⁸(Q), or its conjugate, in every charged amplitude. That needs odd degree at least 8 (or at most total minus 8). B_{1,1} has degree 6 of 12 and B_{1,0} has 4 of 8.
* *Charged B_{1,2} or F⁴ at e=0.* δ⁸(Q) does **not** exclude these. They rest on LSWY §3.1 (F⁴ exact) and on f_{-1} being fixed by the bulk cubic.
* *Graviton to photon or two-form.* A single graviton converts only to the displacement. Two-forms occur inside already matched lower amplitudes.
* *Scattering off the tension first.* This costs a free normal integral, hence four powers.
* *Bulk D-instanton R⁴ with one leg on the brane.* This enters B_{3,0} at degree 6. The test uses degree 4, so it misses by only two powers.
* *Recoil.* It multiplies a coefficient that already vanishes.

## 2. Counting
**B_{2,1}, grade ten, degree five.** Twelve numerators n₁P+n₂U, exterior algebra at exact random kinematics on both null divisors:

| Condition | Survivors |
|---|---:|
| no double pole | 6 |
| no pole at all (independent local term) | 0 |
| no double pole, constant soft test | 2 |
| no double pole, both soft tests | **0** |
| both soft tests, pole test omitted | 2 |

Both tests are needed. Bose symmetry and the simple-pole residue are not.

**B_{1,3}, grade ten, degree seven.** Six quadratics in s,t,u. Constant test: three survive. With the linear test: none. I confirmed a nonzero simple conversion pole at s+t+u=0 with Σs² ≠ 0, so F cannot hide. The next order fails: stu passes both tests.

This also answers SWY's D-term point. Linear supersymmetry allows their term. Broken translations and tilts tie F to f_1.

## 3. Continuum and the D(-1) leaving the brane
The count d = o+4(L+J)+Σe is right. A charged insertion needs e ≥ 4, so charged non-analytic terms start above o+4.

Independent check: at separation R the leading one-instanton weight behaves as R⁵∫u^{11+2o}exp(−au⁴−R²u²)du (SWY (3.9) for o=4, two fewer powers of u per photon removed). Its tails fix the first non-analytic degree:

| | tail | first non-analytic degree | R⁴ sewn to the brane | degree used |
|---|---|---:|---:|---:|
| B_{2,0} | R⁻⁶ | 10 | 10 | 4 |
| B_{1,2} | R⁻¹⁰ | 16 | 16 | 6 |
| B_{0,4} | R⁻¹⁴ | 22 | 22 | 8 |

Tail and field-theory count agree in all three. This covers the leading integrand only.

## 4. Is this the F of c_half?
Yes. D379 and D419 both take the full amplitude at fixed Einstein scale, strip M⁻⁸K and multiply Σs². SWY (3.16), (5.3) give F_1 = 4π⁴Q_1 and F_D = 2π⁵y/3.

A charged scheme shift needs a charged coefficient below e=4. The only candidate, f_0, vanishes, and logarithms are neutral. Redefining y → y+b/√y shifts all three ratios together, so it concerns the absolute input only.

## 5. What is known about E_R at charge one

| Source | Status |
|---|---|
| BBG (1.5), §3.1 | called "conjectured"; from F-theory/IIA duality and the exact IIA one-loop R² |
| BBG (4.11) | M5 one-loop: K_{1/2}, so no power series; "independent confirmation of our non-perturbative conjecture" |
| CSKS 2612.27028 (3.69) | same M5 loop. Its UV term is dropped by argument (§4.1), but is neutral |
| Basu 0808.2060 | "we argue", from supersymmetry and duality |
| LSWY (3.16) ff. | superamplitudes, a soft τ, SL(2,Z). Claims proof. Quotes 2ζ(3)τ₂ for the disk, which clashes with its own Z₁ |
| Green–Gutperle (7.13) | direct D-instanton, **leading order only**, constant C not fixed |

Could E_R hide a √g_B? Only if all of these fail. LSWY (3.11) for f_1 is an alternative input that skips E_R. I found no direct calculation of the first correction c₀. By the transfer c₀ **equals** c_half, and it has no photon legs.

One real test passes. At charge one, leading order, SWY's F, LSWY's f_1 and BBG's E_R each give 6/(πy) times the disk. SWY's number is a direct string calculation.

## 6. Charge two
The chain gives 3/2. SWY (4.24) gives p(2)/2 = 1. Both cannot be right.

* SWY's four-photon moment (4.20) scales as k². Two pure graviton disks also give k² from Chan–Paton traces. So, at leading order, their cycle and measure would give E_R the same weight 1, against the protected 3/2. The clash is **not specific to F**.
* BBG (after 4.14) identify Σ_{d|k}1/d with the *bulk* term of a Witten index.
* log Σp(k)qᵏ = Σσ₋₁(k)qᵏ hints at disconnected pieces, but does not explain p(2)/2.
* With harmonic modes, p(k)/k fails τ→−1/τ. That test assumes harmonicity.

This favours 3/2 and points at the multi-instanton cycle or normalisation. It locates no error in SWY, and it does not independently prove the chain, since it uses the same E_R.

## 7. Already published?
Not that I found. LSWY list "F⁴, RF², D²RF², D⁴RF², R², D²R²", not D⁴F⁴. They do fix f_1 in (3.11), so only f_1 → F is needed beyond them.

SWY §5 says D⁴F⁴ is "not subject to any known non-renormalization property", because "there is an independent D-term supervertex that gives the φφ̄D⁴F⁴ coupling". They do not discuss a √g_B correction there, so they do not call it open. That question is ours. 2612.31208 still leaves the four-photon completion "undetermined".

Search: INSPIRE citations of both papers (4 and 24) and two web queries, so bounded.

## Strongest remaining objection
Everything charged is assumed local after massless matching at fixed y. Section 3 supports this at leading order only. Best next test: compute c₀ for two closed-string disks in the D(-1)-D3 theory. A nonzero value would contradict BBG and would pass straight into F.

Run `review_check_transfer.py` (about 3 seconds).
