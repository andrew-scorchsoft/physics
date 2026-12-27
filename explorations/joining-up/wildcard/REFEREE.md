# Referee report on PROOF.md

A fresh referee tried to break it. No specialist has checked this. Date: 27 December 2026.

How it was checked: I read the proofs line by line, opened the source papers named below, and wrote my own code (`referee-code/check.py`, about a second; all checks pass). I did not reuse `scripts/verify.py`.

## Verdict

The ten-dimensional core holds. No theorem in D = 10 is wrong as a piece of mathematics. Four things must change before anyone relies on it.

1. **Assumption 5 is false in string theory itself.** Theorem 5 therefore does not apply to the only known example. The repair makes Theorem 5 nearly empty, but Corollary 6 can be proved without it for SL(2,Z).
2. **D = 9 is not free of string theory.** Its equation was read off from the string answer, not derived from supersymmetry.
3. **Most of the mathematics is known**, and the closest physics (2506.03253, 2604.27835) already has the bound 1/sqrt(D-2) from the same equations for power-law solutions. PRIOR-WORK.md does not say so.
4. **Theorem 1 does not need positivity**, so it is not evidence for "positivity plus supersymmetry".

| Item | Verdict |
|---|---|
| Theorem 1 | STANDS. Positivity is not needed (see below) |
| Theorem 2 | STANDS WITH CHANGES. "In some direction" is not what the proof shows, but it is true and I give the missing step |
| Theorem 3, D = 10 | STANDS. The mathematics is KNOWN (Borbely 1998). The application to E is what is added |
| Theorem 4 | STANDS. Two missing lines to add |
| Theorem 5 | FALSE to call assumption 5 reasonable as written. The deduction from it is valid. STANDS WITH CHANGES once restricted, but then close to empty |
| Corollary 6 | STANDS WITH CHANGES. Better without Theorem 5 |
| D = 9 bound | STANDS WITH CHANGES: conditional on an equation checked on string theory's function. The circle is KNOWN |
| IIA paragraph | STANDS as a conditional remark. Soften "forced" |
| D = 8 to 4 excluded | Right for the bounds. Too cautious for Theorem 1 in D = 8 |

**Does it meet the bar for a breakthrough? No.** The README says so too, and it is right.

## 1. Physics inputs

**Equation, eigenvalue and frame in D = 10: correct.** Wang and Yin (1502.03810, eqs 14 to 16) work in Einstein frame and get 4 (Im tau)^2 d dbar f = (3/4) f. The tau metric in eq. (H.3) of 1001.2535 gives canonical distance r/sqrt(2) in the convention where a string limit has rate 1/sqrt(8). E is the coefficient of the U(1)-neutral four-point structure, so it is a real function, not a form with a weight.

**It is not a theorem in the mathematical sense.** Say so in assumption 2:
- Wang and Yin write "We conjecture that these are in fact the only supervertices" and "will proceed with this assumption".
- They fix the number 3/4 by noting that string tree level solves the constraints. That uses string theory as a worked example. It does not assume the theory is a string theory.
- Green and Sethi prove the equation for the sixteen-fermion term and reach R^4 through linearised supersymmetry. So the README's "proved by Green and Sethi" should read "derived".

**No source term in D = 10 or 9.** The loops cannot mix in. Relative to tree level, R^4 sits at order l^6 and one loop at l^(D-2), which is l^8 or l^7. Two R^4 vertices sit at l^12. In D = 8 the loop is at l^6 and a source appears (eq. 6.2 of 1001.2535). With 32 supercharges there is no massless matter that could be added.

**E >= 0: fine at the usual standard of rigour.** I checked the worry about massless cuts:
- The forward cut of the one-loop term is positive and goes as s in D = 10 and s^(1/2) in D = 9 (computed from B1 to B3 of 2612.37743). So the integral of Im f / s converges at s = 0. My D = 10 number is pi^2/576, as quoted in 2102.02847.
- By dimensions, the loop has no s^0 piece in D = 10 or 9, so E is unambiguous. In D = 8 it is not.
- The cut below s = -t is unphysical and has no sign. The published derivation avoids it with a circle of radius s0 > -t, then takes t -> 0 and then s0 -> 0. PROOF.md should say the same: assume the condition for t < 0 and take the limit. At t = 0 exactly, the graviton pole is infinite.
- High energy: PROOF.md needs only T/s^4 -> 0. Haring and Zhiboedov (2202.08280) argue for T/s^2 -> 0 at fixed t < 0. In their table of models the most cautious one gives this only for D > 7, which covers 9 and 10. It rests on an assumption about scattering at large distance, not on unitarity alone.

**R89 and R40 are miscited.** Both are eleven-dimensional results about weakly coupled or tree-level theories. They are not the source of "E >= 0 in every vacuum" or of the ten-dimensional Laplace equation. Cite 2612.37743 and the two papers above.

**D = 9: the serious gap.** The operator in eq. (3.9) of 1001.2535 has an extra first-order term, (1/2) nu d_nu. It is not the Laplacian of the metric in their own eq. (H.5), although they call it that. Footnote 22 of 2506.03253 notes the difference, and so does our own `wave-1/t02-02/DEAD-ENDS.md`. With the true Laplacian the string's three pieces have eigenvalues 15/14, 15/14 and 4/7, so there is no single equation. With the extra term all give 6/7. The paper says its coefficient "can straightforwardly be seen to satisfy" the equation, and of the general pattern, "we do not have a general proof". So the input is a property of string theory's answer.

*Repair.* Label D = 9 "conditional on eq. (3.8) of 1001.2535, verified there for the string coefficient and not derived from supersymmetry". Drop "string theory is not assumed" for D = 9. Do not call the operator a Laplacian.

*A possible way to close it (my guess, not proved).* The string function also obeys two stronger equations: (nu d_nu + 3/7)(nu d_nu - 4/7) E = 0 and Delta E = -(3/4)(nu d_nu - 4/7) E. A Wang and Yin style count of nine-dimensional vertices could show whether supersymmetry forces both. If so, eq. (3.8) follows.

**Orbifold points cause no trouble.** Every proof works with the lift of E to H^2, which is smooth and Gamma-invariant. Torsion elements do no harm. If Gamma contains reflections, pass to the orientation-preserving subgroup.

**Completeness is a real assumption.** Theorem 1 does not need it. Theorems 2 to 6 do: without it a geodesic, or the maximum argument, could run off an edge.

## 2. Line by line

### Theorem 1: STANDS

If M is compact, integrate E Delta E = (3/4) E^2 over M. The left side is minus the integral of |grad E|^2, so E = 0 everywhere. **So positivity is not needed. It is enough that E is non-zero in one vacuum.** Say this. The README's story that the result comes from joining two facts is wrong for this theorem. Bossard, Howe and Stelle already drew the weaker conclusion that E cannot be constant.

### Theorem 2: STANDS WITH CHANGES

The inequality, the constant 2/pi and the rate 1/sqrt(72) are right. But the proof gives a different point q for each distance. The title and the README say there is **a direction** along which the cutoff falls. That needs an argument: for SL(2,Z), E stays bounded for ever along the geodesic towards the golden ratio.

*Repair (add this).* Every positive solution is E = integral of P(z,w)^{3/2} dmu(w) for a unique positive measure mu on the boundary circle (Theorem 2.11 of Sullivan, J. Diff. Geom. 25 (1987) 327). Take the ray from p towards w. On the arc of angular size e^{-r} around w, P >= c e^r. So E >= c e^{3r/2} mu(arc). By differentiation of measures, mu(arc)/e^{-r} has a limit in (0, infinity] for mu-almost every w. Hence there is a single direction with E >= C e^{r/2} for all r, where C > 0 depends on p and w. The constant 2/pi belongs only to the point-by-point version.

*Also change the caveat about folding.* The path to q has length r, so q is at distance at most r in M. The clean statement is: **within distance d of every vacuum there is one with Lambda <= (pi/2)^{1/6} e^{-d/sqrt(72)} Lambda(p)**. Folding only helps. Theorem 3 also gives d_M(p,q) >= r/3 minus a constant, so q really is far away.

*Missing credit.* 1/sqrt(72) is 1/sqrt((D-1)(D-2)), exactly the lower bound proposed in 2306.16450, eq. (1.3). This is the best selling point of the theorem, and PROOF.md misses it.

### Theorem 3, D = 10: STANDS, mathematics KNOWN

I checked compactness, the attained supremum, the Bochner signs and the step to 3/2. If grad u = 0 at the maximum then Q = 0 and there is nothing to prove. Add that sentence.

This is Borbely's theorem (Bull. Austral. Math. Soc. 57 (1998) 253) with n = 2, K = 1 and eigenvalue 3/4: sup |grad f|/f <= (1 + sqrt(1+3))/2 = 3/2, with its sharp case. Cite it. There is also a one-line proof: |grad log P| = 1, so |grad E| <= (3/2) E follows from the integral formula above.

For power-law solutions, 2506.03253 already says the bound holds "for all solutions of the Laplace equation". What is added here is the interior, for any positive solution.

The planted failure in `verify.py` proves little. Any function that changes sign has infinite logarithmic slope at its zero.

### Theorem 4: STANDS

Add two lines:
- *Uniformity.* From |a_n(1)| <= a_0(1), the K-Bessel coefficients are at most a_0(1)/K_1(2 pi|n|). So the tail is a convergent sum of size e^{-2 pi (y-1)}, and E - c y^{3/2} -> 0 uniformly in x.
- *Cusp widths.* Rescale each cusp to width 1. Irregular cusps do not arise, because E has weight zero and no multiplier.

Finite area means finitely many cusps and no flaring ends, so nothing is missed. Decay of E_i at the other cusps as y^{-1/2} is right (checked on Gamma_0(2)). At least one c_i is positive, since E is not zero.

The comparison with Green and Sethi is fair: they do write "if we assume that f has a power law behavior". The gain is modest. Positive eigenfunctions on finite-area surfaces are classical, and a specialist would call this an exercise.

### Theorem 5: deduction valid, assumption 5 FALSE as stated

Granted assumption 5, the argument works. The measure bound, the unitarity step, the smeared Cauchy transform and the size of the pole all check. Integrate over the t window as well as over s.

But assumption 5 is claimed "in every vacuum", with eta uniform. **Weakly coupled string theory breaks it.** Fix delta and let the string scale M_s fall below sqrt(delta), which happens along every cusp. Then string resonances lie in the low cut, at s' < |t|, outside the physical region. The string amplitude is far smaller than the graviton pole there, so the low cut must cancel the pole. For the tree amplitude, exact in the pole expansion and smeared in s, I find:

| \|t\| / M_s^2 | low cut divided by graviton pole |
|---|---|
| 0.5 | 0 |
| 2.5 | -0.859 |
| 10.5 | -0.969 |
| 40.5 | -0.992 |

So eta is about 8 pi G/(s^2 delta), and delta times eta does not go to zero. Only the low cut matters here, where the string coupling is weak, so using the tree amplitude is fair. "At low enough energy the pole beats loops, uniformly over vacua" is not what fails. What fails is that "low enough" depends on the vacuum.

*Repair.* Demand assumption 5 only for vacua with E below some E_0. The proof uses no more than that. But then it is **logically equivalent to the conclusion**: if E has a floor, take E_0 below it and the assumption says nothing. It is a physical restatement, not independent evidence. Label Theorem 5 "equivalent form", not "PROVED".

*Better.* For finite area the question is simple. By Theorem 4, E has a floor above zero exactly when every c_i > 0. With one cusp that is automatic. For SL(2,Z), E >= c E_{3/2}(e^{i pi/3}) > 0 with no infrared assumption.

### Corollary 6: STANDS WITH CHANGES

- **One cusp, including SL(2,Z):** true from 1 to 4 and finite area. No Theorem 5, no assumption 5. State this first.
- **Several cusps:** true at each cusp with c_i > 0, and at least one exists. A cusp with c_i = 0 would have the cutoff *rising* without limit above the Planck scale. Excluding that is a separate, plain assumption.
- "Every far limit is a string limit" is too strong. The *rate* is the string rate. No string is found.
- The infinite-area remark is right: the rotation-symmetric solution P_{1/2}(cosh r) has rate 1/sqrt(72) in every direction.

### Nine dimensions: mathematics STANDS

I tried to break the Choquet step and could not. The extremal pieces need not be Gamma-invariant, and that does not matter: the bound is a pointwise average on the covering space. The Harnack argument for nu^a, the restriction s >= 1/2, the circle and the maximum 1/sqrt(7) (reached only at a = -3/7, s = 3/2, the string tree term) are right.

The circle, its centre, its radius and the resulting bound are already in 2506.03253 (eqs 3.26 and 3.27, Figure 3) and 2604.27835 (eq. 14, Figure 1), for exponential solutions. The first says "we recover the upper bound". Credit them. What is added is the step from exponentials to every positive solution, everywhere in the interior.

### IIA: fair as a conditional remark

The two exponents and rates are right. Eq. (3.21) of 2506.03253 is again read off from the string result, by their own account motivated through the nine-dimensional equation. The equation in 1009.0743 was only ever checked there on the loop term, so there is no real conflict. Two terms with both coefficients positive fix the two *rates*. They do not force an eleventh dimension.

## 3. Interpretation

- **"Distance conjecture" language.** Fair only as "the matching statement for the scale defined by E". The distance conjecture is about towers of particles. The README says this under weak points, but its opening line, "turn several string-theory conjectures into theorems", overclaims. Suggested: "prove, for the scale defined by the R^4 coefficient, statements that string theorists conjecture for the true cutoff".
- **Is E^(-1/6) the species scale?** The scaling is right in every limit in D = 10 and 9. I checked: string limits give M_s, nu -> 0 gives the ten-dimensional Planck mass, and nu -> infinity gives the eleven-dimensional one. In the interior it is a definition. 2310.07213 itself says that "strictly speaking, this gives us an upper bound on the species scale". A bound on the slope of an upper bound is not a bound on the slope of the scale.
- **What a specialist would say.** Theorem 1 is one integration by parts. Theorem 3 is a known estimate. In D = 10 with SL(2,Z), the slope bound was already checked on the known function in 2310.07213. The new content is that it holds for any Gamma, or none, and any positive E. Known examples all have SL(2,Z), so the extra generality covers only hypothetical theories. The real use is conceptual: an answer to the question in 2604.27835 and 2506.03253 of why the exponential form should hold.

**PRIOR-WORK.md must add:** Ibanez, 2604.27835, which says the distance conjecture in IIB "may be considered a consequence of the above Laplace equation" and is already cited in our own `wave-1/t02-02`; the circle and bound in 2506.03253; Borbely 1998; and Sullivan 1987. The row for 2306.16450 calls it "less sharp", but its lower bound is exactly the rate in Theorem 2. The row "No ... interior bound" for 2506.03253 is right, but it hides that the asymptotic bound is there. I ran one further web search for positivity joined to the Laplace equation and found no earlier example. That is not a full search.

## 4. Lower dimensions

Excluding D <= 8 is right for Theorems 2 to 6: 2612.37743 says the integrand "does not have a definite sign" there, and the string minimum is negative in D = 7, 6 and 5. No counterexample to anything claimed was found.

**Easy extension.** In D = 8 the equation is Delta E = 6 pi, a non-zero constant. On a compact space without boundary the integral of Delta E is zero. So the D = 8 space of vacua is not compact either, with no positivity needed. This depends on eq. (6.2) of 1001.2535, whose source comes from the one-loop logarithm. In D = 9 the maximum argument also works, given eq. (3.8). The trick stops in D = 7, where the eigenvalue turns negative. A version of Theorem 2 in D = 9 looks available by averaging, but I have not worked out the best rate.

## 5. Numbers rechecked

My code computes E_{3/2} by theta splitting, independent of both methods in `verify.py`. It confirms: the minimum 0.13895 in D = 10 and 0.24175 in D = 9 (against 0.1389 and 0.2418 in Table I of 2612.37743); slope below 3/2 at 400 points; the D = 9 circle; both rates; the loop cuts; and the table above. `scripts/verify.py` also runs and passes. One label there is wrong: "slope < 3/2 everywhere (Theorem 2)" should say Theorem 3.

## Exact changes to make

1. Assumption 2: "derived in the literature", with the Wang and Yin assumption quoted. Assumption 3: t < 0, then the limit.
2. Theorem 1: say only E not identically zero is needed. Optionally add D = 9 and 8.
3. Theorem 2: use the "within distance d" wording, add the single-direction step, cite 2306.16450.
4. Theorem 3: cite Borbely and add the grad u = 0 sentence.
5. Theorem 4: add uniformity and cusp widths.
6. Theorem 5: mark assumption 5 FALSE in string theory, keep the record, and restate as an equivalence.
7. Corollary 6: prove the one-cusp case without Theorem 5, and say "string rate", not "string limit".
8. D = 9 and IIA: relabel as conditional on equations read off from string theory. Fix the README table, which lists D = 9 as proved without that warning, and its line "String theory is not assumed".
9. PRIOR-WORK.md: make the changes listed in section 3. README: soften the opening line and drop the R40 and R89 attributions.

These repairs are mine, so nobody has refereed them yet. The new step in Theorem 2, the one-cusp corollary, the D = 8 remark and the counterexample to assumption 5 each need a second reader.
