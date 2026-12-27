# Screening the front-runners

**26 and 27 December 2026.** Before choosing what to work on, agents opened the papers behind the strongest candidates and looked for reasons to refuse them. Where they could, they ran the cheapest test that might kill the idea. **Nobody else has checked these tests,** so treat them as leads. The verdicts are one agent's judgement each.

| Verdict | Fair chance | Problems | Why |
| --- | --- | --- | --- |
| **GO** | about 30% | [Q0188 · Is there a calm string vacuum without supersymmetry that loop corrections do not disturb?](areas/strings.md#q0188) | It is a named open question with a published starting formula and two interesting outcomes, but assembling and integrating the full genus-two sum correctly is hard and the no-zero outcome is the expected one. |
| **SMALLER** | over 70% | [Q0031 · Can waves on a discrete spacetime evolve without blowing up?](areas/quantum-gravity.md#q0031) | The question as asked looks answered already in our half-hour test, but it matters only to the causal set community and changes little outside it. |
| **SMALLER** | about 30% | [Q0956 · Do ripples really travel through space in loop quantum gravity?](areas/quantum-gravity.md#q0956) | It is doable in days, but the likely answer is the expected one and formal coupling between vertices is not the same as gravitational waves. |
| **NO** | under 5% | [Q0420 · Do a few basic rules single out string theory uniquely?](areas/strings.md#q0420)<br>[Q0429 · Are Einstein's gravity and string theory the only simple graviton theories?](areas/quantum-gravity.md#q0429)<br>[Q0209 · Does black hole formation close the gap between consistency limits and string theory?](areas/amplitudes.md#q0209) | The four-point versions fall to known deformations in minutes, the higher-point version is being worked on by several strong groups, and the M-theory version is claimed by its authors. |
| **NO** | about 15% | [Q0437 · How strongly does gravity loosen the limits on light's self-interaction?](areas/quantum-gravity.md#q0437)<br>[Q0151 · Can the consistency limits on quantum gravity be worked out in our four dimensions?](areas/amplitudes.md#q0151) | The wall method trades the infrared divergence for a set-up-dependent number, and two established groups are better placed. |
| **NO** | about 15% | [Q0433 · Exactly how light can a massive graviton be before its theory fails?](areas/quantum-gravity.md#q0433) | A heavy five-polarisation calculation that would only sharpen a limit that already rules the theory out. |
| **NO** | under 5% | [Q1028 · Does asymptotically safe gravity respect cause and effect and conserve probability?](areas/quantum-gravity.md#q1028) | Nobody has controlled errors here, so neither outcome would settle anything, and the experts are already on it. |
| **NO** | under 5% | [Q1027 · Does 'gravity must not let you beat light' guarantee tame high-energy collisions?](areas/quantum-gravity.md#q1027) | The settling example sits in the paper that asks the question. |

## Q0188: GO

- **Done already:** KKS (hep-th/9807076) built a non-supersymmetric model with zero one-loop vacuum energy and argued it was zero at two loops. Aoki, D'Hoker and Phong (hep-th/0312181, eqs 1.17 to 1.20 and sec 8.7 to 8.8) built the two-loop measure for Z2 twists and showed that the KKS chiral blocks are not zero point by point; they did not integrate over moduli and only call an integrated cancellation unlikely. 2602.07113 classifies the abelian models that really do obey the sector-by-sector mechanism (Z3xZ3, Z4xZ4, plus the KKS-like Z2xZ2), and 2607.15349 adds 17 non-abelian ones.
- **What is left:** Whether the vacuum energy of the 2026 models survives at two loops, pointwise and integrated. Both 2026 papers name this as the main open question (2602.07113 sec 7, 2607.15349 conclusions). Nobody has integrated even the KKS case, as far as we found. A no-go for all string vacua is out of reach.
- **Who else is on it:** Real but not visibly racing: 2602.07113 says 'a detailed calculation is needed' and mentions a related project with Torres and Valenzuela. Anomaly follow-up 2612.19257 (11 Dec 2026, abstract and keyword search only) shows the group is active. The 'forthcoming publication' promised in hep-th/0312181 was not found.
- **Test that could kill it:** At genus two, is there a twist sector that no supercharge survives, and is the integrand forced to vanish there?
- **What the test showed:** Argument by hand, not a proof. On a genus-two surface the twists (a1,a2;b1,b2)=(1,1;f,g) always satisfy the closure rule, whatever f and g do. That sector keeps only supercharges fixed by both f and g, and there are none by construction. So the one-loop mechanism never carries over to two loops. Counting zeros of the Riemann-summed theta functions near the separating limit gives a left-moving block of order tau^2 for KKS, matching eq 1.19 of hep-th/0312181. The same count for the Z3xZ3 example, eq 5.1 of 2602.07113, gives order tau^2 (left) and tau^3 (right), so nothing forces zero. The count ignores supermoduli subtleties. The integrated value is untouched.
- **What we would produce:** (1) A short, checkable statement that the sector-by-sector mechanism fails at two loops for every model of this type. (2) The first integrated two-loop vacuum energy for the Z2xZ2 case, using the published measure; then Z3xZ3 if the measure can be extended.
- **If it comes out one way:** Non-zero: the best candidates for a calm non-supersymmetric string roll at two loops, and the sign and size of the push are known. Useful to the swampland and dark energy community.
- **If it comes out the other:** Zero after integration although not pointwise: a major surprise, pointing to an unknown symmetry. Very unlikely.
- **Opened:** hep-th/0312181 (intro, summary, sec 8), 2602.07113 (intro, sec 3 and 5 parts, sec 7), 2607.15349 (intro, conclusions), hep-th/9807076 (parts), 1307.1749 abstract, 1512.05155 abstract, 1701.06629 abstract, 2612.19257 abstract plus keyword search, 2212.06187 abstract

## Q0031: SMALLER

- **Done already:** 1403.1622 (sec 3.5 and sec 4) defines the family, shows the original 4D operator has two growing modes, and says of the others 'We were not able to find any' stable one. 1502.01655 (eq 11 and appendix A) already gives a stable, retarded 4D continuum operator, but its kernel exp(-s/2) with a delta function is not a member of the finite-layer causal set family. 1411.6513 keeps the unstable modes and argues they do not appear in asymptotic states.
- **What is left:** An explicit finite-layer causal set operator in 4D that is stable. We appear to have just found one, see killer_result. Still open: a proof, stability on an actual random causal set rather than on average, curved space, and the size of fluctuations.
- **Who else is on it:** None seen. The question was repeated in the 2019 review 1903.11544 and we found no answer among papers citing 1403.1622 or 1502.01655.
- **Test that could kill it:** Count zeros of the averaged operator's spectrum in the complex plane for many coefficient choices. If none is ever free of extra zeros, look for a no-go.
- **What the test showed:** NUMERICAL, stable ones exist. The code reproduces the known two unstable zeros of the original operator. Random search found none with 5 layers in 3000 tries, but did with 6 layers: a=-1.48757480, b=(1.43897449,-15.6945855,48.04703157,-78.74559441,70.79272064,-25.83854679). This has the right smooth limit (g goes to -Z) and zero unstable modes. A second evaluation with different integrals and quadrature agrees. A linear program also finds stable ones for every layer number tried from 8 to 17. About a third of nearby 6-layer choices are stable, so it is not fine tuned. Closest approach to a zero is small (0.06 on the cut at Z near -23).
- **What we would produce:** A short paper: explicit stable 4D operators, the minimum number of layers, a proof by interval arithmetic, and a test on sprinkled causal sets.
- **If it comes out one way:** Stable: causal set workers can use a wave equation in 4D without growing modes, so an objection to the approach goes away.
- **If it comes out the other:** If the discrete version still blows up through fluctuations, that shows the averaged test is not enough. Less interesting but still informative.
- **Opened:** 1403.1622 (sec 2 to 4), 1502.01655 (sec 2, appendix A parts), 1903.11544 (d'Alembertian section), 1411.6513 (parts), 1909.06889 (parts), 2506.18745 title and citations only

## Q0956: SMALLER

- **Done already:** 2112.03992 shows propagation in the simplified U(1)^3 Euclidean model and says the SU(2) case should follow. 2412.20272 has public code for the SU(2) graph-changing constraint and only cites 2112.03992. 2604.14067 solves an abelian Euclidean model on a five-vertex graph and says its long-range signal should not be over-read (sec 4.2.4). 2606.18397 gives a fast volume operator.
- **What is left:** The SU(2) check of non-vanishing matrix elements that 2112.03992 section 4 proposes, first Euclidean then Lorentzian.
- **Who else is on it:** The groups behind 2412.20272, 2604.14067 and 2606.18397 all have the tools. No stated plan to do this check was found.
- **Test that could kill it:** Do the needed volume matrix elements vanish on four-way junctions?
- **What the test showed:** Partly run. In the recoupling basis the four-valent volume has an exact selection rule: every element between intertwiners an odd number of steps apart is zero, because the squared operator only links steps of 0 or 2. All even-step elements were non-zero for the 5 spin choices tried. So some of the numbers do vanish by symmetry, not by accident, but not all. The holonomy factors were not included, so propagation itself was not tested.
- **What we would produce:** A table of the SU(2) coefficients and a statement that the paper's coupling condition does or does not hold for small spins.
- **If it comes out one way:** Non-zero: confirms what the authors already call extremely likely. Critics object to the definition of propagation and the lack of a graviton limit, so they would not move.
- **If it comes out the other:** All zero: a serious blow to Thiemann's constraint. Unlikely after the test above.
- **Opened:** 2112.03992 (intro, sec 2 to 4), 2412.20272 (abstract plus keyword search), 2604.14067 (abstract, sec 4.2), 2606.18397 abstract, 2603.29839 abstract, 2412.20257 abstract

## Q0420, Q0429, Q0209: NO

- **Done already:** Open string: uniqueness is derived from extra assumptions in 2601.11705, 2605.11084, 2609.25025, 2609.29919 and 2610.02124. 2610.27084 (sec 3 and appendix A) gives explicit deformed amplitudes and proves they are positive at every level for 4 to 10 dimensions. Closed string: 2408.03362 already has a family of deformations with gravity's own Regge growth. M-theory gap: 2212.00151 sec VI says the black hole absorption work is under way with Lance Dixon; 2612.06779 and 2612.37743 appeared this month.
- **What is left:** Q0420 and Q0429 at four points: very little, see killer_result. The live question is what six-point consistency forces without the scalar parity condition. Q0209 is open but needs a justified amount of absorption and large semidefinite programs.
- **Who else is on it:** Very crowded: at least ten string bootstrap papers from May to December 2026, and the authors of 2212.00151 for Q0209.
- **Test that could kill it:** Add a small multiple of a known deformed amplitude whose first resonance is above the inputs. If positivity survives, the island cannot shrink to the string alone.
- **What the test showed:** It survives. For Q0420, subtracting 2610.27084's gamma=2 amplitude (first level 5) and adding gamma=3 (first level 7), with weights chosen to keep a_00 fixed, leaves the first scalar, its coupling and the gap exactly at string values. Partial waves in 10 dimensions stay non-negative through level 22 for weights up to 0.42, and 2610.27084 gives the all-level bound for this kind of deformation. The shifts allowed are tiny (about 1e-6). For Q0429, f = Virasoro-Shapiro + eps*G(1-s)G(1-t)G(1-u)/[G(2+s)G(2+t)G(2+u)] times R^4 has the same Regge growth, and for small positive eps its residues stayed positive through level 30 in 4 and 10 dimensions. NUMERICAL, four points only.
- **What we would produce:** At most a note saying that four-point rules plus finite low-energy data cannot single out strings.
- **If it comes out one way:** Not unique at four points: experts would say this follows from known deformations.
- **If it comes out the other:** Unique: contradicted by the examples above.
- **Opened:** 2406.03543 (parts, incl. discussion), 2610.27084 (sec 1 to 3), 2203.02421 (the naming passage), 2212.00151 (sec VI), 2612.37743 (parts), 2612.06779 (abstract plus keyword search), abstracts: 2605.11084, 2609.29919, 2601.11705, 2609.25025, 2610.02124, 2408.03362, 2606.19283, 2502.18033, 2210.12163, 2612.25146

## Q0437, Q0151: NO

- **Done already:** 2610.19149 gets a finite scalar bound by putting the collision between two walls. 2512.13780 offers a different finite 4D method using detector resolution, with bounds for pions with electromagnetism and gravity. 2203.08164 bounds photons with gravity but with an infrared logarithm.
- **What is left:** Photon and graviton bounds with all polarisations. 2610.19149 leaves only the general spinning bootstrap in the wall basis to future work (end of sec 4); it already builds positive spinning seeds in sec 5.2.2. A nonperturbative 4D graviton bound is fully open.
- **Who else is on it:** Strong: the author of 2610.19149, the group of 2512.13780, and the authors of 2612.37743, who flag 4D as the key next step.
- **Test that could kill it:** Is the finite number 4.53 universal, or is the wall spacing just the infrared cut-off in another form?
- **What the test showed:** Read from the paper, not recomputed. The number is not universal. It is quoted at wall spacing times cut-off = 65 and a chosen packet shape (sec 5.4). A second choice (spacing 375, one mode) gives a gravity term of 47.0 G Lambda^2 in a different normalisation. The logarithm is replaced by a dependence on spacing and packet, so it does not give a limit for flat empty space. We did not reproduce 4.53.
- **What we would produce:** A photon inequality that depends on the wall set-up.
- **If it comes out one way:** Finite: a technical extension whose number depends on the box.
- **If it comes out the other:** Positivity fails for mixed polarisations: narrows this one method only.
- **Opened:** 2610.19149 (sec 1, 2, 4, 5, parts), 2512.13780 (parts), 2612.37743 (parts), abstracts: 2203.08164, 2603.15755, 2611.17408, 2612.07900

## Q0433: NO

- **Done already:** 2304.02550 shows new physics must appear within about ten graviton masses, using bounds it calls non-optimal. 2402.13327 does the fuller job for massive spin one and suggests the spin-two version. 2311.00022 shows isolated massive spin-two particles grow too fast in the Regge limit.
- **What is left:** The sharp ratio for a massive spin-two particle with all five polarisations and all crossing conditions.
- **Who else is on it:** The authors of 2304.02550 and 2402.13327 have the machinery. 2605.11072 has just done massive spin 3/2. No spin-two paper was found.
- **Test that could kill it:** Would the sharp number change any conclusion?
- **What the test showed:** No calculation needed. The cut-off is already within a factor of about 10 of the mass, so a graviton as light as observation demands is already excluded under these assumptions. A sharper factor changes nothing for gravity.
- **What we would produce:** One number, perhaps between 1 and 10.
- **If it comes out one way:** A sharper ratio: tidies a settled conclusion, with some use for spin-two mesons.
- **If it comes out the other:** Not applicable: any answer lands in the same place.
- **Opened:** 2304.02550 (parts), 2402.13327 (the naming passage), 2605.11072 (parts), 2311.00022 abstract

## Q1028: NO

- **Done already:** 2405.08862 finds the photon positivity bounds hold in its approximation, using bounds without gravity's own correction. 2602.21285 shows a fixed point alone does not bound amplitudes, and that common shortcuts give wrong low-energy numbers in massless theories. 2603.10168 and 2610.29717 compute scalar-graviton vertices with full momentum dependence.
- **What is left:** Low-energy strengths with controlled errors, compared with bounds that include gravity.
- **Who else is on it:** A whole field: the groups of Eichhorn, Knorr, Platania, Pawlowski and Reichert are publishing on this every few months.
- **Test that could kill it:** Can the test fail even in principle, given the error bars and gravity's own allowance?
- **What the test showed:** By estimate only: the predicted coefficients are of order one in Planck units, and gravity's allowance for a cut-off near the Planck mass is the same size. 2405.08862 itself notes that violations of Planck size are allowed. So a small wrong sign would not rule the theory out.
- **What we would produce:** Another truncated calculation.
- **If it comes out one way:** Bounds pass: one more hint, not decisive.
- **If it comes out the other:** Bounds fail: would be blamed on the approximation.
- **Opened:** 2405.08862 (main text), 2602.21285 (parts), abstracts: 2603.10168, 2610.29717, 2606.19321 title only

## Q1027: NO

- **Done already:** The source paper answers one direction itself. 2412.08634 eqs 22, 35 and 36 give an amplitude that grows exponentially yet obeys partial-wave unitarity and has no time advance, which it calls a proof of concept.
- **What is left:** Only details: the example is checked for small partial waves, and the reverse direction. Polynomially bounded scattering with a time advance is textbook (a hard sphere has phase shift -ka), though we did not write out a relativistic crossing-symmetric example.
- **Who else is on it:** The authors of 2412.08634.
- **Test that could kill it:** Does an explicit counterexample already exist?
- **What the test showed:** Yes, in the source paper's supplement. Read, not recomputed.
- **What we would produce:** A tidier counterexample.
- **If it comes out one way:** No implication: already the evidence.
- **If it comes out the other:** An implication under stronger assumptions: possible, but it needs a long proof.
- **Opened:** 2412.08634 (main text and supplement parts)
