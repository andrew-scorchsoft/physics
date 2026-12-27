# Screening the front-runners

**26 and 27 December 2026.** Before choosing what to work on, agents opened the papers behind the strongest candidates and looked for reasons to refuse them. Where they could, they ran the cheapest test that might kill the idea. **Nobody else has checked these tests,** so treat them as leads. The verdicts are one agent's judgement each.

| Verdict | Fair chance | Problems | Why |
| --- | --- | --- | --- |
| **GO** | about 30% | [Q0188 · Is there a calm string vacuum without supersymmetry that loop corrections do not disturb?](areas/strings.md#q0188) | It is a named open question with a published starting formula and two interesting outcomes, but assembling and integrating the full genus-two sum correctly is hard and the no-zero outcome is the expected one. |
| **GO** | about 50% | [Q0976 · Why does hiding singularities need gravity to be the weakest force?](areas/black-holes.md#q0976)<br>[Q0885 · Can spinning charged particles stop naked singularities from forming?](areas/black-holes.md#q0885)<br>[Q0891 · Can tiny corrections to Einstein's equations hide exposed singularities?](areas/black-holes.md#q0891) | The problem collapses to equations a laptop solves in seconds, and the first run already shows the two limits coming apart in the best-known counterexample. |
| **SMALLER** | over 70% | [Q0031 · Can waves on a discrete spacetime evolve without blowing up?](areas/quantum-gravity.md#q0031) | The question as asked looks answered already in our half-hour test, but it matters only to the causal set community and changes little outside it. |
| **SMALLER** | about 30% | [Q0956 · Do ripples really travel through space in loop quantum gravity?](areas/quantum-gravity.md#q0956) | It is doable in days, but the likely answer is the expected one and formal coupling between vertices is not the same as gravitational waves. |
| **SMALLER** | about 30% | [Q0992 · Does one kind of string theory secretly live in twelve dimensions?](areas/strings.md#q0992) | It is finite and newly possible, and the published obstruction has a gap, but few physicists would change course either way. |
| **SMALLER** | about 15% | [Q0996 · How rare can the particles demanded by weak gravity be?](areas/strings.md#q0996) | Our easiest way to make large spacing gave none at all, a proof has no visible starting point, and the experts are on it. |
| **SMALLER** | about 15% | [Q0894 · Does every allowed charge get a light particle unless hidden space is folded?](areas/strings.md#q0894) | The easy search has been done with better tools, and what we could add is a neat side question, not the answer. |
| **NO** | under 5% | [Q0420 · Do a few basic rules single out string theory uniquely?](areas/strings.md#q0420)<br>[Q0429 · Are Einstein's gravity and string theory the only simple graviton theories?](areas/quantum-gravity.md#q0429)<br>[Q0209 · Does black hole formation close the gap between consistency limits and string theory?](areas/amplitudes.md#q0209) | The four-point versions fall to known deformations in minutes, the higher-point version is being worked on by several strong groups, and the M-theory version is claimed by its authors. |
| **NO** | about 15% | [Q0437 · How strongly does gravity loosen the limits on light's self-interaction?](areas/quantum-gravity.md#q0437)<br>[Q0151 · Can the consistency limits on quantum gravity be worked out in our four dimensions?](areas/amplitudes.md#q0151) | The wall method trades the infrared divergence for a set-up-dependent number, and two established groups are better placed. |
| **NO** | about 15% | [Q0433 · Exactly how light can a massive graviton be before its theory fails?](areas/quantum-gravity.md#q0433) | A heavy five-polarisation calculation that would only sharpen a limit that already rules the theory out. |
| **NO** | under 5% | [Q1028 · Does asymptotically safe gravity respect cause and effect and conserve probability?](areas/quantum-gravity.md#q1028) | Nobody has controlled errors here, so neither outcome would settle anything, and the experts are already on it. |
| **NO** | under 5% | [Q1027 · Does 'gravity must not let you beat light' guarantee tame high-energy collisions?](areas/quantum-gravity.md#q1027) | The settling example sits in the paper that asks the question. |
| **NO** | about 15% | [Q0414 · Must all string-like theories behave alike at very high energy?](areas/amplitudes.md#q0414) | The source already contains amplitudes that behave differently at four points, and a fast-moving group of experts owns what is left. |
| **NO** | under 5% | [Q0363 · Must the three forces merge into one for quantum gravity to make sense?](areas/unification.md#q0363) | No finite calculation decides it, and the answer turns on what 'merge' means. |
| **NO** | under 5% | [Q0159 · How common are string vacua that meet every KKLT requirement?](areas/strings.md#q0159) | The group that owns the tools is about to do it, needs far more computing than we have, and the key corrections are not known. |
| **NO** | under 5% | [Q0308 · Can a collapse theory obey relativity without giving infinite answers?](areas/quantum-foundations.md#q0308)<br>[Q0286 · Can quantum states collapse in a way that respects relativity and keeps gravity classical?](areas/gravity-quantum-tests.md#q0286)<br>[Q0285 · Which theories with classical gravity and quantum matter make sense?](areas/gravity-quantum-tests.md#q0285) | The suggested theorem is a 2017 paper, and the rest overlaps our own finished work and several fast rival groups. |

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

## Q0976, Q0885, Q0891: GO

- **Done already:** 1709.07880 finds numerically that a scalar at the weak gravity charge q_W is just enough to remove the counterexamples. Its scope: boundary fields that fall faster than 1/r (sec II). Nonlinear solutions are shown only for n=8, Delta=2; the scan over particle weight Delta is only at n=8, a=a_max. 1901.11096 adds a dilaton and a second force, and already could not show the limit is necessary for strong dilaton coupling. 2008.02513 shows that self-interaction moves the limit. 2207.11703 does spin one (n=4). 1412.1830 has the exact 'point charge' solution (sec II.A) and its a_max = 0.678 for fields falling like 1/r. INSPIRE shows no later paper that explains the match or tests the 1/r case with charged matter; the 2025 to 2026 papers pairing the two conjectures mostly study thermodynamics of single black holes.
- **What is left:** Why the limits match, and whether they match for fields falling like 1/r. That is the very set-up of the 2017 dynamical counterexample (1702.05490), and we found no test of charged matter there. Spin one half (Q0885) and small corrections (Q0891) are untouched.
- **Who else is on it:** Lanzhou group (Wang and others) did 2008.02513, 2207.11703 and possibly 2401.07866. No recent activity seen from Horowitz, Santos or Crisford on this question.
- **Test that could kill it:** For a 1/r field the long-distance solution is scale invariant, so the hard two-dimensional problem becomes ordinary differential equations. Solve them with a charged scalar and see whether q_W is still the critical charge.
- **What the test showed:** Ran it. NUMERICAL, one agent, one method, unrefereed. (1) The exact solution gives a_max = 0.677491, matching the published 0.678. (2) The scalar charge needed to destabilise the bare solution at a_max, over q_W, is 0.855, 0.975, 1.011, 1.038, 1.057 for Delta = 2, 4, 6, 10, 20, tending to 1.076. So above Delta of about 5 a scalar at exactly q_W does NOT destabilise the bare solution before it stops existing. (3) Hairy solutions with Delta=2 stay smooth far past a_max well BELOW q_W: to a = 110,000 at 0.8 q_W, 11,000 at 0.65 q_W and 12 at 0.6 q_W. Two unused Einstein equations hold to 1e-9 or better, and curvature stays finite (largest squared curvature about 3,500 at 0.8 q_W, against 24 for empty space). A 2009 result for uniform fields (0908.3677 eq 4.9) suggests the large-a limit is 0.577 q_W for Delta=2, not q_W. (4) At q_W with Delta = 4, 6 and 8 hairy solutions do exist past a_max, so for heavy scalars the change looks like a jump, not a smooth onset. (5) Q0891: with a term c(F^2)^2 the exact solution obeys a^2 + 2c a^4/r0^4 = r0^2(1+2r0-3r0^2). For the physical sign c>0 the maximum field goes DOWN (0.677 to 0.610 at c=0.1). So this leading term does not cure the problem here.
- **What we would produce:** A short paper: in the original 1/r counterexample, the weak gravity charge is not the critical charge. It would include the exact equations, the true critical charge against Delta, and the reason for the match in the faster-falling cases. Then the same equations with a fluid of charged spin-half particles (Q0885), which also depends on one variable. Must still check: a second numerical method, a smooth 1/r core instead of the pure scale-invariant solution, stability of the hairy solutions, and n just above 1.
- **If it comes out one way:** If the mismatch survives, the 'precise agreement' quoted as evidence for weak gravity is a feature of fast-falling fields, not a general law. People citing it would have to say so.
- **If it comes out the other:** If a smooth core or an instability restores q_W, we learn what enforces the match, which is the original question.
- **Opened:** 1901.11096, 1709.07880, 1702.05490, 1412.1830 (secs II, III, numerics), 1604.06465 (searched text), 2207.11703, 2008.02513 (abstract, results), 2401.07866 (searched text), 0908.3677 (abstract, secs 1, 2, 4.2), 1912.11161 (end of discussion), 2201.08380 (conclusions), 2612.08194 (abstract), 2607.16216 (abstract), 2608.24557 (abstract)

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

## Q0992: SMALLER

- **Done already:** 2512.10746v3 (sec 7.3.2) says the five-particle term R gradP gradP Pbar.Pbar has no twelve-dimensional form, and that settling the matter needs terms up to eight points. 2612.25096 (15 Dec 2026) now gives the full tree-level action, checked to eight points.
- **What is left:** The comparison itself. It is finite linear algebra: list every twelve-dimensional curvature invariant with eight derivatives, reduce on the two-torus, and match to the published action up to field redefinitions.
- **Who else is on it:** The 2612.25096 authors hold the data and have a follow-up ('forthcoming work [87]', on type IIA). Liu, Minasian, Savelli and Schachner did the five-point work. We found nobody doing this comparison.
- **Test that could kill it:** Is the published five-point obstruction airtight?
- **What the test showed:** It has a gap. The argument requires the factor Pbar.Pbar to come from a single curvature. It leaves out invariants with derivatives of curvature, such as R (grad R)(grad R), which also have eight derivatives. A torus derivative of curvature contains P times gradP, so its square can contain gradP gradP Pbar Pbar times R. This is our pen-and-paper index count, unrefereed. It shows the exclusion is incomplete, not that a twelve-dimensional form exists.
- **What we would produce:** A yes or no for the metric and axio-dilaton sector, plus a correction to the five-point claim.
- **If it comes out one way:** A twelve-dimensional form exists at this order. Interesting to string theorists, but it may only repackage a symmetry already known.
- **If it comes out the other:** The idea fails cleanly for this correction. Few would be surprised, because the review already doubts it.
- **Opened:** 2512.10746 (abstract, sec 7.3.2, conclusions), 2612.25096 (abstract, secs 3.4, 4 in part)

## Q0996: SMALLER

- **Done already:** 2502.14951: spacing k arises by putting a theory with a Z_k charge on a twisted circle. The fully understood string examples have k = 2 or 3; sec 7.3.1 has k = 21 or more in a model it calls 'quite mysterious', with no explicit geometry. It ties the question to the largest cyclic symmetry in string theory, and footnote 39 notes unlimited families that are mostly not real string models. 2603.04494 suggests k is limited by the centre of a nonabelian gauge group, and says this gives nothing for plain U(1) forces.
- **What is left:** Any limit for U(1) forces, and any solid string example with large k.
- **Who else is on it:** Heidenreich, Reece, Rudelius and collaborators: two papers in 13 months, and both end on this exact question.
- **Test that could kill it:** Make large spacing on demand: put M-theory on a Calabi-Yau space with a big cyclic symmetry, times a twisted circle. Spacing appears if some charge has no massless particle.
- **What the test showed:** Ran it. The quintic with a Z_41 symmetry has massless particles at all 41 charges, so no spacing at all. A scan of about 1,360 symmetry classes on about 1,850 spaces of this type, with orders up to 75, found no violation. So the obvious route to large k fails.
- **What we would produce:** Either a table of the largest spacing in well-understood models, or a pattern: symmetries of these spaces always act with every possible phase.
- **If it comes out one way:** A family growing without end would undercut the use of weak gravity against large-field inflation.
- **If it comes out the other:** A limit from examples only would be evidence, not proof.
- **Opened:** 2102.01111 (relevant sections), 2502.14951 (abstract, secs 1, 2.1, 7.3, 7.4), 2603.04494 (abstract, discussion)

## Q0894: SMALLER

- **Done already:** 2108.08309 (conclusions) speculates that failures come from folding, because its simply connected examples all pass. 2212.10573 then tests all favourable toric hypersurfaces with up to 4 Kahler parameters using curve counts, and every one satisfies the full rule. 2502.14951 and 2603.04494 link failures to fractional confined monopoles.
- **What is left:** A proof, or a counterexample outside that list: more parameters, non-toric spaces, or spaces whose charge lattice needs non-BPS particles.
- **Who else is on it:** The same two groups (Heidenreich, Reece, Rudelius; McAllister and collaborators) own both the question and the curve-counting software.
- **Test that could kill it:** Test the folding idea from the other side: fold (Calabi-Yau times circle) by a symmetry and check whether the rule fails.
- **What the test showed:** It did not fail in any of about 1,360 cases, with orders up to 75 (exact counts from Landau-Ginzburg cohomology, one code, unrefereed). So folding alone does not cause failure. For a symmetry of prime order the reason is simple: the action on cohomology is rational, so either every phase appears or none does.
- **What we would produce:** A geometric conjecture: a finite symmetry of a simply connected Calabi-Yau threefold that keeps its volume form acts on cohomology with every possible phase. Proof or counterexample would be new input, but it covers only the momentum charges on the circle, not Q0894 itself.
- **If it comes out one way:** A proof would explain a slice of the pattern.
- **If it comes out the other:** A symmetry acting with missing phases would give a clean new failure and test the monopole explanation.
- **Opened:** 2108.08309 (conclusions), 2212.10573 (abstract, searched text), 2502.14951, 2603.04494, arXiv search for symmetries acting trivially on cohomology, nothing found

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

## Q0414: NO

- **Done already:** 1607.04253 derives the string-like high-energy form with a heuristic assumption about where the excess zeros sit. 2311.13631 (sec 4.4 and App F.2) already gives crossing-symmetric four-point amplitudes, with unitarity checked numerically over a range of parameters, whose zeros spill beyond the assumed ellipse and whose limit has an extra term (eq 4.12). So the assumption cannot simply be dropped.
- **What is left:** Which basic principle brings the universal form back, for example consistency with many particles. The one-sided bound (5.1) also still assumes zeros on the negative axis.
- **Who else is on it:** Very crowded. INSPIRE lists 58 papers since April 2025 citing 1607.04253. 2612.00152 bootstraps the N-point string amplitude, 2612.21148 studies the curve the zeros sit on, and 2612.35453 constrains trajectories from duality.
- **Test that could kill it:** Look for a known four-point amplitude with a different limit.
- **What the test showed:** Found in the source itself: eq 4.12 with c1 not zero and 0<lambda<1/2. As worded, dropping the assumption fails at four points.
- **What we would produce:** At best a multi-particle test of the counterexample family.
- **If it comes out one way:** If the family fails with more particles, it explains why strings look unique.
- **If it comes out the other:** If it survives, high-energy universality is false. Interesting, but unlikely.
- **Opened:** 2311.13631 (secs 4.4, 5, App F), 1607.04253 (assumptions list), 2508.09246 (searched text; abstract), 2610.01101 (abstract, intro), 2612.21148 (abstract, searched text), 2612.35453 (abstract, searched text), 2612.00152 (abstract)

## Q0363: NO

- **Done already:** 2409.01405 sec 3 makes the remark in passing and then builds a five-dimensional unification anyway. It names string models with the known particles that 'at least superficially' do not unify.
- **What is left:** Everything, but it is not a sharp question. In string theory every force shares one origin at the string scale, so 'no merging at any energy' has no agreed test. Not even the definition of merging is settled: 2409.01405 has to choose one, the mass of the X bosons.
- **Who else is on it:** None found working on it as a theorem.
- **Test that could kill it:** Write a definition of merging under which both answers are possible and which could be checked in one named string model.
- **What the test showed:** We could not. If merging means a single gauge group in four dimensions, models with branes crossing at angles are already standing examples. If it means a common string origin, every string model passes. A fully fixed vacuum with our particles does not exist to test.
- **What we would produce:** An essay, not a calculation.
- **If it comes out one way:** A proof would be very big, but no known principle points to one.
- **If it comes out the other:** A fully stabilised model without merging would also be big, and is far beyond days of work.
- **Opened:** 2409.01405 (sec 3), INSPIRE searches for later papers, nothing relevant

## Q0159: NO

- **Done already:** 2107.09064 finds explicit examples. 2612.06295 (Cornell, Madison, MIT, Heidelberg, 3 Dec 2026) builds 1,159,086 candidate vacua from one polytope at leading order, and shows that most odd flux choices are inconsistent unless special bundles cancel an anomaly.
- **What is left:** A success rate over a stated set of shapes, with corrections included.
- **Who else is on it:** The same group is clearly on its way. It has the software and the clusters, and names its follow-up ('for future work [26]') on the very consistency condition a count would need.
- **Test that could kill it:** Can the rate be defined today? It needs the string-size and string-coupling corrections, and a full account of the flux anomaly.
- **What the test showed:** No. 2612.06295 works at leading order only, says control is marginal (g_s M up to about 3.45), and defers a full study of compensator bundles. In its geometries only 2^-48 of fluxes are purely even. A rate worked out now would be out of date with the next paper.
- **What we would produce:** A count at leading order over a small set of shapes, with no control over corrections.
- **If it comes out one way:** A high rate would not settle the argument, which is about control of corrections.
- **If it comes out the other:** A low rate would mostly measure our search method.
- **Opened:** 2107.09064 (intro), 2612.06295 (abstract, intro, searched for scope and future work), 2512.17995 (abstract), 2604.28189 (abstract)

## Q0308, Q0286, Q0285: NO

- **Done already:** Memoryless case: Myrvold 1709.03219 sec IV shows that for any quantum field theory of the standard kind (interacting included), memoryless evolution that respects causality and leaves empty space stable is deterministic. Sec III.B argues that any particle production from empty space is infinite. 2012.02627 gives a narrower no-go for mass-coupled collapse. This project has already shown (R31, R82, R83, R84) which relativistic classical gravities respond only to the trace of matter's stress, and (T05-120) that a lasting record needs matter that can draw energy, itself known in substance from hep-th/9509155. New since: 2610.10980 (finite rates to leading order for a free field, at the price of an uncharacterised state space), 2611.31247 and 2611.24227 (causal gravity that follows a conditional average).
- **What is left:** Q0308: whether the grid model has any finite limit with memory or non-standard fields. Q0286: whether the November 2026 proposals hold beyond weak fields, and whether one universal rule can both choose outcomes and stay quiet (our T05-121). Q0285: a full list for full general relativity, which nobody has a method for.
- **Who else is on it:** Trieste (Piccione, Bassi), Cambridge (Fedida, Kent), Caltech (Miki, Chen), Oxford and UCL groups. Several papers a month.
- **Test that could kill it:** Is the suggested theorem (memoryless noise cannot obey relativity in any local quantum field theory) already published?
- **What the test showed:** Yes in substance: Myrvold 2017, sec IV, assumes only standard fields and the usual energy condition, not free fields. The same result kills the grid model's continuum limit if that limit is a memoryless evolution of standard fields: it is then either trivial or infinite.
- **What we would produce:** A tidy list of which assumption each theory gives up, adding little to R31, R82 to R84 and T05-120.
- **If it comes out one way:** Nothing new: experts already expect it.
- **If it comes out the other:** A real counterexample would be big, but Myrvold's proof leaves only memory or non-standard fields, where others are already building models.
- **Opened:** 1709.03219 (secs III.B, IV), 1204.4325 (sec on relativistic models), 2012.02627 (abstract, intro), 2610.10980 (abstract, intro, secs IX, X), 2611.31247 (abstract, intro), 2611.24227 (abstract, contents), 2507.06954 (abstract), project RESULTS.md, explorations/quiet-vacuum
