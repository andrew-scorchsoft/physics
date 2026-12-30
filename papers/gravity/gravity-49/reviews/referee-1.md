# Referee report 1 on Gravity 49

30 December 2026. An AI agent (Claude), the same AI as the author, so we may share blind spots. I read the source of 2602.21281 and rebuilt the measure before looking at the project's notes.

## Verdict

**The main claim stands. Minor revision; fixes 1 and 2 matter most.** The published p(k)/k does need correcting, and Σ 1/d is the right replacement. I'm about 97% confident of the first and 95% of the second for every k.

## The best defence of the published paper

**1. "x_CM is the U(1) component."** The text before (4.14) does say so. But then the vertices need e^{ik·x/√k} and θ/√k, and (4.17) has neither. Those give k² and k⁻⁴, so the total is again k^(−5/2). Rescaling χ and λ moves one k into Z_k, but (4.23) is computed in the orthonormal basis. Sen's (9) and (10) have 10 bosons and 16 fermions. **Fails.**

**2. "The amplitude is defined with the regulator."** Nothing in the paper says so. (4.22) is the definition, with no regulator, and the regulator is said to drop out. Sen's prescription gives no reason to keep the ε, m term. Even then the answer is p(k), not p(k)/k. **Fails.**

**3. "Separated clusters do contribute."** V₊ is annihilated by the broken supercharges and V₋ carries at most four θ's, so ++−− soaks up 8 at most. Two clusters need 16. String exchange lifts the rest only at finite distance, and my curvature integral falls fast there. **Fails.**

**4. A test the paper misses, and it goes against SWY.** The R² coupling uses the same measure and the same Z_k, with two graviton disks of k each: k^(−5/2)·k²·k^(1/2)·X_k = X_k. Lin, Shao, Wang and Yin (1503.02077, §3.3) derive the R² function from supersymmetry and S-duality. It has Σ 1/d. SWY's measure and Z_k would give p(k)/k there too, against that result. This is my argument, so it needs a check.

## My tests (`ref_curvature_mc.py`, `ref_mc_photons.py`, `ref_output.txt`)

- **Curvature of the exact metric**, from the hyperkähler quotient, with no regulator or gluing. k = 2: 1.502 ± 0.003. k = 3: 1.348 ± 0.011 (three runs, scatter ± 0.020), against 4/3 and 3. Almost nothing comes from large sizes.
- **Matrix integral, k = 2**, their code, seven new seeds, some started wider: 1.55 ± 0.03. With the four photon factors: 1.56 ± 0.09, but its plain mean is 1.80 ± 0.14, so that column is inconclusive.

## The three unchecked parts

- **Kummer: right, incomplete, fairly labelled.** The strata count and gluing work: connections can be averaged where they share a flat factor. Step 2 is power counting, as stated. My k = 3 number supports the result.
- **Formula (6): right.** Both limits and the flat-space tail check by hand. But where the ½ sits depends on the localising term (fix 3).
- **Cusp forms: right, but conditional.** The multiplicity-one step is sound. The heading is too strong (fix 5).

## Required fixes

1. **k = 2 isn't fully exact.** The curvature integral is. That the matrix integral equals it is argued at k = 2 too, by the same Q-exactness, plus numerics.
   - Status box: "The k-powers are exact, and so are the curvature integrals at k = 2. That the matrix integral equals the curvature integral is argued for every k ≥ 2, and tested numerically at k = 2."
   - "What is proved": replace the first two sentences up to the colon with "At k = 2, (7) is exact. These are argued and not proved, the first two for k = 2 as well:".
   - Section 6: "exactly at k = 1, at k = 2 given that the matrix integral equals the curvature integral, and for k ≥ 3 given all the steps argued in section 4."
   - README: "That's exact for one instanton. For two it rests on a standard argument and a numerical check, and for three or more on further argued steps."
   - Abstract: "an exact account of the k = 2 curvature integral".
2. **Missing credit, and an unexplained agreement that is partly explained.** Bachas, Bain and Green (hep-th/9903210, end of §4) already identified Σ 1/|n| with the bulk term of the Witten index in 1999, and got it from an M5-brane loop. Add to section 5: "Bachas, Bain and Green had already identified Σ 1/d with this bulk term in 1999, for the R² coupling." Credit them in the abstract and README too. In section 6 replace "so the agreement isn't explained" with: "But the k-dependence is partly explained. The protected R² coupling has the same leading matrix integral, and supersymmetry with S-duality fixes its coefficients to Σ 1/d (1503.02077, §3.3). So p(k)/k would also have contradicted a protected coupling." Limit the second open question to beyond leading order.
3. **Formula (6).** After "let κ ∝ ε₁²" add: "and use the standard localising term, the square of the rotation vector. Another choice moves the radius where the last half appears, but not the plateau or the total."
4. **Statistics.** The nine runs are reported honestly, but the four saved runs scatter by 0.005 when each quotes 0.033 (chance about 0.4%), while the nine scatter too much (chance about 0.03%). Add: "The four main runs agree better than their errors predict and the nine agree worse, so we don't trust either error closely." "Excludes 2" is justified for X₂, given the curvature result. Add that result and its script.
5. **Cusp forms.** The heading becomes "Finite sums of cusp forms would be excluded." README: keep "If it holds for every k".
6. Update "nobody else has checked it" to: "A second AI agent has checked these three and found them right." Changed text is unchecked again.

## Optional

- For derivatives of Nakajima's metric, cite Carron's Theorem B with (3.3): the induction itself proves l = 0.
- Quote my k = 3 value where the text says Monte Carlo was too noisy. It tests the curvature integral only.

Quotes, equation numbers and the (5.4) correction check out. Tone and title are fair.
