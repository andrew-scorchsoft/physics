# C2: fresh novelty search for the two claims

30 December 2026. Done by one agent. I ran my own first pass before opening `explorations/unstable-worlds/PRIOR-WORK.md`. A search that finds nothing isn't proof of novelty. Not a check of the calculations, apart from one small numerical test (below).

## Verdicts

| Claim | Part | Verdict |
| --- | --- | --- |
| 1 | The question | KNOWN and open in print: 2008, 2017, Oct 2026, 18 Dec 2026 |
| 1 | Family of unequal-flux solutions | KNOWN, 2610.08939. No earlier appearance found |
| 1 | Some members below the bound (near the tip of the boomerang) | KNOWN, 2610.08939 s3.5, from *uniform* modes |
| 1 | Kaehler-Einstein (KE) point, mode in the 8 | PARTLY KNOWN. Test 2008, eigenvalue 1999. Nobody found who joined them |
| 1 | A mode in the 8 below the bound on *every* member | **No earlier example found** |
| 2 | Below-bound scalar + brane or cut-off AdS gives 4D tachyons of order 1/L, whatever the brane mass, once the region is long enough | **KNOWN for flat branes** (Delgado-Redi 2003), with a sharp length condition for two walls (Kaplan et al. 2009) |
| 2 | Mode problem for a scalar in AdS5 ending on a dS4 brane | KNOWN (Ghoroku-Yahiro 2002, Langlois-Sasaki 2003, Bachelot 2014), but only for masses at or above the bound |
| 2 | "Bulk tachyon makes a dS brane unstable" | KNOWN in words (Ghoroku-Yahiro 2002), for a two-sided RS-type brane with one delta coupling |
| 2 | Below-bound scalar, dS4 wall, explicit limit on H L, any wall with positive kinetic energy | **No earlier example found**. It joins the two known results above; a specialist may call it a straightforward extension |
| 2 | Applied to a dark bubble; growth compared with Hubble and nucleation times | **No earlier example found**. The *worry* is in print (1807.01570, 2612.31519) |

Never say "a below-bound field survives a brane" is ours. Say "we extend the flat-brane result of Delgado and Redi to a de Sitter wall, and apply it".

## Claim 1: closest three

**1. arXiv:2610.08939, Menet, Tomasiello, Van Hemelryck (6 Oct 2026).** Has the family, three uniform scalar masses, M5 decay. s3.5: "Not all solutions satisfy the BF-bound there, in particular those close to the tip of the boomerang." Then: "in our F6 case with (3.22) the answer is not currently known. It would be interesting to extend this computation to our more general solutions." Discussion: "a full KK analysis would of course be needed to establish this rigorously."
*We add:* non-uniform modes, the 8, every member of the curve, including near p1 and p2 where they found the uniform modes safe.

**2. arXiv:0810.2707, Martin, Reall (2008).** KE spaces only. Unstable iff a primitive transverse (1,1)-form has 2c^2 < lambda < 6c^2. Table 1 has "?" for SU(3)/T. "It would be interesting to determine the spectrum for the other homogeneous spaces Gr2(R5) and SU(3)/T." It names a mode at 4c^2 for S2 x S2 x S2 and S2 x CP2, from Killing vectors.
*We add:* the flag answer (lambda = 3.255 c^2), and unequal fluxes, where their (1,1)-form test doesn't apply.

**3. hep-th/9909137, Termonia (1999).** Full spectrum on N(0,1,0), a circle over the flag space. For M1=M2=J=1, H0=64 and lambda_13 = 144 - 16 sqrt33. Lists it as present. No AdS5, no stability remark.
*We add:* the reading as an AdS5 instability.

**The gap in that link is now closed numerically.** G36 says it "hasn't proved that this two-form lies flat on the flag space". I computed the Hodge Laplacian on two-forms in the 8 at the KE metric (1,1,2) from scratch (`bin/ke.py`). The primitive, transverse (1,1)-forms in the 8 have lambda/c^2 = 3.25543735, 8, 12, 14.74456. The first is 9 - sqrt33 to the eight decimals printed, so m^2L^2 = 30 - 6 sqrt33 = -4.46738. NUMERICAL, and unrefereed. My first two runs were wrong (d^2 was not 0: a missing sign in the Leibniz rule); the final run has d^2 = 0 to 1e-15.

**New to the record: arXiv:1305.0295, Pilch, Yoo (2013).** Not in PRIOR-WORK or G36. The nearest anyone came to joining Martin-Reall to Termonia. They study Pope-Warner AdS4 solutions, use both papers, and look for a primitive (1,1)-form on KE bases "within a certain range of eigenvalues". For N(1,1) they use only the SU(3) *singlet* with lambda = 24 = 6c^2, which is exactly the edge of the Martin-Reall window (so BF-saturating in AdS5, not unstable). They call the low (1,1) spectrum on KE six-manifolds "a difficult problem with rather few explicit results". They don't mention the 8, or AdS5 x flag. **Credit it.**

Also opened:
- 1703.03105 s7 (Ooguri, Spodyneiko): "It is not know whether this solution is perturbative stable or not"; bubble of nothing at the KE point only.
- 2612.31519 s7 (18 Dec 2026): "While the full perturbative stability of this setup has not been checked yet, there are encouraging signs". This is the only paper INSPIRE lists as citing 2610.08939.
- 1205.1349, 1707.00435, 2404.09655 (Imaanpur): stretched CP3, the CP3 cousin; uniform modes only. No flag space.
- 2110.10084 (Chi, Chrysikos, Schneider), (5,6) solutions: KE only when the flux is the Kaehler form; despite a stray "flag manifolds" keyword, no SU(3)/T2 family.
- 2611.20909 (de Oliveira, Brito, Nov 2026), "Homogeneous bracket flows with three-form flux on SU(3)/T2": invariant metrics, three-form flux, type IIA. KE points have "unstable index one" under a *flow*. No AdS5, no non-uniform mode. Title looks close; it isn't.
- 2107.00354 (Lauret, Will): KE flag metrics, invariant tensors only.
- 2203.08005 (Schwahn): flag with the *nearly Kaehler* metric; coindex 2, deformations in the 8 at Casimir 12. Different metric.
- 1106.4781 (O Colgain, Varela): new non-SUSY AdS5 on T2 x S2 x S2 type spaces. Not flag.
- 2607.24914 and the KK-spectrometry titles: no flag space in the text.
- 1208.1262, hep-th/0005219: seven-dimensional cosets / N(0,1,0), AdS4.

## Claim 2: closest three

**1. hep-th/0301151, Delgado, Redi, "Tachyons in a slice of AdS" (2003). The most serious prior art.** Flat branes in AdS5. For M^2 < -4/L^2 with the inner brane removed: the mass equation "has now an infinite number of imaginary solutions approaching zero. This clearly leads to an instability." And "there are always states with m^2 = -O(1/L^2). Even if we start with a localized mass term on the UV brane such that the spectrum is tachyon free, by moving the UV brane toward the boundary we will eventually generate tachyons".
- That is claim 2's mechanism, its 1/L growth rate and its independence of the brane mass, at H = 0. Their region (brane to horizon) is the *inside* of a dark bubble at small H. With a Dirichlet wall their equation becomes K_{i nu}(|m| z1) = 0, the same limit as the lead's growth rate x1/L.
- *We add:* H > 0 and a finite threshold in H L; the outside region; a general positive wall kinetic term, not just a mass term; dark bubbles and time scales. They hold gravity fixed ("at least as long as gravity is non dynamical").

**2. hep-th/0211112, Ghoroku, Yahiro (2002).** dS4 brane in AdS5, bulk mass "including the tachyonic region", exact hypergeometric modes. "once tachyons exist in the bulk, the tachyonic mode also appears on the brane and makes the brane unstable." It notes the solution's change of character at M^2 = -4 mu^2 and stops there: "we can not find any well-defined energy operator for this solution".
- *We add:* the below-bound case they set aside, the threshold, and wall independence. Their result for masses *above* the bound does depend on the brane: see Ghoroku hep-th/0402102, where a brane coupling removes it.

**3. arXiv:1402.1071, Bachelot (2014).** Rigorous spectral theory of exactly our operator, -sinh^-2 d/drho(sinh^4 d/drho) + M^2 sinh^2 on 0 < rho < rho0, with any Robin or Dirichlet condition at the dS4 brane, and a proved mode expansion. Assumes M >= 0. Langlois, Sasaki hep-th/0302069 is the physics version with Legendre functions, and assumes "M^2 l^2 > -4".
- *We add:* M^2 L^2 < -4, negative eigenvalues, the threshold. The framework isn't ours.

Also opened:
- **0905.4752 (Kaplan, Lee, Son, Stephanov), "Below the Breitenlohner-Freedman bound":** two Dirichlet walls, no tachyon iff ln(z_IR/z_UV) < pi/sqrt(m_BF^2 - m^2). This is the outside-shell threshold, KNOWN. 1905.02653 (Pomarol, Pujolas, Salas) builds on it with branes.
- **hep-th/0103071 (Ghoroku, Nakamura 2001):** flat RS brane, tachyonic bound state, K_nu condition; keeps M^2 >= -4/L^2. 0912.2111 (Halter, von Harling, Hebecker): slices of AdS5, positive brane mass cures it when the bound holds.
- **1807.01570 (first dark bubble paper):** the same worry about its Romans parent. "it is still possible that there are tachyonic modes that have been truncated out... Due to the lack of supersymmetry the instability is likely and has been taken as a foregone conclusion... one may remove the offending tachyonic modes by taking an orbifold." It gives no wall calculation or time scale. So "perturbative stability of the parent matters for a dark bubble" is KNOWN.
- **2612.31519 s8:** "The simplest fully controlled scale-separated examples are perturbatively unstable... so it is an open question whether more elaborate ones can be stable enough for brane nucleation to remain the dominant decay channel." The competition is stated, not computed. s7 says the 0'B model's perturbative stability "has not been established".
- 2010.00628 (Basile thesis), 2007.13757: AdS3 x S7 and AdS7 x S3 with known modes below the bound; bubbles studied (in the thesis) after "imposing unbroken spherical symmetry" or an orbifold. No surviving-mode calculation.
- 1907.04268: compares bubble-collision time with Hubble time, not tachyon growth.
- 2606.20942, 2606.16547, 2511.21362, 2507.03748, 2502.20438, 2310.15032, 2211.10191, 2009.01597, 2001.07433, 2103.17121, 2601.10350, 2608.22855, 2210.14276: text-searched for tachyon / BF / perturbative stability. Nothing on this.
- 1003.5909 (Harlow): decay by bubbles, no below-bound mode (no hit for BF or tachyon). hep-th/0409242 (Kleban, Porrati, Rabadan): instability from the boundary's curvature, for fields *obeying* the bound; useful general statement that the test is m^2 against the lowest Laplace eigenvalue. 0709.4262: bubble of nothing.
- 1502.05897, 1607.03060 (Libanov, Rubakov): dS-sliced bubble in AdS5 and its perturbations; unstable vacuum, but not below the bound.
- hep-th/0507239, hep-th/0612202, hep-th/0504201: bulk scalars coupled to fields with their own kinetic term on a dS or flat brane. Precedent for the wall model.
- 2605.18403 (May 2026), "Tachyonic (in)stability in Randall-Sundrum": the radion, not a below-bound bulk field.
- 2612.07967 (Menet, Dec 2026): walls with an axionic tachyon *above* the bound; the wall's motion depends on the boundary condition. Nearest recent work by one of the target authors, so read it before writing to them.

**Maths remark.** The interior threshold is the first Dirichlet eigenvalue of a geodesic ball in hyperbolic 5-space equalling -m^2L^2. Eigenvalues of such balls are standard geometry (e.g. 1603.02399, seen by title only). Present the threshold as an application.

## What I add to PRIOR-WORK.md
1. Claim 2 had no prior-work search there. Delgado-Redi, Ghoroku-Yahiro and Bachelot are new to the record. (`D2-survival-blind.md` already credits Kaplan et al., Pomarol et al. and Halter et al.)
2. Pilch-Yoo 2013.
3. A numerical check that Termonia's eigenvalue is a primitive transverse (1,1)-form on the flag space.
4. PRIOR-WORK doesn't record that 2610.08939 itself reports bound-breaking members near the tip. G36 does.
5. No disagreement with its verdict on claim 1.

## Searches (all 30 December 2026)
- **INSPIRE citations, every title read:** 2610.08939 (1), 0810.2707 (24), 1205.1349 (7), 1703.03105 (75), 1807.01570 (127 total, newest 100 read), 1003.5909 (46), 0709.4262 (105 total, newest 100 read), hep-th/0409242 (57), hep-th/0103071 (23), hep-th/0301151 (4), hep-th/0409287 (9), 1605.09289 (25), 2605.18403 (2), hep-th/0211112 (10), hep-th/0206128 (9), hep-th/0302069 (39), 1402.1071 (1), 1305.0295 (7), hep-th/9909137 (36), Pope-van Nieuwenhuizen (31), Dolan (2).
- **INSPIRE text:** title "flag manifold" (30); flag manifold + supergravity (7); SU(3)/U(1) + supergravity (5); non-supersymmetric + AdS5 + M-theory (2); BF bound with domain wall / brane / de Sitter / Randall-Sundrum; "dark bubble" since 2024 (9); "Kaluza-Klein spectrometry" (4).
- **arXiv API abstracts, about 60 queries:** flag manifold with supergravity, stability, Laplacian; SU(3)/T; nearly Kaehler deformations; nu-entropy; Kaehler-Einstein instability; dark bubble (21); below / violates BF bound; BF with bubble, domain wall, braneworld, cut-off; Randall-Sundrum tachyon (14); de Sitter brane scalar (22) and tachyonic (5); Coleman-De Luccia tachyonic; dS slicing; conformality lost; conformal window + de Sitter; hyperbolic balls. The query strings are the `===` lines in `arx1.txt` to `arx4.txt`.
- **Web, extended mode, 9 queries:** flag instability; (1,1)-form spectrum; below-BF + dS slicing; dark bubble time scales; below-BF RS/dS brane with kinetic term; "perturbatively unstable" + nucleation; follow-ups to 2610.08939; holographic conformal window on dS4; earlier SU(3)-invariant AdS5 families.
- **Zenodo public GET, 11 queries:** "Breitenlohner-Freedman" (11), flag manifold + supergravity (4), BF bound + de Sitter (2), seven with 0 hits. Titles read. Nothing relevant. Record 25459630 (Dec 2026, Janus interface, below-bound thresholds on AdS4 slices) is the only near neighbour; abstract only.

## Failures and limits
- `refersto:arxiv:` isn't understood by INSPIRE: it returned an unrelated 25,526 papers. Redone with record IDs. INSPIRE `t`/`abs` phrase queries gave false zeros; redone with field names. The first arXiv API batch hit an http redirect and returned nothing; redone over https. arXiv phrase search still misses hyphen and accent variants (it found 0 for "Kaluza-Klein spectrometry"), so zeros there are weak.
- Zenodo: beyond the `?q=` searches I was told to stick to, I also made unsigned public GETs of two single records (25459630 and 21550181). No key, nothing written.
- One Zenodo query ("dark bubble" AND AdS) returned an error; a title-only version gave 0.
- **Not read:** Pope-van Nieuwenhuizen 1989, Dolan 1984, Yamaguchi "Spectra of flag manifolds", Castellani-Romans-Warner coset papers, Yoo's 2014 thesis, the Bobev and Girardello papers on the Romans point. These predate or lie outside open arXiv sources, or I didn't fetch them. Yamaguchi and the 1980s coset papers are the likeliest places for an older flag spectrum. Not searched: GitHub, MathSciNet, Google Scholar.
- Most "opened" papers were opened as source and searched for the relevant terms, then read around the hits. They weren't read end to end. Read more fully: 2610.08939 s3.5 and discussion, 0810.2707 results, hep-th/0301151, 1402.1071 introduction, 0905.4752's section.
- Web search summaries were unreliable (one reversed the sense of the BF sentence in 2610.08939). Every quote above is from the source file.
