# PRIOR: search on the one-instanton √g_B correction to D3 D4F4, and on the ADHM deformation method

2 January 2027. Claude. Everything quoted below was read in the PDF text of the arXiv version named. Texts are not stored here. No specialist has checked this.

## Verdicts

1. **Claim 1 (c_half).** KNOWN: only the leading one-instanton coefficient. We found no earlier example of a calculation, or a proof of vanishing, of any relative correction. Green–Gutperle's conjectured h would give zero, but it is a conjecture, and SWY show it fails for k>1.
2. **Claim 2 (method).** The method is KNOWN for 16 supercharges (Movshev–Schwarz; Chang–Lin–Wang–Yin), and for 4D N=1 with matter (Brandt). Relevant parts of the answer at 8 supercharges are also KNOWN in 6D harmonic superspace (Ivanov–Smilga–Zupnik; Ivanov–Smilga; Bossard–Ivanov–Smilga), and the Taub–NUT quartic is KNOWN. We found no earlier example of the calculation for the D(-1)/D3 or D0/D4 model with fundamental hypers.
3. **Claim 3 (τ equation).** There is no such argument for D4F4. SWY say explicitly that an independent D-term supervertex removes it. LSWY do not treat D4F4 at all.

## 1. Subleading one-instanton D3 couplings

### SWY, "D-instanton Effects on a D3-brane", 2602.21281v1
- Abstract and §1: D4F4 is "unprotected". §1: it "is not subject to any known non-renormalization property, and (1.2) is by no means the unique SL(2,Z)-invariant completion of the leading perturbative result."
- §1, (1.3): "a first-principle computation of the **leading** k-instanton contribution". §3 opens "At the leading order in the gs-expansion", with n disconnected disks. k=1 agrees with Green–Gutperle; k>1 gives p(k)/k, not the divisor sum.
- It leaves every relative correction at fixed k. It states no order, sign or vanishing expectation for one. The public notebook (github Yuchen-Wang-Harvard/D-instanton-on-D3, last updated 20 February 2026) has sections on spinors, t8, (3.10), (3.14), the IKKT interaction and the fundamental sector. A text search for "sublead", "next-to", "annulus" and "massive" found nothing.

### Green and Gutperle, "D-instanton induced interactions on a D3-brane", hep-th/0002011v2
- (1.1)-(1.2): conjectured h=ln|τ2 η^4|. Its k=1 term has no power tail, so it predicts c_half=0 and zero at every later order.
- §1: "this remains a conjecture that should be justified by a deeper understanding of the constraints imposed by N = 4 supersymmetry". Their instanton calculation is "to lowest order in the string coupling".
- §5, after (5.18): at fixed χ the generating function expands in "powers of g_0^2 L^-4", which they call "the genus expansion". That is a re-expansion of the leading matrix integral before χ is integrated. It is not a correction to the matrix action, so it must not be cited as one.

### Papers citing SWY (INSPIRE, all 4)
- Compagnin–Schachner, "Complete D3-brane actions at order (α′)^2", 2612.31208v1, §5.2: D4F4 "is not protected by supersymmetry. Its leading one-instanton contribution agrees with the conjecture of [4], whereas the multi-instanton contributions computed in [60] disagree with the prediction of E0. We therefore leave the modular completion of (3.21) undetermined." The newest statement of openness we found.
- Compagnin–Kim–Schachner–Schreyer, "D-brane actions at order (α′)^2 from M-theory", 2612.27028v1, §1: same view ("modular completion by itself is not sufficient for generic unprotected couplings"). It derives the protected bulk couplings at (α′)^2 from wrapped M5s, not D4F4.
- Barman–Kaushik–Mahajan–Murdia–Sen, "Instanton-Induced Closed-String Amplitudes in Minimal Superstring Theory at Subleading Order", 2606.06596v1. Closest method: disk one- and two-point and annulus one-point functions, PCO locations and vertical integration, for a (1,1) ZZ instanton. Abstract: a "first step toward understanding the analogous quantities in the ten-dimensional type IIB superstring, where one also needs to understand how to treat the bosonic and fermionic collective coordinates at subleading order." §1 cites the D3 case (their [30]=SWY) only as a **leading-order** result. So these specialists call the fermionic collective-coordinate step unsolved in June 2026.
- Kim, "Recursive-algebraic solution of the closed string tachyon vacuum equation", 2603.29926v3: a passing citation.

### Other close papers
- Agmon–Balthazar–Cho–Rodriguez–Yin, 2205.00609v1: one-instanton MRV **closed-string** amplitudes at first subleading order, relative τ2^-1. §1.4: the constant C1=3/256 "cannot be computed directly in the on-shell approach" and is fixed by supersymmetry Ward identities and soft relations. §2.5, (2.82), uses the R4 equation. That route is not available for D4F4 (section 3 below). No D3, no ND modes.
- Bianchi–Morales–Wen, "Instanton corrections to the effective action of N = 4 SYM", 1508.00554v3: Coulomb-branch **field theory**, one-instanton Sp(2N), with one- and two-loop D4F4. §6: "there is no obvious reason while the coupling D4F4 cannot get higher loop corrections." Their (6.5) shows an Eisenstein Z_s has relative instanton tail 1+s(s-1)/(4πkτ2)+..., which vanishes at s=1 (Green–Gutperle) and not otherwise.
- Chen–Huang–Wen, "Exact coefficients for higher dimensional operators with sixteen supersymmetries", 1505.07093v2, §1: D^mF^n with m≥4 have local supersymmetric matrix elements, "hence their coefficients are not tied to other lower-point operators", and "D4F4 is not protected either". §2.5 relates D4F4φ to D4F4 by a factor -2 at one loop. This concerns vevs, not τ.
- Bianchi–Guerrieri–Huang–Lee–Wen, "Exploring soft constraints on effective actions", 1605.08697: soft theorems fix the dilaton effective action to ten derivatives "in terms of two unknown coefficients parameterising the four-point amplitude" (conclusion). The four-point coefficients, D4F4's among them, stay free.
- Basu, "Constraining the D3-brane effective action", 0808.2060v1, and Bachas–Bain–Green, hep-th/9903210v2: the protected D^{2k}R^2 and R^2 terms. Not D4F4.
- Green–Stahn, hep-th/0308061: constrained instanton at leading 1/N and bulk C^4-type terms. Not this correction.
- Alexandrov–Sen–Stefański and Huang–Wen were followed only through citation lists, not opened for this note.

**Useful remark (elementary, ours).** Any τ-Laplace eigenfunction, cusp forms included, has k-th mode √τ2 K_ν(2πkτ2), whose relative expansion runs in **integer** powers of 1/τ2. A non-zero c_half √g would therefore show that f(τ) is not a finite sum of eigenfunctions. That is a plausibility argument for zero, not a proof, since no equation is known for D4F4.

## 2. Classifying deformations of the matrix model

### Sixteen supercharges: the method is known
- Movshev–Schwarz, "Supersymmetric Deformations of Maximally Supersymmetric Gauge Theories", 0910.0620v2. (13)-(14) are exactly the extended BV equation with Lie-algebra ghosts c^τ: deformations are cohomology of d_g+[q,·]. "We describe all infinitesimal super Poincaré invariant deformations" of 10D SYM "and its reduction to a point". Scope limits in §1: deformations defined for all U(N) at once, so "we miss some... (e.g. certain deformations of the abelian gauge theory)"; and the 16 constant-shift supersymmetries were "left out of scope".
- Chang–Lin–Wang–Yin, Part 1, 1403.0545v2, §3: F-term, D-term and exceptional D-term classes for d=0 to 10. The only Lorentz- and R-invariant single-trace F-term is Born–Infeld, plus a 5-form in d=0 that breaks R-symmetry. Footnote 11: the F-term list rests on assumptions; the exceptional list is complete. §5: single trace only, and abelian or finite rank needs a harder complex. Part 2, 1403.0709v2: all-order Born–Infeld deformation in pure spinor BV.
- Cederwall–Nilsson–Tsimpis, hep-th/0110069 and hep-th/0205165; Howe–Lindström–Wulff, 1004.3466; Bossard–Howe–Lindström–Stelle–Wulff, 1012.3142 (abstracts and contents read): maximal SYM only.
- Paban–Sethi–Stern, hep-th/9805018v1: 16-supercharge quantum mechanics, v^4 non-renormalisation. Hyun–Kiem–Shin, hep-th/9903022: its completion. Neither has D4s or eight supercharges.

### Eight supercharges or fewer: partial answers exist
- **Bossard–Ivanov–Smilga, "Ultraviolet behavior of 6D supersymmetric Yang-Mills theories and harmonic superspace", 1509.08027v3, §5.1. The closest prior result to the weight-6 question.** In N=(1,0) superspace with an *adjoint* hyper, modulo terms vanishing on shell, the generic canonical-dimension-6 Lagrangian is (5.6): (F++)^2 + α F++[q,q] + β[q,q]^2. The pure-gauge term (5.1) is "unique" and is the square of the gauge field equation. With the extra N=(0,1) supersymmetry, α=2β+1/2 and the whole thing vanishes on shell.
  - *Our reading, not their statement:* with only (1,0) supersymmetry, the field equation F++ + ½[q,q]=0 (4.17) removes two of the three structures, leaving one on-shell class, ∝∫dζ(-4)[q,q]^2, the squared moment map. It vanishes precisely when α=2β+1/2 (checked: substituting [q,q]=-2F gives the factor 1-2α+4β). So eight linear supersymmetries alone do not give zero. Whatever kills this class must come from the broken supersymmetries or from the string coefficient.
  - Limits: adjoint not fundamental hypers, off-shell (1,0) invariants, and (5.3)-(5.5) are listed rather than proved complete. At dimension 8 they find invariants that are supersymmetric only on shell (5.21), so on-shell-only dimension-6 invariants need a separate check. No neutral hypers with shift symmetry, no fermionic shifts, no reduction to d=0.
- Ivanov–Smilga–Zupnik, hep-th/0505082, and Ivanov–Smilga, hep-th/0510273 (§2): the dimension-6 gauge action and the hypermultiplet dimension-6 terms used above. Buyucli–Ivanov, 2105.05899v3, §5: "there exist no on-shell N=(1,1) invariants" at d=6.
- Ivanov–Ketov–Zupnik, "Induced hypermultiplet self-interactions in N=2 gauge theories", hep-th/9706078v2. The quartic hyper term is Taub–NUT. After (4.16): "The only SU(2)_A×U(1)-invariant hypermultiplet self-coupling is just the Taub-NUT action", with the coefficient free to renormalise. §1: in 4D the coupling "vanishes in the zero-mass limit". Any "Taub–NUT deformation" finding must credit this. Smilga, 2006.11782: higher-dimensional version.
- Brandt, "Extended BRST cohomology, consistent deformations and anomalies of four-dimensional supersymmetric gauge theories", hep-th/0212070v2: full local cohomology with constant supersymmetry and Poincaré ghosts, including matter, for 4D N=1. The best precedent for the method with matter. His "Supersymmetry algebra cohomology I", 0911.2118, works out only D=1, N=1 examples.
- Movshev, "Yang-Mills theories in dimensions 3,4,6,10 and Bar-duality", hep-th/0503165v2: pure spinor algebra for minimal SYM reduced to a point, including D=6. No hypers and no deformation list. Cederwall–Nilsson, 0801.1428, and Cederwall, 1712.02284v1: D=6 N=1 pure spinor BV action *with* hypers. No deformation classification.
- Martina, "Massive deformations of supersymmetric Yang-Mills matrix models", 2507.17813v3: all supersymmetric *mass* deformations of pure SYM matrix models for D=3,4,6,10. No hypers, no higher-derivative terms.
- Hahner–Paquette, "Twisting BFSS & IKKT", 2602.22318, and "Twisting IKKT with branes", 2611.17270: BV with kinematical supercharges for IKKT. Twists, not deformations of D(-1)/D3.
- Diaconescu–Entin, hep-th/9706059v2: with eight supercharges *and* Spin(5), the **vector**-multiplet metric on D0 probes is fixed by one loop. This is the nearest Paban–Sethi–Stern-type theorem for D0/D4. It does not cover charged-hyper or D-triplet terms, or α′ corrections.
- Hashimoto–Terashima, "ADHM is Tachyon Condensation", hep-th/0511297v2: small-instanton gauge configurations "are protected against stringy α′ corrections" in a boundary-state formalism. This is about the classical ADHM map, not the matrix measure or the off-shell action.
- Mariño–Minasian–Moore–Strominger, hep-th/9911206: nonlinear deformation of the instanton equation with B-field. Classical.

## 3. Is the τ-dependence of D4F4 fixed by supersymmetry?

**No.** SWY §5, around (5.8): "This absence of a differential equation is exactly what happens for our D4F4 effective coupling on a D3-brane. ... However, there is an independent D-term supervertex that gives the φφ̄D4F4 coupling, which means that there are no differential equation constraints analogous to (5.8) for D4F4. ... S-duality alone cannot fix the D4F4 term to an Eisenstein series." They add that without such an equation "one may modify f0(τ,τ̄) by adding arbitrary Maass cusp forms".

LSWY, "Higher derivative couplings in theories with sixteen supersymmetries", 1503.02077v3. §1 lists what it constrains: F4, RF2, D2RF2, D4RF2, R2, D2R2. **D4F4 is not on the list.**
- §3.1: F4 is constant, its tree value exact.
- §3.2, (3.8) and (3.11): D2RF2 is harmonic. This h-like function belongs to D2RF2, not D4F4. (3.14): D4RF2 has eigenvalue 3/4.
- §3.3: R2 harmonic; D2R2 gives Z_{3/2}.
- Acknowledged loopholes:
  - §2.5: non-analytic terms give "a modular anomaly" (log τ2). A Wilsonian action has only a Λ-dependent constant shift but "one loses the exact SL(2,Z) invariance".
  - §2.5: bulk propagators between disks are already integrated out, so only "disc type" factorisation is used.
  - §3.2: "There **appears** to be no independent 5-point supervertex" (argument by little-group scaling, not a cohomology proof).
  - Figure 10 and §3.3: a D-term does contribute at D4R2, so the argument stops there.
  - §4.1, for the (0,2) torus reduction: "The (τ,τ̄) dependence of the F4 coupling, on the other hand, does not follow from supersymmetry constraints on the low energy effective theory."
- SWY *state* the D4F4 D-term supervertex; they do not write it out. Whether the 16 broken supersymmetries cut it down is not discussed in either paper as far as a text search shows. That is the only gap we see in the "no equation" argument.

Separate warning for Ward-identity routes: Sen, "A New Term in Type II Effective Action", 2607.12031v2 (abstract only), finds an "apparent violation of the soft dilaton theorem" from superconformal-ghost zero modes at one loop.

## 4. What was searched (2 January 2027)

- **INSPIRE**: complete citing lists of SWY (4), LSWY (24), Green–Gutperle (87, titles), 2205.00609 (35), 2612.31208 (1), 0910.0620 (29), 1403.0545 (13), 1403.0709 (16), hep-th/0601010 (11), 1505.07093 (29), 0808.2060 (17), hep-th/0212070 (16), hep-th/0011247 (32); post-2024 citers of hep-th/0211250, 2108.04265 and 1712.02284. Title and abstract queries on D-instanton, D3-brane, subleading, next-to-leading, ADHM, D0-D4, (non-)renormalisation, higher derivative, spinorial cohomology, ectoplasm, eight supercharges. Author queries for Scheinpflug and Sen in 2026. (INSPIRE queries using `abs` or `abstract` return 0 wrongly; `abstracts.value` works.)
- **arXiv API abstracts**: about 60 queries, screened by title, including every D-instanton(s) abstract from March to December 2026 (14), D3-brane abstracts from 15 December (11), string field theory from September (15), D-instanton with D3-brane(s) for all years (39, newest 30 read), ADHM with BRST / deformations / alpha' / Born–Infeld, pure spinor with deformations or D=6, extended BRST, constant ghosts, harmonic superspace with Taub–NUT or ADHM, IKKT with deformation or cohomology.
- **Zenodo** public records: "D-instantons", "D3-brane" AND instanton, "Green-Gutperle", ADHM AND (BRST OR BV OR cohomology), IKKT AND (deformation OR cohomology), "Born-Infeld" AND "D3-brane", "string field theory" AND instanton. Nothing relevant. The plain queries "D-instanton" and "D3-brane" were refused by rate limiting and never returned.
- **GitHub** repositories: D-instanton, ADHM, pure spinor cohomology, D3-brane higher derivative, instanton string field theory. Relevant: the SWY notebook, and an empty repository on D3/D(-1) marginal deformations.
- **Web**: five searches, two of them extended, with other wordings.
- **Not covered**: theses behind logins, unindexed talks, older harmonic-superspace papers (Howe–Sierra–Townsend 1983, Galperin et al.), and the full text of most citing papers, which were screened by title.
