# Prior-art search (AI search, 26 Dec 2026). "Read" = I opened the paper's text at the cited place.
Coverage limits: arXiv API abstract searches, two extended web searches per theme, citation trails. No INSPIRE full-text search. Absence of a hit is not proof of novelty.

## (a) Reduced mass functional: PARTLY KNOWN (neutral form KNOWN)
- Hertog-Horowitz-Maeda gr-qc/0307102 eqs (4)-(8): explicit mass m[phi] for time-symmetric data, exponential weight, volume term minimised over phi, integro-differential Euler-Lagrange equation. No horizon.
- Folkestad 2209.00013 eq (12): same with inner marginally trapped surface at fixed radius r0, any d, spherical; text says he minimises mass at fixed area. chk.py: (*) at Q=0 agrees with eq (12) with k=0 to 8-9 digits for d=3,4,5 (one integration by parts).
- Folkestad 2502.01723 sec 3.3 eqs (3.21)-(3.28): varies M at fixed r*, derives the ODEs, calls the extrema "likely subdominant hairy black holes" and constructs hairy holes numerically in sec 4.2. Does not prove extremum = static solution.
- Engelhardt-Nally 2611.21722 eqs (3.25)-(3.31): several scalars, field-space metric.
- General principle (stationary iff extremum of mass at fixed area/charge): Sudarsky-Wald PRD 46 1453 (1992) (known through gr-qc/9305023, original not read).
- Heusler gr-qc/9411054: Komar mass bounds only, not this functional.
- Hertog-Maeda hep-th/0409314 eq (4.2): reduced Euclidean minisuperspace action, lapse retained.
- Kiritsis-Niarchos 1205.6205: off-shell effective potential at finite T and density, function of vev, not functional of profile.
- Not found: the version with Q^2/Z(phi) term, planar, one-line criticality proof.
### Second variation
- Hollands-Wald 1201.0463 eq (4) E = d2M - (kappa/8pi) d2A - Omega d2J; footnote 8: for spherical static with matter it reduces to the unconstrained principle of Seifert-Wald gr-qc/0612121. Keir 1306.6087 extends to scalars+Maxwell. Local Penrose inequality: Figueras-Murata-Reall 1107.5785, HW sec 6.
  So "E is the second variation of energy at fixed entropy and charge" is KNOWN in general.

## (b) Canonical energy = Fisher information: KNOWN for balls in vacuum; PARTLY KNOWN for thermal branes
- Lashkari-Van Raamsdonk 1508.00897 eq (9). Reference state is the vacuum on a ball. Their "homogeneous perturbation" perturbs AdS towards the planar black hole. Their Discussion explicitly poses black-hole backgrounds as open/interesting.
- Lashkari-Lin-Ooguri-Stoica-Van Raamsdonk 1605.01075 (information inequalities). Hyun-Park-Yi 1603.02530 (modified canonical energy, hairy BTZ, Fisher only as motivation).
- D(rho||Gibbs)=beta Delta F: textbook; holographic use Blanco-Casini-Hung-Myers 1305.3182 (intro).
- Not found: homogeneous scalar perturbation of a thermal black brane as Fisher information. It is a two-line corollary; claim as an observation, not discovery.

## (c) Lower bound on v_B from stability/entropy/Fisher; exact v_B-Fisher relation: NOT FOUND
Nearest:
- Upper bound: Mezei 1612.00082 eqs (3.8)-(3.9); Feng-Lu 1701.05204 sec 6; Qi-Yang 1705.01728.
- v_B >= v_E: Mezei-Stanford 1608.05101 eq (2.1) from monotonicity of relative entropy to the thermal state; Mezei (3.13). THIS IS A KNOWN LOWER BOUND ON v_B USING THERMAL RELATIVE ENTROPY (by entanglement velocity). Also Afkhami-Jeddi-Hartman 1512.02695.
- D <~ v^2 tau_eq: Hartman-Hartnoll-Mahajan 1706.00019 eq (2): parametric lower bound on operator-growth velocity.
- Grozdanov 2008.00888: transport bounds through pole skipping.
- Thermodynamic equality: Feng-Lu (1.2),(1.7): v_B^2 = TS/(2 V_th P). See warning.
- Kumar 2606.28427: reverse isoperimetry from canonical energy; no v_B, Fisher or relative entropy mentioned; via Feng-Lu it touches the UPPER side.
- Saha-Gangopadhyay 2101.00887 computes both v_B and the Fisher metric of the hyperscaling-violating state; abstract and headings show no relation between them (not read line by line).

## (d) Two-sided statement: upper half KNOWN; lower half and pair NOT FOUND
Warning: Feng-Lu (1.7) says v_B^2=(D-1)/(2(D-2)) - (D-3)PhiQ/(2(D-2)(2M-PhiQ)), "valid even with scalar hair". For a neutral hairy brane it gives exactly the Schwarzschild value, but u>0 makes the inequality strict (2n v_B^2 = d q_h^-1/avg(q^-1) < d). So their identity (2.20) for V_th cannot hold there [my inference]. A referee will ask. RN check: (1.7) reproduces (3-q)/4 for n=2.

## (e) Neutral scalar hair always unstable / never equilibrium
Zero charge: mostly KNOWN.
- Never dominant: Xiao-Yang 2204.12239 sec II.B: planar, static, NEC, asymptotically Schwarzschild-AdS (chi = O(r^-(d+alpha))), any d: area at fixed mass is at most the Schwarzschild-AdS one, equality only there. Mohsenvand cites it.
- Unstable: Mohsenvand 2612.01537 sec XXIII.b eqs (191)-(195), App G: four bulk dims, several scalars, smooth massless vacuum, O(R^-3) falloff. Same trial sqrt(a) q.
- Example: Buchel 2011.11509 (every ordered branch unstable for all b studied, AdS4, all subdominant).
- Off-shell: Engelhardt-Nally Theorem 1: weak fake superpotential => every spherical dataset in AdS4 obeys Penrose inequality.
- Conjecture: Hertog gr-qc/0608075 (PET => no spherical hair, AdS-invariant b.c.); counterexample claimed in Folkestad 2502.01723 sec 4.2 (spherical, still subdominant).
- Hertog-Maeda hep-th/0409314: spherical AdS-invariant hair has one unstable mode and is thermodynamically disfavoured (numerical).
- Herzog-Stergiou 2610.33179 Supplement, "Planar Einstein gravity with scalar hair": neutral AdS4 entropy ceiling from warp-factor monotonicity.
- Buchel 2107.05086 sec 3: no-go theorem that the scalar-free (disordered) conformal phase is always perturbatively stable in two-derivative multi-scalar holography.
Remaining gap: all n>=2, general masses and mixed scale-invariant b.c. in the planar neutral instability theorem.
Boundary of truth:
- NONZERO CHARGE: FALSE. Promsiri et al 2302.04654: planar AdS4 Einstein-Maxwell-scalar, neutral massless scalar with Z(phi): scalarised branes have no unstable QNM found and are thermodynamically preferred. (numerical)
- SCALE-BREAKING b.c.: FALSE. Faulkner-Horowitz-Roberts 1008.1581 sec 2.2-2.3: double-trace coupling at zero charge gives hairy branes preferred below Tc (numerical).

- HIGHER DERIVATIVES: FALSE. Buchel 2610.38226: scalar-Gauss-Bonnet AdS5, source-free neutral conformal hair, entropically favoured (numerical). So 'two-derivative' is essential.

## Errors/risks in the brief
- No algebra error found in (*): checked against Folkestad at Q=0; coefficient 2F/(ns) follows from E=ATF.
- "NEW" label on (*) is wrong for the neutral functional.
- D(rho||sigma) step needs HRT entropy = horizon area of the trial data, leading order in N, and states existing; F is Fisher information of one trial family, model dependent.
