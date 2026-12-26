# Literature check: causal compactness bound (A) and "heaviest is most compact" (B)
26 Dec 2026. READ = I read the text cited. INFER = my deduction or my own floating-point numerics. C = GM/(Rc^2).

## A. No proof found, for s = 1 or general s
READ
- Urbano & Veermae 1810.07137, Sec. 2.2, Eqs. (20),(22) (general s): "Although a rigorous analytic proof of this statement is missing, it is supported by numerical studies which has so far failed to provide counterexamples." Also: a LinEoS with smaller omega can give "a more compact star if the central density and pressure are fixed".
- Zhao & Lattimer 1808.02858, near Eq. (21): "Koranda, Stergioulas and Friedman have conjectured ... s = 1. Although not proven, it has been empirically demonstrated". Table II beta_max: s=1 0.3542; 5/6 0.3429; 2/3 0.3279; 1/2 0.3060; 1/3 0.2708; 1/5 0.2209.
- Alho, Natario, Pani, Raposo 2307.03146, Eqs. (75),(76): "it has been recently conjectured" 0.364 causal, 0.354 with radial stability. 2202.00043 quotes both by citation.
- Koranda, Stergioulas, Friedman astro-ph/9608179: subject is minimum PERIOD. Sec. 4 heading "NUMERICAL EVIDENCE IN SUPPORT OF THE MINIMUM-PERIOD EOS". Optional FPS matching at 0.1 fm^-3; allows a constant-pressure jump.
- Haensel, Lasota, Zdunik astro-ph/9905036 Sec. 3: "It is therefore rather natural to expect ..."; 2C = 0.7081, density continuity assumed; jumps delegated to Gondek & Zdunik.
- Gondek & Zdunik 1995 (Acta Astron. 45, 319; pp. 319, 320, 325 read): one jump between two s=1 phases, numerical, "special model of matter; self-bound with the sound velocity equal to c"; "the most compact stars ... are those without phase transition".
- Saha & Mallick 2410.21877v3 (20 Oct 2026), Sec. 3.1, Eq. (11), Fig. 2: grid 0<=q<=0.9, 0<=j<=3, one jump between stiff phases; "deltaC >= 0 everywhere, to within the numerical accuracy". Numerical, and C is that of the maximum-mass star only.
- Lindblom 1984 (ApJ 278, 364), Sec. II, Table 1: known crust below rho0, causal above; numerical z_max 0.858-0.883 for rho0 = 5-1 x 10^14. No radial-stability condition found in the text.
- Chitre & Hartle 1976 (ApJ 207, 592): the MASS bound. Rhoades-Ruffini "calculation of the maximum mass is therefore not complete"; "we have rigorously calculated an optimum upper bound ... only to the extent that our numerical integrations of the finite number of stationary configurations are indicative of the behavior of the whole infinite set". Allows density jumps; also explains why restricting to continuous densities is not legitimate.
- Hartle & Sabbadini 1977: mass only.
- Lattimer & Prakash astro-ph/0612440, 1012.3208; Van Oeveren & Friedman 1701.03797: repeat the claim by citation. Moustakidis 1608.00344: no compactness proof found.
- github.com/senamakel/key-problems, problems/21-neutron-stars (public, 20 Dec 2026, not refereed): "Step 2 (that no causal matter is more compact) is not proved"; reduces the non-stability version to a 3-variable control problem, barrier missing; claims interval-certified values 0.35404-0.35405 (max mass) and 0.36376045-0.36376046 (peak) for p = eps - eps0 at p_c 0.05 to 40. I did not run the certificates.

### Without stability
- Heinzle 0708.3352, Thm 3.1, Cor. 3.2, Eqs. (20)-(22): proved. p/rho < 1, non-decreasing EOS: 2M/R <= 6/7, C <= 3/7 = 0.4286. Not claimed sharp. BEST FULLY PROVED BOUND FOUND.
- Karageorgis & Stalker 0707.3632 Thm 4.1(3), Eq. (4.3): isotropic p <= mu: 2m/r <= 0.865, C <= 0.4325.
- Andreasson gr-qc/0702137: 8/9 at Omega = 1. No sound speed.
- Hadzic, Lin, Rein 1810.00809; Hadzic, Lin 2006.09749: assume 0 < dP/drho <= 1 for stability theorems; compactness only via 8/9.
- Reintjes & Xia 2511.14287: rigorous existence with density jumps; no causal bound.
- Fujisawa, Saida, Yoo, Nambu 1503.01517, Eqs. (12),(24),(26b),(30): variational argument plus numerics, 0.3636403; not a proof.
INFER
- Heinzle with p <= s eps gives 2C <= (8(1+s)^2-8)/(9(1+s)^2-8); s = 1/3: C <= 7/18 = 0.389, against conjectured 0.2708.
- The "3/8 under dominant energy" attributed to Barraco & Hamity by Fujisawa et al. (and by the GitHub notes) is false for general non-decreasing EOS: eps = max(1,p) has p <= eps everywhere and gives C = 0.39882 at p_c = 3 (py/dec.py). The abstract ties 3/4 to "a constant density star". So do not use 3/8 as proved. (That EOS violates dp/deps <= 1 for eps near 1, so it is not a counterexample to the causal bound.)
- My TOV: max-mass C = 0.354042 (p_c = 2.029 eps0); unstable peak 0.36376 (p_c = 5.21). Fujisawa's 0.36364 is slightly low, and its fixed-p_c claim fails: at rho_c=1, p_c=0.3, slope 1 gives 0.27327, slope 0.4 gives 0.28375 (py/lin.py).

## B. Counterexample exists, unrefereed; earlier papers contain the data without saying so
READ
- 2510.12870v2: "While we can prove this conjecture for a rather large class of solutions, its general proof is still lacking". Eq. (7) C_max = C_TOV; Eq. (8) monotone version. Sec. 2 on transitions: "while we do not explicitly introduce strong first-order phase transitions for which cs^2=0, EOSs closely approximating first-order phase transitions, i.e., with cs^2 ~ 0.01-0.1, are naturally present ... we find that our results apply unchanged also in the presence of strong first-order phase transitions." No exclusion of twin or disconnected branches. Ensemble cut M_TOV >= 2.18.
- SciPost: Reports 1 (14 Nov 2025) and 2 (17 Dec 2025) public, anonymous; neither raises twin stars. Crossref: no update/erratum record. arXiv: v1, v2 only. INSPIRE 14 citers: no comment by title.
- GitHub repo above, PR #1, merged 20 Dec 2026: eps = 1+p for p < 1/5, eps = 5+p above. States the conjecture fails if a stable third family counts; 0 violations in 3000 random EOS on the first branch alone.
- Haque, Rezzolla, Mallick 2602.02654v2, Sec. III D, Fig. 5, Table III: category II, hadronic max 2.010, twin max 1.754 and 1.389 Msun; App. A3 "the stars on TB and HB are linearly stable". Does not cite 2510.12870 or discuss it.
- Christian, Zacchi, Schaffner-Bielich 1707.07524 Sec. III B, Category II, Fig. 5: second branch about 1.66 Msun at 9.2-10.5 km against 2.02 at 13.15 km (figure reading).
- Montana et al. 1811.10929: also has category II.
INFER (my TOV runs)
- GitHub EOS (py/toy.py): heaviest star M=0.04269, C=0.20166; p_c=3: M=0.03531, C=0.25620; second maximum M=0.03900, C=0.3134 at p_c about 9.1. Confirmed. Mass minimum at 0.965 grid, so p_c=3 is on the rising branch.
- Haque et al. purple EOS (py/pp.py): 2.00 Msun, C=0.208 against 1.755 Msun, C=0.283. Causal, no exact jump (cs^2 0.012-0.033).
- These refute the "any EOS" wording if all stable branches count. They do not refute the claim restricted to one connected branch, nor directly the filtered ensemble result (M_TOV >= 2.18).

## Not opened
Rhoades & Ruffini 1974 (abstract only); Hartle 1978; Haensel & Zdunik 1989; Barraco & Hamity 2002 (abstract only). Gondek & Zdunik pp. 321-324 not read; Sabbadini & Hartle 1973 not read.
## Citation coverage
INSPIRE keyword scans of citers: KSF, HZ89, HLZ, Urbano-Veermae, Barraco-Hamity, Heinzle, Karageorgis-Stalker, Fujisawa, Moustakidis, Alho (two papers), Boskovic-Barausse, Rezzolla-Ecker (some only post-2017). Not scanned: Rhoades-Ruffini, Hartle 1978, Lindblom, Lattimer-Prakash, Zhao-Lattimer, Van Oeveren-Friedman, Andreasson, Hadzic et al. Two web searches. Google Scholar not used.
## Housekeeping
Ten unrelated downloads of mine were briefly in the parent folder r/; deleted by name. Nothing else outside starlit touched.

# Second pass (26 Dec 2026)
SUPERSEDES the first pass on two points: (1) "no proof found" was wrong, Zenodo had not been searched; (2) the 20 Dec GitHub counterexample to B was not the first.

## Verdict
NOT FIRST for s = 1. An unrefereed, public, DOI-stamped record claims the full stable theorem. No proof found for s != 1 with stability (0.2708 at s = 1/3).

## READ: the claimed proofs (statements read in full; proofs and certificates NOT checked by me, code not run)
1. Yukie Maeda, "Radial stability of relativistic stars with sound speed at most the speed of light: the compactness bound GM/(c^2R) <= 0.35404... under the stability condition of the reference formulation", Zenodo 10.5281/zenodo.25156723, v5.0, 13 Dec 2026 UTC (v1.0 11 Dec 2026, conjecture; v4.0 12 Dec, whole class). Concept DOI 10.5281/zenodo.25076590.
   - Class S: rho >= 0 bounded measurable, p Lipschitz, 2m < r, TOV a.e., rho - p non-increasing outwards. Contains every barotropic star with 0 <= dp/drho <= 1; density jumps and zero or positive surface density allowed.
   - Corollary Z.1: "Let (rho, p) in S, with radius R and mass M, and suppose that psi > 0 on (0, R). Then M/R <= C_s, and equality holds if and only if the star coincides with the star sigma_M up to a null set." C_s = 0.35404248958851221300...
   - psi > 0 = no unstable radial mode for the reference response Gamma_1 p = rho + p, slow conversion at jumps (Thm F.4, Cor V.5).
   - Corollary Z.2: same bound for any star with no unstable mode for some response gamma <= 1, rapid conversion at finitely many jumps, slow at the rest. Corollary V.4: star's own EOS, p'/rho' bounded below near the centre.
   - Open by its own account (Sec. 4): own-EOS stability without that lower bound near the centre; responses with int dr/Gamma_1 = infinity; infinitely many rapid interfaces; Conjecture C.2.
   - "Nothing in this record has been refereed by a human mathematician." Proofs written by AI systems; partly computer-assisted (Prop. T.7).
2. Maeda, "Relativistic stars with sound speed at most the speed of light: the sharp compactness bound GM/(c^2R) <= B* = 0.36376045...", Zenodo 10.5281/zenodo.24654818, v2.0, 29 Nov 2026 UTC. Theorem C: "For every star of the class S, GM/(c^2R) <= B*", equality only for the linear star. No stability. Computer-assisted. Cover note Sec. 4 item 3: "Nothing about sound-speed limits other than 1". Same review status.
3. Enzo Cabrera Iglesias, "Rigorous Bounds on the Critical Sound Speed for Light Rings in Relativistic Perfect-Fluid Stars...", Zenodo 10.5281/zenodo.24958313, 8 Dec 2026. Theorem 3 (dp/deps <= 1/3, smooth EOS, no jumps, no stability): H < 9/10, "Consequently M/R <= 3/10".
4. Same author, "The Sharp Universal Sound-Speed Threshold for Light Rings...", 10.5281/zenodo.25060332, 10 Dec 2026. Theorem 2: "Every star with cap V < b_c has max H < 1, including the surface", b_c = 0.6234686919...; so M/R < 1/3 there. Sharp. Smooth, no jumps, no stability. Computer-assisted, AI-assisted, unrefereed.
   Also 10.5281/zenodo.23740962 (28 Oct 2026): 2m/r < 5.0351 V. And 23004305, 23004364, 23004591: density-contrast bounds, not global.

## READ: others opened
- Luz & Carloni 2405.06740, Sec. IV: conjecture (not proof) that perfect-fluid stars are unstable for M/R above about 0.368.
- Hao & Xu 2610.32138 (Oct 2026): Thm 1.1, 1.2, turning-point principle for liquid stars including p = rho - rho_s; no compactness bound.
- Negi astro-ph/0403492 (0.34056) and astro-ph/0606022 (0.3389): "absolute" bounds claimed from particular models (homogeneous sphere; two-density model). 0.3389 and 0.34056 are both exceeded by the stable linear star at 0.35404, so not general bounds.
- Blaschke 2604.03204: mass bound; no compactness match. Apostolidis et al. 2609.36025: tidal-response bounds; not compactness. Islam 1969, 1970: general inequalities, no sound speed.
- Dylan Z. Liu, "Nuclear theory and perturbative QCD allow neutron stars inside their own photon sphere", Zenodo 10.5281/zenodo.23432934 (first version 14 Oct 2026): twin star at 2.0886 Msun, 10.703 km, C = 0.2882, "so the conjecture misses by 18.21 per cent"; radial mode checked under rapid conversion. EARLIEST explicit counterexample to Rezzolla-Ecker found.
- key-problems repo: main last commit 20 Dec 2026 10:50 UTC; branches and PRs 1-3 read; no change since. Causal bound still "not proved" there; does not cite Maeda.

## INFER
- My TOV runs agree with the constants: C_s 0.35404, B* 0.36376, and linear family peak C = 0.3333 at s = 0.62347 (py/s13.py).
- s = 1/3: linear family 0.2708 at maximum mass, 0.2806 unstable peak. So Cabrera's 0.30 is not sharp and the stable value is open as far as found.
- Remaining room: stable theorem for general s; independent human-checkable proof; the cases Maeda lists as open.

## Coverage
INSPIRE title+abstract filter over all citers: Rhoades-Ruffini 631, Hartle78 115, Haensel-Zdunik 134, Barraco-Hamity 107, KSF 122, Lattimer-Prakash 1532/1421/1053/140/666, Van Oeveren-Friedman 46, Zhao-Lattimer 128, Heinzle 2, Karageorgis-Stalker 55, Andreasson 197, Alho et al. 41/55/18, Hadzic et al. 18/20, Fujisawa 15. 392 hits, titles read. OpenAlex: Lindblom 129, Hartle78, HZ89, BH02, Chitre-Hartle, Hartle-Sabbadini. Semantic Scholar: Lindblom 98, BH02, HZ89, CH76, Heinzle, Fujisawa, Rhoades-Ruffini 535. zbMATH: keyword search and Fujisawa summary only; one query failed. arXiv 2025-26 API, Zenodo, web.
## Not opened
Paywalled: Rhoades-Ruffini 1974, Hartle 1978, Haensel-Zdunik 1989, Barraco-Hamity 2002, Bondi 1964, Brecher-Caporaso 1976, Hochron 1993, Haggag 2003 and 2023 (optimal control; abstracts show equilibrium and rest-mass problems, not M/R). MathSciNet: no access. "Compactness bounds of spherically symmetric static objects" (undated thesis-like item citing Barraco-Hamity) not located.

## Reference list (titles checked against arXiv, Crossref or Zenodo)
Buchdahl, General Relativistic Fluid Spheres, Phys. Rev. 116, 1027 (1959)
Chandrasekhar, The Dynamical Instability of Gaseous Masses Approaching the Schwarzschild Limit in General Relativity, ApJ 140, 417 (1964)
Rhoades & Ruffini, Maximum Mass of a Neutron Star, PRL 32, 324 (1974)
Chitre & Hartle, Stationary configurations and the upper bound on the mass of nonrotating, causal neutron stars, ApJ 207, 592 (1976)
Hartle, Bounds on the mass and moment of inertia of non-rotating neutron stars, Phys. Rep. 46, 201 (1978)
Lindblom, Limits on the gravitational redshift form [sic] neutron stars, ApJ 278, 364 (1984)
Haensel & Zdunik, A submillisecond pulsar and the equation of state of dense matter, Nature 340, 617 (1989)
Koranda, Stergioulas & Friedman, Upper Limits Set by Causality on the Rotation and Mass of Uniformly Rotating Relativistic Stars, ApJ 488, 799 (1997)
Haensel, Lasota & Zdunik, Maximum redshift and minimum rotation period of neutron stars, astro-ph/9905036
Barraco & Hamity, Maximum mass of a spherically symmetric isotropic star, PRD 65, 124028 (2002)
Andreasson, Sharp bounds on 2m/r of general spherically symmetric static objects, JDE 245, 2243 (2008)
Karageorgis & Stalker, Sharp bounds on 2m/r for static spherical objects, CQG 25, 195021 (2008)
Heinzle, Bounds on 2m/r for static perfect fluids, 0708.3352
Fujisawa, Saida, Yoo & Nambu, Maximum mass of a barotropic spherical star, CQG 32, 215028 (2015)
Lattimer & Prakash, The Equation of State of Hot, Dense Matter and Neutron Stars, 1512.07820
Zhao & Lattimer, Tidal Deformabilities and Neutron Star Mergers, PRD 98, 063020 (2018)
Urbano & Veermae, On gravitational echoes from ultracompact exotic stars, JCAP 04 (2019) 011
Hadzic, Lin & Rein, Stability and instability of self-gravitating relativistic matter distributions, ARMA 241, 1 (2021)
Hadzic & Lin, Turning point principle for relativistic stars, 2006.09749
Hao & Xu, Linear Stability and a Turning Point Principle for Barotropic Liquid Stars with a Free Boundary in General Relativity, 2610.32138
Alho, Natario, Pani & Raposo, Compactness Bounds in General Relativity, 2202.00043 (PRD 106, L041502)
Luz & Carloni, Adiabatic radial perturbations of relativistic stars: analytic solutions to an old problem, 2405.06740
Saha & Mallick, Causality and perturbative-QCD constraints on first-order phase transitions in neutron stars, 2410.21877
Rezzolla & Ecker, On the maximum compactness of neutron stars, SciPost Phys. 20, 014 (2026)
Maeda x2, Cabrera Iglesias x2, Liu: Zenodo DOIs above.
