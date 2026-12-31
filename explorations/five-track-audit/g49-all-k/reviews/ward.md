<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Agent W report: Ward identity, convergence, selection (PR 151/152, pin)

Labels: PROVED (exact computation + written argument I checked), NUMERICAL, OPEN. Own derivation written first: derivation.md
(one guess in it was WRONG: I expected the cubic identity to select phases. It does not, see 3).

Reproduce (cwd = agentW, OMP_NUM_THREADS=1, ../venv/bin/python): model.py kernel.py susy_full.py split.py exact_ward.py map_newmc.py family.py valleys.py coerc.py mcphase.py mcan.py

## 1. Ward identity: PASS (PROVED)
- Own integer model (matrix units, chi as X_AB, no repo code). Cubic identity: 44x72=3168 unknowns, nullity mod 1000003 = 8; 8 explicit
  charges lifted to Q and verified over Q: all cubic and 1608 first-order coefficients per charge vanish. Hence exterior rank is 3160 in char 0 and
  there are exactly 8 constant-rho supercharges. No support, trace or covariance input (repo's independent.py takes the support from the certificate, as it says).
- map_newmc.py: explicit fermion map (det 1/16) and complexified linear boson map; residual 0.0 on all 44*72^2 coefs.
  Sampler V has all six fitted quartic coefs equal to -1/32 x the values my supersymmetry solver predicts. So newmc.py is exactly the susy action.
- Trace variations: on every charge v(Tr lambda_{ad,A}) = +-16 Tr W_{..}; FI shift v1 constant, on trace-lambda rows only. All three Tr W^c reached.
- Current J_i = rho_i^T (Pf M^-1) u: div J = 0 and dV.J = -Pf v_u checked mod 2147483629 at generic x, at a root of Pf (rank 70), and with
  direct deleted-pair Pfaffians (no inverse) at w=0 (rank 64), chi=0 (rank 64), a=0. Berezin argument never divides by Pf. Bounded complex sources: V bilinear in h, fine.
- Scaling Z_C(h)=C^6 Z_1(h/sqrt C): exponents re-derived (bosons -1, fermions +7). PASS.
- Controls: perturbing one rho entry gives div J != 0; flipping lambda-lambda sign violates 702 first-order equations.
- SWY (4.19) should read exp(-2kC J^2) for the printed source; repo already has this. 4th moment unaffected.

## 2. Convergence and flux: PASS (PROVED by repo's written majorant, which I checked line by line; my counts are an independent heuristic + NUMERICAL)
- True decay by hand count (24 zero modes, each pair costs L^-3), radial exponent incl. measure (integrand ~ R^e dR/R):
  all large -20; chi_cm only -6; one brane far in chi -14; separated in a (also Higgs branch) -8. Numerical slopes agree (valleys.py; MC noise ~ +-3 on single slopes).
  My printed prediction for row (f) was mislabelled (-24); the count gives -36, matching -34..-37.
- 70x70 minors at most +3: weakest flux chi_cm R^-4, OK. No missed direction found.
- Repo's crude majorant (-3,-12,-21) for Pf and (-2,-9,-18) for minors: exponents re-derived by hand; -2 < -1 is enough for L^1 of the current, then cutoff error O(1/L).
- Key coercivity ||V||^2 >= c|w|^4: my minimisation (175 starts, a up to scale 100) gives inf = 1/32 (NUMERICAL value; positivity PROVED by repo's contradiction argument).
  Control: with the opposite relative sign W+B the infimum is 0, so the sign of the D contraction is load-bearing for convergence.
- Uniformity: only for h in compact sets. Large h is handled through scaling, not by a uniform bound. Repo says so. At h=0 the argument also holds.
- Tail as C->0 at fixed h: exponent R^(5-6-12+4)=R^-9 re-derived; I did not re-prove constants or the coarea step.

## 3. Selection: PASS as a restricted theorem (PROVED), OPEN as physics
Shorter independent proof. Six Yukawa coefs c1(ll chi) c2(tt chi) c3(mb mu chi) c4(t a l) c5,c6(w). 4 fermion rescalings => two invariants
  I1=c1c2/c4^2, I2=c1c3/(c5c6) (repo's l, and q=I2/I1 up to normalisation).
- For ALL nonzero c the cubic identity has nullity 8: over C, rescaling chi and w as well maps any c to (1,..,1). So the Fierz identity never selects a phase.
- The first-order equation then fixes V up to overall scale:
  V = 16 I1^2 [XX]^2 - 8 I1 [X a]^2 + 32 (I1^2/I2) wXXw + tr(2(I1/I2) W - B)^2   (checked at 4 random c mod p, all 8 charges).
  Hence for fixed V: susy <=> I1, I2 at sampler values. Both directions. One line, one prime, no third differences needed.
- Without assuming covariance (731 weight-neutral quartics), V compatible with all 8 charges is 3-dim: the action plus the two weight-0 quadratics in Tr W^c. So V+f(Tr W) for any f, nothing else of this kind.
- COUNTEREXAMPLE to "susy fixes the number": V_k = V + k|T|^2 (T=trace moment), 8 charges kept, same Pfaffian, l=q=1, but
  Z(k)/Z(0) = (1+32 C k)^(-3/2) exactly (T is Gaussian with variance 16C). k=3/(32C) turns 3/2 into 3/16. The U(1) D-term normalisation is therefore a separate physical input.
  Repo has the deformation but not that it changes the value.
- Sign counterexample: mu -> w mu, w=e^{i pi/8}: l=q=1 kept, Pf -> -Pf. Within phases {1,i,-1,-i} det = a^-4 c^-16 (g1g2)^-8 = 1 always, so harmless for the readings discussed.
- MISSING ASSUMPTION (minor): splitting trace and SU(2) colour gives 9 Yukawa coefs and one more condition c5'/c5 = c6'/c6 (random 9-block: nullity 0; with it: 8).
  Repo's six-block family assumes U(2) colour replication. It says "additional colour structures are outside".
- DHKM (10.50-70) do not give the symmetry literally: (10.70a) chi quartic has the wrong sign, and with ordered sums the D normalisation is off by 2
  (M^2/8 gives -1/4 [a,a]^2; 10D SYM needs -1/2). My solver: d*t=1 required, d=1/2,t=+-1 fails. Repo states this too.
  DHKM supply the FORM (dx = L psi, L constant nonzero; dpsi quadratic after D). Given that premise plus fixed V incl. |T|^2, l=q=1 follows. The premise is physical, not derived from SWY's printed phases.
- Not covered: field-dependent rho(x), higher-fermion variations, non-susy reasons for equality of integrals. Trivial symmetries dx = eta dS/dpsi, dpsi = -eta dS/dx exist for any action, so "nonzero variational symmetry" must mean constant L != 0, as the repo states.

## 4. Code audit
- No tautology found in the Ward/rank code. Shared input: rank.py/allphases.py/susy_scope.py all exec the coefficient builder of full_vector_certificate.py; susy_scope is a new prime/lines, not an independent derivation (disclosed). My run is independent.
- Char-0 inference (rank mod p <= rank over Q(i)) is used in the correct direction.
- No rounding: exact arithmetic in ward/, rank, tail exponents. gi() in tail_check rounds only after asserting equality.
- Hidden contour: chi, a, w real cycle used only for convergence; Ward algebra contour-free. Complex rescaling in the selection proof is algebraic only.
- The seventh sector run is (Tr w^dag w)^2, not |T|^2; it works because |T|^2 + 2 tr(W^cW^c) = 3 (Tr w^dag w)^2 at N=1. Labelled "diagnostic", fine.
- Runs at pin: ward/independent, full_vector_certificate, tail_check, susy_scope, susy_reduction: exit 0.

## 5. Do the wrong phases matter numerically?
YES (NUMERICAL, C=1, h=0; the ratio is C-independent at h=0 because the C-scaling congruence works for every (l,q)).
mcphase.py: own HMC, reference sqrt(sum|Pf_v|^2)e^-V so all reweighting factors are bounded, 72 chains x 5000 steps; errors = jackknife over chains.
  variant (l,q)      Z_v/Z_susy                 (40/3)<Q>        112<Q^2>     [Q=|T|^2/(32S), both must be 1 if the Ward/Gaussian law holds]
  (1,1) sampler      1                          1.0005(41)       1.0010(73)
  (1,-1) other chir. 0.2182(12)                 0.8307(66)       0.948(12)
  (-1,i) literal     0.0243(3) - 0.0088(1) i    1.624(11)        2.41(3)
Cross-check with a different method (pinned AIS code, fresh seeds 201-204, reweighted): see ais_an.py output below.
X_susy 1.5130461038730956 +- 0.02788761913835177
(1,-1) Z ratio (0.21585582736136347-1.6056192117160408e-17j) +- 0.008765526492035951 1.2411433825968633e-17 => X_v (0.3237837410420452-2.4084288175740612e-17j)
(-1,i) Z ratio (0.025340727551121586-0.008887212692840502j) +- 0.003735169173380365 0.0006066819940410284 => X_v (0.03801109132668238-0.013330819039260753j)
So the ambiguity in the relative phases is not cosmetic: with X_susy=3/2 the other-chirality reading gives about 0.327 and the literal (4.11) reading a complex number about 0.036-0.013i.
The repo says only that mismatch 'does not prove the integrals differ'. Numerically they differ by >100 sigma. The Ward law fails for both variants (<Q> off by 25 and 55 sigma).
Its statement that the variants still give 3/2 as C->0 at FIXED nonzero FI is compatible: for them Z depends on h/sqrt C, so that limit is not the zero-FI integral.

## Not verified
Physical phases of (4.9)/(4.11), disk amplitudes, 3/2 itself (localisation density, coarea, volumes), external amplitude, repo MC diagnostics; full check.py.
