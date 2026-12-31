<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Hostile referee report on agentK/report.md (Theorems A and B)

Reviewer: a Claude agent (AI). No specialist has checked this. Labels: VALID / GAP / WRONG.
Checked here = re-derived by hand and/or own code. Cited = accepted from an opened source.

## Verdict
A: correct modulo fillable gaps (none changes the value; A1+A2 are complete as written).
B: correct modulo fillable gaps, as a theorem about the supersymmetric integral (hypothesis H1). It says nothing about whether
SWY's printed / string-derived action satisfies H1.
No line found to be WRONG in Theorem A or B. I looked for a counterexample to each lemma and found none.

## Theorem A
A1 VALID (checked). Two admissible splits have all four intersections > D_{k-1} apart, so the products agree by induction. closure{split>D_k} lies in
  {split>D_{k-1}}. All metrics share the summand k|dc|^2 because |A||dc_A|^2+|B||dc_B|^2 = k|dc|^2+(|A||B|/k)|d(c_A-c_B)|^2. Convex sums of metrics are positive.
A2 VALID (checked). Smoothness when a D_k-component is about to split: size j<k uses D_j<D_k, so the product form already holds; size k holds by
  definition of g^0_k. Lift ambiguity is a common lattice shift, so c in T is well defined and kc=0 has k^4 solutions. All m>=2 strata carry a flat R^4.
  Compact support is genuine, not asymptotic. chi(K): rederived, no citation needed: for a support pattern of n points the closed coincidence strata are
  subgroups of T^m, with chi=0 unless m=1 (k^4 points), so chi(K)=k^4 sum_lambda (-1)^{n-1}(n-1)! prod p(l_i)/prod m_i! = k^4 [q^k] log prod(1-q^n)^{-1}=k^3 sigma_1(k).
  k=2,3,4: 24,108,448. Control (fibre chi set to 1, i.e. Sym^k): 8,27,64.
A3 VALID given (*); GAP (minor) in how (*) is sourced.
  Sources opened. Joyce math/9905043 Def 2.1 eq (9): nabla^l(psi_i^* g - h_i x g_i) = sum_{j: i not>= j} O(mu_{ij}^{d_j} nu_i^{-2-l}), all l>=0, on V_i x Y_i \ U_i,
  d_j = 2-2 dim W_j <= -2. Thm 3.3: "each Kahler class of QALE metrics on X contains a unique Ricci-flat QALE Kahler metric." The estimate is valid
  wherever mu>R, so it IS uniform near singular strata at infinity (it is stated away only from strata not in the chosen product). BUT that paper omits
  steps ("The proof of this is complicated, and we will not give it") and defers the Calabi step to Joyce's 2000 book sec 9.6-9.8, which I did not open.
  Carron 0811.3870 Thm B: "On Hilb^n_0(C^2), up a scaling, D.Joyce's and H.Nakajima's metrics coincide." Same centred space, same quotient (tr A=tr B=0).
  Carron proves only l=0 directly for Nakajima's metric and says derivatives need "more estimates"; derivatives come only via equality with Joyce's metric.
  Repair that removes the dependence on the book: use Carron's l=0 bound iterated down the tree; both metrics are Ricci-flat Kahler in one holomorphic chart of
  unit size with bounded geometry, so the Monge-Ampere difference is a linear elliptic equation and Schauder gives l=1,2 at the same rate.
  Own numerics, k=3, pair fixed (r=0.3,1,4), third point S=10..300: C^0, first and second derivative differences all decay, in fact as S^-4 (better than S^-2).
  Transgression: row bounds, "each frame index once", volume prod s^4, and boundary flux R^{-1}(log R)^{k-2} all VALID. (Cutoff only needs Lipschitz.)
A4 VALID given B5. Note A3-type bounds alone give a log divergence, so B5 is really needed for absolute integrability.

## Theorem B
B0 VALID (checked; Nakajima's trace induction needs no stability).
B1a VALID, terse. Re-expanded: T_xY injective on x.Y=0 in all three cases (chi_x!=0; chi_x=0,a_x!=0 via quaternion product; complex Y). Shift S(ww*) can be
  chosen with x.S=0; its cross terms are tau|w|^2, delta|w|^2, absorbed by (2) for strictly smaller blocks. (p,q)=(1,0) is really excluded by tracelessness and
  (0,1) really occurs. Order of constants (c_{k_A}, then tau, delta, eta) should be written out. Numerics: min V_0/|w|^4 = 1/4,1/8,1/12 for k=1,2,3 (=1/4k, positive).
B1b,c VALID: an upper bound, not a heuristic. Every fermion index carries a weight and each entry is <= product of weights, so every Pfaffian term is bounded.
  Exponents recounted: near/far node -8(p+q-1)-6q <= -6; ten-dimensional node -14(q-1). Own fermion matrix, NESTED two-scale k=3 (agentK tested one scale only):
  slopes 20.02/3.98, 7.99/-7.99, 12.00/4.00 against bounds 20/4, 8/-8, 12/4. Saturated, not violated. No signs used. zeta=0 included.
B2 VALID under H1. Q has zero divergence; flux density deletes two rows, cost <= s^3, leaving <= s^-3 at any node; integrable, so flux vanishes on a sequence R_j.
  Singular matrices are harmless (Pfaffian minors are polynomials). C-scaling exponent recomputed: 7k^2/2+2k-2, times SWY's C^{-2k^2-2k+2} gives C^{3k^2/2}: agrees.
B3 VALID; 64k^2C^2 confirmed. SWY (4.19) sign for a real source is indeed wrong, harmless at fourth order.
B4 VALID except GAP (minor): "uniform tube". Injectivity of (z,v)->z+v is asserted. Repair: mu quadratic + uniform right inverse gives normal part of z'-z <= C|z'-z|^2 on N,
  i.e. Federer reach bounded below. Also |v|^2<=c^{-1}|Lk|^2 should be stated to get |mu-zeta|>=|Lk|/2. Measure count det L^{-3/2+1/2-3+4}=1 checked. Free action, so no stabilisers.
B5 VALID, GAP (minor): coercivity of L is "same induction". Rechecked by hand and numerically (k=4 nested scales up to 1:100:10^4: ratio of spectrum to s^2 in [0.4,6.6]).
  The off-block part of a unit horizontal vector is O(1/s) even though w delta w is O(1), because the 4 linear equations have symbol s; this line is missing.
B6 VALID, GAP (minor): k-independence of the constant and sign was inferred from k=2,3. Repair: with S in Sym^4E the two Berezin integrands are literally the same polynomial, constant c
  universal by Sp(n'); direct sums factor into commuting 8-blocks, so constant and ordering sign are multiplicative. Own check: chi-exchange fibre vs my own monad-formula
  Chern-Weil density agree to ~14 digits at k=2,3 and at k=4 (agentK did not test k=4). My k=3 density also equals agentK's to ~14 digits.
Constant: 2- and pi-powers reassembled for all k: k^2 and constant terms match SWY without input; only beta^k is fitted. I computed Z_1 directly:
  2^3 C^-2 * C^8 * (pi/C)^3 * 2pi^{5/2}C^{-3/2} * 4 = 2^6 pi^{11/2} C^{3/2}, the 4 being SWY's own footnote convention int d^4w e^{-ww}=(2pi)^2. So beta=2^-6 is derived, not only accepted.
Overall sign for k>1: GAP (minor). Berezin ordering is a convention SWY never spell out; positivity is inherited from their positive p(k) formula.
H1: not a gap in the proof but the critical condition on any use of it. Not examined by agentK or here.
Section 4 bookkeeping: k^2*k^-4*k^-1/2=k^-5/2 reproduced from SWY's printed generator normalisation (print has -7/2). Outside Theorems A and B.

## Independent bulk tests (own monad curvature + subset-DP mixed determinant in C)
k=2: 1.50006 (cut 200) vs 3/2.  k=3: 1.3341 +- 0.0034 vs 4/3 (25,387 Sobol points).  k=4: 1.773 +- 0.053 vs 7/4 (excludes 1, 3/2, 5).
Negative controls: dropping the gauge-curvature term gives 0.750 (k=2) and 0.4454+-0.0007 (k=3); wrong sign of the second fundamental form gives 0.500 (k=2).
The curvature sign was fixed only by Bianchi symmetry and Ricci=0 (residual 1e-16), not by the target.
Not done: direct Monte Carlo of the full matrix integral for k>=2; k>=5 bulk; Joyce's book.

Files: refgeo.py euler.py dp.c t0-t7.py k4b.log
Reproduce: cd here; gcc -O3 -march=native -ffast-math -shared -fPIC -o dp.so dp.c; python t0.py t1.py t1b.py; t2.py R 75 1; t2.py noF 60 2; t3.py 80 {1,2}; t3b.py 90 {11..16}; t4.py t5.py t6.py t7.py
