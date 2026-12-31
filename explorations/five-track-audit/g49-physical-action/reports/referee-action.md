# Referee report: k D(-1) on one noncompact D3

Verdicts: Claim 1 HOLDS. Claim 2 HOLDS WITH CAVEAT. Claim 3 HOLDS WITH CAVEAT. Claim 4 HOLDS (argued).
I did not read the authors' derivation. "C" is C_{D^2}. No specialist has checked this.

## Claim 1: quartic is (1/16C) Tr W^cW^c. HOLDS (calculated, no supersymmetry used)

Method (contact.py, contact.out).
- Gave the four stretched strings small massless momenta along common directions (D5/D9 type; alpha'=1).
- Built the matter correlator <G(z)G(w) Phi1 Phi2 Phi3 Phi4> with G = psi.dX over ALL ten directions, and took
  residues to get the 0-picture vertices. The relative sign of the twist-field part (contact) and the momentum
  part (gauge exchange) is then fixed by the single short-distance rule for G(z)G(w). I put in no cocycle or PCO sign.
- Fixed the unknown constant in <dX dX> by requiring zero net displacement between the two D(-1) segments
  (integral over the D3 segment = 0). Checked at generic w. This gives E/(2K).

Results.
1. The contact integrand equals SWY's elliptic function. It is a total derivative:
   (1/x)(1 - E/((1-x)K))(pi/2K)^2 = d/dx (pi/2K)^2. So the integral over (0,1) is 0 - 1 = -1 exactly.
2. One cyclic order gives, as s,t -> 0:  A = Q(u-t)/(4s) - (1/4)(2P-Q).
   First term: gauge-boson exchange. Rest: contact. Unitarity sign check: like charges (u>0, s<0) repel, so A = -V,
   and the contact potential is +(2P-Q), as claimed. For P=1,Q=0 the numbers give -0.5026 at s=-.002, t=-.003
   (claim -1/2; opposite sign would be +1/2).
3. Repeated with the PCOs on legs 1,2 instead of 1,3. The integrands are quite different, but the amplitudes agree
   to 8 digits for all polarisations. This is BRST consistency, not supersymmetry, and a wrong relative sign would
   break it. In this picture the P coefficient comes only from the x=0 pole: -(s/2)*(-1/s) = 1/2, no elliptic functions.
4. The zero-momentum xi^1 exchange is the "-1/4 Q" left after removing the (u-t)/s pole: u/2s = (u-t)/4s - 1/4.
5. Normalisation: V = (g^2/2) Tr W^cW^c with SWY's g^2 = 1/(8 alpha'^2 C) and w_canonical = w/sqrt(alpha') gives 1/(16C).

Is the continuation to zero momentum legitimate? Yes. s-channel: the only singular piece is the pole, which is
gauge exchange. t-channel (D3 strings): the integrands are bounded by 1/((1-x)log^2) and 1/((1-x)log^3), so both
converge at t=0. The first is multiplied by u -> 0.

Is a finite (Tr W)^2 remainder possible?
- Not for a noncompact D3. The x->1 boundary term is (pi/2K)^2 ~ (pi/log(16/(1-x)))^2 -> 0. This convergence is very
  slow: cutting at 1-x = 1e-6 still leaves 3.6% missing. So a hard cutoff at x=1-delta, or a string field theory
  split with D3 gauge exchange listed separately, shows an apparent (Tr W)^2 term. It cancels in the sum.
  D3 gauge exchange has the SAME order in C as the contact, so it must not be added again.
- Yes on a compact D3. If the twist correlator tends to a constant v ~ 1/Volume at x=1, and the same total-derivative
  form holds (assumed), my formulas give (2P-Q) + v(2Q-P), i.e. Tr W^cW^c + v (Tr W^c)^2. This is the
  T-dual D3 D-term. That it has exactly the right form is a further sign check. (By hand, not in a script.)

Something the authors should mention: read with SWY's own printed conventions, their Appendix B signs for ONE order
give the opposite answer. Their 4-vertex is -(1/4C) eps^{ac}eps^{bd} (swy_sign.out), their exchange is
-(1/8C) eps^{ab}eps^{cd}; the sum is proportional to 3Q-2P. It cancels for k=1, so their result is safe, but nobody
should extend their appendix to k>1 by just attaching colour factors. I read this as an operator-ordering sign they had
no need to track. My calculation, and item 3, decide against it. 3Q-2P is also negative for w_1=up, w_2=down
(P=4, Q=2), so it is not a sum of squares.

## Claim 2: completion to a square. HOLDS WITH CAVEAT

Calculated (aaww.py): the ordered <w a_mu a_nu wbar> disk with small momenta. The delta_{mu nu} part is pure gauge
exchange with no contact left over. The antisymmetric part is k1.k2 times a pole, leaving a finite contact of size
1/4 in the units of Claim 1. This gives |kappa| = 1 and matches the [a,a]^2 term of the IKKT action.
The sign: susy.py/sector.py show the lambda and theta equations each fix kappa, and only one sign works.
Caveat: that sign has meaning only with stated conventions. With W_i^j = wbar^j tau^c w_i, a_{ad} = a_mu sigma^mu,
sigma=(1,i sigma), and sigmabar^{mn} = i E^c tau^c (indices matched), I find kappa = -1 multiplying +iE^c. Transposing
the k x k matrix order flips it. SWY's Appendix C writes I = wbar^1 as a column, i.e. the other order. Their
"etabar" is also not tied to sigma^mu in Appendix A. So their "+i etabar" is not shown to be wrong, but is ambiguous.

## Claim 3: fermions. HOLDS WITH CAVEAT

Calculated: full k=2, N=1 invariance check (susy.py): 8 supercharges, general covariant ansatz (11 coefficients), all
one-fermion and three-fermion terms, random complex matrices, linear algebra.
- Species by species (sector.py) I get c_ll c_tt/c_a^2 = +C and c_ll c_m/(c_1c_2) = +2C with |kappa|=1. These are the
  claimed ratios, real. Sign choices for raising indices can flip signs but never give i.
- Printed (4.11): no supersymmetry for any of 16 sign choices (lambda, theta, wbar raising, and kappa).
  Smallest singular value ratio ~ 0.03, against ~1e-14 when it works. Same at (k,N) = (2,2) and (3,1).
- k=1: the faulty terms are commutators and vanish, so k=1 is unaffected (trivially; the script's k=1 line is vacuous).

Is "no convention repairs (4.11)" fair? As printed, yes. But the fair statement is stronger and kinder:
- Multiplying ALL THREE adjoint terms (c_ll, c_tt, c_a) by one common factor -i makes the printed action exactly
  supersymmetric (1.5e-14), with their own epsilon conventions and all other fermion coefficients unchanged (kappa sign as in Claim 2).
- That factor is in their paper. Taking (4.8), the IKKT action, literally with Appendix A's C_(10) = C_(4) x C_(6) and
  C_(6) = -i, I get c_ll=+iC, c_tt=+i, c_a=+i (tenD.out), which passes the test with the printed c_m, c_1, c_2.
- Billo et al (hep-th/0211250, eq. label "cubic") also have one common i in front of the same three terms.
So this is a dropped -i of the 6d charge conjugation between (4.8) and (4.11), not an error in the physics. I would
not write "SWY's action is not supersymmetric" without this. Their Z_k uses a Q-exact action in Appendix C;
that is the proper object. I did not check their p(k), nor whether App. C's component form has the same slip.

"The disk forces it": I did NOT compute the six cubic disks. My evidence is supersymmetry, (4.8)+App. A,
and Billo et al's disks. The first is not independent of a supersymmetry assumption.

## Claim 4: nothing else at leading order. HOLDS (power counting, argued)

Canonical fields scale as bosons C^{-1/4}, fermions C^{-3/8}; a disk carries C. Leading means n_b + (3/2) n_f = 4.
| Omitted item | Size relative to 1 | Comment |
|---|---|---|
| five bosons; two bosons + two fermions | C^{-1/4} | includes a_mu-dependent corrections, a^2/alpha' ~ C^{-1/2} |
| four-fermion contacts, six bosons | C^{-1/2} | includes D3 gaugino and massive exchange |
| D3 gauge field exchange in w^4 | C^0 | same disk, x->1 region. Included, total zero. Do not add again |
| massive-level exchange in w^4 | C^0 | same disk, already in the x integral |
| annulus with a pair of zero modes | C^{-1/2} | empty annulus is the measure |
| ENHANCED terms: a w wbar, a^3, two-fermion masses (C^{1/4}); masses (C^{1/2}) | must vanish | they do at zero momentum: a w wbar by 4d chirality, the rest because massless on-shell |
Exact goldstones x_CM, theta_CM do not scale but decouple. The counting fails if a D(-1) pair is ~sqrt(alpha') apart,
or if D3 is compact (then the v (Tr W)^2 term and D3 zero modes are leading).

## What would change my mind
1: a mistake in the zero-displacement condition or in G(z)G(w); a CFT correlator (e.g. two compact bosons) with the
opposite sign. 3: a phase of the disks <lambda chi lambda> or <mubar chi mu> differing from (4.8)+App. A. 4: a nonzero
<a w wbar> at zero momentum.

## My failed attempts
- First SUSY run found no supersymmetry for any sign. My 't Hooft-like tensor had its dotted indices contracted
  the wrong way (trace instead of index-matched sum). sector.py isolated it to terms with [a,a]. Fixed; all sectors then close.
- One 10d bilinear (Gamma C^{-1}) is the wrong index position (residual 600); C Gamma is right (1e-13).
- Not done: direct cubic fermion disks; compact-D3 numerics; test of SWY's localisation.
