<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Blind factorisation calculation: I1, I2, kappa for k D(-1) on one D3 (SWY action (4.10)-(4.12))
Scripts: fact.py (factorisation, controls), kappa.py (4-boson disk + cross-checks), gam49.py (phase of (4.9) with printed C_10).
Status: NUMERICAL/analytic by one agent; not refereed.

## Definitions
Coefficients in S (weight e^{-S}), C = C_{D^2}:
c_ll Sigmabar^{AB} Tr lam_A[chi,lam_B]; c_tt Sigma_AB Tr th^A[chi,th^B]; c_a Tr[th,a]lam; c_m Sigma_AB mubar^A mu^B chi; c_1 mubar w lam; c_2 wbar mu lam.
Printed (4.10)-(4.12): c_ll=-C, c_tt=-1, c_a=-1, c_m=-2i, c_1=c_2=i.
I1 = c_ll c_tt/c_a^2, I2 = c_ll c_m/(c_1 c_2): invariant under independent phases of lam, theta, mu, mubar (six couplings, rank four).
kappa: D-term current J^c = kappa W^c + i etabar^c_{mn}[a_m,a_n]. Printed kappa=+1.
Colour: SWY's (W)_i^j = wbar^j tau w_i means w=column, wbar=row, i.e. boundary orders (mubar lam w), (wbar lam mu), (mubar chi mu), (a a w wbar).

## Worldsheet input
A(1234) = int_0^1 dx <cV1(0) V2(x) cV3(1) cV4(inf)>, V in -1/2 picture (total -2). For single spinor weights every factor (phi, H_i, twist) is a power, so
A = K int dx x^{s-1+n}(1-x)^{t-1+m}, s,t = alpha' p^2-type weights h of the exchanged string (spatial separations of the branes; h=x^2/4pi^2alpha').
Ghost ccc -> constant; phi: -1/4 per pair; twist <Delta Deltabar> = z^{-1/2} touches only the mu-mubar pair, not x (lam feels no X-twist).
If both exponents are -1: A = K B(s,t)(...) -> K(1/s+1/t). One K: cocycle, vertex phases, overall normalisation cancel. No branch cut on 0<x<1, measure positive at both ends.
On-shell legality, order lam1 lam2 mu mubar, SO(6) weights (+++),(+--),(-++),(---): momenta k1 in raising directions (z1,z2,z3), k2 in (z1,zb2,zb3), k3 in (zb1,z2,z3), k4 in (zb1,zb2,zb3); all null, annihilate the spinors, can sum to 0 with s,t,u all nonzero.

## Field theory side
S3 = Tr(F_i F_j B_n)T^n_ij, <B B>=G>0. Coefficient of Tr(F1F2F3F4) in -S_eff: +T12.G.T34/s - T23.G.T41/t. (Minus: moving one Grassmann field round the trace.)
Hence for two-pole components: T12.G.T34 = - T23.G.T41.                                  (*)
G from SWY's own quadratic terms: <chi chi>=1/(8C h), <a a>=1/(2h), <w wbar>=1/h (wbar^{adot}=(w_adot)^dagger, chi,a hermitian).
The minus sign is itself tested by lam^4, theta^4, (lam theta)^2, which are phase-blind: all 48,48,16 two-pole components satisfy (*) only with that sign. Exponent -1 <=> non-zero field-theory residue for every component (0 mismatches); magnitudes also match, so SWY's |coefficients| are right.

lam lam theta theta: T12=-2c_ll E Sigmabar, T34=-2c_tt F Sigma, T(theta lam a)=-c_a K^T sigma L; sum_a Sigmabar^{AB}Sigma_BA=2, sum sigma sigma = 2 eps eps
 => c_ll c_tt/c_a^2 = C e f, e,f = signs of the lam-lam and theta-theta contraction matrices relative to eps(12)=+1.
lam lam mu mubar: T34=c_m Sigma_CD, T23=-c_2 R^T L, T41=c_1 L => I2 = -2C (L^T R L)^{21}/E^{12}; lam^{adot}=L lam_., wbar_adot = R wbar^., E = lam-lam contraction.

| lam contraction in S_G | wbar_adot raising/lowering | trace | I2 required | kappa required | I2*kappa |
|---|---|---|---|---|---|
| lam_ad lam^ad (SWY's stated rule) | inverse of raising | as printed | -2C | -1 | +2C |
| same | same-side eps (not inverse) | as printed | +2C | +1 | +2C |
| lam^ad lam_ad | inverse | as printed | +2C | -1 | -2C |
| lam^ad lam_ad | same-side | as printed | -2C | +1 | -2C |
| any | any | transposed | flips | flips | unchanged |
(overall sign l of dotted raising drops out of I2, kappa when the same rule is used for lam and w.)
I1 = +C if theta^al theta_al and lam_ad lam^ad use the same handed raising rule (theta^al=eps^{al be}theta_be, lam^ad=eps^{ad bd}lam_bd) ; -C if exactly one is reversed.
**Printed: I1=+C (agrees in the natural reading). I2 = -2iC in every reading: wrong by a factor +-i, never repaired by index raising or colour transposition.**

## kappa: disk <a^+(0) a^-(x) w(1) wbar(inf)>, pictures 0,0,-1,-1
V_a^0 = P^mu + (q.psi)psi^mu. Twisted PP: (r+1/r)/2x^2, psi psi S S gives (r+-1/r)/2x with r=(1-x)^{-1/2}.
A_sigma = N int x^{S-2}(1-x)^T [ (1-S)(r+1/r)/2 - sigma S (r-1/r)/2 ] = -(N/2) Gamma(S)Gamma(T+1/2)/Gamma(S+T+1/2) (S+2T+sigma S), sigma=2x(12-plane charge of the operator multiplying w). (Numerical quadrature = closed form.)
Low energy: -(N/2)[(1+2T/S)+sigma]. Field theory: (1/4C)[-(1+2t/s) - i kappa etabar_{mn}e_m e'_n (W)] : gauge/chi exchange fixes N=1/2C>0, contact term gives i kappa etabar^c_{mn}e_m e'_n W^c = sigma.
With etabar^3_12=+1 and psi^mu DeltaS^ad ~ sigmabar^mu: S^{1dot} has charge -1/2 => kappa W^3<0 for w_1dot => kappa=-1 if W^c=+wbar^ad (tau^cT) w_ad (inverse raising), +1 for same-side raising. (The naive numeric wbar^ad tau^c w_ad is not covariant with etabar for c=2.)
Pictures 0 used here do need the PCO/supercurrent G=psi.P, but no spin-field phases.

## What was used
1 GSO-projected chirality of vertices. 2 free-field exponents (D=10). 3 Fermi statistics of R modes and cyclicity of the disk. 4 positive quadratic terms/hermiticity (chi,a hermitian, wbar=w^dagger, Euclidean a_4). 5 SWY printed sigma, Sigma, etabar matrices and h-normalisation. Not used: Q-invariance of the action, any 3-pt phase, cocycles.
Not fixed: individual phases; separate signs of I2 and kappa (colour transposition/raising); anything about D contour.
Contact/D: D has no lam lam or mubar mu coupling by SU(4) (no singlet with the right spin), D or massive exchange has no pole at h=0; massive levels at h>=1 (B-function). In t-channel with only-one-pole components nothing to compare; those were checked for consistency.

## Attempts to break it
- cocycle: single K; vertex phases cancel. No effect.
- GSO: opposite ND chirality makes lam-mu exponents half-integer (branch cut; no massless w pole). D3bar/anti-D-instanton: parity mirror, lam<->theta role, etabar<->eta; same numbers. No effect on phase.
- chi -> i chi (anti-hermitian/time-like): G_chi<0; I1 and I2 both flip sign. Changes sign, never gives i in I2 alone. Making only I2 imaginary would need chi^2 ~ i.
- Wick a0 -> +-i a4: I1 unaffected; kappa in the 12-plane unaffected; inconsistent sign choice would pair wrong duality rather than flip kappa. Un-rotated a0 changes sign of one term of the Fierz sum and spoils SO(4).
- Statistics: commuting R modes would flip (*), but then lam^4 etc fail.
- Independent check (uses SUSY-type structure, not used above): fermion mass matrix K built from the action at k=3: (KK^dagger)_{lam,mu}=0 when chi.w=0 holds for c_m=-2 (inverse raising) or +2 (same-side), fails for the printed -2i and for the opposite signs; (KK^dagger)_{lam,theta}=0 when [chi,a]=0 confirms I1; spin-triplet part of M^dagger M on lam equals ad(kappa W + i etabar[a,a]) with kappa=-1 / +1. All agree with the table.

## Negative controls (fact.py)
Repaired couplings: ratio of residues 1 in all 24/48/16/48/48 components. Flip c_m or c_1: 24/24 lam lam mu mubar components fail (ratio -1). Flip c_tt: 48/48 lltt fail. Flip c_ll: both fail. Printed: ratio +-i in 24/24.

## Independence from supersymmetry
Method does not impose Q-invariance. But not logically independent: the zero-momentum -1/2 vertices ARE the supercurrents e^{-phi/2}S_A; the exponents -1 (mutual locality) are the GSO condition, and (*) for all components is the D=10 Fierz identity (plus its D5-D9-type reduction), i.e. the same identity as closure/invariance of the cubic SUSY variation. GSO smuggles it in.

## Do the published SWY evaluations suffice?
- (2.20),(2.25),(2.26) give c_m, c_1, c_2 only (phases -2i,i,i up to meaning of c.c.). They involve no lam lam chi: at k=1 the commutator vanishes. So not I2.
- (4.9) gives c_ll,c_tt,c_a jointly. With C_10=C_4xC_6 printed in App. A (C_6=-i), Gamma^M_{AB} is +-i times (eps Sigmabar, eps Sigma, sigma) for all blocks (gam49.py), whereas (4.11) prints them real. Then c_ll=+-iC and I2=-+2C: real, correct magnitude. So (2.20)+(4.9)+App A suffice to show (4.11) dropped a relative i, IF Gamma_{AB} is lowered with the printed C_10 (paper does not say how). They do NOT fix the sign: C.Gamma vs Gamma.C^-1, gamma_5 sign (printed gamma_5=-i g0g1g2g3 is not real with printed sigma) and the raising rule each matter, and the theta basis in (2.20) and (4.9) must be the same spin field. Likewise App A OPEs: every R-R OPE carries -i, consistent with a real I2.
- kappa is not obtained from any of these; needs a a w wbar (or D-vertex) disk.
Minimal repair, natural reading: multiply lam lam chi, th th chi, th a lam by one common factor -i or +i i.e. c_ll=+iC (I2=-2C with kappa=-1) or c_ll=-iC (I2=+2C with kappa=+1); equivalently keep them and use c_m=-2 / +2.
Outside check: Billo et al. (cubic),(s'') have all fermion bilinears with i: I1=+C, |I2|=2C, real (C=1/8g0^2). Its sign and kappa were not reconciled (their index-raising and trace order differ).
