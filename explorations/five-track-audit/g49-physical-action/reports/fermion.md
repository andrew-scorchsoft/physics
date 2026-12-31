# Six cubic fermion couplings of k D(-1) + 1 D3 from the worldsheet

Blind calculation. Sources: SWY arXiv:2602.21281v1 (tex), Billo et al hep-th/0211250 (tex). Nothing from the repository was read.
Status labels: DERIVED (algebra), NUMERICAL (machine precision, script), ASSUMED, FAILED.

## 1. Set-up
* Vertex algebra (`lattice.py`). All operators are V_L, L=(h1..h5; q; y), product h.h'-qq'+yy'. R parity p=2q mod 2.
  Cocycle eps(L,L') is bimultiplicative, eps(e_i,e_j)=exp i pi(e_i.e_j+p_ip_j) for i>j, 1 otherwise, on a basis whose last
  element is w. y=+-1/sqrt2 stands for Deltabar/Delta. It only reproduces <Delta Deltabar>=|z|^{-1/2}, so it is exact for
  correlators with two twist fields and is NOT used for four.
* Statistics: matter+phi part of NS vertices even, of R vertices odd; coefficients of R vertices odd.
* Orientation: the disk value does not depend on where the boundary is cut, so <V1..Vn>=(-1)^{p_n}<Vn V1..>. V_w is even and
  S^{ad}S^{bd}~eps^{ad bd}, so <V_w^{ad}V_wbar^{bd}> = N eps^{ad bd}/z^2 forces <V_wbar^{ad}V_w^{bd}> = -N eps^{ad bd}/z^2.
  This is the relative minus sign quoted by Billo et al as an 'effective rule'; here it is a consequence of cyclicity. DERIVED.
  All 324 three-point and 1424 four-fermion orderings obey cyclicity. NUMERICAL.
* Generating function: S2=(C/2)h Tr<Phi Phi>, S3=(g C/3)Tr<Phi Phi Phi>, |g|=1 (the form for which tree exchange reproduces the
  poles of (C/4) int<Phi^4>). All bosons h-kinetic positive: h(4C chi^2 + a^2 + wbar w).

## 2. Three-point result (`cubic.py`)
115 component equations, 44 phases, rank 34, inconsistency < 3e-15; independent of cocycle choice, twist orientation label and phase of g.
|c_ll|=C, |c_tt|=|c_a|=1, |c_m|=2, |c_1|=|c_2|=1 (C=C_{D^2}).
**I2 = c_ll c_m/(c_1c_2) = +2C with kappa=+1 (natural order wbar w), real.**
**I1 = c_ll c_tt/c_a^2 = +C** if both chiralities are raised by psi^I=eps^{IJ}psi_J; it is -C with Billo et al's rule
(psi^al=eps psi_be but psi_ad=eps psi^bd). Sign of I1 = -(sd)(su): purely a raising convention.
Representatives (uniform raising):
| coupling | printed (4.11) | derived, form A | derived, form B |
|---|---|---|---|
| c_ll | -C | -C | -iC |
| c_tt | -1 | -1 | -i |
| c_a  | -1 | -1 | -i |
| c_m  | -2i | +2 | -2i |
| c_1  | i | i | i |
| c_2  | i | i | i |
A and B differ by a fermion rephasing with unit Berezin Jacobian (lambda,theta: i^{-4k^2}, i^{-4(k^2-1)}; mu: (-i)^{-4k}).
B keeps every k=1 number of SWY. A likely origin of the slip (INFERENCE, not shown): C_(10)=C_4 x C_6 with C_6=-i,
so (C Gamma^M) carries a factor i that the matching of the IKKT term by g^2 alone does not see.

## 3. Sign conventions
* kappa (`moment.py`): defined by P=[wbar^{ad}w_{bd}+kappa abar^{ad al}a_{al bd}]_traceless=(1/2)(W^c+i kappa etabar^c[a,a])tau^c. From <J V V>, J=e^{i(H1-H2)} the
  SU(2)_R raising current. kappa=+1 in natural order. Moment projection onto J as the source of the NS quartic: ASSUMED (localisation /
  auxiliary-field argument), later confirmed by section 5.
* Colour reading. If the printed formula is read with W_i^j as (row i, column j), i.e. w a column, then rewriting to natural order gives
  c_1'=-c_2, c_2'=c_1, c_m'=c_m, kappa'=-kappa. So I2 and kappa flip together and **I2*kappa=+2C is invariant**. DERIVED, and checked in `extras.py` (4).
* REFUTED part: a uniform change of the dotted (or undotted) raising sign does NOT flip I2 or kappa: c_ll and c_2 both flip.
  Only an inconsistent rule (lambda and wbar raised differently) would.

## 4. Four-fermion disks (`fourfermion.py`, `extras.py`)
Every component is one monomial N x^{s+n_s}(1-x)^{t+n_t}, n12+n23+n13=-2, regulated by formal null 6D momenta. A (-1,-1) component must have equal
s and t residues. This uses no cocycle, only cyclicity and positive boson kinetic terms.
Derived set: 0 mismatches in llll, tttt, lltt, ltlt, lttl, ll mubar mu (232 double-pole components), and residues vanish wherever the string exponent says so.
Conditions: c_ll c_tt = c_a^2 (x C) and c_ll c_m = 2C c_1c_2. Nothing else.
Printed (4.11): lltt/ltlt/lttl pass with uniform raising; **ll mubar mu fails in 24/24 components, T_s/T_t=-i**.
Controls: single changes of ll,tt,m,1,2 by -1, i or sqrt2 all fail; a by i, sqrt2 fails, a by -1 passes (as it must: a->-a).
mubar mu mubar mu: factor (pi/2K(x))^2/(x(1-x)), exactly the total derivative of -pi K'/K, so int_eps^1=log(16/eps): chi pole
plus D3 continuum plus a finite log16 contact ~ eps_{ABCD} mubar mu mubar mu /C. Its t-channel was not matched to 33 exchange. PARTLY TESTED.

## 5. After-the-fact supersymmetry check (`susycheck.py`; not used as input)
k=2, linear solve of the O(f b^3) and O(f^3) conditions with S_bos including (1/16C)TrP^2. The derived set with kappa=+1 has a unique 8-supercharge solution (smallest
singular value 6e-12, next 0.35). kappa=-1, I2->-I2, I1->-I1, P^2 coefficient doubled, and printed (4.11) with either kappa all have none (>=0.17).

## 6. Are the values forced?
Yes, up to rescaling lambda, theta, mu, mubar (4 parameters, 6 couplings, 2 invariants, 2 residue conditions). No physical freedom is left given: disk cyclicity, spin-statistics,
positive h wbar w. Dropping cyclicity (same sign for both twist orders) gives the explicit alternative I2=-2C, kappa=+1: fails 24/24 residues and has no supercharges.
The printed action is physically different, not a rephasing: at k=2 the fermion determinant with tr(theta) removed is not proportional to the derived one
(ratios 3.15+1.13i, 0.84-0.16i, 0.92+0.02i on three random complex boson backgrounds); at k=1 the ratio is 1, so k=1 is unaffected.

## 7. Missing couplings
Scaling a,w~C^{1/4}, chi~C^{-1/4}, lambda~C^{-3/8}, theta,mu~C^{1/8}. Boson weight 1, fermion 3/2; a disk term of weight n scales as C^{1-n/4}.
Leading = weight 4 = the terms of (4.11). Four-fermion contacts have weight 6, so C^{-1/2}; for ll mubar mu, lltt etc the constant is in fact zero (B-function expansion).
Tr(lambda)Tr(...) needs a second boundary: relative 1/C. The disk is one matrix trace, so tr(lambda) and SU(k) parts couple with the same coefficient.

## 8. Assumed / not done / failed on the way
* First cocycle basis contained theta next to twist vectors: 192 statistics violations. Fixed by putting w last. (FAILED, kept.)
* Absolute magnitudes of c_ll etc depend on field normalisation by the annulus measure; I1/C, I2/2C do not depend on phase or size of g.
* 6D polarisation constraints were not imposed; pole tensors were compared component by component. No PCO checks.
