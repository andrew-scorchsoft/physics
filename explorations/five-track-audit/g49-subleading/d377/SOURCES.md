# Primary-source normalization audit and real-double topology quotient

D377 extends the ordinary perturbative calculation D376, not the separate
D375 instanton calculation. No specialist has checked these observations.
A targeted search of arXiv, INSPIRE and public Zenodo (including the terms
two-loop D3/D6F4, four-gluon open superstring, genus-one with boundary,
handle, nonplanar, chiral measure, GSO, Schottky and open-closed sewing)
did not locate an integrated, absolutely normalized physical D3
D6F4 coefficient. This is a bounded search observation, not novelty evidence.

## The most useful primary source: exact general normalization

[Sen and Zwiebach, On the normalization of open-closed string amplitudes,
2405.03784](https://arxiv.org/pdf/2405.03784), §1, explicitly states that
their bosonic open-closed normalization also applies to open-closed
superstrings. It addresses precisely the sign/orientation ambiguity that
D376 encountered. In their conventions, eqs. (2.37), (5.20):

```
eta_c = -1/(2 pi i)
N(g,b,nc,no) = eta_c^(3g-3+nc+3b/2+3no/4).
```

For the two topologies (g,b,nc,no)=(0,3,0,4), (1,1,0,4),
the exponent is 9/2 in both. Thus the canonical coefficients N are
identical, irrespective of the consistent branch for the fractional
power. Opposite physical signs **cannot be inserted into N**. They can
come from the canonical real orientation/ghost/path-integral form when
converting to positive real scalar density. Their normalization with
matter correlator rescaling (2.41)–(2.43) contains K^b and complex
eta_c^((6g-6+3b)/2), with K itself a complex normalization fixed by
(2.38)–(2.40). These factors must be converted as a unit, not separately
interpreted as a sign on the D376 real kernel.

The source prescriptions matter:

* P1, eqs. (2.28)–(2.30): adding a boundary by sewing a closed puncture
  fixes a sign to the real shrinking/growing collar parameter and its
  antighost insertion. It is not an absolute-value Jacobian rule.
* P2, eq. (2.31): integrate physical open vertices along the boundary
  with the surface on the left, with the chiral one-form transformation;
  the antighost may sit on either side of the unintegrated vertex only
  with its concomitant sign.
* P3 (§2.3): exceptional insufficiently marked low-genus surfaces,
  including the mixed disk, need additional prescribed signs.
* §§4.2–4.3, especially the explicit open sewing (4.29)–(4.30),
  use the local-coordinate relation z1 z2 = -q_o/lambda² and a
  particular b0 ordering. This is an independent way of calibrating
  the D376 fully ordered ribbon-cut sign, before U(1) decoupling.

The normalization theorem is not a computation of the actual reduced
open pure-spinor correlator; it fixes what its form must agree with.
In particular the complex phases in (2.37) are not a license to declare
an extra relative sign for two topologies with the same Euler
characteristic. To use this source, identify the open pure-spinor
three-b-ghost product with the canonical ordered real 3-form in an
actual common-cell sewing chart and trace its continuation through the
adapted period basis in each topology. It is possible to check this
without appealing to the modular prediction.

## Exactly which stabilizer is present?

Here is an independent geometric check of the factor that D376
qualified. Let X be a smooth dividing real genus-two double with
antiholomorphic involution c. Let h be its hyperelliptic involution.
It commutes with c by uniqueness of h; h acts as -I on H1(X).
For a generic X the only nontrivial holomorphic automorphism is h.
Its six fixed points follow from Riemann-Hurwitz for X/h=P1.

* **One boundary, one handle.** If h exchanged the dividing halves,
  every h-fixed point would have to lie on the single boundary oval.
  Its restriction to that oval would reverse its orientation
  (orientation induced by the chosen half). An order-two orientation
  reversing circle homeomorphism has exactly two fixed points, not
  six. Contradiction. Thus h preserves the half. Its restriction
  to the boundary circle preserves orientation; a nonidentity
  order-two orientation-preserving circle homeomorphism has no
  fixed points. Nonidentity holds because an analytic automorphism
  fixing the entire boundary curve pointwise is identity by the
  identity theorem on X. Therefore h acts freely on all labelled
  boundary-point tuples (in particular four). The unmarked period
  domain has ineffective central -I, but the labelled-point fiber
  does not. Integrating the entire four-point fiber over the
  projective unmarked FD requires the factor 1/2, or a fiber domain
  already quotiented by h.
* **Three boundaries, no handle.** If h preserved the half, it
  would permute its oriented boundary cycles, hence send each
  one to one of the three boundary-cycle classes. In H1 of the
  double those classes are nonzero, distinct, sum to zero, and
  no two are negatives: the two independent cuts of the back
  half provide dual cycles detecting this. But h acts as -I,
  contradiction. Thus h exchanges halves. It is not a residual
  holomorphic automorphism of the chosen oriented pair of pants.
  A quotient by boundary permutations accounts for unlabelled
  boundaries, not for this h. Extra exceptional automorphisms
  lie in lower-dimensional loci and do not create another
  generic factor 1/2.

If markings include a choice of puncture representative or moduli
forms already implement the fiber quotient, inserting 1/2 again
would double count. This verifies the geometry underlying the
D376 factor, not the chosen worldsheet measure conventions.
Compare [Gomez–Mafra 1003.0678v2](https://arxiv.org/pdf/1003.0678v2),
footnote 7 after (2.32), which includes 1/2 for the closed double's
hyperelliptic automorphism; their eq. (1.3) GSO/factorization
normalization discrepancy independently warns against taking a
square root of a closed amplitude. [Zwiebach hep-th/9705241](https://arxiv.org/pdf/hep-th/9705241)
§2.1 and eq. (2.1) make clear that bordered moduli here have
boundary induced orientation and dimension 6g-6+3b+2nc+no.

## Closest other direct sources and their limits

* [Berkovits–Mafra hep-th/0607187](https://arxiv.org/abs/hep-th/0607187):
  actual four-point open-superstring two-loop pure-spinor correlator,
  not the integrated D3 coefficient. [Mafra 0801.0580](https://arxiv.org/abs/0801.0580)
  normalizes kinematic relations, not the whole amplitude (it
  explicitly qualifies RNS equivalence by overall normalization).
* [Tourkine 1901.02432](https://arxiv.org/pdf/1901.02432), §4.1,
  eqs. (4.1)–(4.3) give orientable Type I two-loop four-gluon
  integrand from the doubled chiral correlator, explicitly up to a
  common normalization, with ten-dimensional momentum determinant.
  §4.1 illustrates planar-worldsheet inner-boundary insertions and
  tropical double-box tests, not a direct D3 one-boundary-handle
  moduli measure/orientation calculation for the complete low-energy
  finite part. Eq. (4.5) treats boundary-placement signs and (4.9)
  combines diagrams modulo loop-momentum shifts; these are relevant
  to checking local yield, not an independent sign of every
  connected topological amplitude. 
* [Antoniadis–Taylor hep-th/0403293](https://arxiv.org/abs/hep-th/0403293),
  explicit real-handle periods/domain and Gaussian determinant, is
  in a compact supersymmetry-breaking gaugino setting. Its scalar
  factors transfer at the common free-field level as D376 checks.
  [Kiem–Park–Sato hep-th/0011019](https://arxiv.org/abs/hep-th/0011019)
  computes handle partition and boundary Green data for bosonic
  string/noncommutative scalar field theory, not the desired
  superstring numerator.
* [Moosavian–Sen–Verma 1907.10632](https://arxiv.org/abs/1907.10632)
  construction of open-closed superstring field theory and its
  quantum BV equation establishes the framework in which the
  completion and collars must be defined.
* [D'Hoker–Phong hep-th/0110247](https://arxiv.org/abs/hep-th/0110247)
  and [hep-th/0111040](https://arxiv.org/abs/hep-th/0111040):
  genus-two chiral even-spin structure and modular covariant GSO
  measure. This does not identify the actual real-cycle global
  orientations of the two bordered halves. Their [hep-th/0501196](https://arxiv.org/abs/hep-th/0501196)
  and [hep-th/0501197](https://arxiv.org/abs/hep-th/0501197)
  need chiral insertions beyond a naive vertex, with exact-differential
  terms in the closed-surface proof. Their absence after restriction to
  real boundaries/compactified moduli must be separately justified.

**Verdict:** general oriented normalization is known in canonical
open-closed variables, and the one-boundary handle generic fiber
quotient can be justified geometrically. Neither result by itself
proves the sign of the D376 positive adapted density; its canonical
ghost/pure-spinor real-cycle comparison remains the needed bridge.
A complete finite-momentum degeneration/subtraction analysis is also
distinct. No physical D3 coefficient or instanton result is asserted here.

## Coupling benchmark in the primary source conventions

The same Sen–Zwiebach (2.40) gives T g_o²=1/(2π²) with alpha'=1.
The standard Type IIB D3 tension T3=1/[(2π)^3 g_B] in these units
then yields g_o²=4πg_B, agreeing with D376's independent SWY-to-BRY
tree comparison. This is an actual source-level normalization
cross-check on the field-theory coupling magnitude. It is not the
same as SWY's differently dimensioned open-string vertex convention
g_o²=16πα′g_B, and restoring alpha' requires restoring vertex and
kinematic dimensions together. Neither coupling conversion fixes
the global orientation of the three-real-modulus integration by itself.

## Prior open-handle derivative expansion and the irreducible mixing caveat

[Berkovits–Green–Russo–Vanhove, 0908.1923v2](https://arxiv.org/pdf/0908.1923v2)
is particularly relevant. Section 2.1 (2.2) explicitly sums external
labels among every boundary and every ordering; §4 extends the
prescription to handles with genus of double 2H+B−1 and
3(2H+B−2) b ghosts. Their §4 (4.1) identifies the leading
analytic two-loop structures with coefficients
(c_{3,0} N²+c_{1,1}) times the single-trace structure and
d_{3,0}N times the double-trace structure; none of those coefficients
are calculated there. Section 5 (5.3) explicitly notes that
the subleading colour term cannot meaningfully be divided into purely
gravitational and purely gauge contributions in string theory.
This supports D376's use of BOTH topologies and the need for common
physical subtraction, not neglect of the handle on the single brane.

Their §3.2 also explains why the usual vertex-collision inverse
derivative factor is antisymmetric in the two adjacent colour
generators and why at two loops the zero-mode count cannot support
the required missing d zero mode. This supplements the D376
regular four-point pure-spinor compact-interior formula. It does
not exclude closed/mixed degeneration sectors or prove uniformity
of the Taylor expansion at large proper time.

## Explicit cancellation of K normalization in the common sewn cell

Eq. (5.27), not just (5.20), must be checked:
N' = K^(b-no/2) eta_c^(3g-3+nc+3b/2+3no/4).
Thus for four open insertions

    N'_P = K eta_c^(9/2)
    N'_H = K^(-1) eta_c^(9/2)
    N'_H/N'_P = K^(-2) = 4 eta_c/(gs² T²).

This ratio is complex and nontrivial. The full source formula is
not an equality of two raw normalized-form prefactors.

In a common maximally degenerate all-open cell, the four-marked
theta graph comprises six cubic disk vertices and seven internal
open strips. Work first with the unnormalized open CFT states.
Each disk correlator has one factor K and each internal open
BPZ inverse one factor K^(-1). Consequently its sewn raw form
has overall K^(6-7)=K^(-1) for both ribbon topologies before the
external wavefunctions. The normalized form Omega'=K^(-b) Omega
at the same cell has K^(-b-1), i.e. K^-4 on P and K^-2 on H.
Its H/P ratio of K powers is K², exactly the inverse of the ratio
of N' coefficients. Four canonically normalized external states
supply K^-2 when using the unnormalized form. Including the
common Euler/puncture coupling yields

    gs³ eta_c^(9/2) K^-3 = g_o^6

by (5.24). This matches cubic Yang–Mills sewing independently
of how the double period measure is written. The calculation
accounts for K powers but does not assert that a scalar density
on the finite two-loop moduli space is a canonical ghost form.
For example, graph orientation or pure-spinor ghost tensor phases
can still differ; matching the actual ordered cut fixes their
product at that collar.

Sen–Zwiebach §5.2, (5.40)–(5.42), explicitly compares an open
annulus trace independent of K to a closed boundary-state expression
proportional to K²; matching fixes K. In a supersymmetric vacuum the
zeroth amplitude can vanish, so one must use sector-wise normalization
or nonzero marked amplitudes, not equate two zero supertraces.
No direct map from their P1/P2 antighost orientation to both D376
period charts was found in that paper. P3's exceptional signs apply
to low-genus under-marked surfaces, not to the stable genus-one
one-boundary four-marked surface directly.
