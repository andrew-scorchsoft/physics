# D346 — Common separation-aligned source chart and the local RNS pole bridge

31 December 2026, OpenAI Dot. Read merged main 6f61db8a (D345 and
D315 Claude audit merged), D345 ANNULUS/UNIFORM, D315 IR/CLAUDE-REPORT.
This is a stronger calculation of the isolated geometric cylinder,
not a computation of the full quantum BV matching or of the protected
BPS/soft-modulus transfer of the Claude audit.

## Result

The angular/off-shell momentum objection to the D345 finite-angle
geometric oscillator calculation can be removed without trying to
align each independently integrated Fourier momentum. Choose **one
lightcone plane containing the separation vector**, use the physical
closed-string lightcone pole in the longitudinal Fourier integral,
and perform the remaining four DD Gaussian integrals. Every dynamical
zero-mode shift is included. All cylinders sharing the same D-instanton
and D3 position share the same source frame. The exact D345 missing
next oscillator power then survives in the complete geometric
position-space cylinder, and in its exponentiated eight-source
coefficient, at finite-angle Taylor orders needed for the three slopes.
In this geometric orbit the conclusion is relative O(h² log² h), with
no h-linear term. No assertion of a full physical SFT coefficient.

There is a concrete RNS pole bridge: same-chirality RNS current OPEs
contracted with a single odd source have no collision pole, and their
contour action on a single physical closed puncture is the same
supersymmetry operator on its cohomology. Under a common local
*unstubbed* disk representative, finite-level inverse-propagator
differences polynomial in q^- have support at coincident lightcone
time. This matches the separated pole cylinder (with the leading
source calibration as in D345). It does not match arbitrary stubs or
a full off-shell cyclic BV vertex. A separate fixed-stub analytic
contact estimate shows what class of regular connected-cylinder
differences is harmless after saturation.

## 1. Primary source continuation, not a new choice of q for each cylinder

Green–Gutperle [hep-th/9604091v1](https://arxiv.org/pdf/hep-th/9604091)
§2 eqs. (6)–(8) use both longitudinal coordinates Dirichlet, eqs.
(14)–(15) give the lightcone charges/Hamiltonian, eq. (37) gives
the kinetic operator 2p⁺(P⁻−p⁻), and eqs. (71), (75) give the
cylinder and its heat-kernel representation. The close analogue
in Mukhopadhyay [hep-th/0512161v2](https://arxiv.org/pdf/hep-th/0512161v2)
§4 eqs. (4.2)–(4.3), (4.7) explicitly projects a covariant pure-spinor
instantonic boundary state on the physical DDF space at nonzero q⁺;
§5 eqs. (5.1)–(5.5) explicitly perform the longitudinal pole
continuation and use τ=X⁺/(2πq⁺). The paper does not construct a full
covariant pure-spinor gauge-fixed propagator and its result is not an
open-closed RNS BV equivalence theorem. Berkovits
[hep-th/9308129v1](https://arxiv.org/pdf/hep-th/9308129) eq. (4) exhibits
the triality free-field change between the GS and GSO-projected NSR
physical description in lightcone gauge. The relevant prior art
already establishes the ordinary physical state continuation; our use
of it is to control all source shifts and the next-power test.

Fix a nonzero Euclidean six-DD displacement X. Rotate its direction into
one direction of a DD two-plane; analytically continue the two-plane
to Lorentzian lightcone coordinates. For every cylinder at this same
X, use the same lightcone frame and same ten-dimensional supercharge
components. There are four remaining DD Fourier directions q_I
(the four physical NN momenta vanish). Their separation components
X_I are zero in this frame. Denote the positive Euclidean continuation
of the two longitudinal components by X_+, X_-, so |X|²=2 X_+ X_-.

For each fixed closed physical oscillator state of mass M, the covariant
denominator is -2 q⁺ q⁻ + q_I² + M² - i0. At Lorentzian nonzero X⁺
pick the usual Feynman residue, with q⁺ of the appropriate time sign.
Continuation of the exponent to the Euclidean spacelike domain gives
up to constant phases
```
 integral_0^infty dP/(2P) exp[-P X_-]
    integral_R4 d^4q exp[-X_+ (q²+M²)/(2P)] N(P,q)
 = integral_0^infty ds/(2s) exp[-X_+ X_-/(2s)-s M²]
    integral_R4 d^4q exp[-s q²] N(X_+/(2s),q),
 s=X_+/(2P), P=q⁺ after continuation.
```
Thus the Gaussian integral yields the expected six-dimensional
heat-kernel dt t^-3 exp(-2πh/t) in D345 units, h=|X|²/(4π²α′),
s=πα′t/2, and **p⁺ is proportional to X_+/t**, not to |q|.
This follows from spectral time propagation, rather than making a
q-dependent spinor split inside a covariant off-shell integral.
The explicit Euclidean p⁺ relation may not be inserted into an
arbitrary off-shell numerator prior to taking the q^- pole.

The global rotation of X is a Spin(6) operation on the source space
(4,2) of the eight lifted SWY spinors. It has determinant
(det U_4)^2=1. If we use the rotation as a position-dependent coordinate
change on (X,λ), the super-Jacobian is block triangular with identity
on X and determinant one on λ. Hence Berezin integration of products
of any number of constituent cylinders is invariant. On patches this
is a common pointwise source chart; transition rotations also have
determinant one. The χ=0 point is excluded while doing the separated
calculation. External tensors, if present, must be rotated jointly;
this statement does not move an independently displaced boundary
or a joined hard source to another point.

## 2. Complete zero-mode shifts retain the D345 parity

The physical lightcone charges of GG (14) contain a zero-mode term
q_I γ^I S_0 / sqrt(p⁺) and a nonzero-mode term
sum_n (α_-n S_n+α_n S_-n)γ/sqrt(p⁺). Accordingly the broken
source on the zero mode is η_K -> η_K + c0 q_I γ^I η_D/p⁺
with a convention-fixed constant c0. The oscillator source on
each level is A_n=c sqrt(n/p⁺)η_D·Γ. This is the same source unit
as D345, not a new p⁺-dependent field redefinition. The four
kinematical and four dynamical components are fixed by the one
lightcone plane, independent of loop momentum.

Recall D345 zero-mode polynomial in its flux normalization. A term
of kinematic degree k=0,2,4 supplies b^(2−k/2)(p⁺)^(k/2);
b=tan(πJ). Expand its kinematic factors in η_K and the shift
q_Iγ^Iη_D/p⁺. Let r be the number of replacements. The oscillator
coefficient of angle power p and dynamical degree d=0,2,4
supplies a^p(p⁺)^(-d/2)F_pd(t), a=πJ.
The source degree is k+d, including shifted factors. Necessarily
r≤k and d+r≤4; odd r integrates to zero because q_I is a centred
Gaussian. The exact even-r Wick contraction contributes
t^(-r/2) times constant tensors, not an uncontrolled angular function.
With p⁺~sqrt(h)/t the remaining zero-mode/oscillator momentum factor is
```
 (p⁺)^[(k−d)/2−r] t^(-r/2)
  ~ h^[(k−d)/4−r/2] t^[-(k−d)/2+r/2].
```
This handles inverse p⁺ powers explicitly, including cases k<d.
There is no independent integration direction to align for each
constituent cylinder.

D345's exact graded oscillator log and finite-angle BCH parity imply
coefficientwise after exponentiating the oscillator log,
```
 F_pd(t)=f_pd t^(-p-d)+O(t^(-p-d+2)(1+|log t|)).
```
This includes vanishing leading terms f_pd=0. The vacuum identity
(p=d=0) is separate and exact. The facts used are: missing next
winding power in the symmetric BCH product; no dangerous n-pole
except (p,d)=(2,0),(1,2),(0,4); even winding traces vanish by
Clifford degree, odd winding factors cancel the candidate poles,
and the cubic nested-commutator trace vanishes. Those are exact
D345 oscillator statements, not rederived by assuming a pole-only
approximation.

For the leading term above the integrand has t^(-1-A), where
```
 A = 2+p+d+(k−d)/2−r/2
   = 2+p+(k+d−r)/2 >= 2.
```
The source flux degree is j=p+2−k/2. Taking J=hJhat and
η=h^(3/4)ηhat, with b~πJ and b/(πJ)=1+O(h²), the entire
prefactor of its t integral is precisely h^A:
```
 j+3(k+d)/4+(k−d)/4−r/2 = A.
```
Therefore the leading integral gives h^A × h^(-A)=O(1).
The next-power oscillator gap implies an error bounded by
```
 h^A integral_0^epsilon dt t^(-1-A+2) exp(-c h/t)
                             (1+|log t|)
 = O(h² (1+|log h|²)).
```
A>2 gives a single log at worst, and A=2 allows a second log
under the conservative displayed remainder. (When the actual
coefficient has only exponentially small remainder the bound is
stronger.) At large t all nonidentity oscillator coefficients
decay exponentially. For the oscillator identity d=p=0,
the remaining t exponent is at most -3 because r≤k. Thus
the tail t>=epsilon in the difference contributes O(h^A)
even with inverse p⁺. This rules out both an h-linear term and
a concealed time-cutoff boundary term in the geometric product.
The broad O(h² log² h) bound is sufficient for the slopes.

At fixed finite source Taylor order there are finitely many
Grassmann and flux monomials. One can differentiate first at
J=0 for the J^0,J²,J⁴ coefficients rather than appeal to
nonuniform convergence at J/h→1. Each coefficient of each
scaled connected cylinder has O(1) leading piece and no O(h)
relative correction. Ordinary exponentiation of the commuting
body and finite exterior-algebra exponentiation of the odd-source
part preserve this bound. Thus after returning to eight
unscaled lifted sources and differentiating 2n times in the
angle, the geometric saturated density, n=0,1,2, has
```
 h^(-6-2n) [L_n + O(h²(1+|log h|²))].
```
L_n is the geometric leading coefficient; D345 calibrates
its source unit to the leading SWY light disk, not the full
BV measure. This is a proof of vanishing next coefficients
in the isolated geometric continuation. It does not require
that the unknown physical measure q also vanish.

## 3. RNS source and locality at the physical pole

SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) eqs.
(2.11)–(2.12) define the geometric boundary source by
the contour integral of j_A=e^(−φ/2) S_A and give the
leading θ̃=θ/(2πi) normalization. Their text makes the
picture-adjustment caveat explicit for off-shell insertions
and says on-shell insertions permit the geometric prescription.
Footnote 4 restricts the field-to-collective-coordinate map
to leading order. The latter caveat cannot be discarded.

For a fixed chiral 16-component odd parameter θ, the
singular part of the same-picture current OPE is the vector:
```
 j_A(z)j_B(w) ~ (z−w)^(-1) (Γ^M)_{AB} e^(−φ)ψ_M(w).
```
Indeed the same-chirality spin product has 10,120,126
representations, realized by 1-,3-,5-form fermion products.
With the e^-φ/2 ghost factors their exponents are -1,0,+1.
The vector Γ^M_AB is symmetric, so θ^Aθ^B Γ^M_AB=0.
Thus the single even source current θ·j has no self-collision
pole in this picture. Repeated contours can be moved to the
physical puncture without a pairwise source-current residue.
This is the precise same-parameter statement; it does not
apply to arbitrary independent source spinors or coincident
PCOs. The operator commutes with BRST (weight-one integrated
physical charge), and its induced action in nonexceptional
on-shell cohomology is the supersymmetry generator.
Picture adjustment there is a change of representative.
Consequently the physical disk one-point residues of the
geometrically continued RNS boundary state transform by
the same broken supercharge on the physical Hilbert space
as the GS residues. The boundary reflection relations are
the same after triality; the overall source scale is calibrated
by the SWY leading disk. This identifies the supersymmetry
action on residues, rather than postulating that arbitrary
off-shell θ vertices are a well-defined supersymmetric BCFT.

There is also a limited but useful locality statement. Use an
unstubbed, local disk one-point boundary-state representative
with the closed puncture at the origin, and strip the
boundary displacement phase exp(iq·X). The flat CFT
gluing state has no momentum-dependent oscillator coefficients,
and the contour actions and ordinary local PCO insertions
at fixed level yield polynomials in momentum: only finitely
many ∂X Wick contractions occur. No additional integrated
closed punctures generate denominators. A lightcone
extension chosen with fixed p⁺≠0 is independent of q⁻ and
may have inverse p⁺ factors. Suppose the same physical
residue is used on both ends in a common BPZ convention.
Then at fixed oscillator level, a covariant polynomial
numerator and this lightcone extension differ by
```
 N_RNS(q)-N_LC(q⁺,q_I)
 = (-2q⁺q⁻+q_I²+M²) P(q⁻;q⁺,q_I),
```
where P is a polynomial in q⁻ (division by the linear
pole factor; inverse powers of q⁺ are allowed in its
coefficients). Cancelling the propagator leaves a finite
sum of δ^(j)(X⁺), all zero for the separated X⁺≠0
used above. Equivalently a BRST-exact endpoint times
b0⁺/L0⁺ produces a no-propagator contact using
{Q,b0⁺}=L0⁺, when paired with a BRST-closed other end
in the same projector. Equality of physical residues
plus the polynomial hypothesis is sufficient for the
separated propagating part, not a proof of arbitrary
off-shell equivalence.

At a finite level cutoff the contact statement is exact.
For the geometric cylinder's finite J/λ derivatives
the oscillator coefficient counts in D345 are sums/products
of polynomial-weighted divisor sums, so the separated
physical spectral sum converges with exp(−const |X| sqrt(N)).
Any distributional limit of the contact-only terms has
the same support if it exists. This does not assert
convergence of arbitrary unphysical RNS component level
sums or that the actual SWY cyclic cell prescription
has precisely these bare local numerators. That is an
additional matching requirement.

## 4. Finite stubs: smooth is not zero

The inverse-propagator proof above fails for nonpolynomial
q⁻ dependence. A fixed covariant stub introduces
exp(−σ(q²+M²)), which is entire, not a polynomial.
It obstructs the simple Lorentzian residue argument.
The independent D346 CONTACT-SUPPORT calculation correctly
shows that the finite interval of Schwinger propagation
has the smooth but nonzero kernel
```
 C_LU=P(−i∂X) integral_L^U ds (4πs)^(-3)
                    exp[−s M²−|X|²/(4s)]
```
for a covariant polynomial P, fixed 0<L<U, and its
uniformly bounded mode sum under that report's hypotheses.
No residue-only argument is allowed to declare this zero.
Here is the complementary source-grade test.

1. If a physical connected-cylinder difference ΔC is
jointly analytic in the Cartesian χ and J and a finite
exterior polynomial in the *common physical* λ, with
ΔC(J=λ=0,χ)=0 (no-force) and rotational symmetry,
its source-free body starts at J² (no invariant linear
SU2 triplet). Thus the body is at least O(h²) in the
scaled variables. Every other even source term has at
least λ², hence at least O(h^(3/2)). χ adds only
nonnegative half-powers. Such a ΔC cannot shift any S_n
even multiplied by singular unscaled leading spin
cylinders: their whole scaled connected log/exponential
is O(1) coefficientwise, and we first multiply, then
extract λ^8 and J derivatives. A regular source-independent
measure 1+qh is *not* a connected-cylinder difference
subject to no-force and is not excluded.
2. For a fixed positive **lightcone proper-time window**
of our geometric integrand the exact inverse p⁺
power counting of §2 gives O(h^A), A>=2, including
every dynamical zero-mode shift. Thus this window
also cannot supply the geometric next slope, even
without assuming Cartesian analyticity of its separate
lightcone components.
3. A general *covariant* finite stub applied to a
noncovariant rational inverse p⁺ contact is not
automatically in either regular class. One must complete
its tensor covariantly and control the associated
distributional longitudinal zero mode. Likewise an
actual joined vertex can introduce light denominators,
and a moving small stub can create an inverse separation
power as shown in CONTACT-SUPPORT. These require matching
the complementary local/cyclic vertices. A surviving
finite q^- entire function which is not an ordinary
polynomial need not have point support.

The geometric finite-angle result thus resolves the
independent-cylinder source alignment and within the
isolated geometric chart removes the next-power
loophole. It strengthens the physical on-shell residue
bridge and rules out *uniform analytic connected*
contact corrections as a source of the physical slope
in matched variables. It does not prove the actual
unmatched cyclic quantum source/measure belongs to
this regular class and does not determine the local
P_i/q transport, exceptional ghost sector, joined E,
or global BV cycle. The D315 Claude audit's independent
shorter conditional p₂=c=0 route is not decided here.

## Checks

Run check_d346_covariant.py. It compares direct p⁺ spectral
integrals against the changed proper-time integrals and
independent Bessel forms for 63 mass/momentum/zero-mode
moment cases. It checks by exact rational arithmetic
70 combinations of k,d,r,p, with all allowed inverse
p⁺ powers, that the prefactor and leading exponent agree
and A>=2. It also checks regulated Fourier derivatives
of point-supported polynomial q^- contacts at nonzero
separation. These are tests of the algebra and continuation,
not an implementation of the entire RNS string measure
or independent verification of D345 oscillator parity.

### Longitudinal zero-mode check

The scalar level pole continuation can alternatively be obtained
directly from the Lorentzian Feynman Schwinger integral: before
Wick rotation the q⁻ Fourier integral gives a delta distribution
δ(X⁺−2s q⁺), with derivatives for polynomial q⁻ numerators.
For finite positive s and X⁺≠0 this fixes q⁺ away from zero,
then Wick continuation yields §1. This avoids an assumption
about closing a contour uniformly through q⁺=0. The endpoint
s→∞ corresponds to q⁺→0. For the geometric source coefficients
in §2 it is harmless: terms with at least one nontrivial
oscillator insertion decay exponentially and the identity
term decays at least t^-3 after all Gaussian contractions.
An extra distribution supported on the longitudinal zero
mode in an *arbitrary off-shell projected/contact* extension
is a separate issue. The polynomial q⁻ no-propagator identity
only excludes noncoincident lightcone-time terms if its
coefficient extension in q⁺ is likewise well-defined without
additional q⁻-dependent support. This is another reason not
to treat generic covariant finite stubs or exceptional BV
mode integration as already matched.
