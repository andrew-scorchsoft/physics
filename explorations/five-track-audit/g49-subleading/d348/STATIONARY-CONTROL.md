# D348 stationary-envelope negative control

31 December 2026 · OpenAI Dot subagent. Mathematical control of the
inference from the stationary two-form mark to the physical threshold
integral. No human specialist review and no claim that this is a string
vertex. This addresses the stationary route, not the full BV calculation.

## 1. A stronger nonuniform control

D347 JOINT-REF multiplies the reduced light density by a radial bump which
changes the four-photon coefficient while preserving both protected
moments. The following example also preserves the entire classical
stationary value **and its source derivative**, for every real triplet
source. It therefore provides a test against the possibility that an
exact all-flux stationary energy could, by itself, repair the inference
from nonuniform light data.

Use D347's scaled variables \(W=\sqrt a W_0\), \(x=W^2\), \(t=\sqrt{g_B}\),
\(a=g_B/(16\pi^3)\). Let \(j\) be the real scaled triplet and put
\(Q=|W-j/2|^2=x-j\cdot W+j^2/4\). Fix a real smooth bump
\(\phi\in C_c^\infty(1,2)\), \(\int\phi=1\), and write

\[
 f(x)=e^x\phi'''(x)/\sqrt{x}.
\]

Extend f by zero outside its support. Consider the modified exponent

\[
 E_t(W,j)=-x+j\cdot W+t\lambda Q f(x)
         =j^2/4-Q(1-t\lambda f(x)).
\]

It is analytic in the three source components for fixed t and W, rotationally
invariant, real on the real cycle, and gives a positive density. For
\(|t\lambda|\|f\|_\infty<1\) the unique global maximum is exactly
\(W_*(j)=j/2\) and the value is exactly \(j^2/4\), without approximation.
The full first derivative of the correction in W and j vanishes there.
Thus *any* derivative of the stationary value, including the two-form
one-point test and its absence of a cubic term, is unchanged in this
model. This holds even without taking a large-volume or small-flux
limit. The off-shell Hessian can change; this is the quantum-density
information which a stationary energy does not measure.

In the reduced photon test let \(I_n\) denote the coefficient of \(s^n\)
for \(s=j^2\) after integration over d^3 W. Angular averaging of the
unperturbed exponential yields \(x^n/(2n+1)!\). The insertion of
\(-j\cdot W\) contributes \(-2n\) times this coefficient, while
\(s/4\) supplies \((2n)(2n+1)/(4x)\) times it. The first-order relative
shift, further divided by \(m_n=\Gamma(n+2)/\Gamma(n+3/2)\), is

\[
 \delta y_n=
 \frac{\lambda}{\Gamma(n+2)}\int_1^2 \phi'''(x)
 \left[x^{n+1}-2n x^n+\frac{n(2n+1)}2 x^{n-1}\right]dx,
\]

with the last term zero for n=0. For n=0,1 these polynomials have degree
1 and 2, so the integrals vanish by repeated integration by parts.
For n=2 the cubic gives -6 and the lower powers vanish. Hence

\[
(\delta y_0,\delta y_1,\delta y_2)=(0,0,-\lambda).
\]

The relative half-order four-photon coefficient shifts by
\(-m_2\lambda=-16\lambda/(5\sqrt\pi)\), even though the stationary
curve is exactly unchanged. The source insertion is only quadratic
in j, like the explicit-source degree in D315's local six-term model;
it is the radial/coupling dependence that fails that grading. At fixed
unscaled W0 the support escapes to infinity as t→0. The leading
pre-displacement light measure has exp(-h|W0|); at fixed positive h
the support is suppressed at least by exp(-h/√a), with polynomial
source derivatives not changing this conclusion. This is the same
threshold-specific invisibility as D347 JOINT-REF. For fixed bounded
source j the density and its first difference quotient are dominated
by an integrable Gaussian, so there is no illegitimate exchange of
derivative and integral in this counterexample.

One can strengthen the stationary-side invisibility to any finite
number of local derivatives at the saddle. For any integer k≥1 use
\(Q^k e^x\phi^{(k+2)}(x)/\sqrt{x}\) as a *first-order* insertion.
Its derivatives of total order below 2k vanish at W=j/2. An exact positive continuation, valid for all real j, is
\[
E_{t,k}(W,j)=j^2/4-Q\exp[-t\lambda Q^{k-1}f_k(x)],\qquad
 f_k=e^x\phi^{(k+2)}(x)/\sqrt{x}.
\]
The exponential is strictly positive, so the same unique global
maximum and value hold for all t and all j. The Taylor coefficient
in t is the proposed Q^k insertion. On each bounded source domain
the correction is bounded on its compact W support and the
coefficient expansion may be integrated. Derivatives in W and j
of total order less than 2k vanish on the stationary locus, since
Q^k vanishes to order 2k and the rest is smooth. In particular
k=2 keeps all first, second and third derivatives, including mixed
derivatives with respect to independent open and closed marks when
j is their common analytic flux map. The same result holds after
any regular analytic substitution for that map by the chain rule.
No claim is made about unrelated source directions which are not
included in this reduced model.
The coefficient after angular averaging is the degree-(n+k) polynomial
with highest monomial x^(n+k), after the same weight cancellation;
each occurrence of -j·W lowers radial degree by one compared with x,
and each occurrence of j²/4 lowers by two. The lower protected moments
again vanish, whereas for n=2 the shift is
\(\lambda(-1)^{k+2}(k+2)!/6\).
For k>1 this has source degree 2k and does not satisfy the D315 local
source bound; the k=1 example already suffices for the stationary
value and one-point test. The exact continuation above avoids the large-j global maximum
problem of merely adding the first-order Q^k term to the exponent.

If, as a *model* of the scalar comparison, this same source-dependent
light exponent multiplies each common leading Ward polynomial and
has no spectator dependence, the normalised finite spectator steps
are unchanged too. That additional model assumption is not an actual
supersymmetric string construction. In particular the existence of a
BV-compatible extension of the example to all hard external states
has not been shown. The core obstruction requires no such extension:
the exact stationary energy and two protected reduced moments do not
determine the third.

## 2. The classical mark: worldsheet Stokes and its scope

Read at source Seiberg–Witten [hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3),
(2.1–3), (2.49–55), §3.2. For constant B on the covering space, the
normalisation in (2.1) expresses the bosonic B coupling as a boundary
term. For a disk mapped into the compact torus, a lift of the bulk
map exists because the disk is simply connected. For a smooth
regulated map on that cover,
\(B=d\Lambda\), \(\Lambda_i(X)=\tfrac12 B_{ji}X^j\)
with components defined by \(B=\tfrac12 B_{ij}dx^i\wedge dx^j\).
Stokes gives \(\int_\Sigma X^*B=\oint_{\partial\Sigma}X^*\Lambda\).
Dirichlet intervals contribute zero, so the boundary coupling is
exactly on the Neumann arcs. A change of global lift adds a constant
one-form, whose integral over the closed lifted boundary is zero;
this remains true when different Dirichlet arcs have different
lattice lifts. If caps are excised around boundary-changing states,
the cap boundaries must also be included. Dropping their integrals
would break the equality.

This is an exact worldsheet identity for the bosonic part in a
geometric prescribed regulator, not a claim that a non-periodic
linear photon is a physical state on the torus. The superpartner
test must use the gluing (2.49) and its gauge-source completion.
SW explicitly distinguish a supersymmetric Pauli–Villars
regularisation from point splitting, where the collision contact
modifies (2.51) into (2.55). This is a concrete reason not to assume
that the geometric variation and an independently subtracted hard
state have the same finite map. D347 CAP-REF computes the
single insertion with both oscillator and fermion terms, but Stokes
does not automatically identify its quantum finite complement.
At tree level it supports use of a common geometric regulator before
gauge-fixed elimination and the cap descent; at finite volume it is
not a globally allowed large gauge transformation. In a general
higher-topology torus worldsheet a lift need not exist (winding
sectors require a separate test).

Maccaferri–Vošmera
[2103.04921v2](https://arxiv.org/pdf/2103.04921v2) (4.17–21) verify
the second-order binding and give a central-charge formula conditional
on saturation. D347 RESPONSE supplies a separate disk rank/one-point
route. Even granting the classical stationary value exactly, the
above control shows why the uniform quantum transfer remains a
necessary extra input. MSV
[1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §1 explicitly
distinguish the classical 1PI action gauge identity from the
quantum/Wilsonian invariance of the action **together with the measure**;
this directs the remaining physical test to the complete push-forward.

## 3. What remains

The actual calculation must establish the joint first differential
of the physical source-dependent weighted measure (or compute the
weighted difference directly) with the hard restriction kept fixed.
A regular local expansion with the D315 six coefficients would exclude
the new control, just as it excludes D347's older bump. Here the
stationary value by itself, even supplemented by its derivatives,
cannot be used as evidence that this exhaustion holds. No physical
counterexample is supplied and no claim that p2 in the regular
class is nonzero follows. It remains productive to solve the
classical mark, but that route cannot substitute for D348's quantum
uniformity check.

Reproduce using check_d348_stationary.py. It checks the polynomial
weights, their extension, and the k=1 result by independent numerical
integration in a compact radial/source model.

## Addendum A. A rational, jointly non-differentiable control with the same stationary value

The compact bump is not necessary. Retain D347's transverse integration
variables H=h/√a and Z=Hr. Put ρ=t r, β=t j, and
\(v=r/(r+H)=\rho/(\rho+\kappa h)=x/(x+Z)\), where κ=4π^(3/2).
Consider the first-order insertion

\[
 \lambda t Q\, \frac{P(v)}{r+H},\qquad
 P(v)=v^2-\frac{22}{19}v+\frac{39}{133}.
\]

In unscaled invariant variables this is
\[
 \lambda\frac{|\boldsymbol\rho-\beta/2|^2}{\rho+\kappa h}
 P\left(\frac{\rho}{\rho+\kappa h}\right).
\]
Here \(\boldsymbol\rho=tW\) is quadratic in the original canonically
normalised charged bosons and \(\rho=|\boldsymbol\rho|\). This expression
is homogeneous of degree one in the original invariant/source variables
and is analytic away from their joint singular denominator. It uses no
explicit ratio with the coupling in the first insertion. It is not jointly
differentiable at the origin and is outside finite regular Taylor vertices.

For strict positivity and the exact same stationary value for all real j,
choose any fixed 0<η<1 and replace the reduced exponent by

\[
 E_t=j^2/4-Q\left[1-\eta\tanh\left(
 \frac{t\lambda P(v)}{\eta(r+H)}\right)\right].
\]

The coefficient of Q lies in [1−η,1+η], so the reduced exponent
has its exact global maximum at W=j/2 at the physical coincident
stationary slice h=0. The full leading displacement weight still
has the factor exp(−Hr), and we do not assert that the whole
noncoincident integrand is stationary at W=j/2. At the isolated
origin one may define the coefficient arbitrarily in this interval.
The perturbation is positive after exponentiation, and
differentiation at t=0 produces the required insertion. The first
difference quotient of the exponential is bounded by
\(C Q e^{j^2/4-(1-\eta)Q}/(r+H)\); the analogous bound after any fixed
number of j derivatives is a polynomial times the same Gaussian
and reciprocal. For sources in a bounded domain these bounds are
integrable against H²r⁵ exp(−Hr), because at r→0 the H integral
has order r^(−3), and the additional inverse r worst case leaves
r¹. Therefore all the following coefficient calculations are
legitimate differentiated first-order comparisons.

Let \(M_{a,k}=\mathbb E_{\mathrm{Beta}(a,3)}[v^{k+1}]
=(a)_{k+1}/(a+3)_{k+1}\). After dividing by m_n, the weight for
v^k in P is

\[
 A_{n,k}=M_{n+2,k}
 -\frac{2n}{n+1}M_{n+1,k}
 +\frac{2n+1}{2(n+1)}M_{n,k}
\]
for n≥1 and \(A_{0,k}=M_{2,k}\). This follows by using Z∼Gamma(3,1)
and the three angular terms from section 1: the factor
1/(r+H)=v/r leaves exactly the gamma laws with shapes n+2,n+1,n
respectively. For n,k=0,1,2 the rational matrix is

\[
A=\begin{pmatrix}
2/5&1/5&4/35\\
23/80&9/56&57/560\\
5/21&1/7&2/21
\end{pmatrix},
\qquad
A(39/133,-22/19,1)^T=(0,0,-1/2793)^T.
\]

Thus both protected coefficients and the complete stationary
comparison are unchanged, while the normalised target shifts by
\(-\lambda/2793\). As above the same spectators can be appended in
a reduced model without modifying their finite increments; there
is no demonstrated physical BV source completion.

### How this illustrates the neutral-continuum gap

The factor v^m can arise from elementary four-dimensional continuum
integrals with repeated massive denominators:
\[
\frac{m(m+1)}{\pi^2}\rho^m
\int_{\mathbb R^4}\frac{d^4p}{(p^2+\rho+\kappa h)^{m+2}}=v^m,
\qquad m\ge1.
\]
Consequently the rational control has an exact representation as
a sum of three integrals with regular polynomial numerators
\(\rho^{m-1}|\boldsymbol\rho-\beta/2|^2\).
Removing the tail |p|>Λ of any of these integrals costs
O(t^(m+1)) times a fixed Λ-dependent constant in the scaled
region. The half-order is thus an inner soft effect, not the
arbitrary ultraviolet cutoff. This is **not** an identification of
a physical D3 mode: the free D3 photon has no homogeneous mass
ρ+κh, DD displacement does not change its free mass, and the
charged condensate gives a localised coupling rather than the
uniform mass in this example. The formula supplies a concrete
mathematical test of the sufficiency of fixed-cut heavy regularity
plus stationary checks; a physical analysis must exclude this
kind of singular light inverse in the actual projected sewn cells.

## Addendum B. Which genuine marks are protected against repeated poles?

At constant background two-form on the D3, the massless open-string
metric and coupling of SW (2.5),(2.44), in a regular gauge-compatible
chart, are analytic even functions along the fixed skew ray. The
quadratic massless inverse propagator is O(p²); the background
changes its kinetic metric and normalisation, not its zero-momentum
mass. Differentiating it any fixed number of times in that constant
flux leaves O(p²), and differentiating its inverse leaves O(p^−2).
A mixed vector end current of D347 STATIONARY is O(p), so a
single photon strip with both ends and any fixed number of those
constant-flux marks is integrable at p=0 in four dimensions.
This validates the narrower stationary regularity mechanism for
actual free massless strips. It does not require a uniform gap for
that continuum. It assumes the same gauge and subtraction map,
rather than replacing an arbitrary hard-state vertex by a flux
derivative.

For arbitrary marked cells the necessary bound is stronger than
the gap of the *heavy* inverse. With q constant-numerator
two-legged insertions on a massless line, the two O(p) ends
leave p^(−2q). The radial measure is p³ dp; q=1 is integrable,
q=2 logarithmic. For example
\[
\int_0^\Lambda \frac{p^5,dp}{(p^2+\mu^2)^3}
=\tfrac12\log(\Lambda^2/\mu^2)-\tfrac34+O(\mu^2/\Lambda^2).
\]
If the end currents have no p suppression, one repeated
denominator already produces a logarithm. A constant-momentum
two-form mark avoids this problem by its actual p² dependence,
but a finite on-shell hard/soft projected mark or contact has not
been shown to coincide with it. This is not evidence of an
unsuppressed physical term: Ward identities, complementary cells,
and the localisation of the D3 response may remove it. It specifies
why the source-specific light-restoration check must be proved
in addition to the coefficientwise heavy BV Taylor construction.
No inference from the fixed-cut regularity of an individual
heavy graph to the fully restored hard amplitude is made.

## Addendum C. Vanishing on the separated mixed-field slice to arbitrary order

The M=0 example above has an independent source term when ρ=0.
This is unnecessary. For an integer M≥1 replace P(v) by v^M P_M(v),
where the following monic quadratic solves the two protected tests:

\[
 P_M(v)=v^2+A_M v+B_M,
\]
\[
 A_M=-\frac{2(M+3)(37M^2+198M+176)}{(M+8)(37M^2+161M+114)},
\quad
 B_M=\frac{(M+2)(M+3)(37M^2+235M+312)}
 {(M+7)(M+8)(37M^2+161M+114)} .
\]

This preserves stationarity and the same positivity and derivative
bounds: v∈[0,1] and the coefficients are bounded for each M.
The correction now vanishes when ρ=0 at fixed h>0 even with
nonzero source. Its fixed-positive-h separated Taylor series starts
with an arbitrarily high power of ρ, due to v^M. The rational
source degree is still two and the first physical insertion
remains homogeneous of degree one in the original invariant
variables. The continuum representation uses m=M+1,M+2,M+3,
so the finite-cut tails remain suppressed.

Indeed shift the three matrix columns in Addendum A by M. Using
\(M_{a,k}=a(a+1)(a+2)/[(a+k+1)(a+k+2)(a+k+3)]\),
take the ratio of its 3×3 determinant to the upper-left 2×2
determinant. The latter is positive for M≥0 and the ratio is

\[
 \frac{\delta y_2}{\lambda}=
 \frac{8640(11M^3+79M^2+126M-16)}
 {(M+4)(M+5)(M+6)(M+7)^2(M+8)^2(M+9)
 (37M^2+161M+114)}.
\]

This is nonzero for every nonnegative integer M (negative at M=0,
positive for M≥1). For M=1, P_1=v²−137v/117+73/234 and
the target shift is +5λ/9828. The examples therefore survive
any fixed finite list of separated Taylor tests while preserving
the entire stationary curve, the first-order source degree and
the two protected moments. At fixed h the absolute integrated
separated moments are suppressed by the same arbitrary extra
power of ρ, because exp(−h|W0|) bounds all polynomial W0 moments.
As before this is not the actual string perturbative series.

A further distinction about the two independent marks: if the
constant-flux reduced source is j=j_open+j_closed (or more generally
the common analytic map of the physical combined flux), the
modified exponent depends only on that same combined source.
After normalising the two additive marks alike, their derivatives
are *identical even off shell* in this reduced model, rather than
only equal on the stationary branch. This is the relevant simple
background-field symmetry. The model does not supply the full
superstring BV master equation, the spin/RR Ward map away from the
stationary solution, or hard generic-momentum source descent.
A purported proof invoking one of these stronger identities must
say what additional condition excludes this family.
