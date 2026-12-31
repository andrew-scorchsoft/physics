# D345 — geometric mixed annulus with both kinds of broken supersymmetry

## Verdict

The isolated geometric D(-1)/D3 cylinder provides considerably more than its
massless open-channel pole. In the Goldstino chart defined by applying the
broken target-space supercharges to the D(-1) boundary state, the full
zero-flux eight-source connected cylinder has an exact nonzero-mode trace.
Its short closed-time expansion has **no next power after the leading
one**. Its eight-source term accordingly has no (h^{-5}) term following
(h^{-6}). The disconnected contribution from the square of the
four-source cylinder also has no such term. This proves the geometric
zero-flux statement, independently of unknown absolute Goldstino units.

A further exact oscillator-character argument excludes the first subleading
short-time power at finite active angle for all source coefficients necessary
for the geometric leading saturated annulus. It is a prediction of zero
linear slopes in this *geometric* chart, not an identification of the
quantum-BV Wilsonian measure or the physical D315 slopes. The remaining
issue is matching genuine boundary-state sources, joined source-dependent
open-string vertices, and the measure in a common regulated chart.

## Sources and premises

* Green & Gutperle, [Light-cone supersymmetry and D-branes](https://arxiv.org/pdf/hep-th/9604091), eqs. (14)–(24) give the GS charges and boundary states; (29)–(35) give their Grassmann wavefunctions; (47)–(57) give the constant-flux gluing matrices and normalization. A convention change reverses the signs of their preserved/broken combinations compared with SWY; no relative oscillator multiplicity follows from that change.
* Morales, Scrucca & Serone, [Scale independent spin effects in D-brane dynamics](https://arxiv.org/pdf/hep-th/9801183v3), §III eqs. (3.1)–(3.3) and §V eqs. (5.1)–(5.5). Their saturation argument yields leading spin effects for p,p+4; it does not exclude higher-source oscillator corrections.
* SWY [arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1), (2.11)–(2.12) geometrical displacement and broken supersymmetry insertion, (2.14)–(2.19) mixed sector and conventions, (2.26) leading light-disk source vertex. Their (2.12) explicitly notes possible PCO issues for off-shell covariant states. The lambda convention is \(lambda=theta_{dot}/(2pi i)\). That leading identification calibrates a common linear geometric source, but is not proof of its higher-order continuation in the physical BV chart.
* Cvetic, Garcia-Etxebarria & Richter, [On the U(1) D-instanton contribution](https://arxiv.org/pdf/0905.1694v3), §2.1. This is the same lifting problem; the cited work considers the light-open and massless-closed regimes separately. It is not a source for the full dynamical supertrace computed here.
* Repository D311 ANNULUS and D315 calculations: open time \(ell\), character normalized with both orientations and 1/2 annulus measure, separation \(h\) fixed by \(exp(-2pi ell h)\), angle \(J\) fixed by the light masses \(h\pm J\).

Use a complexified Euclidean lightcone in a DD plane, as in the boundary-state continuation: physical separated amplitude has positive \(h>|J|\). Four lifted chiral Grassmann components are kinematical, four dynamical. In this note \(p^+\) and Fourier transverse momentum are analytically continued before return to real transverse separation. All statements refer to a *single isolated cylinder* with exactly constant flux gluing and an actual supersymmetry orbit, not arbitrary off-shell SFT source insertions. There is no cylinder tadpole subtraction change between the two orientations.

## 1. Exact source-only cylinder and Grassmann wavefunction

The D311 theta quotient is
```
Z(J,ell)=-theta1(z)^2 theta1(d)^2/[eta^6 theta1(z+d)theta1(z-d)]
z=tau/2, d=i ell J, tau=i ell.
```
Its modular transform, with closed time t=1/ell, angle a=pi J,
b=tan(a), and r=exp(-2pi t), is
```
Z(J,ell)=4 ell^2 b^2 R(t,b)
R=prod_{n>=1} [(1-2 r^n cos(2a)+r^(2n))^2 (1+r^n)^4] /
              [(1+2 r^n cos(2a)+r^(2n))^2 (1-r^n)^4].
```
Consequently C(J,h)=4 integral dt t^-3 exp(-2pi h/t) b^2 R.
This includes both orientations and calibrates the leading vacuum term
to J^2/h^2. In particular b/(pi J)=1+O(J^2); using b itself as the mass
angle introduces no relative one-power discrepancy. R(t,0)=1 exactly.

The GS Grassmann wavefunction satisfies
p^+(1+M) d/dtheta +(1-M) theta =0. At zero flux the spinor gluing
matrix M has two four-dimensional blocks of eigenvalues +1 and -1.
Constant active flux rotates the lifted block by exp(-2 i epsilon a);
in this block (1+M)^-1(1-M)=b K (K antisymmetric, K^2=-I).
The opposite block supplies the four extra Grassmann factors. Deforming
the instanton by the four kinematical supersymmetries multiplies its
wavefunction by exp(2 eta_K theta). In each canonical two-plane the
Berezin coefficient is -b/p^+-4 eta_1 eta_2. The product of the two
planes is
```
 b^2/(p^+)^2 + 4 b/(p^+) (eta_1 eta_2+eta_3 eta_4)
              +16 eta_1 eta_2 eta_3 eta_4.
```
Born-Infeld factors cancel the corresponding trigonometric normalization
of the spin rotation; this follows equivalently from the source-only
zero-mode trace times BI factor =16 b^2. Up to the common overall
normalization, the wavefunction has precisely the momentum polynomial
b^2+4 p^+ b(eta_1 eta_2+eta_3 eta_4)+16(p^+)^2 eta_K^4.
No extra oscillator source occurs for these kinematical charges.

In the kinematical slice let v_i=t_i (N.chi)/h, with N a complex null DD
vector and t_i t_j=delta_ij t^2/3. Calibrating the common Goldstino unit and
phase from the leading SWY disk and choosing its sign convention J+v,
one finds exactly
```
C_kin = C - pi/(2b) (n.t) d_N C
           + pi^2/(8b^2) (n.t)^2 d_N^2 C.
```
Here derivatives are in chi with fixed J, and the nilpotent equations
are projected onto the kinematical slice. For the light determinant
F=log[h^2/(h^2-J^2)], assuming h=chi.chi in the adopted dimensionless
unit, the derivative identities are
```
-d_N F/(2J)=2J(N.chi)/[h(h^2-J^2)]
 d_N^2 F/(8J^2)=(N.chi)^2(3h^2-J^2)/[h^2(h^2-J^2)^2].
```
They are precisely the corresponding nilpotent terms in the light
determinant expansion. The gap between b and pi J is two powers of J.
The massive D311 source-only remainder is analytic and O(J^4);
derivatives divided by b or b^2 cannot produce a linear-relative
correction in this scaling.

In particular, the fixed-h coefficients J^2, J lambda^2, and lambda^4 at
J=0 are exact massless forms in the geometric chart. In
Spin(6)×SU(2)_dot notation, wedge^2 of (4,2)=(6,3)+(10,1);
wedge^4=(20',1)+(15,3)+(1,5). At J=0 only the spin-singlet 20'
can be paired with a symmetric tensor of chi, and the trace scalar (1,1)
is absent. At J lambda^2 the (6,3) likewise fixes the unique radial vector.
Thus the null slice is sufficient to extract the three analytic quadratic
P_i structures of D315 **in this geometric chart**. The putative
q^2 trace is not a second tensor of that class. It is not sufficient for
the eight-source top, or the (1,5) at lambda^4 J^2, or any six-source
term. The dynamical charge is needed.

## 2. Exact full dynamical oscillator character

Let V and S denote the bosonic vector and fermionic spinor one-particle
spaces at a nonzero oscillator level n of the GS string. The GG
dynamical supercharge is number-preserving at level n, with one-particle
action proportional to sqrt(n/p^+) times a triality matrix. After
replacing the broken charge on the D(-1) ket by twice its left-moving
charge (the preserved combination annihilates the ket, and the even
Grassmann-contracted left/right operators commute), set
```
A_n = c sqrt(n/p^+) sum_i eta_D,i Gamma_i.
```
c is the fixed common coefficient following from the chosen normalization of
GG (14)–(15) and source convention. No claim here fixes its absolute
relation to the SFT integration measure. Gamma_i are odd 16x16 matrices
on V+S, obeying {Gamma_i,Gamma_j}=2 delta_ij. Signs from the odd eta's
are included in the Grassmann-expanded product. The Clifford-graded
trace is Str X=tr(V X)-tr(S X).

Let R=R0 exp(a K) be the relative gluing on V+S. R0^2=1 at zero
flux, and R0 commutes with both A_n (lifted dynamical + block) and K.
The degree-2 Clifford representation of K follows from triality of the
dynamical gamma generators under relative rotations. The Fock trace
for an even supermatrix X is sdet(1-X)^-1, by summing symmetric
boson and antisymmetric fermion powers with the inserted grading;
this also holds after nilpotent extension by a finite Grassmann algebra
by the formal graded trace identity. With insertion exp(A_n) on the
deformed boundary the nonzero-oscillator product is thus
```
R_eta = prod_n sdet(1-r^n R0 exp(a K) exp(A_n))^-1
log R_eta = sum_{n,m>=1} r^(nm)/m
                Str[R0^m (exp(a K) exp(A_n))^m].
```
The dynamical zero mode is the usual momentum-dependent shift of the
kinematical source, eta_K -> eta_K+q_I gamma eta_D/p^+. For the full
eta_K^4 eta_D^4 coefficient no such shift can survive, since all four
eta_K factors are required. There is no omission of a dynamical zero
mode in the top formula below.

The script check_d345_oscillator_triality.py constructs all matrices
from real octonion multiplication, checks both sets of Clifford
relations, verifies the relative triality rotation, derives K from
differentiated triality and verifies it equals (up to representation
sign) the appropriate quadratic dynamical Clifford generator. At zero
flux and for four orthonormal lifted dynamical generators it gives
```
R0 eigenspace    dim   Str Gamma_1 Gamma_2    Str Gamma_1...Gamma_4
   -1             8             0                         +8
   +1             8             0                         -8
```
The sign of the last column reverses upon reversing one source
orientation; the absence of even m and quadratic terms does not.
Algebraically this is also the product of the four lifted gamma
generators, dual to the complementary Clifford four-form times the
chirality grading. All even m supertraces of degree below eight vanish.

## 3. Exact zero-flux eight-source coefficient

At a=0 the character log has neither body nor degree two. Its degree
four is
```
[eta_D^4] log R_eta = -8 c^4/(p^+)^2 O(t)
O(t)=sum_{n,m>=1} n^2 m^3 (1-(-1)^m) exp(-2pi t n m).
```
The log and character agree in this coefficient. The kinematical
zero-mode eta_K^4 supplies (p^+)^2; the product is a scalar independent
of q-direction and has no inverse p^+ singularity. With both orientations
and relative normalization fixed as in §1, the remaining closed-time
dependence of the full eta_K^4 eta_D^4 connected term is exactly
```
I(h)=integral_0^infty dt t^-3 exp(-2pi h/t) O(t).
```
The common constant multiplying I(h) is irrelevant for the next-power
test; calibrating the leading coefficient to the SWY light determinant
fixes the physical leading unit, not its full BV measure.

Define E2(tau)=1-24 sum_{n>=1} n q^n/(1-q^n). The odd-winding sum is
```
O(t)=2/(2pi)^2 d_t^2 [(2 E2(2it)-E2(it)-1)/24].
```
Since E2(-1/tau)=tau^2 E2(tau)+6 tau/(pi i), the bracket is precisely
[(E2(i/t)-0.5 E2(i/(2t)))/t^2 -1]/24. The anomalous terms cancel.
Hence
```
O(t)=1/(16 pi^2 t^4)+O(t^-6 exp(-pi/t)),
I(h)=15/(128 pi^8) h^-6 + analytic at h=0 (|h|<1/2).
```
The last line follows by integrating the single t^-4 term and noting
that the remainder at t=0 is exponentially suppressed, whereas at
large t it falls as t^-4 after subtraction. In particular h^-5 is
identically absent. The equivalent Mellin transform is
2 Gamma(s)(2pi)^(-s) zeta(s-2)(1-2^(3-s)) zeta(s-3), with the
apparent s=3 pole canceled. This result is not a truncation of
massive states. The massive states participate in the exact character.

At J=0, the scalar C_lambda2 and C_lambda6 cannot contribute: the
available representations do not contain a Spin(6) / SU(2) scalar
with powers of a single vector chi. The body also vanishes.
The saturation of exp(C) is therefore C_lambda8+(1/2) C_lambda4^2.
The light C_lambda4 is exact in §1 and contains no relative correction.
C_lambda8 has just been computed with exact all-oscillator t dependence.
Thus for this actual geometrical orbit the top saturation has no h^-5.
This is stronger than merely observing a no-force vacuum annulus.

## 4. Finite-angle oscillator parity

Freeze prediction before the explicit degree check: all three leading
D315 slopes vanish in the *geometric isolated cylinder* calibrated to
the same light leading source units, provided the homogeneous
Fourier continuation and common measure are valid. No assertion is
made of SFT BV equality. The following exact coefficient argument tests
the microscopic oscillator part of this prediction.

Conjugate exp(a K) exp(A_n) to the symmetric product
exp(a K/2) exp(A_n) exp(a K/2); the logarithm is odd under simultaneous
sign reversal of a,A_n. For coefficient a^p eta_D^d (d<=4), total
L=p+d, this implies that powers m^l have l<=L and
L-l even; no m^(L-1) occurs. A term in the log sum is proportional to
```
sum_{n,m} n^(d/2) m^(l-1) r^(nm) Str[R0^m W]
```
for W an ordered Clifford polynomial. Its Mellin integrand is proportional
to Gamma(s) zeta(s-d/2) zeta(s-l+1), with the appropriate even/odd m
restriction. Possible first-next exponent s=L-1 could arise only
from the n-pole s=d/2+1 when (p,d)=(2,0),(1,2),(0,4).
For those three cases W has Clifford degree <=2p+d=4. At even m,
Str W=0. For odd m the factor 1-2^(l-1-s) cancels the n-pole when
l=L, s=L-1. For (p,d)=(1,2) there could also be l=1 from the
degree-three BCH term. Its supertrace with R0^m vanishes by cyclicity:
it is a nested commutator of the even Grassmann-contracted A_n and aK
and R0 commutes with both. The other two cases have no lower BCH term.
The only terms with n-pole greater than L-1 are the trivial vacuum,
linear flux, and zero-flux two-source traces, all identically zero
(the even case by Clifford degree; odd case by relative triality).
Thus a nonzero term with leading degree L has no next power.
Products in the exponent inherit this property because all gaps in
the relevant leading powers are at least two. Any logarithms from
coincident lower poles have the same at-least-two deficiency.

To compare this statement with finite-flux saturation, align the
complex lightcone with a DD plane containing each real Fourier vector
q, by covariance. The transverse zero-mode dynamical shift vanishes
in that plane. Zero-mode powers kinematic degree k=0,2,4 are
b^(2-k/2)(p^+)^(k/2), multiplied by angular spin tensors. The oscillator
degree d=0,2,4 gives (p^+)^(-d/2) and the character power t^(-p-d).
Consequently each coefficient has homogeneous Fourier momentum degree
D=(k-d)/2. In six DD dimensions, the heat transform of such a component
scales t^(-3-D/2) times a dimensionless function of chi/sqrt(t). The
leading h exponent of the integral is -2-p-d-D/2. Since J~h,
eta~h^(3/4), and the body/zero-mode angle power is
j=p+2-k/2, the scaled total degree is
```
-2-p-d-D/2+j+(3/4)(k+d)=0.
```
A one-power weaker t divergence would generate precisely the disputed
h-linear term. Its absence follows from the parity above, while
b/pi J differs from one only at relative order two. The full lambda^8
top requires k+d=8 in an individual cylinder, hence k=d=4;
in disconnected products the theta components from all directions must
be combined. All coefficients of J^0, J^2, J^4 relevant to the three
slopes are encompassed by the same finite angle expansion or by products
of it. This is not a calculation from a source-only vacuum character.

**Qualification:** establishing a uniform, finite position-space
continuation of every homogeneous component after pole and local
subtractions remains necessary for the finite angle result. Negative
Fourier degrees for k<d appear lightcone-singular in a fixed chart;
alignment replaces p^+ by a nonzero multiple of |q| and rotational
covariance gives bounded angular dependence. This explains scaling,
not a rigorous proof of the required removal of possible local/contact
pieces for every component. The zero-flux eta^8 scalar is exceptional:
there is no momentum degree or angular dependence and its full heat
integral is evaluated above. Do not relabel the general oscillator
parity result as a completed physical finite-angle moduli integral.

## 5. What this does and does not close in D315

D315's combination S_n=q-2[n(2n+1)P1+4nP2+10P3]/(2n+5) is for
a physical matched chart, not automatically the geometric cylinder.
Our computation shows absence of the candidate P_i correction from
the isolated geometric cylinder, and exact zero-flux saturated
absence of a next power after leading h^-6. General angle oscillator
parity supports the same three-slopes prediction. In particular, an
explanation invoking generic massive oscillator corrections to this
isolated cylinder must reckon with the exact O(t) and parity
calculation rather than merely assert that massive strings can enter.

Still open: derive the all-source map from physical off-shell/BV
coordinate and demonstrate its Jacobian, factorization subtraction
and absence of a residual neutral density q. The endpoint spin tensor
disk calculations of the separate D345 source task can be matched to
the Grassmann wavefunction and triality action at normalized leading
order; a statement about regular congruence of projected endpoint
vertices does not establish the full quantum measure. This is the
precise remaining gap. No physical D315 S0/S1/S2 or E cancellation is
certified by the result alone, and no new claim about absolute measure,
nonperturbative contour, or all-k result is made.

### Additional independent hostile-review qualification

A q-dependent lightcone rotation changes the spinor split, q^+ and
lightcone axes; the covariant Schwinger kernel integrates off-shell q^-
independently of physical GS external-state constraints. The geometric
trace computation does not identify that continuation with a covariant
off-shell BV cylinder. Different cylinders in a disconnected product
have independently integrated momenta, so their axes cannot all be
aligned in one fixed frame. To infer finite-angle saturated slopes one
must obtain each tensor covariantly, return it to a common spinor chart,
and demonstrate no extra distributional/contact terms; power counting
alone cannot supply that map. For the zero-flux scalar connected top,
the (p^+) factors cancel before Fourier integration, eliminating that
particular angular issue; the choice of off-shell continuation and BV
matching nevertheless remains separate. The Clifford reflection
representation also immediately gives zero odd-m graded trace whenever
2p+d<4. These observations preserve the oscillator theorem, and sharpen
rather than remove the physical matching condition.
