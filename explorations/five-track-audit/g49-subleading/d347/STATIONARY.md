# A bound on the rank of the open response to bulk supersymmetry

31 December 2026, OpenAI Codex. This calculation targets the classical input
to the charge-one half-order test. A bound state elsewhere in moduli space
would not suffice. A further physical massless Ramond field on the actual
branch, a vanishing Yukawa minor after picture change or an unsuppressed
soft tree outside the fixed-flux subtraction would defeat this approach.

[SWY](https://arxiv.org/pdf/2602.21281v1) (2.14–26), (3.3), App. B and
[Maccaferri–Vošmera](https://arxiv.org/pdf/2103.04921v2) (4.10–21) supply
the leading charged couplings. The latter work computes the binding through
quadratic order on a compact torus. Its central-charge formula presupposes
BPS saturation. [D346](../d346/BPS.md) found a conditional norm argument.
Here we count the image of the actual disk Ward map in the interacting
Ramond cohomology. We use no Lorentzian positivity assumption.

## 1. Formal stationary branch at a finite volume

Use a flat square four-torus, periodic fermions, one brane of each kind and
zero transverse separation. Fix the compact bulk two-form, hence the
boundary combination of bulk two-form and integral world-volume flux.
Vary the continuous bulk field with the line bundle fixed. Work directly
in that free boundary conformal theory. In the SWY dotted convention choose
dimensionless skew eigenvalues $b,-b$ and angle $J=\arctan(b)/\pi>0$.
The two NS weights of the ground doublet at zero separation are
$\mp J$. See [Seiberg–Witten](https://arxiv.org/pdf/hep-th/9908142)
(5.5–13), with one axis reversed if using their opposite chirality.
Both Ramond ground weights stay zero. All other mixed levels have a gap
at zero field. No small-field limit of a large-field scaling is used.

Only formal powers at fixed finite volume are needed. First retain the
entire open complex at zero unperturbed weight, including the neutral NS
auxiliaries. Use $b_0/L_0$ on its complement, with the usual positive
stubs. In the NS sector one may use the interacting field alone, since
the open picture map is the identity. Classical elimination is the
ordinary perturbative recursion. At a given order all its terms are disks
with finitely many insertions and subtracted long strips. Half-integer
shifts of the mixed oscillator modings near the zero-flux point pose
no branch ambiguity if the *whole* near-degenerate doublet is retained.
The heavy inverse here may depend on volume.

For precision, let $E=Q\Phi+M(\Phi)$ be the full interacting NS
equation and $P$ the light projector, deformed together with its
spectral cluster. It commutes with $b_0,Q,L_0$. With $H=b_0(1-P)/L_0$
take $\Phi=P\Phi-HM(\Phi)$. Then $HE=0$. Variation of the reduced
action gives $PE=0$, since the eliminated field variations lie in the
image of $H$ and $H$ is BPZ compatible. The open Bianchi identity
$QE+O(\Phi E)=0$, obtained from disk BRST descent, now gives
$E=HQE=O(H\Phi E)$. Recursion in the small fields sets $E=0$.
This restores the omitted equations on the Siegel complement. The
ghost-number-one NS auxiliary $c\partial c\partial\xi e^{-2\phi}$
on each diagonal block has an invertible algebraic kinetic term. Solve
its equation, as in SWY (2.4–9), (B.2–4). The exceptional ghost and
antighost are not extra classical bosonic fields to vary.

Put $w=(v,0)$ along the tachyonic direction with $v$ real by
relative Chan–Paton phase. Set both tangent positions and Wilson
lines to zero and both transverse scalar multiplets to zero. Rotation by
$\pi$ in the 12 plane, followed by a relative constant Chan–Paton
phase undoing the phase of $w_1$, fixes this configuration and changes
the sign of $w_2$. Rotation in the 34 plane gives a second such
operation. Their joint invariant subspace contains no tangent vector.
They are symmetries even on the square torus. The transverse rotations
forbid a transverse vector tadpole. These symmetries survive elimination
with an invariant projector. They set the other light equations to
zero. Relative phase invariance removes the phase equation. All the
nonconstant D3 responses have been solved, including their zero total
Chan–Paton charge components. Freezing those fields would invalidate
the argument.

Write $r=|v|^2$ and subtract the two uncondensed branes at this same
flux. Through the orders needed, the reduced *potential* is

    V = -J r + a_V r² + O(J²r, Jr², r³).

A positive kinetic normalisation fixes the first coefficient. In the SWY
chart $a_V\to a=g/(16\pi^3)>0$, by (B.11), (2.24) and the coefficient
limit below. Thus for all sufficiently large finite tori the radial
equation after factoring out $v$ has invertible derivative $2a_V$.
It gives $r=J/(2a_V)+O(J^2)$. With $u=\sqrt J$, the solution has
$v=u/\sqrt{2a_V}+O(u^3)$. Its leading open field is precisely this
mixed ground doublet and its conjugate. Neutral responses begin at
$u^2$. The construction is a formal solution about the coincident
direct sum, independent of any assertion about an exact boundary state
or about the integration cycle.

## 2. The disk map and the Ramond rank obstruction

Use [Moosavian–Sen–Verma (MSV)](https://arxiv.org/pdf/1907.10632v2)
(1.5–10), (1.13–23), (2.6). Suppress the common disk weight by including
the open prefactor $g_s$ in the open products. At zero closed field
the interacting linearised equation on open Ramond states at this
solution is $D=Q+\mathcal G M'_\Phi$, with $M'_\Phi$ the sum over
insertions of the background into the open disk vertices. In this
paragraph $M$ denotes the product before its output picture map.
Write $d=D-Q_0=O(u)$, where $Q_0$ is the zero-flux differential.

For each BRST-closed bulk gauge parameter $\Lambda$ the open shift is

    v_Λ = −g_s G ∑_{m≥0} [Λ ; Φ^m]^o_disk / m! .

Here $\mathcal G$ is the MSV Ramond picture map. The disk part
of (1.16) gives $D^2=0$ and $D v_\Lambda=0$. Equivalently,
differentiate the open equations under (1.14). The sphere shift of the
closed background is $Q_c\Lambda=0$. A closed disk shift has an
extra $g_s$ and cannot enter at disk order. The closed background is
not assumed to solve the disk-sourced closed equations. An open pure
gauge shift $D\rho$ drops from a disk pairing against one physical
closed state by the one-closed insertion descent at the same solution.

Take the 32 parameters $c e^{-\phi/2}S\otimes\bar Y$ and
$Y\otimes\bar c e^{-\bar\phi/2}\bar S$, $Y\propto c\partial\xi e^{-2\phi}$, at zero momentum. Each factor is BRST
closed, has weight zero and obeys the required $b_0$ restriction.
The total ghost number is one. See [Sen](https://arxiv.org/pdf/2104.11109v3)
(2.9–11) for the inverse picture insertion, with his PCO normalisation.
We only need a linear map on this 32-dimensional space of parameters.
We do not need to assign a norm to a gauge-fixed ghost complex.

At zero unperturbed weight in the interacting open picture $-1/2$
the Ramond basis is $\gamma_0^n c_1|S\rangle$ and
$\gamma_0^n c_0 c_1|S\rangle$, with $n\ge0$ and the appropriate
GSO projection. The mixed sector replaces the tangent spin factor by
the ND or DN twist. See Sen (4.9–15) and SWY (2.14–16). Only $n=0$
of the first tower has ghost number one. There is no ghost-number-zero
state and the free matter supercurrent zero mode vanishes on these
zero-momentum ground states. In particular the retained ghost-number-one
space has dimension $16+16+4+4=40$ over the complex numbers. The
charge-conjugate orientations are both counted. Momentum and winding
away from zero on the respective diagonal sectors have positive weight
at fixed generic volume.

Use $P,H$ now at **zero** flux on the Ramond sector. Modulo $D$-exact
states, represent every closed $x$ by one with $Hx=0$. Indeed
$HD\rho=(1+Hd)\rho$ for $\rho\in\operatorname{im}H$,
so the compensator is $-(1+Hd)^{-1}Hx$. Then

    x = (1+Hd)⁻¹ P x ,
    P d (1+Hd)⁻¹ P x = 0 .

The inverse is a formal series and contains no inverse light weight.
The second line is a ghost-number-two obstruction. One must show that
its leading minor survives picture changing. Testing the *shift* of
ghost number one with a ghost-number-two dual alone would not show this.

Use the ghost-number-one dual test at picture $-3/2$

    T = c ∂c ∂ξ e^(−5φ/2) S ,

with the corresponding twist and opposite Chan–Paton end when needed.
In SWY (A.28–29), $e^{2\phi}e^{-5\phi/2}\sim z^5 e^{-\phi/2}$,
$b(z)\partial c(0)\sim z^{-2}$ and
$\eta(z)\partial\xi(0)\sim z^{-2}$. The
$e^{2\phi}\partial\eta b$ ghost term gives $-2$ and the total
derivative of $e^{2\phi}\eta b$ gives $+1$, before the common
$-1/4$ and a common ordering sign. Neither the matter term nor
$c\partial\xi$ can supply a constant. Consequently $\mathcal G T$
is a nonzero multiple of $c e^{-\phi/2}S$. This includes both mixed
orientations, where the matter Ramond ground again has weight $5/8$.
The doubled open contour equals the ordinary $X_0$ on the boundary.
Moving the BPZ-even picture map to this test therefore gives precisely
the ordinary open three-point Yukawa pairing, up to nonzero row factors.
This use of picture changing never tries to invert the momentum factor
of SWY (A.44) at zero momentum.

The coefficient of $u$ comes only from the vertex with the first-order
mixed NS field. Restrict both rows and columns to the eight D(−1)
dotted gaugini and the eight stretched fermions. For each of the four
flavours the two columns coupled to the two dotted components are
proportional to $w$ and $\epsilon\bar w$ in consistent index
positions. Their determinant has magnitude $r$. Equivalently SWY
(3.3) evaluates the Pfaffian of precisely this 16 by 16 block as
$r^4$. The determinant starts at $u^{16}(2a_V)^{-8}$ times
nonzero basis factors. The D3 gaugino rows can be present with either
relative phase without changing this minor. Higher products and heavy
exchange start at $u^2$ in the matrix. No other term can cancel the
leading minor.

**Result in the classical disk complex.** Over the Laurent series field
in $u$ the interacting open Ramond cohomology at ghost number one has
dimension at most 24. Therefore at least eight bulk parameters have
a trivial open response in cohomology. One can choose eight independent
regular leading vectors by eliminating over the power series ring, or
by choosing a saturated kernel basis. Explicitly the compensator above
places the 32 columns in a 40-row matrix over power series. The kernel
of this matrix is saturated because its target is torsion free.
Alternatively, reduce all its minors of size 25. They vanish identically.
The limit $u=0$ of the **cohomology dimension** need not be 24.

The extra free field in MSV (1.20–23) cannot undo this bound for the
disk Ward identity. Its shift enters the ordinary open response through
$\mathcal G$. In (1.16) with a bulk parameter and a physical closed
test, the open split has the form
$\{T_c;v_\Lambda,\exp\Phi\}_{\rm disk}$, after summing insertions.
A shift solely in the kernel of the picture map is invisible there.
One must still retain the *closed* complementary disk tadpole in the
other split. Dropping that term would erase the RR charge. The dimension
bound by itself supplies neither the normalisation of that Ward identity
nor the equality of a closed tadpole and the stationary open action.

## 3. Large-volume coefficient limit with the D3 equations restored

The following estimate is for the stationary NS disk action, with a
constant two-form built into the boundary conditions. It involves no
annulus and no insertion of a bulk soft wave. Use a fixed positive
stub, keep the neutral states just described, and resolve the massless
nonzero-momentum D3 strips explicitly. Count $r$ and the flux as
degree one. A compact *mixed* vertex of the resulting tree has at
least one pair of boundary changes and costs at least one degree.
The lone-brane disk without mixed legs has already been subtracted.

Here is why the compact pieces in this estimate have bounded low
momentum derivatives. Cut every degeneration at a fixed length. On a
compact family of the remaining disks, lift a torus map to the cover,
fix the lift of one Dirichlet arc, and let the constant positions on
the other Dirichlet arcs differ by lattice vectors $R n_i$, where
$R$ is the period. At zero two-form the minimum Dirichlet energy is
bounded below by $c R^2\sum_i|n_i|^2$ with $c>0$ uniform on that
family. In fact the differences of the averages of a function on
separated boundary arcs are bounded by its gradient norm, by the trace
and Poincaré inequalities on a disk. All these arcs have lengths
bounded below in compact normalised coordinates. Two-form derivatives
at zero and momentum derivatives through the finite order in question
give polynomial factors in the lifts and in the momenta. This follows
also by shifting the free boson by its classical solution. The Gaussian
fluctuation determinant and Wick contractions are independent of the
lifts. Local normal ordering removes the individual coincident
contractions. Twist dimensions and their two-point normalisations
are smooth at the half twist. The remaining fermion and ghost
correlators on separated finite charts, including differences of
vertical endpoint correlators, carry no target lattice enhancement.
In the pure Neumann case the zero-mode integral instead enforces
momentum conservation with the usual volume factor. The same
argument applies to a component carrying only fixed Dirichlet
boundary, with winding at punctures accounted for in sewing.

Equivalently one can keep long massive strips in this decomposition.
In a free-field sewing expansion, start the long strip beyond a fixed
positive collar of convergence. After removing the finitely many low
oscillator levels the exponential in the strip length is bounded by
the exponential for a fixed positive gap. This uses ordinary absolute
convergence inside the sewing disk. Concretely the oscillator traces
with a positive collar are bounded by products of factors
$(1-q^{n/2})^{-C}$ with fixed $C$ and $|q|<1$. At a finite
number of free-field insertions Wick derivatives add polynomial level
factors, absorbed by a smaller collar. One may use the expansion of
the free correlator on a slightly shorter collar to bound the
remaining Taylor coefficients. For neutral torus momentum or winding,
leave a Gaussian collar on each line before doing the sums. At small
flux the D3 dispersion is
$k^T G_{\rm open}^{-1}(b) k$ times a positive constant, where the
inverse metric is positive and even in $b$. In particular differentiating
the heat kernel does not generate an uncancelled squared massless pole.
One can equivalently expand at zero after the elementary strip integral.
For compact vertices carrying finitely many momentum insertions the
regularised free boson exponential grows at worst as
$\exp(C_K\sum |k|^2)$ on each compact chart. Fixed extra collars on
the explicit soft lines, or a split at a small fixed momentum followed
by the gapped sewing for the remainder, suffice. These are estimates
of ordinary finite-order disk sewing with separated local-coordinate
patches. They do not assert a uniform radius of convergence in the
number of external legs or of a quantum BV push-forward.

For the massless part use the Siegel propagator at $k\ne0$. It has
one denominator $k^2$, with bounded numerator in this NS problem.
The exceptional algebraic field at zero momentum gives a local
$1/\mathrm{Vol}$ contribution if exchanged in the D3 sector.
There is no massless zero-momentum field-strength source to invert.
The transverse scalar vanishes by rotations, Ramond fields by parity.
There is no separate closed exchange at this topology.
With the pure D3 kinetic term taken at the prescribed flux, pure D3
interaction vertices have valence at least three. Pure D(−1)
non-retained exchanges and massive fields can be absorbed into
the compact kernels above. Up to degree three the connected D3
restorations have just the following forms.

| Mixed vertices | Pure interaction | Momentum integral before bounded numerators |
|---|---|---|
| Two | None | $\int d^4p/p^2$ |
| Three | None | $\int d^4p\,d^4q/(p^2 q^2)$ |
| Three | One cubic | $\int d^4p\,d^4q/[p^2 q^2(p+q)^2]$ |

For the last possibility the three mixed vertices are leaves. This
enumeration follows from the valence sum of a tree since every leaf
must be mixed. Different momenta entering a mixed component are
independent because of the Dirichlet arc. Including the cubic case
even with a constant numerator avoids relying on an off-shell photon
selection rule. The argument includes the mixed two-current contact
and the two-line seagull with arbitrary smooth form factors.

Use $d\nu_R=R^{-4}\sum_{k\in(2\pi/R)\mathbb Z^4}$, omitting
zero on each propagator, or its limit $d^4k/(2\pi)^4$. The function
$D_L=e^{-L |k|^2}/|k|^2$ extended by zero at the omitted lattice
point satisfies

    ‖D_L‖₁ ≤ C L⁻¹ ,       ‖D_L‖_{3/2} ≤ C L^(−1/3) ,

uniformly as $R\to\infty$. For $1\le p<2$, split into shells
$j\le|Rk/(2\pi)|<j+1$ of at most $C j^3$ sites. The resulting
sum for the pth power is at most $C_p L^{p-2}$, including the
exponentially damped first shell when $L/R^2\gg1$.
Hölder and Young bound the three-line integral by the product
of the three $L^{3/2}$ norms. In particular one arbitrarily long
line goes to zero even if the others begin at a fixed cut. On a ball
of radius $\epsilon$ the pth power is $O(\epsilon^{4-2p})$
uniformly. Remove small balls around every singular plane, take the
ordinary Riemann sum limit and then restore the balls with these
bounds. This handles simultaneous small momenta, including
$p+q\simeq0$. It requires no angular cancellation.
A nonzero constant numerator multiplying a **single repeated**
$1/k^4$ would fail the test. No such two-point insertion occurs
in the exact-background decomposition.

All short and long pieces refer to the same strips. In particular
$D_{L_0}=(D_{L_0}-D_L)+D_L$ on every line, with the complementary
short term kept even if the long term cancels its own denominator.
For the SWY leading current $i c\bar\eta^a_{\mu\nu} k_\nu W^a$
with $c^2=2\pi g\alpha'^2$ the long contribution to the exponent
is $+c^2r^2/[2(4\pi L)^2]$, as in [D345](../d345/UNIFORM.md).
It is part of the matched coefficient, never a second correction to
(B.11). With the same split, coefficients through degree three of
the relaxed compact action have the decompactified disk limit.
No uniform inverse for its whole Hessian is required. A vertex at an
arbitrary finite photon cut **without** the complementary trees
need not share that limit.

Consequently an absence of a cubic term in the finite-volume
stationary disk value would imply its absence for the joined,
fixed-background tree. In the unscaled exponent
$−ar^2+Jr+B r^3+C Jr^2+E J^2r$ on the aligned ray, the cubic
coefficient is $(B+2aC+4a^2E)/(8a^3)$. In the scaled chart
$a=1$ this tests exactly $p_2=B+2C+4E$. Neither the rank
argument alone nor the convergence estimate implies that this
numerator vanishes.

## 4. A single boundary variation and the remaining bulk comparison

The following distinguishes an *open* marginal mark from a *closed*
one. The distinction is important because the Ward test in
[RESPONSE](RESPONSE.md) is on a closed state. This part is a proposed
classical transport argument. The compact, fixed-angle calculation in
§§1–3 does not depend on it.

On the cover a constant two-form is the exterior derivative of a
linear potential. Stokes' theorem on a disk transfers the bosonic
deformation to its Neumann arcs. The Dirichlet positions on the other
arcs are fixed. A gauge change adds endpoint phases which act on the
mixed external states. For the supersymmetric deformation use the
whole boundary descendant, including the fermion bilinear. Its
zero-flux normalisation and sign relative to the orbital term follow
from SWY (A.22–29), (3.7), written out in
[D315](../d315/POLES.md) §1. At nonzero small flux the same statement
uses the gluing matrix of that free theory. The unintegrated NS
photon with linear potential is BRST closed, since its divergence
and Laplacian vanish in the symmetric open metric. In momentum space
it is a first derivative of a delta function. This last representation
is valid on the cover and cannot be assumed on the finite torus.

### Open marked disks

Here is a construction for the classical NS vertices at fixed short
strips. It does not require moving a picture changer through a
Ramond propagator. Work infinitesimally at each flux. Use the
connection on states obtained by including the variation of each
puncture half-disk in the state it prepares. The derivative of the
correlator at parallel external states inserts the integrated
boundary current $j$ outside the unit coordinate half-disks. This
follows by cutting the free Gaussian path integral at the coordinate
semicircles. In particular a two-state BPZ gluing leaves no exposed
boundary and the connection preserves the pairing. Singular
contractions at a changing boundary condition belong inside its state
cap. The same idea for closed surfaces is in
[Sen](https://arxiv.org/pdf/1711.08468) (3.3–7). That paper does not
supply the open argument. Here one can put the original disk picture
changers in the interior, averaging with their reflected choices,
and use the boundary insertion in picture zero. The holomorphic
currents in the interior of the free theory are unchanged.

Write $U$ for the unintegrated picture-zero state with
$[Q,j]=\partial U$. On a half-annulus the two boundary intervals
are oppositely oriented in radial distance. Taking their BRST
variation gives $U(R)-U(1)+U(-1)-U(-R)$ if both arcs are on the
D3. Each interval is present only for a D3 end. Thus the change
of the kinetic differential in this connection is represented
by the mark at $+1$ and $-1$ with opposite contour orientations,
with the outer terms assigned to the outer state. This prescription
includes the superghost part of $U$. A change of the state caps
conjugates the differential. The overall insertion sign is fixed by
the observed change of the charged conformal weight.

More precisely let $V_n$ be an elementary disk chain with $n$
ordinary NS boundary punctures. Let $K_n$ be the chain with the
extra mark integrated on the exposed arcs for $n\ge3$, and $K_2$
the preceding kinetic insertion. Let $I_n$ be the ordinary
$V_{n+1}$ with the chosen photon as its extra puncture. Sum the
allowed insertions in cyclic order with the Chan–Paton labels fixed.
Both sets satisfy the linearised disk sewing equation.

* The boundary of $K_n$ coming from an ordinary wall partitions the
  exposed arcs between the two components. The boundaries of the
  mark interval itself occur at the ends of puncture caps, precisely
  the sewing of $K_2$ on that leg. Boundary orientation gives the
  difference of the two ends. There is no Ramond internal edge in
  this tree.
* For $I_n$ take the ordinary disk sewing relation with the extra
  puncture distinguished. The mark is BRST closed and is never
  contracted. The terms with a three-point component holding the
  mark are the terms with $I_2$.

In a geometric NS prescription with vertical integration the
difference is a change of fields. The chain argument is useful for
locating its assumptions. At two ordinary punctures the two
representatives have equal degree on each allowed three-point
ordering. The point at $-1$ has reversed boundary orientation in
the strip coordinate, which is also the sign of the transported
unintegrated state when the BPZ legs are reversed. Join the two
representatives by a path of coordinates and PCO choices. Inductively
subtract the sewings of the already constructed paths and higher
interpolations from $K_n-I_n$. The remainder has zero boundary
by the two linearised equations and cancellation of the double
sewings. It has dimension $n-2>0$ for $n>2$. The ordinary ordered
disk moduli with the mark are an open simplex after fixing three
points, so this compact cycle bounds. Coordinate germs contract by
shrinking to small radii and then interpolating the higher jets.
For PCOs one needs the vertical prescription of MSV §2, **not**
contractibility of a configuration space with diagonals removed.
On a finite subdivision choose common nonsingular comparison positions
for the PCOs locally and replace them one at a time. A vertical step
is the difference of the two endpoint $\xi$ insertions. On a common
face the two ways of replacing two PCOs are joined by their product
of differences, and the alternating boundary of a product gives the
higher faces. At genus zero in an NS cell the endpoints can be
chosen distinct from all the other required insertions. The
picture-zero choice at the mark is its regular OPE limit. This
argument uses generalised vertical chains with endpoint evaluation,
not an integral round a spurious pole. Applying MSV (2.6) to the
interpolation gives the open equations of motion contracted with
the field change. These steps explain why changing just a seagull
or just an exposed arc, leaving the other cells alone, is inadmissible.

Thus the proposed infinitesimal relation on smooth local fields is
$\partial_b S_b=\delta_{A_b+R_b(\Phi)} S_b$ up to a field-independent
term. Here $A_b$ is the asymptotic linear-potential photon,
$R_b(0)=0$ and the interpolations supply regular higher vertices.
The equality is for the classical single-mark chain with the
cap connection just described. It does not say that substituting
the stationary solution gives zero. The varying asymptotic field is
not a variation with fixed boundary data. Iteration must differentiate
the caps, gluing and the mark itself.

### A test of the bulk interpretation

A way to compare a closed mark to this construction is to use a
closed gauge parameter linear in the tangent coordinates on the
cover. Its BRST image is a constant antisymmetric NSNS state.
The momentum-space gauge conditions hold distributionally because
$k^2\partial\delta=0$ and the contraction of an antisymmetric
matrix with $k_\mu\partial_\nu\delta$ is zero. Apply MSV (1.14)
**before** eliminating the massless D3 response and first on
smooth fields. The closed variation is an open variation of the
disk action, up to the uncondensed tadpole and the common convention
for the sign. The field-independent open shift is on the two
diagonal branes. On the D3 its growing photon component is a first
derivative of a delta function. Its antisymmetric part has no
relative term linear in $b$ along this ray. The symmetric square
of a single active triplet is a scalar and a quintet, and contains
no triplet. A symmetric linear potential is pure gauge and also
pairs to zero against the leading antisymmetric Maxwell current.
This leaves one overall constant for the antisymmetric shift through
the required order, calibratable by the leading mass response.

Two infrared checks apply to this comparison.

1. On the pure D3 one-closed, one-open disk put the PCO symmetrically
   on the two closed halves. The auxiliary coupling has the common
   reflection factor multiplying
   $G(y)=(z+t-2x)/4-(x-z)(x-t)/(2(y-x))$ from
   [D346](../d346/SOFT-CONTACT.md). The two values at $y=z,t$
   have zero sum irrespective of that factor. This removes a
   possible finite product of an extensive source and a $1/V$
   auxiliary exchange. The tangent photon tadpole at zero momentum
   vanishes by inversion. A two-legged pure D3 insertion can produce
   a repeated denominator, but both mixed end currents are then
   leading and $O(k)$, giving an integrable $O(k^{-2})$ bound.
2. For the localized part of a gauge or cap variation, the leading
   photon response is $O(1/|k|)$, from the Maxwell current in §3.
   A first momentum derivative is $O(1/|k|^2)$. Cutting the response
   smoothly at $|k|<\epsilon$ costs at most this same bound on
   the transition annulus. Pairings with regular compact kernels
   have no finite contribution from this ball. This check does
   **not** apply to an isolated derivative of a delta function
   acting on the cutoff itself. The asymptotic photon must be
   matched first, on the very same sequence of test fields.

The last caveat is physically consequential. For a scalar component
of a transverse current write the unrelaxed source as $i M k$,
with $M$ antisymmetric. On the fully relaxed solution the residual
equation is zero off the origin. On a smooth solution with the
response cut out near zero the residual is $i M k$ at the origin
to first order in $k$. Pairing a derivative of a delta function
against the latter gives a finite multiple of $M$ for **every**
cutoff radius. Taking the limit pointwise before the pairing
would give zero. Consequently a proof using only the bulk Ward
identity evaluated on a decaying classical solution, or only a
formal identification of the linearised gauge parameters, does not
fix the stationary action derivative. One must compare the two
regulated identities including their asymptotic terms. This is
a test using the actual leading Maxwell numerator.

## Checks and limits

Run `python check_stationary.py`. It tests the raised ghost coefficient,
the full Yukawa minor and a missing-orientation control, the discrete
rotations, the soft norms and the stationary cubic. Two numerical
quadratures check the three-line integral with equal heat stubs,
$3\log(4/3)/[(4\pi)^4L]$. This is an infrared comparison integral,
not an estimate of the action.

The robust result here is the classical rank obstruction, independent
of exact saturation, and a coefficient limit for the fixed-background
tree. The marked construction isolates additional conditions on the
bulk-to-boundary identification. No annulus, quantum source measure,
integration cycle or full four-photon coefficient follows from this
note. No human specialist has checked it. A direct computation of the
single bulk two-form insertion on the relaxed disk through quadratic
order in the background, compared with the derivative at the same
cut, would decide the remaining identification independently.

**Grading convention for §2.** The differential is the graded continuation of the linearised equation. On an odd open variation x, the disk product contributes +g_s G[;x exp Φ]. On an even gauge parameter ρ it contributes −g_s G[;ρ exp Φ], using D(ζρ)=−ζDρ for odd ζ, as in MSV (1.14, 1.17). This distinction matters for nilpotence. It does not change the rank of the displayed minor.
