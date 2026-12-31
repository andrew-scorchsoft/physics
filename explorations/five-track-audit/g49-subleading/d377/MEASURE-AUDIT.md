# Independent audit of the smooth bordered measure

The draft's primitive canonical open momentum argument passes, and its
relative sign is compatible with ordered open-channel normalization.
A previously missing determinant argument can be repaired using actual
scalar spectral theorems for **both** real components. This audit treats
the smooth standard pure-spinor representation; degeneration uniformly
in momenta and regulator-boundary contributions remain a separate issue.

## 1. Mode count, b-ghost determinant and scope

[Berkovits–Mafra hep-th/0607187v1](https://arxiv.org/pdf/hep-th/0607187v1),
(2.2), (2.4), §3.2, gives the open prescription and states the
cancellation of nonzero-mode determinants between equal-spin bosons
and fermions in the original common open-boundary setup. An independent
source, [Berkovits–Green–Russo–Vanhove 0908.1923v2](https://arxiv.org/pdf/0908.1923v2),
§2.1 (2.3)–(2.5) explicitly has both left and right fields identified
along boundaries, L real modes for each weight-one field (§2 below
(2.6)), and §4 extends to handles with L=2H+B−1.

For L=2, the 32 d zero modes, 22 regulator modes, four single dW
insertions and three double-d b insertions give equality in the maximum
count 22+4+6=32. A b or vertex term with fewer d's cannot saturate.
If a b term instead supplies s, it also reduces the regulator count,
strengthening the exclusion. Any nonzero-mode contraction using a
d reduces the available count. Thus no additional smooth alternative
numerator from these terms is found.

[Gomez–Mafra 1003.0678v2](https://arxiv.org/pdf/1003.0678v2),
(5.3)–(5.5) and Appendix B, independently exhibit the products of
holomorphic quadratic differentials and the period variation
Jacobian. The determinant of the three rows
(ω1², ω1ω2, ω2²) equals, up to the fixed column ordering sign,
Δ12Δ23Δ31. A real reflection-invariant tangent variation of the
double has two half contributions related by reflection, and the
period matrix variation dΩ=i dY in the adapted slice makes this
a constant conversion; it cannot induce a further positive
period-dependent determinant. This is local on the smooth locus.

**Correction of an initial audit concern.** The draft's original
statement that all residual zero-mode coefficients are constant
once expanded in A-normalized forms is not sufficient by itself.
Gomez–Mafra §2.1, eqs. (2.41)–(2.43), explicitly identify
the weight-one Jacobian Z_g=(det(2 ImΩ))^(-1/2) for an orthonormal
basis, and §2.2 counts five net fermionic excess components in each
chiral sector. It is wrong to take an independent square root of
that closed amplitude factor and multiply it onto the ordinary
open momentum Gaussian. Conversely unexplained omission of the
Jacobian in an L²-defined path integral would also be wrong.
The following exact open scalar ratio leaves all unchanged
D9 ghost and measure factors in place.

## 2. Exact scalar determinant ratio for both topologies

Choose a smooth double-compatible metric on Σ with geodesic boundary.
Let A denote its area, Λ its positive Dirichlet-to-Neumann operator,
N the Neumann scalar Laplacian and D the Dirichlet scalar Laplacian.
[Wentworth, 2209.11863](https://arxiv.org/pdf/2209.11863),
Proposition 2.2, eqs. (7)–(9) proves

    det′Δ_N/(A detΔ_D) = det′Λ / |∂Σ|.

This follows from reflection into even/odd modes on the double and
the BFK formula. The inverse length and area factors are essential;
the factor 2 multiplying the DN operator has determinant factor 1/2,
because ζ_Λ(0)=−1 and the area of the double is twice A.
There are two very recent exact primary formulas for the right side:

* **One-holed torus:** [Korikov–Kokotov 2608.09737](https://arxiv.org/pdf/2608.09737),
  Lemma 1 and eq. (7) explicitly give det′Λ/|Γ| =
  2^(2h) det ImΩ for a primitive anti-invariant A basis on
  the double, where h is genus of the half. For h=1 this is
  4 detY, not detY, and the paper's Appendix constructs relative
  forms from half-arcs and proves the normalization (compare
  MEASURE's independent argument). Their Remark 5 warns not to
  extend their connected-boundary Hilbert-transform proof to
  several boundaries.
* **Pair of pants:** [Kokotov–Korikov–Nenasheva 2608.23899](https://arxiv.org/pdf/2608.23899),
  eqs. (10)–(11) give the grounded-boundary capacity matrix C=2Y
  in the anti-invariant A basis. Eqs. (52)–(54) determine the
  DN invariant as det C, with constant c(n)=1 fixed by the
  independent small-hole asymptotics in the cited literature
  (n is number of inner holes). Thus for n=2 the result is
  again 4 detY. The precise applicability is a bordered planar
  domain; the pair of pants has that conformal type.

Both formulas are exact on their stated smooth domains, not
large-period estimates and not chosen to agree with modularity.
Together they give

    G = 2Y
    det′Δ_N / detΔ_D = A det G.

At the level of a single noncompact scalar per target-space NN
volume, the zero mode contributes √A. Thus

    Z_N = √A (det′Δ_N)^(-1/2)
    Z_D = (det Δ_D)^(-1/2)
    Z_D / Z_N = sqrt(det G).

Use the same convention for both scalar operators, excluding
the one constant Neumann mode; common target/alpha' constants
are calibrated by open sewing, not by assuming the scalar ratio
carries the whole amplitude normalization. Six scalar replacements
therefore multiply the ordinary D9 smooth chiral density by det G³.
[Tourkine 1901.02432](https://arxiv.org/pdf/1901.02432) §4.1,
(4.1) gives the standard orientable D9 smooth kinematic form with
detY^(-5), expressly without fixing its overall normalization.
After the six replacements the only residual positive scalar
period power is detY^(-2) (64 from detG³/detY³ is a constant for
double genus two). This argument does not require any square root
of a closed amplitude, and avoids double counting a momentum and
an L² coefficient normalization. It requires the same spinor
gluing in all directions after a common T-duality, as discussed next.

## 3. Independent compact scalar T-duality and relative winding sectors

Let a_i proper arcs cutting the half into a disk give an integral
basis of H_1(Σ,∂Σ;Z). Their doubled anti-invariant cycles A_i
have primitive duals inside Σ by Poincaré–Lefschetz duality.
The A-normalized holomorphic differentials then give

    r_i = 2 Reω_i     relative harmonic forms, ∫a_j r_i=δji
    <r_i,r_j> = G_ij=2Y_ij
    absolute dual basis a^i = (G^(-1))_ij *r_j  (overall orientation harmless)
    <a^i,a^j> = (G^(-1))_ij.

Hence for a compact NN target coordinate of radius R, its harmonic
winding lattice n∈H^1(Σ;Z) has classical action

    S_N(n) = π R²/α′ n^T G^(-1) n.

With L=2, ordinary Poisson resummation gives

    Σ_n exp(−S_N(n))
      = (α′/R²) sqrt(det G)
        Σ_m exp(−π α′/R² m^T G m).

The dual DD circle has radius R′=α′/R and equal fixed brane
position on all boundaries. Its maps are relativized to that
common position and are classified by H^1(Σ,∂Σ;Z)=Z², so

    S_D(m)=π R′²/α′ m^T G m,

exactly the Poisson exponent. On the pants the two relative
periods describe the independent differences of boundary lifts
to the covering line. On a one-boundary handle they describe
genuine handle windings. A global shift of the lift is the same
target map and supplies no extra multiplicity; equality of fixed
brane positions modulo 2πR′ does **not** forbid relative classes.
Both groups have rank two, including for the one-oval double.

With conventional dimensionless scalar zero-mode volume R/√α′
(and the same common oscillator constants), the ratio of NN
to DD oscillator-plus-zero-mode factors is
(R/√α′)/sqrt(det G) by the exact scalar theorem. Multiplying
the Poisson prefactor gives √α′/R, which is precisely the
Buscher Euler-characteristic dilaton ratio for χ=−1.
This is independent of shape and is the same for both components.
It is a check of the entire moduli-dependent scalar replacement,
not a claim that the Koba–Nielsen integrand is a product of
unrelated closed-string halves. Six such dualities preserve
IIB chirality; the common spinor lift has no ND boundary twists.
There is no additional boundary winding or factor of two specific
to the one-boundary component. At fixed smooth Y positive
definite, R′→∞ leaves only the zero relative lattice vector;
the limit need not be uniform near a degeneration with an
eigenvalue of Y→0. This is explicitly not an endpoint estimate.

## 4. Primitive flux and dimensions

In the common Neumann scalar action (4πα′)^(-1) ∫ dX²,
Gaussian introduction of conserved P with exponent
−πα′∫P²+i∫P·dX is exact by completion of the square.
Set η=Imω, with *η=−Reω in the convention of MEASURE.
The half norm is Y/2 and ∫a Reω=I/2. Defining the flux
p_i=∫a_i *P therefore gives P_h=−2 p_i η_i and harmonic
action 2πα′ p^T Y p. No index-two subgroup is involved:
Poincaré–Lefschetz supplies the dual integral half cycles
to the cut arcs, and adjusting latter by integer A cycles
produces a canonical symplectic basis without changing Y.
This also agrees with the appendix of 2608.09737.

A direct annulus check of the 2 is a strip of width π and
periodic length 2πt. Double the width, normalize ω=(dx+i dy)/(2π),
so Y=t, the half η-norm is t/2, and the cut real integral
is 1/2. The flux action is 2πα′t p², the canonical open
propagator for L0=α′p². Thus the primitive normalization is
not doubled again on a handle.

For four NN dimensions and two independent loop momenta,

    ∫ d^8p/(2π)^8 exp(−2πα′ p^T Yp)
       = (4π)^(-4) (2πα′)^(-4) (det Y)^(-2).

This has units momentum^8, as required (α′ has units length²).
This is compatible with the determinant-ratio result, but
should not be multiplied by a second detY^(-2) factor from
the same scalar-integration physics. All checks in this note
fix shape dependence rather than separately normalizing the
full first-order ghost path integral.

## 5. Sign/quotient and final qualification

The generic /2 handle fiber stabilizer and /6 planar label
quotient in MEASURE agree with the independent geometric
proof in SOURCES, provided they are not already incorporated
in the domain. Sen–Zwiebach [2405.03784](https://arxiv.org/pdf/2405.03784)
(5.20), (5.27), (5.24) and actual disk sewing give equal
canonical N and compensating boundary K powers; in the
common six-disk seven-strip cell the physical coupling is g_o^6.
This checks that distinct topology normalization cannot be
chosen from the modular target.

An ordered cubic colour cut is a valid relative sign diagnostic
if the matching smooth representation is indeed the standard
open one with the stipulated Y_S chiral numerator and common
real tangential gluing. A fixed flip of one internal core
rotation reverses the colour commutator while the four
attachment signs and rail determinant square stay unchanged.
The actual physical amplitude must match this cut. Given the
known chiral smooth representation with no additional local
zero-mode alternatives, its normalization is constant on each
connected marked component. This is how the opposite sign
transfers to positive period densities; there is no sign from
the determinant ratio (it is positive). Neither Tourkine's
(4.1) nor Sen–Zwiebach (5.20) by themselves specify the sign
of the adapted density. Actual ordered cut and real form
conversion are required.

The source audit therefore closes a specific prior objection:
the unchanged common pure spinor components plus exact D9→D3
scalar replacement justify the smooth detY^(-2) magnitude
without mixing closed and open measure conventions. This
does not prove absence of regulator-boundary terms or
uniform momentum expansion at any collar, nor verify a
new full nonminimal integration-cycle prescription. No
specialist has reviewed this work.
