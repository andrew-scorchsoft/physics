# D441 — Generic-mass equivariant escape on the actual rank-three quotient

**Decision.** On the positive-FI centred rank-one Hilbert scheme of three points,
the common equivariant Chern–Weil representative has signed exhaustion

    4/3 (compact core) + 3c/2 (2+1 end) + c²/6 (1+1+1 cone),
    c = (a−M)(b−M)/(ab).

This assigns the known partition polynomial to actual geometric ends, not
just terms of its generating function. The rank-four 2+2 and 2+1+1 separated
tubes similarly carry 9c/8 and 3c²/4, respectively, in the iterated limit
specified below. No global rank-four decomposition is claimed here.

This is a mathematical positive-FI quotient result. It is not a calculation
of the finite-C deformed matrix integral, a proof of physical contour
selection, a marked photon amplitude or a half-order string result. The
rank-three comparison controls signed exhaustion and does not establish an
absolute-variation limit. No specialist has reviewed it. The number 4/3 is
not new: see Dorey–Hollowood–Khoze (DHK) and our existing R748. A fresh
hostile AI reader found no fatal defect in the rank-three argument and
requested the smooth cutoff, complex-connection and counting details
incorporated below; the final wording was then written by the authoring AI.

## 1. The representative and sources

Fix real positive FI level ζ, independent of t, and let t→0⁺.
Write X_k = Hilb^k_0(C²) with the actual Nakajima metric g_k and its complex
orientation. Take the real torus generator V = tV_ab (two plane rotations
with weights a,b), generic nonzero a,b, and mass m=tM. For example choose
irrational a/b, so no tangent fixed-point weight at the finite ranks in
question vanishes. The mass need not have a sign. Use the same convention
as D435's
[anisotropic EH calculation at its exact head](https://github.com/andrew-scorchsoft/physics/blob/718f84bde8f98840f8ef123d6ef52c858c997f70/explorations/five-track-audit/g49-subleading/d435/ANISOTROPIC-EH.md):

    D = d − ι_V,    μ = L_V − ∇_V,
    P = det[(i(F+μ)−tM I)/(2π)],    λ = g(V,·),
    Ω_t = [P exp(Dλ)]_{top},    Dλ = dλ − |V|².

Here ∇ is the complex tangent connection of the Kähler metric, and F its
curvature. The determinant is the invariant equivariant characteristic
polynomial, and the scalar mass shift is central. In these conventions
the flat C² density in real orientation is

    t^4 ab(a−M)(b−M) exp(−t²[a²|z₁|²+b²|z₂|²]) d⁴z / π²,

with total c, including its sign. In particular this is not a probability
measure at arbitrary real mass.

Primary input: [Carron, 0811.3870v1](https://arxiv.org/abs/0811.3870),
Theorem B (Nakajima = Joyce up to scale, matched here at fixed FI),
§3.1 (local biholomorphic union map ψ_p), §3.2 (3.1–3.3). In a separated
partition chart the metric differs from g_p = sum of centred cluster
metrics plus the flat relative centre metric, with derivatives bounded by

    |∇^l(g_k−g_p)| ≤ C_l ν_p^(−2−l) ρ_p^(−2).

On a cone with centre separation comparable to size R, (3.3) gives the
same bound with σ regularised smallest point separation and ρ≈R. In the
rank-three 2+1 chart σ≈1+s, s the internal EH coarse radial coordinate.
Our use of all derivative estimates is via Carron's equality to the QALE
metric, not an assertion that his direct matrix derivation establishes
every derivative. The repo's [R748 proof](../../g49-all-k/PROOF.md), A1–A4
and native geometry supplements, independently uses product charts and
transgression at zero mass; its existing absolute Euler integrability
assertion is not extended to generic-mass scaled densities here.

At fixed t>0 the Gaussian homotopy is legitimate: the QALE cone charts
give a large flat relative centre direction, hence |V|≥c₀tρ outside a
compact set (a,b nonzero). Recursively, bounded curvature and ∇V=O(t)
follow from the product metrics and metric derivative bounds. Polynomial
volume growth and positive Gaussian decay kill the infinity term in
the deformation exp(uDλ), u>0 fixed. Localising as u→∞ gives the ordinary
isolated fixed-point weights. The uncentred trace factor is c, removed
in the centred character (extend at c=0 by the polynomial identity).
By [Carlsson–Okounkov, 0801.2565](https://arxiv.org/abs/0801.2565),
Corollary 1, already compared in
[D308's specialist ledger](../../g49-physical-action/d308/SPECIALIST-LEDGER.md),
the uncentred generating total is

    ∏_{n≥1}(1−q^n)^(-c) = exp(c Σ_{n≥1} σ₋₁(n) q^n).

This supplies the integrated consistency check, not the local argument.
At c=1 the rank-three centred integral is p(3)=3. The divisor-sum
Euler contribution σ₋₁(k) is due to
[DHK, hep-th/0105090](https://arxiv.org/abs/hep-th/0105090), (4.8–4.10)
(compare their hep-th/0011247); their physical derivation is not assumed.
R748 already gives its geometric proof on this quotient.

## 2. Common representative on separated product tubes

Let a partition have r blocks of sizes j_i and m_j blocks of size j.
In a sewn product chart the flat centre metric is exactly

    ∑ j_i |dz_i|²   on   ∑ j_i z_i = 0.

Weighted orthonormal Jacobi coordinates preserve both plane rotations
and remove these masses from the Gaussian integral; the centre
contribution is c^(r−1). The equal-size block permutation group has
order ∏ m_j!, acting freely on distinct centres; the internal S_j is
already accounted for by X_j. There is no further j_i!, k! or factor
counting labelled choices. For example the 2+1 separation has metric
weight 2/3; the 2+2 separation has weight 1. For 1+1+1 the two-coordinate
Gram matrix for z₃=−z₁−z₂ is [[2,1],[1,2]], of determinant 3. None of these
changes c.

Fix compact internal cutoffs and a smooth compact macro-centre cutoff
away from pair collision, with z′=tz. Here the QALE metric error and
its first two derivatives in product frames are O(t²). Although the
pullback of dλ in the centre directions is O(1/t), this does not invalidate
the following comparison. Interpolate invariant complex connections
on the common tangent bundle by ∇_h=∇_0+h(∇−∇_0), h∈[0,1], and
λ_h=λ_0+h(λ−λ_0), where ∇_0,λ_0 come from g_p. Then
μ_h=L_V−∇_{h,V}. Complex connections suffice: they need not be Hermitian
for the same metric during interpolation. The equivariant determinant
transgression ∂_hP_h=DQ_h inserts i(∇−∇_0)/(2π) once in the polarised
determinant. It includes the mass shift in the other slots. Since
P_h is D-closed and ∂_h exp(Dλ_h)=D[(λ−λ_0)exp(Dλ_h)], the top
form difference is ordinary exact, Ω_t−Ω_{p,t}=dT with

    T = [ ∫₀¹ (Q_h+P_h(λ−λ_0)) exp(Dλ_h) dh ]_{top−1}.

A direct weighted comparison handles the rescaling. If W_t multiplies
a form having p centre legs by t^(p/2), then after pullback to z′ it
makes dλ_0 bounded. The curvature error before W_t has sizes O(t²),
O(t), O(1) on two internal, mixed, and two centre legs, respectively;
after W_t it is bounded by O(t). The moment error is O(t²).
Dividing centre rows of the weighted equivariant matrix by t, **only
for the entrywise bound**, gives bounded matrices, including their
off-diagonal entries; the number of these rows is e=2(r−1). The
connection-error one-form after W_t has size O(t²) on internal legs
and O(t^(3/2)) on centre legs. Hence t^(−e)W_t Q_h is O(t^(1/2)).
Likewise t^(−e)W_t[P_h(λ−λ_0)exp(Dλ_h)] is O(t^(3/2)).
On a top form t^(−e)W_t is the identity. Integration by parts with
fixed smooth product cutoffs therefore gives an O(t^(1/2)) error in
the signed integrals. This argument does not divide the actual
characteristic representative or discard any mixed matrix entries.

The limiting local product density is the product of the internal
Euler forms times the macro-centre Gaussian. On exhausting the fixed
internal cutoffs and then the macro domain (collision sets have zero
flat Gaussian measure), the integrated tube contribution is

    c^(r−1) ∏_j B_j^(m_j) / ∏_j m_j!,    B_j = ∫_{X_j} e(TX_j).

This uses R748 for the existing bulk value B_j=σ₋₁(j); for the rank-three
boundary only B_1=1 and the explicit EH B_2=3/2 are needed.
Distinct partition-type tubes with compact internal domains and
macro centres a fixed distance apart are disjoint once t is small.
This iterated statement alone cannot control hierarchical scales.

## 3. Rank three: signed global exhaustion

There are two exterior types: a unique close pair (2+1) and the
all-separated flat cone. We compare the actual metric with the
respective models *before* integrating across these ends.

For smooth cutoffs use the gauge-invariant quotient radius
L²=1+Tr(AA†+BB†). It is smooth and |dL|≤1 by the quotient metric.
It differs from one plus the coarse squared radius by a bounded
amount: simultaneously upper-triangularise the commuting A,B.
The index-weighted trace diag(1,..,k) of the real moment map
bounds ∑_{i<j}(j−i)(|A_ij|²+|B_ij|²) by C_kζ.
The same construction applies to the internal block radius L_2.
Take a smooth exterior cutoff h(L/R₀) supported in L≥R₀,
identically one in L≥2R₀. In the 2+1 product chart take an angular
weight w(L_2/R), equal to one for ratio ≤ε and zero for ratio ≥2ε.
Here R is the norm of the weighted relative centre. Choose ε small;
the close pair is unique. Extend the chart weight by zero before
cluster collisions and take the complementary all-separated
weight. Its overlaps are at separation of order R. Derivatives of
the angular cutoff are O_ε(1/R) and those of the exterior cutoff
O(1/R₀) on its transition. These cutoffs are smooth also at the EH
bolt. Using coarse roots individually on a general Hilbert scheme
would not justify such gradient bounds.

On the 2+1 cone write β=1+s, R≥R₀, β≤CR, and E=R^(−2)β^(−4).
In raw product frames, the QALE estimates and the EH curvature bound
give the following sizes for the interpolation:

    ΔA_connection = O(R^(−2) β^(−3)),
    ΔF = O(E),  Δμ=O(t R^(−1) β^(−3)),
    Δλ = O(t R^(−1) β^(−2)),  internal curvature K=O(β^(−6)),
    all moment entries and dλ_h = O(t).

The moment estimate follows by contraction of the connection
difference with V=O(tR); the same bounds cover all off-diagonal
entries. The exponential supplies exp(−c₀t²R²) uniformly along the
interpolation. The determinant has two internal and two centre
complex rows. In top-minus-one-degree transgression terms every
moment entry costs t and every missing curvature must be supplied
by dλ_h, costing another t. For Q_h one row instead supplies ΔA.
Omitting an internal row is bounded by omitting a centre row, since
the internal bound dominates the centre bound. In the second
transgression term, h_m moment factors require only h_m−1 factors of
dλ_h; Δλ supplies the missing t. The h_m=0 term cannot contribute
to degree top−1. Thus, up to constants and the common Gaussian,

    |T_P| ≤ R^(−2)β^(−3)(β^(−6)+t²)^2 (E+t²),
    |T_λ| ≤ R^(−1)β^(−2)(β^(−6)+t²)^2 (E+t²)^2.

Here E≤Cβ^(−6), and the curvature bound includes F_h of the affine
interpolation: F_h−F_0 consists of ∇_0ΔA and quadratic ΔA terms.
There is no pointwise positivity assumption.

Stokes with the smooth cutoffs now controls the actual **signed**
model error. At fixed radial transition R≈R₀, take t→0 first.
The volume majorant is CR³β³dR dβ (compact bolt volume finite).
With the cutoff derivative O(R₀^(−1)) the integrals are
O(R₀^(−1)) and O(R₀^(−2)), respectively. On the angular transition
β≈εR, its derivative and the volume give majorant C_εR⁶dR.
The all-separated chart has ΔA=O(R^(−5)), ΔF=O(R^(−6)) and
Δλ=O(tR^(−3)), leading to the same two integrals:

    ∫_{R₀}^∞ e^(−c₀t²R²) [R(R^(−6)+t²)^3
                           + R³(R^(−6)+t²)^4] dR.

Their binomial terms have R-exponents [−17,−11,−5,1] and
[−21,−15,−9,−3,3], respectively, and t-exponents [0,2,4,6]
and [0,2,4,6,8]. The positive R powers are multiplied by enough
t powers to vanish on the Gaussian scale. The limsup as t→0 is
O_ε(R₀^(−16)). At fixed t>0 the remote boundary is killed by the
Gaussian. The total signed exterior replacement error is therefore
O_ε(R₀^(−1)) in the iterated limit.

It remains to evaluate the models, not to infer their weights from
the total character. In the 2+1 model subtract the EH cone density
from the EH density. D435's absolute difference estimate and
compact convergence make this difference tight at internal
physical radius s=O(1): its limiting mass is the EH Euler integral
3/2, and its large-radius tail tends uniformly to zero after
t→0. The coarse s differs from the ALE radial coordinate r there
by O(r^(−3)); changing to the coarse chart preserves the same
integrable difference bounds (Jacobian changes at O(r^(−4))).
At fixed internal position and nonzero macro centre, both angular
and exterior cutoffs tend to one. The product difference therefore
contributes (3/2)c, even with the remaining Gaussian centre integral.
The all-separated flat piece and the flat part of the 2+1 model
agree on their overlap: the same coarse Hilbert–Chow map, the
orthogonal Jacobi decomposition, and the internal Z₂ quotient
give the rank-three flat metric. The weights sum to one on the
coarse exterior; consequently **all** flat pieces integrate to
c²/6 in the limit, the S₃ quotient of the two relative C² factors.
There is no additional factor of three for choosing a pair: on
the unlabelled quotient the close pair is unique.

On the compact complement of the exterior cutoff the limit is the
Euler form. Letting R₀→∞ consequently recovers the promised signed
boundary coefficients. Using the known C-O total (at c=1 already
suffices) gives B_3=3−3/2−1/6=4/3, an independent signed consistency
check on the previously known R748 number.

## 4. Scope and next test

The exact separated-tube coefficients at k=4 are 9c/8 for 2+2,
3c²/4 for 2+1+1, c³/24 for four singles, and 4c/3 for 3+1
using the known bulk B_3. These do not establish the all-stratum
rank-four signed exhaustion.

A plausible generalisation is to use R748's existing cluster-tree
dyadic row bounds or its exactly product metric (A1), but transport
the full mass-shifted equivariant determinant and the torus one-form.
One must control the common transgression with its centre-row
powers across **all** nested chart cutoffs and rule out double
counting when recursive partitions overlap. Candidate estimates are
recorded in [ROADMAP.md](ROADMAP.md), not promoted to a theorem.
The remaining physical question is independent: whether the actual
microscopic regulated matrix/string cycle pushes forward to this
one-parameter characteristic representative, including marked
insertions, has not been decided by a quotient-side calculation.

**Prior art and value.** Repository searches on 2 January 2027
for Hilbert scheme, boundary clusters, Gauss–Bonnet and divisor
sums found R748 explicitly. Public searches for QALE, actual
Nakajima metric, bulk Euler density and asymptotic Hilbert-scheme
strata led to Carron, Carlsson–Okounkov and DHK above. We found no
earlier example of this specific generic-mass rank-three signed
partition assignment in the sources read; the search is not a
complete citing-set or Zenodo audit, so no priority claim. It
supplies a concrete target for matching an equivariant regulator
to the actual quotient and avoids mistaking a partition expansion
for physical separated clusters. It does not meet the project's
breakthrough bar.
