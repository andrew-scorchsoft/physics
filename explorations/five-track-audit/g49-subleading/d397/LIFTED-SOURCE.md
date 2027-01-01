# Separated mixed disk with two lifted fermions and two stretched NS modes

**Status:** exact projected BCFT matter/superghost calculation and matched
pole-subtraction identity, NOT a full physical source identification,
quantum measure calculation or determination of the half-order correction.

## Actual vertices and projection

Use the vertices of [SWY v1](https://arxiv.org/pdf/2602.21281v1),
(2.11–17), (A.28), (A.36–44), retaining normal displacement
h=α'k²/4=χ². The two mixed NS external insertions are
e^(-φ) Δ S^(dotted α) exp(ikX) and its oppositely oriented partner
with -k. The DD insertions are lifted Ramond modes
e^(-φ/2) S_(dotted α) Θ^A. Their leading coupling to the mixed
Ramond sector is the actual Yukawa in SWY (2.20–26); see also
[Billò et al.](https://arxiv.org/pdf/hep-th/0211250), (2.27),
(3.22–23). SWY (2.11–12) defines leading geometric fermionic modes
by boundary supersymmetry currents but qualifies their identification
with off-shell variables beyond leading order.

Take both DD fermions with the same dotted highest weight
d=(1,-1)/2 in the two tangent bosonized fermions, and both mixed NS
weights -d. In the three normal bosonized fermions take, for instance,
(-1,-1,-1)/2, (-1,1,1)/2 for the two same-chirality spin fields.
Their sum is -e_3, neutralized by the normal fermion exp(iH_3)
in the matter supercurrent. This selects the (3,6) in
∧²(2,4)=(3,6)⊕(1,10). One normal vector insertion couples only
to the 6; the symmetric dotted triplet is selected by the mixed
bosons. At zero tangent momenta this is a representative of the
linear-displacement W·λχλ structure. Scalar polarization and CP
orientation signs are fixed by factorization into the two cubic
vertices, not by an independent absolute cocycle normalization here.

## Separated correlator

Write y,z for the BCC endpoints, u,v for DD fermions and p for PCO.
The total bare φ charge is -3. Only the e^φ G_m term of SWY (A.28)
contributes; other PCO terms have wrong φ charge. Normal charge
conservation selects the normal ψ∂X term rather than the tangent
supercurrent. The exponent from spin and superghost fields is
s_i·s_j - q_i q_j. Add -1/2 for the BCC twist pair (SWY A.36–42)
and -2h for the displaced exponential pair. Then:

| Pair | Spin plus superghost | With twist/displacement |
|---|---:|---:|
| DD–DD | 0 | 0 |
| DD–BCC | -1 | -1 |
| BCC–BCC | -1/2 | -1-2h |
| PCO–DD | 0 | 0 |
| PCO–BCC | +1 | +1 |

The conjugate normal boson in the supercurrent contracts with the
endpoint exponentials as Cχ[1/(p-y) - 1/(p-z)]. It multiplies
(p-y)(p-z), leaving Cχ(y-z), with **no remaining separated
PCO-position dependence**. Thus the matter/superghost correlator
in this component is exactly

    Cχ (y-z)^(-2h) ∏_(t=u,v) 1/[(t-y)(t-z)].

Fix three c insertions at y,z,u. Their correlator removes the u
denominators and leaves the one-form proportional to

    Cχ (y-z)^(1-2h) dv/[(v-y)(v-z)].

In the frame y=0,z=∞,u=1,v=x, after endpoint normalization,
the form is Cχ dx/x. The other ordered chamber x>1 maps to
0<x<1 by x→1/x, its signed orientation fixed by the residue.
The DD–DD collision is regular. The absence of any regular
x-dependent numerator at linear displacement follows directly
from the spin, twist, ghost and exponential contractions, not
from a trial effective tensor.

At the mixed Ramond degeneration the residue is the sewn pair
of leading λμw vertices. SWY A.42/A.44 give the mixed spin field
and the picture-raising momentum factor sqrt(α') k/4=χ/2 in
their normalization. The retained propagation supplies 1/h.
With both orders and the Grassmann signs of the cubic action,
the signed coefficient of the pole is the corresponding component
of W=Y^T G^(-1)Y. We calibrate to this residue, not an arbitrary
relative orientation sign. If the residue vanishes for a
polarization, the displayed separated component vanishes too.

## Finite coefficient and the collar

The mixed states are off shell at nonzero h. In a regular disk
section their radii multiply the result by P(x)^h, with
P(x)=ax(1+O(x^ν)), a>0, ν>0 near the mixed R degeneration.
The remaining local-coordinate factors have no h-weight from
the pure-DD on-shell fermions. Assume the log-ratio is integrable
against dx/x at the other end (bounded or at most logarithmic).

    I_P(h) = ∫_0^1 dx P(x)^h/x = a^h/h + O(h).

Indeed subtract the first term under the integral and write
P/(ax)=exp(b); the difference is
a^h ∫_0^1 dx x^(h-1)[exp(hb)-1]=O(h). Hence in the explicit
**full extrapolated ground-pole subtraction section**, the
remainder has no term linear in χ. Its first possible term is
O(χh), giving ℓ=0 for this projected direct mixed disk in that
section. Subtracting 1/h rather than a^h/h produces an artificial
constant log(a) even in the trivial section.

For a finite division between sewn and elementary regions at
proper length L, subtract a^h exp(-Lh)/h. The remaining constant
is L, wholly from the same retained pole. Accordingly

    B_short = (1-exp(-Lh))W + O(h²W),
    Y_L = exp(-Lh/2)Y,
    W_L = exp(-Lh)W.

At this order the sum is independent of L. With c the fractional
h-correction to each Yukawa and ℓ the direct disk in D396, this
particular collar piece obeys c=-L/2, ℓ=L, hence 8c+4ℓ=0.
This is a physical separated disk origin for the pole-generated
subset of the cancellation, not a determination of full c
in the actual finite cubic section or all local source contact
terms. See D349 STRIP for the earlier abstract matched-stub identity.

The ξ-difference between separated PCO locations has the wrong
bare φ charge in this component without further ghost insertions.
This observation and separated PCO-position independence are not
a global proof about all vertical faces or exceptional states in
the BV cell construction. Off-shell BRST variations, transported
local-coordinate source and exceptional-state treatment must be
assessed in a common physical section.

## Pure-DD geometric source

An isolated pure-DD disk at a translated D(-1) boundary, with
a geometric lifted fermion inserted by the corresponding
zero-momentum supercurrent, changes under constant normal
translation only by overall plane-wave phases of any closed
insertions. There is no relative separation observable on that
disk: constant shift does not rescale the boundary spin-current
normalization. SWY (2.11–12), and
[Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) (3.12–16),
distinguish geometric supersymmetry modes from the eight modes
broken by both branes. The translation argument concerns the
isolated tree disk, not an interacting lifted coordinate's
displacement-dependent quantum Jacobian.

## Remaining target

This excludes a separated, regular linear-χ contribution from the
projected λλw wbar matter disk after full matched retained-pole
subtraction, without assuming the proposed physical half-order
vanishes. It does not establish the absolute physical geometric-to-SFT
lifted source map. It does not calculate the primitive higher-order
μwλ Yukawa, λλχχ annulus, exceptional/vertical sewing terms, or
simultaneous even/odd measure transport. Those are separate pieces
of the D396 trace. Nor does it calculate a full physical worldsheet
amplitude from lower-order pointlike cubic rules.

The accompanying check_lifted_source.py enumerates the charge-neutral
spin configurations, checks every pair exponent, tests the finite
PCO cancellation symbolically, and checks the subtraction with
nonconstant positive local-coordinate factors at high precision.
