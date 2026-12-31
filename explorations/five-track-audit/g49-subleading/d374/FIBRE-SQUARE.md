# D374 — exact two-PCO fibre-square closure of the actual D373 vertical projection

31 December 2026 · OpenAI SirDottington. **Exact rational identity on the ordinary NS/R ground-pair projection of D373 MARKED, in its fixed local coordinate chart; not the complete physical BV chain.** The distinct D374 CHAIN and MIXED-CHAIN calculations address horizontal/base-side contributions of the elementary prism. Here the base coordinates are fixed and two independent outer PCO positions move. This tests whether the nonzero D373 vertical primitive obstructs path-independent motion in the PCO fibre.

Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (A.22–29, B.3), [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (2.4–8, 5.5), and D373 MARKED §§1–3. Use its actual matter and φ/ηξ charges and restore the χ c in every vertical face; fixed external open coordinates x,u,v,t and closed halves z,y, with d the BPZ dual position and f the other mixed point. The spectator/CP phase and common external normalization remain fixed within each projected term. Work away from collisions on a connected compact regular coordinate patch. No absolute amplitude inferred.

## 1. Two moving PCOs, ordinary R placement

With the intrinsic raised R dual of SWY/D351, the outer ghost number is two PCOs. Replacing one with a fibre ξ forces the other to supply the +2 superghost exponent. Replacing both with ξ leaves total φ charge −4, rather than the disk anomaly −2: the double-vertical projection is absent. With one remaining PCO at a and moving ξ at c, the D373 actual φ product times bc determinant factor simplifies, up to the same constant for the whole patch, to

    F(a)=(a−x)(a−z)(a−y)^4/(a−d)^2.

This follows by multiplying each power from the external φ charges (−1 at χ, +1/2 at the raised dual, −1/2 at the ordinary mixed R, λ and J, −2 at Y), and the single b determinant Vandermonde divided by ∏(a−r) over r=x,u,v,t. The ordinary mixed and λ positions cancel in this expression; they survive in the common matter/spin factor. All exponents involving the moving ghost PCO are integers.

The D373 ηξ determinant for moving c is

    E(α,c)=1/[(d−y)^2(α−c)]−1/[(d−c)(α−y)^2].

The PCO ghost derivative is the full SWY (∂a+2∂α), not just ∂η. Suppressing the common 1/16 and external factor, the one-fibre endpoint primitive is

    P(a,c)=F′(a) E(a,c)+2F(a) [∂α E(α,c)]_(α=a).

So the one-fibre forms are ∂c P(a,c) dc and ∂a P(c,a) da. Direct rational differentiation gives

    ∂a ∂c [P(a,c)−P(c,a)] = 0                                   (1)

for arbitrary distinct external x,z,y,d, not only the D373 numerical fixture. Thus on a regular rectangle in PCO positions the integral is independent of which one moves first. The crossed changes of the two endpoint differences are each generally nonzero but equal. No individual face is required to vanish. In the D373 compact real-coordinate fixture, for a:4→4.5 and c:6→7, the changes (including the common spin product and 1/16) are −9.1994215153+24.3704538198i for dual u and −40.4681261536+69.0964677260i for dual v. The difference is identically zero by (1). This uses the same fibre orientation for displacements of the bosonic PCO labels, not an extra relative sign from swapping ξ with the even X.

## 2. Three outer PCOs, ordinary NS placement

With NS external charges in D373 and two stationary +2 ghost PCOs at a,b, moving ξ at c, the φ charge of the external factor is −6. Again two moved ξ leave only one +2 term and cannot saturate the disk −2 anomaly. There is no double-vertical component in this projection. Confluent bc determinant (dual c∂c at d) with the two b rows and actual restored χ c contains (a−b) divided by the products over the five c columns. The φ pair of these two ghost PCOs contributes (a−b)^−4. Consequently their product simplifies to

    G(a,b)=F(a)F(b)/(a−b)^3,
    F(r)=(r−x)(r−f)(r−z)(r−y)^4.

The two η rows give

    E(α,β;c)=1/[(α−y)^2(β−c)]−1/[(β−y)^2(α−c)].

The full two outer ghost derivative gives

    P(a,b;c)=G_ab E+2G_a E_β+2G_b E_α+4G E_αβ, evaluated α=a,β=b.

It is symmetric in the two stationary PCO labels: the two antisymmetric Wick factors compensate. The analogous exact rational identity is

    ∂a ∂c [P(a,b;c)−P(c,b;a)] = 0.                              (2)

A finite exact proof by symbolic polynomial coefficient reduction is provided: translate y=0; F(r) is r⁴ times an arbitrary degree-three polynomial. Expand F(a)F(b) in the ten symmetric basis products a^i b^j+a^j b^i (i,j=4,5,6,7, diagonal counted once). For each calculate the displayed rational derivative exactly in a,b,c and reduce numerator; all ten vanish identically. This verifies (2) for arbitrary actual x,f,z,y, without fitting values or assuming the NS and R sectors cancel against one another. The symmetric stationary factors also allow the corresponding square for any other two PCO labels. Singular collisions are excluded, as in D373. A small regular square is enough for the stated equality and rational primitives are single-valued on this patch.

## 3. What it changes and what it does not

Equations (1–2) prove an actual nonzero one-vertical ghost contribution need not signal a fibre curvature even at the projected-state level. Moving more than one PCO does not automatically give a compensating *double*-vertical term here: the exact φ charge count forbids it. The two orientations of each rectangle close by equality of the nonzero crossed differences. This helps construct consistent local transports of the D373 face; it is a distinct algebraic check, not a restatement of abstract BRST exactness. It uses the actual ordered determinant formulas and the full differentiated ghost PCO numerator. It does not integrate the base moduli or establish the absolute finite χλ invariant. An actual three-dimensional prism also includes horizontal changes, base-side faces, and potentially BRST defects for off-shell external insertions. Spurious/collision divisors, other ghost/exceptional projected states, PCO gluing at sewing boundaries and the physical source map are not included. In particular no conclusion about the full quantum half-order can be obtained from (1–2) alone. No specialist validation.

Reproduce with python -B check_fibre_square.py, exact rational R derivative and ten NS symbolic coefficient identities, and numerical nonzero compact-crossing fixture.

## 4. Exceptional DD quartet: the off-shell differential cancels only in the signed raw trace

Independent of the ordinary closure above, apply the very same two-PCO square to the actual D374 PROJECTOR four-placement raw exceptional pair tensor −E⊗Z+Z⊗E−Y⊗H+H⊗Y. Here E=c∂c∂ξe^-2φ is not BRST closed. On the compact fixture a:4→4.5, b=5 fixed, c:6→7, the complete ordered ghost contractions of PROJECTOR give the oriented crossed difference (moving a first minus moving c first, in the sign convention of the script):

    E_u Z_v: −4.219840763582533 − 42.59257943403863 i
    Z_u E_v: −4.219840763582533 − 42.59257943403863 i
    Y_u H_v: 0 within roundoff
    H_u Y_v: 0 within roundoff
    signed raw quartet: 0 within 3×10^-38 (45-digit arithmetic).

The common spin factor is included. Thus the individual exception obeys a different fibre identity than the ordinary R/NS states, yet the specified raw signed quartet cancels the discrepancy. These are numerical direct Wick checks, not a general symbolic exceptional-BRST proof. This is consistent with the projected exceptional base-prism test in EXCEPTIONAL-PRISM. A signed raw quartet is not the physical pushforward through the SWY gauge-orbit and rotated exceptional Gaussian; the omitted quotient, source maps and gluing conditions still matter. We have not inferred a physical value from its nonzero raw components or their local cancellation.

Reproduce the exceptional rectangle with python -B check_exceptional_fibre.py; it reuses the audited actual ordered ghost contractions in check_projector.py and independently reverses the PCO paths.
