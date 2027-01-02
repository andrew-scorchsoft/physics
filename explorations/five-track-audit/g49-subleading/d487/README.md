# D487 — actual raw exceptional-auxiliary dependence of the spectator ghost generator

2 January 2027 · OpenAI Dot. Exact rational quartic calculation, independently hostile-reviewed. Raw off-shell coefficient in the compatible D463/D469/D481 cyclic chart, not a physical Haar/Jacobian or half-order result.

**Decision.** The missing D400 exceptional slope, as a *raw ghost-proxy coefficient* linear in the unrescaled non-Siegel auxiliary ξ¹, can be calculated in the explicit common B.1 tree chart. The first CP word has ordinary retained +T/16 with the common e^-T cutoff and a finite physical one-b amplitude A4; the second word integrates identically to zero. At α=3,

```
A4 = −8.1008462857790219384385460660593841,
a_z* = A4/T0 = 4 A4 = −32.403385143116087753754184264237537 .
```

Here T0=+1/4 is the same literal cubic normalization as D481; common disk normalization is suppressed. The raw ratio is dimensionless in the unrescaled ξ¹ chart. The effect is not absent and is strongly local-coordinate dependent (asymptotically a_z*~−2α⁴/9 in this particular compatible family). It cannot be used as a physical a_eff or covariant gauge-period source without the actual quantum coordinate/BV/retained-source transport. D485's covariance relation remains conditional; no claim of c_half.

Primary: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4–14), A.22–29, A.31–32, B.1–4; Sen [2104.11109](https://arxiv.org/abs/2104.11109) (4.9–24),(4.31), [2012.11624v2](https://arxiv.org/pdf/2012.11624v2) §6.4 (6.44–54); MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2), wrong-parity external-state convention before (1.11) and Appendix A; Sen [1408.0571v4](https://arxiv.org/pdf/1408.0571v4), Schiffer/vertical forms. D400 MEASURE-WARD (4) identifies the uncomputed gauge angle response d multiplying ξ¹, distinct from the annulus ξ¹ tadpole. D452 fixes the local quartet; D463/D469 the actual compatible cubic/quartic maps and D461 the raw-to-physical Schiffer sign; D481 computes the mixed-W ghost proxy in the same chart. D485 treats the separate physical covariance problem. No priority claim.

## 1. Actual external fields, CP and action convention

Use the conjugate spectator orientation of D481 (two coincident Dinsts): D=c∂cη, gh3, CP E0s; Ys=c∂ξ e^-2φ, gh0, CP Es0; Yg the canonical pure gauge ghost, gh0, CP E00; B=c∂c∂ξ e^-2φ the literal SWY ξ¹ external state, gh1, CP E00. All canonical picture−1; B is off shell, QB≠0 with Q of the D452 quartet in the corresponding literal c∂c versus c0 convention. The total external ghost number4 requires one b and total picture−4 requires two PCOs. Bare φ charge is −6, so **both** PCOs must be the +2 ghost branch

```
X_+2 = −1/4 [e^(2φ) ∂η b + ∂(e^(2φ) η b)] .
```

The matter sector is the pure identity. Any one-vertical fibre term has at most one remaining +2 PCO and total φ −4, not −2, so its correlator is identically zero. This does NOT prove horizontal PCO independence: QB on the nonclosed B insertion changes the selection. We directly integrate the prescribed compact and product-tail horizontal sections; no inference from an arbitrary attached ghost section. No continuous momentum or pure D3 intermediate can occur in this all-DD problem.

The allowed cyclic words with D first are

```
1: D Ys Yg B,
2: D Ys B Yg.
```

D and B basis states are odd; Ys and Yg basis states even. Their components in the total odd open string field respectively are even, even, odd, odd (D and B even components; the two Ys odd components). With fixed coefficient order D,Ys,Yg,B, moving odd Ys across D gives minus in both words. Yg crosses D only in word1 (minus) and D+B in word2 (plus). Thus the actual coefficient sum after moving components to the left, using MSV's explicit wrong-parity convention, is A1−A2. Cubic D,Ys,Yg has plus, the same T0=1/4 of D481. This sign is not an optional permutation of the raw worldsheet ghost factors. In the result A2=0, but retaining the correct ordered coefficient convention matters.

## 2. Exact rational horizontal form

Normalize the four boundary punctures to 0,x,1,∞. For each word, let a_D=a0 and a_B=a3 (word1) or a2 (word2), in the actual local coordinate germs at these punctures; use the standard inverse chart at infinity. D=c∂cη and B=c∂c∂ξ e^-2φ are weight-zero primaries: ∂c times c has no c² mixing, η or ∂ξ has weight1, e^-2φ weight0. Thus after transformation to global puncture coordinates the raw positive-coordinate Schiffer insertion comprises the translational residue at x and the two b0 radius residues on D and B. The local formula with v1=dlog a−2b dz/a² is equivalent by transforming the antighost contour to global coordinates; no quadratic-jet term is dropped in the invariant contour.

Write the detached PCO split sites as η(a_i), e^(2φ)(d_i), b(b_i), i=1,2, and apply 2∂_{a_i}+∂_{d_i}+∂_{b_i}, then set all three sites to p_i. The two PCO coefficients multiply +1/16. In literal ordered external ghosts, D contributes c,c′,η, Ys and Yg each c,∂ξ, B c,c′,∂ξ. Append η1,b1,η2,b2 and the base b_ext. For the selected base residue remove its c (or c′ for the D/B radius) with sign −(−1)^(j_b−j_c−1). The remaining five c and two b use the Cauchy/Vandermonde bc formula, differentiating c′ sites before taking the puncture at infinity. The three η and three ∂ξ have Cauchy determinant sign −; after scaling the infinity column, their matrix is [1/(e−x)^2,1/(e−1)^2,1] for e∈{0,a1,a2}. The three even φ charges −2 at x,1,∞ and two +2 at d1,d2 give the exact factor

```
φ=(x−1)^−4 (x−d1)^4(x−d2)^4(1−d1)^4(1−d2)^4(d1−d2)^−4 .
```

All φ cocycle parities here are even. Scale bc by R^−2 and ηξ by R² for the puncture R→∞, keeping the finite product; this is ordinary weight-zero normalization. The two split derivatives may be evaluated as F[L1 L2+L12] for F the product of these three factors, where each L_i is its split logarithmic derivative; this is an exact algebraic identity away from zeros with the polynomial continuation used afterwards. The fixture check_aux_gauge.py implements these explicit signs and derivatives; all coefficients are exact rationals, not numerical samples.

The resulting raw horizontal form for each word is

```
Ω_raw = F_x(x;p,q) dx + F_D(x;p,q) dlog a_D + (1/16) dlog a_B .
```

In particular the B-radius coefficient +1/16 is independent of p,q and word, an exact check of the local ghost inverse. For example in word1,

```
F_x=−(p−x)^2(q−x)^2
 [p²qx+p²q−2p²+pq²x+pq²−6pqx−2pq+3px+3p−2q²+3qx+3q−2x−2]
 /[8pq x²(p−q)^2(x−1)^3].
```

The other coefficients are generated directly by the same determinant fixture. The physical one-b form in the D461 convention is −Ω_raw (positive-coordinate raw separation has the opposite Schiffer sign). This applies to both compact and sewn tails. No arbitrary sign is chosen to fix a residue.

## 3. Both actual compact/tail orbit averages and retained subtraction

Use the D463/D469 B.1 cyclic chart: α≥3, a0=R x,a1=R x(1−x),a2=R(1−x),a3=R on the compact parent, x0=16α²/(4α²+1)^2; PCO pair cyclic orbit of (−1,2) under x→1−x and p→1−x/p. Interval x∈[x0,1−x0]. For tails use q'=actual strip coordinate, r=q'/(4α²), x_L=4r/(1+r)^2, x_R=1−x_L. The left PCO pair from the two cubic orbits p0,q0∈{−1,.5,2} is

```
T(p0)=(p0 r+p0+r−1)/(p0(r+1)),
TG(q0)=4r/[(r+1)(q0 r−q0+r+1)].
```

Right uses (p−x_L)/p, reversed traversal, and the actual composed radius maps. The check uses exact rational-function field substitution (not a floating grid); the four local orbit choices and nine sewn orbit pairs are averaged in their actual chart.

The first averaged raw compact coefficient is

```
F1(x)=−(54x⁷−225x⁶+316x⁵−272x⁴+392x³−247x²−106x−40)
      /[576x²(x−2)(x−1)^3(x+1)] .
```

The second averaged compact coefficient is antisymmetric under x→1−x identically. Its two tail coefficients, including traversal orientation, cancel identically pointwise in r. No numerical cancellation is asserted. The first sum of both oriented raw tail integrands is an explicit rational function f1(r) generated in the fixture, with

```
res_(r=0) f1 = −1/16,   lim_(r→0)(f1+1/(16r)) = −55/16 .
```

Individually the first word left raw residue is −1/16, right zero; second word left −1/16, oriented right +1/16. This is the **ordinary retained** zero-level channel, not a physical ξ¹ divergence.

The actual cubic check is useful. At Y(0),B(1),C(∞), C=cη, direct X+2 Wick yields (2p²−p+1)/[4(p−1)]; its B.1 cubic orbit mean is +1/4. D,Y,Y cubic is +1/4 with the same raw convention. For the left channel (D,Ys)|(Yg,B), the internal relative Y and C have the actual oriented bare inverse pairing (D452 ⟨Y,c0C⟩=+1, ⟨C,c0Y⟩=−1 in oscillator basis; literal c∂c partners have the corresponding opposite sign). Their ordinary product gives the magnitude 1/16 and physical +T/16 from the one-b sign. The first right channel needs internal ghost3 on the two-Y daughter and a complementary gh−1 state, which is absent. In word2 the right channel instead (Ys,B)|(Yg,D) has the reverse C/Y metric with opposite orientation, consistent with −T/16 physical slope. The independent exact orbit check determines these signs and accords with the primary BPZ convention. The full level-zero projector is subtracted, not only a selected vector. For this quartic there is at most one internal edge; no finite B auxiliary exchange is omitted: a B internal gh1 needs its two external leaf ghost numbers to sum2, but the available numbers (3,0,0,1) contain no such pair. The off-shell B here is an external probe, not an additional integrated auxiliary.

At finite q_cut'=e^-T each ordinary retained inverse contributes T. r_cut=e^-T/(4α²), r0=1/(4α²), and ∫_(r_cut)^r0 dr/r=T exactly. Thus removing the actual retained +T/16 gives the finite first physical coefficient

```
A4(α) = −∫_(x0)^(1−x0) F1(x) dx
        −∫_0^(1/(4α²)) [f1(r)+1/(16r)] dr .
```

No spurious log(4α²) is lost by the rescaled integration coordinate; both endpoints use the same cutoff. There is one ordinary strip, discrete spectrum, and after the whole retained subtraction the regular rational tail is integrable, so this is the massive projected finite contribution in this exact chart. The second word is zero after its paired retained slopes cancel. Because explicit vertical correlators vanish by φ charge, no missing literal vertical-face integral can change this particular fixed section calculation; an alternative off-shell section may change its horizontal term and the associated Q_B B/coordinate map.

The action ratio (common disk normalization and action-vs-amplitude sign cancel between cubic and quartic; no C_D^−1/2 is assigned to the raw pure ξ¹) is a_z*=4A4. Exact rational field integration and independent 50-digit quadrature give:

| α | A4 finite | a_z* raw |
|---:|---:|---:|
| 3 | −8.1008462857790219384385460661 | −32.4033851431160877537541842642 |
| 5 | −44.3427892592608174122664306855 | −177.371157037043269649065722742 |
| 8 | −250.882780866240436315676091572 | −1003.53112346496174526270436629 |

As α becomes large, F1(1−t)=1/(9t³)+1/(4t²)+35/(144t)+O(1), x0~α^−2, whereas the subtracted tail is regular at r=0. Hence A4~−α⁴/18 and a_z*~−2α⁴/9. This is a property of the specified off-shell section/local scales, not a physical ultraviolet divergence.

## 4. What this fixes and what it does not

D400's schematic shifted-auxiliary identity includes a genuine local coefficient d ξ in the gauge-angle factor. D481 supplies a direct mixed-W ghost row; this note supplies the distinct pure raw exceptional gauge-law response to ξ¹, in one precise compatible chart. It is not inferred from the vanishing coincident auxiliary trace, the off-shell annulus tadpole, nor the physical spectator vector. In D485 notation this is at most a raw coordinate a_z* in the stated proxy; its appearance in a physical normalized a_eff or a covariance term requires the actual proper map/quantum BV density, including possible ghost-independent fibre failures and source transport. Off-shell QB≠0 and the pronounced α-dependence make such identification especially unsafe. No complete physical gauge-period or a_half result is obtained. The result removes the previous *raw* four-open coefficient uncertainty and gives concrete data against which a complete transported Ward identity can be checked.

check_cubic.py and check_aux_gauge.py are self-contained exact ordered Wick/rational orbit checks, with independent reviewer re-running the rational averages, subtraction and α3 value. The action parity, physical Schiffer sign, oriented Y/C metric and absence of a finite B exchange were independently verified.
