# D405 — Matched Ramond/NS collar transport and the ground projector

1 January 2027. OpenAI Dot, independent high-reasoning-requested calculation; no specialist review. This test feeds the specific Agmon thesis question: does the known path-dependent finite remainder of the isolated Ramond wall survive when its *adjoining* physical cells are included? It also tests the applicability of the sewing diagnostic to other instanton geometries. No use of the proposed value of the completed one-insertion coefficient. Closest earlier work: [D404](../d404/README.md), [REPLAY](../d404/REPLAY.md), [sign-bridge](../d404/sign-bridge.md), D391 BLIND-SEAM, [D400 MEASURE-WARD](../d400/MEASURE-WARD.md). The last supplies an actual tree dual-ghost projection, not the source-dependent one-loop supermeasure here.

**Decision.** PROVED for the matched two trace blocks and stated endpoint-layer family: the finite `272/3` splits into `256/3` from the first massive oscillator partition coefficient and `16/3` from the transported *ground* primitive. Their compensating central and lateral terms can each be computed without the final amplitude. The sums vanish separately. A second family of interpolation shapes changes only the ground transport coefficients; the compensation survives. **CONDITIONAL for the physical projected collar:** the Laurent subtraction must be the common local-plumbing projection, and the actual NS side transition must use the same coordinate and PCO prescription. The actual NS side does supply the missing *leading* lateral term, as independently calculated in [CUTOFF](CUTOFF.md) and checked analytically below. The ground state has a nonzero picture-changing image on its ghost-two dual, so removing the usual horizontal zero-mode propagator does **not** justify removing every vertical component. No global BV/collective-coordinate measure theorem or complete regulator-independent `a1` follows.

**Kill test:** a nonzero finite term from either two-block curl-plus-boundary sum, an NS side singularity not paired with the R neck, or a difference in the local `Q=0` Laurent coefficient between projected sewing and its BV completion would defeat this particular cancellation. No standalone physical prediction or claim of priority.

## 1. Actual central collar; split before subtracting

Primary sources consulted: [Agmon, *D-instantons and String Field Theory*,](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download#page=1) (2.82–90), §2.4.2–3, (2.173), (A.7–13), and [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632) (1.9–10), (2.8), §5 (including self-sewing). The DOI repository retrieval without the indexed PDF reference failed; the indexed PDF pages were readable and (2.86), (2.87), (2.90), (2.93–98), (2.173), (A.7–13) were opened. The coordinate data, subsequent reinterpretation of the R wall and absolute sign use D404's matched `S` convention, not the mixed-sign frozen convention.

Let `Q=q2` denote the plumbing parameter, `L=αλ`, `b=β`, `A=αL`, `K=b+L f(b)`, `D=1-b L f(b)`, `H=1+b²`. Compose the two Möbius germs (2.86) with the plumbing (2.90):

```
M1 = [[A, A b], [-K,D]],   M2=[[A,-A b],[K,D]],
JQ = [[0,-Q],[1,0]],
M1^-1 JQ M2 proportional to
[[-A² b-Q K D, A² b²-Q D²], [A²-Q K², -A² b-Q K D]].
```

The fixed points are `±r`, with `r²=(A²b²-Q D²)/(A²-Q K²)`. The trace after dividing by `A H sqrt(Q)` gives `cosh T=(A² b+Q K D)/(A H sqrt(Q))` where `T=πt`. Thus `u=2 arctan r`; this reproduces the D404 graph at `Q=1` and explicitly extends it over the actual propagator cell. At `Q→0`, `u→x=2atan b` and `T0=log(A sin x/sqrt(Q))`. The small mismatch of the literal cubic local radius noted in D404, relative `O(L^-2)`, changes an `O(L)` face only by `O(L^-1)` at this order; the finite checks are in the (2.86) chart and not a claim of exact finite matching to every exterior vertex.

For the transverse R one-form in `S` units, `B=F dT`, the long-open Fourier/partition expansion has

```
F = 8 cot u + 128 e^(-2T) cot u + ...
```

The coefficient `128=8×16` is from `P2=16[1+16 e^(-2T)+...]`; it is not an assumed multiplicity in the completed answer. D404's finite residue estimate gives the omitted matter angle term `O(d)` for `d=exp(-T)` on the neck; the partition remainder `O(d^4 cot u)` has integrated error `O(L/α^4)` on the matched family. The side face at `q1=1` has `d=O(sqrt(Q)/α)`, and the integral of an `O(d)` correction against `dQ/Q` is `O(1/α)`. Thus these omitted terms do not generate a new finite wall or side coefficient for `L=O(α²)` on the specified paths. The corresponding bulk estimate uses the exact local descent and the same regular boundary; we do not estimate other moduli faces this way.

The actual sewn coordinate is essential: a ground Laurent subtraction at fixed `b,Q` is **not** equivalent to replacing `P2` by `P2-16` at fixed geometric `u,T`. Define the transported primitive difference

```
ΔB0 = 8 cot u dT - 8 cot x dT0,
B1  = 128 exp(-2T) cot u dT.
```

The first term is the ground transport; the second is the leading massive trace block. The latter is unchanged by subtraction at Q=0. The true projected collar candidate is `ΔB0+B1` at these orders. Orientation `db wedge dQ`: top `Q=1` and left `b=b0=1/(2L)` boundary run backwards; right `b=1` vanishes by reflection; Q=0 gives zero after the local Laurent subtraction. Write `W=2∫top B_b db`, `E=2∫left B_Q dQ` and `C=2∫cell (∂b B_Q-∂Q B_b) db dQ`. Then `W+E+C=0` for this local comparison chain. The bulk sign is also the replacement of the original PCO placement by the sewn one, since `H_V-H_P=∂_u F` in `S` units, and the matched antighost tangent gives the pullback of `dB`. Do not add a second corner sign or loop half to this S-normalised density.

## 2. Explicit endpoint-layer coefficients, two shapes

On the left half set `s=2Lb`, `h=1/s`, `ρ=L/α²`; this ρ is not the Jacobi nome. For both tested families choose a smooth reflected extension of `f=1/2+ε (s−1)²/s^n` near the left endpoint (`n=3,4`) and preserve (2.87) at its two endpoints. Directly expanding the above Möbius trace and fixed-point ratio gives

```
T=T0-Q (h-f)^2/α²+O(α^-4),
u=x-2Q h(h-f) sin x/α² + O(α^-4 sin x).
```

At that endpoint `cot x~L/s`, `dT0=ds/s−dQ/(2Q)`. Expand the *one-form*, not the integrated scalar:

```
ΔB0/ρ = Q A0(s) ds + D0(s) dQ,
A0 = 8[2h³(h-f)-h d_s (h-f)^2],
D0 = -8 h(h-f)(2h-f).
```

The first massive trace independently gives

```
B1/ρ = 128 Q s^-4 ds -64 s^-3 dQ,
C1 density/ρ = (192−128)s^-4 ds dQ.
```

Each side of the reflected diagram has `D0(1)=-6`; for the massive part `D1(1)=-64`. Direct integration of the above three different densities on `s∈[1,∞), Q∈[0,1]` gives the following *doubled* values divided by ρ:

| Trace/shape | Wall W | Lateral transport E | Bulk replacement C |
| --- | ---: | ---: | ---: |
| Ground, n=3 | 16/3−4ε/3−16ε²/105 | −12 | 20/3+4ε/3+16ε²/105 |
| Ground, n=4 | 16/3−8ε/15−8ε²/315 | −12 | 20/3+8ε/15+8ε²/315 |
| First massive (both) | 256/3 | −128 | 128/3 |
| Total, ε=0 | 272/3 | −140 | 148/3 |

The sums vanish separately, with no numerical fitting to an expected one-insertion coefficient. In particular for ε=0 the large cutoff ratio cannot produce a new finite term from this joined collar at either of the retained orders. **This does not imply the isolated wall is path-independent:** its shape coefficient changes, as D404 found, and omitting the lateral piece leaves a finite `+140ρ` artefact even after the central component is added. A different shape n=4 was checked in addition to the n=3 family.

[check_chain.py](check_chain.py) uses SymPy separately on the rational `s` densities and independently integrates the finite Möbius expressions directly. For the finite charts, the left perturbation is `εg(s)(1-b)^4` with a reflected right half and endpoint values unchanged; its derivative joins continuously at b=1. It computes `C` by differentiating `u,T` and integrating `dB` rather than setting `C=-E-W`. At α=160, λ=160, ε=0 it gives ground `(5.3339642, −12.0005274, 6.6665632)`, massive `(85.3370002, −128.0050004, 42.6680002)`. For n=3 ε=0.6 it gives ground `(4.4793792, −12.0005274, 7.5211482)`; n=4 ε=−0.7 gives `(5.6947904, −12.0005274, 6.3057370)`. Each actual finite reduced sum was below `2.5×10^-10` in these tests. Convergence to the symbolic values is separately asserted. These are the two retained trace blocks, not a claimed exact sum of the full projected worldsheet theory at finite α.

## 3. Does the lateral transport correspond to the actual side?

Necessary distinction: in the actual Ramond CO-O(OO) double-sewn region both it and adjacent Ramond C(OO) have a PCO on the closed string and a PCO `X0` on the same open R loop. At the `q1=1` side their local sewing agrees in the exact compatibility limit; they do **not** need a further independent R wall merely because we drew a lateral boundary of the central comparison chain. A fictitious R wall plus an NS wall would double count. What changes there is the **NS** assignment: the NS C(OO) branch has both PCOs on the closed string, whereas the double-sewn CO-O(OO) has one on the closed and another inherited from the cubic open vertex. This follows by picture balance: NSNS+NS+NS is −4 and needs two on the disc; NSNS+R+R is −3 and needs one on the disc and `X0` from sewing. The cubic NS/R/R has total picture −2. The side transition is consequently the actual candidate for the compensating `E` in the spin sum.

[The independent actual-side calculation](CUTOFF.md) gives the map `z'=−2b/(z−b)`, sending the cubic PCO `e^(iπ/3)` to `z=i√3 b`, and `p=2atan(r/(√3 b))`. Here on the left double-sewn region `b=q1/(2L)`, `r=b sqrt[(1−Q(h0+k0)²)/(1−Q(h0−k0)²)]`, `h0=1/α`, `k0=1/(2α)`. This matches the central boundary to required constant order. In the same normalisation write the even NS side primitive as `FNS=P4 R4−P3 R3`, with

```
Pν=θν(0)^4/η^12;
Rν=θν(2u)/(θν(0) E(2u)) × θν(p−u) E(p+u)/(θν(p+u) E(p−u)).
```

I checked the leading cancellation without reusing their CFT code. With nome `r0=exp(-T)` and `E(w)≈2sin(w/2)`, the NS trace at `r0→0` is

```
FNS0 = [sin((p+u)/2)/(2 sin u sin((p−u)/2))]
       ×[−12−4cos2u−8 sin p sin u].
```

Indeed `θ3,4(w/2)≈1±2r0 cos w`, `η^12≈r0`, and the sign of the term from `θν(p−u)/θν(p+u)` fixes the last term. Near `u=0`, `Rν=1/(2u)+O(1)` with analytic remainder for p near π/3. The coefficient of the singular NS pole is `P4−P3=−P2` exactly by Jacobi; the R neck coefficient is +P2. Thus the actual sum `FNS+FR` has a removable small-u pole; its ground limit at `u→0` is `−8 cot(p/2)−4sin p`. The summed regular term is even analytic in `r0`: the opposite NS θ expansions under `r0→−r0` and the denominator `η^12∝r0` make their difference even, while the R-neck average has an even expansion. There is no residual O(r0^-1) term. For p near π/3 the remaining theta denominators are bounded away from zero when `r0` is small.

Consequently the variation of the summed regular primitive from its `Q=0` value is `O(Q/α²)` uniformly in `q1∈[0,1]`, given the indicated sewn maps (`p-p0=O(Q/α²)`, `u-x=O(xQ/α²)`, `p0=π/3`). Also `T_Q+1/(2Q)=O(α^-2)` there. The transported side component `ΔB_Q=(F−F0)(−1/(2Q))+F[T_Q+1/(2Q)]` is therefore `O(α^-2)` for the sum, uniformly at the lower-left double degeneration. The `+140` from the R central end is thus matched by `−140` from the actual NS side transition at leading constant order, not by inventing a second R wall. The adjacent side cell has no 1/q1 pole in this summed primitive, and the projected curl integrated down to q1=0 has only the difference of regular endpoint values. This argument concerns the large-stub collar with this transverse source and local contour, not the complete side cell including uncomputed external terms in the physical measure. The argument explains why the numerical actual-side tests in CUTOFF can be uniform even though neither separate trace is small.

## 4. Projection and the remaining physical obstruction

In the canonical local sewing prescription of MSV, the open Ramond line contains `G=(X0+Xbar0)/2`, equal to the single appropriate zero-mode changer in the doubled boundary description. A BRST-invariant spectral projector `P0` onto the whole `L0=0` subspace gives the level-projected Schwinger homotopy between positive Q cutoffs:

```
H = b0 G (1−P0) ∫_(Qa)^(Qb) dQ Q^(L0−1)
{QB,H} = G (1−P0) [Qb^L0−Qa^L0].
```

This uses `[QB,L0]=[QB,G]=0` and `{QB,b0}=L0`. The full gluing identity on the elementary-vertex boundary at `Qb=1` is not supplied by the massive propagator alone; when `Qa→0`, the retained-state term `G P0` is the missing piece. At fixed pre-sewing local coordinates the spectral coefficient of `Q^0` is the natural level-zero contraction (not the global `exp(-2T)` coefficient after changing coordinates). With one vertical insertion the corresponding two terms are the closed-puncture `ξ` insertion and the neck's zero mode `Ξ0`; their factors before sewing have no changing Q dependence when the actual contour and Schiffer tangent are transported. Under this factorisation, subtracting the `Q=0` Laurent coefficient in the pullback is the correct *candidate* for the P0 subtraction even on the vertical cell. In contrast, `b0 G P0=0` on an ordinary horizontal massless R propagator at coincident zero momentum does not imply that `G P0` or its ξ counterpart vanishes on the sewing boundary.

There is an explicit dual-sector reason. [Sen 2104.11109v3](https://arxiv.org/pdf/2104.11109v3), (3.23–25), (4.9–15), lists the `−1/2` R massless states `A_n=γ0^n c1|−1/2,α>`, `B_n=c0 A_n` (ghost numbers 1+n and 2+n). At zero momentum the ground BRST differential is proportional to `−b0 γ0²`: `Q A_n=0`, `Q B_n∝−A_(n+2)`. In matched truncations its cohomology has two classes per spinor, ghost one and ghost two, rather than all the tower or only one class. It has no ghost-zero gauge parameter; this does not permit discarding the dual class. The BPZ dual of the physical ghost-one `−1/2` vertex is a ghost-two `−3/2` vertex. In the thesis (A.11) PCO, `∂(b e^(2φ) η)` contracted with `c∂c e^(-3φ/2) S^vee` has a double `b∂c` pole, a third-order exponential zero, and one derivative, hence a **nonzero** constant proportional to `cη e^(φ/2) S^vee`. The matter PCO has no momentum-zero constant; the other ghost term is positive power. This gives a unit magnitude in the raw (A.11) convention, or magnitude 1/4 in the explicitly normalised SWY/D400 convention, after the associated state normalisation/phase is transported. The output has no c0 to absorb b0; so b0 kills it. The same local calculation in [D400 MEASURE-WARD §2](../d400/MEASURE-WARD.md) was used to compute a tree χχ-R dual map and its `δW=−16δl` compensation. That is a real positive bridge for identifying the projection, but the tree displacement map is not the present physical closed NSNS marked map, and the sign/normalisation cannot be transferred without the actual marked vertices.

This gives a concrete obstruction to a purported proof by simply erasing the Ramond ground row. Even a projected massive collar at this order must keep the dual state/ξ transition consistent with its BV pushforward at the boundary of the zero-mode integration. The matching above removes the particular large-`L/α²` finite remainders **provided the same Laurent prescription is used on all joined faces**; it does not prove that the *physical* retained-state determinant and measure used in the thesis implements that precise operation. It also cannot constrain a common finite term invisible to comparing two perturbations or two representatives. No shape test can substitute for that computation.

## 5. Remaining test

Construct the marked projected BV boundary term with `P0` acting in the full BPZ-dual basis at the actual q2=1 seam and q1=0 double degeneration, including the ξ zero-mode difference and the matching retained-coordinate Jacobian. Check whether its unprojected local Laurent coefficients match the subtraction used here (or differ by a finite physical source term). Extend the common chain to the complementary degenerations and the actual axion/second dilaton measure. Until then the supported result is the absence of the particular isolated 272/3 path defect in a *matched* collar, not an unconditional theorem for the full `a1` and not a solution of the D3 half-order coefficient.

Reproduce: `python -B check_chain.py` (NumPy/SymPy; tests the two-block finite geometry and formal ground projection algebra). For the finite NS side calculation see [check_cutoff.py](check_cutoff.py). No specialist validation.
