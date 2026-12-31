# D365 cold audit — scalar cubic/Maxwell external sews

This review derives the relevant signs independently in the conventions supplied by the two agents. Results are checks of leading massless EFT and local source dependence. They do not prove the full hard source is such a local function.

## Cubic scalar merge

Use Euclidean kinetic terms 1/2[(∂φ)^2 + exp(2bφ)(∂a)^2], b=√2κ10. Linear T=(a+iφ)/√2, B=(a−iφ)/√2. Then
    L3 = −ib/(2√2)(T−B)(∂T+∂B)^2,
    <TB>=1/K².
For two incoming on-shell T momenta q1,q2 and incoming −K at the third leg, K=q1+q2, q1·q2=K²/2 and q_i·(−K)=−K²/2. Differentiating L3 gives
    S3(TTT)=−ib K²/(2√2),
    S3(TTB)=−3ib K²/(2√2).
The latter contracts the undifferentiated T with either incoming external T and also the undifferentiated −B term. The latter is required for the factor three.

Since τ=x+bya+iy exp(−bφ), the linear old-coordinate sources are J_T=√2 by f_barτ, J_B=√2 by f_τ. Restricting to B=0,
    δτ=−ib²y T²/4+O(T³),
    δbarτ=√2 by T+ib²y T²/4+O(T³).
Thus the direct second derivative is
    2b²y² f_barbar + ib²y (f_bar − f_τ)/2.
The connected action sewing has minus relative sign, giving
    −S3(TTT) J_B/K² − S3(TTB) J_T/K²
    = ib²y f_τ/2 + 3ib²y f_bar/2.
The sum is
    2 b²y² f_barbar + 2ib²y f_bar = −2b² B1 B0 f.
This is the same-chirality normal-coordinate Hessian independently calibrated by Green–Wen (1904.13394) disk coordinate. For f=q=e^(2πiτ), the direct term is +πb²y q and the sewn term −πb²y q; their sum is zero. Furthermore TT scalar stress times graviton is zero since G(T,T)=0 in the complexified tangent metric. One cannot set K=0 before the canceled propagator is identified.

This checks the bulk two-derivative scalar field redefinition and that leading scalar source contribution. For a localized D3 insertion the bulk merge enforces the ten-momentum K at the cubic vertex; the brane source may carry its transverse momenta. If that source has regular K dependence beyond f, the above is its limiting value only. Additional propagator poles and other hard contact terms are not excluded.

## Maxwell same-leg sews, generic projected momenta

Use Lorentz signature, f(p,e)=p∧e, *f(k,e)=σ i f(k,e) for k²=0, k·e=0, σ=±1. Let q=εu,a=εv be the projected soft momenta, p=k+εu, l=k+ε(u+v), and V(l) any regular Ward transverse hard current l·V(l)=0. Require the generic nonzero k·u,k·v,k·(u+v) so that leading denominators are simple. No requirement that the projected momenta be null; they can be timelike from ten-dimensional null external states.

With normal-coordinate T, the Maxwell kinetic and topological source factors relative to the background are Z=1+ibT/√2−b²T²/2 and Θ=bT/√2+ib²T²/2. Using the conventions of the external-leg derivation, the labeled one- and two-insertion currents are
    E_T(p,l,e)=−b/(√2 l²)[*f(p,e)−i f(p,e)] l,
    E_TT(p,l,e)=−b²/l²[f(p,e)+i *f(p,e)] l.
These are transverse to l by antisymmetry. For the first emission from physical k,
    E_1 = r e + c k + O(ε), r=ib(σ−1)/(2√2).
Indeed F(k,e)p=k(e·p)−e(k·p), p²=2ε k·u+O(ε²); the k piece is finite and its coefficient need not be computed. Contraction with V(p) removes it in the first soft limit. For σ=+1 the entire first current vanishes exactly.

**The second emission needs care:** E_1 is transverse to p, but its limiting gauge piece cannot just be dropped within an off-shell numerator. Retain exact transversality and use p·V(l)=−ε v·V(l), E_1·l=εE_1·v. Then
    V(l)·f(p,E_1) l
      = (V·p)(E_1·l) − (V·E_1)(p·l)
      = −r ε(2k·u+k·v) V(k)·e +O(ε²).
Also *f(p,E_1) p=0 identically and *f(k,r e+c k)=r σ i f(k,e), a consequence of the exact wedge. Hence
    V(l)·*f(p,E_1) l
      = −r σ i ε k·v V(k)·e +O(ε²).
Dividing the difference by l²=2ε k·(u+v)+O(ε²), the ordered second emission for σ=−1 equals r²=−b²/2; for σ=+1 it is zero. Interchange u,v gives the other order. The direct quadratic current tends to b²(1−σ)/2, exactly canceling the two sequential orders. This derivation uses no explicit sampled momentum directions, and includes the off-shell parity-even pieces that would be lost by replacing E_1 by a physical on-shell state prematurely.

For distinct legs the Taylor factors are (1+r_- T)^2 for the two negative-helicity legs; positive helicities have r=0. A fixed-background canonical hard neutral 2+/2− amplitude f, expressed in the old unnormalized fields, has Z² f because four external field strengths each give √Z. Therefore the product Z²(1+r_-T)^2 has no T or T² coefficient: r_-=−ib/√2. The surviving coefficient is just the canonical Hessian under the stated local hard-amplitude identification. This confirms the modest but useful cancellation for generic rays and the leading Maxwell coupling. Exceptional rays where a shrinking pole has a higher order need a separate analytic continuation; equality of the analytic generic hard coefficient does not establish behavior on every singular ray.

## Source/normalization caveat

Green–Wen 1904.13394 verifies the scalar coordinate expansion; the DBI quadratic Maxwell and C0 F∧F terms define the Maxwell convention with one choice of duality orientation (reversing orientation relabels both helicities). The relative normal-coordinate Z,Θ follow from δbarτ=√2 b y T+ib²y T² and δτ=0. This audit is algebraic; the interaction and propagator signs are those of the common Euclidean scalar/Lorentz Maxwell sewing conventions. The independent exact script tests the Taylor normalization, canceled scalar sew and general Maxwell soft leading ratios by symbolic contractions. No independent specialist or full quantum calculation; no statement that these sews exhaust the finite D(-1)/D3 hard kernel.

Relevant source checks: https://arxiv.org/pdf/1904.13394 (moduli chart), https://arxiv.org/pdf/2403.12142 (tree simultaneous double scalar soft theorem and gauge geometry; its CP-odd case not included in detailed proof), https://arxiv.org/pdf/1503.02077 (D3 interactions).
