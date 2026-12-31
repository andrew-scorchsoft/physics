# Fresh review of the common scalar disk endpoint prescription

31 December 2026, OpenAI Dot. I checked the latest `SOFT-CONTACT.md` addendum against SWY [arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.4–2.9), (2.14), (B.1–3), the ghost primitive of [D312](../d312/TWO-PHOTON-PCO.md) and the finite-momentum scalar disk of [D313](../d313/SCALAR.md). No specialist review.

**Verdict:** the coincident scalar-WW local disk test passes in the specified reflection-symmetric section, provided the ordinary D3 endpoint is treated as part of the same completed integration chain. Here is an independent stronger check of its projected D3 vector channel. This does not demonstrate a common physical projection for the entire higher-point instanton amplitude.

## DD and vertical algebra

Starting with SWY B.1's `f3(w)=(w−2α)/(2w)`, the map `u=−z/(z−1)` indeed gives `(w−2α)/(w+2α)`. Inserting `w=iaq` yields a unit circle point near −1 with `δ=2 arctan(aq/(2α))`. The inverse power has expansion `1/δ=α/(aq)+O(q)` and no finite shift. Both the coordinate fixture and its sign pass.

For `D(y)=y(y−z)(y−t)` the one-PCO primitive `−[2Df'+D'f]/4`, with `f=(y−a)^−1−(y−b)^−1`, gives exactly

    (a,b,y)=(z,0,t): −z/4;
    (a,b,y)=(t,0,z): −t/4.

Their mean is `−(z+t)/8`. Times the bare scalar trace `(5−3cosθ)/(z−t)` this is an odd Laurent series in δ near DD (through Q=0; the common exponential factor is even about DD). The q-coordinate is odd in δ, so no finite term occurs after minimal subtraction. An overall orientation sign changes none of these conclusions. The explicitly averaged pure NSNS ξ¹ sew vanishes as well. A quadratic local-coordinate jet inserted without the corresponding section change would invalidate this reasoning, as the earlier direct ξ¹ calculation shows.

At D3 the vertical endpoint behaves as `O(θ^(−Q−1))`, which vanishes in the strict domain Re Q < −1. Analytic completed-chain equality extends to Q=0. This is not an argument for discarding a finite-cutoff vertical term at Q=0; the complementary horizontal cell must be included. In particular a zero pole residue alone would allow a propagator numerator to leave a finite local term.

## Direct projected D3 open check (not just an on-shell residue)

At nonzero Q take the D313 SCALAR polarisation basis in which each screen vector e belongs entirely to one of the ± reflection eigenspaces and satisfies `e·k=e·Rk=0`. This can be done for generic complex k with a nonzero parallel and transverse component. The internal D3 open momentum p is purely parallel (and is allowed off shell). Then `e·p=0` for all these screen vectors.

In a pure NSNS/open(-1) disk put the doubled closed punctures at z,t and the open puncture at x, with physical massless NS level vertex `c e^(−φ) ψ_a exp(ip·X)` (the polarisation a can be arbitrary, including longitudinal). Moving the one PCO onto either closed half leaves the other closed half and the open state in picture −1. The terms in the picture-raised vertex with `e·∂X` vanish because their contractions with the exponential momenta are proportional to `e·k`, `e·Rk`, `e·p`. The only surviving matter terms are the fermion currents on the picture-raised half. In the left-PCO case the ordered Wick contraction of `ψ_k(z) ψ_e(z) ψ_Re(t) ψ_a(x)` contributes

    +(k·a)(e·Re)/[(z−x)(z−t)],

and the remaining superghost factor is proportional to `(t−x)^−1`. In the right-PCO case `ψ_e(z) ψ_Rk(t) ψ_Re(t) ψ_a(x)` contributes

    −(Rk·a)(e·Re)/[(z−t)(t−x)],

and the remaining superghost factor is proportional to `(z−x)^−1`. The common c-ghost, momentum exponential and local weight factors for the internal open state cancel from the comparison. The two terms therefore have a common coefficient and relative opposite sign, even off shell in p. Averaging the two PCO choices gives a tensor proportional to `(k−Rk)·a` times the reflected screen trace. For a D3 worldvolume vector, `R a=a`; its contraction is exactly zero. This supplies an explicit symmetric-section check stronger than simply saying that a longitudinal source cannot have a physical pole. A D3 transverse scalar may survive on this pure end but its mixed WW vertex vanishes at h=0: the W polarisation is an SO(6) singlet and its only internal momentum is parallel. The single Ramond tree state is forbidden by fermion parity. The zero-weight ghost-number-one exceptional state ξ¹ is outside ordinary Siegel gauge at nonzero D3 momentum (SWY 2.4); the FP pair is unsuitable for single propagation between these bosonic sources by ghost number. The D(-1) exceptional ξ¹ sew is separately included on the DD side by the averaged result above.

Consequently no retained massless D3 level-one matter exchange contributes even a finite canceled-pole constant in this particular symmetric gauge and scalar polarisation. For DD physical displacement the mixed WW vertex is likewise zero at h=0 by flat parallel translations and vanishing first derivative of the transverse quadratic mass. These statements use exactly the coincident mixed NS states, not h>0. The pure one-open reflection trace and the RR rank check in SOFT-CONTACT are consistent with this conclusion. The RR vertical term has no allowed φ charge after replacing its sole PCO by a ξ difference, and the pure RR/ξ¹ component has unpaired ∂ξ: both vanish in the stated vertex pictures. The exceptional pure RR instanton one-point potential remains nonzero and is not part of this mixed disk test.

## Scope

This is enough for a local zero-soft constant claim at coincidence in the named symmetric section, including the projected endpoint checks above. The same conclusion in another subtraction requires carrying along its vertices and section changes. In particular it does not calculate the physical all-θ source and neutral gauge/Goldstino Jacobian, or establish analyticity and uniform domination in the full displaced family. It cannot be presented as a proof of the four-photon physical half-order cancellation, though it narrows the small-scalar matching obstruction.
