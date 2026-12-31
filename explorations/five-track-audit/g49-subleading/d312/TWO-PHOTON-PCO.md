# D312c — WWFF picture-changing section matching and vertical endpoint check

## Decision
For the on-shell WWFF disk with fixed minimal mixed pole subtraction, the vertical PCO period vanishes at both mixed endpoints and at D3 degeneration in a domain where analytic continuation is valid. Finite-stub vertical contributions need not vanish individually at D3 channel; they cancel section-dependent horizontal changes when that channel is included. This justifies using the both-photon picture-0 matter integral for the full analytic disk, and hence for the local WWFF matching if no retained pure D3 massless exchange contributes. A cyclic/twist-compatible pure U(1) D3 cubic ensures the latter at the specified same-helicity channel. This is not a proof of more general off-shell BV/measure completeness.

## Setup and primary input
Use SWY https://arxiv.org/html/2602.21281v1 eqs A.26–28, A.31, B.1 and B.3; Agmon et al https://arxiv.org/html/2205.00609 §6.1, Appendix D (D.20–D.24) gives explicit vertical integration with ξ(position difference) replacing one PCO and no b modulus insertion at codimension-one wall. D311 fixes W twists at 0,∞, photons at t,1, 0<t<1 or reversed ordering t>1 via inversion. Full external states are c e^−φ matter operators, total picture −4; two PCOs needed.

Pure WWA cubic with PCO on D3 photon, as used in D311, is compatible with both mixed W-exchange seams but not D3-D3 seam. A globally opposite-leg PCO choice, e.g W∞ and photont, has one PCO on each cubic component in both channels; however this cannot be assumed to come from one cyclic SFT cubic convention if it selects W vs photon depending external/internal labels. A PCO placed literally on a subsequently sewn puncture is not generally legal after excision. Use admissible generic cubic PCO positions outside local excised neighborhoods, matching the sewn section at each boundary by vertical paths. The following calculation removes dependence on this choice for the relevant endpoint period.

## Universal vertical ghost primitive
At a vertical codimension-one boundary there is no b insertion for modulus; replace moving X(a) by ξ(a)−ξ(b), retain X(y). Four c insertions need one b to reduce ghost number to three; picture exponent must be −2, so only the e^{2φ}bη ghost terms of X(y) can survive. Matter supercurrent e^φ G_m and c∂ξ pieces vanish for ghost-picture counting.

For canonical punctures 0,t,1,∞, using c∞ normalized at infinity, bc factor (up to an overall fixed convention sign):
  B(y)=〈b(y)c(0)c(t)c(1)c(∞)〉
      =(t−1)/y +1/(y−t)−t/(y−1)
      = t(t−1)/[y(y−t)(y−1)].
Superghost e^{2φ}(y) with four e^−φ external fields has factor proportional to
  [y(y−t)(y−1)]²/[t(t−1)].
Their product is proportional to D(y)=y(y−t)(y−1).
Let f(y)=1/(y−a)−1/(y−b), from η(y)[ξ(a)−ξ(b)]. SWY A.28 remaining X ghost term is −1/4 e^{2φ}∂η b −1/4∂(e^{2φ}η b). Hence the ghost vertical primitive is proportional to
  −1/4 [ D f′ + (D f)′ ] = −1/4[2D f′+D′f].
Signs common to all terms depend on anticommuting ghost order but do not affect asymptotic bound or zero endpoint. Matter correlator is product of bare two photon ψ currents and two mixed twists, no PCO matter insertion.

For the spin trace in D311, matter factor is proportional to
  (t^{1/2}+t^−1/2)/(2(1−t)) × v^p,
  v=(1−√t)/(1+√t), p=2α'k1·k2.
This follows directly from bosonization of one complex fermion in the photon polarization plane and spin charges ±1/2 of mixed W, with the other complex plane canceling in this two-ψ correlator. Thus near mixed t→0 matter O(t^−1/2), and near D3 t→1, δ=1−t, matter O(δ^{p−1}).

## All endpoint bounds
Mixed t→0: legal sewn PCOs lie one on each component. In cross-ratio coordinates small-component positions scale O(t) and large-component O(1), with finite nonzero local positions away from the node. Move one at a time. If moving small PCO a,b=O(t) and remaining y=O(1), then f,f′=O(t), D,D′=O(1): vertical ghost primitive O(t). If moving large PCO a,b=O(1) and remaining y=O(t), then D=O(t²), D′=O(t), f,f′=O(1): same O(t). Therefore full vertical O(t^{1/2}) vanishes. Moving PCOs onto external photons is allowed by taking the regular coincident limit; as long as remaining PCO belongs to different component, denominators are separated in this bound. In other cyclic ordering t>1 use t′=1/t and swap W endpoints; identical decaying bound applies. Do not move same W label globally across both orderings, which would instead cross the wrong mixed endpoint.

D3 t→1: both original photon PCOs lie in clustered component y=1+O(δ). Move one cluster PCO a=1+O(δ) to far W-side b=O(1) first. Remaining y cluster, D=O(δ²), D′=O(δ), f=O(δ^−1), f′=O(δ^−2). Ghost primitive O(1), full O(δ^{p−1}), vanishes when Re p>1. Once separated, further endpoint moves give ghost O(δ) and full O(δ^p). The domain Re p>1 is precisely where the un-subtracted tachyon-like analytic pieces are convergent and D311's K0 integral zero can be evaluated directly.

Compare two complete section chains with vertical edges by standard BRST descent on on-shell external states, first in Re p>1. Their difference is exact with endpoint primitives; all endpoints vanish as above after common mixed pole regulator. More carefully one may truncate mixed endpoints and leave the sections identical there, so the D3 comparison uses h=0 external states and does not invoke BRST on off-shell W. Then remove the mixed cutoff with identical subtractions. The D3 chain equality in its analytic domain extends meromorphically to p≈0. Thus any finite-stub vertical term at D3 wall cancels the corresponding horizontal section change when massive/regular D3 channel is included. It is incorrect to discard that vertical term individually at p≈0, where it can be large; the cancellation is a chain plus analyticity argument.

## Equal off-shell WWA cubic under PCO relocation
For separation h=χ² the DD stretched W conformal weight shift is common. In cubic WWA correlator, X matter supercurrent splits ND and DD parts. DD ψ^a has no contraction with W NS SO6-singlet spin/twist operators and D3 photon ψ^μ, so its term vanishes even with separation. ND correlator unchanged; normalized DD bcc pair at 0∞ contributes no modulus-dependent factor. Ghost X terms lack ηξ contractions and appropriate ghost number, vanish. The on-shell cubic ND matter correlator is PCO-position invariant by BRST at h=0 and identical at h≠0 apart from DD normalization and external local-coordinate scale α^-2h. Thus the actual 3pt off-shell dependence used in D311b (α^-2h) is unaltered if one chooses admissible generic cubic PCO instead of photon insertion. Off-shell local PCO at external W also gives same correlation because transverse ψ term vanishes by SO6. This is a specific statement about χ separation and these external states, not general off-shell picture independence.

## Retained D3 massless exchange and scope
The full disk analytic equality includes D3 channel. To identify local matching in the physical moduli EFT, retained massless D3 states must contribute no finite off-shell exchange here. In charge-conjugation/twist-compatible symmetric pure U(1) D3 cubic, AAA cancels between two cyclic CP orderings even off-shell: in this selected ε_i·k_j=0 channel, possible Lorentz cubic vector structure proportional to (ε1·ε2) ε3·(k1−k2) is odd under photon interchange, while internal off-shell stub factor depends only on k². Extra contractions involving ε_i·k_j vanish. Pure three-photon disk has odd orientation/reversal parity; choose symmetric vertex/PCO distribution (including its vertical corrections) to preserve that symmetry. AAφ cannot couple by SO6 transverse symmetry, AA fermion forbidden by fermion parity. At generic nonzero D3 momentum use ordinary Siegel gauge, not D(-1) non-Siegel ghost zero-mode treatment. Thus there is no retained D3 physical massless exchange in this scalar trace channel in that prescription. An arbitrary asymmetric off-shell vertex without this explicit cyclic symmetrization cannot be assumed to satisfy it.

Combining with D311b: exact matched mixed-channel residue and q minimal finite term c=2lnα are not altered by vertical PCO relocation. No intrinsic extra O(p) finite term from D3 vertical period in this consistent symmetric analytic prescription. This still does not establish complete first half-order physical coefficient outside WWFF, nor all quantum/BV measure effects. The proof uses local polynomial on-shell sections, analytic continuation from convergent D3 region, generic regular cubic PCO positions, and explicitly matched mixed poles.
