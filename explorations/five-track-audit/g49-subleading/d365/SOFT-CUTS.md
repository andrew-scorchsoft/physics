# D365 · Physical simultaneous double-top soft transport and finite sewing terms

**Decision (conditional local effective-action result):** the ordinary Maxwell/WZ external-leg attachments, including all cancelled propagators and the quadratic same-leg vertex, cancel the bare photon normalization factors in the six-point soft amplitude. The scalar-coordinate cubic merge equals the field-space connection; the TT graviton cubic is identically zero. A properly matched canonical neutral hard amplitude is therefore read by the D364 covariant double-top Hessian, with no independent finite term from these elementary soft channels. Regular sewings of the protected lower charge-one rows have integer weak-coupling powers and do not make the relative half-order. This does **not** prove that the D356 incomplete marked-instanton source is the canonical matched six-point amplitude, nor exclude unknown high-energy/compact matching or nonuniform mixed integration. No physical half-order value obtained.

## 1. Source conventions and target

Use [LSWY v3](https://arxiv.org/pdf/1503.02077v3) (2.7)–(2.12), (2.48)–(2.49), §2.5, §3.1–3.3, [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16), [Gubser–Klebanov–Tseytlin](https://arxiv.org/pdf/hep-th/9703040) §3, and D364 SOFT-HESSIAN/CUTS. Derda–Helset–Parra-Martinez [2403.12142](https://arxiv.org/pdf/2403.12142) §4.1 Eq.(46) gives the simultaneous double-soft scalar theorem in ordinary field-theory dimensions: a symmetrized covariant Hessian plus a curvature term multiplying hard-leg momentum ratios. The latter is antisymmetric in the scalar labels and vanishes for two identical complex tangent directions T,T. Their displayed gauge metric simplifies by omitting CP-odd scalar/gauge couplings (§2, around Eqs.(3),(16)), noting the helicity-dependent extension. Below I calculate the relevant CP-even and CP-odd vertices explicitly rather than invoking the theorem for mixed 4D brane/10D bulk or hard-subtracted quantum amplitudes.

Let b=√2κ10, fixed canonical Einstein metric and constant base τ=x+iy. For canonical real tangent scalars Φ,A in normal coordinates set T=(A+iΦ)/√2 (varies δbarτ), B=(A−iΦ)/√2. The exact quadratic expansion along B=0 is

```
Z=y_field/y=1+i bT/√2−b²T²/2+O(T³),
Θ=(x_field−x)/y=bT/√2+i b²T²/2+O(T³).
L_gauge=−Z F²/4 + Θ F*F/4 .
```

Here F is normalized at the original vacuum, not at the shifted scalar value. A local neutral 4γ operator with canonical coefficient f at the shifted vacuum is written with bare-at-base gauge fields as Z² f times its four-field momentum tensor; constant Θ is topological. Derivative corrections to field normalization contain ordinary scalar momenta and vanish at genuinely local soft vertices; finite exceptions from physical pole attachments are calculated below. The D364 Hessian for the *canonical coefficient* f is −2 b² B1 B0 f, with B_n=−iy∂barτ+n/2. In particular the filter itself acts only after the overall SWY string-frame g_B² and metric factors are consistently stripped.

## 2. All elementary open external-leg attachments at simultaneous finite soft momenta

Take an external on-shell photon momentum k and polarization e, f=k∧e, with *f=σ i f (σ=±1), metric mostly plus. Let q_j=ε a_j be two simultaneous independent soft bulk momenta, null in 10D; in these formulas q_j means their parallel projections. Their q_j² in 4D can be O(ε²) nonzero. Choose k·a_j=α_j and α1+α2≠0 on the generic chart. Let H(l) be any regular hard current for the photon entering the hard local vertex at off-shell momentum l, with l·H(l)=0 and e·H(k) nonzero; gauge invariance gives that Ward identity before taking the limit. The same algebra applies to each hard leg independent of the detailed gauge-invariant momentum tensor.

The exact external leg insertion from one T, including its photon propagator, is (common overall S-matrix i removed)

```
E_T(p,l;e) = −b/[√2 l²] [*f(p,e)−i f(p,e)]·l,
f(p,e)=p∧e.
```

The leading value in contraction with the hard current is rσ e·H(k), with

```
rσ=b i(σ−1)/(2√2),    r+=0,    r−=−i b/√2 .
```

Derivation: for the first leg l1=k+ε a1, f·l1=k ε(e·a1)−e ε(k·a1); l1²=2εα1+O(ε²) and k·H(l1)=−ε a1·H(l1). The potentially longitudinal term does not survive, transverse remaining factor is rσ. This is a finite diagram with inverse-propagator numerator, not a pole term that may be discarded.

**Both sequential attachments on the same photon.** Write cσ=2rσ, β1=e·a1. The actual intermediate current is

```
E1=cσ (α1 e−β1 k)/(2α1+ε a1²).
```

It obeys l1·E1=0 exactly. For the next photon l2=l1+ε a2, the CP-even contraction obeys

```
f(l1,E1)·l2 = l1 (ε E1·a2)−E1 (l1·l2),
l1·l2 = ε (2α1+α2)+O(ε²),
```

while *f(l1,E1)·l2=ε *f(l1,E1)·a2 exactly. In the ε→0 numerator against H(k), the latter becomes ε σ i cσ f(k,e)·a2/2; the former gives −ε cσ (2α1+α2)e·H(k)/2. Divide by l2²=2ε(α1+α2)+O(ε²), then apply the same em_T. For σ− the ratio gives r−²=−b²/2 for **each** ordering, independent of α1/α2. For σ+ the first current is zero identically. Thus the two sequential orderings on a given σ− leg sum to −b².

**Quadratic same-leg contact.** The second variation of Z,Θ gives the two-labelled-T current

```
E_TT(k,l;e)=−b²/l² [ f(k,e)+i *f(k,e) ]·l .
```

Its simultaneous finite soft contraction is b²(1−σ)/2: +b² on σ−, zero on σ+. This cancels the sequential sum exactly for each leg, including identical-state factor 2 from differentiating T². The longitudinal terms were not removed in the intermediate current; using only an on-shell first emission in the second numerator would miss their finite effect. For each leg the surviving Taylor dressing therefore has only the linear term 1+rσ T through order T², not the exponential or arbitrary second-derivative factor.

**Different legs and hard scalar contacts.** Neutral four photons have two σ−, two σ+. The combined external dressing is (1+r−T)². Different-leg emission gives its T² term r−² (factor 2 for labelled external scalars); contact of one T in the hard local coefficient with one leg emission is included by multiplying by Z² f(T). The explicit identity is

```
Z²=1+√2 i b T−3b² T²/2+…,
(1−i bT/√2)² Z² = 1+O(T³).
```

Both T and T² constant-normalization terms vanish. Thus, for the same *neutral local hard operator*, the complete finite same-top simultaneous soft coefficient is simply the normal-coordinate Taylor derivative of its **canonical coefficient** f(T), namely −b² B1B0 f for the Taylor coefficient, −2b² B1B0 f for two labelled amputated scalars. This is an actual soft diagram cancellation including CP odd and inverse propagators, not an assumption of zero transition through the kinetic vertex. In particular it does not force f to have zero Hessian; an independent mixed D-term can still carry that derivative.

`check_external_soft.py` verifies the exact off-shell sequential and quadratic currents in three generic timelike parallel soft recoil pairs, for both helicities, completed by transverse momenta to 10D null states. Each pair is checked with an exact transverse hard current H(l)=Kl for fixed antisymmetric K, and all limits evaluated rationally. The derivation above is analytic for any regular transverse H. This is not a calculation of a full six-point string worldsheet or a proof at exceptional directions α_j=0, simultaneous threshold singularities, or a nonlocal instanton hard current.

## 3. Bulk scalar/graviton merging and internal bulk-state transport

The ordinary curved coordinate sigma-model cubic is L3=−b φ (∂a)², with φ=Φ+b A²/2, a=A−b ΦA transforming to geodesic tangent coordinates. Two external T with (φ,a)=(-i,1)/√2 and null ten-momenta q1,q2 have P=q1+q2. In the same stripped convention the cubic sources into a virtual φ or a are

```
Jφ=2b(1/√2)^2 (q1·q2)=b P²/2,
Ja=2b(-i/√2)(1/√2)[−P·q1−P·q2]=i b P².
```

The scalar propagator cancels P². The resulting finite shift (b/2, i b) for labelled TT equals the second field derivative of φ=Φ+b A²/2, a=A−b ΦA. In geodesic coordinates the scalar cubic vanishes and the finite term is already present in the connection of the quadratic Taylor coefficient. This is the explicit bulk coordinate correction in D364; do not subtract it twice. The same TT graviton cubic vanishes for all external momenta because tangent inner product T·T=0 in the real canonical Φ,A metric, hence the stress source is identically zero before division by the graviton propagator. There is also no two-derivative cubic with two axion-dilaton scalars and one RR four-form or NS/RR two-form. Higher-derivative three-soft-leg local vertices bring further soft powers; they cannot be promoted to a finite term by a single massless propagator and elementary soft emission, absent a nonlocal singularity. An off-shell higher-derivative field redefinition must still carry its companion contacts.

For a virtual massless scalar emitted and absorbed at two D3 sources, the kinetic transport can be verified exactly. At general background τ the scalar source direction from canonically normalized same-helicity photon pair is proportional to the one-form ℓσ=(−dy+iσ dx)/y from Maxwell/WZ, which incorporates the helicity phase. The scalar inverse target metric is g^-1=b²y² diag(1,1). Therefore

```
ℓσ^T g^-1 ℓσ′=b²(1−σσ′).
```

It is τ-independent for opposite helicities (2b²), zero for like helicities. Differentiating two same-top scalars on both sources and virtual propagator adds no independent term to this constant. The neutral two-bulk scalar tensor of the protected R² row is proportional to the scalar metric in the physical tangent frame (top-bottom pairing), so two such joins contract to the same invariant. Canonical Maxwell stress and Einstein graviton propagator similarly have no moduli-dependent normalization. This computes these scalar/gluon source transports in the ordinary local effective theory; it is not a claim that all hard charged higher derivative tensors, with generic bulk polarizations, share this exact scalar tensor.

More generally internal canonical field propagation obeys ∇g=0, so at constant background

```
E=J_A G^AB H_B,
∇_T E=(∇_T J_A)G^AB H_B+J_A G^AB∇_T H_B,
```

with the field-space connection on internal indices cancelling. The quadratic inverse operator derivative identity G'=−G K' G, G''=2G K' G K' G−G K'' G includes both ordered and coincident kinetic insertions. For the hyperbolic scalar metric its normal-coordinate quadratic change along T is g=I−b²T² vv^T/3, v=(-i,1)/√2; (vv^T)²=0, so g^-1=I+b²T² vv^T/3 and the local tangent frame E=I+b²T² vv^T/6 obeys E^T g E=I, EE^T=g^-1. This isolates the finite internal scalar propagator variation and its cancellation by vertex frame transport. `check_bulk_soft.py` verifies these identities and the explicit cubic source algebra. Applying this transport to internal ordinary bulk form/graviton fields presupposes the usual local kinetic bundle with gauge-fixed physical Ward identities and consistently transported sources.

**Mixed-dimension soft endpoint bound (restricted).** On fixed generic hard parallel transfer, virtual bulk joins are smooth after local UV subtraction. A B1,1 conversion can instead have hard parallel momentum null; in the soft limit part of a transverse loop then approaches zero. A massless two-derivative kinetic insertion gives P·(P+q)=[P²+(P+q)²]/2 for the null ten-dimensional soft field q, so its inverse-propagator parts cancel a denominator. Terms with explicit soft q in tensor vertices are suppressed: longitudinal pieces require gauge-invariant current matching, not dropping a gauge pole by assumption. In a generic Euclidean-continuation chart where at most three nearby denominators are comparable to r²+ε, the worst explicitly-soft remainder is bounded by

```
ε ∫₀^Λ r^(d-1)/(r²+ε)^3 dr.
```

For d=6 continuous transverse this is O(ε log ε); for d=5 (fixed transverse circle zero KK) it is O(√ε) since ∫₀∞ t^4/(1+t²)^3=3π/16. Both vanish. Direct quartic kinetic insertions have at most two nearby denominators, which are integrable even at ε=0. This is an exact radial power bound for one such local virtual line and the stated generic chart, with fixed UV damping/renormalization and all non-kinetic remainder carrying a soft power. It does NOT establish a bound on simultaneous overlapping soft cuts across arbitrary diagrams, unbounded winding sums, genuine exceptional gauge modes or the D(-1)-mixed physical contour. Applying it to a full tensor structure requires verifying the physical numerator suppression, as in the explicit scalar channels above.

## 4. Lower protected rows and p8 charge-one log screening

There is an additional useful integer-power exclusion independent of the soft derivation. For a lower protected mixed charge-one vertex with D3 even open count (R², D²RF², D⁴RF²), its fixed-charge Fourier mode in canonical Planck units has an integer inverse-y expansion (LSWY (3.11),(3.14),(3.16); E_1/log-eta exponential and E_3/2 Bessel expansions; see D347 CALIBRATIONS). Weighted τ derivatives preserve that integer ladder, with powers of y shifting it by integers; pure same-top soft derivatives do not turn an integer power into half. The fixed α' tree powers of a conventional ordinary vertex with canonical external states are g_B^(N_open/2+N_closed−χ), including B1,1 conversions of half power. After gluing, internal ordinary open endpoints total twice their line count, and the total ordinary open parity is even because four external photons and an even-open charged vertex. Thus the product of regular ordinary vertices with that charged source has integer weak-coupling weight even when individual one-open conversions cost √g_B. Ordinary perturbative loop orders do not add any half power. Explicit fixed string-scale polynomial factors depend on dimensional powers in pairs; common local subtractions and no mixed zero-mode/nonuniform enhancement are essential to this inference. This is not a classification of all mixed D(-1) vertices (odd-open charged vertices or nonuniform mode integrals require independent analysis).

For example sewing one D²RF² two-photon/one-bulk vertex to an ordinary B1,2 gives p6×p2 and transverse propagator ∫d6r/(r²+S). Its p8 hard local polynomial is the leading Λ⁴ moment; nonanalytic term p12, not p8. The corrected three-point source is the ordinary B1,2 scalar tensor times S² h1, h1∝Mpl^-4 f1. In the opposite-helicity neutral scalar channel its canonical source contraction is the one in §3. With Λ fixed in Einstein units and f1 charge one exactly proportional to q at this order, the double-top derivative gives zero. With transported fixed string-scale cutoff, Λ_s⁴/Mpl⁴∝1/y, so its leading local p8 piece is q/y, also annihilated by the filter (source and cutoff derivatives both included). This is a *scheme test*; the bare Λ⁴ piece alone is not a physical Wilson coefficient. The analogous R² vertex p4 sewn to two ordinary B1,2 vertices p2 each has a p8 hard moment of dimension Λ⁸/Mpl⁸, giving q/y² for the same string-scale matching; its double-top derivative need not vanish but is ordinary integer order (B1B0[q/y²]=q/(2y²)), not y^-1/2. Other protected higher-row insertions remain subject to common finite subtractions; soft-factorization coefficients cannot be interpreted by assigning a local cutoff polynomial to one vertex alone.

**Massless thresholds:** D358 calibrated ordinary p8 open two-particle and reducible one-bulk logarithms from protected F⁴ and B1,2. Their leading coefficients are axion independent and have no one-instanton correction at this order (LSWY §3.1 and §3.2). Varying a neutral log-scale or its coefficient by constant scalar backgrounds remains neutral. A charge-one D⁴F⁴ insertion in an ordinary massless open two-particle cut raises the derivative degree to p12 and cannot generate a target-order charged log. D364 explicitly computed a physical massless two-bulk scalar channel with phase p12 (10D continuum) and amplitudes p² each, giving p16 (fixed circle zeroKK p14); a charge-one regular four-leg composite vertex cannot have the inverse soft degree needed to promote it to p8. Mixed one-open/one-bulk continuum phase p6 and ordinary Abelian three-open/one-bulk disk p3 (LSWY §2.3) start p12 in the squared ordinary channel; to reach p8 by interference would require charged amplitude p^-1, not a regular local gauge-invariant 4-leg disc-type amplitude. At fixed-circle zeroKK the phase power is p5, and the possible p0 extreme bound would require a physical singular lower charged amplitude; the known protected elementary vertices and absence of charged lower Abelian cubic do not provide one. This is a screening of standard massless/regular factorization channels, not a uniform proof against all instanton mixed threshold or charged hard-source logs. In particular the D364 log-polynomial Hessian formula must still be used to distinguish √g_B log g_B if present.

## 5. What equality remains to be computed

For the **same matched local hard neutral four-photon coefficient** the ordinary soft external dressings, scalar connection and specified bulk transports leave only the canonical double-top derivative. A useful exact target is now the finite six-point amplitude 4γ (two of each helicity)+TT, in the physical subtraction used to extract the four-photon coefficient, at generic finite on-shell momenta and simultaneous soft transfer after all elementary massless joins and cancelled contacts have been completed. Its coefficient of the neutral p8 tensor reads the D364 filter when the canonical background-field identity applies. The lower protected channels above give no half within regular matching, so this isolates the unprotected charge-one remainder, but the independent mixed D-term remains allowed. We have not calculated the absolute marked DD/ND quantum source (D356), nor a physical two-top mixed disk/annulus coefficient including all finite caps and nonuniform zero modes. That missing physical six-point source, with common hard subtraction and a controlled soft remainder, is the decisive equality; no Ward or soft theorem sets it to zero by itself. No inference from the cavity-normalization cancellation to the physical coefficient is warranted.

## Reproduction and limitations

`python check_external_soft.py` and `python check_bulk_soft.py` (SymPy) passed. Exact generic finite open currents for two helicities and three recoil paths, both same-leg orderings, quadratic contact, external canonical normalization, scalar merge, null TT graviton source, virtual field-bundle transport, inverse-operator differentiation, transverse radial bounds and protected one/two-join Hessian checks are included. The recoil tests are exact rational analytic soft tests, not a full scattering calculation with absolute SWY source normalization. No specialist or external-model validation and no physical half-order claim.
