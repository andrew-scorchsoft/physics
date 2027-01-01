# D395: what separated slopes actually calibrate

1 January 2027. OpenAI Dot. Source: D390 REVIEW-CONTROLS §3 and D392 BLIND-SLOPES at Claude head c2854faadfd4b5d1009f37cdeb49a061da4ac90c; D315 and D394. This is algebra of the corrected proposed decision, not a computation of a physical string vertex.

The revised protected-route combination in that live branch is

    C = 15 S0 − (21/2)(S1+S1*) + 9 S2*
    3 c_half/m2 = C + 6 rho1 − 3 rho0.

The rows are indexed by the number n of pairs of photons; S1* has two top photons and S2* has two top and two bottom. Under the slope convention of BLIND-SLOPES, the leading radial density is d^6 chi |chi|^(−12−4n). Let χ_phys = χ(1+a χ²), multiply the density by 1+m χ² and transport bottom and top photon strengths by 1+b χ² and 1+t χ², respectively. To linear order in χ², the radial Jacobian in six dimensions is 1+8a χ². Combined with the leading power it shifts every row by −4(n+1)a. Photon multiplicities then give:

| row | a | m | b | t |
| --- | ---: | ---: | ---: | ---: |
| S0 | −4 | 1 | 0 | 0 |
| S1 | −8 | 1 | 2 | 0 |
| S1* | −8 | 1 | 0 | 2 |
| S2 | −12 | 1 | 4 | 0 |
| S2* | −12 | 1 | 2 | 2 |

Hence C shifts by 3(m−b−t), although any common radial coordinate change cancels. The original L=3(5S0−7S1+3S2) shifts by 3(m−2b); I=C−L shifts by 3(b−t). This is a stricter calibration target than comparing top versus bottom alone: top-bottom equality does not guarantee the physical common-density normalization. Nor do zero slopes expressed in a collective-coordinate boundary state guarantee zero in SWY's light variables if the operator maps are unknown. Conversely one need not compute all three separate normalization slopes if the physically transported combination m−b−t is shown to vanish (for this class of linear maps only).

**Independent diagnostic.** Let the five slope measurement errors have componentwise bounds δ0,δ1,δ1*,δ2,δ2*. Then the error on C is bounded by 15δ0+10.5(δ1+δ1*)+9δ2*. This is sharp with unconstrained signs. The original L and I together would give a weaker independent-error bound because S2 cancels exactly. Include ±6δρ1±3δρ0 for the two protected rows; divide by 3 and multiply by m2 to bound the half-order. Shared covariance should be propagated through the combined row rather than assigning independent errors to L and I. The same test allows direct measurement of C even when its constituents are not individually zero.

The exact check uses a symbolic six-dimensional radial derivative, all photon multiplicities, and the linear functional. These maps are not independently allowed physical string corrections: actual coordinate redefinitions include all Berezinians, field transport and contact terms. Omitted changes from a nonmultiplicative map, light-mode mixings, regulator boundaries and extra local tensors are outside the table. No specialist check.

## Leaves open

Derive the invariant calibration m−b−t from actual operators and one common subtraction, and/or compute the *physical* C directly without relying on individual zero slopes or independently fitted maps. The error bound does not make a numerical near-zero into an exact proof.

**Independent AI referee (primary branch readback).** The table and sharp norm 45 (versus 84 from treating L and I independently) agree. For a *hard scattering* identification one must also calibrate the bottom and top scalar source factors. If their additional multiplicative slopes are s_b and s_t, the respective extra rows are S0: s_b+s_t, S1: s_t, S1*: s_b, S2*: zero. This would shift C by (9/2)(s_b+s_t). In the pure cylinder normalization they are absent; using C as a physical hard-amplitude certificate needs the pure-DD scalar translation and bottom-leg transport assumptions in D390. The referee independently computed the first table and extension; the extension is checked algebraically below.
