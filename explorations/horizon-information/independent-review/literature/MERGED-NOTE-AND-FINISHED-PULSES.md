# Prior art: the merged note (A) and finished pulses (B)

Search of 27 December 2026. † means I read the cited passage in the arXiv text. This adds to `G24-G26.md` and `G27-G28.md`.

| Claim | Verdict |
|---|---|
| A1, coefficients are stress components | KNOWN |
| A2, space of radii and Killing field | KNOWN (complete Riemannian); local Lorentzian version FOLLOWS FROM it |
| A3, R = b + φ and its pressure | Solutions and stress KNOWN; "iff" FOLLOWS FROM them |
| A4, energy condition and width | FOLLOWS FROM A3; statements NO EARLIER EXAMPLE FOUND |
| B, cos²θ and (1 + d/πr_h)⁻² | KNOWN operator norms; as absorption bounds NO EARLIER EXAMPLE FOUND |
| B, nonlinear infimum equals ‖K‖⁻² | NO EARLIER EXAMPLE FOUND |
| B, 4π² and 16π² | Numbers FOLLOW FROM [1]; nonlinear limit NO EARLIER EXAMPLE FOUND |

## Claim A

**A1.** Hayward [2]† (10a)–(10c) gives all the spherical Einstein equations, including ∂±∂±r + ∂±f∂±r = −4πrT±±. An–Wong [3]† (1.6a) has the Hessian form for any warped product over a surface. *Lacks:* the remark that matching at fixed h leaves only T₊₋ free, which is a reading of these equations.

**A2.** He–Petersen–Wylie [4]† study {w : Hess w = wq}, which is this space.

- Lemma 3.1: v∇w − w∇v is Killing exactly when v Hess w = w Hess v.
- Proposition 1.1: value and gradient at a point fix a solution, so the dimension is at most 3 here.
- Lemma 1.4: for q = −τg, the maximal dimension forces constant curvature τ.
- **Theorem C nearly asks the note's question:** two warped products over one base, with equal base Ricci components and scalar curvature.

*Lacks:* Lorentzian signature, incomplete patches and trapping. The proofs of 1.1 and 3.1 look local and signature-free, but the note should prove its own version. An–Wong Proposition 2.7† covers pure-trace Hessians, and Maldacena et al. [5]† §2 state that ε^{μν}∂_νφ is Killing in two-dimensional dilaton gravity.

*Wording:* the solutions form a linear space, but the positive ones don't. The Killing field needs two independent solutions.

**A3.** The dilatons are [5]† (2.2)–(2.4) and Moitra et al. [6]† (2.13)–(2.14); (2.16)† makes the dilaton a four-dimensional sphere size. Grumiller [7]† (8), (13)–(15) has K² = 1 − 2M/r − Λr² + 2ar with p_r = −ρ and p_⊥ = a/(4πr), keeping 3Λ separate. Setting a = H²b and Λ = H², then moving Λ into T, gives 8πp_⊥ = H²(2b/R − 3), **the note's formula exactly**. *Lacks:* any link to matching an expanding universe.

**A4.** At b = 0, 8π(ρ + p_r + 2p_⊥) = −6H², so the strong energy condition fails in one line. Halilsoy et al. [8]† (24) already derive a radius limit from that condition for the same lapse. Our earlier review identified 2/H as the event horizon's diameter. Mustapha et al. [9] (abstract read) is the precedent for "observations don't fix the model".

## Claim B

**The formula is a known norm.** Let V be integration on L²(0,1). Ransford–Walsh [10]† Theorem 2.1, credited to Lyubich and Tsedenbayar, gives ‖V + αI‖² = α² + 1/ρ² with cot ρ = αρ. Taking α = 2r_h/d gives ‖I + (d/2r_h)V‖⁻² = cos²θ, θ tan θ = d/(2r_h). I confirmed this numerically at four durations. The simpler bound is the triangle inequality with ‖V‖ = 2/π (Halmos). What is left is the comparison that reduces the coupled problem to this operator.

**Finished pulses.** De Cesare–Oliveri [1]† (4.2) gives M/I = 4r_h²∫f′²/∫f² for long waves. If f vanishes at both ends, the least value is 4π²(r_h/d)². If also ∫f = 0, it is 16π²(r_h/d)². They don't prove uniformity over 0 < I ≤ E.

**The Christodoulou line.** Nothing opened bounds mass gain below by incident energy at an existing hole.

- Christodoulou 1991, as restated in An–Lim [11]† Theorem 1.1: enough mass in a thin shell forces a trapped surface. His math/9901147† §1 adds a lower mass bound set by the two initial radii. This says nothing about weak or long pulses.
- Christodoulou 1987, summarised there: the hole's mass equals the final Bondi mass. No absorbed fraction.
- Luk–Oh–Yang [12]† Corollary 1.6: inf m_f/m_i = 0 over hole-forming data.
- Luk–Oh 1702.05716† (1.2): a lower bound on late tails at a charged hole's horizon.
- Tunguz, [alphaXiv, 26 December 2026](https://www.alphaxiv.org/abs/2612.scalar-collapse-bondi-mass-threshold) (unrefereed, web page only): bounds the final Bondi mass near critical collapse. Different problem.

**Numerical precedent.** Marsa–Choptuik [13]† §VII send self-gravitating pulses at a hole: the gain grows as amplitude² (slopes 2.01, 1.99). Fig. 14's caption says wider pulses are absorbed less.

## Search log

- **arXiv API:** warped products, concircular fields, Kantowski–Sachs, JT, horizon and Bondi-mass bounds, recent Einstein–scalar papers, Volterra norms. Three queries were rate-limited.
- **INSPIRE:** the authors named in the brief. Several title searches returned zero, so absence there is weak evidence.
- **Web:** seven queries. **Zenodo:** eight, nothing relevant by title or abstract.
- **Unopened:** Christodoulou 1986, 1987, 1991; Kanai; Tashiro; Tod 2000; Lyubich–Tsedenbayar; Halmos. Kehrberger, Costa, Kommemi, Van de Moortel and Kehle–Unger were scanned by title only. I didn't search papers citing [4].

## Must cite (titles and authors checked on arXiv)

1. De Cesare, Oliveri, *Backreaction of scalar waves on black holes at low frequencies*, 2305.04970
2. Hayward, *Gravitational Energy in Spherical Symmetry*, gr-qc/9408002
3. An, Wong, *Warped Product Space-times*, 1707.01483
4. He, Petersen, Wylie, *Warped product rigidity*, 1110.2455
5. Maldacena, Turiaci, Yang, *Two dimensional Nearly de Sitter gravity*, 1904.01911
6. Moitra, Sake, Trivedi, *Aspects of Jackiw-Teitelboim Gravity in Anti-de Sitter and de Sitter spacetime*, 2202.03130
7. Grumiller, *Model for gravity at large distances*, 1011.3625
8. Halilsoy, Gurtug, Mazharimousavi, *Modified Rindler acceleration as a nonlinear electromagnetic effect*, 1212.2159
9. Mustapha, Hellaby, Ellis, *Large Scale Inhomogeneity Versus Source Evolution -- Can We Distinguish Them Observationally?*, gr-qc/9808079
10. Ransford, Walsh, *Norms of polynomials of the Volterra operator*, 2206.09947
11. An, Lim, *Trapped surface formation for spherically symmetric Einstein-Maxwell-charged scalar field system with double null foliation*, 2005.04090
12. Luk, Oh, Yang, *Dynamical black holes with prescribed masses in spherical symmetry*, 1702.05717
13. Marsa, Choptuik, *Black Hole--Scalar Field Interactions in Spherical Symmetry*, gr-qc/9607034
