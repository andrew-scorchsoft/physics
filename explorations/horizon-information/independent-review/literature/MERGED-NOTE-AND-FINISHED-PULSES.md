# Prior art: the merged note (A) and finished pulses (B)

Search of 27 December 2026. "Opened" means I read the cited passage in the arXiv text. It adds to `G24-G26.md` and `G27-G28.md`. The search was stopped early, so see the gaps at the end.

## Verdicts

| Claim | Verdict |
|---|---|
| A1, coefficients are stress components | KNOWN |
| A2, space of radii and Killing field | KNOWN in Riemannian form; local Lorentzian version FOLLOWS FROM it |
| A3, R = b + φ and its pressure | PARTLY KNOWN: solutions and stress KNOWN, "iff" FOLLOWS FROM them |
| A4, energy condition and width | FOLLOWS FROM A3; statement itself NO EARLIER EXAMPLE FOUND |
| B, cos²θ and (1 + d/πr_h)⁻² as numbers | KNOWN operator norms; use as an absorption bound NO EARLIER EXAMPLE FOUND |
| B, nonlinear infimum equals ‖K‖⁻² | NO EARLIER EXAMPLE FOUND |
| B, 4π² and 16π² | Numbers FOLLOW FROM de Cesare–Oliveri; nonlinear limit NO EARLIER EXAMPLE FOUND |

## Claim A

**A1.** Hayward, gr-qc/9408002, (10a)–(10c), opened, gives all the spherical Einstein equations: ∂±∂±r + ∂±f∂±r = −4πrT±±, one equation for T₊₋ and one for the tangential pressure. The same set is (2.10a–c) of gr-qc/9710089. An and Wong, 1707.01483, (1.6a), opened, has the Hessian form for any warped product over a surface. *Lacks:* the remark that matching beams and waves at fixed h leaves only T₊₋ free. That is a reading of these equations, not a theorem.

**A2.** He, Petersen and Wylie, 1110.2455, opened, study W(M;q) = {w : Hess w = wq}, which is this space.

- Lemma 3.1: v∇w − w∇v is Killing exactly when v Hess w = w Hess v.
- Proposition 1.1: a solution is fixed by its value and gradient at a point, so the dimension is at most n + 1 (3 here).
- Lemma 1.4: for q = −τg, dimension n + 1 forces constant curvature τ. Lemma 1.5 is a converse.
- **Theorem C asks nearly the note's question:** two warped products over the same base, with the same base Ricci components and scalar curvature. Its proof (§7) starts from Hess wᵢ = wᵢq.

*Lacks:* Lorentzian signature, incomplete patches, trapping. Their main theorems assume complete Riemannian manifolds. The proofs of 1.1 and 3.1 look local and signature-free, but the note should prove its own version. They credit Brinkmann, Obata, Tashiro and Kerbrat for older cases (unopened).

An–Wong Proposition 2.7, opened, is the pure-trace case: the Kodama field is then Killing. Maldacena, Turiaci and Yang, 1904.01911, §2, opened, state that ε^{μν}∂_νφ is Killing for every solution of a two-dimensional dilaton theory.

*Two wording points.* The solutions form a linear space, but the positive ones form only a cone. The Killing field needs two linearly independent solutions.

**A3.** The dilatons are 1904.01911 (2.2)–(2.4), opened, and Moitra, Sake and Trivedi, 2202.03130, (2.13)–(2.14); (2.16), opened, makes the dilaton a four-dimensional sphere size.

The stress is Grumiller's. In 1011.3625, opened, (8) has K² = 1 − 2M/r − Λr² + 2ar, and (13)–(15) give p_r = −ρ, p_⊥ = p_r/2 = a/(4πr), with 3Λ kept separately. Put a = H²b and Λ = H², and move Λ into T: 8πp_⊥ = 2H²b/R − 3H². **This is the note's formula exactly.** The constant term in K² doesn't affect p_⊥ or ρ + p_r. *Lacks:* any link to matching an expanding universe.

**A4.** With b = 0, ρ + p_r + 2p_⊥ = −3H²/(4π), so the strong energy condition fails in one line. Halilsoy, Gurtug and Mazharimousavi, 1212.2159, (24), opened, already derive a radius limit from that condition for the same lapse. The 2/H width is the de Sitter event horizon's diameter, as our earlier review found. Mustapha, Hellaby and Ellis, gr-qc/9808079 (abstract opened here, theorems in the earlier review), is the precedent for "observations don't fix the model". I found nobody stating either consequence for a trapped patch.

An unrefereed Zenodo record (18258151, abstract only) argues that holes and universes are one geometry seen from two sides. Its abstract has no overlap with A1–A4.

## Claim B

**Not previously noticed: the formula is a known norm.** Let V be integration on L²(0,1). Ransford and Walsh, 2206.09947, Theorem 2.1, opened, credit Lyubich and Tsedenbayar for ‖V + αI‖² = α² + 1/ρ², cot ρ = αρ. With α = 2r_h/d this gives ‖I + (d/2r_h)V‖⁻² = cos²θ, θ tan θ = d/(2r_h). I confirmed it numerically at four durations. The simpler bound is the triangle inequality with Halmos's ‖V‖ = 2/π. The physics is the kernel comparison that reduces the problem to I + (d/2r_h)V.

**Finished pulses.** De Cesare–Oliveri, 2305.04970, (4.2), opened, gives M/I = 4r_h²∫f′²/∫f² for long waves. If f vanishes at both ends the least value is 4π²(r_h/d)². If ∫f = 0 as well, it is 16π²(r_h/d)². Uniformity over 0 < I ≤ E isn't in that paper.

**The Christodoulou line.** None of the papers opened has a lower bound on mass gain against incident energy at an existing hole.

- Christodoulou 1991, as restated in An–Lim, 2005.04090, Theorem 1.1, opened: enough mass in a thin shell (η₀ > E(δ₀)) forces a trapped surface. Christodoulou's math/9901147, §1, opened, adds that the trapped region has a sphere whose mass is bounded below by the two initial radii. This is a threshold result and says nothing about weak or long pulses.
- Christodoulou 1987, as summarised there: the hole's mass equals the final Bondi mass. An identity, with no bound on the fraction.
- Luk–Oh–Yang, 1702.05717, Corollary 1.6, opened: inf m_f/m_i = 0 over data that form holes. No existing hole or duration.
- Luk–Oh, 1702.05716, (1.2), opened: a weighted lower bound for the field on a charged hole's horizon. It is about late tails, not absorbed energy.
- Tunguz, alphaXiv, 26 December 2026 (page read, PDF unopened, unrefereed): bounds the final Bondi mass above and below near critical collapse. Different problem.

**Numerical precedent.** Marsa and Choptuik, gr-qc/9607034, §VII, opened, send scalar pulses at a hole with full self-gravity. The mass gain grows as amplitude² (slopes 2.01 and 1.99), and wider pulses are absorbed less (Fig. 14 caption).

## Search log

- **arXiv API:** warped products, concircular fields, warping-function uniqueness, Kantowski–Sachs, JT, Bondi-mass and horizon lower bounds, Einstein–scalar papers since September 2026, Volterra norms. Three queries were rate-limited.
- **INSPIRE:** Christodoulou, Dafermos, Luk–Oh, Gajic, Kehrberger, An, Costa, Kommemi, Van de Moortel, Kehle–Unger. Several title searches returned zero, so absence there is weak evidence.
- **Web:** eight queries. **Zenodo:** four on A; those on B didn't finish.
- **Unopened:** Christodoulou 1986, 1987 and 1991 originals; Kanai; Tashiro; Kerbrat; Tod 2000 (3-metrics static in many ways); Lyubich–Tsedenbayar; Halmos. Titles by Kehrberger, Costa, Kommemi, Van de Moortel and Kehle–Unger were scanned, not read. No forward-citation search was done for 1110.2455.

## Must cite (titles and authors checked on arXiv)

- He, Petersen, Wylie, *Warped product rigidity*, 1110.2455
- An, Wong, *Warped Product Space-times*, 1707.01483
- Hayward, *Gravitational Energy in Spherical Symmetry*, gr-qc/9408002
- Maldacena, Turiaci, Yang, *Two dimensional Nearly de Sitter gravity*, 1904.01911
- Moitra, Sake, Trivedi, *Aspects of Jackiw-Teitelboim Gravity in Anti-de Sitter and de Sitter spacetime*, 2202.03130
- Grumiller, *Model for gravity at large distances*, 1011.3625
- Halilsoy, Gurtug, Mazharimousavi, *Modified Rindler acceleration as a nonlinear electromagnetic effect*, 1212.2159
- Mustapha, Hellaby, Ellis, *Large Scale Inhomogeneity Versus Source Evolution – Can We Distinguish Them Observationally?*, gr-qc/9808079
- De Cesare, Oliveri, *Backreaction of scalar waves on black holes at low frequencies*, 2305.04970
- Ransford, Walsh, *Norms of polynomials of the Volterra operator*, 2206.09947
- Marsa, Choptuik, *Black Hole–Scalar Field Interactions in Spherical Symmetry*, gr-qc/9607034
- An, Lim, *Trapped surface formation for spherically symmetric Einstein-Maxwell-charged scalar field system with double null foliation*, 2005.04090
- Luk, Oh, Yang, *Dynamical black holes with prescribed masses in spherical symmetry*, 1702.05717
