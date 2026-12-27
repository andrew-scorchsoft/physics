# Hostile referee: attempts to break Gravity 24–28

Revision 8bd36e0. File references are relative to `explorations/horizon-information/manuscripts/`.

**Result.** I could not break any theorem, proposition or corollary as stated. No object I built meets every stated hypothesis and violates a conclusion. What does move is the meaning of several "sharp" numbers. Four of them change under a harmless change of reading time, clock normalisation, slice or integration constant. The largest effect is in Gravity 27: the pulse that nearly attains the constant 4k² has a gained mass about 60 times larger a few horizon radii of time after the cutoff (d = 1000 r_h).

Outcomes: BROKEN, WORDING BROKEN (theorem true, but a reader of the headline would be misled), SURVIVED, NOT TESTED. "Hand" means I rederived the proof line by line. "Num" and "sym" mean a numerical or symbolic check. A hand check is not a certificate.

## Every claim, and the strongest attack

| Claim | Strongest attack tried | Outcome |
|---|---|---|
| **G27** Lemma 1, mass and tube (`body.tex:138`) | Rays escaping to infinity in the past; Einstein equations rederived (sym) | SURVIVED |
| Lemma 2, redshift (`:151`), and extension through the cutoff (`:182`) | Order-one ratios E/λ² and long times; sign of μ when δq ≠ 0 | SURVIVED (hand) |
| Theorem, reflected flux and delay (`:96`) | Large negative inner scalar, where h grows exponentially; unbounded preparation time; ray already inside at T; sign of the moving-endpoint term | SURVIVED (hand; no interior evolution run) |
| Corollary (`:109`) | Quantifier order in j, E, profile; c₀ so large that the premise is empty (vacuous, harmless) | SURVIVED |
| Prop., exponential bound (`:278`), and Schwarzschild form (`:321`) | Incident energy up to 11 r_h, wave trains, zero input | SURVIVED (hand, num) |
| Prop., polynomial bound (`polynomial.tex:7`) | M(T)=0, A=a, tube crossing the chosen radius | SURVIVED (hand) |
| Prop., optimal power (`sharpness.tex:11`) | Compactness of support; reading after T | SURVIVED (the power −2 is robust) |
| Prop., (1+d/πr_h)⁻² bound and constant π² (`positive.tex:13`) | Signed input, energies of order r_h, near-extremal nonlinear drives | SURVIVED (hand, num) |
| Exact operator formula for ρ(d) (`positive.tex:64`) | Sign of ∂_rφ₀; c not equal to c₀; boundary term at infinity | SURVIVED (hand) |
| Theorem, compact support, 4k² (`compact.tex:144`) | Constant or higher-mode competitors; reading at T+Δ | Theorem SURVIVED. Its reading as "absorption of a compact pulse": **WORDING BROKEN** (H1) |
| **G28** Theorem, minimax rate (`signals/body.tex:64`), upper half | η=0, δ=0, h=h₀, s≠0, V≠0, inconsistent M̂, adversarial noise signs | SURVIVED (hand, num) |
| Same, lower half | Dominant energy, smoothness across u=0, h far above and equal to h₀, δ near η, exact V | SURVIVED (hand) |
| Corollary, L^q derivative budget (`:202`) | q=1 (reduces to the main rate), q=∞, q=2, δ>η | SURVIVED (hand) |
| One reading is not enough (`:168`) | Degenerate inputs (zero linear part) | SURVIVED, for a fixed input |
| Unknown gain; two applications (`comparison.tex`) | Direct substitution | SURVIVED |
| **G26** Theorem, radius threshold (`records/body.tex:54`) | R_b=R_N exactly; small C; mass positivity; past extension | SURVIVED (hand) |
| Theorem, critical rate (`:126`) | C→0, taper at the first zero of P, max of the two rates | SURVIVED (hand; three table rows reproduced) |
| Prop., bracket and expansion (`:183`) | Change of time normalisation | SURVIVED in the stated units. "Diverges inversely": **WORDING BROKEN** (H2) |
| Discrete-cut bound (`:258`) | Direction of each inequality | SURVIVED |
| **G25** Theorem, duration and fixed-law gap (`magnetic/body.tex:80`) | Laws with κ→1 or κ→0; field rescaling | SURVIVED (hand) |
| Same, as a limit on radial stretching | Nonzero integration constant m | **WORDING BROKEN** (H3) |
| Lemma, smooth extension; Theorem, sharpness and threshold (`:145`) | j near its limit; second root order; single law versus many | SURVIVED (hand) |
| Critical mass increment | Direct maximisation | SURVIVED |
| Theorem, loss bound (`:296`) | Non-monotone m(v); over-critical budget | SURVIVED (H5) |
| **G24** Theorem, rigidity (`clocks/body.tex:99`) | W=0 branch, k≠0 | SURVIVED (hand) |
| Theorem, width 2/H (`:126`) | Off-centre X_c; other slices | SURVIVED for flat slices. The number is slice-dependent (H4) |
| Black-hole completion | C=0, 0<C≤1, energy condition through the blend | SURVIVED (hand) |
| Prop., tolerance bound (`:237`) | Identity recomputed; small laboratories | SURVIVED (sym); empty for small laboratories (H6) |
| Theorem, no width limit without the wave term (`:277`) | Energy condition at R=b and beyond | SURVIVED (hand) |
| Prop., static receiver (`:339`) | Emitters of different energy; D′<1 | SURVIVED (hand) |

## Successes

### H1. The compact-pulse constant depends on reading the horizon at the instant the pulse stops

MINOR for correctness (the cutoff is stated), but the most consequential point here. CONFIRMED in the linear limit. `pulses/compact.tex:142–208`, abstract `body.tex:2`.

The limiting optimiser is g(t)=cos(k(1−t))−cos k. It ends at g(1)=1−cos k≈1.22, not at zero. The incident derivative is close to g/2, so it must fall from an order-one value to zero just before T. The horizon has not yet responded when M is read. Once it does, it gains an order-one contribution against a total of order 1/d.

I evolved the linear equation on Schwarzschild (units r_h=1; `g27_cutoff.py`). Entries are d²M(T+Δ)/I.

| d | Δ=0 | Δ=1 | Δ=2 | Δ=5 | Δ=30 |
|---|---|---|---|---|---|
| 100 | 97.8 | 325 | 455 | 567 | 580 |
| 300 | 86.2 | 795 | 1197 | 1540 | 1582 |
| 1000 | 79.9 | 2485 | 3850 | 5012 | 5155 |

(4k²=80.8. Doubling the grid at d=300 changes 86.2 to 86.6 and 1540 to 1539.) So within a few r_h the fraction for this pulse changes from order d⁻² to order d⁻¹.

Two consequences:

- **The near-optimal pulse has to shut off in a time much shorter than r_h²/d.** With a shut-off lasting one r_h, the value at Δ=0 is already 199, 393 and 1113 for the three durations. The infimum over long, slow pulses is reached only with a very fast final edge.
- **A fixed readout delay changes the constant.** If M is read at T+Δ with any fixed Δ>0, leading-order counting forces g(1)=0 as well. The minimum of ∫g′²/∫g² with g(0)=g(1)=0 and zero mean is 4π² (sin 2πt), so the constant would be 16π²≈157.9. The evolution gives 222, 180 and 165 at Δ=5–30, settling towards this. The upper half is supported numerically. I have not proved the matching lower half.

The power −2 is unaffected. With input allowed to continue, π² is also stable. For input whose energy flux, but not its field, vanishes at T, the same counting gives π² at Δ=0 and 4π² for fixed Δ>0. The paper says the cutoff matters (`body.tex:23`, `compact.tex:208`), yet attributes the 8.18 ratio only to "a cancellation of the incoming waveform". It should state the shut-off scale and the delayed-readout constant. The small-amplitude argument on a longer fixed interval carries this example over to the coupled equations.

### H2. The inverse divergence of the accretion rate is a normalisation choice

MINOR, CONFIRMED. `records/body.tex:2, 111, 183–195`.

m_v is a rate per unit advanced time v, fixed by the form of the metric. In de Sitter black holes no clock at rest reads v. The usual alternative (Bousso–Hawking) uses the static observer at the maximum of f, with dτ=√f_max dv. Near the limiting radius √f_max≈x_f/2, where x_f=1−ΛR_f². The capped rate in τ is then about A²/[2x_f(x_b−x_f)], minimised at x_f=x_b/2:

inf sup dm/dτ ≈ 2A²/x_b², not A²/(4x_b).

I checked this with the full comparison equation (`conventions_g24_g25_g26.py`), using the final hole's f_max. For y_b=2.8, 2.791 and 2.7902, x_b²·min/A² is 1.9994, 1.9999 and 2.0000, with the minimum at x_f/x_b=0.500. The exponent, the constant and the best final radius all change: in v the best completions approach R_N, in τ they stop halfway. The paper says v fixes the scale but not that the exponent depends on it.

### H3. The factor of three is not a limit on stretching

MINOR, CONFIRMED. `magnetic/body.tex:2, 11, 80`.

The abstract does fix an exact quadratic region. The opening question ("How long can a magnetic monopole support this?") and the boxed summary invite a wider reading. That reading is false. Keep the same law, charge and stress, and add any constant mass m>0, which is the free integration constant. The same family of clocks has growth L=√[y_f²+2m/r_f]/√[y_i²+2m/r_i], unbounded as r_f→0. For λ=0, b=1/2, R=0.333 and m=10⁻⁶, L is 2.93 at r_f=10⁻², 3.11 at 10⁻⁴, 8.98 at 10⁻⁶ and 84.7 at 10⁻⁸. Vacuum Schwarzschild already gives unbounded L. So the bound limits *exactly* de Sitter stretching. It holds approximately only down to r~m^{1/3}, where the radial tide stops being constant.

There is also a one-line reading of the threshold. Unbounded L forces r_i/b→1, where P→−1, while the matter conditions give P>−λ. This is the statement that a product dS₂×S² with such matter has H²<Λ. The paper cites the Nariai limit but does not say that the necessity half is this fact.

### H4. The width 2c/H belongs to flat slices

MINOR, CONFIRMED. `clocks/body.tex:126–160`.

The abstract is properly qualified, so this is a missing explanation, not an error. The condition |a(X−X_c)|<1/H found in the proof says that the rectangle lies inside the cosmological horizon of the comoving observer at X_c. With B=0, the matching radius is positive and strictly trapped on that whole static region. A static slice through the same region has supremal length ∫dZ/√(1−Z²)=π/H. The slice-independent statement is "the laboratory lies in one open static patch", and 2/H is the horizon diameter on a flat slice. The paper should say so. It makes the theorem easier to understand and less surprising.

### H5. An unstated hypothesis that turns out not to matter

EDITORIAL, CONFIRMED. `magnetic/body.tex:296–305`.

The loss theorem restates only 0≤m≤α²μ. Its proof uses m_v≥0, assumed 100 lines earlier. I tried oscillating m. The limiting bounds still hold, because the weight e^{−τ}αv̇ is decreasing, so Abel summation bounds its integral against dM between 0 and μ/(1+C). The exact finite-α lower bound does use m_v≥0. Restate the hypothesis.

### H6. The tolerance bound is empty for a small laboratory

MINOR, CONFIRMED. `clocks/body.tex:237–271`.

For k=0 and small ΔT and L, the bound permits a trapped match whenever ε exceeds about |Ḣ|ΔT divided by [2/H+2ΔT/(aHL)]. The required fractional accuracy in the Hessian, ε/H², therefore scales like the smaller of HΔT and aHL. The worked example uses a laboratory of Hubble size. For a one-light-year, one-year laboratory in our Universe the needed accuracy is of order 10⁻¹⁰. State this next to the ε=0.07 example.

## Attacks that failed and say something

- **G27, energies of order r_h.** I evolved the coupled system for I between 0.0014 and 11.3 r_h, d from 5 to 100. No run fell below max[e^{−d/4},(1+d/π)⁻²]. Near-extremal drives at d=30 give M/I=0.0139 for I=0.086 and 0.0197 for I=2.15, against a bound of 0.0090. At I=8.6 the fraction jumps to 0.52, so large amplitude raises absorption. At d=100 the values (about 0.0015) are not grid-converged, and one very oscillatory run failed.
- **G27, interior.** The growth of h(φ) for negative φ looked fatal. The weight D cancels it: log h ≤ 2φ² and |φ−φ₊|² ≤ x/8 leave D·h ≤ D₊(1+KE).
- **G28, edges.** My own inversion with s≠0, V≠0 and inconsistent M̂ gave errors at most 1.09(δ/h+ηh) in 36 random geometries, including η=0 and η=1.
- **G28, lower bound.** Exact V, the full radius on the null sheet and arbitrary waveforms do not separate the pairs. The ηh₀ pairs agree exactly. This term does need both sides set back by h₀, as the paper says.
- **G26, attainment.** Taking C→0 or removing the smooth taper changes nothing: the strict inequality comes from C>0.
- **G25, one law at λ≤1.** The gap Δ is strictly positive for every convex law.
- **Field equations.** Sympy confirms the mass and lapse equations in G27 and the exact divergence identity behind G24's tolerance bound.

## Not covered

No interior evolution of G27, no search for a counterexample outside spherical symmetry (none of the theorems claims one), no test of stability, and no priority check. K, E₀ and λ₀ in G27 and c, C, h_* in G28 are never computed, so no numerical experiment can falsify those statements at a given λ, E or δ. That limits their practical use, not their truth.

Scripts: `g27_cutoff.py` (about 30 s), `conventions_g24_g25_g26.py` (1 s), in this directory.
