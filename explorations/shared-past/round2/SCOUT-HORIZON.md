# Does a horizon limit which causes outsiders can ever establish?

29 December 2026 · Claude, scout for line 4 of [round two](../ROUND2.md) · [script](scout_horizon.py), about 15 seconds. No referee and no specialist has read this. Units ħ = c = 1 and Heaviside–Lorentz charge unless shown.

**Verdict: DEAD as a limit on causal influence.** A horizon records the *long-range field* of the alternatives, not the influence. Alternatives with equal outside fields leave it no record at first order, so no universal limit exists. The general statement that survives, "outsiders lose exactly what the interior could learn", was already published. In our universe the effect is negligible for anything a laboratory could hold.

**One side result is alive, off this line.** Outside a Schwarzschild black hole the soft noise tangential to the hole equals that of a uniformly accelerated laboratory with the same proper acceleration. It is exact, at every radius, for light and for gravity. A 1998 paper concluded there was no such equality for electric charges. It asked about a different quantity. This doesn't meet the programme's bar.

## 1. What is published (papers opened)

⟨N⟩ is the expected number of soft quanta in the difference field. Visibility is exp(−⟨N⟩/2), which for two equal alternatives is the gap G.

| Source | What it has | Our check |
|---|---|---|
| [Danielson, Satishchandran, Wald 2205.06279](https://arxiv.org/abs/2205.06279), unnumbered displays near the end | T_D ~ ε₀ħc⁶b⁶/(G³M³q²d²), and ħc¹⁰b¹⁰/(G⁶M⁵m²d⁴) for gravity | Its 10⁴³ years for an electron at 1 au: we get 4×10⁴². Its 10 µs for the Earth: 21 µs. **Its "5 minutes" at b = 6GM/c² does not follow from its formula**, which gives 63 days for one solar mass, 1 m and one electron charge |
| [DSW 2301.00026](https://arxiv.org/abs/2301.00026), §4 | de Sitter: T_D ~ ħε₀R_H³/(q²d²), and ħR_H⁵/(Gm²d⁴) | Scalings agree with ours |
| [Gralla, Wei 2311.11461](https://arxiv.org/abs/2311.11461) | Overlap exp(−CκT/2), with C an integral of the horizon field. Closed form for *radial* splitting, `Cschw` | Our mode sum matches it to four figures at r = 6M. They compare only the near-horizon limit with Rindler |
| [Wilson-Gerow, Dugad, Chen 2405.00804](https://arxiv.org/abs/2405.00804) | Electric noise for acceleration a: (Ω³+a²Ω)/6π × [coth(πΩ/a)+1]; zero-frequency value a³/6π² | Reproduced |
| [Li 2501.00213](https://arxiv.org/abs/2501.00213) | de Sitter N = q²d²T/(6π²L³), and 2m²d⁴T/(15π²L⁵) for gravity | First agrees. The second uses its own field normalisation. Ours, fixed by the quadrupole formula, is (4/5π) G QᵢⱼQᵢⱼ H⁵T |
| [Biggs, Maldacena 2405.02227](https://arxiv.org/abs/2405.02227) | Any warm lossy body does the same | So a horizon is one unheld record among many |
| [DSW 2407.02567](https://arxiv.org/abs/2407.02567), §4 | Local description. A star with the same outside metric gives no such decoherence, nor does an ordinary thermal bath | Used below |
| [Danielson, Kudler-Flam, Satishchandran 2501.04773](https://arxiv.org/abs/2501.04773) | Best continuation *after* a given time, for a given past | It doesn't minimise over the whole history |
| [Danielson, Kudler-Flam, Satishchandran 2512.20754](https://arxiv.org/abs/2512.20754), §§2.2–2.3 | Exterior channel decoherence *equals* interior channel information, for any exterior experiment, and never decreases | **This is round one's "unheld record" statement for horizons. KNOWN** |
| [Biggs 2605.23880](https://arxiv.org/abs/2605.23880) | Close enough to extremality the late rate vanishes | Even "every black hole does this" is false |
| [Belenchia and others 1807.07015](https://arxiv.org/abs/1807.07015) | Flat space: N ~ (Q/T²)². Avoid it by going slowly | Exact constant below |
| [Mari, De Palma, Giovannetti 1509.02408](https://arxiv.org/abs/1509.02408) | Testing a superposition needs a least time, proportional to its mass or charge times d | A minimum time for the test is KNOWN in kind |

**False against true decoherence.** In flat space the static field held by nobody looks like a record, but a slow recombination takes it back. The time held doesn't matter. This is Unruh's "false decoherence", as cited in 2501.04773; we did not open Unruh's own paper. So the dressed field at infinity is not a permanent record.

## 2. Two precise claims

### Claim A: a floor no protocol avoids, and what it really is

Let two alternatives have definite dipole (or quadrupole) histories with difference p(t) (or traceless Qᵢⱼ(t)). Suppose the difference reaches p, or Q, at least once. The laboratory sits at the centre of de Sitter space with rate H. For the electric case it may instead have constant acceleration a, replacing H by a. No outside absorber or other charge is used. Then, for **every** history,

$$\langle N\rangle\ \ge\ \frac{p^2H^2}{12}\quad\text{(light)},\qquad \langle N\rangle\ \ge\ \frac{9\pi}{20}\,G\,Q_{ij}Q_{ij}\,H^4\quad\text{(gravity)},$$

and an explicit smooth history attains it. So G ≤ exp(−⟨N⟩_min/2), however slow and clever the protocol.

*Status: PROVED in linear theory, by the author, unrefereed.* Take ⟨N⟩ = ∫dω/2π W|p̂|² with W = ω(ω²+H²)coth(πω/H)/6π. For gravity W = (G/5)ω(ω²+H²)(ω²+4H²)coth(πω/H). By Cauchy–Schwarz the least cost of passing through p is p²/∫dω/2π W⁻¹. The integrals of tanh(πx)/[x(x²+1)] and tanh(πx)/[x(x²+1)(x²+4)] are 4 and 8/9. In flat space W ∝ ω³, the integral diverges and the floor is zero. An inertial thermal bath also has zero floor. A second numerical route, trial histories in time, gives 0.0834 or more with the predicted best history at 0.08333.

**Why: a horizon is a deadline.** The map t′ = (2/H)tanh(Hτ/2) turns the eternal de Sitter observer into a flat-space observer who lives for 4/H. The flat floors for total duration T are 4p²/3T² and (576π/5) G Q²/T⁴. They equal the horizon floors at exactly T = 4/H, or 4c/a for constant acceleration. The map itself is KNOWN: [Martinetti and Rovelli](https://arxiv.org/abs/gr-qc/0212074) give such an observer the temperature 2ħ/(πk𝒯), which at 𝒯 = 4/H is the de Sitter value, and [Tian](https://arxiv.org/abs/gr-qc/0504040) links the two. We found no earlier statement of the floors. A deeper search is needed before saying more.

### Claim B: these limits apply to every influence carried by relative phase. FALSE

See the next section.

## 3. Kill test

**Slowness does not evade Claim A. Four other things do.**

1. **Equal outside fields.** Take two concentric uniformly charged shells of radii R and R+d, centred on the laboratory, with equal total energy. Outside the larger one the fields are identical, by Gauss for light and by Birkhoff's theorem for gravity in de Sitter space. That stays true while the shells move. So ⟨N⟩ = 0 at first order, for any d, any time and any phase influence between them. This alone kills a universal limit in d, T, D and M. Next to a black hole the background is not round, and second-order tidal response remains. We did not calculate it.
2. **Compensation.** Move other charges or masses so the total low multipoles agree. A shift of a total dipole matters, a shift of one particle need not.
3. **Closely spaced signs.** A horizon hides the influence only if it can tell the *sign class*. With 16 alternatives and an end-to-end ⟨N⟩ of 11, the gap is 0.44 for a halves pattern but 0.993 for alternating signs.
4. **For light, a cage.** Radiation caught by something the observers hold is no longer unheld. Nothing comparable exists for gravity.

**Numbers.**

| Case | Result |
|---|---|
| Our future horizon (H₀ = 67.4 km/s/Mpc, Ω_Λ = 0.685) | R_H = 1.66×10²⁶ m. The deadline 4/H is **70 billion years** |
| One electron charge, separation d | floor (π/3)α(d/R_H)², at most about 0.008 even extrapolated to d = R_H. About 16 charges are needed to reach ⟨N⟩ = 2 |
| Gravity, ⟨N⟩ = 2 | (QᵢⱼQᵢⱼ)^½ = 7×10⁴⁴ kg m², about the Planck mass times R_H² |
| 1 kg over 1 m | floor 3×10⁻⁹⁰ |
| Earth over its own radius | floor 1.5×10⁻¹³ |
| Sun over its own radius, uncompensated | floor 2×10⁶, so never recombinable that way |
| Electron over 1 m, laboratory at 9.81 m/s² (Rindler) | floor 9×10⁻³⁵; the held rate takes 5×10³⁴ years to reach ⟨N⟩ = 1. This is for true uniform acceleration. The Earth has no horizon |
| Electron over 1 m, 1 au from a solar-mass hole | 4×10⁴² years by the DSW estimate |
| Far black hole, tangential splitting, low-frequency model | floor about 0.064 p²g², against 0.083 p²a² for Rindler. NUMERICAL |

**Durable records against a joint test.** Holding the separation for a time T adds p²H³T/6π² to the floor. That is DSW's rate, so the trade-off is KNOWN apart from the constant offset. It concerns how far apart the alternatives sit, not whether an address can be read. A readable record can be field-neutral, so no trade-off follows for round one. No order relation becomes undefined at any scale.

## 4. The surprise: an exact equality

> **Update, 29 December 2026.** Now [derived in full](WHY-HORIZON.md), [found again blind](BLIND-HORIZON.md) and [refereed](REVIEW4.md). It holds for a charge split along the sphere. It does not hold for a single mass, only for the trace-free part of the tide.

While checking coefficients, two numbers agreed that needn't.

**Statement.** Take a static laboratory at radius r outside a Schwarzschild hole in the Unruh state, with proper acceleration α = M/(r²√(1−2M/r)). Look at the zero-frequency noise, per unit proper time, of the field component of helicity ±s about the radial direction: the field itself (s = 0), the electric field along the sphere (s = 1), the trace-free tidal field along the sphere (s = 2). It equals the noise for uniform acceleration α in flat space, **at every radius**. So a tangential charge splitting decoheres at exactly q²d²α³/6π² quanta per unit time.

* **s = 0: KNOWN**, [Higuchi, Matsas and Sudarsky](https://arxiv.org/abs/gr-qc/9806093).
* **s = 1: PROVED, by the author, unrefereed.** The field of a unit charge on the horizon is E = (1/2Mr)[1 − r(r−2M)/(r−M−Mμ)²] in Gaussian units. Half the integral of E² over μ is 1/(3r³(r−2M)). In the Gralla–Wei formula this gives (2/3π)p²α³ exactly, the Rindler rate. NUMERICAL: ratio 1.00000 from r = 2.2M to 1000M. *Radial* splitting fails: the ratio runs from 1 at the horizon to 4 far away.
* **s = 2: derivation sketched, needs a referee.** The static modes are Q_l^{(s)}(z), z = r/M − 1. Page's low-frequency absorption formula, used from memory, gives weights 2l+1. Then Σ_{l≥s}(2l+1)[d^sQ_l/dz^s]² = c_s/(z²−1)^{2s+1}, with c = 1, 4/3, 64/5. Dropping the modes l < s is exactly what makes it a single power. That fixes the α⁵ law at every radius. The coefficient from known far-field tidal absorption, (4π/45)r_s⁶ω⁴, matches the flat one, 4/5π.

**Why it matters, modestly.** [Crispino, Higuchi and Matsas](https://arxiv.org/abs/gr-qc/9804066) found that a static charge's total response is finite outside a hole and infinite for uniform acceleration. They concluded that "there seems to be no deep physical principle behind the result for the scalar case". [Brito and co-authors 2603.09948](https://arxiv.org/abs/2603.09948) extend that to a point mass, and their summary table lists no equality for light or gravity. Both are right about the total response, which includes a potential with a long-distance divergence. The equality returns for the tangential field strengths. It also explains the b⁻⁶ and b⁻¹⁰ laws: far away they are g³ and g⁵, with g = GM/b².

**Limits.** It is not an equivalence principle for laboratories. A star with the same outside metric has none of this noise. It holds at zero frequency only, and the scalar version already fails for charged holes according to the table in 2603.09948.

## 5. Verdict and what next

| Item | Verdict |
|---|---|
| Universal limit on which causes can be established | **DEAD.** Equal outside fields evade it |
| Horizon as unheld record capping the gap | **KNOWN**, 2512.20754 |
| Protocol-independent floor, "a horizon is a deadline of 4/H" | **ALIVE, small.** A closed form that people working on horizon decoherence could quote. Few others |
| Tangential soft noise equals uniform acceleration, s = 0, 1, 2 | **ALIVE, small to medium.** For people working on static sources in Hawking radiation, and on DSW decoherence |

**What this rules out for round one.** Physics doesn't supply a universal lock through horizons. Any limit of this kind must name the record: here, total charge or mass multipoles seen from outside.

**First decisive calculation.** Compute the s = 2 rate outside Schwarzschild from the tidal field on the horizon, without Page's formula. If the ratio to (4/5π)Gα⁵QᵢⱼQᵢⱼ differs from 1 at r = 4M, that half is dead. Then try the rotation axis of Kerr and a charged hole, to learn whether the cause is a hidden conformal map or an accident of Schwarzschild. Before that, someone else should search the Higuchi–Matsas–Crispino citations in full.

**Leaves open.** Does one map explain the equality for all three spins, as t′ = (2/H)tanh(Hτ/2) explains the floor? What is the leading decoherence of alternatives with identical outside fields?

## Searches, 29 December 2026

* **This repository:** "Danielson", "soft radiation", "soft hair", "false decoherence", "horizon", "decoherence" in `registry/` and `explorations/`. Earlier notes cite DSW as background only.
* **arXiv listing search:** black holes or Killing horizons with decoherence and superposition; soft photons or gravitons with decoherence; de Sitter with decoherence; finite-lifetime observers and diamonds; static charges and sources with Hawking radiation; optimal which-path radiation; causal structure with decoherence.
* **Web search:** limits on observers from horizon decoherence; universal de Sitter bound; least decoherence over all histories; Schwarzschild against Rindler for dipoles.
* **Not searched:** Zenodo, GitHub, theses, and full citation lists. The two live items need those before any claim of novelty.
