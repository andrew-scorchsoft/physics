# D391 reverse: count the states instead of sewing the dilaton

1 January 2027 · Claude, separate agent. No specialist and no second agent has checked this. Run `python -B check_reverse.py` (about 10 s).

> **Correction after a hostile referee, same day ([REVIEW-COUNT](REVIEW-COUNT.md)).** The state count survives. The step from it to the
> four-photon amplitude does not stand on H1–H4. Two conditions were missing: the string functional must equal the trace with absolute weight
> one (the fugacity model fails *that*, not H1 or H3), and the map from constant flux to the hard amplitude must have no relative √g term.
> Given the rest, the second condition is equivalent to c_half = 0. So this page reduces the problem to a contact calculation. It is not
> independent evidence that c_half vanishes. Read literally, H4 also gives a 1/y term that D379 forbids, so "E = 0 through D379" below mixes two
> incompatible readings. The original text is kept.

**Verdict. c_half = 0, CONDITIONAL on H1–H4 below.** Through D379, which has its own hypotheses, that means E = 0. It is not a proof that the physical coefficient vanishes. The route uses no dilaton source, marked sewing or proper-time cut. It does not need D379's common axion-dilaton background. It does need a weaker cousin of it, at one fixed coupling (H4).

What is new to this folder is that an integer replaces two of D367's inputs. D367 needed an exact off-shell charge of the string measure (I2) and regular vertices with integer powers of g (I4). Here the charges are ordinary supercharges acting on states, and the normalisation is a number of states. This meets no bar: c_half is still open.

## 1. What the older direct routes lacked

| Route | Why it stopped |
|---|---|
| A. Field redefinitions (D295, D309, D312, [ONSHELL](../d367-onshell/ONSHELL.md)) | In the polynomial class three numbers survive, (p₀,p₁,p₂), fermions included. D312's transfer conditions are **not** discharged. R² and D²RF² fix them only if closed legs carry no correction c; otherwise −2c/3 is left ([REFEREE](../d367-onshell/REFEREE.md)) |
| B. Constant flux ([PROOF](../d367/PROOF.md)) | Supersymmetry allows ε√g(F·F)²/g². It needs I2 and I4 |
| C. S-duality | SWY §5: a separate D-term φφ̄D⁴F⁴ exists, so modularity does not fix the coefficient. Not pursued |

I took B and changed what carries the load.

## 2. The argument

Put the D3 at a point on a transverse circle and T-dualise ([D0-DUAL](../d358/D0-DUAL.md)). Charge one becomes the one-D0 sector of a D4 with constant flux f, traced over a Euclidean circle β, with b = βM₀ = 2πy.

**Two sets of charges. NUMERICAL (32×32 matrices).** The fluxed D4 keeps 16 supercharges. On the D0 they split 8+8:

    broken:    {Q,Q} ∝ E + M₀,       preserved:  {U,U} ∝ E − M(f),       M(f) = M₀(1−f²)/(1+f²).

At momentum P the same matrices give E = M₀[−f²/(1+f²) + √((1+f²)⁻² + P²/(M₀²(1+f²)))]. All of it is even and analytic in f.

**Stripping θ needs no measure.** E + M₀ > 0 on every charge-one state. So the eight Q are an exact Clifford algebra, and the space factorises as (16 states)⊗(relative space). No collective-coordinate Jacobian enters.

**The count.** Let I(f,g) be the trace of (−1)^F exp(−β(E−M(f))) over the relative space at P=0. Away from surface terms it does not depend on β. At f≠0 the D0 binds with a gap to escape, so β→∞ counts bound multiplets:

    I(f,g) = 1  for every f≠0 and every g.

So no flux dependence is left in I as f→0, in particular no quartic term. The constant-flux θ⁸ function is then

    𝓕(f,y) = J(f²,1/b) exp(−bM(f)/M₀).

J is the integral over four momenta with a power of E+M₀. Four is even, so J has only integer powers of 1/b. **PROVED** given I=1. The script does the integral exactly: the quartic response is 1+n₁/b+n₂/b², with no b^(−1/2) and no logarithm.

Hence the constant-flux half-order vanishes. So do all rows, p₀=p₁=p₂=0: the three insertions r, χ² and r³ move I by linearly independent functions of flux.

**What it excludes that supersymmetry does not**

| Allowed by the charges | Why it fails |
|---|---|
| ε√g(F·F)²/g² (D367 ATTACK) | Changes I, or the central charge |
| Fixed weight h(y∞)=1+β/√y∞ ([COMPARISON](../d379/COMPARISON.md) §6) | I would be h, not an integer |
| D313's hidden insertion z(r/2−1/r) | p=(0,−1,1)≠0 |
| D365/D367 leg factors | They do not enter this row |

The second line matters most. That fugacity passes factorisation and every fixed-vacuum Ward identity.

## 3. Checks on the actual light system

* **The integer, with absolute normalisation.** Take the D0–D4 Hamiltonian of [Sethi 2612.45589](https://arxiv.org/pdf/2612.45589) (2.4). Its β→0 trace is

      β/(2π) · (2πβ)^(−9/2) · ∫d⁶x d⁴q (βy)⁸ exp(−βx²y²/2−βy⁴/8) = 1,

  exactly and with no free constant. With flux, y⁴/4→|W−ζ|² and it stays 1 for every ζ. The L² index is 1 (Sethi §1, citing Sethi–Stern). The β→0 and β→∞ values agree, so the light continuum contributes nothing. The value 1 is KNOWN ([Dorey–Hollowood–Khoze](https://arxiv.org/pdf/hep-th/0011247) (1.12), (2.57)).
* **Against protected amplitudes.** One state per charge n with winding weight 1/d gives Σ_{nd=k}1/d. That is the exact instanton series of R² and D²RF² in [LSWY](https://arxiv.org/pdf/1503.02077) §§3.2–3.3, with no half-order. It agrees with p₀=p₁=0. This is a consistency check, not a proof.
* **Leading size.** [SOURCE](../d367/SOURCE.md) §4 already gets 4π⁴ from one multiplet. I did not repeat it.

## 4. The cut, and a case where the method finds a half-order

**Fixed cut.** For the leading light density, the integral over |χ|²<h leaves −40/h³+168s²/h⁵−432s⁴/h⁷+…, where s is the flux mismatch. The series is uniform for |s|<h. So flux derivatives at zero commute with h→∞, and the four-source row converges as |χ|^(−14). **PROVED** for this density. No fixed cut enters the final formula.

**Surface terms in general.** The current at infinity needs all eight relative λ. It carries two. The rest come from λ²∂H and λ⁴∂²H, where H is the harmonic D0–D4 metric, unique for eight charges with Spin(5) ([Diaconescu–Entin](https://arxiv.org/pdf/hep-th/9706059), abstract). The flux through radius R is R⁻⁵ for D0–D4 and R⁻⁶ for D(−1)–D3. Those match the exact results, −40/h³ here and R⁻⁵ in [BOUNDARY](../d367/BOUNDARY.md) §1. This is counting at large distance, with no expansion in α′. It avoids the R^(2n−6) growth that stopped D367 beyond first order.

**Control.** With four supercharges in R³ the same count gives R⁰. [Pioline 1501.01643](https://arxiv.org/pdf/1501.01643) (3.38) then has bound states plus continuum equal to −q(1+erf(θ√β)), which has odd powers of √β. I rebuilt it from phase shifts. So exact charges alone do **not** forbid a half-order, and a physical counterexample would look like this. It needs an escape channel whose interactions fall as slowly as that.

**Search for one.** By the same count, a photon leaving the bound D0 gives R⁻⁸ and a bulk particle R⁻⁹ or faster. I found no marginal channel. That is counting, not an S-matrix calculation.

## 5. The conditions

* **H1, trace.** The one-D0 trace is defined for a dual circle longer than the Hagedorn length. Its value is real-analytic in the radius, so the constant 1 continues to the decompactified D3. The continuation replaces the objection in [WINDOW](../d363/WINDOW.md) that string states never decouple at short β.
* **H2, infinity.** Every escape channel has the decay used in §4, including soft photons and bulk particles. Tested for D0 escape, counted for the others.
* **H3, one multiplet.** One bound state at small f≠0, with mass equal to its central charge. An index of 1 in the light system supports it.
* **H4, source.** At fixed y, the hard eight-derivative charge-one coefficient is the quartic flux response of the θ⁸ trace. [SOURCE](../d367/SOURCE.md) §§1, 3 derives this from four-point supersymmetry and momentum counting. It also needs 𝓕 to be four times differentiable at F=0 at fixed y, which the light density satisfies. It remains an effective-field-theory statement, not a string calculation.

**Is this D379's assumption in disguise?** Not the same one, but H4 is the open-string, fixed-y version of it: a constant photon background equals zero-momentum photon insertions. It says nothing about how amplitudes at different y are related. The fugacity model shows the difference. It satisfies H4, violates D379's common background, and is removed here by counting states (H1 and H3). Someone who rejects local matching altogether would reject both.

**Strongest objection.** H4 is untested where it counts. A prescription-dependent contact in the SWY mixed disks could make the sewn answer differ from the trace. Then E≠0 would be a statement about that prescription, and would have to be repaired before it was physical.

## 6. What it rules out, and what next

If H1–H4 hold, D367's open numbers q and p₂ are zero in the normalisation of the trace. So is the coefficient of any function of χ²/(g w̄w) in the integrated response. A nonzero value from the one-pair annulus would refute one of H1–H3.

**Not claimed: the 1/y term.** The script finds n₁=3, −1 or −5 for goldstino powers −4, 0 and 4. It is not fixed until the source map is known to order f⁴. D379 implies that the full charge-one coefficient is exactly harmonic, so its 1/y term is zero.

**Best next calculation.** Derive that source map, test it first on the R² and D²RF² rows, where every power of 1/y is known, then compute n₁ for four photons. A nonzero n₁ would refute D379 or H1–H4. It needs no annulus.

**Correction to our own note.** SOURCE §4 conjectured a factor (1+f²)² from a kinetic mass A/(1+f²). In closed-string coordinates the state has E = M(f)+P²/(2M₀)+…, so that factor cancels at leading order. The conjecture is not supported.

Opened: SWY §5; LSWY §§3.2–3.3; Pioline §3 and App. A; Sethi §§1–3; Dorey–Hollowood–Khoze §§1–2; Diaconescu–Entin abstract and §1. No full prior-art search was made, so no priority is claimed.
