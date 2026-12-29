# Why soft noise along the sphere of a black hole equals uniform acceleration

29 December 2026 · Claude · follows [SCOUT-HORIZON.md](SCOUT-HORIZON.md) §4 · [script](why_horizon.py), about 40 seconds. Written by one agent without seeing the parallel blind check or search. No referee and no specialist has read it. Nothing here is claimed as new. G = c = ħ = 1, Heaviside–Lorentz fields, "noise" is symmetrised and per unit proper time.

**Verdict: there is a real reason, in two parts.**

1. **A hidden map.** At zero frequency, the part of a field with helicity ±s about the radial direction obeys the same equation outside a round hole as it does around a point in hyperbolic space H³. Uniform acceleration lives on exactly H³ × time, where every point is alike. So the noise must be a fixed number times [own pull of the horizon]^(2s+1).
2. **The vacuum Einstein equation.** Outside Schwarzschild nothing but the horizon pulls, so "own pull of the horizon" is the whole proper acceleration.

Charge, spin and a cosmological constant break the equality. The law in part 1 predicts by exactly how much for charge, and on the axis of a spinning hole. Those predictions passed.

> **Corrections, 29 December 2026.** [A separate referee](REVIEW4.md) redid the identity, the mode weights and the absolute constants for light and gravity. The law stands for all three spins. These statements below do **not**:
> * **FALSE:** "A charge or *mass* held split along the sphere…" It is true for a charge. A single split mass also feels the radial tide, and far away its rate is 1.3 to 10 times the uniform value, depending on how it is moved and held. For gravity the true example is a bar that points east in one branch and north in the other.
> * **FALSE:** "a non-turning lab on the axis fails the equality even at the horizon." The lab in that calculation is fixed to the distant stars, so it turns relative to its own gyroscopes. One that keeps to its gyroscopes recovers the equality at the horizon.
> * For a charged hole, "light" always means a *test* field. Real light mixes with gravity there.
> * With two holes and a smooth outer axis, the ratio between them is 28.5, not 31.
> * "Up to 4 times" for radial splitting is for charge only. For a mass it reaches 36 in one way of holding the laboratory.
> * The map to H³ is shown only for s = 0. The review gives the line needed for s = 1 and 2.
> * **Credit.** Teukolsky's 1973 Caltech thesis, Part VI(a), already has the exact sum over modes for the drag on a scalar charge held outside a hole, at every radius, and every ingredient for an electric charge. He printed only the far limit for the electric case. So for s = 1 what is added here is the closed form, its reading as noise, and the link to uniform acceleration ([search](SEARCH-HORIZON2.md)).
> * No author "asked for this". They left open whether something deeper lies behind the scalar case.

## 1. The identity (PROVED)

Let z > 1, integer s ≥ 0, and let p be real (p = 0 now, needed for spin later). Put

* d_l(μ) = ((1+μ)/2)^s P^{(0,2s)}_{l−s}(μ) for l = s, s+1, … (the rotation function d^l_ss). These are a complete orthogonal set on [−1,1] with ∫d_l² = 2/(2l+1).
* K(μ) = (1+μ)^s (z−μ)^{−s−1−ip}, and x = 2/(z+1).

**Step 1, coefficients.** Let I_l = ∫K d_l dμ and n = l−s. By Rodrigues' formula, (1+μ)^{2s}P_n^{(0,2s)} = (−1)^n/(2^n n!) D^n[(1−μ)^n(1+μ)^{n+2s}]. Integrate by parts n times; the boundary terms vanish:

I_l = 2^{−l} (s+1+ip)_n/n! ∫(1−μ)^{l−s}(1+μ)^{l+s}(z−μ)^{−l−1−ip} dμ.

Put μ = 2t−1, so z−μ = (z+1)(1−xt). Euler's integral gives

I_l = 2^{l+1} (s+1+ip)_n (l+s)!/(2l+1)! · (z+1)^{−l−1−ip} · F(l+1+ip, l+s+1; 2l+2; x).  (1)

**Step 2, the same for Q_l.** Neumann's integral Q_l = 2^{−l−1}∫(1−μ²)^l(z−μ)^{−l−1}dμ, differentiated s times, gives by the same substitution

(−1)^s d^sQ_l/dz^s = 2^l (l+s)! l!/(2l+1)! · (z+1)^{−l−s−1} · F(l+s+1, l+1; 2l+2; x).  (2)

At p = 0 the two F are equal, because F(a,b;c;x) = F(b,a;c;x), and (s+1)_n = l!/s!. So I_l = (2/s!)(z+1)^s (−1)^s d^sQ_l/dz^s. Written as an expansion:

**Σ_{l≥s}(2l+1) (−1)^s Q_l^{(s)}(z) d_l(μ) = s! (1+μ)^s / [(z+1)^s (z−μ)^{s+1}].**  (3)

**Step 3, Parseval.** Σ(2l+1)|I_l|²/2 = ∫|K|² = ∫(1+μ)^{2s}(z−μ)^{−2s−2}dμ. With w = (1+μ)/(z−μ), dw = (z+1)dμ/(z−μ)², this is

∫₀^{2/(z−1)} w^{2s}dw/(z+1) = 2^{2s+1}/[(2s+1)(z+1)(z−1)^{2s+1}].  (4)

Combining,

**Σ_{l≥s}(2l+1)[d^sQ_l/dz^s]² = c_s/(z²−1)^{2s+1}, with c_s = 4^s (s!)²/(2s+1).** ∎

So c = 1, 4/3, 64/5, 2304/7, … NUMERICAL check: s = 0 to 4 at z = 1.3, 3 and 40, to 15 figures. The case s = 0 is KNOWN and used by [Higuchi, Matsas and Sudarsky](https://arxiv.org/abs/gr-qc/9806093).

**What goes wrong with l < s (PROVED).** Differentiate Heine's 1/(z−μ) = Σ(2l+1)Q_lP_l and apply Parseval:

Σ_{all l}(2l+1)[Q_l^{(s)}]² = (s!)²/[2(2s+1)] · [(z−1)^{−2s−1} − (z+1)^{−2s−1}].

This is two powers, not one. It agrees at the horizon but is too big by a factor of order z^{2s} far away (1200 at z = 40, s = 1). Mathematically, helicity s harmonics d^l_ss don't exist for l < s. Physically, those terms would be the hole changing its charge, mass or momentum, which an outside dipole or quadrupole can't make it do.

## 2. The reason

**H³ in one line (KNOWN for s = 0).** Put z = coth χ. The static scalar equation outside the hole is the Laplace equation of dz² + (z²−1)dΩ². That metric is sinh⁻⁴χ times dχ² + sinh²χ dΩ², which is H³. With φ = sinh χ · ψ it becomes (Δ_{H³}+1)ψ = 0. This is exactly the static equation for uniform acceleration, because the Rindler wedge is N²(−dt² + H³) and H³ × time has curvature −6. The horizon is the boundary sphere of H³, and spatial infinity is one ordinary point, χ = 0. [Hui, Joyce, Penco, Santoni and Solomon](https://arxiv.org/abs/2105.01069), appendix A, give this map to H³ (Euclidean AdS₃), including the mass term. They use it to explain vanishing Love numbers and don't mention acceleration. In [Frolov and Zelnikov](https://arxiv.org/abs/1412.6719) a related map goes to AdS₂ × S² and gives the static Green functions. So the point-source Green function is sinh χ sinh χ′/(4πd sinh σ), σ being the H³ distance.

**The Poisson kernel test: passed, for every s (PROVED).** Let P = 1/(cosh χ − sinh χ μ), the kernel of H³ for a source a distance χ along the axis. Let μ′ be the direction to the same horizon point as seen by an observer at the source. Then dμ′ = P²dμ and 1+μ′ = (1+μ)e^{−χ}P, and the right-hand side of (3) is

**s! · (sinh χ)^{2s+1} · P(μ) · (1+μ′)^s.**

In words: *seen from the source, the imprint on the horizon is always the same pattern, the lowest allowed multipole (1+μ′)^s (P is only the change of area element). Moving the source only changes the scale factor (sinh χ)^{2s+1}.* Squaring and integrating over the horizon gives c_s (sinh χ)^{4s+2}, which is the identity. The sum over l is just that one multipole viewed off-centre.

### Theorem (own-pull law)

Let the hole have r²f = (r−r₊)(r−r₋), with half-gap d = (r₊−r₋)/2 > 0 and z = (r−M)/d. Let N = √f be the redshift, and define the horizon's own pull at r by

**α_H = κA_H/(4π r² N) = d/(r²N).**

In the Unruh state the zero-frequency noise of the helicity ±s field at a static point is

**S_s(0) = C_s α_H^{2s+1}, where C_s α^{2s+1} is the value for uniform acceleration α.**

It holds for s = 0 (scalar) and s = 1 (test light, electric field along the sphere) for any charge |Q| < M, and for s = 2 (trace-free tide along the sphere) at Q = 0. The proper acceleration is α = (M−Q²/r)/(r²N), so **α_H = α exactly when Q = 0**, and then the noise equals that of uniform acceleration at every radius, for all three spins at once.

*Status.* s = 0: KNOWN, including the charged formula in [Castiñeiras and Matsas](https://arxiv.org/abs/gr-qc/0002072). s = 1, 2: PROVED here from standard linear theory, unrefereed.

*Proof.* **(a) Radial equation.** For source-free helicity-s fields the static Teukolsky equation is Δ^{−s}(Δ^{s+1}R′)′ = (l−s)(l+s+1)R with Δ = d²(z²−1). Only Δ enters. Differentiating Legendre's equation s times shows that R = Q_l^{(s)}(z) is the solution that decays far away. For test light with charge we don't need that equation: A_t obeys (r²A′)′ = l(l+1)r²A/Δ, and A = B/r turns it into (z²−1)B″ = l(l+1)B, so B = (z²−1)Q_l′. Then E along the sphere ∝ A/(rN) ∝ N Q_l′. In general the field seen by a static observer is N^s Q_l^{(s)}, one factor N per unit of boost weight.

**(b) Weights.** Noise at ω → 0 comes from waves leaving the past horizon. At ω → 0 they are totally reflected for these modes, so each has unit flux through the future horizon. That flux is a local integral over the horizon of |leading term of R|², with no l in it. For s ≥ 1, Q_l^{(s)} → (−1)^s ½(s−1)!(z−1)^{−s}, and for s = 0, Q_l → −½ln(z−1). Neither leading term depends on l. So all modes enter with one common constant, times the 2l+1 from the sum over m. For s = 2 a second route, unit-flux Regge–Wheeler modes X, avoids the horizon-shear formula. The flux and the helicity-2 projection each carry √[(l−1)l(l+1)(l+2)], which cancels, and the radial part is (rX)″/r². We checked symbolically that this solves the equation in (a). Electric and magnetic parts share the noise equally, in the hole and in Rindler alike, because static even modes are purely electric, static odd ones purely magnetic, and both have the same flux. The flux normalisation is that of [Martel and Poisson](https://arxiv.org/abs/gr-qc/0502028), the same for both parities.

**(c) Sum.** Restoring the overall N from proper time, S ∝ N·N^{2s}·Σ(2l+1)[Q_l^{(s)}]² ∝ [N/(d(z²−1))]^{2s+1} = α_H^{2s+1}, by section 1.

**(d) Constant.** As r → r₊ the sum is dominated by large l, that is by distances much smaller than the hole, where the geometry is Rindler and α_H/α → 1. So the constant is C_s. It is the same at all radii because (c) is exact. ∎

**Why the horizon's "own pull" is the whole pull.** In Schwarzschild N = e^{−χ} exactly: the redshift *is* the H³ distance. Equivalently ln N solves the same static equation as the field, which is the vacuum equation D²N = 0. Matter between the horizon and the observer spoils this.

**An even plainer reason for s = 0 (PROVED on the axis).** For a stationary, axisymmetric vacuum or electrovacuum spacetime use Weyl coordinates, in which horizons are rods on the axis and a static axisymmetric scalar obeys the flat Laplace equation. For any horizon κdA = dZ dφ. A source on the axis makes a field ∝ 1/distance, so

S₀(0) = (N/4π²) Σ_horizons ½∫_rod dZ′/(Z−Z′)² .

**Noise is the square of a 1/distance potential, and gravity is an inverse-square force.** In static vacuum each rod has mass ½ per unit length, so the sum is the pull itself. Equality then holds even for several holes in a line, if the observer is beyond them all. Between two holes the pulls subtract but the noises add, so it fails. The script gives 1.000 outside and 31 at one point between. This assumes a segment of axis without a strut, and each horizon in its own Unruh state. It also explains why four dimensions are special: in D dimensions the noise far away goes as distance^{−2(D−3)} and uniform acceleration as distance^{−(D−2)(D−3)}, which agree only at D = 4.

**Why radial components fail (PROVED for light).** The map multiplies the potential by a factor depending on r: A = B/r, where B is the H³ solution. Derivatives along the sphere don't touch that factor. A radial derivative does, giving B′/r − B/r². The second term has no counterpart in uniform acceleration. With q = ½ln[(z+1)/(z−1)] and S = 2zq − 2, in units of M,

radial noise / uniform = 1 + (3/2)(z²−1)²[S/r² − S′/r],

which rises from 1 at the horizon to 4 far away. It matches our mode sum and equation (151) of [Gralla and Wei](https://arxiv.org/abs/2311.11461) to nine figures. In general only helicity ±s components obey an equation that sees nothing but Δ. We did not compute the radial tide.

## 3. Predictions, made from the reason and then computed

| Case | Prediction | Outcome |
|---|---|---|
| Charged hole, scalar | noise/uniform = d/(M−Q²/r) | **PASSED**, and KNOWN in gr-qc/0002072. Modes integrated numerically agree to 2×10⁻⁶ |
| Charged hole, test light along the sphere | not equal; ratio is the **cube** of that | **PASSED** to 7 figures, e.g. 0.6794317 at Q = 0.6M, r = 4M |
| Schwarzschild, tide along the sphere | equal | **PASSED**, ratio 1.0000001 by the Regge–Wheeler route at r = 2.3M, 4M, 12M |
| Spinning hole, on the axis, scalar | own-pull law, so ratio = √(M²−a²)(r²+a²)/[M(r²−a²)]: 1 at the horizon, less than 1 outside | **PROVED** from the rods. Consistent with Gralla–Wei equation (113) |
| Spinning hole, on the axis, light and helicity-2 part | see below | **PASSED** to 8 figures |
| Five dimensions, scalar | fails, growing as r² | **PASSED**: 1.05, 1.9, 7.4, 81 at r/r_h = 1.05, 1.5, 3, 10. The failure is KNOWN: [Crispino, Higuchi, Matsas](https://arxiv.org/abs/gr-qc/0410139) |
| Schwarzschild–de Sitter, light along the sphere | fails: f/r² now has four distinct roots, so no map to H³. Fair comparison is (α²+H²)^{3/2}, exact in pure de Sitter | **PASSED**: ratio tends to 1 at each horizon, and falls to 0.92, 0.80 and 0.78 midway at 27H²M² = 0.3, 0.9, 0.9999. Against α³ it diverges midway, where α → 0 |
| Schwarzschild–de Sitter, scalar | fails | KNOWN for the conformal scalar: [Castiñeiras and co-authors](https://arxiv.org/abs/gr-qc/0308015). A minimally coupled scalar diverges, as its constant mode is not reflected (argued, not computed) |
| Broken at order ω²? | sooner, for the scalar | see below |

**The spinning hole, exactly.** On the axis only m = ∓s reaches a helicity ±s detector. The static mode has Teukolsky parameter p = sa/d = sΩ_H/κ, and its radial equation is that of H³ × time at *frequency* p. Formula (1) with p ≠ 0, and |K| in (4), which doesn't depend on p, then give at **every** radius

S_s = C_s α_H^{2s+1} · πp coth(πp)(1+p²) for s = 1, with a further factor (1+p²/4) for s = 2, and α_H = dN/Δ.

This is what a uniformly accelerated detector would read if it also turned about the direction of acceleration, at a rate α_HΩ_H/κ per unit proper time. So a non-turning lab on the axis fails the equality *even at the horizon*, where the hole's turning remains. PROVED for s = 1, by the argument above. For s = 2 it concerns the Teukolsky field Ψ₀, and passing from that to the electric tide alone needs a check we haven't made.

**Frequency.** NUMERICAL at r = 3M and 6M, Unruh state, w is the proper frequency.

* *Scalar:* broken already at **first** order in |w|. Waves from infinity add N²|w|/4π to the noise at leading order. Uniform acceleration has no odd term, and starts at (π²/3)(w/α)². At w = 0.1α and r = 6M the excess is 21.5% against 3.3%.
* *Light:* broken at order w². The coefficient of (w/α)² is 1+π²/3 = 4.29 for uniform acceleration, but 1.07 at 3M and 0.083 at 6M. Waves from infinity enter only at |w|³.

## 4. What it means physically, and its limits

**One true sentence.** In the slow limit, a charge or mass held split *along the sphere* outside a non-spinning, uncharged hole in vacuum loses coherence at a rate fixed by its proper acceleration alone. The rate can't tell the hole from a rocket, or a near small hole from a far large one.

It is not an equivalence principle:

* **One number only.** Turn the splitting to radial and the rate differs by up to 4 times. Comparing the two directions tells the lab where it is.
* **Slow means slow.** The hold must last much longer than 1/α. Far away that is r²/M, longer than light takes to cross to the hole. At any real frequency the noises differ, as above.
* **The state.** It is the Unruh state (a hole formed by collapse). In the Hartle–Hawking state the scalar equality fails, by an added Nκ/4π² (KNOWN). For s = 1 and 2 the zero-frequency result is unchanged: waves from infinity contribute as w^{2s+1}, and a thermal factor 1/w still leaves zero.
* **The horizon does it.** A star with the same outside metric gives none of this noise. What is measured is the horizon's pull, not local gravity, which the charged case shows directly.
* **Size.** Tiny for any laboratory; see the scout note.

**Who might care.** Authors on static sources and Hawking radiation asked for this. Of the scalar equality, [Crispino, Higuchi and Matsas](https://arxiv.org/abs/gr-qc/9804066) said "there seems to be no deep physical principle", and gr-qc/0002072 said that whether there is "something deeper behind it, remains an open question for us". The answer offered: yes, H³ plus the vacuum equation. Their electric result stands, since a single charge's *total* response isn't a helicity ±1 field strength. This is a step in a narrow field. It doesn't meet the programme's bar.

**What would change our mind.** A direct calculation of the s = 2 tidal noise from the metric at r = 4M that differs from C₂α⁵, or an error in the l-independence in (b).

## 5. Leaves open

1. Off the axis of a spinning hole, does the law survive with the local generator? Static modes with every m then contribute at different p, so H³ homogeneity no longer finishes the proof.
2. For light, does "noises add, pulls subtract" for several holes have an exact form? The rod argument here is for the scalar only.
3. For a charged hole, light and gravity mix. Do the true coupled modes follow the own-pull law?

## Papers opened, 29 December 2026

All those linked above, by abstract and the sections used. Also searched on arXiv: static sources with Hawking radiation, horizon decoherence with hyperbolic space or Rindler, Copson solution, near-zone symmetry. We found no earlier statement of the s = 1, 2 equality or the own-pull law for light, but this was a short search and a full one is being done separately. [Near-zone symmetries of Kerr](https://arxiv.org/abs/2203.08832) and [Berens, Hui, Sun](https://arxiv.org/abs/2212.09367) were searched only for the terms "hyperbolic" and "conformally". The Teukolsky equation, horizon-flux locality and Weyl rod facts are textbook, used without opening a source.
