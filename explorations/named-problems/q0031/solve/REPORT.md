# Q0031: is there a stable wave equation on a 4D causal set?

**Answer: on average yes, on one causal set no (in every case we could test).**
Five layers of neighbours beyond the nearest are enough to make the averaged equation stable, and four are not.
But the noise from a single random causal set makes the field grow anyway. The growth can be made slow. We found no way to switch it off.

> **The stable operator is KNOWN.** Three people published it before us, on Zenodo, without peer review: [Kaneko](https://doi.org/10.5281/zenodo.23091783) on 2 October 2026 (found numerically), [Khedayr](https://doi.org/10.5281/zenodo.24459340) on 23 November (a computer-assisted proof for one) and [Umemoto](https://doi.org/10.5281/zenodo.24782221) on 4 December (one exists with these layers, and none with fewer). We found them on 27 December, after our work was done. Ours is an independent check. Kaneko also saw the noise growth on single sprinklings, and asked for its mechanism and rate. Details are in [PRIOR-WORK.md](../../PRIOR-WORK.md).

[A second AI agent refereed this](../../referee-waves/REPORT.md) with its own code. Nothing was broken, and we've made the changes it asked for. No specialist has checked it.

| # | Claim | Label | How checked |
| --- | --- | --- | --- |
| 1 | One explicit L=5 operator has no zero of g except Z=0, both sides of the cut included | KNOWN that one exists (Kaneko, Khedayr, Umemoto). Ours is a separate computer-assisted proof | Interval arithmetic, `certify.py`. A separate floating-point count agrees |
| 2 | Its averaged evolution has no growing mode beyond the straight-line growth □ already has | PROVED (section 2) | Argument below. Time stepping at k=0 agrees to 0.05% |
| 3 | No L=3 or L=4 operator is stable, so L=5 is the smallest possible | KNOWN (Umemoto). Ours is a separate computer-assisted proof | `certify.py`, `l4cert.py` |
| 4 | Averaging the field over sprinklings gives exactly the solution of the averaged equation | PROVED (section 4) | Simulations agree within errors |
| 5 | On single sprinklings the field grows exponentially at strong noise (ε ≥ 0.1), for the L=5 operator too. At ε = 0.03 it's suggestive: a point start grows only about 2-fold, and a uniform start is better evidence | NUMERICAL | 6 sprinklings each at 20,000 elements, larger runs below. The referee's own code agrees |
| 6 | If only the density noise is kept, the mean square always grows exponentially, however small ε is | PROVED for that simplified model | Simulation matches with no free parameters |
| 7 | The full operator also grows for every ε > 0 | PROVED later, in [the no-go report](../no-go/REPORT.md) | Refereed, and proved again by a blind agent |
| 8 | Every member of the family has Im g of both signs, so its standard quantisation has no lower bound on energy | KNOWN: 1502.01655, Appendix A | Section 5 |

## 1. The family, re-derived (`family.py`)

The sum over exactly n in-between elements averages to V^n e^{−V}/n!, with V = πs⁴/24 at density 1. So

- F(s) = Σ b_n V^n e^{−V}/n!
- g(Z) = a + (4π/√Z) ∫₀^∞ s² F(s) K₁(√Z s) ds, cut along Z ≤ 0.

Expanding K₁ near Z=0 and asking for g → −Z gives ∫sF = ∫s³F = ∫s⁵F = 0, ∫s⁵ ln s F = −4/π and a = −2π∫s³ ln s F. These match eqs even1 to even3 of [1403.1622](https://arxiv.org/abs/1403.1622) and eqs IRmain to IRnorm of [1502.01655](https://arxiv.org/abs/1502.01655).

**Everything becomes rational.** Write b_n = β_n/√6 and a = α/√6. Then π, ln 2 and Euler's constant cancel, and α = −3 Σ β_n H_n. So the conditions are imposed exactly.

**Check.** L=3 gives β = (4, −36, 64, −32), α = −4. That is eq. coef4Dmin of 1403.1622 exactly.

## 2. An averaged operator that is stable

**The example (L=5):** β = (125/32, −1505/32, 1255/8, −1055/4, 230, −80), α = −119/32.

**The certificate.** Let G = √6 g. On either side of the cut G is a convergent series in Z and ln Z, with a proved tail bound. Three pieces cover the whole cut plane:

- **Near 0:** for |Z| ≤ 1/4, |G/(−√6 Z) − 1| ≤ 0.613. So the only zero there is Z=0.
- **Near infinity:** turn the s-integral by the angle π/14 and use |K₁(w)| ≤ K₁(Re w). For |Z| ≥ 225 this gives |G − α| ≤ 0.971 |α|. This includes the cut.
- **Between:** 257 linked steps along the upper side of the cut. Each step encloses G in a region that excludes 0. The lower side is the complex conjugate.

The argument principle then gives the number of zeros as 0 (ball radius 10⁻⁵⁹). The same code gives 2 for L=3, as 1403.1622 found. We place that pair at Z = −25.384 ± 3.795i. The series agrees with direct integration to 16 digits.

**The stable region is not a single point.** On a grid it runs from β₄ = 158 to 318 in a thin strip near β₅ ≈ −0.345 β₄ (NUMERICAL).

**Does "no zeros" mean "no growth"?** Yes, in this sense. PROVED:

- For a wave of fixed wavenumber k, the equation is aφ + K_k∗φ = J. It has a unique step-by-step solution because a ≠ 0. Its transform is 1/g(k²+s²).
- For Re s > 0, k²+s² covers the cut plane. The edges of the cut are Re s = 0. So with no zeros, 1/g is analytic for Re s > 0.
- Let H(Z) = 1/g − 1/a + 1/Z. It is continuous away from 0, grows only like |ln Z| at 0, and falls like 1/|Z| at infinity. So H(k²−ω²) is integrable over ω, with a bound that does not depend on k.
- Therefore the response to a unit kick is **φ_k(t) = δ(t)/a − sin(kt)/k + r_k(t)**, where |r_k(t)| ≤ M for all k and t, and r_k(t) → 0 as t → ∞.
- So the only non-decaying part is the ordinary massless wave. At k=0 that part is −t, which □ has too.

**What is not covered:** interactions, curved spacetime, and data that already grow exponentially across space.

**Late times.** Near Z=0, g = −Z + cZ² ln Z + …, with c = −0.44163 here. Inside the light cone the Green function then falls as **32c²/(πτ⁶)**. The formula comes from a standard expansion, not a written-out proof. NUMERICAL check: the ratio to the formula is 1.048, 1.015 and 1.005 at τ = 80, 120 and 240. Before that there is ringing that decays as e^{−0.276τ}.

## 3. Four layers are never enough (`l4cert.py`)

Members with L=4 are β = (4, −36, 64, −32, 0) + t(3/64, −47/64, 37/16, −21/8, 1), α = −4 − t/64, t real.

- **t < −256:** here α > 0. G is negative just right of 0 and tends to α > 0, so it has a real zero Z > 0. This needs no computer. It also shows that **any stable member of the family, for any L, needs a < 0 or a = 0**.
- **−257 ≤ t ≤ −250:** a zero stays inside a chain of 614 discs. It runs from −47.8+42.0i to −56.9+32.8i.
- **t ≥ −251, including t → ∞:** the L=3 zero can be followed all the way. 2,147 discs cover t up to 2000, and 11 more in 1/t cover the rest. It ends at −32.7+13.1i and never gets within 3.7 of the cut.

Each disc uses Rouché's theorem with a proved bound on the second derivative. A coarse scan agrees: every t has at least two zeros. So T04-24's claim ("every operator with 8 or fewer layers grows") is **FALSE**, with L=5 as the counterexample.

## 4. Does it stay stable on one causal set?

### 4.1 The test

- Sprinkle points at random in a 4D causal interval (the region between two events), sort them by time, and set φ = 1 at the bottom point. Solve Bφ = 0 upwards one element at a time (`sprinkle.c`).
- The answer at x uses only elements between the bottom point and x. So **there are no edge effects**.
- τ is proper time from the bottom point, in units of the discreteness length ℓ. ε is the smearing of 1403.1622, Appendix D: ε = 1 is the sharp operator, and the nonlocality length is ℓ_k = ℓε^{−1/4}.
- Sizes: 4 sprinklings of about 100,000 elements (τ up to 29.6) and 6 of about 20,000.
- "Volume-only" runs replace the number of in-between elements by the true volume. They keep the randomness in where points fall and drop the randomness in the counts.
- Checks: a brute-force solve on 600 elements agrees to 10⁻⁹. The measured means agree with the averaged Green function.

### 4.2 Growth rates (rate of ln rms φ per ℓ, fitted over 9.9 < τ < 23.7, spread over 4 sprinklings)

| ε | L=3 | L=5 | L=5, volume-only | L=3 rate from its averaged zero |
| --- | --- | --- | --- | --- |
| 1 (sharp) | 1.81 ± 0.01 | **2.28 ± 0.05** | 0.78 | 0.38 |
| 0.3 | 0.621 ± 0.003 | **0.687 ± 0.002** | 0.352 | 0.28 |
| 0.1 | 0.251 ± 0.005 | **0.228 ± 0.002** | 0.151 | 0.21 |
| 0.03 | 0.100 ± 0.006 | **0.059 ± 0.003** | 0.048 | 0.16 |
| 0.01 | 0.048 ± 0.009 | 0.019 ± 0.002 | 0.019 | 0.12 |
| 0.003 | −0.003 ± 0.003 | 0.004 ± 0.004 | 0.009 | 0.09 |

A fitted rate sits below the true long-time rate, because the field also spreads out. Growth of ln|φ| for a typical element matches the rms in every row with ε ≥ 0.03, so rare spikes are not the cause.

What this shows (NUMERICAL):

- **Sharp operator: fixing the average does not help.** Both operators grow at once. L=5 is worse, because its coefficients are larger: Σb² is 25,950 against 1,072. The rate barely depends on the averaged zero.
- **Smeared operator, ε ≤ 0.1: L=5 is better.** At ε = 0.01 and τ = 24.5 the L=3 mean follows its predicted growing oscillation: −0.0047 ± 0.0010 measured, −0.0038 predicted. For L=5 the mean is zero within errors and the rms is 0.0017, against 0.0074.
- **At ε ≤ 0.01 the size we can reach is too small to show exponential growth for L=5.** The rms there only creeps from 0.0013 to 0.0017 between τ = 12.5 and 24.5.

### 4.3 The 2D baseline

The minimal 2D operator is the one 1403.1622 finds stable on average. On 6 sprinklings of 10,000 elements it grows too: 1.11 ± 0.03 per ℓ when sharp, 0.218 at ε = 0.3, 0.037 at ε = 0.1. At ε ≤ 0.03 no growth is visible over 141ℓ. So this is not special to 4D or to our coefficients. It may be what [2612.35925](https://arxiv.org/abs/2612.35925) saw in 2D: phase variance e-folding every 10 to 30ℓ, which they could not tell apart from a transient.

### 4.4 Why it happens

**The average is exact (PROVED).** Write φ(x) as a sum over chains y₀ ≺ y₁ ≺ … ≺ x, each link giving −w(n(y_i, y_{i+1}))/a. The intervals between neighbours in a chain do not overlap, and no other member of the chain lies inside them. So their counts are independent Poisson numbers, and the average of the product is the product of averages, F. Summing gives the averaged Green function. The sum converges because w is bounded and the volume of time-ordered k-chains falls like 1/k!. This holds for the sharp and smeared operators.
So L=5 does make the average over causal sets well behaved, even for the sharp operator. That average hides huge cancellations between single causal sets.

**The spread, volume-only model (PROVED within the model).** Let G_reg be the averaged Green function without its δ/a part. In units of ℓ_k,

- φ(x) = average + a ∫ G_reg(x−z) φ(z) dÑ(z), where Ñ is the point noise and φ(z) depends only on earlier points.
- So S = ⟨φ²⟩ obeys S(x) = (average)² + εa² ∫ G_reg(x−z)² S(z) d⁴z, exactly.
- The growth rate σ of S solves 1 = εa² (4π/σ) ∫₀^∞ τ² G_reg(τ)² K₁(στ) dτ. The right side falls from ∞ to 0 as σ rises. **So for a member that's stable on average, there is always one positive root, for every ε > 0.** (Corrected: we first said every member. For the L=3 operator there's no root below ε ≈ 0.047, though its field still grows, because its average does.)
- The reason is geometry: a point has infinitely many places on its past light cone from which it can pick up noise.
- For small ε a stable member has rms rate ½|a|(4πε ∫τG_reg² dτ)^{1/2}. For our L=5 operator this is **1.29 √ε per ℓ_k**.
- **Blurring the field over a region does not remove it.** The blurred variance is ε∫(blurred aG_reg)² S, so it has the same σ with a smaller prefactor.

The volume-only runs match this equation with nothing fitted (`renewal.py`), for example at τ = 24.5:

| | ε = 0.3 | ε = 0.1 | ε = 0.03 | ε = 0.01 |
| --- | --- | --- | --- | --- |
| L=5 rms, theory | 186 | 0.532 | 0.0131 | 0.00147 |
| L=5 rms, measured | 186 ± 5 | 0.502 ± 0.010 | 0.0134 ± 0.0002 | 0.00148 ± 0.00003 |

**The full operator (CONJECTURE).** Randomness in the counts adds more noise. The ratio of full to volume-only rates for L=5 falls as 2.9, 1.95, 1.5, 1.2, 1.0 as ε goes from 1 to 0.01. We expect the same √ε law with a constant near 1.29, but have not proved it. The two kinds of noise partly cancel for nearly parallel waves, so the constant could change.

## 5. The quantum side

**Every member has Im g of both signs (PROVED).** On the cut, y Im g(−y²+i0) = −2π² d/dy ∫₀^∞ sF(s) J₀(ys) ds. Integrating over y from 0 to ∞ gives 2π² ∫ sF ds, which is 0 by the first continuum condition. Im g is not zero everywhere, because then F would be. So it takes both signs. This uses nothing about L. For our L=5 operator the sign first changes at Z = −8.70 and again at −35.2.

**What follows.** Suppose the quantum field keeps [φ(x), φ(y)] = i(G_R(x,y) − G_R(y,x)), as in 1502.01655. In any state that looks the same everywhere, W(p) − W(−p) = 2 Im B/|B|². If all energies were positive, W(p) would have to be negative where the sign is wrong. So any allowed state holds negative-energy quanta there. The region is Lorentz invariant, so those energies have no lower bound. 1502.01655 already says this for the causal set family: "g_I ought to change sign, which leads to a quantum theory with an unbounded Hamiltonian".

So **"stable, but sick when quantised" is a theorem for the whole family, given that commutator and the averaged operator.** Three ways out remain:

- a different quantisation rule
- a singular kernel, like the light-cone δ-function in 1502.01655, which a finite set of layers cannot give
- working on one causal set, where energy is not defined

## 6. What this changes for causal set theory

1. The open question in the review [1903.11544](https://arxiv.org/abs/1903.11544) has a yes answer for the averaged operator, starting at L=5.
2. It matters less than hoped. Sorkin asked in [gr-qc/0703099](https://arxiv.org/abs/gr-qc/0703099) whether noise in the operator would stay small in the evolved field, and said "it remains to be demonstrated". For the sharp operator, on the sizes tested, the field blows up within a few ℓ.
3. **It suggests a condition on ℓ_k, if the √ε law holds for the full operator (CONJECTURE).** Corrected after the referee's report.
   - For a field blurred over anything from 1 fm to 1 km, noise that stays below the signal for the age of the universe needs **ℓ_k ≳ 1×10⁻¹⁵ m**, with ℓ the Planck length. For the field at a single point it's 3.5×10⁻¹⁵ m, from an rms e-folding time of ℓ_k³/(1.29 ℓ²c).
   - **The big caveat.** At that length the growth relies on boosts of about 10⁴⁰, in flat space that doesn't expand. A sum over causal sets could also cancel it, since the average over them is perfectly quiet.
   - Sorkin's 2007 estimate for errors in □φ already has this scaling, and gave 10⁻¹⁴ m. So the length isn't a surprise. The runaway growth is what we add.
   - **This rules nothing out.** We first said LHC data might. That was wrong: [1512.02083](https://arxiv.org/abs/1512.02083) quotes 10⁻¹⁹ m for other nonlocal theories and sets no limit for this class. [1605.03973](https://arxiv.org/abs/1605.03973) does treat this class, and estimates that a future gamma-ray test could reach about 10⁻¹⁹ m. That would pull the other way by four powers of ten.
   - For smooth waves the full operator's variance is about 4.5 times the simplified model's.

## Prior work

Opened: 1403.1622, 1502.01655, 1903.11544 (the open-question line), 2612.35925, 1512.02083, 1605.03973, gr-qc/0703099 (the fluctuation sections). **Closest: 2612.35925.** It also saw growing noise in 4D on single sprinklings with smeared operators, and blamed the instability of the average. The L=5 operator separates the two causes: noise alone is enough. In mathematics, growth of moments under multiplicative noise in a wave equation is called the hyperbolic Anderson problem (Dalang and Mueller, 2009, named by the referee).

Two web searches on 26 December 2026 for growth or noise in fields evolved on single sprinklings, on top of the screener's citation search. We found no earlier stable member, no earlier L=4 result, and no earlier derivation of the noise growth rate. This is a light search on the noise result and should be repeated.

## Weakest steps, for a referee

1. **Conjecture 7.** Everything in section 6, point 3, rests on it. At ε ≤ 0.01 we cannot see exponential growth in the full operator.
2. The tail bounds and the infinity bound in `certify.py`, and the second-derivative bound in `l4cert.py`.
3. The start is one point set to 1, which excites every boost equally. A smooth wave should grow at the same rate in the volume-only model, but we did not simulate one.
4. Whether another stable member with more layers has much less noise. We did not optimise for that.

## Files

| File | What it does |
| --- | --- |
| `family.py` | Exact conditions and the L=3 check |
| `certify.py`, `certify.out` | Zero counts for L=3 and L=5 |
| `l4cert.py`, `l4cert.out`, `l4scan.py`, `l4track.py` | L=4 |
| `gnum.py`, `map5.py`, `island.py` | Floating-point map of the L=5 stable region |
| `green.py`, `tail.py`, `roots.py` | Averaged Green function, late-time law, ringing |
| `sprinkle.c`, `mkops.py`, `check_small.py` | Single-sprinkling solver and its check |
| `noise.py`, `renewal.py`, `analyse.py`, `*.out`, `data/` | Noise theory, comparison, raw binned results |
