# B4 (blind): eventual absorption from a pulse of duration d

Solved from the question alone; no literature search or specialist check.
Notation: rho = r_h/d, f = J', h = r_h phi_H, so I = (1/2)∫f², M = (1/2)∫h'².

## Answers

| case | infimum of M/I as d/r_h → ∞ | limiting f = J' on (0,d) | status |
|---|---|---|---|
| (a) read at d, J free | **π² rho²** = 9.870 rho² | sin(πv/2d) | proved |
| (b) read at d, J compact | **4x₁² rho²** = 80.763 rho², tan x₁ = x₁ = 4.49341 | cos(x₁(1−v/d)) − cos x₁ | proved |
| (c) read at d+s, any fixed s>0, or s=∞ | **4π² rho²** = 39.478 rho² | sin(πv/d) | proved |
| (d) as (c), J compact | **16π² rho²** = 157.914 rho² | sin(2πv/d) | proved |
| (e) J' continues | **π² rho²**, every s; equals (a) exactly | as (a), then hold phi_H constant | proved |

"Proved": by the argument below, unrefereed.

## Proof

**1. Exact kernel, two-sided bound.** Put r_h = 1. psi = r phi obeys psi_wv = V psi/4, with w = −u, V = (1−1/r)/r³ ≥ 0. Evolve *outward* from the horizon. Horizon step data h = θ(v) give psi = 1 on v = 0 and on the horizon; let n(v) = ∂_v psi at past null infinity. By Duhamel

    f = h' + n * h'      (causal both ways; a bijection of L²(0,L)).

Positivity: n ≥ ∫V/4 dw = 1/4. The static solution r solves the same equation with larger data, and the difference D = r − psi has D_v ≥ 0, so n ≤ 1/2. So **1/(4r_h) ≤ n ≤ 1/(2r_h)**.

**2. Late kernel.** The Laplace transform of n is A_in(p) − 1. Matching the static solution r/r_h to sinh(pr)/(p r_h) gives A_in ~ 1/(2 r_h p) as p → 0. Karamata's theorem (n ≥ 0) gives ∫₀^L n ~ L/2r_h. So m = 1/(2r_h) − n ≥ 0 has ∫₀^L m = o(L) and, being bounded, ||m||_{L²(0,L)} = o(√L). (Numerically m ≈ 1/(2v).) Therefore

    f = h/(2r_h) + h' − m*h',   ||m*h'||_{L²(0,L)} = o(L) ||h'||.   (*)

**3. (a).** h(0) = 0, h(d) free: Poincaré gives ||h|| ≤ (2d/π)||h'||. Using n ≤ 1/2r_h directly gives, for every d,

    M(d)/I(d) ≥ (1 + d/(π r_h))⁻².

Attained to leading order by h = sin(πv/2d).

**4. (b).** Integrating (*) with ∫f = 0 gives |∫h| = o(d^{3/2})||h'||. The rescaled weak H¹ limit has H(0) = 0, ∫H = 0, H(1) free: lowest eigenvalue x₁². Upper bound: cut the eigenfunction off in the last ε before d. By causality and |transmission| ≤ 1 this costs at most (1/2)∫f² over that interval, which → 0.

**5. (c).** On (d,d+s), f = 0, so (*) gives ||h||_{L²(d,d+s)} ≤ 2r_h(1 + √s·o(√d))||h'||. There, somewhere, |h| ≤ C_s·o(√d)||h'||; divided by the natural scale √d||h'|| this vanishes. So the rescaled limit has H(0) = H(1) = 0, eigenvalue π². M increases with s, so the bound holds for all larger s and s = ∞. Upper bound: for f = sin(πv/d), M(∞) = (1/4π)∫Γ|f̂|² with Γ ≤ Cω² and Γ → 4ω²r_h²; dominated convergence gives 4r_h²∫f'².

**6. (d).** Both constraints: H(0) = H(1) = 0, ∫H = 0. Eigenvalues solve sin(k/2) = 0 or tan(k/2) = k/2 (k = 8.99), so the lowest is k = 2π.

**7. (e).** M(d+s) ≥ M(d). Choosing h' = 0 after d, that is f = n*h', gives equality for every s. If finite total energy is demanded at s = ∞, ramp f down over a time L; the extra M is O(r_h² f(d)²/L) → 0.

## Reading slightly late

An abrupt end is a step of size f(d). The horizon response g solves g + n*g = 1, so the extra absorption is (1/2) f(d)² C(s), C(s) = ∫₀ˢ g², C(∞) = 1.644 r_h. For the s = 0 optimal pulses:

    (a): M/I = π² rho² + 2C(s)/d
    (b): M/I = 4x₁² rho² + [2(1−cos x₁)/(1+cos x₁)] C(s)/d,  bracket = 3.110

| s/r_h | 0.1 | 0.5 | 1 | 3 | 5 | ∞ |
|---|---|---|---|---|---|---|
| (a) extra, units of rho | 0.195 | 0.883 | 1.559 | 2.902 | 3.194 | 3.29 |
| (b) extra, units of rho | 0.303 | 1.373 | 2.424 | 4.512 | 4.967 | 5.11 |

So the power drops from rho² to **rho¹**. Onset: s ~ r_h²/d. At d = 100 r_h, reading one r_h late multiplies (a) by about 17. Direct evolution at d = 100–400 agrees within 2.5%.

## Numerical check (`B4_check.py`)

Time domain: characteristic solve for n(v), then the smallest singular value of the discretised pulse-to-horizon map. Values of (M/I)(d/r_h)²:

| d/r_h | (a) | (b) | (c) s=1 | s=5 | s=40 | (d) s=1 | s=5 | s=40 |
|---|---|---|---|---|---|---|---|---|
| 100 | 10.71 | 94.9 | 43.6 | 45.7 | 46.0 | 188.5 | 199.5 | 200.8 |
| 400 | 10.14 | 84.5 | 41.05 | 41.46 | 41.57 | 167.5 | 169.2 | 169.6 |

Frequency domain, independent radial solve for Γ(ω), s = ∞, sine pulses: (c) 42.16, (d) 171.99 at d = 400, just above the optima. It gives C(∞) = (1/π)∫Γ/ω² dω = 1.6435 (time domain: 1.6437).

## Which statements are physical?

- **(c), (d): yes.** These are "how much a hole absorbs from a pulse of duration d". (c) allows a finite-energy 1/r scalar tail at spatial infinity; (d) excludes it.
- **(a), (e): true, but a different statement.** They bound horizon growth *by advanced time d* given the energy sent in *by d*. Not absorption from a finished pulse.
- **(b): least physical.** Reads the horizon before the pulse's end registers. Its optimiser eventually absorbs order rho, not rho². Quote 16π², not 80.76.

## Self-gravitating version

*Small amplitude at fixed d:* the linear values are the limit, assuming stability, so an infimum over all amplitudes cannot exceed them.

*Uniform statement:* I expect the same constants when I/d → 0 together with rho → 0 (**conjecture**). Horizon growth is not the obstacle: for near-optimal pulses ΔM/r_h ~ (I/d) rho. The obstacle is pulse self-gravity, relative size I/d, which alters its propagation and the clock rate at the hole. When I/d is order one, nothing here fixes the constant.

A proof would need: (i) a nonlinear version of (*), uniform over times ~d; (ii) redshift and 2m/r controlled by I/d on r_h ≪ r ≲ d; (iii) a fixed horizon definition of M; (iv) decay after d forcing |h| to o(√d)||h'||, the new ingredient absent from (a), then integrable late flux for s = ∞. A bound proved at v = d gives later times only the (a) constant: 4 times below sharp in (c), 16 in (d).
