# Referee report: massive gravity bounds at negative t

Checked 30 December 2026 by an AI agent (Claude). No specialist has checked it. This does not meet the project's bar: the conclusion is 2304.02550's, and part of the defence was published in 2021. s₀ is where the unknown cut starts, so the cutoff is M = √s₀. Sum rules use m = 1.

## Verdict

- **The review's stated reason is wrong.** Unitarity still fixes the discontinuity beyond −4m².
- **Its caution about analyticity is partly right.** 2304.02550 overstates what is proven.
- **The scout's numbers survive.**

## What the review says

de Rham and Tolley, [2607.15507](https://arxiv.org/abs/2607.15507), "Bounds at negative t":

> "While one may still assume the existence of a dispersion relation, its discontinuity can no longer be inferred from unitarity. Consequently, (tbound) can only be rigorously justified for −4m² < t ≤ 0 [...] they [loops] generate a branch cut beginning at |t|=4m²."

> "Analyticity is only established within the region −4m² < t < 4m², and not necessarily beyond it."

**Discontinuity: wrong.** At fixed t, every s ≥ 4m² + |t| is a physical collision. With s₀ ≫ |t|, the whole integral is physical. The loop cut starts at t = **+**4m². The s and u cuts do overlap once t < −4m², but an arc at |s| = s₀ needs no gap, and includes all EFT loops from 4m² to s₀.

**Analyticity: half right.**
- The stated range is too small in general. For pions, axiomatic theory gives −28m² ≤ t ≤ 4m² for the partial-wave expansion ([1510.06039](https://arxiv.org/abs/1510.06039), citing Martin). With a cubic coupling, as in dRGT, I get −8m² from Lehmann's formula (`ref_lehmann.py`).
- Beyond that, Bros, Epstein and Glaser give analyticity only for |s| > R(t). Mizera ([2210.11448](https://arxiv.org/abs/2210.11448), app. A) says there is "no concrete estimate" and R "may be larger than the Planck scale".
- 2304.02550 reads as if R(t) < M² is proven in the 1964 paper. By Mizera's account, it isn't.
- Two of its authors were more careful in [2112.12561](https://arxiv.org/abs/2112.12561). They say the large negative t domain is assumed, "despite not being rigorously proved", with support from Landau analysis, and show loops don't spoil the bounds there. **The scout missed this paper.**
- I haven't read the 1960s papers.

**Other points**
- *Subtractions:* two suffice at t ≤ 0 by Froissart–Martin.
- *Spin:* [1706.02712](https://arxiv.org/abs/1706.02712) removes the kinematic singularities, and they all sit well inside the arc. I found no theorem for spin at large |t|.
- *Crossing:* on the dRGT tree the s–u mismatch is about 14–21 × m√|t|/s for channels with a longitudinal leg. That's 2% or less at s = 10⁴ (`ref_checks.py`).
- The review rightly says 2304.02550 drops a factor (1+t/2M²)⁻³: about 17% at |t| = 0.1M².

## Independent amplitudes

`ref_amp.py` uses different variables (a symmetric vierbein) and a torsion form of the action. All sum rules match `coeffs.py` to 2×10⁻¹⁰ at five test points, up to |t| = 64.

## Certificate you can check by hand

J₀ lies between −0.4028 and 1. So at |t| = 64, positivity requires

[A₀₀(0) − A₀₀(−64)] + 2.8749·[0.4028A₀₊(0) + A₀₊(−64)] + 2.5·[0.4028A₊₊(0) + A₊₊(−64)] ≥ 0.

In dRGT, d₅ cancels and the left side is −10.02 + 98.17c₃ − 263.87c₃², which never exceeds −0.89.

Stronger certificates, each covering the whole plane (`ref_global.py`, NUMERICAL):

| Largest \|t\| | Excluded even if A is off by |
| ---: | ---: |
| ≤ 37m² | no certificate found |
| 38m² | 0.03% |
| 40m² | 0.3% |
| 49m² | 8% |
| 64m² | 22% |

At 36m² my fit needs about 0.01% departure: treat it as **not excluded**.

**Spin check.** Elastic helicity amplitudes do give plain J₀. The error is C·|t|/s₀ with C = 0.25, 1.25 and 4.2 for |λ₁−λ₂| = 0, 1, 2. So s₀ ≈ 10⁴m² is comfortable. At 10³m² it can reach 25%, which eats the 22% margin.

## An argument inside the review's own window

PROVED in outline, by me, with no second reader.

1. Suppose M/m → ∞ and the sum rules tend to tree dRGT for −ε < t ≤ 0 only.
2. The positive measures converge to one whose transform equals dRGT near t = 0.
3. That function is analytic up to t = m², so the measure falls exponentially, and equality extends to all t ≤ 0.
4. Then |A(t)| ≤ A(0) forces all three slopes a₁ to vanish. They can't: c₃ = 1/4 and d₅ = −9/256 leave 2.5/96.

So M/m can't be arbitrarily large, using only t the review accepts. The catch is that this gives no usable number. I estimate that accuracy of about 10⁻¹³⁶ would guarantee exclusion from |t| < 4m², which is hopeless (though not optimal).

## What can be claimed

- **Limit:** M/m is bounded, for local gapped completions whose sum rules approach tree dRGT.
- **Number:** at s₀ ≳ 10⁴m² (M ≳ 100m) nothing is left, **if** the amplitude is analytic for |s| > s₀ at |t| ≤ 64m². That's standard but unproven.
- **Lower cutoffs:** using only |A(t)| ≤ A(0), up to corrections of order |t|/M², the survivors shrink with the |t| you trust:

| \|t\| up to | c₃ | d₅ |
| ---: | --- | --- |
| 4m² | 0.03 to 0.33 | −0.057 to 0.036 |
| 40m² | 0.16 to 0.24 | −0.033 to −0.017 |
| 80m² | about 0.187 | about −0.024 |
| 86m² | none | none |

This agrees with 2304.02550's M ≲ 30m (|t| = 0.1M² = 90m²).

- **Loops:** their relative size is about s₀⁴/(16π²m⁶M_Pl²). For a Hubble-mass graviton at s₀ = 10⁴m² that's about 10⁻¹⁰⁶, so the 22% is safe from them. It isn't robust to extra operators at a scale near 8m, or to non-local completions.

## Who is right

2304.02550 is right on the physics, and its bound isn't limited to tree-level completions. The review is right that no complete proof exists for a specific cutoff, because R(t) is unknown. It's wrong about why.

**What would settle it:** an explicit R(t) for |t| ≤ 64m², with spin.
