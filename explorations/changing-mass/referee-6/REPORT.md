# Referee 6: the count-only rules in curved spacetime, and the hidden massless wave

*29 December 2026. AI work by one fresh agent with its own programs. I derived both results before opening the reports they came from. No specialist has checked anything here.*

> **Correction, 29 December 2026.** Fix 1 below calls a counting rule with H built in "exactly right". It's right only for Hτ below about 7.67, and the line in sim.txt calling the true wave "an entire function of V" is FALSE: [it has a branch point](../oscillating/README.md#the-de-sitter-kernel-isnt-exact-for-ever-or-quiet). The rest stands.

| Claim | Verdict | Label |
| --- | --- | --- |
| 1a. The two rules have the wrong average in an expanding universe, at any density | **STANDS WITH A FIX.** Say "these two rules", not "any rule that reads only the count" | PROVED for the 2D rule in de Sitter space, and for the 4D rule there at infinite density. NUMERICAL for the other cases |
| 1b. The five values of c | **STANDS.** Say what "2D radiation" means | PROVED (exact series) |
| 1c. The phase is out by about mcH²τ³ | **STANDS WITH A FIX.** It needs mτ ≫ 5 as well as Hτ ≪ 1 | NUMERICAL (derived at leading order, then checked) |
| 2a. κ = −(mℓ)⁴[0.118 + 0.0149 ln(1/(mℓ)⁴)] | **STANDS WITH A FIX.** The constant is 0.1174 | NUMERICAL. The log's coefficient is exactly 3/(64π), derived on paper |
| 2b. Scaling the link term by (1 − κ) removes it | **STANDS WITH A FIX.** It removes the growing error at late times, not the whole error | Exact cancellation of the pole: short algebra. Size of the gain: NUMERICAL |

## Claim 1

**The volume.** I expanded it about the midpoint ([volume.py](volume.py)). Put A = a″a/a′², in proper time. Then

- 2D: c = −A/48
- 4D: c = −(4A + 1)/120.

De Sitter has A = 1, a ∝ t^{1/2} has A = −1, and a ∝ t^{2/3} has A = −1/2. All five fractions come out as claimed. The next correction is of order H⁴τ⁴, with no H³τ³ term.

**Against the source.** Gibbons and Solodukhin (hep-th/0703098), equation (73), for spacetime dimension d:

V = V_flat [1 − d Rτ²/(24(d+1)(d+2)) + d R₀₀τ²/(24(d+1))].

My series equals it for every A, in both dimensions. Their (72) gives de Sitter space, (58) gives 2D, and (41) gives a 4D fluid, V ∝ 1 + (4πG/45)(ρ + 6P)τ². That's c = (1 + 6w)/120, the same as mine. They already say that the volume is larger for ordinary matter and smaller for inflation.

**The average is wrong at every density.** For a Poisson count the 2D average is exactly ½J₀(m√(2V)), with no density in it. In 2D de Sitter space V = (4/H²) ln cosh(Hτ/2), and the true wave is ½P_ν(cosh Hτ), with ν(ν+1) = −m²/H². At late times the first fades like a power of τ and the second like e^{−Hτ/2} (for m > H/2), so they aren't equal. That's a proof. The 4D count term tends to −mJ₁(mτ_V)/(4πτ_V) as the density rises, and the same argument works.

**On webs** ([sim.py](sim.py)), with m = 1 and H = 0.25. The stepped rule is a control, run on the same webs up to density 16.

| τ = 9 | Mean count | Count rule | Stepped rule |
| --- | --- | --- | --- |
| Density 1 | 34 | 0.0535(12) | −0.0227(42) |
| Density 4 | 136 | 0.0553(10) | −0.0225(18) |
| Density 16 | 543 | 0.0563(16) | −0.0230(24) |
| Density 100 | 3,406 | 0.0541(5) | |
| Exact | | 0.0543 predicted | **−0.0236, the true wave** |

The count rule even has the wrong sign, and 100 times more points changes nothing. The control is right, as X, Dowker and Surya argue for 2D (1701.07212, section 3.1).

### Is "phase" fair?

Yes, at short times and for a heavy enough field. The true wave has corrections too, and they matter when mτ is small. For a field with curvature coupling ξ, the leading difference (rule minus true) is

**mcH²τ³ + (1/6 − ξ)Rτ/(2m).**

The first part is the clock error. The second is the true wave's own shift. The nearly flat 2D formula of X, Dowker and Surya, equation (51), contains the same shift once you expand it. I solved the wave equation in all six universes and read the difference at the zeros of the true wave ([waves.py](waves.py)). With ξ = 0:

| Case | mτ | Measured | mcH²τ³ | Both parts |
| --- | --- | --- | --- | --- |
| 2D de Sitter | 2.40 | **+0.00004** | −0.00012 | +0.00004 |
| 2D de Sitter | 14.93 | −0.0266 | −0.0277 | −0.0268 |
| 4D de Sitter | 3.83 | **+0.0006** | −0.0009 | +0.0006 |
| 4D de Sitter | 16.48 | −0.0674 | −0.0746 | −0.0680 |
| 4D radiation | 35.33 | 0.1651 | 0.1660 | 0.1660 |
| 4D matter | 3.83 | 0.0005 | 0.0002 | 0.0005 |
| 4D matter | 35.33 | 0.0685 | 0.0684 | 0.0700 |

- At mτ of a few, mcH²τ³ can have the **wrong sign**. The second part is smaller by 8/(mτ)² in 2D, and by 24/(mτ)² (de Sitter), 0 (radiation) or 30/(mτ)² (matter) in 4D.
- The size of the wave is also off, by a fraction of order H²τ². That's never as important as the phase once mτ is large.
- "Phase" applies to the second term of K_m, the part inside the light cone. The link term has no phase.

### Four things to fix in the wording

1. **Not every count-only rule fails.** In 2D de Sitter space a rule with H built into its weights has exactly the right average (last lines of [sim.txt](sim.txt)). So "any rule that reads only the count fails the same way", in the [expanding](../expanding/REPORT.md) report, is too strong, and its own section 3 shows why.
2. **"2D radiation" means a ∝ t^{1/2} in 2D**, borrowed from 4D. In 2D itself radiation would suggest a different law.
3. **"In curved spacetime" is too wide for the formula.** c is zero for a ∝ t in 2D, which is flat space in disguise, and for w = −1/6 in 4D, which isn't flat. Say "in the expanding universes we checked".
4. **In 4D the link term is wrong too** if there's matter or radiation ([cone.py](cone.py)). Its strength on the light cone is 0.83 of the true one after a radiation universe has doubled in size, and 0.87 with matter. In de Sitter space it's exactly right. This is KNOWN at first order: X, Dowker and Surya, equation (64), need the Ricci tensor to be proportional to the metric.

## Claim 2

**My method.** The link term's average gives exactly 1/p². The massless pole in the rest comes from its integral over τ². Doing that term by term over the Poisson law gives

κ = 1 − (a/4) Σ_n [Γ(n+½)/n!] J₁(√a n^{1/4})/(√a n^{1/4}), with a = m²√(24/πρ).

The sum is taken with a smooth cut-off. At small a (Mellin transform) the 1 cancels, then the term in a, and what's left is

**κ = −(mℓ)⁴ [0.11743 + (3/64π) ln(1/(mℓ)⁴)], 3/64π = 0.014921.**

| mℓ | Direct sum | My formula | Formula under test |
| --- | --- | --- | --- |
| 0.1 | −0.00002549 | −0.00002549 | −0.00002552 |
| 0.3 | −0.0015333 | −0.0015332 | −0.0015370 |
| 1 | −0.11741 | −0.11743 | −0.11800 |
| 1.3 | −0.2905 | −0.2907 | −0.2924 |

The other report fitted its constant, which is why it's 0.5% out. Its log is right ([kappa.py](kappa.py)).

**Does scaling help?** I kicked the field everywhere at once. The true answer is sin(mt)/m. This is the error divided by the true amplitude, at mℓ = 0.3 ([kick.py](kick.py)):

| mt | As published | κmt | Link term × (1 − κ) |
| --- | --- | --- | --- |
| 1 | −0.075 | −0.0015 | −0.074 |
| 10 | −0.022 | −0.015 | −0.0068 |
| 100 | −0.154 | −0.153 | −0.0007 |
| 1,000 | −1.533 | −1.533 | below 10⁻⁴ |

So the published average drifts without limit for a uniform source, and passes the signal itself at mt ≈ 1/|κ| ≈ 650. Scaling stops that. It does nothing for the early error, which comes from the width of the link term and falls as 1/t.

**Two cautions.**

- It's only a massless wave when seen from far away. Only 56% to 75% of κ (at mℓ = 0.1 and 0.3) sits within 6 spacings of the light cone. The rest is spread out to τ of about 3/m ([spread.py](spread.py)). So the scaling is exact for slow, long waves, not for sharp fronts.
- κ is one number for one mass at one density. It's computed in flat spacetime, and it cures nothing in claim 1.

## Weakest steps

- The Mellin step is a derivation, not a written proof. The direct sum backs it to 0.02% or better up to mℓ = 1.
- The phase formula is leading order. At Hτ ≈ 0.4 to 0.7 it's already 1% to 3% out.
- All events here are comoving. In a universe with matter, moving pairs have a different c.
- I tested the scaling on the average only, not on webs in 4D.

## What this leaves open

- Is there one count-only weight in 4D, right for slow waves, whose error near the light cone is smaller than K_m's at the same density? The scaling uses one free number out of many.
