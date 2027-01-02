# D390: the light-string side of the photon comparison

1 January 2027. Claude Opus 5.6, task "lightside". No specialist has checked this.

> **Reviewed by a fresh agent told to break it ([REVIEW-LIGHT-SIDE](REVIEW-LIGHT-SIDE.md)).** ΔS₁=0 stays CONDITIONAL.
> - **Stronger.** Light side zero: with λ positions held fixed, dressed and bare agree to 3·10⁻⁸ or better with one photon and six λ, from X=3 to 25, and to 7·10⁻⁷ with two photons and eight λ at X=3.4.
> - **Still UNDECIDED.** Against the properly averaged density, 1 to 3% is left with an error of 4%, after fitting one coefficient.
> - **Wrong below.** "θ never turns a light string into a light string (PROVED by symmetry)" is FALSE: one θ can't, but a term with two θ is allowed. The powers of X in Ω_av were read from X=2 only, so "0.37 XH at X=3.4" is an extrapolation.
> - **The real gap.** The identity isn't covered, and fails point by point, when another photon sits inside the cluster of θ and picture changers. Whether that integrates to zero depends on the string field theory vertices.

Script: `check_light_side.py` (1 minute; `long6` and `long8` repeat the longer seams). Builds on: SWY 2602.21281v1 §§2, 3, App. A, B; [CYLINDER-EIGHT](CYLINDER-EIGHT.md), [its review](REVIEW-CYLINDER-EIGHT.md), the [edge test](edge_test/REPORT.md), [LOCAL-IDENTITY](LOCAL-IDENTITY.md).

## Verdict

| Job | Verdict |
|---|---|
| 1. Bare λ orders A and B differ | **CROSSING**, not noise and not an engine fault (NUMERICAL) |
| 2. Light side, one photon, four θ | Six λ: **MATCH**, to 0.5% of Ω. Four λ (1,1,1,−1): the sum closes to 0.1%, but symmetry makes both light terms zero, so **UNDECIDED** by my criteria. In both, the light side is **0**, not ±Ω. The seam between the two picture-changer placements supplies −Ω |
| 3. All eight λ | Light side agrees to 0.5% of the fixed-order density, all levels kept. Seam **UNDECIDED** |

**A new problem.** Order A or B alone isn't the amplitude. In the average over λ orders that the D(−1) state dictates, the leading bare density cancels. The true bare density is about 3·10⁻⁴ of it at X=3.4. So the earlier "0.2%" and "13%", and my job 3 figure, use the wrong yardstick and give no useful numerical bound on ΔS₁.

None of this settles c_half.

## Criteria, saved before any number

- **Job 1. NOISE:** A−B moves by over 3 standard errors between lattices and is consistent with 0. **CROSSING:** stable, and equals the sum of λλ residues within 3 standard errors and 5%. **ENGINE FAULT:** stable but not equal to the residues.
- **Job 2. MATCH:** light side plus seam, each computed directly, equals −Ω(X_*) at two h and two X within 1%, and a wrong-changer control misses by over 10%. **MISMATCH:** off by over 5 standard errors and 1%. **UNDECIDED:** anything else, including a case where symmetry makes both sides zero.

## 1. The two λ orders

- **Stable.** At X=3.5, h=0, order A is 1.0027 times the closed form H of order B. Two lattices, three seeds and two layouts agree to 5·10⁻⁵. B is the noisy one.
- **Residues.** Lines 5 and 4 go past 0, 1, 2, 3 one at a time, each crossing a small circle. At X=4, in units of H:

| | h=0 | h=1 |
|---|---|---|
| The six large crossings, sizes | 0.41 to 2.8 | 0.41 to 1.2 |
| Their sum, B−A | −0.0108 (one seed, imaginary part 0.0006) | −0.0058 |
| Direct B−A | −0.0112 | −0.0056 |

So 1.2% is what is left when terms up to 2.8 cancel.

- **Partly outside check.** With one photon and six λ, order 0…5 equals D347's changer-free kernel at each X, to 2·10⁻⁵ from X=3 to 7.

**What it means.** The D(−1) state needs the average over 16 orders. At X=2, eight give +H and eight give −H, and the average is zero to 2·10⁻⁶. H is the massless closed level, which D347 says drops out. A−B grows like the first massive closed level, e^(−4π²/X) (ARGUED), so it is small only beside H. The true average is 3.0(4)·10⁻⁴ H at X=3.4 and 0.016 H at X=5 (h=0, one seed).

The closed forms stand for fixed orders. Ω does **not** average to zero. At X=2 the 16 orders fit (NUMERICAL)

    Ω_av = X H e^(−hX) [X²/(4π²) + 3X³/(16π⁴) − hX⁴/(16π⁴)].

## 2. The smallest case

**The light integral.** With SWY (2.16), (2.23) and (3.11), for one photon,

    ∫d⁴w d⁸μ (w̄Jw) exp[−h w̄w + 2iμ̄χ̸μ − i(μ̄wλ+μw̄λ)].

Integrating μ gives w̄(h+J+N/h)w, with N=λχ̸λ. The density in strip length is the part linear in J of the expanded determinant.

- **θ enters only through the photon.** θ is a doublet of SU(2)_L, and w and μ are singlets (SWY table 1). So θ never turns a light string into a light string, at any h (PROVED by symmetry).
- **Dressed vertex.** SWY (3.8) puts all four θ and two X₀ on the photon. By LOCAL-IDENTITY's theorem that cluster is R times the bare photon as an operator, for w and μ on or off shell.
- **So light dressed minus R·bare = 0 at every X and h** (PROVED, given that theorem). It is not ±Ω.
- For λ (1,1,1,−1) both are zero separately: Grassmann λ give spin 2 and the photon has spin 1 (exact). With six λ the integral isn't zero. There the cylinder engine, with SWY's placement at X=1.5, gives an excess of 0±0.002 of the heavy one.

**Where Ω goes.** The cylinder puts changers on alternate lines. SWY puts them on the photon. The vertical segment between the two was calculated directly, as correlators with ξ(a)−ξ(b) and no b insertion, over 16 nestings. The normalisation 4π² comes from bare rows. Ω isn't used.

| Row | Ω from the cylinder | Seam |
|---|---|---|
| 4 λ, X=1.5, h=0.3 and 1, in 24π³kX³e^(−hX) | 1.0000 | 1.0002 |
| 4 λ, X=2.2, same | 0.9998, 0.9993 | 1.0006 |
| 6 λ, X=1.5, in (1+i)hX⁴e^(−hX) | −2026.1 | −2026.0 ± 4 |
| 6 λ, X=2.2 | −2026.1 | −2029 ± 9 |

- The seam enters with a minus sign, so heavy + seam + light = 0. In these units no row's seam depends on h. Six-λ errors are scatter over three seeds and two.
- **Control:** leave out the last changer move, and the answer is wrong by 100%.
- **Forgetting the seam** leaves all of Ω, which gives the edge test's false √g_B term.

**Four λ is a weak test.** Its Ω exists only because one λ order was used, and vanishes in the average (6·10⁻⁶). With six λ it survives.

## 3. Eight λ

- **Same argument.** λ sits outside the photon cluster, and so does every massive string. The operator identity doesn't ask what propagates. Massive levels enter Ω and the seam equally, so none can be dropped from just one. CONDITIONAL, as in the objections.
- **Light placement, all levels summed:** dressed/(R·bare)−1 is 0±0.005 at X=2 and h=0.2 and 1, with photon 2 fixed. On the cylinder's placement it is 0.28 for the same order (h=0). Changers beside the wrong photon give about 50.
- **The direct seam is UNDECIDED**, because changers beside photon 1 are noisy when photon 2 sweeps past. For order (4,0,1,2,3,5,6,7) at X=2, three lattices of growing size give 0.07, 0.31 and 0.23 of XH, against 0.203.

## What failed

- My first light placement gave 10⁶, not 0. Its wide circles crossed a spurious pole.
- Two changers on nearly equal circles drown the signal in noise. A θ circle between them fixes it.

**What this rules out:** noise or an engine fault behind the A–B drift, the light side returning −Ω by itself in SWY's placement, and fixed-order H as the yardstick for ΔS₁.

## Strongest objections

1. **The physical bare density is far smaller than Ω.** At X=3.4, Ω_av is about 0.37 XH and the true bare density 3·10⁻⁴ of H. Cancelling Ω to 0.1% still leaves room for something as big as the physical bare term. Below that only the operator identity speaks.
2. The seam equals Ω by BRST, if the engine and the bookkeeping are right. So the match tests those, not string field theory. There was only one engine.
3. I haven't built the cells where a stub, another photon and the photon cluster meet, or shown that SWY's maps allow the cluster to stay whole there.

**Best next calculation.** One photon, six λ averaged over orders, at X from 4 to 6, where D347's exact kernel gives the true bare density. Compare dressed minus bare with *that* density, taking the cluster's residues exactly instead of sampling them.

## Leaves open

- What is the averaged eight-λ bare density in closed form?
- Does one set of string field theory vertices keep the photon, its four θ and two changers together in every cell?

Nothing here can be observed.
