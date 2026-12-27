# Gravity 26: is C>0 a hidden assumption?

Reviewed: `manuscripts/records/body.tex`. Script: `g26_hidden_assumption.py`. Here k=d/dλ, k·n=−1, S=−R²θ_n, 8πT excludes Λ.

| | Verdict | Severity |
|---|---|---|
| O1 | Partly: true for the literal class, but the decisive hypothesis is never stated as one | MAJOR, one-line repair |
| O2 | Confirmed (scope limit) | MINOR |
| O3 | Confirmed, if "positive mass" becomes m≥0 | – |

## O1

**What the paper defines.** Lines 41–47: "the ingoing Vaidya–de Sitter solution"; "The mass is smooth and positive, m_v≥0, and m becomes constant at a finite **advanced time**". One such chart, with v increasing to the future, gives v'>0 on every cut, so C=S(0)=2R/v'>0. So "not implied" is too strong, and within this class I found no error in Theorem 2's proof.

But v'>0 and C>0 appear only inside a proof (l.61, l.66). They amount to **θ_n<0 at the first cut**, a transverse datum the record excludes (l.9), and the sign later used to tell the horizons apart (l.96).

**Are the C≤0 solutions regular? Yes.** Put r=R−Su/(2R), with u=0 on the horizon. Then

ds² = −2dλdu + G(λ,u)dλ² + r²dΩ², T = −R R''/(4πr²) dλ⊗dλ.

G is smooth at S=0: its denominator is −6R²r. SymPy confirms the Einstein equations. The density is smooth and nonnegative for either sign of S; the dominant energy condition holds.

The mass is smooth (m'=−SR''/2). It **falls** towards the future while S<0, then rises. There "m_v≥0" survives only with v running backwards, so C<0 does break "advanced time" and "gaining mass" on early cuts.

**Still the event horizon? Yes**, as the boundary of the past of the expanding region. The early cuts border the white-hole region and have θ_n≥0, the *cosmological* sign, so l.96 fails there.

**The paper's own past extension is of the same kind.** There m=m₀>0 and R'=const>0, so at R=0 S=−2m₀/R'<0. Hence S vanishes at a finite earlier affine parameter (v→−∞), and beyond it the horizon enters the white-hole region. C≤0 just records it earlier, with dust there.

**Recomputed rates** (y₀=8, cap from v(b) onwards):

| C/J | 2m at first cut | y_b=2.8 | y_b=2.791 |
|---|---|---|---|
| 0 | 0.24415 | 0.32905 | 3.7461 |
| −0.396 (Nariai, 2m=0.3849) | 0.38490 | **0.12006** | 1.3669 |

The claimed 0.329→0.12 is right but understates the effect. Unless the *initial* mass is also kept below Nariai, C↓−J sends F_* and F_b to **zero**. With that limit, the 1/x_b divergence survives, smaller. If the cap also covers the recorded cuts, the least cost over C≤0 stays below J²·3y₀⁵/8≈1.0 (0.786 at y_b=2.7902, against 63.2), so the divergence disappears.

**Severity.** The lower bound rests on S(b)>J, which is exactly θ_n(0)<0. It isn't FATAL, because the literal class supplies it. Anyone who reads "advanced time" as an explicit hypothesis could call it MINOR.

**Replacement for Theorem 2:**

> Let R_b<R_N. Consider null-dust continuations in which the whole closed record lies in one ingoing chart (vaidya) with v increasing to the future (equivalently θ_n<0 at the first cut, C>0). A smooth continuation with 0≤m_v≤F for v≥v(b) exists precisely when F>max{F_*,F_b}. [Whole-record version unchanged.] The sign condition cannot be dropped: if θ_n(0)≥0 is allowed, regular null-dust horizons with the same record exist for every F>0.

Theorem 1's radius threshold does not depend on the sign of C. Abstract: add "and negative ingoing expansion at the first cut".

## O2

Spherical symmetry (checked on the paper's FLRW horizon) gives k(θ_n)+θ_kθ_n=−1/R²+Λ+8πT_kn, hence **S'=1−ΛR²−8πR²T_kn**. The dominant energy condition requires T_kn≥0, which only lowers S.

**Realisable.** Take mass function m=M(λ)+q(λ)(r−R), with q≥0 supported inside the recorded interval. On the horizon 8πT_kn=2q/R², while T_θθ=0 and T_kk are unchanged, so the pullback is identical. This null dust plus string dust obeys the dominant energy condition near the recorded horizon, since R''<0.

Choosing ∫2q dλ just below C+J keeps S>0 throughout but makes S(b) arbitrarily small. Then F_* (with J replaced by S(b)) and F_b both tend to zero. This covers a neighbourhood of the record and, after q ends, the full Vaidya future; I built no global past.

The divergence needs T_kn=0 on the record *and* θ_n(0)<0, not "pure null dust" as such.

**Add after Theorem 2:**

> This bound is special to matter with T_kn=0 on the record. Other matter obeying the dominant energy condition, with the same pullback, can make the required later rate arbitrarily small.

## O3

**C>0 is automatic.** If the generator starts at a regular centre and all matter is ingoing null dust, then S=0 at R=0 and C=∫_centre^first cut h dλ>0, because R<R_N. Conversely, S(R=0)=−2m/R'≤0 when m≥0, so a null-dust generator followed back to R=0 meets either a regular centre or a white-hole singularity.

**The infimum is still C→0⁺.** Take m=0, slope c>R'(0), then brake smoothly just before the first cut. In the short-brake limit C→g(R(0))/c. So every C in (0, g(R(0))/R'(0)) is reachable with m, m_v≥0, and large c gives C→0. Theorem 2 caps nothing before the record, so its proof is unchanged. The generator leaves the centre before the dust arrives, so any singularity lies inside the horizon.

**Required edit:** line 47's positive mass excludes the initial de Sitter region. Use:

> The mass is smooth, nonnegative and nondecreasing in advanced time, and vanishes before some advanced time; the horizon generators start at the regular centre of that initial de Sitter region.

Theorem 2 then stands as printed, with C>0 *derived*. Replace the static past (l.81) with this extension.
