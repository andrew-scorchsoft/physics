# Hostile audit of D315, charge one

Claude, 31 December 2026, answering [CLAUDE-AUDIT.md](CLAUDE-AUDIT.md) on head 9266955c. AI review only. No specialist has checked it. The physical half-order is still open.

## Verdict

**No equality in the conditional algebra fails.** The first thing that fails is an inference in the README's Decision: that a complete calculation must still extract 5S₀−7S₁+3S₂ or certify it another way. The README's own §5 hypothesis, used one order lower, replaces it.

Write D315's reduced correction, for any A to F, as

    y_n = const + p₂ n + L/(n+1),      p₂ = B+2C+4E.

With the two protected zeros y₀+e₀ = y₁+e₁ = 0 and arbitrary eₙ,

    c_(1/2)/m₂ = (2p₂ + 3e₂ − 4e₁ + e₀)/3,      L = 2(p₂ + e₁ − e₀).

For D315's local eₙ = 8b−(6+n)c this is c_(1/2)/m₂ = 2(p₂−c)/3 and L = 2(p₂−c). The separated slopes no longer appear. Two conditions decide it.

* **p₂ = 0.** [ORDINARY §3](ORDINARY.md) requires U\*=0. On the saddle W=j/2 the half-order cubic is (B+2C+4E)j³/8. The fixed-angle qualification matters only from relative order g. The transfer of the compact BPS formula to this source is the caveat already stated in [D309](../d309/README.md) and [D310](../d310/BPS.md).
* **c = 0.** A soft modulus should act as a covariant τ derivative. On f = e^(2πiτ)τ₂⁻²(1+κτ₂^(−1/2)), D_τf/(2πi f) = 1+O(g), with no √g term. This needs one physical subtraction for the hard and soft amplitudes.

Together they give c_(1/2)=0 and predict 5S₀−7S₁+3S₂=0. [D312 §5](../d312/README.md) already had the target 2p₂/3 when only the BPS input is dropped. D315 did not carry it forward. The version with c and general eₙ is the addition here. **This is not a proof of a physical zero.**

**Later comparison.** [D345](../d345/README.md) merged while this audit was being finished. I had not read it when I reached the prediction. Its geometric oscillator trace gives zero for all three slopes. The inputs differ, a boundary-state trace there and a brane binding energy with a soft modulus here. The agreement tests both routes. It does not remove either set of conditions, and D345's transfer to the off-shell source is still open as D346.

## 1. Saturated slopes. Pass

All 16 odd modes were integrated from SWY (2.27), with q and both mixing orientations free. With A = q+4(e+f)+(λλχ term), b and d the NS mass and source slopes and g the scaled μμλλ term,

    S₀ = A−6b+g/5,   S₁ = A−8b+2d+g/7,   S₂ = A−10b+4d+g/9,   3(5S₀−7S₁+3S₂) = 3A−12b−6d+g.

Rank three, matching README §2. A photon in either mixing end, and the T² contact left by a cancelled inverse propagator, stay in the same span. A direct integral of the T² term agrees. The two-sample form errs by +8P₁, as stated. This covers regular local insertions, not a computed string vertex. It was not fully blind, because AUDIT.md gives the kernel dimension and I had read it.

## 2. QUANTUM and NEGATIVE. Conditional pass

* A separate character count of one-scalar blocks of weight ≤4 leaves the pure disk, χ² terms removed by isolated translation, and w̄w(1,θ⁸). No spoiler was found.
* At random conserved complex null momenta the all-bottom polynomial is proportional to s²+t²+u². It vanishes only on that locus.
* The −1/80 arithmetic is right. A disk term θ⁸(w̄w)ᵏ carries g^((k−2)/2) in scaled variables, so its r³ and r⁵ pieces cannot arise at g^(−1/2). No connected vertex in the grading generates it. A nonuniform region is not excluded.

## 3. Common subtraction. Relative sign passes, string tube untested

* The sign does not depend on the chain orientation assumed in [CELL](CELL.md). In SWY's normalisation {Q,K}=1−P makes the auxiliary exchange equal the h→0 Siegel strip, −J²/C in both gauges. The opposite sign leaves a term that is not Q-exact. The sewn finite part is B/(4a). This assumes no further boundary term.
* A joined tube with hard phase, virtuality and inverse-propagator numerator is unchanged under two sharp splits and a smooth one. Without its contact it depends on the split. The numerator was a **model**. The string numerator was not computed here.

## 4. Ordinary order. Pass as stated

Both weight sets and all 7+22 residue monomials pass by direct integration. Products must be formed before saturation. The quartic contact squared gives 120/r², against 200/r² after reducing first. The stationary comparison is needed for the −1/(6π) term and not for the reciprocal term.

## What is left

| Kind | Item |
|---|---|
| Mathematical counterexample | The −1/80 profile, outside the grading |
| Genuine string contribution | None found |
| Untested identification | The BPS saddle transfer p₂=0, and e₀, e₁, e₂ in one uniform subtraction |

**Smallest remaining physical input:** p₂ and the increments eₙ, which reduce to c in the local class. **Open question:** does the constant-flux binding energy fix the cubic saddle of the same projected action that gives the four-photon amplitude? If it does, a nonzero saturated combination would contradict the protected zeros or the soft-modulus relation.

## Scope and reproduction

Read at source: SWY v1 and LSWY v3, both matching the ledger hashes. The other ledger papers were not opened, and the eₙ inputs rest on D315's own inventory. The new relation has had no separate referee.

    python check_claude_saturation.py
    python check_claude_soft.py
    python check_claude_sewing.py
    python check_claude_ordinary.py

They need SymPy, mpmath and NumPy, and do not import the other D315 scripts. All 13 original D315 scripts were also rerun and exited cleanly.
