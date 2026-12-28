# Second referee's report on the blind answer

27 December 2026. I read only [the blind answer](../blind/REPORT.md) until I had my verdict, then compared it with [the first referee's proof](../referee/PROOF.md). I haven't searched the literature. No specialist has seen this.

## Verdict

**Theorems 1 to 4 hold. PROVED.** I tried to break each step and couldn't. The repairs are small, and none changes a statement. A clean version is in [PROOF.md](PROOF.md).

The key idea is sound and strong: averaging over boosts forwards and backwards gives the same limit, so the average fails to commute only with the past. A second average then commutes with everything.

**More is true than was claimed.** These are mine, so they need a fresh reader:

- **At least half.** For any non-zero rule, on almost every web, in every state, at least half the points of a large region have W(x,x) > M, for every M. This contains Theorem 3(a) and (b).
- **Heavy tails are no way out.** In a homogeneous state φ_x can't even have a proper probability distribution. This includes D = 2.
- **Lattices, fermions and rules that leak a little outside the light cone** are covered too.

## Steps checked

| Step | Finding |
|---|---|
| **1.0** Field of Hilbert spaces, U, J | Right. Numbering the points gives the measurable field. J has norm ≤ 1 by Cauchy–Schwarz for W and its transpose. U commutes with J because W is carried along. |
| **1.0** u and Ju are bounded and U-invariant | Right. n_x is carried along by B, and B fixes 0. |
| **1.0** Mean ergodic theorem both ways | Right. U and U⁻¹ have the same fixed vectors. |
| **1.1** Bound on Tv | Right for Poisson. It isn't needed: cut S off where K holds more than m points. Then ω needn't be Poisson. |
| **1.1** TJ = JT | Right. |
| **1.2** Adjoint by mass transport | Right. It needs only translation invariance of the joint law. Extra randomness in W is harmless. |
| **1.3** "Zero for all large j" | Right. "Large" depends on ω and z, but averages of a sequence that ends in zeros still tend to 0. One subsequence serves all z, as ω is countable. |
| **1.3** Points on the edge of the wedge | Glossed over, but harmless. Let the exception be the closed past wedge, and step 4 still works. |
| **1.4** Second average | Right. The sum moves with j, but every term in it is zero once y₊ < z₊ throughout. |
| **1.5** Algebra and choice of s | Right. s needs only translation covariance. J needn't be self-adjoint. |
| Null vectors, n_x = ∞ | Null vectors are fine. For n_x = ∞ the kernel must be defined by its normalised form. PROOF.md adds the identity to W, which removes both issues. |
| Palm law under B, with extra randomness | Right. One line of proof added. |
| **2** B^jμ, tightness, topology | Right. The law of W(0,0) at a typical point is the same for all j. Δ can be unbounded: its law with ω is fixed, and the constraint is closed for each ω. If Δ has its own randomness, count it as part of ω, with a G-invariant law. |
| **2** Limit invariant, right marginal, finite | Right. |
| **3(a)** Grid | Right, but the order matters: let the cubes grow first, then average over boosts. |
| **3(b)** Trace norm, ergodic theorem | Right. If the mean of t(C) is infinite, truncate it. |
| **3** "Every state has infinite spatial average" | Right for the true limit, so also limsup and liminf. It's an average over *spacetime*, for scaled copies of a fixed convex body. It isn't an average over space at one instant: the state in 4(a) is homogeneous in space. |
| **3(c)** | Right. It needs a measurable choice of states. It also holds almost surely, not just in the mean. |
| **4** Construction, sums, 4(a), 4(b) | Right. Reflections are kept only if the rule respects them. |
| Control: random phases, tracial state, frame rule | Right. |
| Control: tree | **Wrong as written.** W = c·r^distance is real and symmetric, so its commutator is zero. It needs phases, such as 1 on one colour class and i on the other. The point then stands. |

## Attempts at a counterexample

- **Very sparse or rare rules.** These don't help. Only a positive chance that some pair has Δ ≠ 0 is used.
- **W with its own randomness.** Covered. The random phases show it matters that Δ fades at spacelike separation.
- **Bipartite rules.** These come closest. On ℤ³ with form t² − x² − y², take Δ = ±1 for links with t² − x² − y² = 1. Then W can stay at 1 on half the points. So "half" is the best possible constant for lattices. The other half still blows up.
- **A lattice with no boost symmetry.** On ℤ² with form t² − x², each point has three future links, and a finite homogeneous state exists. The theorem fails there, as it should.

**Numbers** ([lattice.txt](lattice.txt), NUMERICAL). Link rule, least average W(x,x): on ℤ² it settles near 0.9 (0.862, 0.887, 0.896 for sides 16, 32, 48). On ℤ³ it climbs from 0.75 to 1.68 for sides 3 to 13.

## How far it goes

| Case | Status |
|---|---|
| Lattice kept by some integer boost, such as ℤ^{D−1,1} with D ≥ 3, link rule | PROVED: no finite homogeneous state |
| Lattice with finitely many links per point | FALSE: a finite one exists |
| Other point processes, invariant under translations and one boost | PROVED (Theorem 1 as is) |
| Rule outside the cone that fades to 0 at large spacelike interval | PROVED |
| Several scalar fields, complex fields | PROVED |
| Fermions | PROVED, and worse: a covariant, causal, finite anticommutator is zero between different points |
| Spin, D ≥ 3, full Poincaré covariance | PROVED: the field vanishes |
| Spin, translations only | Not proved |
| Curved spacetime, de Sitter included; indefinite metric | Not covered |

## Against the first referee's proof

The two agree wherever they overlap, and the methods are different.

- **The blind route gives more** in D = 2, where the first proof left rules that vanish on links OPEN. That gap is now closed. It also needs only translations, and it shows that averages diverge rather than just the largest value.
- **The first route gives more** in D ≥ 3 for fully covariant W: it shows that W itself is constant off the diagonal, with no assumption of causality.
- The first proof's Corollary 4 (φ_x isn't an operator) now holds in D = 2 and for states that are only homogeneous, for causal rules.

## Is the physical reading fair?

Mostly. "Giving up boosts does not help" is right for the state, if the rule still respects them.

**What it does say**
- **Causal sets.** A sprinkling's discreteness doesn't tame φ² at a point in any homogeneous state. A cut-off set by the density alone isn't possible while the commutator is Lorentz covariant and causal.
- **The Sorkin–Johnston state.** It has the smallest total W(x,x) in any finite region. So its average must grow without limit as the region grows, and it doesn't settle to a finite homogeneous vacuum on infinite flat space.

**What it doesn't say**
- **Nothing is wrong with fields on finite regions.** The state exists there and is finite. If growth is logarithmic, the effect could be tiny even for a huge region. The theorem gives no rate.
- **It doesn't rule out smeared fields.** φ at a point has infinite variance in ordinary field theory too. The new content is that the web doesn't cure this.
- **It doesn't rule out a universe with a beginning.** Theorem 4(b) gives a finite state shared by all observers who set out from one point. But fluctuations at typical points must grow without limit with age, in flat spacetime. Expanding spacetimes aren't covered.
- **It doesn't say Lorentz symmetry must break.** One way out is a state that depends on where things are, as real states do. Another is a commutator that isn't exactly covariant.

**Does it meet the bar?** No. It's a clean, general no-go that specialists in causal set field theory could use, if the literature search finds nothing earlier.
