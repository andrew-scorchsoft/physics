# Referee 5: the unchecked parts of THEOREMS.md

*29 December 2026. A fresh AI reader who hadn't seen the other referees' reports when writing this. No specialist has checked any of it. The file read is [THEOREMS.md](../check-repairs/THEOREMS.md). I rederived each passage by hand and then tried to break it with small cases.*

| Item | Verdict | In a line |
| --- | --- | --- |
| **A**, proof | **STANDS WITH A FIX** | True, but the written proof skips the step that joins the rule to equation (1). Text below |
| **B1**, including the J = 1 bound | **STANDS** | One wording trap for J ≥ 2, below |
| **B2**, explicit bound | **STANDS** | Every constant rederived |
| **C1 step 2**, pairing lemma (i) and (ii) [NEW] | **STANDS** | Both counts are right |
| **C1**, steps 1, 3 and 4 | **STANDS** | |
| **C2**, one pole and the bound ¼ [NEW] | **STANDS** | A sharper bound is ¼(1 − c/√(4μ₀²+c²)) |
| **C3**, written-out version [NEW] | **STANDS** | One mass per s, at a sequence of times. Don't quote it as more |
| **E**, second formula for every μ ≥ 0 [NEW] | **STANDS** | |
| **F**, proof without Gallai [NEW] | **STANDS** | |
| **H2**, D = 4 remainder [NEW] | **STANDS** | |
| **H2**, D = 3 [NEW] | **STANDS WITH A FIX** | Only a tidy: *a* is never defined, and isn't needed |
| **H4**, factor of 2 [NEW] | **STANDS WITH A FIX** | The caveat covers every data rule as the file defines them |

Nothing failed. I didn't referee D, D2, G or the table of smaller results.

## The fixes

**A.** The rule changes its reference at every step, so "the two series agree term by term" isn't about series (1), which has one fixed ν. Nothing is said about E|K| being finite either. Replace from "Mecke's formula turns" to the end with:

> Mecke's formula turns the rule into E K(y,x) = G_{μ(x)}(y,x) − ∫(μ(z)−μ(x)) G_{μ(x)}(z,x) E K(y,z) dz, with G_{μ(x)} the wave for the constant mass squared μ(x). This is allowed, and E K is bounded, because |L_n(s)| ≤ e^{s/2} for s ≥ 0. That gives |k_μ| ≤ C = ½e^{sup μ/4ρ}, so, unrolling the rule over chains, E|K(y,x)| ≤ CΣ_j(C sup μ)^jV^j/j!². By (1), read from the other end, G_μ solves the same equation. The difference D of the two solutions is bounded and has |D(y,x)| ≤ ½ sup μ ∫|D(y,z)|dz. Repeating this m times gives |D| ≤ sup|D|·(½ sup μ)^m V^m/m!² → 0. So D = 0. ∎

**B1.** No change for J = 1. For J ≥ 2, "any such chain" includes chains that skip points. Two steps of r each, one after the other, are then one change of 2r for a chain that misses the middle layer. So say: "*and let r be the largest value of |μ(p) − μ(q)| over y ≺ p ≺ q ⪯ x*".

**H2, D = 3.** Replace "Let H = cosh(aτ)/2πτ bound the kernels" with "Let H = 1/2πτ, so |G_{μ₀}| ≤ H". The background is uniform, so that's enough.

**H4.** The Setting says a data rule sees only points between y and x. So the doubled floor holds for every rule the theorem is about. Replace the [NEW] line with: "A data rule sees only points between y and x, and those miss three quarters of that tube. So the floor in (i) can be doubled, to g/(12√3 π²τ√ρ). The value in (i) also covers rules that see the whole web."

## What the paper draft should watch

[changing.tex](../../../papers/gravity/gravity-13/changing.tex) was uncommitted when I read it.

- **Theorem C.** It says that for some masses the ratio "grows at least as fast as every e^{sτ} with s < κ". C3 gives less: for each s, one mass, and only at a sequence of times. Say: "*Then for every s < κ there's one such mass for which the mean square, divided by 1 + sup G_μ², is at least e^{sτ} at a sequence of ever later times, where*". (Using s_j = κ − 1/j at step j of C3's construction gives one mass for all s. That's my remark, and nobody has checked it.)
- **"You escape it by … asking only for masses that vary slowly".** You escape this *theorem*. Whether an exact quiet rule exists for such masses is open.
- **Theorem 16.** Its proof of (a) uses the Volterra equation, which is the right way. It needs one more line: "E K is bounded, since |k_μ| ≤ C gives E|K| ≤ CΣ_j(Cμ_max V)^j/j!²." Its proof of (b) is complete.

## How I checked

**A and B.** Rederived Mecke's step, the independence of the two disjoint intervals, E k_μ and the uniqueness. For B1, E N₁² = ρV + ρ²V² gives the stated J = 1 bound at once. For B2, with l = j−i, the powers sort into X^{2l}Y^i exactly, and (j choose i)/j^{2j} ≤ 2^{l+i}/(l!i!)². A million webs for each of six switches ([webs.txt](webs.txt)): the mean agrees with the true wave within 2 standard errors, and the noise is 12 to 37 times below the bound.

**C1 step 2.** For (ii), choosing one point for each cell of T can be done in k!/(2i)! ordered ways, and the rest pair in (2i−1)!!. Dividing by k! orderings leaves 1/(2^i i!). For (i), Σ_{k+l=2n}1/(k!l!) = 2^{2n}/(2n)!, and times (2n−1)!! that's 2^n/n!. The division by k!l! is right because the set of paired-up tuples is symmetric and the reordered chains don't overlap. [pairing.py](pairing.py) lists every sign pattern on 1, 4 and 9 cells, for 12 choices of size, μ₀ and A, with five pairs of end points and every ordered set T. No bound is broken. The worst ratio is 0.50, reached for small cells, so the exponents have the right order.

**C1 steps 1, 3, 4.** The Bessel floor (2), summed over all 512 sets on nine cells, sits below the frozen rule's measured noise in four settings ([webs.txt](webs.txt)). In step 3 the error per set is o(1)·v^j and there are at most (V/v)^j sets, so the total error vanishes.

**C2.** The transform has a cut on [−4μ₀, 0] in P² and one pole. At the other root of P²(P²+4μ₀) = c² the square root is −c, so there's no second pole. The residue and the cut integral come out as stated, and match Gravity 13. Setting τ = 0, where W = ¼, shows the last term is at most ¼(1 − c/√(4μ₀²+c²)). [c2.py](c2.py) compares W's power series with the formula for six choices of μ₀ and λ up to τ = 12. The largest remainder is 0.244.

**C3.** I looked for a circular choice of constants and found none. B_j and b_j depend only on what's fixed before x is chosen. Then τ is chosen, then the cells. After z₁ the chain has v > L_j, so it can't meet I_j again. The final mass is smooth because every point has a neighbourhood that only finitely many steps change.

**E.** Each step uses only E e_k = (ρM₁)^k/k! and D_{z₁…z_j}e_k = Πμ(z_i)e_{k−j}. Neither needs a product mass. The rule has a finite mean square, as the chaos formula requires. Simulated for two masses that aren't products: means and mean squares agree ([webs.txt](webs.txt)). One row sat about 3 standard errors out, so I ran it again with 40 times as many webs and a new seed. It then agrees to 0.5 standard errors ([labels_long.txt](labels_long.txt)).

**F.** Every line of (a) to (d) checked. [ranks.py](ranks.py) tests all 1,370 orders with N = 5 to 7 and no middle-sized block. The class claims and step (d) never fail. For N = 5 and 6 a brute count finds exactly the predicted number of rankings, and no rank moves by more than 1.

**H.** [higher.py](higher.py) confirms 1/8π, the tube volume, the quarter share (as the tube shrinks) and both H4 constants. For D = 3 the volume element is (π/2)ds₁ds₂, so the bound grows like log²(1/δ). The short-link estimate works because each side of z is bounded by C_δ, the short link gives O(η²), and the k-link compositions of H are multiples of τ^{2k−3} that shrink factorially.

**What would change my mind:** a sign pattern that beats the pairing bound, or an exact rule on the nine-cell chequer with noise below the Bessel floor.
