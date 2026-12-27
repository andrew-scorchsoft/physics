# Proofs

> **Superseded on 27 December 2026.** Use the proofs in [Gravity 13](../../../../papers/gravity/gravity-13/README.md). [A second referee](../../final-checks/referee-growth/REPORT.md) found that Theorem A holds, that **the proof of Theorem B below has a gap** (the theorem is true, with a new proof), and that the last remark of Proposition C is **FALSE**. We've kept the text below as it was and marked the faults.

[A separate AI agent](../../referee-nogo/REPORT.md) checked these line by line. Theorem A survived unchanged. We've corrected Theorem B and the extensions as it asked, and nobody has re-read those corrections. No specialist has checked anything here.

## Setting

- Π is a Poisson sprinkling of density 1 in D-dimensional Minkowski space, D ≥ 2. An interval of proper time τ has volume V = c_D τ^D.
- The field: φ(0) = 1 and φ(x) = Σ_{y≺x} U([y,x]) φ(y) for x ≻ 0. The point x is added to Π if it is not already there. U is a real function of the order of the elements strictly between y and x.
- For Bφ = 0 with weights w and diagonal a, U = −w/a.
- **Hypothesis (H).** U is bounded, |U| ≤ M, and U = c + Ũ with c constant and |Ũ| ≤ A exp(−γ min(ℓ, n^{1/D})). Here n is the number of elements between, and ℓ is the length of their longest chain.
- **Hypothesis (N).** Ū(V) = E U is not zero for every V.

(H) covers every finite-layer operator, sharp or smeared, with any number of layers and any weights. It covers Johnston's link sums (U = −λ if nothing is between, else 0) and chain sums (U constant). It covers weights that depend on chains, links or any other feature of the interval, if they die off exponentially in proper time.

## Theorem A. The mean square grows exponentially

**Under (H) and (N) there are σ > 0 and C > 0 with E φ(x)² ≥ C e^{στ} for every x at large enough proper time τ from 0.**

### Step 0. Averages

- φ(x) is a sum over chains 0 = y₀ ≺ … ≺ y_k = x of products of U. |φ| ≤ (1+M)^{N(x)} with N(x) Poisson, so all moments are finite.
- Links of one chain use disjoint intervals, and no chain member lies in another link's interval. So averages of products factorise. E φ(x) = g(τ) with g = Ū + Ū∗Ū + … . This converges, is continuous, and is bounded by Γ on bounded τ.
- g is not identically 0, or else Ū = g − g∗Ū would be 0. So there are 0 < α < β and κ > 0 with |g(τ)| ≥ κ for α ≤ τ ≤ β.

### Step 1. Variance from below

D_z F = F(with z added) − F. Theorem 1.1 of Last and Penrose, [0909.3205](https://arxiv.org/abs/0909.3205), says E F² = (E F)² + Σ_n (1/n!) ∫ (E D^n_{z₁…z_n} F)² dz. Keeping only ordered configurations,

E φ(x)² ≥ Σ_n ∫_{0≺z₁≺…≺z_n≺x} (E D^n_{z₁…z_n} φ(x))² dz.   (1)

### Step 2. Exact form of E D^n φ

Fix 0 = z₀ ≺ z₁ ≺ … ≺ z_{n+1} = x and ζ_i = z_i − z_{i−1}. A chain contributes to D^n φ only if every z_i is in it or inside one of its links. Otherwise the term does not change when z_i is added. So every chain member is comparable to every z_i and lies in one region [z_{i−1}, z_i).

For a link (u,v) with the set A = {z_i,…,z_k} inside it, |A| = m ≥ 1, the average weight is K_m(u,v) = E D_A U. The constant c drops out, so |K_m| ≤ 2^m A E e^{−γ min(ℓ, n^{1/D})}. (Adding points only raises ℓ and n.) An interval of proper time s holds a stack of about s disjoint intervals of fixed volume, each occupied with fixed probability. So ℓ and n^{1/D} are at least a constant times s, apart from probability e^{−const·s}. Hence

|K_m(u,v)| ≤ A' 2^m e^{−γ' τ(u,v)}.   (2)

On region i use L²(μ_i), where μ_i is volume on the open interval (z_{i−1}, z_i) plus a unit mass at z_{i−1}. Let X_i(u) be the sum of all averaged chain pieces from 0 to u, where u is the first chain member in region i, with D applied for z₁…z_{i−1}. Let G_i be the averaged sum of chain pieces inside region i: the identity plus the kernel g. Then X₁ is the unit mass at 0 and

X_{i+1} = (G_i X_i)(z_i) δ_{z_i} + Σ_{m≥1} K_m G X_{i+1−m} (+ the m-point links that end exactly on z_i, which start one region earlier).   (3)

The first term means "z_i is in the chain and is reached without jumping another z". Also ‖G_i‖ ≤ Γ₁, which depends only on β, by Lorentz invariance.

### Step 3. Boost neighbouring steps apart and every jump term dies

Take all ζ_i with proper time in [α, β] and energy in [E, E²], pointing within 30° of +x for odd i and −x for even i. Then ζ_i·ζ_j ≥ E² whenever i and j have opposite parity.

**Claim: the Hilbert–Schmidt norms η_m of the K_m terms in (3) satisfy Σ_m η_m b^m → 0 as E → ∞, for every b.**

- *m = 1.* u = z_i − p and v = z_i + q, with p in the interval (0, ζ_i] and q in (0, ζ_{i+1}], or endpoints. The points with τ(p) < δ or τ(q) < δ (near the corner or near the light cone) have a measure that tends to 0 with δ, uniformly by Lorentz invariance. The end points have proper time at least α. Otherwise p·ζ_i ≤ β², because ζ_i − p is causal. So p and ζ_i differ in rapidity by at most a constant R(δ), and the same holds for q. The rapidity between ζ_i and ζ_{i+1} tends to infinity, so p·q → ∞ uniformly. Then τ(u,v)² ≥ 2p·q → ∞ and (2) gives K₁ → 0. Take E → ∞, then δ → 0.
- *m = 2.* τ(u,v)² ≥ 2p·ζ_{i+1}, and the same argument applies.
- *m ≥ 3.* The link spans at least m−1 whole steps, so τ(u,v)² ≥ 2 Σ_{opposite parity} ζ_i·ζ_j ≥ const·m²E². Then η_m ≤ const·2^m e^{−const·mE}, and the sum tends to 0.

### Step 4. Induction

Write X_i = c_i(δ_{z_{i−1}} + r_i) with c_{i+1} := (G_i X_i)(z_i). Claim: ‖r_i‖ ≤ θ and |c_{i+1}| ≥ (κ/2)|c_i|, for small θ and large E.

- c_{i+1}/c_i = g(ζ_i) + (G_i r_i)(z_i). The second term is at most Γ₁'θ ≤ κ/2 for θ small.
- r_{i+1} is the sum of jump terms divided by c_{i+1}, so ‖r_{i+1}‖ ≤ Σ_m η_m Γ₁(1+θ)(2/κ)^{m+1}. By Step 3 this is at most θ once E is large.

It starts with r₁ = 0. So **|E D^n φ(x)| ≥ ½ (κ/2)^{n+1} for all n and all these configurations**, with one fixed E.

### Step 5. Count configurations

- Let χ_± be the indicators of the two allowed step sets and W the volume of each. For D = 4, W is of order E⁴. For D = 2 it is of order ln E. In every D ≥ 2 it tends to infinity with E. **This is the only place where Lorentz invariance enters, and it is essential.**
- Take n + 1 = 2N steps. By (1), E φ(x)² ≥ ¼ (κ/2)^{4N} h^{∗N}(x), where h = χ₊∗χ₋.
- h/W² is a bounded density with compact support and mean m = (m₀, 0) by symmetry. The local central limit theorem gives h^{∗N}(x) ≥ C W^{2N} N^{−D/2} for x = (τ, 0) and N = ⌊τ/m₀⌋.
- So E φ² ≥ C' N^{−D/2} (κ²W/4)^{2N}. Choose E so that κ²W/4 > 1. The rate is positive. ∎

### Extensions, same argument

- **Smooth sources.** (The first boosted step must be boosted relative to the source, not only to its neighbour. The growth is along a fixed frame.) Let aφ + Σwφ = J with J bounded and of compact support, and the averaged field φ̄ not identically 0. Pick z₁ in a compact set where |φ̄| ≥ κ', and use c₂ = φ̄(z₁). The first region is now supp J up to z₁. It is compact, so the rapidity argument holds in the source's frame.
- **Blurring.** For Φ = ∫h φ with h smooth and compact, the last factor g(ζ) becomes ∫h g. The last region is compact, so the same argument applies. ∫h g is nonzero for a set of z of positive volume, because two functions supported in a forward cone can't convolve to zero unless one is zero. The growth rate has a positive lower bound with a different prefactor.
- **Almost surely.** By Mecke's formula and Paley–Zygmund, for each T a small region at proper time T from 0 has a positive chance of holding an element with φ² ≥ ½Eφ². Boosted copies of that region have pasts (back to 0) whose overlap volume tends to 0, so the events become independent. **So with probability 1, one single sprinkling has infinitely many elements at proper time in [T, T+1] with φ² ≥ ½C e^{σT}, for every whole T.** This says nothing about the typical element. **It isn't evidence of growth either:** if U(empty) ≠ 0, an element above k unrelated ones has φ = U(k unrelated) + kU(empty)², and every k occurs infinitely often at every T.

## Theorem B. The √ε law is a true lower bound for the full operator in 4D

> **Not proved as written below, though true.** [The second referee's report](../../final-checks/referee-growth/REPORT.md) lists the faults and gives a complete replacement, which also shows growth at every large τ. Appendix C of the paper has the new proof.

D = 4 only. In 2D the mean square is far below the volume-only value.

Let the weights be the smeared finite-layer ones, with averaged operator stable and G_reg the averaged Green function without its δ/a part. Then in units of ℓ_k = ℓε^{−1/4}, the rate of ln rms φ satisfies

**lim inf_{ε→0} rate/√ε ≥ ½|a|(4π∫τG_reg² dτ)^{1/2}, which is 1.29 for the L=5 operator.** The rate means lim sup of ln(Eφ²)/(2τ).

- In units of ℓ_k the density is 1/ε, g = ε r̂ with r̂ = aG_reg, and |K_m| ≤ const·ε^{1+m}2^m e^{−V/2}.
- Repeat Step 4 with |r at z_{i−1}| ≤ θ and ‖r inside the region‖ ≤ θ√ε. (Corrected: we first asked for θ√ε for both, which is false at z_{i−1}.) Every term scales the same way. An interior point carries measure 1/ε, so atom to interior is ε^{m+1/2}, interior to interior is ε^m, and evaluation of r at z_i is at most a constant times θε. All are compared with g ~ ε. So the estimate is uniform in ε ≤ 1.
- Fix cut-offs: α ≤ τ ≤ β and |r̂| ≥ κ. Instead of the two cones, only ask that neighbouring steps satisfy ζ_i·ζ_{i+1} ≥ Ω. With m−1 spanned steps V ≥ const·(mΩ)², so the m-sum still vanishes as Ω → ∞. Then |c_{i+1}/c_i| ≥ (1−θ)|g(ζ_i)|.
- Take the Laplace transform of (1) with e^{−σt}. Let P be the normalised measure ∝ g² e^{−σt} d⁴ζ/ε and N(σ) its total mass. The transform is at least Σ_n [(1−θ)²N(σ)]^n P(all neighbours satisfy the condition).
- The operator on L²(P) with kernel 1(ζ·ζ' ≥ Ω) is symmetric. By Jensen for its spectral measure, that probability is at least (1−δ)^n for even n, where δ = P×P(ζ·ζ' < Ω).
- As σ → 0, energies under P are of order 1/σ and directions are independent and uniform, so δ → 0. Also σ²N(σ) → 4πε∫τ r̂² dτ over the cut-off range.
- The transform diverges when (1−θ)²(1−δ)N(σ) ≥ 1. So lim sup ln(Eφ²)/τ ≥ σ₀(1 − o(1)). (A lim sup only. The referee sketches how to get every large τ, but that isn't written out.) Let ε → 0, then remove the cut-offs. ∎

**Matching upper bound: CONJECTURE.** (1) also has terms we dropped.

## Proposition C. Lorentz-invariant discreteness alone does not force growth

Define the field straight from the source by φ(x) = Σ_{y≺x} k(n(y,x)) J(y), with k bounded and J bounded and starting at a finite time. Then |φ(x)| ≤ sup|k| sup|J| N(x), and the mean square of N(x) grows as a power of the time since the source began. (Corrected: we first said "almost surely", which is false over a whole slice of time.) So **no exponential growth is possible, for any bounded k.**

- Massless, D = 4: k = 1/(2π√6) on links, 0 otherwise. This is Johnston's propagator, and its average tends to the retarded Green function (KNOWN, [0806.3083](https://arxiv.org/abs/0806.3083)).
- Massive, D = 4: add f(n) = −m J₁(mτ_n)/(4πτ_n) with τ_n = (24n/π)^{1/4}, the light-cone interior part of the continuum function. For mℓ ≪ 1 its average tends to the continuum one. ∎

**FALSE as first written:** "If k(0) ≠ 0 or a diagonal is added, φ also obeys a field equation, K⁻¹φ = J." With no diagonal, K has no inverse: two unrelated elements above one element always have equal φ. It holds only if a non-zero diagonal is added. Its weights depend on the order only, but they do not satisfy (H).
