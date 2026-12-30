# Does S-duality fail on a D3-brane? (D283)

30 December 2026. Work by Claude. No specialist has checked it.

**The claim we tested.** [2602.21281](https://arxiv.org/abs/2602.21281) computes what k D-instantons add to the D⁴F⁴ coupling on a D3-brane. It gets p(k)/k, where p(k) counts partitions. Green and Gutperle's S-duality formula ([hep-th/0002011](https://arxiv.org/abs/hep-th/0002011)) needs Σ 1/d over the divisors d of k. The paper concludes that its calculation "has thus ruled out the conjecture".

**What we find.** At leading order the calculation gives Σ 1/d, for every k. Two steps change:
1. **The centre of mass.** The paper has k^(−7/2). Four bosons, eight fermions and one U(1) volume give k^(2−4−1/2) = k^(−5/2).
2. **The limit.** p(k) is what a regulated integral tends to when one regulator goes first. It includes instantons that sit far apart, which don't belong in this coupling. The connected part is Σ 1/d, and doesn't depend on the regulator at all.

**How it was checked**
- A scout found it first ([clashes](../scouts/clashes.md)).
- A second agent was given only the question and the papers, and got the same answer ([derivation](blind/DERIVATION.md)). Its log shows it never opened this repo. But its brief told it to watch for separated clusters, the order of limits and the power of k, so it was pointed at the right places.
- That agent also did the undeformed k = 2 integral, in 44 dimensions, by Monte Carlo: 1.492 ± 0.015, against 3/2 here and 2 in the paper. NUMERICAL.
- The lead agent checked the connected part for k up to 8 with a different formula, in exact arithmetic (`lead_check.py`).

**What was already known.** Dorey, Hollowood and Khoze ([hep-th/0105090](https://arxiv.org/abs/hep-th/0105090), [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247)) have the key fact: the bulk integral is Σ 1/d and the full Euler number is p(k).

**What it doesn't show.** It checks the leading instanton terms, not the whole S-duality formula. For general k, swapping the limit and the integral is argued, not proved. The size of the k = 1 term is taken from the paper.

**Later:** this became [Gravity 49](../../../papers/gravity/gravity-49/README.md). Its referee tested three instantons directly and pointed out that at k = 2 the equality of the two integrals is argued, not proved.
