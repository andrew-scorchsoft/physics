# Does the no-go carry over to expanding space?

*27 December 2026. Worked out by the agent given the flat-space result. Nobody has checked it since, and no specialist has seen it. The proofs are in [PROOF.md](PROOF.md).*

> **Corrections from [a fresh referee](../referee-3/REPORT.md), 28 December 2026.**
> - **The clash with the 2018 paper is narrower than this report says.** That paper is about pairs of points, so growth of W(x,x) alone doesn't contradict it. The conflict rests on smoothed fields, and only for mass √2 in 4D. For its other masses the paper may be right.
> - **We missed an earlier result.** Aslanbeigi and Buck ([1306.3231](https://arxiv.org/abs/1306.3231)) had already found that this field's SJ state is "ill-defined in even dimensions". Ours is the version on a web.
> - **Most of the pair growth in our table isn't the real divergence.** It's small webs climbing towards the smooth value. The steep rise starts beyond T = 1.5.

## Answer

**Yes for the full symmetry of de Sitter space, no for the symmetry of an expanding universe.**

- **No finite state shares all the symmetries of de Sitter space.** This holds in every dimension from two up, for the usual rules.
- **An expanding patch does allow a finite state.** It can look the same everywhere, in all directions, and at all times once you allow for the stretching of space. The patch's own web fixes it. Flat space forbids the matching state.
- **There is a clash with the 2018 paper,** about what happens in the middle of its slab. The averages it plots do settle, and we get the same ones. But they are averages over the whole slab, and nearly all its points lie near the edges. In the middle, both the field's spread and the pair averages keep growing.

| Statement | Label |
| --- | --- |
| 1. No finite de Sitter invariant state, D ≥ 2, for links, ½C and all chain or path sums. Extra randomness doesn't help if the mean of W(x,x) is finite | PROVED |
| 2. The same for the link rule, even with infinite mean | PROVED |
| 3. Link rule: a finite state exists that keeps space translations, rotations and the de Sitter time translation, in the expanding patch and on the whole space | PROVED (whole space needs density over 0.36 in D = 4) |
| 4. Link rule: the slab average of W(x,x) in the Sorkin–Johnston (SJ) state stays bounded for ever | PROVED (same condition) |
| 5. Link rule, D ≥ 3: at mid-slab W(x,x) → ∞ as the slab grows | PROVED (density over 0.72 in D = 4) |
| 6. In D = 4, pair averages at fixed separation also grow at mid-slab | NUMERICAL |
| 7. In D = 2, W(x,x) grows at mid-slab too | NUMERICAL |
| 8. "No finite state looks the same everywhere and at all times" holds in flat slices of de Sitter space | FALSE, by 3 |
| 9. For the massless D = 2 rule, no finite state has the flat-slicing symmetries | CONJECTURE |

"PROVED" means there's a written proof that only its author has checked.

## Which steps carry over

| Flat-space step | In de Sitter space |
| --- | --- |
| Boost average of a point's neighbours | Holds. It needs the Howe–Moore theorem, because the point's symmetry group is now all the boosts and rotations |
| Mass transport | Fails as written, as no translations do the job. It isn't needed: any timelike pair can be moved to any other with the same separation and order |
| Which points still fail to commute with the average | **Changes.** The past of the point, and also the past of its *antipode*. For links both drop out, since very distant points are never linked |
| Second average | Holds for links. **Fails** for rules that don't fade with distance, like ½C |
| A shorter route for those rules | Holds. W(x,x) is the same everywhere, and a pattern found in every web makes it as large as you like |
| Averaging over boosts to remove "it may pick a frame" | **Fails**, and so does the conclusion. A finite state exists |

**Why an expanding patch is different.** A point has endlessly many links to the future, but only a few to the past (about 17 on average in D = 4 at density 9). The horizon cuts off the rest. So each point can carry a bit of noise for each past link:

W = a + (i/2)Δ + (1/4a) × (weighted count of shared past links).

At density 9 its mean W(x,x) is 0.82. This shows that a finite state exists. We haven't checked whether it's a good vacuum.

**In physical terms:** a web with a beginning, or a horizon in its past, allows a finite, uniform state. Eternal flat space and the full de Sitter space with all its symmetry don't.

## What the paper claims

Surya, X and Yazdi, [arXiv 1812.10228](https://arxiv.org/abs/1812.10228), read from its source.

- **Set-up.** Slabs |t| < T of global de Sitter space in conformal time, radius 1. The rules are ½C in 2D and links in 4D, with other masses from a chain or path sum.
- **Section 5.3 (2D).** N = 8,000 to 36,000, T = 1 to 1.56, masses 0 and 2.3.
- **Section 5.4 (4D).** N up to 32,000 as stated, or about 36,000 by our sum for density 9 at T = 1.42. T = 1 to 1.5. For "convergence with T" they "fix the density ρ=9" and vary T "from 1.2 to 1.42". Masses 0, 0.7, 1.41 and 1.5.
- **What is plotted.** Re W for pairs against their separation, over the whole slab, as scatter plots and as binned means. We found no plot of W(x,x), and no plot restricted to the middle of a de Sitter slab. They do restrict to the middle for their flat diamonds.
- **What is concluded (section 6).** "the convergence results we find are convincing and indicate that the CST SJ vacua will not change significantly as T → π/2 (the infinite volume limit)". And in 4D the state is "de Sitter invariant" for all masses. In 2D with no mass, it "does not seem to be de Sitter invariant".
- **Their own caution.** "Our simulations are by necessity limited to a finite region". They say too-small T and density could explain a different mismatch, but think it unlikely.

## The numbers

[slab.py](slab.py) rebuilds their set-up. [batch.py](batch.py) runs it, up to about 8,000 points on 2 to 4 webs. The raw runs are in `runs.jsonl.gz` (unpack it before you rerun the tables). All output is in [tables.txt](tables.txt), made by [tables.py](tables.py).

**Check against their figure** (D = 4, m = 1.41, density 9). Their values are read off the plot by eye.

| | Spacelike, separation 0.5 to 0.6 | Timelike, 1.8 to 1.9 |
| --- | --- | --- |
| T = 1.2: theirs, ours | 0.0205, 0.0203 | −0.0041, −0.0043 |
| T = 1.3: theirs, ours | 0.0183, 0.0187 | −0.0034, −0.0035 |

**Growth with T at fixed density** (D = 4, m = 1.41, density 9). "Middle" means |t| < 0.4 for W(x,x), and both points in |t| < 0.8 for pairs.

| T | N | W(x,x), mean | median | **middle** | Pairs 0.5 to 1 apart, spacelike, whole slab | **same, middle** |
| --- | --- | --- | --- | --- | --- | --- |
| 1.0 | 999 | 0.578 | 0.581 | **0.54** | 0.0190 | **0.025** |
| 1.1 | 1,594 | 0.684 | 0.686 | **0.77** | 0.0185 | **0.031** |
| 1.2 | 2,926 | 0.787 | 0.751 | **1.17** | 0.0180 | **0.039** |
| 1.25 | 4,294 | 0.829 | 0.770 | **1.46** | 0.0177 | **0.044** |
| 1.3 | 6,787 | 0.867 | 0.784 | **1.88** | 0.0171 | **0.050** |
| 1.315 | 7,950 | 0.876 | 0.788 | **2.02** | 0.0168 | **0.051** |

The whole-slab numbers are levelling off. The middle isn't. At density 0.5, which reaches T = 1.475, the middle goes from 0.08 at T = 1.2 to 0.65, while the mean only goes from 0.075 to 0.119. Masses 0 and 2.3 behave the same way.

**Growth with density at fixed T = 1.2** is a separate effect, roughly in proportion to the density: 0.08, 0.14, 0.29, 0.56, 1.17, 2.09 and 2.73 in the middle at densities 0.5, 1, 2, 4, 9, 18 and 25. That's the usual short-distance growth, and it isn't our claim.

**The state isn't the same at all times.** In the largest density-9 slab, W(x,x) falls from 2.09 at the middle to 0.68 near the edge. A de Sitter invariant state would give one number.

**D = 2, density 9, T from 1 to 1.5566:**

| Mass | Mean | Middle |
| --- | --- | --- |
| 0 | 0.71 to 1.20 | 0.67 to 2.39, roughly as √tan T at the end |
| 2.3 | 0.55 to 0.91 | 0.56 to 1.37, roughly as ln tan T |

At density 1 the massive 2D rule gives huge, wild numbers, because its chain sum isn't under control there. We don't use those runs.

**Other checks** ([check.py](check.py), [constants.py](constants.py)). A second way of computing W agrees to 2 × 10⁻⁸. The finite state above is positive with the right commutator. The mean number of links at mid-slab matches the formula in the proof: 154 against 153 at T = 1.25, and 877 against 882 at T = 1.4. W(x,x) at mid-slab lies between the two proved bounds in every web tried.

## Is there a clash?

**Yes, with the conclusion. No, with the data.**

- **Their plots stand.** We get the same averages, and those do settle.
- **"Will not change significantly" doesn't follow, and for the 4D link rule it's false at any fixed place.** By Theorem 4, W(x,x) there grows without limit. That rule is their mass √2 case. For their other 4D masses the evidence is numerical.
- **"De Sitter invariant" can't hold in the limit** if W(x,x) is finite, by Theorem 1. W(x,x) already varies by more than a factor of two across the slab.
- **Why it was easy to miss.** At T = 1.42, only about 1 in 70 points lies in |t| < 0.8, so about 1 pair in 5,000 has both points there. A mean over all pairs can't show it.
- **In 2D with no mass there's no clash.** They already doubt that state is invariant. In 2D with mass 2.3 they say the state in a small slab is just part of the state in a larger one. Our theorem rules out a finite invariant limit there too, but the growth we see is slow. Their densities are 3 to 180 times ours, so it could be hard to see in their plots.

**What would change our mind**

- An error in PROOF.md. The likeliest places are Theorem 4, step 3, and the antipode step in Theorem 2.
- Runs at density 9 and T = 1.42 (N = 36,000) where mid-slab W(x,x) or the mid-slab pair averages level off. By our growth rate mid-slab W(x,x) should be about 4 there.
- An argument that only whole-slab averages have physical meaning. Then their claim would be right as they use it.

## What this leaves open

1. Does a *smoothed* field settle at mid-slab? The pair averages suggest not, but we haven't proved it. This decides whether low-energy physics would notice.
2. Does the finite state in the expanding patch look like the usual (Bunch–Davies) vacuum at long distances? If so, it's a usable replacement for the SJ state in an expanding universe.
3. Is there a finite state in the patch for the massless 2D rule, or for path sums with other masses?

**Not done.** The search for earlier work here was one web query, which found nothing on the size of W(x,x) in de Sitter slabs. That isn't a full search. A fresh referee is needed for all four theorems.
