# Third search: noise, mended states, cosmology and linkless sets

*28 December 2026. One AI agent, who was told our answers. No specialist has checked this. Finding no earlier example doesn't show a claim is right. This adds to [the first](PRIOR-WORK.md) and [second](PRIOR-WORK-2.md) searches and doesn't repeat them.*

## Verdict

| Claim | Verdict | Credit owed |
| --- | --- | --- |
| **E.** Smooth averages in the Sorkin–Johnston (SJ) state drown in noise that grows with the region | **WE FOUND NO EARLIER EXAMPLE** in 4D. In 2D, for a fixed average in a region of fixed shape, a proof the other way exists | Nedin 2026 (not refereed). Surya, X and Yazdi 2018 for the 4D plots |
| **F.** Mending a finite state into a pure one | **KNOWN**, exactly, since 1994. We found no use of it on causal sets | Chmielowski 1994, Verch 1997 |
| **G1.** The SJ state in expanding universes, including slabs that start at a big bang | **KNOWN** in smooth spacetime. We found no causal set version beyond de Sitter space | Afshordi, Aslanbeigi and Sorkin 2012; Brum and Fredenhagen 2013; Mathur 2023 |
| **G2.** The state W = a(1+iL/2a)(1+iL/2a)†, and finite states for webs with a finite past | **WE FOUND NO EARLIER EXAMPLE** | Moore 1988 and the reply, for the finite past as a cure (still not opened) |
| **H.** Linkless subsets have zero density | **2D: KNOWN**, now with sharp rates. **3D and up, with real light cones: WE FOUND NO EARLIER EXAMPLE.** For a different order in the same dimensions, KNOWN with rates | Chen, Pach, Szegedy and Tardos 2009; **Jin, Kwan and Lichev 2025** |
| **I.** Skew energy of random link diagrams | **WE FOUND NO EARLIER EXAMPLE** | None new. Li and Lian's survey, as before |
| **J.** The conformal mass in even dimensions | **KNOWN**, and it has been compared with causal sets | Aslanbeigi and Buck 2013, and **Mathur 2023**, who already worked out the finite slab and named the clash |

**Three things to change in our own files:**

1. Referee 3's "mended state" isn't new. Use the known name and cite it.
2. Referee 3's exact slab calculation for mass √2 isn't new in substance. Mathur's thesis has it, and says outright that the 2018 paper disagrees with it.
3. Referee 4's 2D citation is out of date. A 2025 paper covers the one-direction case that the older paper left to the reader.

## E. Noise in smooth averages

**The nearest result points the other way, but it's a different limit.**

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Nedin**, [Zenodo 23646431](https://zenodo.org/records/23646431), October 2026, not refereed. Section 10 read | Theorem 20 and Corollary 21: for a massless field in a 2D diamond, a smeared SJ average with *fixed* test functions tends to the smooth-spacetime value as the number of points grows. The proof works for any *bounded* kernel that stays the same as N grows. It "does not control coincidence limits or imply Hadamard regularity" | 2D only. The 4D link rule isn't covered: it isn't a fixed kernel, and its strength grows like √ρ. No blob of fixed size in ℓ. No growth |
| **Surya, X and Yazdi**, [1812.10228](https://arxiv.org/abs/1812.10228), section 5.2. Read | In a 4D flat diamond of fixed height, pair averages in the middle: "as N increases, there is a convergence of WSJ to Wmink" | Averages over pairs of *different* points, so noise on each point can't show. No smeared field |
| **Johnston's thesis**, [1010.5514](https://arxiv.org/abs/1010.5514), sections 3.8 and 4.7. Read | Scatter from "the particular random distribution of points", which shrinks as density rises in 2D. For 4D, "Larger sprinklings are needed" | No growth with region size at fixed density |
| **Belenchia and others**, [1712.04227](https://arxiv.org/abs/1712.04227), section 5. Read in part | The SJ state on finite causal sets has "peculiar features" that "call for a more thorough investigation". They trace the infinite entropy to "poorly defined equations of motion" | About entropy. Their cure drops small eigenvalues. Nobody seems to have asked what that does to smeared averages |
| **Zhu and Yazdi**, [2212.10592](https://arxiv.org/abs/2212.10592). Read in part | The 2D SJ state fails to be Hadamard at the *boundary*, and softening cures it. Mentions "numerous unexpected fluctuation-like components" among the small eigenvalues | Smooth spacetime, 2D. Softening acts on the edges, not on web noise |
| **Dowker, Henson and Sorkin**, [1009.3058](https://arxiv.org/abs/1009.3058), section 3.2. Read in part | Averages the link rule over a source and a detector, and finds tiny fluctuations: "about one part in 10¹²" | A *classical* signal. No vacuum. **Worth saying: the same rule that carries light well gives a noisy vacuum** |

**These don't clash with our result, as far as I can tell.** By our numbers, the noise over the vacuum is w/σ², with w growing like T. If the blob is a fixed fraction of the region, σ grows like T too, so the ratio falls like 1/T. If the blob has a fixed size in ℓ, it grows like T. The published work takes the first limit. We take the second. *My inference, not checked.* **Any write-up must say which limit it means,** or people will quote section 5.2 back at us.

## F. The mended state

**KNOWN. It's the same formula.** Verch, [funct-an/9609004](https://arxiv.org/abs/funct-an/9609004), section 2, eqs (2.2) to (2.11), read. Write W = μ + iσ/2. The "polarizator" R is defined by σ(x,y) = 2μ(x,Ry). Then he says:

> "Chmielowski noticed that if one defines for µ ∈ q(S, σ) the bilinear form µ̃(φ, ψ) := µ(φ, |Rµ|ψ) … then it holds that µ̃ ∈ pu(S, σ)."

Here pu means the pure states. Our J is R up to a factor of i, and our inner product is 2μ. So W′ = ⟨e_x, J₊e_y⟩ is his μ̃ + iσ/2, term by term.

| Our statement | Who has it |
| --- | --- |
| W′ is a state with the same commutator, and it's pure | Chmielowski, quoted and proved by Verch in section 2 and Proposition 2.1 |
| W′(x,x) ≤ W(x,x) | Immediate there, since R has norm at most 1 |
| Mending twice changes nothing | Verch, after Proposition 2.1: μ̃ = μ exactly when μ is pure |
| It keeps every symmetry | Not stated there in general. Immediate, as no choice is made |
| Mending a thermal state gives the ground state | Chmielowski, as quoted by Verch, for regular states |
| SJ is what you get from the plain sum over points | Fewster and Verch, [1206.1562](https://arxiv.org/abs/1206.1562), section 3, eqs (3.2) to (3.4) and Proposition 3.2, prove SJ is pure by the same polar decomposition. They don't call it a purification |
| On an endless web, the answers in growing regions converge | We didn't find it. It's a short step |

**Original source:** P. Chmielowski, "States of scalar field on spacetimes with two isometries with timelike orbits", Class. Quantum Grav. 11, 41 (1994). *Not opened: paywalled. Seen through Verch.*

**What others have, which isn't this**
- **Brum and Fredenhagen**, [1307.0482](https://arxiv.org/abs/1307.0482), Theorem 3.2.1, cut off the commutator smoothly. That's "no longer uniquely associated to the spacetime".
- **Wingham's thesis**, [White Rose 23631](https://etheses.whiterose.ac.uk/id/eprint/23631/), eq (1.3) and chapter 6, takes a function ψ of the commutator, or changes the volume weight. It never uses another state's own inner product.
- **Dable-Heath, Fewster, Rejzner and Woods**, [1908.01973](https://arxiv.org/abs/1908.01973), Remark IV.3, is **the closest on causal sets**: "a different auxiliary inner product would produce a different 2-point function and hence a different state". They suggest changing it to get better limits. So our use is one choice in a family they pointed to. They don't suggest a state's own inner product.

**Has anyone used it on causal sets?** We found no example. We checked citation lists for Chmielowski (11) and Verch (37), and searched INSPIRE's full text for "Sorkin-Johnston" with "purification" (none).

**Which name?** Say "**the purification of W, in Chmielowski's sense**", then "purified state". Warn the reader once: in most of physics "purification" means adding a second system. Verch draws the same line, and credits that other version to Woronowicz. Drop "mended" from anything public.

**One gap to close.** Verch assumes the commutator is non-degenerate. On a web it needn't be. Dividing out the zero vectors should fix that, but a write-up should say so.

## G. Finite states in cosmology

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Afshordi, Aslanbeigi and Sorkin**, [1205.1296](https://arxiv.org/abs/1205.1296), section 5. Read in part | The SJ state for a radiation-filled universe. With no mass it gives the usual adiabatic vacuum | Smooth spacetime |
| **Brum and Fredenhagen**, above | Hadamard states on expanding universes with compact space | Smooth |
| **Mathur's thesis**, [2308.06727](https://arxiv.org/abs/2308.06727), section 3.3.2. Read | The SJ state on slabs of radiation, matter and dark-energy universes, with η₁ = 0 (the big bang) in some plots. For large slabs it "agrees with the conformal vacuum" | Smooth, massless, space wrapped into a torus. No web |
| **Surya, X and Yazdi 2018**; **X's thesis**, [2105.07241](https://arxiv.org/abs/2105.07241) | SJ on webs in de Sitter slabs | No big bang, no expanding patch, no statement on whether W(x,x) stays finite |
| **Yazdi's review**, [2311.14881](https://arxiv.org/abs/2311.14881), and **Zalel**, [2607.04980](https://arxiv.org/abs/2607.04980). Text-searched | Causal sets in cosmology; and how to compute with a given W on a finite web | No finite state for an endless web |
| **Foster and Jacobson**, [hep-th/0407019](https://arxiv.org/abs/hep-th/0407019), abstract | A field on a lattice that gains points as space grows. New modes inject "too much energy into the vacuum to be a viable model" | A lattice, not a random web. **The nearest warning about our simple state,** which referee 3 found overfilled for a similar reason |

**W = a(1+iL/2a)(1+iL/2a)†.** We found nobody with this, under "retarded", "past noise", "initial state" or "past-finite". But it's one line of algebra, so call it an example, not a discovery. We found no causal set paper that says a finite past gives a finite state. The idea that a finite past tames the links is from 1988, as the second search says.

## H. Subsets with no links

**The paper we'd missed: Jin, Kwan and Lichev**, "Colouring random Hasse diagrams and box-Delaunay graphs", [2501.12373](https://arxiv.org/abs/2501.12373), January 2025. Sections 1 and 2 read. For n random points in a box, with y above x when *every coordinate* is larger, the largest linkless set has size, with probability tending to 1:

| Dimension | At least | At most | Where |
| --- | --- | --- | --- |
| 2 | c n ln ln n / ln n | C n ln ln n / ln n | Theorem 1.1 |
| d ≥ 3 | c n ln ln n / (ln n)^{d−1} | C n (ln ln n)^{2d−2} / (ln n)^{d−1} | Theorem 1.2 |

- **D = 2.** Rotated by 45°, this order is exactly the light-cone order. So zero density is KNOWN, with the rate, for one direction of link. Both are stated for "the Hasse diagram of P". Referee 4's outline of the "slight modification" is no longer needed: cite Theorem 1.1. The first bound, off by a factor of ln ln n, is by Chen, Pach, Szegedy and Tardos.
- **D ≥ 3.** Theirs is **not** the light-cone order. Their "cone" is a corner of a box, with flat faces, and links per point grow like (ln n)^{d−1}. With round light cones they grow like a power of n. Neither link diagram contains the other, and I see no way to read off our result. Their proof reveals points one coordinate at a time, which suits boxes and not round cones.
- They call their d ≥ 3 results "the first results" of their kind for random points.

**Is "no positive-density linkless subset for sprinklings in D ≥ 3" known? We found no earlier example.** None of these papers mentions light cones, Minkowski space or causal sets (text-searched): Jin and others; Suk and Tomon, [2001.09901](https://arxiv.org/abs/2001.09901); Tomon, [2301.10129](https://arxiv.org/abs/2301.10129), [2609.01439](https://arxiv.org/abs/2609.01439) and [2610.03517](https://arxiv.org/abs/2610.03517); Pach and Tomon, [1908.08250](https://arxiv.org/abs/1908.08250); Keller and others, [2612.09149](https://arxiv.org/abs/2612.09149) (this month); the survey [2512.09509](https://arxiv.org/abs/2512.09509); Ramakrishnan's thesis on independent sets in Hasse diagrams. We also scanned the citation lists of Chen and others (56) and Bollobás and Brightwell's "Box-spaces" (51).

**A bonus for referee 4's second question,** how fast quiet points die out. Link diagrams have no triangles. By Shearer's theorem (quoted in their Remark 2.3) a linkless set of size about n ln k / k always exists, where k is the average number of links. In 4D k grows like √n, so the share of a linkless set can be as large as about ln n / √n. *My inference. It limits the linkless set, not W(x,x) itself.*

**Who'd care:** Kwan, Lichev, Jin, Tomon, Suk and Pach. The round cone looks like a natural next case for them, and they'd know at once if it's easy.

## I. Skew energy of random link diagrams

**WE FOUND NO EARLIER EXAMPLE.** arXiv has 18 papers matching "skew energy", and about ten are about graphs. The only random ones are [1301.6224](https://arxiv.org/abs/1301.6224), where edges are independent, and the survey that covers it. INSPIRE's full text has 8 matches, and none is on causal sets. The nearest work on causal matrices is on other quantities: exact moments and the number of zero eigenvalues in 2D ([Zenodo 24761209](https://zenodo.org/records/24761209)), and how the largest eigenvalues converge in 2D (Nedin, Theorem 15). Neither uses links in 4D.

## J. Aslanbeigi and Buck

[1306.3231](https://arxiv.org/abs/1306.3231), sections 1, 3 and 4 read. In D-dimensional de Sitter space of radius ℓ, put m\* = (D−1)/2ℓ and ν = ℓ√(m\*² − m²).

- **Whole space, even D.** For m ≥ m\*, SJ is the usual (Euclidean) vacuum. Below m\* it's another invariant "α-vacuum" (eq 3.25). "Whenever |ν| is a half-integer, the Bogoliubov coefficients diverge."
- **The conformal mass** always has ν = ½. So SJ "corresponds to the Euclidean state in odd dimensions, and is ill-defined in even dimensions" (end of section 3.2). In 4D that's m = √2/ℓ.
- **Expanding patch.** SJ isn't defined for m ≤ m\*, in *any* dimension (after eq 3.10). For heavier fields it's the "out" vacuum. **So SJ also fails for mass √2 in the patch where our finite states live.** That helps explain why another recipe is needed there.
- **Method.** They cut off time at T, then send T to infinity. The failure is in that limit. They don't say that SJ on a finite slab is ill-defined.
- **Their own causal set run** is one web of 1,010 points in a 2D *diamond*, with m = 2.36/ℓ. It isn't the even-dimension conformal case.

**Has anyone applied it to causal sets? Yes, twice.**

1. **Surya, X and Yazdi 2018** compare with it, and say their web state is "well-defined" for that mass, "at odds with earlier work on the continuum". They add a fair test: "it is only if an ab initio calculation of the SJ two-point functions fails to survive the IR limit that we can state that there is no SJ vacuum" (section 3).
2. **Mathur's thesis 2023**, section 3.3.1, does that slab calculation for the conformal massless field. As the slab fills de Sitter space in even dimensions, √(A/B) goes to 0 for even modes and to infinity for odd ones. "This suggests that the SJ vacuum does not exist in even dimension de Sitter spacetimes". Its conclusion says this is "inconsistent with the result" of the 2018 paper. It compares eigenvalues at T = 1.2. They agree in 2D up to the cut-off. In 4D the web's sit *above* the continuum's even below the cut-off, "yet to be understood".

**So credit Mathur** for the slab result and for naming the clash. What seems to be ours is the proof *on webs*: that W(x,x) and fixed smoothed fields blow up at mid-slab at fixed density. Our link noise might also explain the 4D mismatch in eigenvalues. *My guess, and cheap to test.*

## What we searched

- **arXiv:** about 50 queries, including new causal set, Hasse diagram and Delaunay graph papers to 28 December. A few were refused for going too fast, and I didn't rerun all of those.
- **INSPIRE:** citation lists, scanned by title, for Aslanbeigi and Buck (18), Brum and Fredenhagen (53), Fewster and Verch 2013 (the newest 80 of 131), Zhu and Yazdi (3), Mathur and Surya (12), Mathur's thesis (1), Verch (37) and Chmielowski (11). Since 2023 only: Fewster and Verch 2012, Afshordi and others, and Sorkin 2017. About 20 full-text searches.
- **OpenAlex:** the two lists in section H, one for Jin and others (3), and one for Chmielowski (15).
- **Zenodo:** about 30 searches, including all 24 records matching "Sorkin-Johnston", by title. None but Nedin's bears on E.
- **GitHub:** 4 searches. Nothing.
- **Web:** 12 searches.
- **Theses:** Mathur (chapter 3), Wingham, Johnston, X and Ramakrishnan, by text search and key sections.

## What could still be missed

- **Not opened:** Chmielowski 1994, Chen and others 2009 (its bounds are seen here through Jin and others; referee 4 opened it), Shearer's paper, Bollobás and Brightwell, Moore 1988 and its reply. The older algebra papers (Araki, Manuceau and Verbeure, Kay and Wald) weren't opened either, so an even earlier source for F may exist. Verch credits Chmielowski.
- Mathematicians may know the D ≥ 3 case of H under "independent sets in Poisson graphs", or as a case of something on random orders from a cone. I tried several names and found nothing.
- Lists scanned by title can hide a remark inside a paper.
