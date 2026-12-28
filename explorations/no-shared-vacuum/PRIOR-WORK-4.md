# Fourth search: quiet states, smoothing first, and links in an expanding universe

*28 December 2026. One AI agent, who was told our answers. No specialist has checked this. Finding no earlier example doesn't show a claim is right. This adds to [the first](PRIOR-WORK.md), [second](PRIOR-WORK-2.md) and [third](PRIOR-WORK-3.md) searches and doesn't repeat them.*

## Verdict

| Claim | Verdict | Credit owed |
| --- | --- | --- |
| **K.** In every state on a flat web with the 4D link rule, noise in smooth averages, averaged over position, grows with the region's duration | **WE FOUND NO EARLIER EXAMPLE.** The same kind of growth is KNOWN for a different object, the causal set wave operator | Kaneko 2026, Khedayr 2026 and Agnese 2026 (none refereed) |
| **L.** Smooth first, then take the positive part | **PARTLY KNOWN.** The formula, and that it gives a pure state, are KNOWN. Changing the inner product on a causal set was suggested in 2019. We found no earlier example of one that mixes nearby points | Chmielowski 1994 and Verch 1997; Manuceau and Verbeure 1968; Dable-Heath and others 2019; Wingham 2018 |
| **M.** A finite, covariant state on a web in the expanding patch of de Sitter space that tends to Bunch–Davies | **WE FOUND NO EARLIER EXAMPLE** | Surya, X and Yazdi 2018, for webs in global slabs |
| **N.** The averaged link rule is off by a₁a₂/√A in an expanding universe | **PARTLY KNOWN, and most of it is.** The general formula, for any small curved region, was posted on 1 November 2026. **Ours is a special case of it** | **Hamilton 2026.** Khedayr 2026 for the factor A. X, Dowker and Surya 2017 for the first correction and the conformal response |
| **N, web-only fix** | **PARTLY KNOWN.** No reweighting of the link rule by interval counts can work (Hamilton). The causal set wave operator already has the right average in curved space | Hamilton 2026; Benincasa and Dowker 2010; Belenchia, Benincasa and Dowker 2015 |
| **O.** W(x,x) must grow at a set rate with the age of a big-bang universe | **WE FOUND NO EARLIER EXAMPLE** of the bound. The light-cone integral behind it, and the number 0.506 for our universe, are KNOWN | Khedayr 2026 |

**Five things to change in our own files:**

1. **N174, R312 and section 3 of [real-universe](real-universe/REPORT.md)** say we add "the full formula for an expanding universe". Hamilton's formula already contains it. What's left for us is the short closed form, its use over cosmic distances, and its size.
2. **The "effective age" of 0.506** in section 1 is in Khedayr, to three figures.
3. **The proof that "smooth first" gives a pure state** (Proposition 2 of [quiet-vacuum](quiet-vacuum/PROOF.md), first half) should cite Chmielowski and Verch.
4. **Direction D131** asks for a rule that works in an expanding universe. Hamilton rules out the simplest family.
5. **"Einstein spaces are fine" holds only to first order.** Hamilton finds that the rule also goes wrong in empty curved space, at second order.

## N. The link rule in an expanding universe

### Hamilton has the general case

**Thomas G. Hamilton, "Causal-set links see light-cone focusing"**, [Zenodo 23851814](https://zenodo.org/records/23851814), 1 November 2026. Not refereed. The author says Claude helped with the derivations, code and text. Sections 1 to 4 and 8 read, the rest searched.

- **Eq. (17) and Lemma B** give the volume of a thin interval along any light ray, from how nearby rays spread out from its two ends.
- **Eq. (23)** defines two numbers along the ray. *a* is the area of the light cone compared with flat space, and *c* is the volume of the thin interval compared with flat space.
- **Section 8, "Links are not curved propagators".** The link rule carries weight c^(−1/2), and the true response carries a^(−1/2). So their ratio is a^(1/2)c^(−1/2), which is:

> "1 − R_kk λ²/10 at first order (the link part, −R_kk λ²/60, agrees with Nomaan X, Dowker and Surya) … The ratio is identically 1 when the tidal matrix vanishes along the ray, as in de Sitter space. No reweighting of the layers can repair the mismatch, because all of them share the factor c^(−1/2)."

**Ours follows in a few lines.** I put a flat expanding universe into his eq. (23). Let s be the conformal distance along the ray and dλ = a²ds. The spreading rays are a(s)·s from one end and a(s)·(r−s) from the other, up to constants. The terms in the expansion rate cancel, and

    c = r²A/λ²,   area factor = (a₁a₂r/λ)²,   so   ratio = a₁a₂/√A.

I also checked it by solving his ray equations numerically, without using this shortcut. The two agree to nine or more figures for radiation, matter and de Sitter universes, at three distances each. For example, 0.24359211729 for radiation at r = 0.9. *My derivation and check. Nobody else has looked at it.*

**What's left for us:**

| Ours | Status |
| --- | --- |
| The short form a₁a₂/√A | A special case. We found nobody who writes the ratio this way |
| It holds across the whole sky | Hamilton's theorem assumes a small region (A1 to A3) and lists larger ones as open. In a flat expanding universe the light cones are simple, so ours has no such limit. **A real but modest addition** |
| Its size: 0.93 from redshift 1, 0.0047 from the CMB | We found no earlier example |
| The first correction, −R_ab yᵃyᵇ/10 | KNOWN: Hamilton, and X, Dowker and Surya by combining eqs (59) and (64) |
| Exactly 1 in de Sitter space | KNOWN: X, Dowker and Surya eqs (70) to (78), and Hamilton |
| "Exactly 1 *only* in cases like flat and de Sitter" | Follows from the first correction. If the ratio is 1 for all nearby pairs then R_kk = 0 in every light direction. In a flat expanding universe that leaves only flat and de Sitter |

### Khedayr has the factor A

**Ahmed Maged Khedayr, "A stable smeared causal-set d'Alembertian in four dimensions"**, [Zenodo 25056533](https://zenodo.org/records/25056533), version 3, 10 December 2026. Not refereed. Section 9 read. It says, under "Expanding universe":

> "Its volume is that of the flat-space needle multiplied by w(R), the mean of a⁴ along the needle with weight v(1−v) … For ΛCDM with Ωm = 0.31 the effective depth is Teff = 0.483 c/H0, or 0.506 times the light-travel distance since the big bang"

- His w is our A. His integral, ∫R a⁴w^(−1/2)dR, is our count of past links.
- **Our 0.506 is the same number.** He uses it for noise in a wave operator, not for links or a vacuum.
- He doesn't compare the link rule with the true response.

### The other papers

All opened, and the parts named were read.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **X, Dowker and Surya**, [1701.07212](https://arxiv.org/abs/1701.07212), sections 3.2.1 and 3.2.2 | Eq. (66): the conformal response in *any* conformally flat space is the flat one divided by the sizes at both ends. That's half of our formula. They then do only de Sitter and a patch of anti-de Sitter | No other expanding universe. No statement that the rule fails |
| **Belenchia, Benincasa and Dowker**, [1510.04656](https://arxiv.org/abs/1510.04656), eq. (6), section III D and Appendix A | The causal set wave operator averages to □ − R/2 in curved space. The volume of "long skinny intervals" depends only on curvature along the ray. They left the formula open, and Hamilton supplies it | Needs fields of compact support, and a single light ray to each point |
| **Kastrati**, [2608.18753](https://arxiv.org/abs/2608.18753) (August 2026) and [2610.26221](https://arxiv.org/abs/2610.26221) (October 2026) | Link-based responses in 1+1 and 2+1 dimensions with constant curvature. Both act like a coupling of R/6 | No universe with changing curvature. In 3+1 it only quotes X, Dowker and Surya |
| **Tsilioukas and others**, [2612.35925](https://arxiv.org/abs/2612.35925), section IV B, eq. (28) and appendix A | The expanding universe enters only their *particle* sums. The link rule is run and stated "in flat spacetime" | No check of the link rule with expansion. *This confirms what we wrote* |
| **Le**, [Zenodo 23874350](https://zenodo.org/records/23874350), and **Krol**, [Zenodo 25392614](https://zenodo.org/records/25392614), both late 2026, not refereed. Text search | Link counts respond to Ricci curvature | Counts only, no response |
| **Cunningham's thesis**, [1805.04463](https://arxiv.org/abs/1805.04463). Text search | Sprinkles points in expanding universes at scale | No field response |
| **Mathur's thesis**, [2308.06727](https://arxiv.org/abs/2308.06727), section 3.3. Text search | Vacuum states in radiation and matter universes | Smooth spacetime. The webs are in de Sitter space only |

**We found no simulation of a link response on a web in a radiation or matter universe.**

### Is there a web-only fix?

- **Ruled out by Hamilton:** any rule that weights a pair only by how many points lie between them. They all share the same factor.
- **Already right on average:** solving the causal set wave operator instead of using links. Its average is □ − R/2, so short waves get the right strength. The R/2 isn't the conformal R/6, so long waves differ. *The point about short waves is my inference.*
- **The problem there is noise and stability.** The standard 4D operator has growing modes. Kaneko ([Zenodo 23091783](https://zenodo.org/records/23091783)) and Khedayr give stable versions, for the average in flat space. Kaneko lists curved backgrounds as open. Our own R100 bears on the noise.
- **We found nobody who repairs the link rule itself** in a 4D expanding universe.
- **Boguñá and Krioukov**, [2506.18745](https://arxiv.org/abs/2506.18745), abstract and introduction read: a *local* wave operator built from distances measured on the web. Shown to converge in flat space only. A lead worth following.

## K. Noise in every state

**What's nearest is about a wave operator, not a vacuum.**

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Khedayr**, above, section 9 and Table 6 | The operator acting on a constant field scatters by an amount that "grows linearly with T". Averaged over a cell of size d for a time d, it scales as εT/d². The cause is the same as ours: points "close to the past light cone of x but far from it in coordinate distance" | Classical. No commutator, no quantum state, no bound over states. The growth law comes from the leading term, a fit and simulations, not a full proof |
| **Agnese**, [Zenodo 25634202](https://zenodo.org/records/25634202), 25 December 2026, not refereed. Abstract and introduction read | A stated proof that the same scatter grows linearly with T in 4D | At one point, not a smooth average. Classical |
| **Kaneko**, above, abstract and Table 7 | The same growth in simulations: n^(1/4), which is T | As above |
| **Moradi, Yazdi and Zilhão**, [2407.03395](https://arxiv.org/abs/2407.03395). Text search | A general method for fluctuations of causal set counts | No field, no growth law of this kind |

**What ours adds:** the uncertainty relation turns link counts into a floor that no choice of state can escape, and the floor survives smoothing. Half the trace of |Δ| as a floor is standard linear algebra, as the second search says, so claim only its use here.

**Cite Khedayr and Agnese in any write-up.** A reader who knows them will see one cause behind both results: far points on the light cone don't average away.

## L. Smooth first, then the positive part

**The formula is Verch's eq. (2.10) with one choice filled in.** Section 2 of [funct-an/9609004](https://arxiv.org/abs/funct-an/9609004), re-read for this. Take any inner product μ that is large enough to bound the commutator, write σ(x,y) = 2μ(x,Ry), and use μ(x,|R|y). The result is always a pure state. He credits Chmielowski.

Put μ = cΓ⁻¹, with c large. Then μ(x,|R|y) is the real part of

    W_Γ = Γ^(−1/2)(Γ^(1/2) iΔ Γ^(1/2))₊Γ^(−1/2),

and c drops out. I checked it on a random 8 × 8 example, and it agrees to 1 part in 10¹³. **So the recipe is a known construction with a new Γ.** The known proof assumes a non-degenerate commutator. A web may not have one, so keep our short direct proof as well.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Dable-Heath, Fewster, Rejzner and Woods**, [1908.01973](https://arxiv.org/abs/1908.01973), section I and Remark IV.3. Read | The closest in intent: "one should be able to modify the inner product used for the construction of the state in the discrete setting, in such a way that the continuum limit would yield Hadamard state. We plan to follow this line of research". Their example rescales the volume at each point | No example on a causal set. No mixing of points |
| **Hawkins, Minz and Rejzner**, [2207.05667](https://arxiv.org/abs/2207.05667), section 2.1. Read in part | A causal set state from *any* inner product on the fields | They don't pick a non-local one |
| **Jones and Yazdi**, [2602.16782](https://arxiv.org/abs/2602.16782), Appendix B, and **Jones**, [2412.07832](https://arxiv.org/abs/2412.07832). Read in part | Purity and positivity fix the vacuum "up to a choice of inner product". They take the plain one as the natural choice | They don't try others |
| **Wingham's thesis**, [White Rose 23631](https://etheses.whiterose.ac.uk/id/eprint/23631/), eqs (8.1), (8.58) and (8.59), and the conclusion. Read in part | Rescales the volume at each point. Suggests trying his other generalised states on causal sets | No mixing of points |
| **Brum and Fredenhagen**, [1307.0482](https://arxiv.org/abs/1307.0482), eqs (19) to (21). Read | Multiplies by a smooth function of time | No mixing of points |

**What ours adds:** a Γ that mixes nearby points, the reason to want one (it gives smooth averages the least noise possible), and runs on 4D webs. We checked the citation lists of the first (18 papers) and last (53) by title. None does this. On ordinary lattices we found no example either, but that literature is large and searched only lightly.

## M. A finite state tending to Bunch–Davies

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Surya, X and Yazdi**, [1812.10228](https://arxiv.org/abs/1812.10228), abstract and section 6. Read | The Sorkin–Johnston (SJ) state on webs in "a finite volume slab of global de Sitter spacetime". In 4D it "shows a significant departure" from the usual family of vacua | Global slab, not the expanding patch. Doesn't tend to Bunch–Davies |
| **Aslanbeigi and Buck**, [1306.3231](https://arxiv.org/abs/1306.3231) | See the third search: SJ isn't defined in the patch for light fields | Smooth spacetime |
| **Mathur's thesis**, above, chapter 4. Text search | Uses Bunch–Davies in the patch, for entropy | Smooth spacetime |
| **Dam Van Vi**, [Zenodo 25111306](https://zenodo.org/records/25111306), December 2026, not refereed. Text search | Matrices for fermions on 4D causal sets with a controlled limit | Says plainly: "not a preferred vacuum" |
| **Stottmeister and others**, [2002.01442](https://arxiv.org/abs/2002.01442). Abstract only | Builds the flat-space free field as a limit of regular lattices | Not a random web, not de Sitter |

INSPIRE's full text has four papers with "Sorkin-Johnston", "Bunch-Davies" and "sprinkling" together (Mathur twice, Buck, Aslanbeigi and Buck). None does this. **Say plainly that our proof puts Bunch–Davies in by hand.** Without that, a specialist will think it claims more than it does.

## O. How fast W(x,x) must grow after a big bang

- **We found no lower bound of this kind,** on webs or in smooth spacetime. In smooth spacetime W(x,x) is infinite before subtraction, so the question only makes sense with a cut-off.
- **Khedayr's integral is the same one that sets our rate,** as said above. Credit it.
- **A finite past taming the links** is from 1988, as the second search says.
- **Don't confuse it with the known growth in de Sitter space.** Kirsten and Garriga, [gr-qc/9305013](https://arxiv.org/abs/gr-qc/9305013) (abstract only), find that for a massless field without the curvature coupling, the squared difference between the field at two points on one path "grows linearly with the observer's proper time". That comes from long waves in smooth spacetime. Ours comes from the web and is white noise. A write-up should say so in one line, because cosmologists will think of it at once.
- **Yazdi's review**, [2311.14881](https://arxiv.org/abs/2311.14881), leaves the effects of these vacuum states in cosmology as something to explore. The third search covers it.

## What we searched, 28 December 2026

- **arXiv:** 38 queries, including everything naming causal sets since 1 November. The newest are 2612.35925 and 2612.31963.
- **INSPIRE, citation lists by title:** X, Dowker and Surya (25), Dable-Heath and others (18), Brum and Fredenhagen (53), Johnston 2014 (10), Hinrichsen and Kastrati (4), Zhu and Yazdi (3), Kastrati (1), Mathur's thesis (1), Tsilioukas and others (0).
- **INSPIRE, full text:** about 30 searches, pairing "causal set", "sprinkling" or "Sorkin-Johnston" with FLRW, FRW, Friedmann, van Vleck, conformal factor, long skinny intervals, Hadamard, Bunch-Davies, Poincaré patch, big bang, trace norm, smeared, complex structure and others.
- **Zenodo:** 32 searches, plus 13 records opened, 12 of them with their PDFs. This is where the two closest papers for N were.
- **OpenAlex:** 14 searches. **GitHub:** 6 searches, 4 repositories, none relevant. **Web:** 6 searches.
- **Theses:** Mathur, X, Wingham, Cunningham and Pfeiffer (Copenhagen, 2022, on the wave operator), by text search and key sections.

## What could still be missed

- **Not opened:** Manuceau and Verbeure 1968 and Chmielowski 1994, both seen through others. Moore 1988 and its reply. Zwane's 2017 thesis on causal set cosmology. Versions 1 and 2 of Khedayr, so I can't say when his 0.506 first appeared.
- **Hamilton's and Khedayr's papers aren't refereed.** I checked Hamilton's ratio for flat expanding universes only, not his proofs or his result for empty space.
- I tried to list papers that cite Hamilton and got nothing back. His own later paper, [Zenodo 24991163](https://zenodo.org/records/24991163), cites it and was text-searched.
- Google Scholar has no open interface, so web searches stood in for it.
- Much of the nearest work is weeks old. **Search Zenodo again just before publishing anything on N.**
- Lists scanned by title can hide a remark inside a paper.
