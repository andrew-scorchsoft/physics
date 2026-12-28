# Second search: does anyone already have the stronger claims?

*28 December 2026. One AI agent, who was told our answer. No specialist has checked this. Finding no earlier example doesn't show the claims are right. This adds to [the first search](PRIOR-WORK.md) and doesn't repeat it.*

## Verdict

| Claim | Verdict |
| --- | --- |
| **A.** A bounded, covariant, causal kernel must vanish between causally related points | **WE FOUND NO EARLIER EXAMPLE.** The tools (Howe–Moore mixing, the mean ergodic theorem, mass transport) are KNOWN |
| **B.** No translation-invariant state with finite W(x,x). In every state, at least half the points pass any bound, and the average diverges | **WE FOUND NO EARLIER EXAMPLE** of the theorem. The difficulty and the open question are KNOWN: Johnston 2010 and Sorkin 2011. Growth of W(x,x) with point number in 2D is KNOWN as a numerical result: Albertini 2025 |
| **C.** With links in 4D, the average W(x,x) grows in step with the duration | **PARTLY KNOWN.** The growth in link numbers was stated in 1988. The inequality that turns link counts into a lower bound is in the graph theory literature. We found no earlier example of the linear growth of W(x,x), or of any growth law for the singular values of link matrices |
| **D.** Finite states exist if you give up sameness in time, or fix an origin | **WE FOUND NO EARLIER EXAMPLE** of the statement. That a finite past cures the infinities is a KNOWN idea, from 1988. That *some* state exists on any web is elementary |

**The biggest gap:** we still couldn't open Moore's 1988 comment or the reply to it. See below.

## The sources the first search couldn't open

**Moore, Phys. Rev. Lett. 60, 655 (1988), and the reply by Bombelli and others, 60, 656: STILL NOT OPENED.** The publisher blocks automated access. OpenAlex and Semantic Scholar list no open copy, and we found none on the authors' pages. Three later works that cite them say what's in them:

- **Wüthrich and Huggett**, [2009.02951](https://arxiv.org/abs/2009.02951), section 5.1, quote Moore: discreteness "has the nasty property that every point is influenced by an infinity of 'nearest neighbors' which, in a given frame, are arbitrarily far back in time". They say the reply has "two lines of defence". One is that this is the natural discrete version of neighbourhoods that hug the light cone. The other is that spacetimes are only locally Lorentz invariant, and in cases such as an expanding universe "the past lightcones of each event has a finite volume". **That second defence is the idea behind claim D.**
- **Bolognesi and Lamb**, [1407.1649](https://arxiv.org/abs/1407.1649), section 4.1, say the reply states that a point's links within an interval of height T grow "like Log(T) for d = 2, and like T^{d−2} for d ≥ 3", at constant density. They add that the d = 2 and d = 3 analysis "is not given" there, and supply it. **So the count behind claim C goes back to 1988.**
- **Albertini's MSc thesis**, section 2.4.1, cites Moore and says the obstacle "has no relevance in this work since we are considering only finite causal sets".

None of the three mentions a quantum field or a vacuum in the exchange. We can't rule out a remark they left out. **A person with library access should read both, two pages in all, before we publish.**

**Wizimirski 1966, Bull. Acad. Polon. Sci. 14, 91–93: STILL NOT OPENED.** zbMATH lists it (3222865) without a review. Fedida and Głowacki, [2507.21601](https://arxiv.org/abs/2507.21601), Appendix B, Theorem B.1, give the statement and a full proof. It needs a unitary representation of the Poincaré group and a unique translation-invariant state. One fixed web has no such symmetry, so claim A isn't a case of it.

**Wingham's thesis (York, 2018): OPENED**, [White Rose 23631](https://etheses.whiterose.ac.uk/id/eprint/23631/). Text-searched, key sections read. It has none of A to D. Section 8 gives numerical evidence that the *normal-ordered* square of the field diverges for an unsoftened Sorkin–Johnston (SJ) state inside a finite slab. That's smooth spacetime and a short-distance effect.

**Albertini's PhD thesis (Imperial, 2025, doi 10.25560/123493): OPENED.** This is the closest on W(x,x), so see the table. **Her MSc thesis (Imperial, 2021): OPENED**, [PDF](https://www.imperial.ac.uk/media/imperial-college/research-centres-and-groups/theoretical-physics/msc/dissertations/2021/Emma-Albertini-Dissertation.pdf). Text-searched, section 5.3 read.

## The closest papers

All were opened. "Read" means the relevant sections.

### Claims B and D: states on infinite webs

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Sorkin**, [1107.0698](https://arxiv.org/abs/1107.0698), closing discussion, pp. 22–23. Read. *Missed by the first search* | **Asks our question.** His work "has presupposed a fixed, background causal set C with a finite number of elements. But in reality, one expects the causet to be growing and infinite, or at least potentially infinite toward the future". So it's "an important question whether the theory herein can be, or can be adapted to be, a component of a coherent theory defined consistently on an untruncated causal set" | No answer, and no hint that symmetry forbids one. He has in mind a web that's infinite towards the *future*, which claim D leaves room for |
| **Johnston's thesis**, [1010.5514](https://arxiv.org/abs/1010.5514), section 5.8.2. Read. (Section 4.8.2 is in the first search) | A finite region "picks out a preferred frame". "The only way to remove this is to perform the calculations with infinite causal sets", and "there are difficulties" in doing so | Doesn't say it's impossible |
| **Albertini's PhD thesis**, section 4.3.5, Figures 4.9 and 4.10. Read | **The only published plot we found of W(x,x) against the number of points.** Average over 200 webs in a 2D diamond of fixed area: "the ρ → ∞ limit exhibits a logarithmic divergence". She reads it as the usual short-distance divergence, tamed by the web. She invites study "in different geometries and dimensions" | 2D only, a numerical fit, density rather than region size, no other states. For a massless field in 2D the two kinds of growth are the same by scaling (*our inference*). In 4D they aren't |
| **Albertini's MSc thesis**, section 5.3. Read | "The main point that needs further discussion is how to deal with loops at vertices": W_ii "is finite in the causal set theory", but its diagonal terms "are not constant". Notes that Δ in 4D goes like √ρ, and asks "what are the values of W entries?" | Asks, doesn't answer. **Claim C is a partial answer** |

We searched five papers on the SJ state (1205.1296, 1107.0698, 1703.00610, 1908.01973, 2207.05667) by keyword. None says that it has the smallest possible ΣW(x,x) among states with the same commutator. The fact is short linear algebra, close to known results on minimising a trace over symplectic matrices, such as Son and Stykel, [2208.05291](https://arxiv.org/abs/2208.05291). **Don't present it as a discovery.**

### Claim C: link matrices

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Glaser and Surya**, [1309.3403](https://arxiv.org/abs/1309.3403). Read in part | A formula for the mean number of links in an interval | No matrices, no field |
| **Rada and Tineo**, J. Math. Anal. Appl. 289, 446–455 (2004). *Not opened.* Seen as inequality (2) in Nikiforov, [0711.3497](https://arxiv.org/abs/0711.3497), who calls it "a particular case of Hölder's" inequality | **The step in our proof:** the sum of the absolute eigenvalues is bounded below using the second and fourth powers | Ordinary graphs |
| **Li and Lian's survey**, [1304.5707](https://arxiv.org/abs/1304.5707), section 6, and **Chen, Li and Lian**, [1301.6224](https://arxiv.org/abs/1301.6224). Read in part | Our tr\|Δ\| for links has a name in graph theory: the **skew energy** of an oriented graph. They have general bounds, and an estimate for random graphs | We found nobody there who treats sprinkled orders |
| **van den Berg**, [Zenodo 24761209](https://zenodo.org/records/24761209), December 2026, not refereed. Read in part | Exact average traces of powers of the 2D causal matrix, up to the eighth | Not the trace norm, which is what W(x,x) needs. 2D only |
| **Jones and Yazdi**, [2606.00311](https://arxiv.org/abs/2606.00311). Read in part | How the eigenvalues fall off, with a conjecture for 4D | No growth with region size at fixed density |

### Claim A: invariant kernels

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Alekseev and Brugger**, [1804.10471](https://arxiv.org/abs/1804.10471), Theorem 1.1. Read in part | **The nearest named idea:** "invariant random positive definite functions" on a group. If every nontrivial conjugacy class is infinite and the average is the trivial one, the function isn't random at all | A discrete group. No points in spacetime, no causal condition, and no second kernel dominated by the first |
| **Frączyk, Mellick and Wilkens**, [2307.01194](https://arxiv.org/abs/2307.01194), and **Mellick**, [2408.10009](https://arxiv.org/abs/2408.10009), Lemma 7. Read in part | The nearest geometry: Poisson points on a space whose symmetries fixing a point are noncompact, with mixing from Howe–Moore. In the first, any two cells share an endless border | No kernels |
| **Aldous and Lyons**, [math/0603062](https://arxiv.org/abs/math/0603062), section 5. Read | Mass transport gives a trace on bounded equivariant operators of a random network. Our setting is a cousin | No noncompact symmetry fixing a point, so nothing is forced to vanish |
| **Borchers and Buchholz**, [gr-qc/9803036](https://arxiv.org/abs/gr-qc/9803036), Lemma 2.2. Read | Uses the limits of boosting forwards and backwards: a vector fixed by one boost group is fixed by the whole group | One symmetric Hilbert space, no random web |
| **Bhatt**, [Zenodo 21891207](https://zenodo.org/records/21891207), section 3 and Lemma B, August 2026, not refereed. Read | The Bombelli–Henson–Sorkin argument "never uses Poisson-ness". Also rules out attaching a frame to each point of any invariant process | Directions and frames, not kernels or states |
| **Bhatt**, [Zenodo 23029357](https://zenodo.org/records/23029357), Theorem 2.1, September 2026, not refereed. Read | Random spin transport along links must be trivial if it ignores direction | Different object, and an extra assumption we don't make |

**Is A a one-line case of a known theorem?** We don't think so. None of the results above combines what A needs: positivity, the causal condition, and both directions of boost together. An expert in point processes might see a shorter route.

## What a paper would have to credit

1. **Moore 1988, and the reply** (after reading them): infinitely many links, how fast they grow, and the finite past as a way out
2. **Sorkin 2011 and Johnston 2010:** the open question
3. **Bombelli, Henson and Sorkin 2006:** noncompact symmetry as the obstruction. Wizimirski 1966 for the smooth version
4. **Afshordi, Aslanbeigi and Sorkin 2012, and Johnston 2009:** the SJ state. Fewster and Verch 2012 for its dependence on the region
5. **Albertini 2021 and 2025:** the question about W's diagonal, and the 2D plot
6. **Rada and Tineo 2004, and the skew energy papers:** the lower bound in C
7. **Bolognesi and Lamb 2014, Glaser and Surya 2013:** link counts
8. **Aldous and Lyons, Mellick, and Alekseev and Brugger:** the setting for A
9. **Boguñá and Krioukov 2026:** link statistics that never forget the cut-off

## Who would care most

- **People building quantum fields on causal sets:** Sorkin, Dowker, Surya, Yazdi, Johnston, Albertini, Zalel, Hawkins, Rejzner and Fewster. B says the infinite version that Johnston and Sorkin discuss can't be both finite and the same everywhere. D says what has to give.
- **Anyone using the web as a cut-off for loops.** Hawkins, Rejzner and Zalel, [2611.38386](https://arxiv.org/abs/2611.38386), section 2.1, say the coincidence limits are finite, so "no renormalisation is needed". They're right for the finite sets they study. B and C say the value grows with the region, so it can't be read as a fixed property of the vacuum.
- **Point process specialists** (Abért, Mellick, Frączyk), for A alone.

## What we searched

- **arXiv:** about 65 queries, including every paper naming causal sets since 1 November 2026 and every "sprinkling" paper since 1 October. The newest was 2612.35925, 21 December.
- **INSPIRE:** citation lists, scanned by title, for Johnston 2009 (86) and 2010 (47), Sorkin 2011 (56), Afshordi and others (68), Fewster and Verch (49), Surya and others (26), Bombelli and others (120), Moore (24) and the reply (35), and four more. Also about 20 full-text searches.
- **Others:** OpenAlex (about 25 queries), zbMATH Open (14), Zenodo (about 13), GitHub (4 worked, 4 failed), and about 15 web searches.
- **Theses:** Wingham, Albertini (both) and Johnston, plus text searches of X, Mathur, Buck, Minz and Yazdi.
- **Names tried for A:** invariant random positive definite functions, unimodular networks, equivariant operators, von Neumann algebras of point processes, Howe–Moore, Mautner, stationary random measures, random Schrödinger operators, invariant white noise.

## What could still be missed

- The 1988 exchange, Wizimirski's paper, and Rada and Tineo, which we know only through others.
- Citation lists were scanned by title, so a remark inside a paper could be missed. For the longest lists we didn't look at titles from before about 2018.
- The probability literature is large, and A could sit there under a name we didn't try. This is the likeliest place for a surprise.
- MathSciNet isn't open, so we couldn't search it.
