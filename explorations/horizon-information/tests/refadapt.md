# D108 independent audit, 28 December 2026

Test that would kill the proposed restriction. A thin strip along the null face could have so few near witnesses that the spacelike-face exponent fails. For the lower bound, check whether the order or the supplied marks can determine the remaining near maxima without an answer. Check whether previous work already gives the same two-face result and query accounting.

## Literature checked before calculation

I reviewed the earlier D108 search and searched arXiv and the web including indexed GitHub, Zenodo and recent results for spacelike boundaries, null boundaries and corners, maximal elements, hidden ideals, exact monotone learning, queries, borders, labels and Pareto records. A further search covered sampling followed by top-down queries. Index coverage is incomplete.

* **KNOWN.** [Buck, Dowker, Jubb and Surya, (45), second line for F_k](https://arxiv.org/pdf/1502.05388#page=12) give the spacelike leading term for k=0, d=4, including the coefficient per unit proper volume. Their full spacelike calculation does not itself bound the competing null edge in the near region. [Rideout and Zohren, §4.1.2](https://arxiv.org/pdf/gr-qc/0606065#page=12) already have the null square-root order for a flat example.
* **KNOWN.** [Torvik and Triantaphyllou, pp. 146–147](https://www.csc.lsu.edu/trianta/Journal_PAPERS1/INFORMS2002PaperonMonotoneBooleanFunctionsByTRIANTA1.pdf#page=4) state the compulsory border lower bound on the Boolean cube. [The hidden ideal problem, §1.1](https://combinatorialpress.com/jcmcc-articles/volume-128/an-efficient-search-strategy-for-hidden-ideals-in-pointed-partially-ordered-sets/) is closely related but requires a single generator for each nonempty ideal and limits positive answers, with worst-case bounds. The near set is an order ideal. The three earlier references for disagreement, records (Remark 1.4) and the Mecke equation check out.
* We found no earlier example in this search of a bound on the exact missing-label cost on this cylinder, including the truncation effect. This is an application of standard ingredients and has no direct bearing on how many events resolve the sign.

## Audit of the original calculation

The stated constants check out. The half-interval comparison multiplies π/24 by 1/16 and 4/π², giving 1/(96π). The one-sided Gaussian integral contributes √π/(4χ√(λc)), reproducing L with both sides. The belt thickness is at most 1 < π/2. The factor from its angular measure and minimum sin²χ is π²/2. The angular Jacobian and limiting triangle give b as written. A check at F=1 gives b=(π/2)(1−χ cotχ), tending to πχ²/6 at the apex as in flat space. The algorithm, independent marking, two lower-bound completions, thinning, domination and ratio are sound for the stated information. 'Every cap below the slice is complete' means every future cap of an observed event cut off at the slice. The result is in expectation for the fixed geometric labelling and assumes correctness on all monotone completions. The worst label assignment on each order is a different question.

## Restriction to 0<t<T=t₀

**PROVED here, see [independent check](adaptfinal.md).** For fixed 0≤q<1 the optimal expected additional cost is asymptotic to (1−q) A ρ^(3/4), where

    A = Γ(5/4)(3/π)^(1/4) ∫_{χ>T} F(T,y)^(3/4) dvol_{S³}(y).

Here T is strictly between 0 and π. This is the proper three-volume of the near portion of the slice times the standard spacelike factor. No symmetry of F is required. The random priority algorithm costs asymptotically (4/3)(1−q^(3/4)) A ρ^(3/4). The two differ at q=0 by a factor 4/3.

The far predecessor intervals are unchanged, giving D_far(λ)≤(L/2)√λ. For a near event set h=T−t, δ=χ−t, a=min(δ,h). Advance time h/2, moving a distance (h−a)/2 along a meridian towards the south pole. When δ<h there is room since π−χ=π−T+h−δ. Otherwise stay put. The endpoint's near margin is δ−a/2>0. The whole Alexandrov interval to it consists of near successors below T. In polar coordinates about the event this interval contains a flat one and has volume density at least 4m/π² relative to flat, since its radii are at most h/2<π/2. Its flat squared proper duration is (2ha−a²)/4≥ha/4. Thus

    W ≥ c h² min(δ,h)²,   c=m/(96π).

The dangerous strip 0<δ<h contributes at most

    4π M λ ∫₀ᵀ min(h,√π/(2√(cλ) h)) dh = O(√λ log λ)

as λ grows, by integrating in δ first and splitting at h=λ^(−1/4). On δ≥h (equivalently χ≥T) put h=z λ^(−1/4). After division by λ^(3/4) the integrand against dz dvol_{S³} is bounded by M exp(−c z⁴). For almost every such spatial point χ>T the full cone is near once 2h<δ. Its volume satisfies W/h⁴→πF(T,y)/3 by smoothness and the small-ball volume 4πr³/3+O(r⁵). Integrating the limit gives A as claimed and D(λ)∼A λ^(3/4). This gives a global D(λ)≤K λ^(3/4) by also using D≤λV at bounded densities. The priority formula now gives its stated cost by domination with K r^(−1/4). Missing extrema give the lower bound in adapt.md.

## Achieving the compulsory leading coefficient

A simple two-stage strategy closes the constant gap. Give each initially missing event an independent chance p=ρ^(−1/3) of a pilot query (ρ≥1). Then visit the remaining events in a reverse linear extension, successors first, applying both inference rules and asking only if necessary. This is exact on every finite monotone assignment. Every near nonmaximum has an already settled near successor at its turn. Thus all near questions outside the pilot are compulsory. A far event queried at that stage must lack any earlier far predecessor in the supplied or pilot sample, whose density is ρs for s=q+(1−q)p. Therefore

    (1−q)D(ρ) ≤ E Q ≤ (1−q)D_near(ρ) + (1−q)pρV + (1−s)D_far(ρs)/s
                   ≤ (1−q)D_near(ρ) + (1−q)(V+L/2)ρ^(2/3).

This proves the claimed optimum to leading order. For fixed q>0 omit the pilot and the last extra term is at most (1−q)L√ρ/(2√q). To dispense with known density even at q=0, choose p=n^(−1/3) given observed size n≥1. Conditional on n, points are independent with law dV/V. The expected number of far events lacking pilot predecessors is at most

    (n/V)∫_far exp(−(n−1)pW/V) dV ≤ (L/2)n/√(V(n−1)p)

for n≥2, again O(n^(2/3)). Handle n≤1 directly and take expectations by concavity. These guarantees count questions only. No coordinates, sign data or extra above-slice points are used. The pilot argument is an additional calculation checked in [the second review](adaptfinal.md).

No breakthrough. The practical distinction is between a two-sided observation and a past sample. Neither cost lower-bounds sign-only inference, and neither claims a passive estimator.
