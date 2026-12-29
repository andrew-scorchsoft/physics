# Has this been published? Search report for D242

29 December 2026. Claude Opus 5.6, literature search agent. No specialist has checked this.
"Opened" means I read the quoted passage in the paper itself. "Abstract only" is marked where it applies.

## Verdicts

| Claim | Verdict | Why |
|---|---|---|
| **0. Original claim.** Exact order-independence plus finite range stops signals; signals need a quantified failure, non-locality or fixed steps | **PARTLY KNOWN, close to folklore** | The tension is stated by Wall and Carlip. The strictly commuting quantum case is a published theorem. The list of exits is mostly known |
| **1. No-go without site clocks.** Analytic, strictly finite range, exactly closed first-class constraints carry no signal | **PARTLY KNOWN.** The physics is anticipated; we found no earlier example of the theorem | Bahr, Dittrich and He, Dittrich, Wall and Carlip say or suggest it. Nobody we found proves it, or identifies analyticity as the condition |
| **2. Interpolation.** Signal speed × allowed tilt ≤ 1 | **Idea KNOWN, statement PARTLY KNOWN** | It is the rule that a slice must stay spacelike, standard in space-time meshing and multi-time theory. We found no earlier example of it derived from closure of lattice constraints |
| **3. Positive.** Any bounded finite-range spin Hamiltonian has commuting one-clock-per-site generators with exponential tails | **PARTLY KNOWN. Ingredients all KNOWN; combined statement: no earlier example found** | Flatness is automatic. The tails are a Lieb-Robinson estimate of a standard kind. A patchwork version with small errors is in Haah and others |

None of these should be called "first", "new" or "novel".

## 0. The original claim

**Closest statements, word for word**

- **Wall, [1201.2489](https://arxiv.org/abs/1201.2489), CQG 30 115002, section 1.1.** "The basic problem is that two different ways of evolving a spatial slice forwards in time need to give the same answer, i.e. their commutator must vanish up to a gauge-equivalence." And: "According to Perez [19], all known formulations of the Hamiltonian constraint in which the constraint algebra closes are "ultralocal" in the sense of Smolin [20], meaning that information does not propagate from vertex to vertex." He escapes with fixed steps that never overlap at one moment, so they "all commute with each other trivially". *Lacks:* any theorem. It is a remark about known cases.
- **Carlip, [1207.2504](https://arxiv.org/abs/1207.2504), Stud. Hist. Phil. Sci. B 46 200, section 3.4.** When evolution depends on data in a finite region, "as is the case in lattice models", the order of advance matters where domains overlap. This "would be interpreted as a failure of Hamiltonian constraints smeared by two different lapses to weakly commute. Avoiding this problem seems very difficult, requiring either an arbitrary division of space into nonoverlapping regions or the imposition of extremely delicate consistency conditions." This is our claim read backwards, with "seems very difficult" where we have a proof. *Lacks:* proof, hypotheses, numbers.

**Pieces that are already theorems**

- **Lemm and Wessel, [2411.19241](https://arxiv.org/abs/2411.19241), J. Math. Phys. 66 091901, Theorem 3.** For commuting, bounded interactions of range R, "[τ_t(A), B] = 0 if d(X,Y) > R". They say this "was observed before".
- **Prémont-Schwarz and others, [0912.4544](https://arxiv.org/abs/0912.4544), PRA 81 040102.** If all terms commute "there is simply no propagation of signals".
- **Haah, Hastings, Kothari and Low, [1801.03922](https://arxiv.org/abs/1801.03922), SIAM J. Comput. 52, appendix C, Lemma 12.** If ‖[h_X,h_Y]‖ ≤ 2η‖h_X‖‖h_Y‖, the Lieb-Robinson speed is at most of order √η, "giving zero Lieb-Robinson velocity in the limit of commuting Hamiltonians".

**The last one matters.** It is a published trade-off between disagreement and signal speed. For fixed generators, the commutator *is* the closure failure, so a speed v needs η of at least order v². Our bound Φ ≥ ‖[A(t),B]‖/(2t²‖A‖‖B‖) must be compared with it, and must not be sold as the only quantitative version. Ours adds clock-dependent generators.

*Caution.* The paper says Lemma 12 also holds for time-dependent Hamiltonians if its assumptions "hold for all time". Read as a bound on commutators at equal times, that can't be right: alternating layers of swaps commute at each moment, yet carry signals. My reading is that pairs of different times must be included. I worked this out by hand and nobody has checked it.

## 1. No-go without site clocks

**Closest statement.** Bahr, Dittrich and He, [1011.3667](https://arxiv.org/abs/1011.3667), NJP 13 045009, discussion: "If the theories are not topological, the coarse grained actions will in general be non–local" and "One possibility is, that to obtain closure of the constraint algebra, one might have to involve canonical formulations of such non–local theories."

| Work | Has | Lacks |
|---|---|---|
| Dittrich, [1201.3840](https://arxiv.org/abs/1201.3840), section 4 | "there are no examples yet where such a symmetry is realized for proper field theories with propagating degrees of freedom" | A reason it must be so |
| Dittrich, Kamiński, Steinhaus, [1404.5288](https://arxiv.org/abs/1404.5288), CQG 31 245009 | Discretisation independence "seems to be at odds with interacting theories, which possess local / propagating degrees of freedom", resolved by "non–local" actions. Proves there is no local invariant measure in linearised 4D Regge gravity | General theories; constraints |
| Bonzom, Dittrich, [1304.5983](https://arxiv.org/abs/1304.5983), CQG 30 205013 | Exact local algebra for 3D and flat 4D sectors. Corrects Bander's 1987 claim that such an algebra must be non-local | Curved 4D |
| Waelbroeck, Zapata, [gr-qc/9311035](https://arxiv.org/abs/gr-qc/9311035), CQG 11 989 | First-class lattice constraints when spacetime is flat. Section 5 points the **other way**: an existence theorem for first-class extensions means "our failure to find first-class constraints for lattice gravity is really our own failure" | Whether the extension is local. Our theorem would answer this |
| Zapata, [gr-qc/9603030](https://arxiv.org/abs/gr-qc/9603030), CQG 13 2617 | Says a first-class extension with local degrees of freedom exists near the flat sector, but "more of an existence statement than a constructive process" | Same |
| Thiemann, Zwicknagel, [2207.08290](https://arxiv.org/abs/2207.08290), PRD 108 125006 | "finite resolution (discretised) constraint algebras must not close" | Their reason is projection, not signals |
| Wieland, [2305.01803](https://arxiv.org/abs/2305.01803), CQG 41 015027 | Closes on one tetrahedron. "The main open problem ahead is to generalize the results beyond a single simplex" | Any statement on propagation |
| Bojowald, Brahma, Reyes, [1507.00329](https://arxiv.org/abs/1507.00329) | Local degrees of freedom make covariant holonomy models hard to find | Lattice theorem |
| Chiei Gamacchio, [Zenodo 24561963](https://zenodo.org/records/24561963), 26 Nov 2026 (**abstract only, files restricted**) | Lattice gravity that "closes the algebra exactly with nearest-neighbor structure functions" at linear order about flat space, with moving tensor modes. "Numerical tests find closure defects" on deformed backgrounds | The nonlinear theory. Fits our claim, and is the best live test of it |

**Loop quantum gravity**

- Smolin, [gr-qc/9609034](https://arxiv.org/abs/gr-qc/9609034), argues that "disturbances do not propagate more than a fixed finite distance", from how the constraint acts, not from closure, and "not at the same level of rigor".
- Perez, [gr-qc/0409061](https://arxiv.org/abs/gr-qc/0409061), section 4.3, says consistent quantisations "seem to share" ultralocality.
- Lewandowski and Marolf, [gr-qc/9710016](https://arxiv.org/abs/gr-qc/9710016), run the implication the other way: locality "is responsible for the vanishing of the commutator". Gambini, Lewandowski, Marolf and Pullin, [gr-qc/9710018](https://arxiv.org/abs/gr-qc/9710018), say the classical algebra needs constraints that "somehow move the vertices".
- De Vegvar, [1508.02482](https://arxiv.org/abs/1508.02482), PRD 93 104038: ultralocal constraints give no Lieb-Robinson light cone. His own example has commuting constraints, clocks that appear in other sites' constraints, and a light cone.
- Vertex-moving constraints do close non-trivially in a continuum limit: Laddha and Varadarajan, [1105.0636](https://arxiv.org/abs/1105.0636); Tomlin and Varadarajan, [1210.6869](https://arxiv.org/abs/1210.6869) (abstracts and introductions only).

**Results we must not appear to contradict**

- Varadarajan, [1609.06034](https://arxiv.org/abs/1609.06034): "The obstacle to propagation is then not ultralocality."
- Thiemann and Varadarajan, [2112.03992](https://arxiv.org/abs/2112.03992): "the burden of proof rests on those that argue that the locality of the action of the Hamiltonian constraint at vertices implies locality of its solution with no propagation". Both use changing graphs, finite moves and averaged states, so our hypotheses don't hold there.
- Höhn, [1411.5672](https://arxiv.org/abs/1411.5672): linearised Regge gravity has both the symmetry and lattice gravitons. They move by discrete Pachner moves, and the symmetry breaks at higher order.
- Marolf, [1409.2509](https://arxiv.org/abs/1409.2509), PRL 114 031104, freezes local observables for a different reason (the Hamiltonian is a boundary term). Cite it, and keep it separate.

**What theorem 1 adds.** A proof, no clocks needed, and the exact conditions: analytic, strictly local flows. We found no source that names analyticity.

## 2. Speed × tilt ≤ 1

- **Erickson, Guoy, Sullivan and Üngör, [cs/0206002](https://arxiv.org/abs/cs/0206002).** Space-time meshes grown by "pitching tents" need the "cone constraint" ‖∇t‖ ≤ 1 (wave speed 1). This is the same inequality and the same tent picture as our proof, for hyperbolic equations.
- **Petrat and Tumulka, [1308.1065](https://arxiv.org/abs/1308.1065), J. Math. Phys. 55 032302, section 1.5.3 and Theorem 8.** With interaction range δ, "the multi-time Dirac equation is consistent on the set (19) of δ-spacelike configurations", while without a cut-off, potentials are inconsistent (Theorems 3 to 7). So exact agreement plus interaction on limited slices is KNOWN for particles. Lill, Nickel and Tumulka, [2001.05920](https://arxiv.org/abs/2001.05920), prove a version with particle creation. *Lacks:* lattice, first-class constraints, the inequality.
- **Breuckmann and Terhal, [1311.6101](https://arxiv.org/abs/1311.6101), J. Phys. A 47 195304, section 1.3.** One clock per qubit. Valid clock settings are those where each pair is "either space-like separated or light-like separated". *Lacks:* smooth clocks, the inequality.
- **Jonay, Huse and Nahum, [1803.00089](https://arxiv.org/abs/1803.00089).** Cuts through a circuit with velocity limits, for entanglement. Related picture only.

**What claim 2 adds.** Only the direction: closure on slices of tilt δ *forces* speed ≤ 1/δ, with an example that approaches the limit. Present it as a corollary, not a headline.

## 3. Commuting local generators for any spin Hamiltonian

**Say this first: flatness costs nothing.** For any smooth family U(T), the operators U(−i∂_x)U⁻¹ commute. Petrat and Tumulka (section 2.3) state the matching picture, with evolution as parallel transport and consistency as zero curvature. The whole content is that U(T) can be chosen so each generator is local up to exponential tails.

| Work | Has | Lacks |
|---|---|---|
| Haah and others, [1801.03922](https://arxiv.org/abs/1801.03922), Lemma 6; Osborne, [quant-ph/0508031](https://arxiv.org/abs/quant-ph/0508031) (abstract, and as cited by Haah) | **Closest.** Evolution splits into overlapping space-time blocks with error O(e^{−μ dist}), so patches can be advanced separately | Exact commuting; smooth clocks; a tilt bound |
| Nachtergaele, Sims, Young, [1810.02428](https://arxiv.org/abs/1810.02428), J. Math. Phys. 60 061101, eq. 6.14 and Theorem 6.4 | Hastings generator D(s) = ∫ τ_t(H′(s)) W(t) dt, and that it is quasi-local. Our ĥ_x has the same form | One clock per site; time slicing |
| Wilming, Werner, [2006.10062](https://arxiv.org/abs/2006.10062), PRB 105 125101 | Lieb-Robinson bounds hold in exponential form "if and only if" interactions decay exponentially (k-body) | Many clocks |
| Slagle, [2210.09314](https://arxiv.org/abs/2210.09314), Quantum 8 1295 | A local gauge form of lattice quantum mechanics, equal to the usual one when connections have no curvature | Separate site times |
| Kapustin, Sopenko, [2201.01327](https://arxiv.org/abs/2201.01327) | Local densities and curvature for families of lattice systems | Time slicing |
| Arrighi, Nesme, Werner, [0711.3975](https://arxiv.org/abs/0711.3975), Theorem 1 | Discrete version: any causal unitary is built from "commuting unitary operators localized upon each neighbourhood" | Continuous clocks |
| Arrighi and others, [2404.05838](https://arxiv.org/abs/2404.05838), [2510.03296](https://arxiv.org/abs/2510.03296) | Local rewriting independent of order, with signals | Hamiltonians |
| Grimmer, [2204.02276](https://arxiv.org/abs/2204.02276), [2205.07701](https://arxiv.org/abs/2205.07701) (word-searched, not read through) | "Discrete general covariance": freedom to re-describe a lattice theory | Site clocks, constraints, slicing |
| Sinitsyn and others, [1711.09945](https://arxiv.org/abs/1711.09945) (skimmed) | Commuting multi-time quantum Hamiltonians, by integrability | Locality per site, as far as I saw |

**What claim 3 adds.** An exact, analytic, slicing-independent form of ordinary spin dynamics, with an explicit tilt bound δ* = 1/(2eκJ). Its value is as the matching half of claim 1: strict range forbids signals, exponential tails allow them. Expect a Lieb-Robinson specialist to call the estimate routine.

## Ways out already in print

- **Fixed steps:** Wall; Arrighi; Bond and Levine's abelian networks, [1309.3445](https://arxiv.org/abs/1309.3445).
- **Non-local constraints:** Bahr and Dittrich's group; Sung-Sik Lee, [1912.12291](https://arxiv.org/abs/1912.12291).
- **Continuum:** Anderson and Mercati, [1311.6541](https://arxiv.org/abs/1311.6541), abstract: consistency leaves "Lorentzian, Galilean, or Carrollian relativity, or constant mean curvature slicing".

## Two recent network models

- **Chrono-Grid Dynamics** (Jovanović, EPJC 86 752). Read in the author's [Zenodo copy](https://zenodo.org/records/21279986), because Springer's page would not load. The lattice algebra closes only up to terms that "vanish in the continuum limit", and appendix A is marked "(sketch)". **Not a counterexample.**
- **Alemayehu, [Zenodo 24227706](https://zenodo.org/records/24227706)**, 14 Nov 2026. Nearest-neighbour network with order-independent local clocks as a principle. Its measured mismatch falls as (cell/wavelength)², so it is small but not zero. Fits our claim, and its author could use the result.

## A precise addition this community could use

> On a fixed graph, real-analytic first-class constraints with strictly finite-range flows that close exactly carry no signal beyond the reach of one constraint. Exponential tails are enough to restore ordinary signals.

Lead with claims 1 and 3 as a pair. It tells people gluing simplices, or extending Waelbroeck and Zapata's flat model, not to look for strictly local constraints. Then:

1. Cite Wall, Carlip, and Bahr, Dittrich and He for the idea, and Haah and others for the speed bound.
2. List the exits: fixed steps, changing graphs, non-analytic switches, tails, second-class constraints, the continuum.
3. The open question worth most: **for strictly local analytic constraints with signals at speed v, how small can the failure to close be?** Haah and others answer it for fixed generators. Dependence on lattice spacing would be the useful form.

## What was searched, 29 December 2026

- **INSPIRE:** papers citing Smolin, Wall, de Vegvar, Thiemann and Varadarajan, Varadarajan 2016, Wieland, Petrat and Tumulka; recent citers of Marolf, Carlip, Dittrich and co-workers; titles since August 2026. Three late title queries (Tomonaga-Schwinger with lattice or spin; path independence; first-class with lattice) returned nothing, which may partly be query syntax.
- **arXiv API:** about 60 queries. No hits for Lieb-Robinson with multi-time and lattice, "hypersurface evolution", foliation with "quantum lattice", hypersurface with spin chain, or "small commutators" beyond Haah and one 2026 chaos paper (2610.15880, not opened).
- **Web:** 12 searches. **GitHub:** 9 repository searches, no hits. **Zenodo:** public search only.
- Zenodo 21391805 (Liu, July 2026, abstract only) claims commuting multi-vertex moves with fixed unitary steps. That is the known discrete exit. 22850397 is restricted.

**Not done.** Faddeev and Volkov's lattice models, Boll, Petrera and Suris on multi-time integrable systems, and the algebraic field theory literature on local S-matrices were not read. Bander's 1987 paper was seen only through Bonzom and Dittrich. Claims 1 to 3 got one short round, less than claim 0. A Lieb-Robinson specialist could know claim 3 under a name I missed.
