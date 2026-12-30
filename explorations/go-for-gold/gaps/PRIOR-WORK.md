# Prior work: how big can the gaps in the sublattice weak gravity conjecture be?

Searched 30 December 2026. "Coarseness" k: the smallest number such that k times any charge has a light enough ("superextremal") particle.

## Verdict

| Our claim | Verdict |
|---|---|
| k = 8 with 16 supercharges | **NOT FOUND** as a number. The mechanism and the model are both KNOWN |
| k = 15 with 16 supercharges, counting every charge (found later, see MAX.md) | **NOT FOUND**. The models are KNOWN |
| k = 24 with 8 supercharges | **PARTLY**. 2502.14951 argues for k >= 21 in a supergravity model with 8 supercharges and no known string construction. No explicit string model above 5 found |
| A proved maximum | **NOT FOUND**. Listed as open in five papers |

Nothing found kills the project, but every ingredient is published, so someone else could get there quickly.

## What was searched

- INSPIRE, all papers citing these: 2502.14951 (10), 2502.19468 (15), 2603.04494 (2), 2511.09613 (9), 2201.08380 (325), 1606.08437 (262), 1606.08438 (205; Montero, Shiu and Soler, whose number is not 1610). With one side check, that gave 583 papers, filtered by title and abstract for coarseness, sublattice, CHL, asymmetric, quasicrystal, gauging and index.
- OpenAlex, papers citing the first four: nothing extra.
- INSPIRE full-text search: "coarseness" with "weak gravity" (15 hits), "WGC index" (1, unrelated), "LWGC" with "twisted circle" (0), "lattice weak gravity" with "Conway group" (0).
- arXiv abstract searches for the same ideas. OpenAlex and INSPIRE full text miss some papers, so "not found" is not "does not exist".
- About 50 full texts were downloaded and searched. We read the passages around each quote below, not every paper in full.

## Closest papers

**2502.14951, Confined monopoles and failure of the Lattice WGC.** Has our mechanism. Section 1: "LWGC violation with coarseness k in d dimensions can be achieved by compactifying a Z_k theory in D = d + 1 dimensions on a circle with a Z_k Wilson line". Footnote 4: "the coarseness of the sLWGC sublattice will be n, where n is a divisor of k that is determined by the spectrum of massless matter". So our phase lemma is a sharpening of theirs. Section 7.3: k of "21 or larger, which is by far the largest coarseness observed in any LWGC-violating example studied so far", but "an explicit F-theory realization of these models is still lacking". **We must not say "the record is 5" without mentioning this 21.**

**2502.19468, String islands.** Section 4: "the Z5 island violates the LWGC for strings in the strongest way ... 5 for the Z5 island. At least for theories with 16 supercharges, the previously known examples had coarseness 2 and 3." This is the largest explicit string-theory value found. It counts BPS strings and particles only.

**2603.04494, Nonabelian Lattice WGC.** "Significant open question: how large can the coarseness k be?" Its bound comes from the centre of the gauge group and "offers no immediate restriction on the coarseness in U(1) gauge theories".

**2511.09613, Bounds on discrete gauge symmetries.** "The index of the sublattice in variants of the weak gravity conjecture require such bounds." It bounds symmetry orders (5,040 in six dimensions with 16 supercharges) and never works out k.

**1606.08437, the original.** "The largest coarseness we have found for such a sublattice is 3." Footnote 25: large k "constitutes an interesting potential loophole that deserves further exploration".

**2201.08380, the review.** "It is plausible that the sublattice WGC will always be satisfied with a coarseness of O(1)."

**1504.07260, CHL models.** Tables 1 to 3 list all 42 symmetries, including 1^4 2^-2 4^-2 8^4. No weak gravity discussion.

**Others opened, no overlap found:** 2605.12594, 2605.03525 (proof programme for the bosonic string; the index is not bounded), 2611.37764 and 2611.25020 (four-dimensional islands, last month, no weak gravity content), 2603.17713, 2406.00129 (quasicrystalline landscape), 2501.17228, 2209.06214, 2209.03361, 2506.11699, 2302.09112, 2602.07113, 2607.15349, 2612.19257.

**Large k in effective theories, not string solutions:** 1812.05626 builds aligned axion windings that would be "a sub-lattice with parametrically large coarseness", "if realisable in string theory". Cite it.

## Who relies on k being small

- 2304.08512 (TASI lectures): "In known examples, n does not exceed 3." Now out of date.
- 2108.11383: "similarly that the sublattice index in the sLWGC case ... [is] O(1). These assumptions hold in all known examples". Used for axion string bounds.
- 1712.01868, eq. 2.7: the cutoff is (k e)^(1/3) M_Pl. "In string theory examples k cannot be parametrically large."
- 2109.07913 (kinetic mixing): "If the index of the sublattice could be made arbitrarily large then the kinetic mixing signal estimated here could be suppressed. However ... in all known examples, it is an O(1) number."
- 1708.02249: "a loophole: the index of the sublattice k can, in principle, be arbitrarily large".
- 1808.09966 (photon masses) and 2607.29682 (dark photons, July 2026) use the cutoff e^(1/3) M_Pl with k left out.
- 2509.02632 (cosmologists' handbook) repeats "did not encounter any cases with k > 3".

**Reading this fairly.** These authors say O(1), not "exactly 1 to 3". A k of 8 to 24 is bigger than they had seen, but not parametrically large, so it weakens their results by a fixed factor and breaks none of them.

No specialist has checked this.
