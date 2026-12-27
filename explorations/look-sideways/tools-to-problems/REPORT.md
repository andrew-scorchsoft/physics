# Can a tool we built for one subject answer an open problem in another?

27 December 2026. One agent's work. No physicist has checked it, and no fresh agent has refereed it.

## Summary

- **Nothing here meets the bar.** We looked for a big use of our small results and didn't find one.
- **One of five candidates survived, and it's small.** Horowitz and Lu ask whether every negative-energy "bubble of nothing" starts by growing. In empty space the answer looks like **no** (NUMERICAL, two methods, plus a short argument by hand). Whether such a bubble goes on to form a naked singularity is the part that matters, and it's untouched. We'd put that at about 5%.
- **Our favourite failed.** We hoped to show that averaging can't repair the broken symmetry of de Sitter space. The mathematics holds, but it describes the wrong quantum state. A two-line inequality is left over.
- **The lesson.** Our tools mostly move between subjects as "no" results about averages over all states or directions. The open problems usually ask about one special state, so the tools often miss.

## How we looked

We read all our results and all 1,021 problems marked open, partly answered or unclear, with this tool list in hand. We ran `tools/active.py` and avoided the live branches.

| # | Tool | Results |
|---|---|---|
| 1 | Bell evidence as entanglement entropy | R59, R146, R248–R254 |
| 2 | Stiffest-matter stars, as optimal control | R25, R26, R72, R169 |
| 3 | Stability gives speed limits | R19, R20 |
| 4 | Noise floor for forces that can't entangle | R41, R85, R176, R219, R229 |
| 5 | Growth rates on random points | R123, R127, R140 |
| 6 | Mod-2 anomalies of a small group | R103, R104 |
| 7 | Least noise allowed by a symmetry | R31, R44, R82, R92, R223 |
| 8 | Choose the shape first, then solve for the theory | R121, R128, R178, R180 |
| 9 | One root only, from an entropy formula | R107–R109, R131–R135 |
| 10 | Exact path sums on layered causal sets | R105 |
| 11 | Closed-form stability tests for Higgs models | R33, R34 |
| 12 | Classical imitators of quantum data | R35 |
| 13 | Odd-or-even tests from group theory | R29, R87, R88, R167 |
| 14 | A limit on spectral dimension | R38 |
| 15 | No-go for gravitons on slices | R39 |
| 16 | Smeared dispersion arguments | R40, R89, R90 |
| 17 | Pulses that disturb least | R212–R215, R233, R259 |
| 18 | Escape rates in random inflation | R115 |
| 19 | A positive solution means the space goes on for ever | R168 |
| 20 | No nearly even average over boosts (non-amenability) | R94, R95 |
| 21 | Counting dips along a light ray | R198, R263 |
| 22 | How badly an inverse problem loses information | R78, R117 |
| 23 | A go-between must hold a qubit | R86 |
| 24 | Longest-chain simulations | R137–R139 |
| 25 | Glow from boost-invariant noise | R164–R166 |

## The survivor: a negative-energy bubble that starts by shrinking (Q0871)

**The idea.** If space has a curled-up extra dimension, it can hold a bubble where that dimension shrinks to nothing and space ends. The total energy can be negative. If such a bubble collapsed, it couldn't become a black hole, because those have positive energy. It might become a naked singularity instead. So people want to know whether they always start by growing.

**The authors' words.** "It remains an open question whether any time-symmetric Kaluza-Klein bubble spacetime with a negative energy always starts out expanding." (Horowitz and Lu, 2507.22120, section on the initial acceleration.)

**The tool.** Number 8, from our charged-horizon work (R121, R128): pick the shape you want, solve a linear equation for the rest, then make a local change that keeps the conditions far away. Only the idea carries over, not a theorem.

**Why it isn't obvious.** Corley and Jacobson (gr-qc/9403017) showed that every negative-energy bubble in the Brill–Horowitz family starts by growing, and took that as a sign that naked singularities are unlikely. Horowitz and Lu found the same for very negative energy. But the first push depends only on the shape right at the bubble, while the energy depends on the shape everywhere.

**The argument by hand (not refereed).** Take the metric f(l)²dχ² + dl² + r(l)²dΩ² at a moment of rest. The empty-space constraint is linear in f:

f″ + 2(r′/r)f′ + (2r″/r − (1−r′²)/r²)f = 0.

The bubble's area starts with A″/A = −2(1/r₀² − 2r″(0)/r₀), so it shrinks if r″(0) < 1/(2r₀). Now flatten r″ within a distance δ of the bubble, and add it back just outside so r′ still tends to 1. As δ → 0, r, r′, f and f′ beyond the dent tend to their old values, and so does the energy. So any smooth negative-energy bubble with this symmetry can be made to start by shrinking.

**The kill test.** `scripts/bubble_kick.py`, in units where r₀ = 1. E is proportional to the total energy.

| Bubble | Dent width | E | A″/A |
|---|---|---|---|
| A | none | −2.518 | +18 (grows) |
| A | 0.1 | −2.276 | −1 (shrinks) |
| A | 0.03 | −2.502 | −1 (shrinks) |
| A | 0.2 | −0.986 | −1 (shrinks) |
| B | none | −101.8 | +10 (grows) |
| B | 0.03 | −93.4 | −1 (shrinks) |

A fixed-step solver agrees to about 0.05% in the rows we checked with it (all except the 0.2 row). The script gives the right energy and zero push for the known static bubble. Two honest notes: our first dent spoiled the condition far away and gave positive energies, so we fixed it; and bubble B with a 0.1 dent isn't valid, because f changes sign.

**Papers we opened.**

- 2507.22120: asks the question. Its formula (34) for the push matches ours.
- gr-qc/9403017: proves growth for the Brill–Horowitz family only.
- hep-th/0308116: already has negative-energy bubbles that start by shrinking, but **with a gauge field**. They bounced, with no naked singularity. So only the empty-space case is left for us.
- 2501.11642 (abstract and energy section): negative-energy starting data. Our keyword search of it found nothing on the first push.

We found no earlier empty-space example. We searched arXiv, INSPIRE citations and the web on 27 December 2026, but not Zenodo or GitHub.

**What would change, and for whom.** People who study the stability of extra dimensions lose one argument for safety: "negative-energy bubbles start by growing". That's a narrow field. If one collapsed to a naked singularity, many more people would care.

**Chances.** The simple "no" survives a referee: 90%. It matters beyond a few specialists: 5%, because the dent is thin and the similar charged bubbles all bounced.

**First two steps.**

1. Give a fresh agent the question and 2507.22120, without our answer. Ask it for a proof or a counterexample.
2. Evolve bubble A with dents of 0.1 and 0.2 in a spherically symmetric code, checked against the exact Witten bubble. Stop if they all bounce, and record that.

## Killed

**1. Averaging can't mend de Sitter symmetry (Q0983, tool 20).** Susskind (2106.03964) says: "it is an interesting conjecture that the symmetry-violation is washed out by some form of ensemble averaging".

- What we have, by hand and not refereed: in any finite space of states, let E₃ = [K₁,K₂] + iJ and E₂ = [J,K₁] − iK₂ be the errors. Then ‖J‖² + ‖K₂‖² ≤ ‖E₂‖‖K₂‖ + ‖E₃‖‖J‖, with sizes averaged over all states. So the errors can't be small next to the generators, however many states there are. Mixing many such systems doesn't help.
- What killed it: `scripts/finite_symmetry.py`. In one cut-down example the average error in the group law stays at 0.95 from 21 to 641 states. But on the seven lowest states it falls to 10⁻¹². Susskind's estimate is about one special state, not the average state. So his tiny e^(−S) violation can still be right, and "it must be order one" is FALSE as an answer to him.
- We opened hep-th/0212209, 2106.03964 and hep-th/0410227, and searched 2206.10780, 2511.00622 and 2411.08090 for the key terms. We found no earlier use of this inequality for de Sitter space. It's close to a 1950 theorem by Segal and von Neumann that we couldn't open, so assume the mathematics is known.
- What it points to: ask how many states can share a good symmetry up to a given boost, not whether the symmetry exists.

**2. Reference frames for relativity must wear out (Q0757, tool 20).** The paper (2301.09877) says: "It would be interesting to know whether similar results can be derived for infinite dimensional systems." We guessed that boosts would always damage the frame. A rough argument says that's FALSE: a sharply set frame should survive for any such group. What fails is one step of the paper's proof, which needs a perfectly even state.

- Left over (by hand, not refereed): for any state of massive particles, the overlap between √ρ and its boosted copy, averaged over direction, is at most h/sinh h for rapidity h. `scripts/hidden_frame.py` fits: the best packets reach 0.8508 against a limit of 0.8509 at h = 1. Galilean boosts have no such limit. It's a neat partner to R94, but we can't name anyone who'd act on it.

**3. Negative-energy limits against early-universe stories (Q0634, tool 21).** KNOWN. 2605.18965 proves that flat and open universes which never end must break the averaged rule, cyclic ones included. 2608.29556 extends it to universes that expand unevenly. 2503.19955 applies the smeared rule to bounces.

**4. Classical electricity by the gravity trick (Q1018, tool 4).** A rough estimate says the noise would tear hydrogen apart in about one atomic time. Trapped-ion gates already entangle through electric forces. The answer is clear and nobody would change course. We didn't open a paper for this one.

**Dropped before a full test:**

- Q0608: quantum origin of cosmic ripples. Our own t18-01 notes already cover it.
- Q0290: graviton detection. R35 already says it.
- Q0535: early Hubble limits. Published papers cover it.
- Q0762 and Q0867: few people would use the answer.
- Q0888, Q1003, Q0222, Q0431, Q0432, Q0602, Q0554, Q0584, Q0903 and Q0352: none of our tools really fits.

## What this leaves open

- Does an empty-space, negative-energy bubble that starts by shrinking always bounce?
- In a finite space of N states, how many can obey de Sitter symmetry to a given accuracy, up to a given boost?
