# Fourth referee: the theorem's wording and the newest passages

26 December 2026. AI referee, not the author. No specialist has read this. I read equations (1) and (2) and the statement of Theorem 1, wrote my own proof and attacks, then read the printed proof and the rest. I opened the README, `verify.py` and the earlier reports only after that. (The proof's first two lines were on the screen when I read the statement.)

My code: `scripts/referee4_theorem.py`, `referee4_uniform_mode.py`, `referee4_numbers.py`. None imports the authors' code. `verify.py` also passes, in 54 seconds.

## Verdict

| Part | Verdict |
| --- | --- |
| Theorem 1 | **Holds with one change.** The maths is sound. As worded, a correlated mixed start still breaks it. |
| Printed proof | **Every step holds** once that condition is in. |
| Use for the sodium clusters | **Holds.** Path pairs in this machine start at the same place, which is enough. |
| Quotations | All exact. Two passages leave out something the source says that a reader needs. |
| Numbers | All those I recalculated agree. One entry in Table 1 rests on a condition the note doesn't state. |
| Ready for a specialist? | **Yes, once the five required fixes are in.** None changes 640. |

## 1. Theorem 1

### My proof, by a different route

The loss in (1) is the average, over white noise in space and time, of the random phase exp(-i x integral of noise x density). Inside one ball, split the noise into its average and the rest. The average multiplies the total mass M, so it's the same phase whatever the parts are doing and whatever Hamiltonian moves them. While the balls are apart, the two averages are independent. Averaging them gives exactly (2). What's left over is still a legal quantum evolution, so it can't raise the trace norm of the block B that links the paths. While the balls overlap, the whole evolution is legal, so again the trace norm can't rise. If the start is a product, the trace norm of B starts equal to the size of its trace, and at the end the trace can't exceed the trace norm. That's the theorem.

This says slightly more than the note: B is exactly (2) times the block of another legal state, while the balls are apart. I checked that identity to 15 digits.

### Attacks

| Attack | Result |
| --- | --- |
| Strong, time-dependent Hamiltonians, different on each path, density an operator (two quantum particles in 2 or 3 cells, 192 runs) | Holds. The ceiling is never passed |
| Mixed inside, uncorrelated with the path | Holds |
| **Mixed inside, correlated with the path** | **Breaks the wording. See below** |
| Paths that overlap, part, and overlap again | Holds |
| Unbounded Hamiltonians | Holds if each generates a unitary evolution. The loss term is bounded, because the density is |
| Very peaked density | Holds. The loss only grows |
| alpha close to beta | Holds. The ceiling goes to 1. Below it, (1) isn't a legal evolution |
| Parts leaving the ball | Outside the theorem, which says "always stays" |
| Hamiltonians that push the centre according to the inside | Outside the theorem, which fixes two given paths |
| Centre read out while entangled with the inside, or with the inside measured too | Holds. The trace norm bounds what any readout can show |
| Contrast among only those runs that end with a chosen inside state | Holds in every run |

### The counterexample

"Let the inside start in the same state on both paths" can be true while the contrast starts at zero. Take an inside with two states, 0 and 1. Half the time prepare (path 1 + path 2) with the inside in 0. Half the time prepare (path 1 - path 2) with it in 1. The inside is the same even mixture on both paths. The two fringes cancel, so the contrast is 0. Now give the inside on path 1 a Hamiltonian that flips the sign of state 1. The fringes line up. In my run the contrast rises from 0 to 0.449, against a claimed ceiling of 0.

The cause is one step in the proof: "At the start B is a number times the shared internal state". That needs the inside and the path to be uncorrelated, not only the same. For a pure inside state the two mean the same thing, but a warm cluster is mixed.

### The printed proof, line by line

| Step | Result |
| --- | --- |
| No overlap, so the cross term vanishes | Right |
| Cauchy-Schwarz | Right |
| Rigid body: done | Right |
| "The size of its trace is the contrast" | Right up to a fixed factor. For equal paths the trace of the block is half the contrast |
| "At the start B is a number times the shared internal state" | **Needs the missing condition** |
| Equation for B, and N at least M^2/V | Right. The coefficients follow from (1) |
| Trace norm falls at least as fast as (2) | Right. N is bounded because the density is. That hypothesis is stated, but the proof doesn't say where it's used |
| Gaussian factor is an inner product of unit vectors | Right |
| Trace at most trace norm | Right |
| Example with up and down labels | Right |

## 2. The passages changed most recently

**Abstract.** Fair and accurate. It says what the result rests on.

**Path pairs in free flight.** Right. The third grating's operator, followed back, shifts position by a gap that grows to 107 nm at the middle grating. The middle grating changes momentum in whole steps, and an incoherent beam keeps only the step that closes the gap at the first grating. This agrees with the paper's own formula, S = B(-1) B(2) B(1). One condition is missing: the inside mustn't be linked to position across the beam. That's true of any ordinary beam, but the sentence says "exact".

**Notes under Table 1.** The numbers are right: 0.8 to 3, 6, and 29. But the far end of "1.5 to 6 left" takes the scalar noise as 4 times the wave noise. That's the largest ratio when beta is at most alpha/4. The note's own headline uses only alpha at least 3 beta, and there the ratio has no upper limit (2605.05375v2, in the caption comparing scalar and tensor noise: "the ratio runs away as 1/3x"). So on the note's own condition, LIGO sets no limit on that reading. **This must be said.**

**Running noise.** All four quotations are exact and fair. I get one part in 10^66 for the one-loop change too.

**Heating.** Right. The 5 angstroms is for the Gaussian Diosi-Penrose model, which is "a related model with different noise".

**Collapse models.** Right. (1) is the CSL loss with the smearing length taken to zero at fixed strength.

**Where the note disagrees with 2605.05375.** The physics is right: the clusters cap alpha - beta, so they put a floor under 1/alpha. The quotation is exact. But the same paper also applies the molecule limit to the wave noise, in its section on waves: "This leaves a viable window of roughly four and a half orders of magnitude", from 10^-71 to 10^-67. So it says both things. Quoting one makes the gap look wider than it is.

**2022 paper.** "In most cases, one imagines..." is exact. But the section the note names, "Decoherence rate example", opens by saying the opposite: "in general the decoherence rate can depend on the probability density". It gives an argument for that, and it leads the authors to ask for the packet's volume in future comparisons. The note quotes only the sentence it agrees with.

## 3. Earlier work that's missing

"The idea of the contradiction isn't ours" credits only a 2026 paper. Two sources the note already cites go further back.

- **2203.01982 (2022)** set molecule interference against tests of gravity, for the same kind of noise. It concluded that "it appears that classes of continuous CQ hybrid theories of gravity, including models without spatial correlations, are already experimentally ruled out". Its upper limit came from tabletop experiments, and it considered LIGO too.
- **2511.10738v1** reports that Penington combined LIGO's limit, D below 10^-68, with a lower limit of 10^-64 inferred from the LHC, which "leaves little apparent room for viable parameter space". That's the same clash with LIGO, with a different lower limit.

A specialist will know both. I didn't run a new search beyond the cited papers.

## 4. Numbers I recalculated

| Quantity | Mine | Note |
| --- | --- | --- |
| Radius, gap, flight, clear fraction, atoms | 4.11 nm, 107 nm, 12.29 ms, 0.923, 7,482 | same |
| Allowed loss exponent, from the paper's formula | 0.339 | 0.34 |
| LIGO's two limits on 1/alpha | 2.44 and 0.847 x 10^-67 | same |
| Mean cluster | 669 | 670 |
| All at 143, all at 197 kDa | 791, 591 | 790, 590 |
| Nuclei, 3 fm | 1.1 x 10^17, 3.1 x 10^17 (uniform balls) | 10^17, 4 x 10^17 |
| 2024 and 2022 rules | 8.7 x 10^7, 23 | 9 x 10^7, 23 |
| 1 MDa at 25 m/s | short by 19, exponent 6.6 | same |
| Blur needed | 15 nm | 15 nm |

I didn't recalculate the beam average. `verify.py` gives 640, and the third referee got 643 with separate code.

## Required fixes, with wording

1. **Theorem 1.** Replace "Let the inside start in the same state on both paths." with: "Let the inside start in the same state on both paths, uncorrelated with the path." In the proof, replace "At the start $B$ is a number times the shared internal state, so its trace norm equals the contrast." with: "At the start the inside is uncorrelated with the path, so $B$ is a number times the shared internal state, and its trace norm equals the contrast."

2. **Cluster section.** Replace "The paths in each pair start together, so the inside of the cluster starts in the same state on both." with: "The paths in each pair start at the same place, so the inside of the cluster starts in the same state on both, and nothing about it marks which path is which." Replace "if the beam is incoherent across a grating period and the gratings act the same way whatever the inside of the cluster is doing" with: "if the beam is incoherent across a grating period, the inside of a cluster isn't linked to its position across the beam, and the gratings act the same way whatever the inside is doing".

3. **Under Table 1.** After "Reference~\cite{os} uses it both ways." add: "The larger figure takes the noise in the potential to be four times the noise in the waves, the most allowed if $\beta\le\alpha/4$. With only $\alpha\ge3\beta$ that ratio has no upper limit, so on that reading LIGO alone can't close the window."

4. **Earlier work.** After "They used an earlier molecule limit." add: "In 2022 Oppenheim and co-authors~\cite{oswd} had already set molecules against tabletop tests of gravity, and wrote that ``it appears that classes of continuous CQ hybrid theories of gravity, including models without spatial correlations, are already experimentally ruled out''. Penington set LIGO against a lower limit drawn from particle collisions, which, as~\cite{op} reports, ``leaves little apparent room for viable parameter space''."

5. **Two fairness points.**
   - In "From matter to waves", replace "We differ because the clusters test $\alpha-\beta$, not the scalar noise." with: "Elsewhere it applies the molecule limit to the wave noise too. We think that's right, because the clusters cap $\alpha-\beta$, and $\alpha$ can be at most 1.5 times that."
   - In the 2022 bullet, replace "For the loss in~\eqref{rate}, we agree." with: "For the loss in~\eqref{rate}, we agree. But the same section argues that ``in general the decoherence rate can depend on the probability density'', and the paper asks for the packet's volume to be taken into account."

The status box and "all three referees' reports" also need updating.

## Optional

- After "The size of its trace is the contrast" add: ", once $B$ is scaled so that a perfect superposition gives 1".
- After "whatever $H_1$ and $H_2$ are" add: "($N$ is bounded because the density is)".
- At the end of the proof add: "The trace norm also limits what any readout could show, even one that looks at the inside."
- "0.8 to 3 left" reads oddly beside "short by". Say "from short by 1.25 to 3 left".
- With a 107 nm gap the third row changes too, to short by $1.3\times10^8$. Say so, or say that you've left it out.
- "Over 22 powers of ten" reaches far below 100 nm. Say why, or use the 14 powers that matter here.
- The labels in Figure 1 are small.

I saw nothing else wrong in the page images. The note doesn't oversell: its weakest point is named as the weakest point.

## What would change my mind

On the theorem: a product start that beats (2). On the use of it: a reason why the inside of a cluster would be linked to its place across the beam.
