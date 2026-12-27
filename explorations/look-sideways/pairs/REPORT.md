# Which of our results say more together than apart?

**27 December 2026. AI work by one agent. Nobody else has checked it, and no specialist has. Nothing here meets the project's bar.**

## The short answer

I read all 270 results and 151 finds, and followed up five combinations. **I found nothing big, and no two results that truly contradict each other.** One combination survives as a small, clean rule. Another tightens one of our own predictions. A third belongs to a team already working on it.

| | What | Verdict |
| --- | --- | --- |
| **1** | If two masses become entangled, the *sign* of the effect says whether gravity is an ordinary quantum force | **Survives.** Small |
| **2** | Our prediction P01 asks for more than it needs to: about 16 seconds of coherence would do, not 28 | **Survives**, as a fix to our own page |
| **3** | Fields on random points glow even if they're quantum and their rule is a quiet one | **Handed to D121**, not counted |
| 4 | Gravity that isn't quantum must fade at short range, and quantum gravity can't | Killed as a test |
| 5 | Infinitely many horizons clash with a finite count of states | Killed |

## 1. The sign rule

**In plain English.** Experiments hope to see gravity entangle two masses. Some theories in which gravity isn't quantum can fake that, but only by blurring gravity so much that the effect runs *backwards*. A [November 2026 paper](https://arxiv.org/abs/2611.38148) proved that. Its authors add a warning: some altered versions of quantum gravity might look similar. Here is what those versions must give up. No ordinary quantum gravity can run backwards, or even run slow, whatever new short-range forces it contains.

**Set-up.** Two identical round masses, a distance d apart, each on two paths dx apart along the line joining them. A plane always separates them. E(r) is their energy at distance r. The entangling rate is

S = 2E(d) - E(d + dx) - E(d - dx). Let q be S divided by Newton's value.

| If gravity is... | Then | Status |
| --- | --- | --- |
| relativistic and quantum, with positive probabilities and no new "charge" that makes like repel like | **S >= 0**, with the Casimir force included | PROVED, given a published theorem |
| the same, and any extra pull comes from swapping single particles of spin 0 or 2 | **q >= 1** | PROVED |
| classical, continuous, memoryless, blurred by a positive round shape, and the masses entangle | **-0.137 < q < 0** | KNOWN ([2611.38148](https://arxiv.org/abs/2611.38148), equation D1) |

So the two camps never overlap, and nothing on this list lies between 0 and 1.

**Proof.**

*First row.* [Bachas](https://arxiv.org/abs/quant-ph/0611082) (equation 7) shows that mirror-image neutral bodies obey 2E(z1 + z2) >= E(2z1) + E(2z2). Put 2z1 = d + dx and 2z2 = d - dx. That is S >= 0. His proof uses only positive probabilities and relativity, to any strength of interaction. It assumes that gravity obeys the same positivity, which is safe for weak gravity between still bodies but isn't shown beyond that.

*A wider version.* His argument covers any two shapes, not just two distances. If body 1 is in shape or place A or B, and body 2 is the mirror image, then 2E(A, B') >= E(A, A') + E(B, B'). The left side minus the right is the entangling rate. So **any mirror-symmetric experiment has a fixed sign**, whatever the arms' direction.

*Second row.* Each particle of mass m swapped adds -a exp(-mr)/r, with a >= 0 for spin 0 and spin 2 between identical bodies. On a plane-wave basis across the line, each such term is a positive sum of exp(-Kz)/K, which is convex in z. So each adds to S with Newton's sign. Without extra terms, q = 1.

**Checks, NUMERICAL** ([`sign_rule.py`](scripts/sign_rule.py), [`general_setup.py`](scripts/general_setup.py)):

- 4,000 random mirror pairs with random extra pulls: q was never below 1. 20,000 random branch pairs: S was never negative.
- Gaussian blur with the least noise: it entangles out to 0.87 blur widths, always backwards. The paper has 0.875.
- *Controls that should fail, and do:* a negative-probability graviton gives q = -0.007 at half its range. Pairs that aren't mirror images often have the wrong sign.

**Results used:** R38 (positive probabilities mean a field's signal never weakens at short range), R41 (which shapes can't entangle), and P01, P10 and P13 (blur). R38 couldn't be applied to gravity itself, because the graviton's signal depends on a bookkeeping choice. An energy between two masses doesn't, so this gets round that.

**Why it isn't just one of them.** The 2026 paper compares against Newton's law only. It calls the reversal "a necessary condition [...] not a sufficient one", because "nonlocal modifications to quantum gravity can produce a similar suppression". Bachas doesn't mention entanglement. Together: seeing it backwards rules out every ordinary quantum gravity, even with unknown short-range forces and an imperfectly subtracted Casimir force.

**How I tried to kill it.**

| Attack | Outcome |
| --- | --- |
| A new force like electricity, between ordinary matter | **It works.** A repulsion 1.5 times gravity gives q = -0.48 at half its range. So the rule needs "no new like-repels-like charge". It would usually pull differently on different materials, which is a separate check |
| [Exponential nonlocal gravity](https://arxiv.org/abs/2303.17640), fat gravitons, ghosts, broken relativity | They can run backwards. That's the point: each gives up something on the list. So "backwards" means "not ordinary", **not** "classical" |
| Arms side by side instead of in line | **The sign test fails.** Blurred classical gravity then entangles with the normal sign, out to 1.76 blur widths. Only the size helps |
| Blur that boosts some wavelengths | Not covered. The 2026 paper assumes a positive blur |
| Is it trivial? | Close to it. It's two published theorems joined in a line. The wider version may be known to people who study static forces |
| Do we need it? | **The weakest point.** Force tests already forbid enough blur at distances above about 0.05 mm (0.03 mm for a Gaussian). So it only matters for experiments closer than that |

**Closest papers, opened:**

- [2611.38148](https://arxiv.org/abs/2611.38148), sections III and IV, appendices D and E: the classical half and the sign reversal.
- [quant-ph/0611082](https://arxiv.org/abs/quant-ph/0611082): the inequality.
- [1006.0984](https://arxiv.org/abs/1006.0984), equations 13 to 15: "weak gravity can never become weaker!" Nothing on entanglement.
- [2303.17640](https://arxiv.org/abs/2303.17640), [1907.01568](https://arxiv.org/abs/1907.01568), [2303.07371](https://arxiv.org/abs/2303.07371), [2203.00038](https://arxiv.org/abs/2203.00038), abstracts and a word search only: particular models. From the abstracts, nonlocal gravity entangles less and an extra dimension entangles more, as the rule expects.

We found no earlier example of the join. That's from eight arXiv searches, three on Zenodo and two on the web, on 27 December 2026. It isn't a full search.

**Who'd do something differently?** Teams planning these experiments below about 0.05 mm, closer than most plans we know of. They could put the arms in line and choose a readout that can tell the sign. Authors of the 2026 paper could replace their caveat with an exact list. That's a small group.

**Chances:** the proof stands, 85%. Nobody has said it, 55%. It changes what anyone does, 10%.

**First two steps:** (1) a fresh referee, aimed at whether gravity's positivity holds and at the "wider version". (2) A full search through papers citing Bachas and 2611.38148. If both pass, it's a paragraph in something larger, not a paper.

## 2. P01 asks for more than it needs

**The combination.** [P01](../../../PREDICTIONS.md#p01) says that entanglement beyond a negativity of 0.0813 rules out memoryless classical gravity, blurred or not. That needs each mass to stay coherent for about 28 seconds. But P01's masses are 0.45 mm apart, and P13 and our torsion-balance fits already cap a Gaussian blur at 37 micrometres.

**Statement.** With those limits in, this kind of classical gravity can't entangle P01's masses *at all*. So any entanglement would do, and the coherence time falls from 28.3 to about **16 seconds** (NUMERICAL, [`general_setup.py`](scripts/general_setup.py), using P01's own rate).

**Why.** To entangle, a Gaussian blur must be at least 0.45/0.875 = 0.51 mm wide, 14 times over the limit. For any positive round blur, 2611.38148 (Corollary 2) says that the pull at 0.45 mm must be 16% of Newton's or less. That fraction is the share of the blur inside distance r (its equation E4), so it only gets smaller closer in. **Gravity would be at least six times too weak at every distance below 0.45 mm.** It has been measured down to 52 micrometres and looks normal.

**What could be wrong.**

- I haven't refitted the balance data to every blur shape. For shapes other than Gaussian this is an argument, not a fit.
- It needs a round blur, and no memory.
- The force limit comes from other experiments. P01 already advises checking the force at the same distance, and that advice stands.

**Who'd do something differently?** Us, and anyone using P01 as a target. The published paper already says force tests close this loophole. Only the 16 seconds and the change to P01 are ours. **Chance it holds: 85%.**

**First two steps:** (1) another agent repeats the 16 seconds. (2) Add a dated note to P01 without changing the original wording.

## 3. For the D121 team

*I was asked to stay off this pairing, so it isn't counted. It came up from R38 and R101.*

**R101 says some field rules on random points stay quiet. That doesn't help once the field is quantum.**

**Statement (PROVED here in outline, unchecked).** Scatter points at random, evenly and with no preferred frame. Put any quantum field on them, in any state. Suppose that its averages look the same everywhere and at every speed, that they grow no faster than a power of distance and stay bounded close in, and that the average of the field squared at a point is w > 0. Then the averaged field carries *negative* energies, with weight growing as w times momentum to the fourth power.

*Proof.* The averaged two-point function is a point term, (density) x w x delta(x - y), plus a part that's bounded near zero distance. Its transform is a positive measure. Test it with a smooth bump of size P inside the backward light cone. The point term gives a constant times w P⁴. The other part stays bounded as P grows. So the weight there isn't zero. And w can't be zero if the field responds at all, since the response squared is at most 4 w w'. ∎

**What follows.** If ordinary matter feels the field at the points, empty space can make pairs at lowest order. If the averages look the same at every boost, the rate is infinite, by the argument in Gravity 23. Quantising the field isn't a way out.

**Why it may be worth little.** It's the graininess of the points that does it, and that's close to known arguments about random kicks. One thing for that team to check: whether matter that also lives on the points escapes.

## What I killed

| Idea | Results | Why it died |
| --- | --- | --- |
| **"Classical gravity must weaken at short range, quantum gravity can't"**: one curve, opposite slopes | R38, R92 | The quantum half is published ([1006.0984](https://arxiv.org/abs/1006.0984)). [Our own notes](../../ligo/any-classical/README.md) show that the classical half bites only inside nuclei, or not at all if gravity's messages are slow. Nobody can measure that. Item 1 is what was left |
| **Infinitely many horizons with the same mass and charge, against a finite count of states** | R121, R128, R180, R168 | The lists live in the limit where the number of states is already infinite. At any finite size the list can just stop, so there's no clash |
| **Family symmetry Q8 needs right-handed neutrinos**: a standard family has 15 particles, so two families in a doublet make an odd 15. With a neutrino it's 16 | R104, R29 | Already in D20's notes: published for the continuous version (hep-ph/0207110, as our notes describe it), and a heavy partner can hide the mismatch |
| **The slow-sound way out leaks broken relativity into matter** | R98, R222 | The mechanism is known, and it's in D88. With the medium's 1.5 nanometres, a rough size is (Planck length/1.5 nm)², about 10⁻⁵². Nobody could see it |
| **Bell tests on horizon-sized entanglement need more shared randomness than any region can hold** | R254 | True as arithmetic. Nobody would do anything with it |

## Clashes I checked that aren't

- **R32 against R164 and R165.** One says a trace-only classical gravity keeps heating finite. The other says it makes empty space glow without limit. Both hold: R32 counts the heating of slow matter, not pairs made from nothing. [Already noted](../../joining-up/boosts/PROOF.md).
- **R100 against R101.** Noise always grows, or it needn't. They cover different ways of building the rule.
- **R95 against R96.** Finite networks can't obey relativity, but one gives the right times. The second holds only over long distances.
- **R120 against R121.** Finitely many areas, or infinitely many. R120 needs a closed range for the field, and R121 breaks that.
- **R231 against R239.** Entanglement per volume can vanish, or can't. R239 needs a perfectly dark vacuum and local controls, which R231's examples lack.

## What it leaves open

Is there a rule like item 1 for arms side by side, where the sign doesn't help? For a Gaussian blur, when classical gravity entangles, its rate is at most 68% of Newton's (NUMERICAL), and ordinary quantum gravity's is at least 100%. Is there a figure below 100% for every blur shape? We found none in print.

## Check it

`python scripts/sign_rule.py` and `python scripts/general_setup.py`. A few seconds each. Needs NumPy and SciPy. Saved output is beside them.
