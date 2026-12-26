# What would we see if our results are right?

*26 December 2026. AI work, not refereed by a specialist. We wrote these down without looking at any dataset, only at published limits. A second AI agent then attacked the list, and this page is what was left.*

**Most of our results predict nothing you could observe.** We went through R01 to R24 and the eleven wave-1 folders. The first draft had seven predictions. The sceptic cut four and repaired the other three. All three are waiting for better experiments, and **none is evidence for a new theory of ours.**

## The predictions that survived

| | In one line | The number | How strong is it? |
| ---: | --- | --- | --- |
| 1 | If gravity entangles two small, undriven spheres strongly enough, a classical theory of gravity needs memory (or jumps) *and* a break with exact relativity (or infinite noise) | Pass a negativity of 0.0813, after 2.6 s for 1e-14 kg | The best of the three. It says what an experiment would settle, not what it will find |
| 2 | If time runs slow because it stops for about a Planck time at a time, wide atom interferometers should blur | At most 32% contrast left after 1 s | Nearly dead already. Only a contrived version is left |
| 3 | A lighter but more tightly packed neutron star would mean that its matter goes soft in the core and then stiff again | Squared sound speed below a third of light's | A reading guide. Mostly known since 2000 |

[final.jsonl](final.jsonl) has the full wording, assumptions, rivals, what would prove each one wrong and the sceptic's notes. [draft.jsonl](draft.jsonl) is the list before the attack, kept as it was. [nothing.jsonl](nothing.jsonl) lists the 30 results that predict nothing, or were already known or tested, with a sentence each.

## What was cut, and why

| Draft prediction | Why it went |
| --- | --- |
| A relativistic classical gravity with finite noise wouldn't bend starlight | **Not a prediction.** Light was seen to bend a century ago. [2401.05514](https://arxiv.org/abs/2401.05514) already says that gravity of this kind can't bend light. It stays as a step in prediction 1 |
| If gravity loses dimensions at short range, it gets weaker there. Healthy particles can only make it stronger | **KNOWN, both halves.** Dvali, Folkerts and Germani showed in 2010 that "weak gravity can never become weaker" ([1006.0984](https://arxiv.org/abs/1006.0984)). Modesto wrote in 2012 that knowing the dimension is equivalent to knowing the pull ([1202.3151](https://arxiv.org/abs/1202.3151), equation 97). The title was also too strong: a healthy force that pushes like charges apart makes the pull weaker. And seeing nothing could never prove the first half wrong |
| Without a hiding mechanism, gravity can't pull harder across the cosmos than in the laboratory | **It couldn't fail.** The test asked for hidden forces, dark-only forces and unhealthy theories all to be ruled out first. The proof is for flat space with constant strengths, but in healthy theories gravity's strength can drift over cosmic time ([2508.05729](https://arxiv.org/abs/2508.05729)). The link between cosmic and laboratory strengths was already worked out in [1606.05339](https://arxiv.org/abs/1606.05339) |
| Mirror families can't be hiding behind the Higgs boson | **It didn't follow.** T17-01 says that something is left over, not that it's three mirror families, so the "49 times" wasn't ours. The experimental part has been known since 2012 ([1209.1101](https://arxiv.org/abs/1209.1101)), and [1505.04312](https://arxiv.org/abs/1505.04312) already says that such models must "go beyond the Higgs mechanism" |

**Mistakes fixed in the survivors.**

- *Entanglement:* the draft missed that steadily pushing the masses lifts the classical ceiling from 0.0813 to 0.112. It's in the same preprint.
- *Entanglement:* it leaned on T18-01, which adds nothing here.
- *Paused time:* it mixed up how fast a stop ends with how often stops begin. They begin about 1.3e34 times a second, not 1.9e43.
- *Paused time:* it ignored the Sun, which slows our clocks 14 times more than Earth does.
- *Neutron stars:* it said the matter must change "abruptly". We built stable toy stars where it doesn't.
- *Neutron stars:* "1 in 1,860 realistic models" counted every model drawn. Most failed basic checks on mass and radius, so the figure is nearer 1 in 230, and it says nothing about real stars.

## The combined test: must gravity be quantum?

| Result | What it says | What it leaves open |
| --- | --- | --- |
| T05-01 | Memoryless classical gravity can't entangle ordinary spheres, but it can entangle close, wide plates shifted sideways | Shapes, blurred mass, memory |
| T05-34 | A relativistic classical gravity with finite noise can't bend light, whatever its memory | Theories that break exact relativity, have infinite noise or act in odd jumps |

**How they fit together.** Suppose an experiment sees more entanglement than memoryless classical gravity allows. A defender could say "my theory has memory". Relativistic theories need some, so the entanglement ceiling alone can't touch them. But light already rules those out, if their noise is finite. So the defender needs memory *and* a break with relativity (or one of the odd exits).

In fairness, these are two arguments joined by "and". The light-bending half is true today, with no entanglement experiment. Each covers the other's gap, and that's all we claim.

Two more results give background. T18-01 says to use entanglement, because noise and responses compared up to three at a time always have a classical copy. T05-101 says that watching alone doesn't explain why gravity slows clocks.

**The recipe.**

1. **Use spheres.** Flat, mirror-symmetric bodies are fine too if they face each other and are shifted within 72 degrees of the line joining them. Avoid close plates shifted sideways, where a pass could be classical.
2. **Measure how much entanglement there is.** Two-path classical models can't pass 0.0813, by [Haq's calculation](https://doi.org/10.5281/zenodo.25513293). With four or more paths that ceiling disappears, so keep to two.
3. **Leave the masses alone.** Mid-flight pulses, steady pushes and picking out the good runs all raise the classical ceiling. Many designs use pulses to fight noise, so this matters.
4. **Check Newton's force at the same distance.** [Braccini and co-authors](https://arxiv.org/abs/2611.38148) show that blurred mass, the other way for classical gravity to entangle, would cut the force by at least 84%.
5. **Run for longer.** We argue below that a memory much shorter than the run can't help.

**How far off is it?** Very. In the [original proposal](https://arxiv.org/abs/1707.06050), with a 2.5 second run, quantum gravity gives 0.078, just *under* the ceiling. Haq points this out, and gives the 2.6 seconds needed. We add the coherence: each mass must keep its rhythm for more than about 28 seconds. The heaviest objects to show interference, [sodium clusters](https://arxiv.org/abs/2507.21211), are about 40 million times lighter.

**The memory step (CONJECTURE, a sketch and not refereed).** The masses sit still on their paths, so they respond only to the slowest part of the noise. If the memory lasts a time m and the run lasts a time T, the noise trade-off holds for that slowest part just as in the memoryless case, with corrections of about m/T from switching on and off. So memory matters only if it lasts about as long as the run.

**A hint from electricity.** The T05-34 argument also says that a relativistic, finitely noisy *classical* electric field can't push charges apart. Charges do push apart, and that field turned out to be quantum. It's only a hint, but the one case we can check went the quantum way.

## What a surprise would mean

These aren't predictions. They're a sorting table.

| If someone saw | It would fit | It would count against |
| --- | --- | --- |
| Gravity noise that depends on direction or on the laboratory's motion | Classical gravity, which has to break relativity to bend light | Exact relativity |
| A small graviton mass, with relativity intact | Gravity as an edge effect of ordinary matter (T17-28 forbids only an exactly massless one) | It wouldn't help classical gravity: T05-34 covers that case too |
| Gravity weaker than Newton's below a tenth of a millimetre | Lost dimensions, blurred mass (in classical *or* quantum gravity), or a new force that pushes | Gravity made only of healthy, attractive particles. This rule is Dvali and co-authors', not ours |
| Entanglement from sideways plates but not from spheres | Classical gravity with linked noise | Quantum gravity, which entangles both |

T17-28 gives no size for the graviton's mass, so a null result can never prove it wrong. The present limit is 1.92e-23 eV ([2603.19019](https://arxiv.org/abs/2603.19019)).

On the third row, torsion balances saw Newton's law hold down to 52 micrometres ([2002.11761](https://arxiv.org/abs/2002.11761)). Most theories expect lost dimensions near the Planck length, about 1e30 times shorter.

## Paused time and the Planck rate

T05-101 asked whether time could run slow because it keeps stopping and starting. Clocks alone need stops shorter than about 2e-24 seconds. An atom's rest energy is a far faster clock. If the stops freeze that too, and differ between the two arms, [half-metre rubidium interferometers](https://arxiv.org/abs/1604.07810) need stops shorter than about 3e-44 seconds. That's roughly half the Planck time, often taken as nature's shortest.

So Planck-time stops must be shared across more than about 25 cm, or 52 cm if the Sun's slowdown counts too. To share them, places that far apart would have to stop together faster than light could link them. That's why we call the surviving version contrived.

This kind of test isn't ours. [Percival and Strunz](https://arxiv.org/abs/quant-ph/9607011) used atom interferometers in 1996 to limit jitter in time at the Planck scale. We don't expect to see the effect.

## Links we tried and dropped

- **Proton decay and T17-01.** The theorem gives no proton lifetime, no favoured decay and no mass scale. If SU(5) or SO(10) turned out to survive as an unbroken stage, three clean families would leave only Spin(3,11). But seeing a proton decay to a positron and a pion wouldn't prove that. The present limit, 2.4e34 years ([2010.16098](https://arxiv.org/abs/2010.16098)), doesn't touch the theorem.
- **Galaxies without dark matter.** A simple, healthy, linear force can't grow stronger with distance, so it can't replace dark matter. The best-known alternatives already escape, by being non-linear or by adding a push ([MOG](https://arxiv.org/abs/0712.1796)).
- **Quantum signs in the early universe.** T18-01 says that three-point patterns alone always have a classical copy. That limits arguments, not observations.
- **The speed limit on sound (R19).** Hot quark matter isn't in the class of fluids we proved it for.
- **Our own dark-sector models.** Already tested. The v10 examples needed a dark force more than 100 times above the survey ceiling.

## Limits

- Prediction 1 leans on proofs written by AI. Parts of T05-34 were rewritten after its referee's report.
- The 0.0813 ceiling and the sphere rule are other people's December 2026 preprints, with no peer review that we know of. Haq says that part of the ceiling is numerical.
- Some authors argue that classical gravity can entangle through the matter itself. [2512.13675](https://arxiv.org/abs/2512.13675) finds that effect negligible for bound matter. Our argument doesn't cover it.
- Prediction 2 assumes a Planck-time stop. Nothing in our result picks that length. The caesium limit takes a slow contrast decay at face value, and its authors call the exact rate hard to determine.
- Prediction 3 is NUMERICAL. The toy matter is a simple recipe, and our realistic example is slightly too big at 1.4 suns for the 90% range in [1805.11581](https://arxiv.org/abs/1805.11581).
- We know today's published limits, so "no dataset opened" doesn't mean we were ignorant of the results.

## Check it

- `python scripts/arithmetic.py` takes a few seconds and needs NumPy and SciPy. It rebuilds the 0.0813 ceiling and the entangling rate, tests the stop-start formula by simulation, and prints the other numbers here.
- `python scripts/soft_stretch.py` takes a few seconds. It builds lighter, more compact stable stars with no abrupt change in their matter. Add `search` for the wider search, about five minutes.

**What we searched.** On 26 December 2026 the sceptic searched the web and arXiv for classical gravity with entanglement, memory and relativity; lost dimensions and Newton's law; space-time jitter and matter waves; twin stars and compactness; and cosmic gravity without screening. We found no earlier example of the light-bending step joined to the entanglement ceiling. A search that finds nothing isn't proof.

**Opened by the sceptic** (relevant parts, not cover to cover): 1006.0984, 1202.3151, 1209.1101, 1505.04312, 1604.07810, 1606.05339, 2002.11761, 2104.02835, 2210.07289, 2510.12870, 2611.38148, astro-ph/0001467, gr-qc/0603112, quant-ph/9607011 and Zenodo 25513293. Abstracts only: 1805.11581, 2401.05514, 2508.05729, 2512.13675, 2609.16126, 2612.39828 and Zenodo 25304596.

**Opened for the draft:** 0712.1796, 1204.1975 (abstract), 1707.06050, 1912.02067, 2010.16098, 2207.00043, 2411.12026, 2507.21211, 2603.19019 and 2610.25994. The Cassini and Gravity Probe B figures come from our earlier folders.
