# If gravity can't entangle, how badly must it break momentum conservation?

**Question (T05-08).** Must a gravity that conserves total momentum exactly be able to link two masses by quantum entanglement?

> [!IMPORTANT]
> **An AI referee read the proofs line by line on 26 December 2026, and no specialist has checked them.** The referee found our proofs right but our claims too wide: the trade-off in claims 3 to 3c is **FALSE** if the two bodies start out entangled. This page and [PROOF.md](PROOF.md) now say so. A [second check](../RECHECK.md) then found that claims 3 and 3c also need the average push not to depend on where the pair is. That's fixed here. The report is in [REFEREE.md](REFEREE.md).

## The short answer

**Yes, and the general point was already published.** Angeli and colleagues proved in 2501.13030 that a classical gravity must change the total momentum. Their definition of "classical" differs from ours, but the message is the same, so we claim no credit for the headline.

What we add is the size of the leak, and a proof that three obvious escapes fail. **The next four points are for two masses that aren't already entangled with each other when the clock starts:**

- **There's a price list.** If gravity never entangles, the random jitter in one mass's momentum times the random jitter in the total can't go below a fixed amount, set by Planck's constant and how quickly gravity changes with distance.
- **Memory doesn't help.** For such a start, the rule holds over any length of time, however complicated the theory's memory.
- **More bodies don't help.** It holds for any two groups of particles that start unentangled.
- **A classical field that carries momentum doesn't help.** Count the field's share too and the total still has to jitter, as long as the field doesn't know in advance where the masses are.

**If the two masses start out entangled, the price list can fail.** The referee found an example where the product of the two jitters drops as close to zero as you like. We'd missed it.

**There's no lower limit on the leak by itself.** It can be made as small as you like, but only by making each mass jitter more. That corrects the simple either-or in the original idea.

**What it doesn't mean.** It doesn't show that gravity is quantum, or that momentum conservation fails in nature. It says that a gravity that never entangles, yet pulls harder at shorter distances, can't also conserve momentum exactly, under the assumptions below.

**Why, in plain English.** To pull on a mass by the right amount, a classical field has to find out where the mass is. Finding out gives the mass a random kick, and nobody knows the size of that kick, so nothing can give back an equal and opposite one. A field that never looks can still hand over momentum, but it must push equally hard everywhere.

## The exact claims

"Never entangles" means that each branch of the evolution is a product of an operation on A and one on B, even with a classical system passing between them. Everything made of local operations and classical messages is like this. Proofs are in [PROOF.md](PROOF.md).

| | Claim | Status |
| --- | --- | --- |
| 0 | Classical gravity can't conserve total momentum | **KNOWN** (2501.13030, Theorem 5, with a different definition of classical) |
| 1 | Suppose gravity never entangles, evolution is linear, and the distribution of total momentum (field included) never changes, for every starting state. Suppose too that the field's starting state doesn't depend on where the bodies are. Then the momentum passed to A doesn't depend on where A or B is. So no force that varies with distance, Newton's included. Any memory, any two groups of bodies, entangled or not at the start | **PROVED** |
| 2 | For Markovian noise that depends only on positions: conserving total momentum exactly and never entangling happen together if and only if the evolution is random equal-and-opposite kicks plus separate motion that conserves momentum by itself. The mean force is then the same at every distance | **PROVED** |
| 3 | Approximate version, for any memory: `Var(ΔP_A) Var(ΔP_total) >= ħ² (gradient of the mean impulse on A)²`. This is for two groups with no separate field, when total momentum is conserved on average **and the average push doesn't depend on where the pair is**, **for starting states in which A and B aren't already entangled (product or separable)** | **PROVED** for those starts. **FALSE** for entangled ones, or without the condition on the push, when only ħ²/4 is left |
| 3b | With a classical field carrying momentum, the same holds with at least ħ²/4 in place of ħ², **for the same unentangled starts, and a field with no prior record of where the bodies are** | **PROVED** for those starts. **FALSE** for entangled ones |
| 3c | Same method: `Var(ΔP_A) Var(ΔP_B) >= ħ² (gradient)²` when action equals reaction on average **and the average push doesn't depend on where the pair is**, **for the same unentangled starts**. Without that condition only ħ²/4 is left. This is the Kafri-Taylor noise bound without their memoryless assumption. For linear monitoring-and-feedback models, 2611.17642 already has a bound of this kind | **PROVED** for those starts. **FALSE** for entangled ones |
| 4 | Claim 3 can't be improved: for a linear force, an explicit local model gets as close as you like | **PROVED** |
| 5 | "A non-entangling gravity must break momentum conservation by at least some fixed amount" | **FALSE** (claim 4 makes the leak as small as you like) |

`ΔP` means the change in momentum over the time interval, taken as the difference of two quantum operators, final minus initial. **It isn't the spread you'd get by measuring the momentum twice,** because the first measurement would spoil the position information the bound relies on. Nor is it the growth in the momentum's own variance. PROOF.md defines it exactly.

**Two limits on claim 1.** A field that starts out knowing where the bodies are can push them as Newton's law says and still conserve momentum exactly. It just can't respond to where they really are. And theories whose evolution isn't linear, such as Schrödinger-Newton ones, aren't covered.

**The example that breaks 3 to 3c for entangled starts.** Toss a shared coin. On heads, read both momenta and scale them up. On tails, read both positions and push each mass accordingly. This uses only local measurements and shared chance, and it conserves total momentum on average. If the pair starts with a sharp separation but a widely spread centre, the product of jitters tends to zero while the claimed minimum stays put. Details are in [PROOF.md](PROOF.md#the-bound-fails-for-entangled-starts).

### For Newton's gravity

For two masses at distance d, with memoryless noise that depends only on their positions, write D for how fast a momentum variance grows. This is the same as the two-sided force-noise spectrum. Along the line joining them:

**`D_A × D_total >= (ħK)²`, with `K = 2 G m_A m_B / d³`.**

This one holds for any starting state, entangled or not. For memoryless noise of a more general kind, the masses must start unentangled.

This memoryless case follows in one line from published bounds (2603.26075 and 2605.26215). The parts that don't are in claims 1, 2, 3 and 3b.

There's a version for superpositions too. Let one mass be put in two places a apart, and let the whole pair be put in two places s apart. If gravity never entangles, their rates of losing coherence multiply to at least `ω²/4`, where ħω is the double difference of the gravitational energy, about `K a s`. This holds for position-dependent Markovian noise that adds no force of its own.

## What a laboratory could look for

If one mass and the total are **both** quieter than ħK, gravity must entangle, under these assumptions. **The two masses must also start out unentangled,** unless you assume that any classical noise is memoryless and depends only on position. For two equal masses that means both have momentum noise below:

| Two masses | ħK (N²/Hz) | As acceleration noise of one mass |
| --- | --- | --- |
| 1 mg, 1 mm apart | 1.4 × 10⁻⁴⁷ | 3.7 × 10⁻¹⁸ m/s² per √Hz |
| 1 g, 10 mm apart | 1.4 × 10⁻⁴⁴ | 1.2 × 10⁻¹⁹ m/s² per √Hz |

- **It's far out of reach.** 2603.26075 puts the 1 mm threshold about 1,000 times below what LISA Pathfinder reached.
- **Today's data demand almost nothing.** LISA Pathfinder's masses (1.928 kg, 37.6 cm apart) each had less than 2 fm/s² per √Hz of noise in 2405.05207. For non-entangling gravity whose noise is memoryless and depends only on position, that forces total-momentum noise of only about 1.3 × 10⁻⁵⁵ N²/Hz, some 10²⁵ times less than the single-mass figure.
- **Heating is hopeless.** Noise at the threshold warms a 1 mg mass at 7 × 10⁻⁴² watts.
- **It's no easier than existing tests.** Watching both masses separately gives a bound of the same size. The gain is in knowing where the noise must turn up.
- **Seeing extra noise wouldn't prove gravity classical.** Only its absence says something.

## What it means for joining gravity and quantum theory

It sharpens a choice. Keep momentum conservation exact and gravity must be able to entangle, or else break one of the assumptions below. Give up exact conservation and the product rule sets the cost, for masses that start unentangled. This doesn't show that gravity is quantum, and it says nothing about which quantum theory is right.

## Where it stops

- **Entangled starts.** The trade-off in claims 3 to 3c is proved only when A and B start unentangled, and it's false otherwise. The position-only memoryless formula is the exception.
- **A field with no prior record, and linear evolution.** Claim 1 needs both.
- **"Never entangles" is an assumption, not a synonym for "classical".** Some classical-field theories are argued to entangle, including in [T05-01](../../wave-1/t05-01/README.md), 2510.19714 and 2612.39828. Our bounds say nothing about those.
- **Exact conservation is a strong demand.** It means the whole distribution of total momentum is fixed, not just its average. Looking the same everywhere isn't enough: the models in 2603.26075 do that and still leak.
- **The field must be truly classical**, with a momentum that is a plain number for each field state. A quantum field escapes.
- **Weak-field and non-relativistic.** Momentum is an ordinary sum here. In full general relativity it's subtler.
- **Traps and apparatus count.** In a real experiment, whatever holds the masses exchanges momentum too, and has to be included or subtracted.
- **Infinite-dimensional details.** Claims 3 to 3c assume finite spreads and smooth derivatives.

## Earlier work

Searched on 26 December 2026: web and arXiv, for momentum conservation with classical gravity, centre-of-mass diffusion, conservation laws as a test of non-classicality, Wigner-Araki-Yanase theorems, local operations with conserved charges, and memory in the Kafri-Taylor bound. All papers below were opened as PDFs.

| Paper | What it has | What we add |
| --- | --- | --- |
| [2501.13030](https://arxiv.org/abs/2501.13030)v3 (Angeli and others) | Theorem 5: total momentum must change if gravity is classical. Theorem 6: the centre of mass must spread by some amount above zero. "Classical" there means a record that collapses positions, and the authors say it "neither includes nor excludes LOCC" (local operations and classical communication) | No collapse assumed, a number, a classical carrier, many bodies |
| [2603.26075](https://arxiv.org/abs/2603.26075)v2 (Fabiano and others) | The general Markovian Newtonian model and its noise floor. It assumes symmetry, not conservation. Footnote 4 and eq. (25) cover quadratic noise in x₁ − x₂ | Any memory, exact conservation classified |
| [2605.26215](https://arxiv.org/abs/2605.26215)v1 (Li, Miki, Chen) | Eq. (11): how much Markovian noise is enough to be imitated by local operations | Used for our Markovian case |
| [2311.08971](https://arxiv.org/abs/2311.08971)v5 (Feng, Marletto, Vedral) | A classical field can't change a quantum body's momentum at all if the total is conserved | See below |
| [2205.00198](https://arxiv.org/abs/2205.00198)v4 (Di Pietra, Marletto) | One quantum probe and a classical system: a conserved quantity can't be driven from sharp to spread out | Distance-dependent forces, a trade-off, several bodies |
| [2506.15291](https://arxiv.org/abs/2506.15291)v5 (Hotta, Murk, Terno) | A symmetric classical-quantum toy model that loses angular momentum | A general bound |
| [1311.4558](https://arxiv.org/abs/1311.4558)v1 (Kafri, Taylor) | The original noise bound, for a memoryless force carrier | Claim 3c |
| [2611.17642](https://arxiv.org/abs/2611.17642)v1 (Miki and others) | Eq. (60) and Appendix A: `S_A S_B - \|S_AB\|² >= 4ħ²K²`, a relation between one-sided noise spectra, for linear monitoring-and-feedback models with independent local ancillas. So part of claim 3c is there already | Models that aren't linear, finite times, the total-momentum version |
| [2611.31247](https://arxiv.org/abs/2611.31247)v1 (Miki and others) | A causal Schrödinger-Newton theory in which a corrector field restores energy-momentum conservation | It conserves expected values, not whole distributions, and isn't linear, so claim 1 doesn't cover it and it doesn't contradict claim 1 |

**On 2311.08971.** Our result is weaker than its Theorem 1, and the two assume different things. Its Figure 1 splits each step into separate local moves followed by control from the classical side, and its proof requires each part to conserve momentum by itself. If the field can lose momentum in the same event that gives A a kick, momentum does pass across, and the total is exactly conserved. That push is the same at every distance, so it still isn't Newton's. We'd change our mind if there were a reason why nature must conserve momentum at each half-step.

We found no earlier example of claims 1 or 2, or of claims 3 to 3c for general product channels over a finite time. For linear models, part of 3c is in 2611.17642. The method is standard, and Wigner-Araki-Yanase theorems are close relatives of claim 1, so a specialist may know one.

## How to check it

```
python scripts/verify.py    # a few seconds, needs numpy
python scripts/attack.py    # about two minutes, needs numpy and scipy
```

- `verify.py` reproduces two published results, runs the kill tests with planted passes and failures, and prints the numbers above.
- `attack.py` shares no code with it. An optimiser tries to break claim 3b with local circuits. It got to 0.999 of the limit and never past it, while a quantum exchange broke it easily.

**Both scripts test the trade-off only on masses that start unentangled.** That's why they missed the fault the referee found. The referee's [attack.py](referee/attack.py) and [attack2.py](referee/attack2.py) contain the entangled examples that break it.

These are numerical checks. The claims rest on the proofs.

## Files

- [PROOF.md](PROOF.md): exact statements and proofs
- [REFEREE.md](REFEREE.md) and `referee/`: the referee's report, on the version before these fixes, and its code
- [LOG.md](LOG.md): what was done, in order
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work
- [proposals.jsonl](proposals.jsonl): a follow-on idea
