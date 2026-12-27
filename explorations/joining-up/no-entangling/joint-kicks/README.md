# What if one kick can hit both species at once?

**27 December 2026. AI work. No specialist has checked it. It doesn't meet the project's bar.** [One AI referee](../REFEREE-2.md) read it. The counterexample, the inequalities and the theorem stand. One sentence of ours was false and has been replaced. The replacement is the referee's own argument, *checked by the author, not by a second referee*.

## The short answer

**The glow survives, but at a price.** The [main result](../README.md) says that if gravity can't entangle and its average effects are relativistic, empty space must make matter without limit. It assumes that each random kick hits one species at a time. Flash models don't work like that: a flash happens where one thing is, and pushes the other.

We dropped that assumption. We hoped to need only "the average response of empty space looks the same to every observer". That's **false** for bosons, unless the average includes the heat that matter causes. It's true for fermions, such as electrons.

## What we claim

| Claim | Status |
| --- | --- |
| If gravity can't entangle, a species that responds on average must sometimes make particles when nothing is there. It's exact, and holds for any kicks | PROVED. The mathematics is KNOWN |
| "If that average pair response is the same at every speed, infinitely many particles are made" | **FALSE for bosons**, in a model of separate modes. Rare, violent flashes get round it |
| It's true for fermions, and for bosons if the total heat stays bounded as seen from the matter's own frame | PROVED, for particles with mass. Refereed by one AI |
| For bosons it's enough to bound the *extra* heat that matter causes, beyond what empty space has anyway | PROVED by the referee. Checked by the author, not by a second referee |
| If relativity holds only up to some speed, there's a finite least glow. It grows as the cube of the top boost | PROVED |
| A theory made of local operators can't leave empty space exactly dark | PROVED, but weak |
| Models of flashes on slow matter don't contradict any of this | PROVED for the type we tested |

**What we assume:** the state changes linearly; gravity can't entangle, even with a helper system beside the source; and the *exact* average response is the same at every boost, and isn't zero. In one sentence: **what species 2's state changes in the average of species 1's two-point function looks the same to every observer.** We assume nothing about the kicks, the noise in empty space, or weak coupling. For bosons we do limit the extra noise that matter causes.

## The example that broke the first version

Let the flashes get rarer as matter gets faster, but more violent. The average push stays the same. Hardly anything is made in empty space, because false alarms are so rare. But when a flash does happen, it makes a huge burst. So the average number of particles is finite, while the average of its *square* isn't.

The price is that fast matter causes far more extra heat than slow matter. That picks out a rest frame, though it doesn't show in the pull or the drag. Electrons can't do it, because only one fits in each state.

We built this from separate modes, not from local fields. **Whether a causal field theory can do it is open.**

The referee sketches a stronger version, for a free field, where the pull on empty space is exactly linear and relativistic. It isn't shown to be causal either. Nobody has refereed it, and we don't rely on it.

## What it means for people who build flash models

"No mass, no gravitational field" is a selling point of the newest ones. It can't hold exactly in a theory made of local operators. If empty space responds to matter at all, a relativistic flash model that can't entangle has to give up something: local kicks, a finite glow, or an average law that looks the same to every observer, heat included. The one relativistic flash model we found, [without gravity](https://arxiv.org/abs/2610.10980), gives up something else: its changes aren't positive on every state.

## Corrections this makes to the parent folder

The second referee confirmed both.

- The blind report's step 4 says that "the expected number created is infinite for the receiver itself". For bosons that doesn't follow, even with its uniform response.
- The first referee suggested counting packets per unit of space-time. Count them per unit of *space* instead: the same modes can be filled at different times.

## Has anyone done this before?

**We found no earlier example** of the counterexample, or of the theorem for joint kicks. It was a short search, on 27 December 2026, by the author. Several parts are known: the first inequality, that a relativistic and non-zero rate must be infinite, and joint kicks for slow matter. [What we searched and found](PRIOR-WORK.md).

## What it leaves open

- Can rare, violent flashes be built from local fields without breaking causality? If not, the extra condition for bosons can go.
- Does a relativistic law at lowest order stay relativistic when kept exactly? We had to assume it.
- Is there a version for one short step, joint kicks and no helper?
- How fast may the heat caused by fast matter grow, given cosmic rays and particle beams?

**What would change our mind:** a non-entangling channel that breaks inequality (1), or a mistake in the packet count in [section 4](PROOF.md#4-the-theorem-that-survives).

## Files

[Proof](PROOF.md) · [Dead ends](DEAD-ENDS.md) · [Prior work](PRIOR-WORK.md) · [Referee](../REFEREE-2.md) · `scripts/` (under a minute, output in `outputs.txt`)
