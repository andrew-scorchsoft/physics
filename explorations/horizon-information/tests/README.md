# What gets out, and what could an observer measure?

28 December 2026 · [Original thought experiments](../ORIGINS.md) · [Plain-language background](../observers/START-HERE.md) · [D81–86](../follow-up/README.md) · [Handover](LOG.md)

## A wave can make itself harder to absorb

**[Gravity 34 · When self-gravity reduces absorption](short-pulses.pdf)**

Imagine sending a wave towards a black hole in two computer experiments. In one the wave moves through a fixed gravitational field. In the other the wave's own energy also changes that field. It sounds reasonable that the stronger pull should always help the hole swallow the wave. In the spherical model here that rule fails.

A short wave can have a positive part and a negative part. Its energy stays positive overall. We arrange the two parts so that their leading reflected signals cancel in the fixed calculation. In the second experiment more mass has accumulated by the time the later part arrives, so the two parts no longer cancel. We can also tune the pulse to make the cancellation work the other way round. Even comparing two positive strengths of the same shape, either ordering of the absorbed fractions is possible.

Both calculations give almost complete absorption. At duration 0.01 and incoming energy 0.1 in the paper's units, two numerical methods give about 171 times as much energy remaining outside with self-gravity eight time units after switch-off. The larger residual is only about $10^{-16}$ energy units. We integrate it directly. Subtracting nearly equal masses could erase it altogether. These finite readings do not establish the infinite-time result.

**What the proof adds.** In initial-radius units the escaping energy divided by duration cubed tends to $\kappa B^2/H^5$. Here $B$ is a known integral of the incoming wave weighted by the mass already present, $H$ the limiting switch-off radius and $\kappa$ one number determined by a linear wave problem. Cancelling $B$ leaves at most order duration to the fifth power. Kehrberger already gives the two moments. Our comparison needs control down to the marginal sphere and at arbitrarily late times. It refutes [a conjecture in the independent review](../independent-review/editorial/SENIOR.md). The long-pulse optimum in [Gravity 29](../follow-up/absorption/fixed-energy-absorption.pdf) and its [supplement](../observers/final-absorption.pdf) compares different waveforms and stands.

* [Proof of reversal](short.md), [coefficient](limit.md) and [escaping energy](flux.md).
* [Independent comparison](blindshort.txt), [virial calculation](coefficient.md), [alternative decay argument](scatter.md) and [numerical table](char.md). The alternatives are working calculations. The PDF uses a weighted transport estimate.
* [Search](p92.md), [initial referee and prior work](refshort.md), [coefficient review](refconstant.md) and [final PDF review](coldreader.md).

## How many events reveal whether light is trapped?

**[Gravity 31 supplement · How many events resolve a light front?](sample-size.pdf)**

Imagine two spherical flashes, one aimed in each direction. If both shrink, light is trapped there. A record of one flash alone can miss the difference. [Gravity 31](../observers/second-expansion.pdf) uses a random set of events nearby. We know which events could have influenced which others, and which side of a chosen surface each lies on. We count small patterns of cause and effect to infer how the second flash changes area.

How hard is it to tell a slow shrinkage from a slow expansion? For a spherical class with three uniformly bounded derivatives, halving the smallest rate we want to distinguish costs a factor of **16 in the leading power** of the required number of events at fixed small error. This is a worst-case scaling law. There is no universal starting count. We prove a lower bound even if locations are given and match the rate using only order and marks.

There is a second cost if we must ask which side each event is on. In one example with exact answers on demand, recovering all labels costs order $\sqrt N$ questions on average for $N$ expected events. Stop at the observation slice and this rises to order $N^{3/4}$. Later events can settle earlier labels by causality. Here the algorithm must work for every labelling consistent with causal order. A single sign might require fewer questions. Randomly losing labels without being able to ask for them remains a separate, unsolved problem.

* [Precision proof and references](lower.md), [initial search](p108.md), [independent coefficient calculation](refminimax.md), [estimator review](reviewupper.md) and [PDF review](coldsample.md).
* [Two-sided observation](adapt.md), [past-only proof](refadapt.md) and [independent check with closer prior work](adaptfinal.md).

## Reproduction and limits

Run the following from this directory. The pulse checks need NumPy and SciPy. Both use Chebyshev methods and DOP853 with different variables and grids. The label checks use only the Python standard library. The PDF builder uses Pandoc 3 and Tectonic.

    OPENBLAS_NUM_THREADS=1 python pulse.py
    OPENBLAS_NUM_THREADS=1 python d92char.py
    python multiscale.py
    python ../observers/estimate.py
    python typeset.py

These are AI-assisted proofs and checks, without external specialist review. We found no earlier example of the specific comparisons and rates in the sources checked. Search coverage is incomplete. No direct observational prediction follows. The pulse model uses spherical massless scalar radiation and the sampling experiment assumes a Poisson process and geometric labels. Neither derives gravity from information or makes a cosmological beginning equivalent to a black hole.

## What to test next

[D135](../../../DIRECTIONS.md#d135) asks whether the extra reflection is appreciable at finite duration. [D136](../../../DIRECTIONS.md#d136) asks how many missing labels we can tolerate if the order itself survives.
