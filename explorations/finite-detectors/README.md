# Can a finite detector recover a wave on one random spacetime?

D43 and D44 · 27 December 2026 · AI-assisted working proofs, no outside specialist review

Hold a source and a detector still. Send the same smooth pulse, and make the underlying spacetime points increasingly dense. Does the measured signal approach ordinary wave propagation?

**Two mechanisms give different answers.** In flat 3+1 dimensional spacetime the direct massless link rule gives the continuum reading in mean square. For a class of rules that repeatedly update the field from earlier points, the very same apparatus gives a signed sum that escapes every fixed power of the density in probability. A large point reading alone would leave open the possibility of cancellation in the sum.

The recursive result assumes the same nonzero, real, exponentially count-decaying coefficients at every density. This includes fixed finite layers. Many physically interesting prescriptions change the weights as the density increases. The [D49 calculation](../smearing-limit) now gives examples of both recovery and failure with changing weights. None of this predicts an observable astronomical signal, excludes causal-set theory or establishes a full theory of matter.

## Where to start

| Question | Working proof | Dependence |
| --- | --- | --- |
| What happens when only density increases? | [Fixed smooth apparatus](FIXED.md) | G13 v4 point estimate for the recursive case. Independent second-moment argument for direct links. |
| Can the distance grow at any rate too? | [Uniform bound](UNIFORM.md) | Same two cubes with centre separation at least four widths along a null ray. |
| How many direct links arrive? | [Threshold and probability law](DIRECT.md) | Two volumes, one Poisson process, full intervening diamonds. |
| What if only distance increases? | [General bounded windows](RECURSIVE.md) | Fixed delay and density. Includes the probability of no connection. |
| What does a stronger point estimate buy? | [Exponential scale](EXPONENTIAL.md) and [random rate](RATE.md) | Separate, conditional extensions using pinned G13 v5 and v6 work. |

For the fixed experiment the key is a possible detour via a point off the line of sight. Rank the sampled emitters and receivers in the two different directions of this detour. With high probability one pair alone can respond to changes near the bend. The sum includes all other pairs but they cannot cancel that particular sensitivity. The proof then needs the point bound, a check that a chain cannot bypass the bend through an interval count, and an estimate on sums of independent bits.

For unit windows separated by $(R,R e_1)$ let $\rho$ be the density, using the window side as the unit. Along $\rho=R^{2/3}$ the direct link count tends to a Poisson variable with mean $\sqrt6/3$. In that limit approximately 55.8% of samples have a link. Above the transition, when $\rho^{3/2}/R$ tends to infinity, the distance-scaled direct signal approaches its nonzero continuum value. We do not claim that the recursive means are identical to that value.

## Checks and failure modes

Run from the repository root with assertions enabled.

```sh
python explorations/finite-detectors/check_bend.py
python explorations/finite-detectors/check_direct.py
```

* The first script checks 32 finite switch configurations exactly. Both removing the cutoff and letting a second emitter see the same mark break the predicted identity. In these controls the artificial geometry tests the algebra alone.
* The second script needs NumPy. It checks the constants and compares two changes of variable in the mean integral. It does not simulate the limiting law.
* Separate AI readers checked the rank conditioning, tilt, growing boost, endpoint integration, two exposures, conditional rate transfer and the forced-link coupling. An independent derivation used several bends and tilted projections. The final uniform proof uses a single bend. A review corrected the union bound for empty strips and clarified the allowed normalisations. There is no machine-checked proof.
* Read [prior work on the detector](PRIOR.md) and [the continuum-limit search](CONTINUUM-PRIOR.md). The question of averaging, the qualitative loss of direct signals and the single-observer shell coefficient are older.

## What remains open

[D49](../smearing-limit) takes up the changing smearing question. For the six-layer example in unit window coordinates, the mean-square error diverges at $h=\ell^{3/4}$. [D51](../typical-smearing) shows that a typical reading there also fails. The leading transition constant remains [open](../../DIRECTIONS.md#d52). We have no useful numerical onset scale for the recursive result.
