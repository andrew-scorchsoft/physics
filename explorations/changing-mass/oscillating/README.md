# A mass that goes up and down for ever breaks the frozen rule

*29 December 2026. NUMERICAL. Two programs by two AI agents agree. The [cold reader of Gravity 13](../../../papers/gravity/gravity-13/reviews/referee-11.md) found both results, and this folder checks them with separate code. No specialist has checked it.*

**So "quiet for a mass that changes in time" is FALSE in general.** It's proved for a fixed number of switches and for a one-way drift. What counts is how much the mass changes in total along a chain of points, and a mass that oscillates for ever has no limit on that.

Mean square of the [frozen rule](../check-repairs/THEOREMS.md) for a unit source in two dimensions, one point per unit volume, with the mass squared between 1 and 2 ([osc.cpp](osc.cpp), [osc.txt](osc.txt)):

| | τ = 8 | 16 | 24 | 32 | 48 |
| --- | --- | --- | --- | --- | --- |
| One switch, half way | 0.10 | 0.091 | 0.087 | 0.088 | 0.084 |
| Drift from 1 to 2 | 0.062 | 0.058 | 0.061 | 0.072 | 0.12 |
| Wall standing still | 0.14 | 0.46 | 1.4 | 4.4 | 39 ± 5 |
| **Switching every 6 units of time** | 0.13 | 0.53 | 3.0 | 115 ± 4 | **4,800 ± 440** |

- **It isn't the true wave growing.** That's 0.05 at τ = 48 ([true_wave.py](true_wave.py)). The averages agree with it within errors, as the theorem says.
- **It isn't only rare webs.** The median size reaches 36 at τ = 48.
- **More points slow it down but don't stop it.** At density 4 and τ = 36 the mean square is 0.49 ± 0.07, against 0.008 for one switch.

## The de Sitter kernel isn't exact for ever, or quiet

The [expanding report](../expanding/REPORT.md) called its counting kernel, told the expansion rate H, "exact and quiet". Both are FALSE as written ([desitter.py](desitter.py), [desitter.txt](desitter.txt)).

- **Its average is right only while Hτ is below about 7.67.** The true wave, as a function of the mean count v, has a branch point at v = 2πi/ε, with ε = H²/2ρ. So the sum over counts converges only for v < 2π/ε. At 0.3 and 0.6 of that limit it matches the true wave. At 1.2 it blows up.
- **Its mean square is infinite at every τ.** The kernel grows like n!(ε/2π)ⁿ/n, too fast for a Poisson count to tame.
- **It's the only one.** A counting kernel with the right average on any range of v is fixed by its Taylor series.

With many points per Hubble volume, the growth starts at counts that a simulation never meets. So the runs in that report looked right and quiet, and a cut-off version would be useful. It just isn't an exact cure.
