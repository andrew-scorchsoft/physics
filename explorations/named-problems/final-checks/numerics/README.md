# Second checks of the main numbers

| Files | What they check | Result |
| --- | --- | --- |
| `fixed_interval.cpp`, `.out`; `theory2d.py`, `.out` | Theorem 1 of the paper: two 2D fields with the same average. Simulation against exact formulas at τ = 6, 12, 24, 40 and 60 | All ten numbers agree within their errors |
| `rate_constant.py`, `.out` | The constants 1.259 and 1.040 in the √ε bound, by a power series | 1.2511 and 1.0367 when the integral stops at τ = 7. The rest of the integral accounts for the gap |
| `well.cpp`, `well.out`; `well_rate.py`, `.out` | Noise in a well that binds: our own code, and a leading-order estimate | Rate × ρ is 0.025, 0.024, 0.032 and 0.033 at ρ = 1, 2, 4 and 8. The estimate is 0.029 |
| `figure.py` | Makes the paper's figure: `python3 figure.py OUT.pdf`, run in this folder | About 40 seconds |

**A bug we made and fixed.** The first version of `well.cpp` counted one element twice, and gave less than the average field alone. That's impossible, which is how we spotted it.

**Not rerun here:** the older scripts `lemma.py`, `box2d.py`, `box4d.py` and `cover2d`, and the older 4D field runs.
