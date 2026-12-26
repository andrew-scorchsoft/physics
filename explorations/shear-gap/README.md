# What two shear readings leave hidden

26 December 2026 · D06 and T19-104 · AI-assisted research for review

Imagine knowing a planar black hole's mass, charge and the law governing
its matter. Measure the least work needed to shear its boundary at two
specified pulse durations. Can the horizon area still be ambiguous?

**Yes, under the homogeneous scalar stability test.** We construct two
solutions in one theory with the same inputs and both readings exact.
Their areas differ by more than 10.48 percentage points of the same
reference. One additional work setting distinguishes this particular pair.

| Quantity | Larger horizon | Smaller horizon |
| --- | ---: | ---: |
| Mass scale and electric flux | 1 and 1 | 1 and 1 |
| Scalar source | 0 | 0 |
| Half-duration at work setting X = 0.30 | ≈ 0.72494726 | ≈ 0.72494726 |
| Half-duration at work setting X = 0.93 | ≈ 1.52224776 | ≈ 1.52224776 |
| Half-duration at X = 0.70 | 1.0978 to 1.0979 | 1.1098 to 1.1099 |
| Area as a fraction of the neutral reference | above 0.747664 | 0.642822 to 0.642823 |

The first two durations are rounded displays of the exact Figure 53
integrals. The third setting is a mathematical check on the example.
No laboratory or astronomical data enter this work.

## Three results

1. **[The largest allowed area](UPPER.md).** For the Figure 53 mock
   data the supremum lies between **74.7664% and 75.09%**. The earlier
   bracket in [G06B](../../papers/gravity/gravity-06/shear.tex) was
   approximately 73.45% to 75.40%. This reduces its width by about 83%.
   We still lack the exact optimum. The ratio of the electrical to the
   thermal contribution to enthalpy also exceeds 0.1014. The comparison
   tracks how much of the final charge contribution is missing near the
   boundary. That deficit affects both the early measurement and the
   stability inequality.
2. **[Why the bottom of that bracket is achievable](LOWER.md).** A thin
   layer of scalar field changes the radial geometry quickly. Rounding
   the layer keeps the scalar energy nonnegative. Strict signs on a
   rectangle of parameters show that we can still match both readings
   exactly. The lower end of the bracket limits the *supremum*. Individual
   solutions can have considerably smaller areas.
3. **[Two solutions of one theory](PAIRS.md).** Opposite signs of one
   scalar let the solutions explore different parts of the same functions
   of the field. Matching the functions and their derivatives at zero
   matters. A separate construction hides a change beyond any prescribed
   finite depth while keeping even the chemical potential fixed. In this
   second result the difference can be arbitrarily small and the theory
   can depend on the depth. No single theory has been shown here to defeat
   every finite observation time.

## What to check

Use two-derivative Einstein gravity in planar AdS₄, neutral canonical
scalars, positive Maxwell coupling and a nonextremal horizon. The comparison
takes the calibration and inequality (2) of G06B as inputs. The examples
use one scalar, zero source and at least twice continuously differentiable
couplings. The [underlying operator](../../papers/gravity/gravity-05/)
includes the metric response. All claims about stability concern the
homogeneous fixed-flux scalar form. Full dynamical and thermodynamic
stability, or a microscopic realisation, would need further work.

Run from this folder with assertions enabled.

```sh
python lower.py
python check_upper.py
python crosscheck.py
python finite.py
```

The first two checks use Python integers and the standard library.
The last two need NumPy and SciPy (including cumulative_simpson).
The checks cover different failure modes.

- **lower.py** bounds both limiting fits, the third setting, the horizon
  positions and the sign after the scalar layer. The smallest signed
  corner residual exceeds 2.5 × 10⁻⁹. The smoothing and existence arguments
  are on paper.
- **check_upper.py** checks 122 rational witnesses covering all charge
  deficits. The rows in [candidates.csv](candidates.csv) need no trusted
  optimiser. The script rejects a row if either time margin is too small.
- **crosscheck.py** independently integrates the two comparisons and
  inverts the depth integrals in the radius coordinate for both pairs of
  parameter faces. It reproduces the signs without using the power series.
- **finite.py** tests a separate, finite-width instance of LOWER. Its
  area ratio is about 0.74764635. Two integration methods agree on both
  times within 10⁻¹¹. A Riccati calculation and three grids of linear
  finite elements check the shell. This floating-point example is not the
  exact pair in the table.

Separate AI agents reviewed the upper comparison, lower construction,
gluing argument and third measurement. Another agent independently found
the opposite-sign, late-change mechanism. No outside specialist has
checked this work. No proof assistant verifies the analytic steps.

**A detail in the earlier G06B example.** Its reported positive value of
the auxiliary function at the horizon is a finite-cutoff value. In
[stable.py](../../papers/gravity/gravity-06/stable.py) the last point is
at 1 minus exp(−20). With a simple zero of the kinetic coefficient and a
bounded derivative of A, a strictly positive limiting value would give
a nonintegrable negative Riccati derivative. This observation alone does
not establish an instability. Our construction ends the Riccati test
at an interior shell edge and checks the remaining region by a sign.
The earlier paper is unchanged.

## Related work and scope of the search

- [M. Mohsenvand, Gravitational Camera: A Thought Experiment, v2](https://arxiv.org/html/2612.01537v2),
  §XVIII, equation (143) and Figure 53, gives a sharp 77.56% ceiling
  for a wider geometric problem. Sections XXII–XXIII consider late
  changes, fixed matter laws and an instability in a specified neutral
  class. Section XXV asks about the charged case. The geometric result
  stands. We add the charged scalar-form comparison and exact examples
  above, with a different quantifier on the theory in the finite-depth result.
- [Z.-Y. Fan and H. Lü, Charged black holes with scalar hair](https://inspirehep.net/files/0ff64b69d8121bd9fe67ea7f1feb23dc),
  §§1 and 6, already discuss nonuniqueness at equal mass and charge.
  The extra requirements here are the calibrated finite shear data and
  the scalar stability condition.

On 26 December 2026 we searched arXiv, indexed GitHub pages and the web
for the title, 2612.01537, charged stable planar branes, equal mass and
charge, scalar hair, minimum work, finite shear records and horizon area.
We found no earlier example satisfying this combination in that search.
This does not establish priority.
