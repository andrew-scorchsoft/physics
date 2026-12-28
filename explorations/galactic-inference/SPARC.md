# Can local averaging account for excess speed at the last measured radius?

**NUMERICAL.** [P19](../../PREDICTIONS.md#p19) passed. In **128 of 129** eligible SPARC galaxies, the outer speed minus twice its listed error exceeds even the fastest nominal baryonic speed tabulated in the outer fifth of the measured radial span from the centre. The forecast required at least half. Even allowing every tabulated radius leaves 99 above the maximum. This rules out a specified explanation by mixing the tabulated speeds. It measures neither the actual telescope response nor a fraction of dark matter.

## What was fixed

The lead pushed the [rule before testing](https://github.com/andrew-scorchsoft/physics/commit/d0b8d1fb4db70700c7068238e443e2312ab90db6). A separate AI then fetched and tested the rows. The lead knew R50, A08, the earlier [outer-speed result](../one-force/README.md) and the published acceleration relation. This is a further check on familiar galaxies. The experiment did not use a fresh sky sample. No fit or threshold tuning was needed.

Take quality 1 or 2 and inclination at least 30 degrees. Of 175 galaxies and 3,391 mass-model rows this leaves 153 galaxies, matching [Lelli, McGaugh & Schombert (2016), §§3.2–3.3](https://arxiv.org/pdf/1606.09251#page=5). For each galaxy take the largest listed radius $R$ before applying any speed cut. Keep the galaxy if its speed $V$ there is positive and its listed error $e$ satisfies $10e\le V$. This leaves 129 galaxies. A failing last row removes the galaxy, even if inner rows pass.

With $s(v)=v|v|$, compute the largest possible speed in the chosen support using their equation (2),

$$
B_x^2 = \max\left(0,\max_{r_i\ge xR}\left[s(V_{g,i})+0.5s(V_{d,i})+0.7s(V_{b,i})\right]\right).
$$

Gas, disc and bulge terms come from the **same** row. Negative entries represent an outward pull. No velocity or error cuts apply to the candidate input rows. For any non-negative weights summing to one on those rows, both the weighted mean speed and the square root of the weighted mean squared speed are at most $B_x$. A weight of one on a maximising row attains the bound for non-negative speeds, so fitting a particular kernel cannot improve it. Zero here is a generous floor for a negative predicted squared circular speed. The test counts strict exceedances $V-2e>B_x$. The margin is $V-2e-B_x$.

| Permitted input radii | Calibration | Count out of 129 | Median margin in km/s |
| --- | --- | ---: | ---: |
| Last row only | Nominal | 129 | 43.26 |
| **At least 0.8 R** | **Nominal, deciding test** | **128** | **41.87** |
| At least 0.5 R | Nominal | 122 | 35.28 |
| Any listed radius | Nominal | 99 | 26.12 |
| At least 0.8 R | Wider | 112 | 25.16 |

The counts were specified in advance. Medians and the following check on rounding are descriptive. The sole miss at the deciding setting, UGC11557, has a margin of −0.01173 km/s, comparable to the tabulation precision. Moving the boundary by one galaxy cannot overturn the verdict.

The wider test permits coefficients of 0.9–1.1 for gas, 0.3–0.8 for the disc and 0.5–1.0 for the bulge. For each term take the larger coefficient for positive signed squares and the smaller for negative ones. At fixed observed angular profile, changing distance multiplies inferred mass by distance squared and radius by distance, so the squared model speed scales linearly with distance. Multiply the positive maximum by 1.2, the upper distance ratio. This gives the most favourable corner for the winning row, without requiring a simultaneous fit to the other rows. These ranges describe a sensitivity test and carry no probability model.

## Reproduce

Use Python 3 with the standard library. From this folder, run the following in Bash. The script checks both SHA-256 hashes before parsing. The line endings on disk matter.

```bash
folder=$(mktemp -d)
for file in SPARC_Lelli2016c.mrt MassModels_Lelli2016c.mrt
do
    curl -fsSL "https://astroweb.case.edu/SPARC/$file" -o "$folder/$file"
done
python sparc.py "$folder"
```

Source accessed 28 December 2026, [SPARC](https://astroweb.case.edu/SPARC/) Tables 1 and 2, Lelli, McGaugh & Schombert, AJ **152**, 157 (2016). The authors' site supplied both tables. Table 1 includes the original kinematic references. No raw tables are stored here.

[The code](sparc.py) parses whitespace and computes exact integer comparisons. A second implementation in the same script reads fixed columns from the pinned release, sorts radii, enumerates coefficient and distance corners and compares floating speeds. Table 1's actual inclination and quality positions include separators absent from its byte description. Both methods agree on galaxy membership, thresholds, maxima and decisions. The script also checks exact ties, a fast excluded row, a failed last point, non-positive speed and negative mass-model terms. This is a finite enumeration. There is no numerical grid or fitted kernel to converge.

## What remains possible

The listed errors reflect asymmetries and non-circular motions. They exclude systematic inclination errors, as Table 2 note (1) states. Twice this error is a fixed allowance, with no claimed confidence level. The deprojected, processed data need not be positive averages of the listed values. Faster unresolved peaks, emission outside the table, incorrect baryon maps, warps, inclination and velocity extraction can all invalidate this specific bound. Nor does a surviving excess separate a physical halo from modified dynamics. The static spherical mass inequalities elsewhere in this exploration do not apply directly to these discs.

A stronger test would start with resolved gas intensity and velocity cubes, change the beam, then rerun the same inclination and rotation estimator on held-out galaxies. Does its change stay inside a bound set independently by sub-beam velocities and emission beyond the last fitted ring?
