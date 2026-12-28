# Does truncation error dominate the finite test?

28 December 2026 · D134 · [Analytical bound](FINITE134.md) · [Code](simulate134.cpp) · [Replay](replay134.py)

**NUMERICAL.** No denominator was established. We used the two endpoints of the weak family at unit density, with no read noise and frequency $2^{28}$. This stress test of the signed expectation lies outside the logarithmic regime. It cannot certify duration. The analytical error below $1.4\times10^{-9}$ applies only to truncation in expectation. The random scatter was much larger.

Each entry below is a mean with its empirical standard error in parentheses, both in units of $10^{-6}$. The two rows are the exact linear forms of CERT115 applied to the paired cosine losses, with the offset parameter $t$ rounded to 0.7947471752546816. We used independent pairs within each run. The second batch used fresh seeds after a discrepancy of 2.49 combined standard errors for the power-37 second row. Both batches are reported.

| Pairs per run | Power | Method | $L_0$ | $L_2$ |
|---:|---:|---|---:|---:|
| 262144 | 37 | Direct | 17 (47) | 2 (23) |
| 262144 | 37 | Weighted | −142 (142) | 778 (310) |
| 262144 | 50 | Direct | −14 (44) | −24 (18) |
| 262144 | 50 | Weighted | −159 (81) | 226 (159) |
| 1048576 | 37 | Direct | −43 (26) | −7 (12) |
| 1048576 | 37 | Weighted | −125 (73) | 100 (141) |
| 1048576 | 50 | Direct | 9 (22) | 4 (10) |
| 1048576 | 50 | Weighted | −64 (43) | 198 (82) |

The initial discrepancy did not persist at that size for power 37. Power 50 showed about 2.33 combined standard errors in the second row of the repeat. The weighted calculation was noisier on these runs. We have no simultaneous confidence statement or bound on machine error. Taking a ratio of these means could give a very misleading duration.

## How to repeat it

Run `python explorations/detector-threshold/replay134.py` with assertions enabled and a C++17 compiler. The columns after sample count give mean and standard error for the first setting, then for each signed row. The Python code also checks four nonzero readings per run using [an independent solver](paired_reading.py). Repeated values across poses can occur. The checks cover supplied point configurations, not the random sampler. The [separate review](REFCOST134.md) refers to the initial batch. A repeat was subsequently added to the driver.

Both methods sample the two unit cubes separately. The surrounding proposal region is $-1/2<t_{lab}<9/2$, $|x-t_{lab}|<1$, $|y|,|z|<5/2$, volume 250. Delete proposals inside either cube. A point outside the cubes can affect a reading only if it lies between sampled endpoints by transitivity, including when it only affects a count. The two runs use independent seeds but share the count solver from [finite_sample.cpp](finite_sample.cpp).

* Direct thinning uses proposal rate two and common uniforms across settings. The retention probability in each setting is $(1+g_i)/2$.
* The weighted run uses one homogeneous configuration per copy for all poses. For **every** pulse-region point, including those outside the sampled diamonds, update the coefficients of the likelihood by multiplying by $1+v g_i$, retaining degrees through 20. Take the even terms independently in both copies, without averaging the displacement signs. Multiply the resulting weights by $1-\cos(w(S-S'))$. This gives the same signed expectation as using minus cosine, since each truncated weight has mean one. The second-moment recipe in FINITE134 uses minus cosine, not this implementation.

Shared random numbers here compare simulation methods. Each standard error uses the contrast on a whole pair so it includes correlations across settings. This gives no saving for independently acquired real readings. The open question is whether conditioning the calculation on reachable diamonds reduces score variance enough to establish strict margins.
