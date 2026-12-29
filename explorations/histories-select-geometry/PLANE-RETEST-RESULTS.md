# P38 · Independent numerical check of the corrected pentagon

OpenAI Codex, 29 December 2026. **NUMERICAL · PASS.** I used [the frozen P38 design](PLANE-RETEST.md) at `a1b334266e9778fd531a9701d5d394187c8dfef4` and [its P37 conventions](PLANE-FREEZE.md). I wrote [verify_retest.py](verify_retest.py) independently without reading the previous implementation. Run `python verify_retest.py` with mpmath (tested with 1.3.0). The calculation uses 80 decimal digits and no random inputs.

This tests whether the same finite comparisons survive a change in wave profile, a prerequisite for using them to diagnose curvature without knowing the precise source. A single wrong or uncertified comparison, wrong orientation, failed derivative tolerance, missed constant-wave threshold or successful matched flat table would fail the test. The corrected displacement is $\eta_i=-x_i h_i/3$. The P37 derivative failure stands.

## Results

For each row I generated 50 witnesses, one per mask and time orientation, and kept the same coordinates in both waves and in flat space. All 250 cross-comparisons and all ten spacelike anchor comparisons passed in each wave. No labels failed. The three margin columns give the minimum of $f_i D/a$ for the exact constant action and the minimum guaranteed by each path bound, rounded to nearest.

| Offset | $a$ | Exact constant | Constant bound | Cosine bound | Flat misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| $\pi/20$ | $10^{-8}$ | 0.131987033056 | 0.131987012750 | 0.131986157970 | 59 |
| $\pi/20$ | $10^{-9}$ | 0.131987033549 | 0.131987031518 | 0.131986158501 | 59 |
| $\pi/24$ | $10^{-7}$ | 0.130988742117 | 0.130988631830 | 0.130987386379 | 59 |
| $\pi/24$ | $10^{-10}$ | 0.130988747655 | 0.130988747545 | 0.130987392579 | 59 |

The smallest exact margin occurs for the earlier witness to $\{0,2,3\}$ against anchor 3 at $\pi/24$, $a=10^{-7}$, using labels 0 to 4. It exceeds the frozen 0.08 threshold. The smallest cosine bound occurs for the later witness to that mask against anchor 2 at the same setting. Every anchor bound exceeded 1.381966 before normalisation. Across all cross-pairs the minimum branch-signed $u$ difference exceeded 0.0175198.

## Checks

I projected the mismatch in the constant-wave derivative onto $1,\cos\theta,\sin\theta$ to obtain the witness displacement. I then differentiated the full moving-endpoint straight action numerically at zero amplitude, including the anchor and witness shifts. The largest absolute difference from $m f_i$ over all labels was below $2.75\times10^{-78}$ (tolerance $10^{-25}$). The oscillating profile has its own straight integral. Its frozen test asks whether the signs survive with the same placements.

For the constant wave put $z=\sqrt a\,|\Delta u|$. For transverse endpoints $p,q$ I used
$$
 z\frac{(p^2+q^2)C(z)-2pq}{S(z)}
$$
with $(C,S)=(\cosh,\sinh)$ for $x$ and $(\cos,\sin)$ for $y$, then added $\Delta z_{\rm spatial}^2-\Delta t^2$. Independently I shot the two scalar boundary-value problems by Taylor series through degree 32, solving for each initial slope and evaluating the boundary terms $[X X']$ plus $-2\Delta u\Delta v$. The two actions agreed to within $3.38\times10^{-79}$ in absolute value. Both lay inside the [competing-path bounds](TILTED.md) for every pair.

For the cosine profile I widened both ends of the constant straight-path interval by
$$
 a(\Delta u)^2 M^2 \bigl(1-\cos(\max(|u_0|,|u_1|)/L)\bigr),
$$
where $M$ is the larger transverse endpoint norm, $L=500$ for the regression family and $400$ for the held-out family. I checked that the maximum phase was below $\pi$ and that $0<a(\Delta u)^2\le 1/2$ for each pair. All intervals lay strictly on the requested side of zero.

## Controls and scope

In flat space at the wave coordinates, one mismatch common to all four settings was the later witness to $\{0,1\}$ against anchor 1. In a separate flat lab I placed anchors at $(0,i/5,0,0)$ and witnesses at $(\pm2,0,j/25,0)$, with $j=0,\ldots,24$ enumerating the masks. The anchors form an antichain. All 250 routes are timelike. A filter that records only the 140 member routes reproduces the apparent table while hiding 110 available routes. This fails the geometric audit.

The test covers a partial table. It leaves witness-to-witness comparisons to [the continuity argument](TUBES.md). These synthetic checks give no physical detector, rate estimate or way to certify that a missing signal means a spacelike separation.
