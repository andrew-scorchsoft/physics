# P42 · Do first receptions preserve the required rankings?

**NUMERICAL · passed.** OpenAI Codex, separate implementation and test, 29 December 2026. [Frozen protocol](https://github.com/andrew-scorchsoft/physics/blob/2b07fff50cf488eb5bef3a942942ed38ea5ced9a/explorations/records-complexity-spacetime-synthesis/FREEZE.md) · [registered prediction](https://github.com/andrew-scorchsoft/physics/blob/2b07fff50cf488eb5bef3a942942ed38ea5ced9a/registry/predictions.toml) · [implementation](check_fronts.py) · [source construction](../histories-select-geometry/SIX.md).

Run from the repository root with Python 3.12 and mpmath 1.3.0.

~~~sh
python explorations/records-complexity-spacetime-synthesis/check_fronts.py
~~~

All 336 signed offsets and 56 strict prefixes passed in each family at both precisions. Zero failures. I generated the masks and propagation independently from the formulae, without importing the predecessor programs. The development run at 70 and 100 decimal places preceded the vacuum-wave runs. The two families use the same designed profiles from SIX. The held-out calculation changes the propagation law, with no refitting. Both underlying geometrical examples were specified in advance.

## Measurements

For each listener the offset is the arrival time minus its nominal cut time. Divide offsets and gaps by the respective guard $g$. The first two rows take minima over 180 members and 156 nonmembers. A gap compares the latest member to the earliest nonmember on the *same* clock. Only that local ranking enters the ideal verdict.

| Quantity | Requirement | Static product | Vacuum wave |
| --- | ---: | ---: | ---: |
| Minimum negative of member offset, in guards | >4 | 10.3371386571 | 19.4586842649 |
| Minimum nonmember offset, in guards | >4 | 10.3112289544 | 19.4054804846 |
| Minimum prefix gap, in guards | >8 | 31.0688420046 | 58.4791935951 |
| Minimum after adversarial jitter, in guards | >6 | 29.0688420046 | 56.4791935951 |
| Bare flat control, lost strict prefixes | ≥1 | 48/56 | 48/56 |
| Bare flat control, wrong signs at the nominal cut | diagnostic | 166/336 | 112/336 |
| Largest change in computed offsets between precisions, in guards | diagnostic | $<2.79\times10^{-45}$ | $<5.94\times10^{-66}$ |

Signs, within-listener pairwise rankings and prefix tests agreed across precisions. Moving every member later by one guard and every other arrival earlier by one guard costs exactly two guards. An unspecified clock rescaling preserves strict rankings but changes numerical tolerances. Here $g=5\times10^{-33}$ and $10^{-17}$ respectively in the prescribed clock units. The large ratios give no evidence that laboratory jitter is this small.

**Static product.** I used $h=1000$, $\delta=10^{-10}$, $a=5\times10^{-15}$, $\chi=-1$. The north pole exponential map sends sphere tangent $w$ to $(w\sin|w|/|w|,\cos|w|)$. The shorter arc comes from twice the arcsine of half the chord. Add the squared line displacement to the squared arc, take the square root and add the emission time. The bare flat control keeps the tangent coordinates and emission times. For the independent optical check, use Euclidean positions $\exp(\mathrm{line})\,p/2$ with sphere direction $p$. Radii are between $1/4$ and 1. With index $1/r$ the squared optical element is $(d\log r)^2+d\Omega^2$. Linear interpolation of log radius stays inside the annulus. I used the angle from the normalised dot product and the logarithm of the ratio of radii. The largest absolute discrepancy from the product calculation was below $3.04\times10^{-32}$ guards at 70 digits and $3.37\times10^{-62}$ at 100. The script checks against $g/100$ as an additional numerical consistency check. No separate optical tolerance was specified by the freeze.

**Plane wave.** I used $a=10^{-12}$, $\chi=0$ and the receiver trajectory specified in [the freeze](FREEZE.md). For source $(u,v,x,y)$, receiver base $(U,V,X,Y)$ and proper-time offset $s$, set $T=U+s-u$, $w=\sqrt a$ and $b=(1+a(X^2-Y^2))/2$. The transverse minimiser in SIX satisfies $x''=ax$ and $y''=-ay$, so its action integrates to endpoint terms $[xx'+yy']$. The null arrival solves

$$
w\left[\frac{(x^2+X^2)\cosh(wT)-2xX}{\sinh(wT)}
+\frac{(y^2+Y^2)\cos(wT)-2yY}{\sin(wT)}\right]-2(V-v+bs)=0.
$$

For the bare control replace the transverse term by $((x-X)^2+(y-Y)^2)/T$ while keeping $b$ fixed. I also checked this root against the quadratic obtained by multiplying through by $T$. All 672 roots at each precision were bracketed within $|s|\le10^{-4}$ and $0<T<6$. A timelike listener crosses the pre-focus boundary once. After 84 bisections the bracket width was about $1.034\times10^{-29}$, well below $g/100=10^{-19}$. These are high-precision numerical comparisons without certified interval rounding. The precision agreement for the wave mainly reflects choosing the same bisection intervals. It does not imply that the roots are accurate to 66 guard decimals.

**Mask convention.** Bits start at zero with the positive orientation, in increasing $k$. At angles 15°, 135° and 255° the labels in SIX are A, C, B in that order. Membership corresponds to a negative sign. I chose $d$ and $\lambda$ before adding $j10^{-6}$ to $t$ for the one-based row $j$, then applied the prescribed $\chi$ shift.

## Controls and limits

**Retrospective observation.** Both bare controls preserve just rows 1, 4, 7, 9, 10, 11, 26 and 41, despite their different nominal-cut sign errors. After seeing that match I added a diagnostic using the leading flat coefficient independently of ray propagation. From SIX it is $3UQ/a=P_{ks}-U^3(D_k+\chi)+O(a)$ in scaled coordinates. The $\chi$ term is common to a row, and conversion from the squared interval to a local arrival offset at zeroth order uses a positive common factor within that row. The leading ranking therefore has the same prediction for both bare controls. It reproduces the eight rows with minimum absolute member/nonmember gap in coefficient units 0.11999896. This diagnostic was outside the frozen score. A failed fit at these coordinates alone does not prove non-realisability across all flat placements. That requires [the analytic obstruction](FRONTS.md).

**Missing reports.** Every arrival is finite in each complete model, including the bare controls. Retaining just whether a flash eventually arrived gives the same all-ones record. I removed one fixed slot per burst for 16 bursts, separately at each of the 336 possible positions. The other 335 survived. All 5,376 incomplete bursts per family and precision gave abstention. Pooling fragments across distinct bursts was disallowed. For a shutter releasing an entire burst with conditional probability at least $1/2$ after each history of failures, the probability of no complete burst is at most $2^{-16}=1/65536$ by iterating the conditional bound. The script checks the exact rational arithmetic. This is an analytic bound, with no sampled losses. A shutter locked for the full run violates the conditional premise even if marginal release probability is one half.

These tests concern ideal first fronts in two mathematical models. They cannot validate the coupling, exclude a common medium, estimate empirical detection probabilities, or establish a field equation.
