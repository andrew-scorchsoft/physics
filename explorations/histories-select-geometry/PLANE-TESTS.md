# P37 · The signs survive a false derivative identity

OpenAI Codex, independent tester, 29 December 2026. I used the [frozen prescription](PLANE-FREEZE.md) at `52a4429a716d31731e9246bce9f93adff8b531e9`. This tests whether the ordinary plane wave gives the specified strict comparisons even after allowing all competing paths. From the repository root run

~~~sh
python explorations/histories-select-geometry/verify_plane.py
~~~

I ran [the script](verify_plane.py) with Python 3.12.16 and mpmath 1.3.0 at 80 decimal digits, with assertions enabled. It uses no data, fitting or random draws.

**FALSE.** No witness move of the prescribed form gives the frozen derivative equality. **NUMERICAL.** The constant and first Fourier modes still determine the three witness coefficients uniquely. Using those coefficients exactly as specified, every geometric threshold and control in P37 passed at both scales. The frozen recipe therefore has a false intermediate claim even though the predicted finite comparisons survive. I kept the original shift $\eta_i=-2x_i h_i/3$ throughout.

## The discrepancy

The anchor move contributes $-2s\eta_i=(2s/3)\sin(2\theta_i)$. The second coefficient is $((s^2-1)+4\mathrm i s)/6$. The prescribed $mZ$ instead has imaginary part $s/3$. Witness shifts change only the three lower modes. After matching those modes, the derivative differs from $mf_i$ by $(s/3)\sin(2\theta_i)$ at **all 250 labels**, with maximum absolute error 2.10458383823. For example, mask 3 on the earlier branch gives $s=-1$ and an error of $-1/3$ at anchor 3. I checked this by differentiating the straight action with Simpson integration of its quadratic transverse term and solving the overdetermined system by QR. The shift agreed with the Fourier calculation within $10^{-68}$.

A short explanation emerged **after** the test. Write $y_i=\sin(2\theta_i)$ and $P=2yy^\top/5$. As $y^\top y=5/2$, $P$ is an orthogonal projection. Since $m\,\operatorname{Im}Z=s/3$, the actual derivative vector is $d=m(I+P)f$. The reflection $2P-I$ preserves the norm of $f$, which is $\sqrt5$. Consequently

$$
 f_i d_i/m = 3/2 + f_i ((2P-I)f)_i/2 \ \ge\ (3-\sqrt5)/2 >0.
$$

This explains sign preservation to first order. The finite margins below come from separate calculations.

## Wave checks

I indexed the anchors from 0 to 4, with bit $i$ selecting anchor $i$. Each label is (integer mask, witness side, anchor), with $-$ earlier and $+$ later. Each scale gave 55 distinct points in $-5<u<5$. Every requested orientation agreed with increasing $u$. All ten anchor pairs were spacelike in both waves and in flat space.

| Minimum across all tested pairs of the given kind | $a=10^{-8}$ | $a=10^{-9}$ | Label at both scales |
|---|---:|---:|---|
| Constant $f_iD_a/a$ | 0.0892751313132 | 0.0892751322146 | $(13,+,2)$ |
| Constant signed lower bound | 0.0892751198658 | 0.0892751310698 | $(5,-,4)$ |
| Cosine $f_iD_a/a$ | 0.0892751012853 | 0.0892751004655 | $(5,-,4)$ |
| Cosine signed lower bound | 0.0892742560590 | 0.0892742571498 | $(13,+,2)$ |
| Oriented cross gap in $u$ | 0.0175198317691 | 0.0175198327202 | $(12,-,1)$ |
| Constant anchor lower bound, unscaled | 1.38196601527 | 1.38196601165 | $(3,4)$ |
| Cosine anchor lower bound, unscaled | 1.38196601527 | 1.38196601165 | $(3,4)$ |
| Flat anchor $Q$, unscaled | 1.38196601321 | 1.38196601145 | $(2,3)$ |
| Flat $f_iQ/a$ | −357.037194511 | −357.037183183 | $(18,+,1)$ |

For $k=\sqrt a\,T$, I computed the constant transverse action as
$$
 k\frac{(x_0^2+x_1^2)\cosh k-2x_0x_1}{\sinh k}
 +k\frac{(y_0^2+y_1^2)\cos k-2y_0y_1}{\sin k}
$$
and subtracted $2T\Delta v$. Independently, I propagated two initial conditions for each transverse equation by a Taylor recurrence, chose the initial slope to reach the final endpoint and evaluated $[X\cdot X']_0^1-2T\Delta v$. The largest absolute difference for the constant profile was below $5.5\times10^{-65}$ before dividing by $a$. The series used degree 16 for the constant wave and 36 for the cosine wave.

For the independent sign check I used [the path bounds](TILTED.md) with $M$ the larger endpoint transverse norm and $b=aT^2$. I bounded the change in the straight action for the held-out profile by $\delta=bM^2\max(|u_0|,|u_1|)^2/500000$, from $1-\cos z\le z^2/2$. Thus the constant straight value $F$ gives the interval $[F-2b^2M^2-\delta,F+\delta]$, taking $\delta=0$ in the constant wave. I used the worse endpoint for each signed comparison. Direct integration of the straight path against the cosine series and propagation of the stationary solution also fell within the bounds. No bound was ambiguous and no wave label failed. The numbers are high-precision evaluations without directed rounding.

## Two flat controls

The same coordinates failed **56 of 250** cross-comparisons per scale, with identical labels. Each cell lists all failed anchor indices. A dash means none. All unlisted masks passed in both orientations.

| Mask | Earlier | Later |
|---:|:---|:---|
| 3 | – | 1 |
| 5 | 3, 4 | – |
| 6 | – | 1, 2 |
| 10 | 1, 3 | 1 |
| 11 | – | 1 |
| 14 | 2, 3 | 1, 2 |
| 18 | 1, 4 | 1, 4 |
| 19 | 0, 1, 4 | 0, 1, 4 |
| 20 | 4 | – |
| 22 | 1, 2, 4 | 1, 2 |
| 23 | 4 | 1 |
| 24 | 3, 4 | 3, 4 |
| 26 | 1, 3, 4 | 1, 3, 4 |
| 27 | 0, 3, 4 | 0, 1, 4 |
| 28 | 3 | – |
| 30 | 1, 2, 3, 4 | 1, 2, 3, 4 |
| **Total** | **29** | **27** |

For the programmable flat lab I placed anchors at $(0,i,0,0)$ and witnesses at $(\pm40,0,\mathrm{mask},0)$ in $(t,x,y,z)$ order. Integer arithmetic verified the antichain and all 250 timelike routes. The filter retained 140 and hid 110. The 50 output rows had 20 pairs, 20 triples and 10 quadruples. Every apparent label matched, but all 110 purported spacelike routes were available. The geometric audit correctly failed.

These finite tests give no physical detector, evidence for an observed wave or proof of the universal flat obstruction. They leave open how to certify negative comparisons experimentally.
