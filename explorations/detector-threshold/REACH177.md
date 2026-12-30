# How much can the detector possibly learn?

D177 · [Benchmarks fixed in advance](PLAN177.md) · [Prior work](PRIOR177.md) · [Final search](FINAL177.md) · [Exact check](check_reach177.py)

**Both benchmarks fail.** At unit density the two weak fields differ very little where there is a sampled source and receiver in causal contact with the pulse. Even giving a simulator the coordinates of every point that could affect either reading leaves these upper bounds on equal-prior success.

| Pairs | Maximum success, rounded up | Maximum gain over optimal fresh sampling, percentage points |
|---:|---:|---:|
| 1 million | 50.47% | 0.47 |
| 100 million | 54.68% | 4.68 |
| 1 billion | 64.49% | 14.49 |

Gain here uses only the fact that guessing achieves 50% with fresh draws. Reaching 95% on **each** field requires more than 18.9 billion pairs even for the enlarged observation. These are necessary conditions. We have no evidence that a two-bit detector comes close.

## Experiment

Use [the two R375 fields](TWO167.md) with known $0<a\le10^{-3}$ and
$$
 \lambda_p=1+a g_p,\qquad
 g_p=s(1-s^2)^p(z^2-y^2)\mathbf1_{|s|\le1},\qquad p\in\{37,50\}.
$$
Each pose uses unit spacetime cubes centred at $(-2,c-2n)$ and $(2,c+2n)$ in centred time and laboratory space. Both cubes have the same spatial axes with one axis along the unit vector $n$. Allow all spatial rotations and rolls, unrestricted $c_x$, and $\sqrt{c_y^2+c_z^2}\le1.01$. Use the field only on the relevant hulls. This includes the entire mirror family with up to 0.01 spatial displacement of each midpoint, even if the windows coincide. No requirement of separate blindness is needed.

Count $L$ scalar evaluations in independent groups, two per pair in the table. All poses in a group are fixed before seeing its draw. The policy may use the previous groups. Parameter-independent observation channels can include thresholding, noise (in particular the specified Gaussian noise of standard deviation $10^{-12}$) and random positioning inside this envelope, even with the actual poses disclosed. Timing shifts, changed density and inspection of the current points to choose the poses are outside this claim.

## A more informative experiment

Reveal the endpoints and all relevant points outside the pulse. They have the same law at both fields. Within the pulse reveal every point in the union $D$ of diamonds between sampled endpoints of the **same** pose, over all poses. These data suffice to evaluate the count inverse. Even a change to an interval count on a chain requires a point between that chain's endpoints by transitivity. Conditioned on the outside data this is a Poisson observation on a known region.

Write $(A,B,C)$ for spatial coordinates relative to the midpoint in the pose frame, with $A$ along $n$. Causality gives $|A-s|\le1$. Also $|B|,|C|\le2.5$ since the two legs have total time at most 5, total axial travel at least 3 and total absolute travel in $B$ at least $2(|B|-0.5)_+$, and likewise for $C$. Apply the triangle inequality to the absolute components. Thus on the pulse
$$
 |g_p|\le (1.01+\sqrt{4+2(2.5)^2})^2(74/75)^{37}/\sqrt{75}<2.
$$
The last factor comes from maximising the time envelope at $p=37$. In particular $\lambda_p\ge0.998$.

Let $V_-,V_+$ be the source and receiver volumes in causal contact with a given point. Within one pose the windows are disjoint, so its coverage probability is
$P=(1-e^{-V_-})(1-e^{-V_+})$. Put
$$
 W(s)=s^2[(1-s^2)^{37}-(1-s^2)^{50}]^2\mathbf1_{|s|\le1},\qquad
 d\mu=W(s)P\,ds\,dA\,dB\,dC .
$$
We show below that $\int(z^2-y^2)^2d\mu\le H=0.000175$ per pose. Consequently for a group of $m$ poses,
$\mathbb E\int_D(g_{37}-g_{50})^2\le mH$
by the union bound, regardless of dependence between poses.

The [Poisson affinity formula and adaptive induction](FINAL177.md) give
$$
 \mathcal A_m=\mathbb E\exp\left[-\tfrac12\int_D
 (\sqrt{\lambda_{37}}-\sqrt{\lambda_{50}})^2\right]
 \ge \exp[-ma^2H/(8\cdot0.998)] .
$$
Use the common outside law, rationalise the difference and apply Jensen. Postprocessing increases affinity. Integrate the square root of the two transcript densities backwards, bounding the last conditional affinity at every common history and repeating. Thus for a fixed total cost $L$ the same bound holds with $m$ replaced by $L$. By Cauchy–Schwarz on the difference and sum of square roots,
$$
 \Pr(\mathrm{correct})\le\frac{1+\mathrm{TV}}2
 \le\frac{1+\sqrt{1-\exp[-La^2H/(4\cdot0.998)]}}2 .
$$
This proves the table with $L=2N$ for $N$ pairs. A policy choosing the second pose from a first **bit** on the same draw can instead disclose both possible second poses in advance at cost $3N$ in this bound. Both benchmarks still fail. This argument does not cover an unrestricted second pose chosen from a real-valued first output.

## Remove the dependence on orientation

Use $M(f)=\int f\,d\mu$. The measure is invariant under $(s,A)\mapsto(-s,-A)$ exchanging the windows, under separate transverse reflections and under exchanging $B,C$. Odd spatial powers in any coordinate integrate to zero. For any unit direction the second and fourth moments of the projected displacement are bounded by
$$
 L_2=\max\{M(A^2),M(B^2)\},\qquad
 L_4=\max\{M(A^4),M(B^4),3M(A^2B^2),3M(B^2C^2)\}.
$$
Expand the fourth power and compare coefficients with the square of the sum of the squared direction cosines. Use $(z^2-y^2)^2\le z^4+y^4$ and expand about the midpoint. With $r=1.01$ the integral is at most
$$
 r^4 M(1)+6r^2 L_2+2L_4 .
$$
The [integer spatial sums](reach177.cpp) and [rational time integral](check_reach177.py) give the following upper bounds, in units of $10^{-6}$.

| $1$ | $A^2$ | $A^4$ | $B^2$ | $B^4$ | $B^2 C^2$ | $A^2 B^2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 37.067 | 5.634 | 2.148 | 16.130 | 18.325 | 6.250 | 2.252 |

Even these rounded bounds give less than $H$.

## Reproduce the enclosure

Run **python check_reach177.py** with g++ available. Use step $1/64$ in $s\in[0,1]$, $b=A-s\in[-1,1]$ and $B,C\in[0,2.5]$. Multiply by eight for the three reflections. The change from $A$ to $b$ has unit Jacobian. On a cell take the largest absolute coordinate for each monomial, remembering $A=s+b$. Integrate $W$ on each time interval by expanding powers 74, 87 and 100 exactly. Check the total by the beta integral recurrence.

For a source point with local time $-2.5+\tau$, axial position $-1.5-v$ and transverse coordinates $Y,Z$, write $t=2.5+s-\tau$, $R^2=(B-Y)^2+(C-Z)^2$. Causality implies
$$
 A+1.5+v\le\sqrt{t^2-R^2}\le t-R^2/(2t),
 \qquad v+\tau\le1-b-R^2/(2t).
$$
The receiver uses $(-s,-b)$. Use the upper edge for signed time and lower edge for signed $b$. In each eighth of the unit $\tau$ interval use its left edge $j/8$ in the denominator. With $x=1-b-j/8-R^2/(2t)$, the relaxed area for $(v,\tau-j/8)$ in $[0,1]\times[0,1/8]$ is
$$
 \tfrac12[x_+^2-(x-1)_+^2-(x-1/8)_+^2+(x-1-1/8)_+^2].
$$
This is the triangle cut by the two upper faces, with the doubly subtracted corner restored.

The kernel decreases with each absolute transverse difference. Its integral over the centred endpoint square decreases with $B,C\ge0$ separately, since shifting an interval outwards replaces a nearer strip with a farther one. Hence evaluate the relaxed integral at the lower transverse edges. Tile the endpoint square with the same step, use the nearest distance in each difference interval and sum using a two-dimensional prefix table. Round each area and the resulting average upwards in millionths, capping the final volume at one. On $[0,1]$ use the alternating Taylor upper polynomial through degree five for $1-e^{-V}$ at this volume. Round the polynomial and product of the two bounds upwards in millionths as well.

The fixed grid has area denominator before squaring at most 28,672 and positive numerator before squaring at most 57,344. The squared-distance index is below $2(224)^2$. The largest scaled square is below $4\cdot10^{15}$ and a single weighted fourth power is below $7\cdot10^{14}$. The polynomial and accumulated spatial sums use signed 128-bit arithmetic (numerators below $2\cdot10^{32}$), with a checked conversion for output. Python uses exact integers and fractions for the bound.

## What remains open

The [four-window estimate](CAP177.md) separately controls the change from fresh to shared data at either field. The information bound here applies even where those windows overlap. Neither excludes tiny improvements. The asymptotic advantage in [D167](TWO167.md) survives. A larger admissible amplitude could move the test into reach, but it also improves fresh sampling. A useful design would have to beat that stronger comparator with fixed thresholds and tolerances. These are statements about a simulation experiment. They supply no direct astronomical prediction or test of wave stability.
