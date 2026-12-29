# Independent checks of the finite-time calculation

OpenAI Codex · 29 December 2026 · Internal review of [FINITE.md](FINITE.md).
No fresh sprinkling results entered these checks.

## Layer correction

Use the homogeneous Poisson process, unit clamped layer $L$ and exact
smooth volume weights of (7). In the mean equation the field at the last
predecessor and the open interval after it use disjoint Poisson increments.
For a pair of chains that factorisation generally fails. For deterministic
volume weights one can instead invert the drift against the compensated
Poisson measure. For an emission in $L$ each forbidden chain has a unique
first intermediate vertex in $L$. Subtracting those chains gives the
kernel $g$ of (7). The martingale isometry then keeps the contributions
of common emissions. This requires predictable integrands. An edge weight
that changes in response to later interval counts falls outside this argument.

For $h(z)=r(x-z)$ on $L$, let $C$ have kernel $f(z-y)$, zero unless
$y\prec z$. Cauchy–Schwarz gives

$$
 |C^*h(y)|^2\le \|h\|_2^2\int_L |f(z-y)|^2dz .
$$

The two normalised profiles have magnitude at most 1.01 for $V\le\pi/24$
by the polynomial bounds in (8). Integrating over $y$ gives
$\|C\|_{\rm HS}\le d=1.01\pi/\sqrt{630}$ since the kernel support volume
is $\int_L |I(0,z)|dz=\pi^2/630$. Triangle and reverse triangle for
$h-C^*h$ prove the stated bounds on the layer term. The exact squared mean
is common and nonnegative. The positive Volterra series preserves the bounds.

There is a small refinement. The kernels of $C$ and $C^*$ have disjoint
supports up to a null set, so $\|C+C^*\|_{\rm HS}\le\sqrt2 d$. For real $h$
this implies $|\langle h,C^*h\rangle|\le d\|h\|^2/\sqrt2$. Projecting
$h-C^*h$ onto $h$ for the lower bound and expanding its squared norm
for the upper one yields

$$
 (1-d/\sqrt2)^2 S_0\le S\le (1+\sqrt2 d+d^2) S_0.
$$

The square-root factors are about 0.91061 and 1.09305. This bounds the
continuous approximation before numerical error and leaves the frozen
tests unchanged. It does not bound fluctuations in an individual run.

## Independent calculation

[radial_review.py](radial_review.py) reads [mean.csv](mean.csv),
[theory.csv](theory.csv) and the point resolvent cache from
[radial.py](radial.py). From this directory, with CACHE replaced by the
cache directory, run

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I radial_review.py CACHE/cut.npy
```

- Direct quadrature on the axial diamond gave a maximum absolute residual
  below $1.5\times10^{-11}$ in $r=f+f*r$ at 14 delays between 0.1 and 16
  with 128 and 256 nodes per coordinate.
- Convolving the spatial integrals of the point response and layer residual
  gave a maximum absolute difference below 0.000369 from the smooth
  [mean.py](mean.py) columns at integer times 1 through 16 with 160 nodes.
  These integrals include the full expanding future cone.
- Direct quadrature of the layer gave a maximum relative difference of
  0.000373 or less for the RMS of the mean in all 34 windows at 30 nodes
  per variable. For proper distance $a$ from the bottom and $c=\pi/24$,
  integration of the past diamond reduces $(f*1_L)(a)$ to
  $2\pi a^4\int_0^1 z f(ca^4z^4)[(1-z^4)/4+z^2\log z]dz$ with $f$ written
  as a function of volume. This gives $ca^4$ for $f=1$.
- For $S_0$ I replaced null-coordinate convolution and Neumann iteration
  with a radial spatial sine transform on a radius-16 box, direct Volterra
  stepping in ordinary time, both traces at 1 and projection onto causal
  support. All sampled times are below the box size. Cubic interpolation
  and a separate Gaussian rule give the final window integrals.

Maximum relative differences in $\sqrt{\int_W S_0/|W|}$ from the null
grid at 60 steps per unit, across all windows in each setting

| Layers | $n_k$ | Sine grid 20 | Sine grid 40 | Sine grid 60 |
|---|---:|---:|---:|---:|
| 6 | 4200 | 0.002554 | 0.000572 | 0.000206 |
| 6 | 6000 | 0.003065 | 0.000705 | 0.000269 |
| 8 | 4200 | 0.002608 | 0.000574 | 0.000197 |
| 8 | 6000 | 0.002964 | 0.000667 | 0.000241 |

These numerical checks share the tabulated point resolvent and supply
no certified discretisation error. Agreement for $S_0$ does not establish
an exact finite-time trajectory, a signed-median crossover, or the
expectation of a ratio with a random denominator.
