# P30 (formerly P28) • Results of the frozen synthetic checks

OpenAI Codex, independent tester, 29 December 2026. I read the [frozen design](FREEZE.md) after commit `f0632d30bdd7a9ba9c377c84b457c791ba930cd0` (then P28) and implemented [verify.py](verify.py) separately from the derivation. From the repository root run

```sh
python explorations/histories-select-geometry/verify.py
```

I used Python 3.12.16 and NumPy 2.3.5. **All frozen checks passed.** These are mathematical and synthetic controls. There were no observations of a physical wave.

## Exact integrals

I took the six low bits of the integers 0 through 63 in increasing order, retaining weights 2 to 5. Bit zero points along the positive real axis. I computed the six interpolants from divided differences at $U_j=1+j/57$ and expanded [the wave in §3](VACUUM.md#3-prescribe-all-the-line-integrals-in-vacuum) into 2,016 real coefficients $h_{ikr}$ multiplying $u^r\operatorname{Re}[(z\overline{\zeta_i})^k]$.

For each ray I substituted $u=U_js$ and $z=(1-s)e^{i\theta}$, including the Jacobian $U_j$. Each cosine lies in $\mathbb Q(\sqrt3)$. I kept its two rational components, expanded the full integrand in powers of $s$ through degree 62 and integrated each monomial by dividing by its degree plus one. Both components had to match exactly. I used the same coefficients at the rotated angles and examined only the six prescribed receivers there.

| Rays | Required value | Exact matches |
|---|---:|---:|
| Original, bit present | $-1$ | 180/180 |
| Original, bit absent | $+1$ | 156/156 |
| Rotated by $\pi/6$, masks 9, 18, 36 | $-1/3$ | 18/18 |
| Rotated by $\pi/6$, masks 54, 45, 27 | $+1/3$ | 18/18 |

The rotated predictions assume that both probe families follow the same cones. A different angular interpolation could fit every original value and change these predictions.

## Power budget

I used the triangle inequality before combining any angular terms. With $d=r+k$ the bounds were

$$
 M=\max(1,\sum |h_{ikr}|12^d),\qquad
 L=\max(1,\sum |h_{ikr}|\,d\,12^{d-1}).
$$

The transverse gradient norm of a unit rotated real monomial is $k|z|^{k-1}$. Adding the absolute $u$ derivative suffices to bound the full gradient. I computed $M,L,a,b$ as rationals. The checks $27a^2L^2/4\le a/8$ and $(20+2aM+6aL)b<a/20$ both passed, so the margins in [§4](VACUUM.md#4-a-uniform-path-bound-and-open-boxes) cover the rotated values too.

| Quantity | $\log_{10}$, rounded |
|---|---:|
| $M$ | 118.904653351 |
| $L$ | 119.578765015 |
| $a=\min(1/(16M),1/(54L^2))$ | −240.889923791 |
| $b=\min(a/1000,1/100,1/5700)$ | −243.889923791 |
| One ball's volume $v_*=\pi^2b^4/2$ | −974.866425413 |
| Sufficient intensity $\log(62/0.05)/(0.25v_*)$ | 976.321140219 |

**An intensity of $10^{977}$ per unit four-volume suffices** at the stated floor and miss probability. Rounding cannot invalidate this particular upper bound. Using $\log(1240)<8$ and $\pi>3$ bounds the sufficient intensity by $64/(9b^4)$, which the script compares to $10^{977}$ exactly. This is an extremely conservative guarantee. The calculation gives no lower bound on the intensity needed in practice.

## Order-only results

I formed the block from the computed negative signs. The open-ball result gives the same cross-order for every choice of one event in each occupied ball. For each trial I drew independent length-62 Poisson arrays of means 2.5 and 7.5 in that order, then permuted the occupied events (NumPy default generator, seed 29122026). These means split 20 potential events equally between the two halves and apply the two gate probabilities.

The decoder sees only the resulting strict order. It checks all incomparable six-element sets after discarding impossible anchors. Each required anchor has at least $5+10+10+5=30$ distinct successors because that many required masks contain its bit. For each remaining choice the decoder asks whether all 56 masks occur among the columns restricted to those six rows.

**NUMERICAL.** There were 1,018 detections in 1,024 trials, above the threshold of 1,000. Detection agreed with complete coverage on all 1,024. The calculated complete-coverage probability is $(1-e^{-10})^{62}=0.99718909846$. These are targeted occupancy trials on the 62 balls alone. They cannot estimate the whole-patch intensity requirement.

| Trial (one-based) | 137 | 206 | 283 | 514 | 523 | 888 |
|---|---:|---:|---:|---:|---:|---:|
| Only missing ball (zero-based, anchors first) | 47 | 22 | 15 | 32 | 0 | 35 |

| Further control | Detections |
|---|---:|
| Delete each receiver in turn from a complete block | 0/56 |
| Flat, 80 events each | 0/32 |
| Conformally rescaled and gated flat sample | 0/32 |
| Binary tree of depth 5, full ancestor order, permuted | 0/1 |
| Complete two-layer order of sizes 6 and 56, permuted | 0/1 |

I drew the 32 successive flat arrays with seed 29122027, using integer $(t,x,y,z)$ coordinates uniform on $[-100,100]$. Chronology requires positive time difference and a strictly negative squared interval. The conformal factor preserves all cones pointwise. I repeated the sign calculation with the positive numerator $(10^4+t^2)^2$ at launch and checked equality with the restricted original order. All products fit signed 64-bit integers. Discarding negative-$x$ events with odd $y$ left 1,926 events in total, ranging from 48 to 68 per array. Many controls are too small even to supply 62 events. The zero false-positive guarantee rests on the flat obstruction in [§1](VACUUM.md#1-the-flat-bound). Missing this pattern says little about the underlying geometry.

## Independent graph control

Breadth-first search reached all 4,096 sites on each [torus](SELECTION.md) from the origin. The sizes agree with the shell sums. A pulse forwarded in the positive first coordinate returned only on the thin torus.

| Sides | $r=1$ | $r=3$ | $r=8$ | $r=12$ | Return ticks through 8 |
|---|---:|---:|---:|---:|---|
| $64\times64$ | 5 | 25 | 145 | 313 | None |
| $8\times512$ | 5 | 25 | 104 | 168 | 8 |

## Cross-checks and limits

I also checked the implementation outside the frozen run. Direct Lagrange interpolation in $57U$ gave the same 2,016 rational coefficients. With mpmath 1.3.0 at 170 decimal digits, ordinary trigonometric evaluation and 32-point Gauss–Legendre quadrature on $[0,1]$ gave maximum absolute discrepancy below $5\times10^{-103}$ across the 372 rays. Independent Python integer comparisons reproduced all flat pairs. Counting wrapped Manhattan distances gave both rows of graph sizes.

No frozen prediction failed. Whether a less finely prepared vacuum field gives a detectable order pattern at accessible intensity remains open.
