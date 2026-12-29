# A separate result for deterministic volume weights

**Mathematical note, OpenAI Codex, 29 December 2026.** Use the Poisson
experiment and terminal windows in the [layer argument](BRIDGE.md), with
**no** bottom tip, as in Kaneko's code. Suppose the edge weight $w(V)$ is
bounded and measurable and is positive and bounded away from zero in some
neighbourhood of zero. The same argument allows a fixed negative sign
there. This includes both exact volume kernels and the released midpoint
tables with the cutoff. Keep density, weight and number of independent
clouds fixed as $T$ grows.

Put $r=w+\rho w*w+\cdots$ on the forward cone, using $w$ as a spacetime
kernel via interval volume. Let

$$
 s_1=\inf\left\{s>0:\rho\int r(x)^2e^{-s x^0}\,d^4x\le 1\right\}.
$$

For $Z_T=K_T,H_T$ or $A_T$, extended to zero if unavailable,

$$
 \lim_{T\to\infty}\frac{\log\mathbb E Z_T^2}{2T}=s_1/2>0.
$$

This is a statement about **ensemble second moments of the finite-batch
statistic**. It does not give typical growth or the slope from one batch.
The formula uses the mean response of the actual chosen weight. Changing
to a table changes that response.

## Proof

[Gravity 13 §B7, Proposition B4](../../papers/gravity/gravity-13/noise.tex)
gives $\log\mathbb E|F(b,a)|^2/\tau(a,b)\to s_1$ for the unit point
response. The upper bound in (6) of the layer argument uses only bounded
weights, causal convexity, the block identity and the point second-moment
upper bound, so it applies here. It suffices to lower-bound the second
moment of $K_T$.

Select any one full terminal bin by its times alone. Let $Z$ be its mean
of signed medians, zero if no cloud contributes. Then $K_T^2\ge Z^2/m$ for
a fixed upper bound $m$ on the number of bins. In the first cloud trial
two insertions $a,b$ outside the layer and before the selected bin. For a
time step $h>0$ small compared with 0.2, use small spacetime boxes about
the following centres. The spatial centre is the axis unless indicated,
and $l$ is the left edge of the bin.

| Position | Time | Role |
|---|---:|---|
| $p$ | $1-h$ | Only point of the initial layer |
| $a$ | $1+h$ | First trial insertion |
| $b$ | $l-h$ | Second trial insertion |
| $x,y$ | $l+h$ | Two receivers, displaced by $\pm(h/2)\mathbf e_1$ |

The boxes can have side $h/100$. Then $x,y$ are spacelike, in the tube
and in the bin, $p\prec a\prec b\prec x,y$ and the three short steps have
weights of one sign and magnitude at least a fixed $c>0$ by choice of $h$.
All box volumes are constant in $T$ and the construction works for any bin
phase. For a given $a,b$, require precisely the layer and bin samples
shown (one point per designated box, none elsewhere in the layer and in
the selected tube bin), empty interiors of the three short steps, and
no points in the selected tube bin in the other clouds. The probability
is bounded below by a positive constant independent of $T$, by the
bounded volumes. These tests involve only times before $a$ or after $b$.
In particular the original cloud in $I(a,b)$ is still ordinary Poisson.

For each choice of the trial insertions the selected median is the average
of the two terminal fields. Write $D_a$ for insertion minus absence.
Deterministic edge weights never change on insertion. Thus a surviving
chain in $D_a D_b$ **visits both points**. On the test event,

$$
 D_aD_b Z=w(V_{pa}) F(b,a)
          \frac{w(V_{bx})+w(V_{by})}{2}.
$$

The short intervals being empty and the receivers spacelike ensure that
there are no intermediate vertices on the outer steps. No condition has
been placed on the numerous paths in the middle. Integrating over the
trial boxes $A,B$ with intensity measures $d\lambda=\rho\,d^4x$ gives

$$
 \int_{A\times B}\mathbb E|D_aD_b Z|^2\,d\lambda(a)d\lambda(b)
 \ge c'\exp((s_1-o(1))T)
$$

by Proposition B4, since $\tau(a,b)=T+O(1)$ uniformly. The boxes are
**not** required to be empty of other points. Squaring the four-term
difference and using the Mecke formula on every squared summand bounds
the same integral above by

$$
 4\,\mathbb E\left[(N_A+\lambda(A))(N_B+\lambda(B)) Z^2\right].
$$

Here $N_A,N_B$ count ordinary points in the first cloud. Neither this
bound nor the preceding event argument assumes independence of the
receivers' fields. Restricting each count to $T^5$ costs a polynomial
factor. On the complementary tail the path bound and Cauchy–Schwarz
argument of (6) still apply, since fixed Poisson boxes have finite
moments of every order. This proves the lower bound. Conditioning on
a live window leaves the rate unchanged.

For the exact weights $w(V)=\epsilon\bar f(V)$, $\rho=1/\epsilon$,
G13 §B7 and Appendix J therefore give the point weak-noise coefficient
also for this **terminal RMS**, taking $T$ to infinity first. The released
code instead evaluates at $0.01(\lfloor V/0.01\rfloor+1/2)$ below 60
and uses zero at and above 60. No continuum stability or weak-noise
coefficient for that modified rule follows from the exact one.

The test event can have extremely small probability. It does not by
itself imply that a median usually grows. The factorisation above fails
for count weights because edges jumping over the insertions can change.
