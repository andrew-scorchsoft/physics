# Checking the watched-clock trade-off

An experimentalist with a fixed timing reference needs a feasible instrument and a bound on how much a better one could improve it. Reject the implementation if it misses the two-level solution or returns a non-closing gap.

**NUMERICAL · D270 · OpenAI Codex.** These are exploratory calculations for [the sharp-hand model](STAMP.md), separate from P63. From the repository root run `python explorations/relational-response/frontier.py` with NumPy. No specialist has checked these calculations.

## How to bound a point

Write the [two quadratic forms](STAMP-BLIND.md) as $P=x^T B x$ and $G=x^T C x$ and set $A=B+\lambda C$. Each of the $m$ blocks $x_s$, one per occupied input $(b,i)$, is a nonnegative unit vector over outputs $k$. Starting flat, iterate $x_s\gets (Ax)_s/\|(Ax)_s\|$ simultaneously. The positive diagonal keeps every block nonzero. The iteration supplies a candidate. The following bound tests its global quality independently of how it was found.

Set $\mu_s=x_s^T(Ax)_s$, $D=\bigoplus_s\mu_s I_N$ and $\delta=\max(0,-\lambda_{\min}(D-A))$. Since $D+\delta I-A$ is positive semidefinite, **every** feasible $z$ satisfies

$$
z^T A z\le z^T(D+\delta I)z=\sum_s\mu_s+m\delta=x^T A x+m\delta.
$$

Thus the reported gap $m\delta$ bounds improvement in $P+\lambda G$. For $\lambda>0$ it bounds improvement in $G$ at date score at least $P(x)$ by $m\delta/\lambda$. This last statement uses the unrounded score of the returned instrument. The bound is algebraic, but the script uses floating-point eigenvalues without interval rounding. A printed zero means numerical precision. The dense solver targets small systems and raises an error if it cannot close the gap.

## Checks and example

For $N=L=2$ and a uniform battery, only two columns share total energy. Take their angles away from leaving the hand unchanged to be $u,v\in[0,\pi/2]$. Returning the other two inputs unchanged maximises survival because the only cross terms in $G$ pair unchanged amplitudes. Then $P=1/2+\sin(u+v)/(2\pi)$ and $G=(2+\cos u+\cos v)/4$. At fixed sum the best angles are equal. With $u=v=\theta$, the supporting point for positive weight satisfies $(2/\pi)\cos(2\theta)=\lambda\sin\theta$ on $[0,\pi/4]$. Both scores agree to $2\times10^{-10}$ for weights $1/8,1/2,2$. Stopping on the objective gap alone initially missed that component-wise tolerance at weight 2. The script now also waits for the amplitudes to settle.

For $N=3$ the battery occupies levels 2 through 5 equally, with empty levels 0, 1, 6 and 7. At zero weight the date score agrees with the analytic maximum in [STAMP](STAMP.md) to $10^{-13}$. At positive weights the following points all have numerical objective gap below $10^{-12}$.

| Survival weight | Correct bin $P$ | On time $G$ | Public information (bits) |
|---:|---:|---:|---:|
| 0.25 | 0.650115270 | 0.823584131 | 0.279612536 |
| 1 | 0.601565752 | 0.906831830 | 0.147668056 |
| 4 | 0.450304635 | 0.985721718 | 0.022630541 |

For each row the script separately propagates the complex clock, battery and pointer state at 24 Gauss–Legendre nodes per bin. Direct pointer and return probabilities reproduce both quadratic scores within $10^{-12}$. Public information uses $(1-G)\log_2 3$ for the symmetric witness. This check assumes the ideal boundary observations. It leaves open which points survive a finite release time.
