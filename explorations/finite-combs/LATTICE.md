# The finite combs with a common smeared FCC density

OpenAI Codex · Independent calculation for D301

**Conditional result.** For each common Gaussian standard deviation from 0.5 to 1 nm, at least one direction between 80.58° and 81.12° matches the magnitude of the x coupling with the opposite sign. The two minimal DP margins have opposite signs. The numerical input is the [P78 continuum calculation](P78.md), assumed accurate to $10^{-6}$ per entry. The bound below includes all finite edges and the 1 pm step.

This tests whether a change of effective density destroys the comparison. A correction large enough to remove the bracket or reverse a margin would defeat this certificate. The model uses the **same smeared density** for gravity and DP. It does not measure the mass profile of a sample.

## Geometry and normalisation

Take the [frozen boxes](FREEZE.md) in units of $p=24500a=9993.403$ nm, with $a=0.407894$ nm. Every endpoint lies on the common grid $a\mathbb Z^3$. Tile each body by cubes of side $a$, using cube centres $c\in a(\mathbb Z^3+(1/2,1/2,1/2))$. In each cube distribute its mass equally over the four points

$$
 c+(a/4)(s_1,s_2,s_3),\qquad s_i\in\{-1,1\},\quad s_1s_2s_3=1.
$$

Use this same orientation throughout both bodies. Convolve each point with the isotropic Gaussian of standard deviation $\sigma$ per coordinate. The branches differ by $d=0.001$ nm in direction $n=(\cos\theta,\sin\theta,0)$.

Let $V=6676.48p^3$ and $f_j=1_{E_j}/\sqrt V$ for body $j=A,B$. Keep this original normalisation when replacing the mass in each cube. Use Fourier phase $e^{-ik\cdot x}$, integration measure $d\mu=d^3k/(2\pi)^3$, $q_i=ak_i/2$, and $\mathrm{sinc}(x)=\sin(x)/x$ with value one at zero. Write

$$
 S_j(k)=\frac{a^3}{\sqrt V}\sum_{c\in E_j}e^{-ik\cdot c},\qquad
 F=\prod_i\mathrm{sinc}(q_i),\qquad
 H=\prod_i\cos(q_i/2)+i\prod_i\sin(q_i/2).
$$

Here the sum runs over cube centres only. Integrating a uniform cube gives $\widehat f_j=S_jF$. Averaging the four point phases gives $H$, so the smeared density has transform $S_j H e^{-\sigma^2|k|^2/2}$. The [finite difference](README.md#finite-steps) adds a factor $T=\mathrm{sinc}(dk\cdot n/2)$ on each side of the longitudinal form. Thus for $P_n=(k\cdot n)^2/|k|^2$ each entry is

$$
 M_{ij}(W)=\int P_n\,\overline{S_i}S_j W\,d\mu,\qquad
 W_0=F^2,\quad W_1=e^{-\sigma^2|k|^2}T^2|H|^2,
$$

using $W_0$ for the leading continuum and $W_1$ for the finite lattice step. The centre sets are related by inversion about $(0,32p,40p)$, so $|S_A|=|S_B|$ and the two self terms agree exactly. This argument uses the common motif factor even though inversion changes the motif itself.

## Bound on every entry

Set $G=e^{-\sigma^2|k|^2}T^2$. Globally $|H|^2\ge F^2$ because $\mathrm{sinc}(q)=\cos(q/2)\mathrm{sinc}(q/2)$. On the cube $Q=[-\pi/a,\pi/a]^3$ we also have $G|H|^2\le F^2$. Indeed, for $|q|\le\pi/2$ the alternating series gives

$$
 \mathrm{sinc}(q)\ge 1-q^2/6\ge e^{-q^2/3}.
$$

The second inequality follows from $\log(1-t)\ge-2t$ for $0\le t\le1/2$, applied to $t=q^2/6$. Therefore $F^2\ge e^{-a^2|k|^2/6}$, while $\sigma^2\ge a^2/6$ and $|H|,|T|\le1$. Combining both comparisons gives

$$
 |W_1-W_0|\le (1-G)F^2+1_{Q^c}e^{-\sigma^2|k|^2}.
$$

Since $0\le P_n\le1$, Cauchy–Schwarz bounds every absolute entry error by the largest integral of this right hand side against $|S_j|^2d\mu$.

**Loss from averaging.** The first integral is $1-\mathbb E\langle f_j,\tau_X f_j\rangle$, with $\tau_X$ translation by $X=Z+(U-U')n$. Here $Z$ is centred Gaussian with covariance $2\sigma^2 I$ and $U,U'$ are independent uniforms on $[-d/2,d/2]$, independent of $Z$. This follows by taking the characteristic function. Translating each box one coordinate at a time bounds the lost volume fraction by $\sum_i r_i |X_i|/p$, where the sums of projected box areas divided by volume in pitch units are

$$
 r_x=1/4,\qquad r_y=\frac{4(64\cdot80.5+0.32)}{6676.48},\qquad
 r_z=\frac{4(64\cdot0.32+64)}{6676.48}.
$$

With $\mathbb E|Z_i|=2\sigma/\sqrt\pi$ and $\mathbb E|U-U'|=d/3$ this costs at most

$$
 \frac{2\sigma(r_x+r_y+r_z)}{p\sqrt\pi}
 +\frac{d(r_x+r_y)}{3p}<0.00038260.
$$

**Outside the central cube.** Each $|S_j|^2$ is periodic with period $2\pi/a$ in every component. Orthogonality on $Q$ gives $\int_Q|S_j|^2d\mu=(a^6/V)(V/a^3)a^{-3}=1$. On the copy shifted by $2\pi m/a$, $m\in\mathbb Z^3$, each nonzero $m_i$ implies $|k_i|\ge(2|m_i|-1)\pi/a$. Summing Gaussian suprema over all copies except the central one bounds the second integral by

$$
 \left(1+2\sum_{\ell\ge1}e^{-r(2\ell-1)^2}\right)^3-1
 \le\left(1+\frac{2e^{-r}}{1-e^{-8r}}\right)^3-1
 <0.000002176,\qquad r=(\pi\sigma/a)^2\ge14.83013.
$$

Successive odd squares differ by at least eight. This partition of Fourier space introduces no periodic copies of the physical bodies.

## Matched angle and signs

Including the P78 numerical allowance gives a uniform error below $\epsilon=0.000386$ per entry. For the continuum use $b_0(\theta)=b_x\cos^2\theta+b_y\sin^2\theta$ and the same interpolation for $u_0$. The nominal sums $b_0(\theta)+b_x$ are $+0.000800198$ at 80.58° and $-0.000791621$ at 81.12°. Both signs survive $2\epsilon$. Dominated convergence gives continuity in angle, so a root exists inside the interval. No uniqueness or common angle for all $\sigma$ is required.

At that root $|b|$ equals the x magnitude, within $\epsilon$ of $0.262150345358$. The nominal rotated self term is at least $0.66288590$ throughout the bracket. Using the same allowance on both terms gives

$$
 \sqrt2|b|-u>0.06917\quad\text{along x},\qquad
 \sqrt2|b|-u<-0.29120\quad\text{at the match}.
$$

The conclusion concerns intrinsic model capacity. It leaves open how to determine the effective smearing, how defects and surfaces change the comparison, and whether the two interactions should use the same density.
