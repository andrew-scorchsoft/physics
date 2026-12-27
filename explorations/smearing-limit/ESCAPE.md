# A range where the measured pulse escapes in probability

D49 · 27 December 2026 · Changing smearing on the fixed apparatus

Use the [fixed pulses](../finite-detectors/FIXED.md) at fixed separation $R\ge4$, with the window width as unit. Use the [six-layer weights and normalisation](MEAN.md). Write $r=\rho^{1/4}=1/\ell$, $h=\ell_k$, $\epsilon=(\ell/h)^4$, and $Z_R$ for the unnormalised sum over both sampled windows. Put $S=\kappa h^2 Z_R/\rho$.

**Claim.** For every fixed $p>0$,

$$
 \lim_{r\to\infty}\quad
 \sup_{r^{-1/20}\le\epsilon\le1}\quad
 \sup_{a\in\mathbb R}\Pr\{|S-a|\le r^p\}=0 . \tag{1}
$$

In particular this includes $h=\ell^\alpha$ for $79/80\le\alpha<1$, where $\epsilon$ tends to zero and the mean tends to the continuum pulse. The exponent $1/20$ is a sufficient bound with room in the estimates. We make no claim that it is sharp.

We combine the endpoint selection of [FIXED §§2–4](https://github.com/andrew-scorchsoft/physics/blob/3034198ee778194fee59064dd6d440fe76b05cca/explorations/finite-detectors/FIXED.md) with the point construction of [G13 v4, Appendix F](https://github.com/andrew-scorchsoft/physics/blob/716d0358c47ef3f422e8e5310c556dd3b1977ffa/papers/gravity/gravity-13/typical.tex). We put a whole sequence of bends between the two selected endpoints. Only the coefficient using every bend has to isolate the chosen pair. Throughout the proof we dilate by $r$ to **unit Poisson intensity**. Thus durations in this proof use the spacing as unit, unlike the durations in [the variance bounds](PROOF.md).

## 1. Uniform estimates for a single pair

Let $F_t$ be the chain response between two prescribed endpoints of proper separation $t$ in an otherwise ordinary unit process. Let $F_{t,L}$ discard edges of proper duration at least $L$, without changing the counts on retained edges. Constants in the next two bounds are independent of $0<\epsilon\le1$. With $b_j=0$ for $j>5$,

$$
 U_\epsilon(0)=\epsilon b_0\ne0,\qquad
 |U_\epsilon(j)|\le C\epsilon\,\mathbb E e^{-\mathrm{Bin}(j,\epsilon)}
 \le C\epsilon e^{-(1-e^{-1})\epsilon j}.
$$

Here we used $|b_i|\le C e^{-i}$. The Poisson generating function gives an expected absolute weight at most $C\exp(-c\epsilon L^4)$ for a discarded edge, since $1-e^{-(1-e^{-1})\epsilon}\ge c\epsilon$. As in F.1, apply Mecke to each chain, use this bound at its first discarded edge and a uniform constant at all others. All specified chain vertices lie outside the open edge intervals. Damping each time increment by $e^{-\lambda \Delta t}$ costs $e^{\lambda t}$ in total. Each free vertex then costs at most $8\pi C/\lambda^4$ on the full future cone. Choosing a fixed large $\lambda$ sums the series and yields

$$
 \mathbb E|F_t-F_{t,L}|\le C\exp(Ct-c\epsilon L^4). \tag{2}
$$

For $t$ large and $u\ge0$ we also have

$$
 \sup_a\Pr\{|F_t-a|\le u\}
 \le C(1+u)\epsilon^{-4}t^{-2/3}
       + C\exp(Ct-c\epsilon t^{4/3}). \tag{3}
$$

To see this, take the cutoff $t^{1/3}/10$ of F.1. In F.2–F.3 the first nonzero index is always zero, so a good triple asks for four empty open diamonds. The regions of triples, their occupancy tests, the unit intensity and the coin construction are independent of $\epsilon$. Thus (F2) gives $\mathbb E(1+M)^{-1/2}\le Ct^{-2/3}$ for the number $M$ of occupied groups, uniformly. In F.4 the mixed difference is $(\epsilon b_0)^4$. Consequently each eight-entry table has range at least $|b_0|^4\epsilon^4/4$. The extreme-pair coin and antichain argument in F.5 costs $C(1+M)^{-1/2}$ on an interval shorter than this range. Cover an interval of radius $u+1$ by $C(1+u)\epsilon^{-4}$ such intervals, average and use (2) at error one. This proves (3) without using any uniformity assumption on the constants of the fixed-weight theorem.

## 2. Two endpoints and many bends

First describe the endpoints in the original laboratory units. Write $w=(e_2+e_3)/\sqrt2$ and

$$
 n_\pm=\frac{R-1}{R+1}e_1\ \pm\ \frac{2\sqrt R}{R+1}w .
$$

Select the source minimising $t-n_+\cdot x$ and the receiver maximising $t-n_-\cdot x$. As in FIXED §2, the extreme corners are
$P_*=(-1/2,1/2,1/2,1/2)$ and $Q_*=(R+1/2,R-1/2,1/2,1/2)$.
At either end the inward score deficit is a positive linear combination of the four inward distances. Hence its cap of depth $K/r$ has volume $c_R(K/r)^4$ for fixed $K>0$ and large $r$.

Either cap being empty costs at most $2e^{-c_R K^4}$. Integrate the winning pair $P,Q$ in the caps by two-point Mecke, retaining the indicator that they win. The total mass before this indicator is $c_R^2 K^8$. At each insert the expected number of competitors within $r^{-5/4}$ in score is $O_K(r^4 r^{-3}r^{-5/4})=o(1)$ by the cap volume. We may therefore require a larger score gap from each competitor. Also require both inserts to be at least $r^{-6}$ from all their window faces. The probability that any original sampled endpoint violates this last bound is $O(r^{-2})$. For the pulse $f$ of FIXED the two local weights then obey $f(P)f(Q)\ge e^{-C\log^2 r}$, writing the receiver weight in its own local coordinates.

In the dilated rest frame of this pair, use the pure boost as in FIXED §3 and place the origin at $P$. The total proper duration is $T=2\sqrt R\,r+O_K(1)$. Use

$$
 n=2\lfloor T^{0.001}/2\rfloor,\quad D=T/n,\quad
 H=T^{0.34},\quad L=T^{0.27},\quad m=\lceil T^{0.006}\rceil .
$$

Take $n$ steps of time $D$ with spatial displacements alternately $+\sqrt{D^2-H^2}\,w$ and its negative. At each internal bend use a box of time and longitudinal half-widths $10^{-3}H^2/D$ and transverse half-widths $10^{-3}H$. For every choice of one mark per box, consecutive steps have squared proper durations in $[H^2/2,2H^2]$ by expansion, as in F.6. Each has one large null component of order $D$ and the other at most $C H^2/D$ along $w$.

All boxes are outside both windows. Indeed their centre at bend $j$ differs from the fraction $j/n$ along the segment $PQ$ only by a rest-frame displacement along $w$ of size at most $D$. The limiting boost is along $e_1$, and the actual boost differs by $O_K(1/r)$. In dilated laboratory coordinates the first spatial coordinate therefore lies between those of $P$ and $Q$ with margin at least $(R-1)r/n-O_K(1+D/r+H)$ at both ends. This tends to infinity, and the endpoints are within $O_K(1)$ of their respective inner faces in that coordinate.

Only $P$ can precede a mark in the first box, and only $Q$ can follow one in the last box. In fact the laboratory directions of the end steps differ from $n_+,n_-$ by $O_K(H/D+1/r)$, by boosting the two limiting null steps. In original units their time minus spatial length is $O_K(H^2/(Dr))=O_K(r^{-1.319})$. For a source competitor with score gap $g>r^{-5/4}$ its displacement $d$ from $P$ has Euclidean norm $O_K(g+1/r)$ by positivity of the deficit coefficients. For actual first direction $v$,

$$
 d^0-v\cdot\mathbf d\ge g-O_K((H/D+1/r)(g+1/r))\ge g/2 .
$$

The null coordinate on the left is nondecreasing on every future causal path. This excludes the competitor. Apply the same argument to the displacement from a receiver competitor to $Q$ at the last step.

## 3. Exposing the points

Truncate the full detector at $L$. The global error exceeds one in the raw reading with probability $o(1)$, uniformly. Indeed integrate over all endpoint pairs directly in the original process by Mecke and apply (2) to timelike pairs of duration at most $C_R r$. One can take a single deterministic cutoff $L=(2\sqrt R\,r)^{0.27}$ throughout, which we do from now on. It is comparable to $T^{0.27}$. The bound is $Cr^8\exp(C_R r-c_R r^{1.08-0.05})=o(1)$.

For the inserted pair the box volume is $V=(2\cdot10^{-3})^4H^6/D^2\asymp T^{0.042}$. Superpose background of intensity $1-\lambda/2$ and candidates of intensity $\lambda=2m/V=o(1)$, thinning candidates by fair coins. Reveal all positions and process labels, and reveal only the coins outside the boxes. In particular, the endpoint ranking is now known. By Chebyshev all boxes have at least $m$ candidates except at cost $O(n/m)$. The expected number of same-box candidate pairs within transverse distance $2L$ is $O(nm^2(L/H)^2)=o(1)$. On success any two candidates in one box have spacelike distance above $L$, since the time width is $o(L)$. Choose $m$ per box by position and expose all other coins.

For every adjacent pair of selected candidates, including the end steps with a prescribed endpoint, require the following two tests.

* The open step interval has empty tips. At either end the tip consists of points whose displacement from that end within the step, oriented forward, has large-direction null component below $4L$.
* The truncated point response has absolute value at least $T^{0.01}$.

No other hidden candidate lies in such a step interval, by same-box separation and time ordering. Thus the tests are measurable before exposing the remaining coins. As in F.7, bound the probability of failure on separation and correct endpoint ranking by counting all failing pairs before selection with ordinary independent coins elsewhere, dropping the ranking and separation indicators in the upper bound. Candidate Mecke insertion leaves a unit process inside the step. The fixed endpoints not used by the step lie outside its open interval.

For one step the combined tip volume is at most $CL^2(H^2/D)^2=O(T^{-0.098})$ by F.6, integrating transverse area at most $\pi u^+u^-$ in null coordinates $u^\pm=u^0\pm w\cdot\mathbf u$. For the response use (2) and (3) with $t\asymp H$, $u=T^{0.01}+1$. The exponential errors decay faster than any inverse power because $\epsilon\ge c_R T^{-0.05}$ and $4(0.34)/3-0.05>0.34$. The expected number of failing pairs is at most

$$
 Cnm^2\left(T^{-0.098}+T^{0.01+0.20-2(0.34)/3}+O(T^{-2})\right)=o(1).
$$

Indeed $nm^2=O(T^{0.013})$ and $0.013+0.01+0.20<2(0.34)/3$. This use of Mecke avoids conditioning a point response on the absence of better endpoints.

## 4. The coefficient that uses every box

On success the truncated raw sum is a polynomial in the hidden fair bits with degree at most one collectively in each box. A retained edge cannot contain two such spacelike candidates even including its endpoints, and distinct edges of a chain would order them.

Take the coefficient of one bit from each box. Every contributing chain must account for every chosen mark as a vertex or inside an edge, so the first and last marks force the two winning endpoints by §2. It cannot bypass a mark. Indeed, the edge would span the final piece of the incoming step and the initial piece of the outgoing step, or whole steps when jumping further. Empty tips give large null components at least $4L$ in opposite directions, with small components at most $CH^2/D$. For these future pieces $u,v$, interchanging signs as necessary,

$$
 (u+v)^2\ge(\sqrt{u^+v^-}-\sqrt{u^-v^+})^2
 \ge(4L-CH^2/D)^2>L^2
$$

by transverse Cauchy–Schwarz. Any causal extension only increases proper time. Hence the edge was discarded. Visiting all marks splits the sum into the product of the $n$ truncated point responses and the two pulse weights. Every such coefficient therefore has magnitude at least

$$
 K_0=e^{-C\log^2 r}T^{0.01n}.
$$

Subtract any real centre. Reveal one box at a time as in F.8. After $j$ boxes let $f_j$ be the fraction of coefficients using one bit per remaining box with absolute value below $K_j=K_0/4^j$. Initially $f_0=0$. Each next coefficient is a constant plus a sum of $m$ fresh bits times the previous coefficients in one row. If $s$ slopes have magnitude at least $K_j$, the chance of falling below $K_{j+1}$ in magnitude is at most $1-s/m+C/\sqrt m$. This is trivial at zero, follows by conditioning on all except one large bit when $0<s<m/2$, and follows by the antichain bound after complementing negative slopes when $s\ge m/2$. Averaging over rows gives $\mathbb E[f_{j+1}\mid\text{exposed information}]\le f_j+C/\sqrt m$. At the end there is one coefficient, so the conditional probability of landing within any radius strictly below $K_{n-1}$ is $O(n/\sqrt m)=o(1)$.

Now $\log K_{n-1}=0.01n\log T-O(n+\log^2 r)$ exceeds every fixed multiple of $\log r$ eventually. The reciprocal normalisation is at most $Cr^6$ since $h\ge1/r$. This covers the interval in (1) even after allowing one unit of raw truncation error. Integrate the uniform bounds at fixed $K$ over the inserted pair, then send $K$ to infinity to remove the empty-cap probability. This proves (1).

## What remains open

For powers $h=\ell^\alpha$, the [upper bound](PROOF.md) gives convergence in probability for $0<\alpha\le2/3$. The interval $2/3<\alpha<79/80$ remains undecided by these probability arguments. The [variance lower bound](LOWER.md) applies throughout that gap.
