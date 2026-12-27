# D101. Numerical attacks before proof

**Failure criteria, recorded before testing.** Try to retain a fixed fraction
of the matched fringe per incident trial with one or two measured soft modes
and a fixed angular rank. Count every outcome. Allow complex linear combinations
of the cloud modes, measurement outcomes in excess of the mode count and a
separate comparison for each outcome. A persistent plateau as both the band
parameter and the angular resolution grow would challenge any divergent rank
requirement. A plateau on a *fixed* finite list of axes would not.

Check whether very few modes already change the scale seen without a soft
measurement. Compare a measurement learnt on finite clouds with explicit
quadrature measurements using smooth modes. Vary resolution independently
of the band and check full access and zero access as controls. Treat any
successful construction as a lower bound on achievable performance. A failed
search for better choices cannot upper bound the optimum.

## NUMERICAL. A handful of angles gives a misleading answer

Run `OPENBLAS_NUM_THREADS=1 python attacks.py` with NumPy and SciPy.
Use the spin-two intensity in [PACKET](../d94/PACKET.md) and combine
antipodes, which have identical displacements. The density of
$z=|n_z|$ on $[0,1]$ becomes
$P(z)=2.5[((1+z)/2)^4+((1-z)/2)^4]$.
Take the one-particle Gram matrix $G_{ij}=a[1/2-h(x_{ij})]$.
It gives the required exponential overlap and has diagonal $a/2$.

For $N$ Fibonacci axes, factor $G=XX^*$ and use $XQ$ as accessible
amplitudes with $Q^*Q=I_m$. Compute coherent overlaps separately in
the accessible and residual modes. For the accessible overlap matrix $B$,
use $B^{1/2}U$ as amplitudes of the measurement outcomes, $UU^*=I_N$.
Weight each column by square roots of the incident probabilities. Multiply
its outer product entrywise by the residual overlap. Sum the top $r$
eigenvalues of each such **unnormalised** matrix over all outcomes.
Check the sum of the matrices against the original angular state and the
score against a separate singular value calculation. Full access gives 1
to within $10^{-12}$ at $a=1$.

Search over $Q$ by finite differences with QR orthogonalisation and
update $U$ by polar decomposition. One real mode used $N$ outcomes,
one complex or two real modes used $2N$. These are achieved scores
from a local search, with no guarantee of optimality. Low digits can
vary with the eigensolver.

| Axes | $a$ | $r$ | No access | One real | One complex | Two real |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 1 | .466 | .609 | .653 | .783 |
| 8 | 20 | 1 | .276 | .742 | .891 | .974 |
| 8 | 200 | 1 | .276 | .984 | 1.000 | 1.000 |
| 16 | 2 | 1 | .441 | .555 | .550 | .679 |
| 16 | 20 | 1 | .147 | .498 | .674 | .872 |
| 16 | 20 | 2 | .276 | .707 | .817 | .955 |
| 16 | 200 | 1 | .147 | .793 | .997 | 1.000 |

The near-perfect recovery at large $a$ is easy to misread. Only a
finite list of axes has to be distinguished. Increasing $N$ already
costs a substantial fraction at $a=20$.

## NUMERICAL. Continuous angles and continuous outcomes

Use the two real quadrupole coordinates
$L=\sqrt{5a/4}\,z(n_x,n_y)$ on representatives with $n_z=z$.
The coefficient was checked by integrating the degree-two Legendre
component of $G/a$. Compare two ideal measurements with outcome $y$.

* For two real modes measure the displaced quadratures by homodyne.
  Each coordinate has independent Gaussian noise of standard deviation
  $\sigma=1/2$ around $L$.
* For one complex mode use amplitude $(L_1+iL_2)/\sqrt 2$ and
  heterodyne, rescaling the outcome to $\sigma=1$. Retain the residual
  phase. After centring the phase at $y$, the real kernel includes
  $\cos[(u_1v_2-u_2v_1)/2]$, with $u=(L-y)/\sigma$ and
  $v=(L'-y)/\sigma$. The overlap magnitudes for these two measurements
  are $\exp[-ah(x)+|L-L'|^2/2]$ and $\exp[-ah(x)+|L-L'|^2/4]$
  respectively.

Use the $L$ plane with Lebesgue measure, transferring the angular
density with Jacobian $d^2L=(5a/4)z(2z^2-1)\,dz\,d\phi$ on
$z\ge .8$. Compress each plane comparison to this cap, where the
coordinates are unique. This gives a contraction. The cap contains
about 41% of the incident mass. All other angles contribute zero and
stay in the denominator. Integrate over every $y$.

The rank-one comparison uses the square root of the Gaussian likelihood
as its plane wavefunction. The script also includes total Hermite degrees
up to one and two (ranks 3 and 6). For the growing rank use flat,
normalised square cells in $[-2,2]^2$ in $u$ coordinates,
$k=\mathrm{round}(\sqrt{\ln a})$ cells per side. The reported
fraction is relative to the entire matched fringe.

| $a$ | One complex, rank 1 | Two real, rank 1 | Cell rank | One complex, cells | Two real, cells |
|---:|---:|---:|---:|---:|---:|
| 20 | .0508 | .1532 | 4 | .0887 | .1879 |
| 200 | .0374 | .1231 | 4 | .0724 | .1723 |
| $10^4$ | .0247 | .0871 | 9 | .0970 | .2099 |
| $10^8$ | .0138 | .0516 | 16 | .0965 | .2110 |
| $10^{16}$ | .0075 | .0288 | 36 | .1101 | .2278 |
| $10^{32}$ | .0039 | .0154 | 81 | .1228 | .2417 |

Four independent scrambled Sobol runs of $2^{17}$ points each gave
estimated standard errors below .0001 for the columns shown. The first
axis and measurement outcome were sampled before the second axis. The
large-$a$ calculation uses coordinate differences to avoid subtracting
almost equal unit vectors. As separate checks, direct angular quadrature
with the Gaussian outcome averaged out agreed within .00003 at $a=20,200$
for rank one. Uniform sampling of a cell and both points in that cell,
using explicit axes, agreed within .00003 at $a=200,10^8$ for the cell
comparisons. These are numerical checks, without rigorous error bars.

The smooth one-mode strategy makes logarithmic rank worth testing.
Neither the limited families of comparisons nor the finite optimisations
exclude fixed rank for a different band-dependent strategy. These artificial
band parameters test the model only. No aperture or duration was imposed.
