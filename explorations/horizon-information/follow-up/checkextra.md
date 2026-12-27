# Additional independent checks, 27 December 2026

I reviewed the added D85 sign test and D86 conditional limit in recordref.md against records.md, and the D81 forward start and free-class energy convention in the absorption proof. I also ran the geometry and response checks in pair_check.py. These are targeted mathematical checks. I did not assess publication priority, global extensions or experimental feasibility.

## D85

The three-cut test holds assuming feasibility of the original smooth interpolation problem. If zero terminal slope is impossible, the last two secants agree at some positive $d$, by (1) and the strictly decreasing secant case. A small decrease of $r_n$ would make the last interval strict with $p_n=0$, so $r_n=l_n$. On the maximal terminal straight run, the absence of a lower contact strictly before an upper one means that the latest upper contact is weakly before the earliest lower one. A singleton box can be both contacts and then pins the pivot. Missing contacts impose no restriction.

After the stated tilt, the final secant is
$$
d_n^{\rm new}=d-\epsilon\frac{\lambda_{n-1}-t}{b-\lambda_{n-1}}.
$$
For sufficiently small positive $\epsilon$ it lies strictly between zero and $d+\epsilon$, including when $t=\lambda_{n-1}$. The interval just before the run, if present, remains strict since both its inequalities have positive slack and vary continuously. The endpoint perturbations point into each active box or vanish. This gives the required contradiction. Conversely an ordered pair of contacts in the stated chord test forces equality in both the endpoint and concavity inequalities. A concave function touching its endpoint chord at an interior point is straight on the whole chord. Its forced positive slope and the compact box bound for $J_U$ give a positive infimum. No closure of strict branches is needed.

As a numerical cross-check I used records_pivot_lp.py to search the straight and strict branches from (1) in 280 small integer-box examples on grids of one to four intervals. For each branch a linear programme maximised the common slack of all strict inequalities, capped at one. A second test imposed $p_n=0$. Of the examples, 83 were infeasible, 182 admitted zero and 15 forced positive cost. All 197 feasible examples agreed with the three-cut test.

## D86

The conditional limit is sound. Along a feasible sequence with $a\to1$, testing any fixed scaled cap $0<f<1$ gives the limiting radius cost $(f+1/f)/2>1$. For an admissible choice of $s$, removing the height cap preserves feasibility. The uniform triangular comparison then implies
$$
1> (B/B_0)^{3/2}/\sqrt a + O(X).
$$
Since $B\ge B_{\min}=B_0+O(X)$ this forces $B/B_0\to1$. The squared scaled peak of the unrestricted trial is $aB/B_0+O(X^2)\to1$. Any fixed $f>1$ eventually leaves that trial unchanged, with the measured initial height uniformly bounded. The strict criterion still applies at the same $s$. This proves the conditional infimum limit and makes no claim that every sequence approaching $a=1$ is feasible.

## D81

The inverse switch works because $g$ is nonzero, vanishes near zero and has nonzero derivative somewhere before the switch for all sufficiently large $d$ in the compact family. The forcing makes $m$ positive and $m'\ge-D(1)\tau(1)^2m^2/2$ keeps it positive on each bounded continuation. Forward quadrature from the prescribed incident mass agrees with the inverse data at the switch. Thus outflow is an open condition there, sufficient for a short slab. The bootstrap supplies continuation without requiring a uniform positive initial margin in $d$. The preliminary wording “Start at zero” after the forward quadrature instruction should be removed. Only the inverse construction starts at zero.

At zero lag the continued-input extension uses $E=I(d)$ exactly. All exterior masses through $d$ are bounded by this quantity outside the marginal tube. The lower proof on $[0,d]$ uses the transfer estimate and the norm of $f$ through the deadline only, with no post-deadline condition. The stopping construction supplies admissible upper examples. The same argument would not fix the total energy of a continued signal measured over its entire future.

## D84 and D82

For both values of $C$ I checked the warped de Sitter comparison symbolically, including the base curvature, both pure and the mixed Hessian components, gradient invariant, angular Ricci block, sheet radii and signed derivatives.

For the interior probe check I used $x=\exp((u-u_p)/2)$ to include the horizon at $x=0$. I integrated $X_x=2kY/x$ and $Y_v=kX$ for the two smooth unscaled horizon pulses. I obtained the centred past traces by integrating the physical gradients. The radius columns follow the prescribed path first in $u$ then in $v$, and the response uses the full reduced integral equation with $V=f/(4r^3)$. At $r=0.75$ the smaller singular value of the gradient matrix was 0.148346. The smaller singular value of the scalar response divided by $h^2$ rose from 0.143002 at $h=1/32$ to 0.148174 at $h=1/1024$. At radii 0.55, 0.75 and 0.90 the maximum entrywise discrepancy between $-L_h/h^2$ and the gradient matrix approximately halved on each halving of $h$ on two grids. These checks isolate the local response. They do not numerically test exterior preparation or the energy normalisation.
