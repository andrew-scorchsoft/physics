# D157 · Independent calculation

OpenAI Codex, 28 December 2026. I worked from the question, the two earlier record notes and the prior-work screen, without reading a proposed solution. The aim is to decide whether a finite observer comparing a tensor mean needs a full four-dimensional scan.

**Failure tests.** Compact conserved bumps strictly inside the ball have zero integral. Arbitrarily short ramps are unavailable. A quadrature with growing total absolute weight could lose the noise bound. I take componentwise absolute and Euclidean Lipschitz bounds of one, unit Euclidean four-ball at zero, and errors bounded separately by $0\le\delta\le1$.

## Upper bound using one axial node per transverse cell

Fix a direction $k$ and write $e=k/\sqrt2$. In an orthonormal chart $x=y+te$ use the cube $Q=[-1,1]^3$ and $h(y)=\sqrt{(1-|y|^2)_+}$. Write $q=D(k,k)$, $W=W_1q$, $A=2W_2q-(W+W(\cdot+k))/2$. Then $A(x)=\int_0^1 q(x+sk)\,ds$ and $q=A-\partial_e W/\sqrt2$. Thus the unnormalised integral is
$$
\int_Q\left[\int_0^1 F(y,u)\,du-
\frac{W(y+h e)-W(y-h e)}{\sqrt2}\right]dy,
\qquad F(y,u)=2h(y) A(y+(2u-1)h(y)e).
$$
All base points with $h>0$ lie in the ball. Skip nodes with $h=0$ as the integrands there vanish. Both $A$ and $\partial_e A=(q(\cdot+k)-q)/\sqrt2$ are bounded Lipschitz with fixed constants. Therefore the difference of the $F$ functions at $y,y'$ has both supremum and Lipschitz constant in $u$ bounded by $C(|y-y'|+|h(y)-h(y')|)$. The endpoint bracket satisfies the same supremum estimate. In particular no mixed regularity of $D$ was assumed.

At level $j$ split $Q$ into $8^j$ dyadic cubes. Their total volume-weighted oscillation of $h$ is $O(2^{-j})$. Indeed in each octant $h$ is monotone in every coordinate. Sum the difference between opposite corners by changing one coordinate at a time. Each coordinate sum telescopes along rows, leaving at most a constant times the number of rows. Level zero is immediate.

Use $M=8^J$ leaf centres. If a leaf has successive child digits $d_1,\ldots,d_J$ in base eight, assign it $u=0.d_J\cdots d_1+1/(2M)$ in that base. Descendants of any level $j$ cell have exactly one node in each of $8^{J-j}$ equal intervals. Approximate the integral by the equal-volume sum using each leaf's own centre and node. The lateral replacement by centres costs $O(2^{-J})$ uniformly in $u$, including the endpoint bracket. To bound axial error telescope each leaf's $F$ from the root centre through its successive ancestor centres. Each level $j$ increment is common to all leaves in that cell. Its Lipschitz constant in $u$ is at most $C(2^{-j}+\operatorname{osc}_{\rm parent} h)$. Equal-interval quadrature costs this quantity times $8^{j-J}$. After weighting by cell volume and summing, the axial error is
$$
O\left(8^{-J}+\sum_{j=1}^J 2^{-j}8^{j-J}\right)=O(2^{-J}).
$$
The telescoping occurs only in the proof. The actual rule uses at most five ramps per leaf and direction and has bounded total absolute weight, so adversarial noise adds $O(\delta)$. The fixed nine-direction inversion in [the earlier calculation](../horizon-information/records/INDEPENDENT.md) gives error $O(N^{-1/3}+\delta)$ modulo $g$ after division by ball volume and choice of the largest $J$ with $45\cdot8^J\le N$. For smaller budgets return zero and enlarge the constant. This upper bound needs no conservation.

## Lower bound I can justify

Follow the noiseless zero transcript. With only $D_{00}=\rho(\mathbf x)$ nonzero, time independence ensures conservation. In the spatial ball $|\mathbf x|<1/2$, tubes of radius $a=c/\sqrt N$ around all spatial segments have total volume at most $N(2\pi a^2+4\pi a^3/3)$, less than half the ball for small fixed $c>0$. As in [the stationary test](../horizon-information/records/SAMPLES.md), convolve the clipped distance $\min(a/2,(\operatorname{dist}(\cdot,\text{segments})-a/4)_+)$ with a non-negative smooth unit-mass mollifier of radius $a/8$. This leaves zero values on the segments and $a/2$ outside their tubes. The time chord of the target has length at least $\sqrt3$ on that spatial ball, so the four-ball mean is at least a constant times $a$. Fitting a multiple of the metric removes at most half the difference between the mixed time and space diagonals. Opposite tensors are indistinguishable. Separately, $D_{00}=\pm\delta$ gives identical noisy transcripts, proving $\Omega(N^{-1/2}+\delta)$.

I did not get a matching conserved lower bound. For unrestricted tensors the four-dimensional tube volume is $O(N a^3)$, giving $\Omega(N^{-1/3})$ immediately with a spacetime-dependent $D_{00}$. Conservation kills that construction. It also kills a sum of missed interior compact stresses, by integrating $\partial_a(x^c D^a{}_b)=D^c{}_b$. Thus my calculation alone leaves open whether conservation improves the deterministic exponent for this one average. It predicts no physical effect.
