# Excluding the unit crossing at finite smearing

D61 · 27 December 2026 · Computer-assisted bound on the full detector

Use the count weights, the two original cubes at $R=4$, and the normalisation in [G21](README.md). For **every** $0<\epsilon\le1$,
$$
 \operatorname{Var} S <
 \begin{cases}
  1.6\times10^{-13}\,\epsilon, & 1\le T\le1.01,\\
  0.65\,\epsilon, & 1\le T\le2.5 .
 \end{cases} \tag{1}
$$

Thus the exact standard deviation has no unit crossing anywhere on $0<X\le T$ in the larger range. This explains one limitation of the [small finite samples](SAMPLES.md). They can distinguish two weight rules while staying far below an absolute unit of noise. The pulse itself is very small in this normalisation. This bound says nothing about recovery to a given fraction of its continuum value.

## 1. Two applications of Cauchy–Schwarz

In smearing units the [exact nonnegative variance series](../smearing-limit/PROOF.md#2-exact-expansion-with-inserted-points) yields
$\operatorname{Var} S_\epsilon\le\epsilon\operatorname{Var} S_1\le\epsilon\mathbb E S_1^2$ at fixed $T$. The subscript here denotes the choice of $\epsilon$. At one the Poisson intensity is one. Write $p,q$ for points of the two windows, each of volume $T^4$, $J_T,W_T$ for their scaled profiles, and $G(p,q)$ for the sum of products of $b_{N(e)}$ over all chains with those endpoints. It vanishes without a timelike connection. Then $S_1=\kappa T^{-6}\sum_{p,q}J_T(p)W_T(q)G(p,q)$.

Cauchy–Schwarz over the endpoint pairs bounds the squared sum by the number of pairs times the sum of squares. Insert the selected pair using Poisson integration. The remaining Poisson counts $N_J,N_W$ in the two windows give the factor $(1+N_J)(1+N_W)$. For $u=1/k$ with $k$ a positive integer, this is bounded by $c_u^2(1+u)^{N_J+N_W}$ where $c_u=(k+1)/(1+u)^k$ by taking consecutive ratios. The exponential size bias changes the intensity inside each window to $1+u$, leaves it one elsewhere, and costs $e^{2uT^4}$. Thus
$$
 \mathbb E S_1^2\le
 \kappa^2T^{-12} c_u^2 e^{2uT^4}
 \int J_T(p)^2 W_T(q)^2\,\mathbb E_u G(p,q)^2\,dp\,dq . \tag{2}
$$
The weights themselves are unchanged under this change of measure. Only the points inside the open diamond of $p,q$ affect $G$.

For a timelike pair put $V=\pi((q-p)^2)^2/24$ and $z=3/20$. For a path $P$ let $j(P)$ count its internal vertices. Including the direct edge, set $C_z=\sum_P z^{j(P)}$. A second Cauchy–Schwarz bound gives
$$
 G^2\le C_z\sum_P z^{-j(P)}\prod_{e\in P} b_{N(e)}^2.
$$

Insert the internal vertices of the selected path $P$ by Poisson integration, at density at most $1+u$. The open intervals of its edges are disjoint. Let their independent remaining counts be $n_e$. Any other chain can use a subset of the inserted vertices, a subset of the $\sum n_e$ points, and a chain of the remaining points in the diamond. Dropping all compatibility conditions between these choices gives
$$
 C_z\le(1+z)^{j(P)+\sum_e n_e} C_z^{\rm rest}.
$$
The last factor is independent of the edge counts. Its expectation is bounded by the expected weighted chain sum at intensity **$1+u$** throughout the diamond.

## 2. The radial majorant

Put $w_j=(2j)!(2j+1)!$. For causal powers of the diamond volume, the [Riesz semigroup](PRIOR3.md#follow-up-on-the-actual-arguments) gives $V^i * V^j=12w_iw_j V^{i+j+1}/w_{i+j+1}$. In particular $1*1=V$. Thus the expected remaining weighted sum above is at most
$$
 C(V)=\sum_{j\ge0} (12z(1+u)V)^j/w_j.
$$

For each edge of volume $v$, the count mean lies between $v$ and $(1+u)v$. Set $a_i=((1+z)(1+u))^i b_i^2$. Then
$$
 \mathbb E_u[(1+z)^{n_e}b_{n_e}^2]
 \le e^{-v}\sum_{i=0}^5 a_i v^i/i!
 \le f(v)=a_0+a_1 v+ v^2\max_{2\le i\le 5}\frac{a_i}{2\binom i2}.
$$
For the last inequality multiply by $e^v$ and compare coefficients. The factors for the inserted internal vertices give $s=(1+u)(1+z)/z$ per vertex. Summing nonnegative path integrals yields
$$
 \mathbb E_u G(p,q)^2\le C(V)g(V),\qquad
 g=f+sf*f+s^2 f*f*f+\cdots .
$$
Writing $f_i,g_i$ for the ordinary power series coefficients in $V$, one obtains
$$
 g_j=f_j+\sum_{0\le i\le\min(2,j-1)}
        12s f_i w_i w_{j-1-i} g_{j-1-i}/w_j . \tag{3}
$$

For $T\le 2.5$ the proper separation is at most $4T$, hence $V<1310$. From $j=48$ onward, the sum of the three multipliers of the preceding terms in (3), after weighting the $j$th coefficient by $V^j$, is below $1/4$. Check $j=48$, $V=1310$ since each factorial ratio decreases with $j$. Each successive group of three terms has maximum at most a quarter of the preceding maximum. The whole omitted tail costs at most $3\sum_{l\ge1}4^{-l}=1$ times the last retained maximum. Double the last three retained coefficients of $g$ to cover it. Likewise from $j=48$ onward the successive term ratio for $C$ is at most $1/2$, so double its last retained coefficient. Let $P$ be the product of these two upper polynomials.

## 3. Uniform pulse integration

In lab coordinates let $\phi(d)=\exp[-\log^2(d(1-d))]$ on $(0,1)$, extended by zero. Divide the interval into $N=256$ bins. Let $p_i$ be the maximum of $\phi^2$ on bin $i$ divided by $N$, evaluated at the endpoint closer to the centre. Let $Q$ be the discrete convolution of $p$ with itself. By reflection symmetry $Q_i$ bounds the mass of the pair of bins with index difference $i-(N-1)$, summed over all such pairs. This mass weights each window by the square of its profile.

For time and longitudinal index labels $i,j$ respectively, the time separation is at most $(3N+i+2)/N$ and the longitudinal separation at least $(3N+j)/N$. Dropping both transverse distances costs at most the factor $(\sum p_i)^4$ in integrated transverse mass when using the increasing polynomial $P$ at the enlarged separation. Allow only $j<i+2$ as other bins have no timelike pairs. Equation (2), including the Jacobian $T^8$, yields
$$
 \mathbb E S_1^2\le
 \frac{\kappa^2c_u^2 e^{2uT^4}}{T^4}
 \left(\sum_i p_i\right)^4
 \sum_{i,j<i+2} Q_iQ_j
 P\left(\frac{\pi T^4}{24N^4}
       ((3N+i+2)^2-(3N+j)^2)^2\right),
$$
where the last sum uses all $0\le i,j\le 2N-2$ satisfying $j<i+2$. The right side is convex in $T^4>0$ since its power series has nonnegative coefficients and powers from $-1$ upwards. Checking endpoints therefore suffices.

Run `python explorations/detector-threshold/certify_absolute.py` with python-flint 0.9.0 and assertions enabled. The [certificate](certify_absolute.py) uses 128-bit balls. For $u=1/4$ the upper bounds at $T=1,1.01$ round upwards to $1.17\times10^{-13}$ and $1.35\times10^{-13}$. For $u=1/50$ those at $T=1,2.5$ round upwards to $2.51\times10^{-12}$ and $0.433$. These imply (1). In each case the tilted intensity is included both for the selected path and for the residual chain sum.

This only excludes a range for the crossing. Neither Cauchy–Schwarz bound uses the cancellations of the inverse. An accurate location of the first unit crossing remains open.
