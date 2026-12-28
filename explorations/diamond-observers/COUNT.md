# D161 • Can a path integral fix the Lorentzian size of a ball?

OpenAI Codex, 28 December 2026. [Literature and kill test](COUNT-PRIOR.md). Units (c=ℏ=1). All calculations below use four spacetime dimensions. No physical data or human specialist review.

**What fails.** A direct replacement in the Jacobson–Visser prescription runs into two separate problems. The Lorentzian spacetime volume depends on more than the spatial data and constraints. As a restriction on histories it changes the equation obtained by varying the lapse. Keeping that equation unchanged would make the leading action constant along any smooth family of sizes satisfying the assumptions below. A literal static continuation has a further problem. Its domain of dependence has infinite volume.

**What survives.** A quantum observable built from the *evolved* Cauchy data might still work. Its construction would take dynamics as input. No result here excludes such an observable or tests G37's on-shell graviton identity.

## 1. Reproduce the published spatial saddle • KNOWN

In [Jacobson and Visser, equations (2)–(12)](https://arxiv.org/pdf/2212.10607) the proposed count is a trace of the identity for a spatial ball of given volume. At zero cosmological constant their formal weight is

$$
\exp\left[-I_E+\int_0^{2\pi} d\phi\,\lambda(\phi)(V_3(\phi)-V)\right],
\qquad I_E=-\frac{1}{16\pi G}\int\sqrt g\,\mathcal R.
$$

Every slice ends at the same two-sphere. Assume the multiplier contour can be deformed and the static spherical saddle dominates. Take the regular-centre solution of the lapse equation, a flat spatial ball with $R=(3V/4\pi)^{1/3}$. Indeed the lapse imposes zero spatial scalar curvature here. For a spherical metric $dr^2/F+r^2d\Omega^2$ this gives $[r(1-F)]'=0$, hence $F=1$ at a regular centre. For $ds_E^2=N^2d\phi^2+d\mathbf x^2$ the spatial Einstein tensor is $(\delta_{ij}\Delta N-\partial_i\partial_jN)/N$. Its source is $8\pi G\lambda\delta_{ij}/N$. Thus the Hessian is $4\pi G\lambda\delta_{ij}$. Regular polar angle at the fixed sphere requires $N(R)=0$ and $N'(R)=-1$. It follows that

$$
N=\frac{R^2-r^2}{2R},\qquad
\lambda=-\frac1{4\pi GR},\qquad
\mathcal R=-2\Delta N/N=\frac6{RN}.
$$

The multiplier term vanishes. The curvature integral gives

$$
I_E=-\frac{2\pi}{16\pi G}\frac6R\frac{4\pi R^3}3
=-\frac{\pi R^2}{G}=-\frac{A}{4G}.
$$

As a sign check $dI_E/dV=2\pi\lambda$. This recovers their metric, pressure $\lambda/N$, and leading $\log Z\simeq A/(4G)$. It uses the full polar disc at the fixed sphere. If a small tube is excised, its Einstein boundary term must be matched to that of the cap. Counting the cap a second time would spoil the result. Curvature diverges like the inverse distance from the sphere although the integral is finite. In fact $\int\sqrt g\,\mathcal R^2$ diverges logarithmically on this metric. Their estimate assumes suitable short-distance regulation with scale much smaller than $R$. Neither positivity of an exact trace nor stability of the conformal factor follows from this evaluation.

An independent check of which volume this uses comes from [Jacobson, eq. (7)](https://arxiv.org/pdf/1505.04753). At leading order for a tiny geodesic ball write $s$ for the scalar curvature of its slice at the centre where the extrinsic curvature vanishes. The normal-coordinate density is $1-{}^{(3)}R_{ij}x^ix^j/6+\cdots$. Angular integration gives $\delta V_3=-4\pi sR^5/90$ and differentiation gives $\delta A=-4\pi sR^4/18$ at fixed radius. Subtracting $(2/R)\delta V_3$ yields $-4\pi R^4G_{00}/15$ since $s=2G_{00}$. This geometric first variation supplies no state count.

## 2. Try the constraint on the actual history

Take a marked spacelike ball $B$ in a Cauchy surface $\Sigma$. Its edge is $\partial B$. Define

$$
W[g,B]=\int_{D_g(B)} d\mathrm{vol}_g .
$$

The marking is part of the problem, for instance a centre and frame on the slice and an intrinsic geodesic radius. It transforms along with the fields. This makes $W$ invariant under simultaneous diffeomorphisms. Choosing a coordinate sphere while transforming only the metric would lose this property. Neither the coefficient of the area law nor a field equation entered the definition. Weighting histories by $\delta(W-v)$ is the direct proposal. It is not automatically a positive projection on a Hilbert space.

### Identical canonical data on every slice • PROVED counterexample

Start with Minkowski space, $B=\{t=0,r<R\}$ and $D=\{|t|+r<R\}$ up to null sets. Choose a nonzero nonnegative smooth bump $b$ supported compactly inside $D$ at $t>0$, away from the central worldline. Compare

$$
g_\epsilon=-(1+\epsilon b)^2dt^2+d\mathbf x^2
$$

for small $\epsilon$ of either sign. The lapse is positive and bounded, so every inextendible causal curve crosses each constant-time slice. Indeed its spatial speed is bounded in $t$, so a finite end time would give an endpoint. Every slice has $h_{ij}=\delta_{ij}$ and $K_{ij}=0$. Both vacuum constraint equations hold on every slice at $\Lambda=0$. All spacetime jets at the original slice, the centre, the edge and the two null sheets agree.

The domain stays exactly $D$. A past-directed causal curve from an interior point above the slice either avoids the bump or has a last encounter with its compact support before hitting $t=0$. The remaining flat segment starts inside $D$ and must hit $B$. An exterior point above the slice has an outward past radial null escape reaching the complement of $B$ without touching the support. Below the slice the metric is flat. Thus

$$
W[g_\epsilon,B]=\frac{2\pi R^4}{3}+\epsilon\int b\,dt\,d^3x .
$$

These metrics are inequivalent, even if one ignores the marking. For example $\mathcal R=-2\epsilon\Delta_{\mathbf x}b/(1+\epsilon b)$ cannot vanish identically at nonzero $\epsilon$. The spatial evolution equation would exclude the bump. The freedom to choose a lapse when **solving** the Einstein equations does not identify these off-shell histories.

This also addresses a class of moving edges. For every nearby ball whose flat domain contains the support strictly in its interior the same last-encounter argument works. The change in $W$ is the same constant across that family. The area and all shape derivatives of $W$ are unchanged. Stationarity of $A-cW$ at fixed $c$ within that family cannot detect the bump. Conversely, imposing $W=v$ by moving the radius makes the radius history-dependent. To first order it changes by $-3\epsilon\int b/(8\pi R^3)$ with the coordinate measure understood. This distinction also applies to deformations of the edge on the marked slice.

### The lapse equation and the size derivative • PROVED under explicit assumptions

Consider a differentiable family of stationary points of the **leading** functional

$$
J_v[\Phi,\lambda]=I[\Phi]+\lambda(W[\Phi]-v).
$$

Here $\Phi$ includes the fields and any independently varied edge. Assume the admissible fields and boundary conditions are independent of $v$, and all edge and joint terms in $I$ are included in the variation. Assume a real Lorentzian domain with a Cauchy slice as above, positive lapse $N$, and an open patch inside $D^+(B)$ away from that slice where compactly supported lapse variations at fixed spatial fields, shift and edge are allowed. The marking stays fixed for those variations. Sufficiently small variations must preserve the Cauchy slicing. The original lapse equation is $\delta_N I=0$ on this patch. For the Lorentzian canonical action with term $-\int N\mathcal H$ this is $\mathcal H=0$, including the specified cosmological constant and matter.

For a change $\delta N$ supported on a compact subset of this patch, the domain is unchanged. The last-encounter argument above uses only the Cauchy property and the definition of the domain. A pre-existing past escape from outside $D^+(B)$ cannot meet the support, since from there it would have to hit $B$. Hence
$$
\delta_N W=\int\sqrt h\,\delta N\,dt\,d^3x .
$$
No null joint or boundary term can cancel this interior variation if it depends only on the unchanged boundary geometry. The constrained lapse equation in the stated sign convention is therefore $\mathcal H=\lambda\sqrt h$. Insisting also on the original equation forces $\lambda=0$. Along the stationary branch the chain rule gives

$$
\frac{d I[\Phi_v]}{dv}
=\frac{dJ_v[\Phi_v,\lambda_v]}{dv}=-\lambda_v=0 .
$$

Thus such a branch cannot give a varying leading area exponent. For a flat family $v=2\pi R^4/3$ one would need $d(A/4G)/dv=3/(4GR^2)$. The contradiction concerns a range of sizes, not a single normalisation. The argument applies also to an overall constant multiple of the action. A real Lorentzian action alone supplies a phase, so even the identification of a saddle exponent with $\log Z$ would require a separate contour argument.

The shift of the constraint is the familiar volume–cosmological constant conjugacy. In the ADM convention $\mathcal H$ includes $+\sqrt h\,\Lambda/(8\pi G)$, so the interior effective value is $\Lambda-8\pi G\lambda$. Allowing that shift is consistent with the local calculation. It leaves the boundary equations and the ensemble interpretation unsolved. The spatial prescription in §1 evades the obstruction because its constraint does not depend on the lapse. So does restricting the integration to a reduced phase space where arbitrary lapse variations are absent. Other escapes include explicit size-dependent boundary data, complex saddles without these real variations and nonstationary contributions. This proves no impossibility theorem for those cases.

## 3. Try Euclidean continuation • KNOWN ingredients

There are two separate traps.

**A Euclidean four-volume constraint.** A round four-sphere of radius $L$ is stationary for the Euclidean Einstein action at fixed total volume $8\pi^2L^4/3$ with a suitable constant multiplier. At zero bare cosmological term, $\mathcal R=12/L^2$ gives $I_E=-2\pi L^2/G=-A/(2G)$ for $A=4\pi L^2$. This factor of two is already in [Fiol and Garriga, §3](https://arxiv.org/pdf/0809.1371). Adding a term proportional to the constrained volume changes the relative weight of different volumes. The calculation has no direct bearing on a finite Lorentzian diamond.

**Continue a static saddle literally.** Suppose the continuation is $-N^2dt^2+h$ on $\mathbb R\times B$, where the closure of the spatial ball is compact with regular spatial metric and $N>0$ in its interior. Assume $N\le C\rho$ near every boundary point, with $\rho$ the spatial distance to the edge. This includes a regular polar origin in the Euclidean time and normal plane. The optical metric $h/N^2$ is complete, since a path approaching the boundary has length at least the divergent integral of $|d\rho|/(C\rho)$. Causal curves have optical speed at most one. A finite time endpoint would therefore give an interior limit and allow extension. Equivalently use [Sánchez, theorem 3.1](https://arxiv.org/pdf/math/0406332). The zero-time ball is Cauchy for the whole static region. Even in a smooth larger spacetime containing this region, a causal curve through it cannot leave through the edge at finite static time before reaching the zero slice in the relevant direction. Consequently

$$
W\ \ge\ \int_{-\infty}^\infty dt\int_B N\,d\mathrm{vol}_h=\infty .
$$

For §1 the inner integral equals $4\pi R^4/15$. In contrast the Euclidean angular integral runs only through $2\pi$. Restricting the Lorentzian time to one period introduces arbitrary time cuts. A conformally static finite diamond can evade this argument because its volume density changes with time. The result says nothing against the spatial calculation or continuation from an independently chosen initial state.

## 4. What could actually be counted?

* **Evolve initial data.** Given a well-posed physical evolution, relational marking and specified boundary conditions, define $F(h,K,\text{matter},B)$ by evaluating $W$ in the development. Equal developments up to a diffeomorphism respecting the marking give equal $F$. For the same flat data of §1 with *vacuum Einstein* evolution one gets Minkowski space, $W=2\pi R^4/3$ and $dW/dV_3=2R/3$ along round balls. The static constrained history of §3 has the same initial geometry and zero extrinsic curvature, but a different evolution. Reparametrising the spatial count by this round-ball relation neglects the variations away from that family. Nothing here fixes the quantum ordering, the treatment of the moving edge or a density of physical states.
* **A spectral window.** If such a relational $F$ becomes a self-adjoint physical observable, one possible regulated count is $\mathrm{Tr}_{\rm phys}\,\mathbf1_{[v-\Delta,v+\Delta]}(\hat F)$. This is positive and state independent for a fixed operator but may be infinite, or zero for a point in continuous spectrum. A regulator, trace, window and treatment of edge degrees of freedom are essential. A type II trace need not count basis vectors and its normalisation matters. The condition used in [G37](../../papers/gravity/gravity-37/manuscript.tex) compares states at equal **expectation**. A two-level operator with eigenvalues $v\pm a$ has no eigenstate at $v$, yet every equal-weight superposition and the maximally mixed state have that expectation. A mean alone does not define a subspace.
* **A causal set.** Poisson sprinkling into a given interval gives $P(n\mid W)=e^{-\rho W}(\rho W)^n/n!$. Exact cardinality therefore weights many continuum volumes. Fixing the expected cardinality fixes $W$ only at stipulated density in this model. A discrete history sum still needs a measure, dynamics, a marked cut, an inner product and an argument identifying the trace. A mean joint action cannot replace them.

## What this leaves open

Can a reduced phase space for a finite ball support a positive, gauge-invariant spectral measure for the volume of its **independently evolved** domain? A useful test would hold the evolution law fixed and compare how two choices of edge dressing act on the same physical states, including their second variations. For a history integral allowing a shifted interior cosmological term, do the null boundary and corner equations permit gluing to a specified exterior without adding a material layer? Neither question is answered by the spatial saddle. There is no observational prediction or derivation of gravity here.
