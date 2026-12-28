# How well do finitely many balls test Einstein's equation?

D165 · 28 December 2026. The all-ball theorem uses more information than any finite list supplies. Here is an experiment where one can specify exactly which equation is tested and give matching rates. [Independent point proof](BLIND.md) · [Smooth resolution and transfer](TRANSFER.md) · [Prior work](PRIOR-ADS.md).

## The test

Use Poincaré AdS in $d+1$ dimensions with radius one, $d\ge2$, signature mostly plus and $E=G-d(d-1)g/2$. Fix boundary coordinates and spatial warp factor. Compare the vacuum boundary record with the trial metric

$$
 g_\lambda=z^{-2}[(1+\lambda a(z))dz^2+\eta_{ij}dx^idx^j].
$$

Take $a$ smooth, zero near zero, and cut it off smoothly beyond $z=1$. On the measured range $0<z\le1$ put $x=z^2$, $q(x)=z^{-d}a(z)$. Write $\delta$ for differentiation at $\lambda=0$. These are trial metrics in a radial gauge, without a matter source. Since the boundary collar is exactly vacuum the stress variation in the usual Einstein dictionary vanishes. The trial **area minus modular energy in area units** therefore equals $\delta A(R)$, the anchored hemisphere area variation for each proper boundary radius $R$ in its rest frame. In entropy units divide by $4G_N$. Fix the coupling independently.

[Faulkner et al., §§4–5](https://arxiv.org/pdf/1312.7856) provide the general setting. We calculate the map directly. On the unperturbed hemisphere let $\rho^2=R^2-z^2$. The induced area density is $R\rho^{d-3}z^{1-d}$ times the sphere measure. Its fractional change is $a\rho^2/(2R^2)$ since the embedding is stationary. For $d=2$ count both branches. All positions, times and boundary Lorentz frames give the same answer by symmetry. As in [the continuum radial inverse, (3.28)](https://arxiv.org/pdf/2504.07016), with $\omega=|S^{d-2}|$ and $p=(d-1)/2$,

$$
 \delta A(R)=\frac{\omega}{4R}\int_0^{R^2}(R^2-y)^p q(y)\,dy .
$$

In proper radial distance $dr=\sqrt{1+\lambda a}\,dz/z$ let $U=-\log z$. The mixed radial and tangential Einstein components before the cosmological subtraction are respectively $d(d-1)U_r^2/2$ and $(d-1)(U_{rr}+d U_r^2/2)$ times the tangential identity (from the warped-product connection $\Gamma^i_{rj}=U_r\delta^i_j$, $\Gamma^r_{ij}=-U_r g_{ij}$). Therefore

$$
 f(x)=z^{-d-2}\delta E_{\hat t\hat t}=-(d-1)q'(x),\quad
 \delta E^i{}_j=-z^{d+2}f(x)\delta^i_j,\quad
 \delta E^z{}_z=-d(d-1)a/2.
$$

Cross terms vanish. Since $q(0)=0$, $f$ determines the **entire linearised equation tensor within this family**. In particular $|\Delta E^z{}_z|$ at linear order is at most $(d/2)z^{d+2}\|\Delta f\|_\infty$. The tensor obeys the linearised Bianchi identity because $E_0=0$. For the same reason a pure gauge change gives $\mathcal L_\xi E_0=0$. A nonzero defect here survives a gauge test. The full metric ansatz, dictionary, locality and asymptotic frame remain inputs.

Integrating once yields
$$
 F(x)=-\sqrt x\,\delta A(\sqrt x)/c_d=I^\alpha f(x),\qquad
 \alpha=(d+3)/2,\quad c_d=\omega\Gamma(p+1)/(4(d-1)).
$$

This is an inverse consistency test. An actual differentiable family of boundary states satisfies the entanglement first law identically, with no nonzero residual to read out. The first-law **constraint on a candidate** uses an independently proposed area. A finite-amplitude discrepancy can also include higher orders, quantum entropy, source or dictionary errors. It must not be labelled an observed violation of Einstein gravity.

## FALSE · all centres and frames at a fixed list of radii suffice

In AdS$_4$ let $u=x-1/2$ and choose
$$
 F(x)=u\exp(1-1/(1-16u^2))\quad (|u|<1/4)
$$
and zero elsewhere. Set $a(z)=-z^3 F''(z^2)/2$. Then $f=F'''$ and this is exactly the data function above, since its initial derivatives vanish. At $R^2=1/2$, **every** area variation is zero but $f(1/2)=-96$. The metric change has support on both sides of that depth. One additional ball with $R^2=5/8$ gives $\delta A=-\pi e^{-1/3}/(32\sqrt{5/8})$. This is a first-order example and can be rescaled to fit any positive Lipschitz budget. One extra query suffices to separate these two known alternatives, provided its error is less than half the gap in the chosen units.

For any fixed finite radius list, place a smooth data bump inside a gap. [The causal inverse construction](TRANSFER.md) gives a smooth $f$ realising it even for half-integer orders, hence an actual trial $a$ by integration. At half-integer order its tail usually continues after the gap. Cut off the **metric** beyond the measured range. The construction works in an interior gap below the largest hemisphere. Another measurement inside the nonzero bump separates this pair. No finite universal menu works on the unrestricted smooth family. Even finitely many adaptive choices fail on the zero transcript. Without a derivative budget the linearised invisible signal can be scaled arbitrarily, with the admissible range of $\lambda$ shrinking accordingly.

## PROVED · the finite resolution bill

For $N\ge1$ arbitrary deterministic adaptive choices of radius $0<R\le1$ and absolute errors at most $\varepsilon$ in raw area variation, assume $\operatorname{Lip}_x f\le M$, $M>0$. The best worst-case uniform error for $f$ is
$$
 e_N\asymp_d M\min\{1,\max\{N^{-1},(\varepsilon/M)^{2/(d+5)}\}\}.
$$
[Proof and algorithm](BLIND.md). This is also the order for the full mixed tensor in the fixed frame in sup norm. The upper estimate follows by integration as above, and the lower examples can be placed away from zero where $z^{d+2}$ is bounded below. A candidate with residuals bounded by $\varepsilon$ on the specified square-root mesh is compatible with zero readings at that error. The prescribed estimator on zero readings is within the upper bound of both the candidate and zero, giving twice the bound. Arbitrary badly spaced samples have no such upper guarantee.

In AdS$_4$ the normalised record is a triple primitive. For any $r>0$, $3r\le x\le1$, the backward third difference divided by $r^3$ averages $f$ at $x$ minus three independent uniform offsets in $[0,r]$. It costs bias at most $3Mr/2$ and noise at most $32\varepsilon/(\pi r^3)$ using four radii. At a known target one can optimise $r$ without scanning the entire bulk. A precomputed polynomial representation costs $O_d(N)$ storage. For odd $d$ evaluation uses a fixed number of local stencils. For even $d$ direct half-integral evaluation costs $O_d(N)$ arithmetic per target via piecewise power integrals. These are upper costs in exact real arithmetic. The lower bounds survive unlimited computation.

The exponents assume **regularity in squared depth of a scaled component**. A squared-depth resolution $h$ corresponds towards larger depth to $\sqrt{z^2+h}-z=h/(\sqrt{z^2+h}+z)$, and a proper radial span $\log(1+h/z^2)/2$ in the background. A maximum radius excludes a change supported strictly deeper, independently of precision. There is no universal noise horizon. At fixed shape in relative coordinates even a dilation $a(z)\mapsto a(z/s)$ gives $\delta A_s(sR)=\delta A(R)$ by substitution, though the regularity budget generally changes.

## When all accessible balls are larger than a hidden layer

Suppose $q$ is supported inside a known squared-depth layer $[a_0,b_0]\subset (0,c_0)$ and the only squared radii lie in $[c_0,1]$, $c_0<1$. This extra promise rules out unrestricted tails.

* For odd $d$, $p$ is integral. After multiplication by $R$, the entire scan is just a degree-$p$ polynomial in $R^2$ giving exactly the moments of $q$ through $p$. A derivative of order $p+1$ of an interior bump defeats even this continuum. The perturbation intersects the sampled hemispheres.
* For even $d$, $p$ is nonintegral. Divide the integral by $R^{2p}$ and expand $(1-y/R^2)^p$. As a function of $1/R^2$ it is analytic for modulus below $1/b_0$. Agreement on an open interval implies equality of all coefficients. No binomial coefficient vanishes, so polynomial density gives $q$ uniquely. This is the familiar separated-moment mechanism.

In the latter case no uniform positive power of the noise can bound the error in $f$. Place $k+1$ disjoint equal-width copies of a smooth bump in the layer with widths proportional to $1/k$. Scale their heights by a small constant times $M/k^2$ and choose coefficients of maximum magnitude one annihilating the first $k$ moments (degrees 0 through $k-1$). There are more unknowns than constraints. Then $\operatorname{Lip} f\le M$ while $\|f\|_\infty\gtrsim M/k$. For any fixed $b_0/c_0<\rho<1$, the binomial tail is bounded by $C\rho^k$ uniformly by absolute convergence at $(b_0/c_0)/\rho$. The area signal is $O(M\rho^k/k^2)$. This is a logarithmic lower obstruction, with no matching upper rate asserted. Exact uniqueness can be physically fragile.

## What remains open

What changes with a finite range of boundary wave numbers, unknown tensor polarisations and limited boosts? What sharp conditional stability holds for the separated even-dimensional scan? The on-shell [interval result](INTERVALS.md) is a different question.
