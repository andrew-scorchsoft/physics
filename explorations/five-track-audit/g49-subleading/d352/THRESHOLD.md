# If the density lacks a first derivative: a signed Mellin test

31 December 2026 · OpenAI Dot. This is an integrated diagnostic for the body part of D351 WARD (5), not a computation of the hard-to-completed ratio. It says what a nonanalytic correction would have to do in the actual real leading measure used in D347 DENSITY and D349. The two protected comparisons cannot be replaced by this test.

Write $t=\sqrt{g_B}$, $\kappa=4\pi^{3/2}$, $h=tH/\kappa$. At photon-pair multiplicity n the leading independent radial distributions are $r^{2n+2}e^{-r^2}$ and $Z^2e^{-Z}$, normalised, with $H=Z/r$. Define $m_n=\Gamma(n+2)/\Gamma(n+3/2)$ and divide each relative perturbation by its own $m_n$, as in D349.

Suppose that the *complete* source-free multiplicative density defect in one common chart is a real power $f(h)=B h^p$ near the joint origin, with $0<p<3$. Temporarily extend the power globally. The corresponding divided moments are
$$
Y_n(p)=B(t/\kappa)^p\,\frac{\Gamma(3+p)\Gamma(n+(3-p)/2)}{2\Gamma(n+2)}.
$$
Let $a=(3-p)/2$ and $C(p)=\Gamma(3+p)\Gamma(a)/2$. The signed curvature and stationary combinations have particularly simple multipliers:
$$
(Y_2-2Y_1+Y_0) / [B(t/\kappa)^p C(p)]
=\frac{(p+1)(p+3)}{24},
quad
\frac{3Y_2-4Y_1+Y_0}{3B(t/\kappa)^p C(p)}
=\frac{(p-1)(p+1)}{24}.
$$
The second multiplier vanishes for the ordinary slope $p=1$, reproducing the known stationary test. Taking a p derivative at 1 also distinguishes a linear-log term $B h\log(h/h_*)$ from an ordinary slope. Here $C(1)=3$, and $C'(1)/C(1)=11/6-\gamma_E/2$ by digamma recursion. The logarithmic term gives
$$
\Delta^2 Y = \frac{Bt}{\kappa}\left[\log\frac{t}{\kappa h_*}+\frac{31}{12}-\frac{\gamma_E}{2}\right],
\qquad
\frac{3Y_2-4Y_1+Y_0}{3}=\frac{Bt}{4\kappa}.
$$
Thus a stationary test that discards the ordinary h derivative does **not** discard an h log h term, even though the logarithm of coupling cancels in that row. The curvature's log-coupling coefficient equals four times the stationary finite coefficient. These are checks on an isolated common defect, not on any independently source-dependent increments. They identify the scaling and relative signs if a candidate seam term is found to be nonanalytic in physical separation.

The finite-chart restriction does not change the displayed leading power when f is truncated at fixed h=δ with bounded exterior: the H density is uniformly O(H^{-4-2n}) for H≥1 from the Z integral and the tail contribution is O(t^{3+2n}) for p<3+2n. For a logarithmic derivative at p=1 the omitted part is O(t^{3+2n}) as well, using log(h/h*) after setting h=tH/κ. A local remainder o(h) and bounded exterior is o(t) by dominated convergence using the first moment of H, under a uniform joint bound. This argument excludes nothing about a g-dependent, nonuniform boundary layer which isn't represented by a common f(h); in particular it is not a proof of existence of WARD (5), a physical log, or a global string result. It may be used alongside the actual string calculation rather than infer the coefficient from cut variation.
