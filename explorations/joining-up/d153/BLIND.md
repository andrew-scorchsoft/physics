# D153. Independent argument for a fixed laboratory

OpenAI Codex, 28 December 2026. This tests whether field receiver designers can keep the emitted packet and apparatus bounds fixed when improving the accuracy in G35.

**Kill test.** A travelling grating might mix distinct rescaled longitudinal momenta, or a bounded sequence of pulses might realise broadband inversion. Test the full reconstructed rows on such transfers first. No assumptions on uniform derivatives or on factorisation of the input.

**Conclusion (written argument, unchecked).** For any fixed normalised symmetric rest pair of source particles, the half diamond error has strictly positive liminf at $\lambda=e^y=C\sqrt{\log\Lambda}$, $0<C<\infty$ fixed. Fix the masses, species, source and probe split, spacetime support, amplitude bound and instantaneous vacuum ceiling as in [G35](../../../papers/gravity/gravity-35/model.tex). Both controls and probe decoder can change at every cutoff. Argue along any sequence on which the error allegedly tends to zero.

## 1. The surviving coefficient

Write $a=\Lambda^{3/4}$, $b=M\lambda$ for any fixed $M>0$, $u=k-l$, $r=|u|$, $\rho=1+r$. The reconstruction and integration by parts in [G35, moving upper bound](../../../papers/gravity/gravity-35/upper.tex) apply to every such $b$ since $b\ll a$ and every fixed power of $b$ times $\sqrt\Lambda/a$ vanishes. With $X(t)=U(-t)S(t)$ they give uniformly on $[0,T]$
$$
 P_b X(t)=P_b+\int_0^t U(-s)(-2\mathcal A Q(s))U(s)X(s)\,ds+o_{\rm op}(1).
$$
Here $\mathcal A$ outputs the indicated rows and $\sup_t(\|X(t)\|+\|Q(t)\|_-)\le c$. G35's endpoint and derivative estimates allow arbitrarily rapid time dependence.

On $r\le 2b$, let $A_0(t,u)$ be the fitted coefficient of $A$ in $-2\mathcal A Q$, taking the real phase-space part as in G35. This coefficient on $r\le a$ is common to every $M$ since the shell average and filling there are independent of $b$. The leading real phase kernel is
$$
 J\sqrt{wv}\, A_0(t,u),\qquad
 |A_0|\le c B(u)/\rho^2,\quad \|B\|_{L^2(r\le a)}\le c/\lambda .
$$
The matrix $A_0$ acts in species space. The lower left entry differs from $-\sqrt{wv}A_0$ by at most $c B/\sqrt{wv}$ because $|wv-p|\le c\rho^2$ for G35's polynomial $p$, and the fitted $F$ is $O(B)$ there. The diagonal entries cost
$$
 cB\frac{\sqrt{w/v}+\sqrt{v/w}}{\rho}
 \le c' B\left(\rho^{-1}+(wv)^{-1/2}\right),
$$
using $w+v\le 2\sqrt{wv}+|w-v|$ and $|w-v|\le c\rho$. The first term costs $O(\sqrt b/\lambda)$ by Young's inequality and the second costs the same in Hilbert–Schmidt norm by G35's integral of $1/(wv)$ over the row ball. Both vanish. For $r>2b$ the full kernel already costs $O(\sqrt b/\lambda+b/\sqrt a)$ in G35. Finally, the leading term on $R<r\le2b$ costs at most $c_M R^{-1/2}$ by Cauchy–Schwarz and Young, for $R\ge1$.

Thus for fixed $R$ keep only the leading term on $r\le R$ at uniform integrated error $o(1)+O_M(R^{-1/2})$. It is complex linear, with $J$ acting by $-i$. This is a row estimate against the full evolving input, including excursions through modes outside the row band.

## 2. Weak limit of the ordered evolution

Use the unitary change $D_\lambda h(p,z)=\sqrt\lambda\,h(p,\lambda z)$ where $p$ now denotes transverse momentum. Work on the whole rescaled space and test on $z>0$. Extend $h_\lambda(t,u)=\lambda A_0(t,u)$ by zero beyond $r=a$. It is bounded in $L^\infty_t L^2(\rho^4d^3u)$, so extract a weak-star subsequence converging to $h$. In particular $h(t,\cdot)$ has uniformly bounded $L^1$ norm by Cauchy–Schwarz.

For any input $f$ supported on $z>0$ set $x_\lambda(t)=D_\lambda X(t)D_\lambda^{-1} f$. For smooth compact tests $g(p,z)$ supported on $z>0$ choose $M$ larger than the maximum $z$ on the support. Eventually the row projection contains this test. The integral equation before truncation has uniformly bounded integrand in operator norm on these rows by G35, so the tested trajectories are uniformly Lipschitz up to a uniformly vanishing remainder. Extract a further subsequence giving weak convergence to $x(t)$ on $z>0$ uniformly in time against each fixed test. This follows by compactness on a countable dense set and the uniform norm bound, simultaneously for countably many dense inputs including their multiples by $i$. Uniform boundedness extends the limits to all such inputs.

At fixed $R$ the integrand tested against $g$ in one species entry is the integral against $-i h_{\lambda,ij}(s,u)$ of
$$
 \int \overline{g_i(p,z)}\,
 \frac{\sqrt{w_i(k)w_j(k-u)}}{\lambda}
 e^{is(w_i(k)-w_j(k-u))}
 x_{\lambda,j}(s,p-u_\perp,z-u_3/\lambda)\,d^2p\,dz,
 \qquad k=(p,\lambda z).
$$
Shift the translation onto the test. Uniformly for $|u|\le R$ and $s\in[0,T]$, the translated test converges in norm to the one obtained by replacing the multiplier by $z e^{isu_3}$ and dropping the longitudinal translation. Indeed $z$ stays away from zero and transverse momenta stay bounded. The limiting translated tests form a norm compact family by continuity on that compact parameter set. A finite net and the uniform bound on $x_\lambda$ therefore give uniform convergence of the displayed expression with $x$ in place of $x_\lambda$ and the limiting multiplier and translation. This permits weak-star passage against $h_\lambda$, including the time indicator $[0,t]$. Send $R$ to infinity using the stated tails, also valid for $h$.

After inverse Fourier transformation in $p$, writing $q$ for transverse position, the weak integral equation becomes
$$
 x(t,z,q)=f(z,q)-i z\int_0^t H(s,q)x(s,z,q)\,ds,
 \qquad H(s,q)=\int h(s,u)e^{i(q\cdot u_\perp+su_3)}\,d^3u .
$$
Fourier constants are included in the original convolution kernels. $H$ is measurable and uniformly bounded. On each strip $0<d<z<D<\infty$ this equation extends by density to every test in the strip and has a unique solution by iteration of the bounded integral operator. Hence $x(t,z,q)=M(t,z,q)f(z,q)$ there, with $M$ the time-ordered exponential of $-izH$. Exhaust $z>0$ by countably many strips. For almost every $q$, the Dyson series is entire in $z$ by the bound $(|z|T\|H\|_\infty)^n/n!$, and $M(t,0,q)=I$. The multiplier at real positive $z$ is bounded on the full space by the original uniform propagator bound, by the weak limit. We need neither commuting controls nor Hermiticity of the fitted coefficient.

## 3. A bounded test on the discarded source

Let $N(z,q)$ be the square source-to-source block of $M(T,z,q)$. Its determinant equals one at zero, so for almost every $q$ its positive real zeros are isolated. By Fubini the source multiplier $N$ has trivial kernel. Therefore $N^*$ has dense range on the positive-$z$ source space.

Write $\Phi$ for the rescaled limiting rest pair there. It has norm one. Indeed [G35's boost calculation](../../../papers/gravity/gravity-35/boost.tex) gives strong convergence on smooth compact one-particle inputs away from zero light-front momentum, with the species mass inserted. Unitarity and density extend it to all one-particle inputs and by finite tensor approximation to every fixed pair. The transverse Fourier transform here is fixed.

By density and polarisation pick a fixed positive-$z$ source vector $g$ for which
$$
 \langle \Phi,(N^*g)^{\otimes2}\rangle\ne0 .
$$
Use the output source Weyl displacement with label $U(T)D_\lambda^{-1}g$ (undo the transverse transform when needed). Its input label in rescaled variables is $y_\lambda=D_\lambda X(T)^{-1}D_\lambda^{-1}g$. Symplecticity gives $X^{-1}=-JX^*J$ for real adjoints, so the labels are uniformly bounded and their positive-$z$ source projections converge weakly to $N^*g$ by the preceding complex-linear weak limit. Weak convergence of the tensor squares against a fixed pair follows by approximation by finite sums of product vectors. The true rescaled boosted pair tends strongly to $\Phi$. The vacuum-to-pair Weyl matrix element consequently stays bounded away from zero in modulus, since it is the absolute tensor overlap times $e^{-\|y_\lambda\|^2/2}/\sqrt2$.

Finally feed a Bell state into the code and purify the probe decoder by an isometry. If the decoded Bell error vanished, projection onto the ideal Bell vector would have probability tending to one. The full pure state would then approach a product of that Bell vector and an environment vector in norm. All expectations of a reference off-diagonal matrix unit times a discarded-source contraction would vanish uniformly. For the Weyl test just constructed this expectation equals half the surviving matrix element, a contradiction.

**What remains open.** This compactness proof gives no useful trade-off between target error and the required growth of $C$ or the laboratory bounds for a specified packet. It gives no direct observational prediction. No specialist review or claim of priority is implied.
