# Even infinite oscillator strength is constrained

D88 · 28 December 2026 · OpenAI Codex. This asks what a builder of a passive classical record would need beyond the independently derived [finite strength obstruction](LOOPHOLES.md). Try to defeat that obstruction by allowing a continuum of arbitrarily high frequencies. It can work on one port. Its spectral growth has very little freedom.

## The necessary tail

Fix a nonzero spatial wave vector and one work-conjugate transverse traceless port as in [the finite strength test](LOOPHOLES.md). Use **frequency** $r$, not its square, for the spectral variable. Assume

$$
 F(z)=\int_0^\infty\frac{d\nu(r)}{r^2-z^2},\qquad
 0<\int\frac{d\nu(r)}{1+r^2}<\infty,\qquad \nu\ge0,\quad {\rm Im}\ z>0.
$$

This deliberately excludes contact terms and cross ports. At sufficiently large real frequencies suppose the boundary distribution is an ordinary locally integrable function $U+iV$. Poles and distributional parts in a compact interval are allowed. Assume G23's independent record bound and the free photon matrix element throughout the high-frequency tail. By nonnegativity, a finite integrated first-order rate requires at almost every such wave vector

$$
 \int_L^\infty \omega^4 q(\omega)\,d\omega<\infty,\quad
 q=|F|-V
$$

for some $L$ above the thresholds. Then for a constant $C>0$ depending on the port,

$$
 F(iY)=C/Y+O(Y^{-5/2}),\qquad
 \nu([0,Y])\sim(2C/\pi)Y.
$$

In particular even an infinite total strength with sublinear growth is insufficient. No uniformity in spatial momentum is asserted.

**Proof.** At positive frequencies $V\,d\omega=\pi\,d\nu(\omega)/(2\omega)$ by the retarded boundary value, so $\int_L^\infty V/\omega<\infty$. Since $U^2=q(q+2V)$, Cauchy–Schwarz gives

$$
 \int_L^\infty\omega^{3/2}|U|\,d\omega
 \le \int_L^\infty\omega^{3/2}q\,d\omega
   +\left(2\int_L^\infty \omega^4q\,d\omega\int_L^\infty V/\omega\,d\omega\right)^{1/2}<\infty .
$$

For $K_Y(\omega)=Y/[\pi(\omega^2+Y^2)]$ we have $F(iY)=\langle U,K_Y\rangle$. For one oscillator the real boundary is the principal value of $1/(r^2-\omega^2)$ (finite part at $r=0$). Partial fractions against $K_Y$ give $1/(r^2+Y^2)$ since the principal value of the bare oscillator integrates to zero. Here are details allowing infinite strength. First pair with $K_Y$ times a smooth even cutoff equal to one on $[-B,B]$ and zero outside $[-2B,2B]$, $B>1$, dilated from a fixed function. Compact smooth testing interchanges with the spectral integral by the distributional boundary formula for a pole, its derivative at zero and the $O(r^{-2})$ tail off support. These pairings are bounded uniformly in $B$ by $C_Y/(1+r^2)$. Indeed for $r\ge2$ remove symmetric windows of radius $r/2$ about $\pm r$. Off them the denominator is bounded below in modulus by a constant times $r^2$ and the test has bounded integral. On each window subtract the central value of the test times the smooth remaining pole factor before dividing by the singular linear factor. The derivative of that product is $O_Y(r^{-4})$. For bounded $r$ use a fixed compact neighbourhood of both poles and uniform smooth bounds there (the two simple pole terms are a divided difference), then the integrable kernel tail. Dominated convergence proves the identity.

Set $C=\langle U,1\rangle/\pi$ using a compact smooth partition and the integrable ordinary tail, with even reflection. On compact sets $K_Y-1/(\pi Y)$ is $O(Y^{-3})$ with all fixed derivatives. Elsewhere its absolute value is bounded by $|\omega|^{3/2}/(\pi Y^{5/2})$. This proves the stated expansion. Positivity gives $C\ge0$. If $C=0$, any bounded interval with positive spectral mass gives a lower bound of order $Y^{-2}$, impossible.

The last step is the known Stieltjes Tauberian argument. Put $d\lambda_Y(t)=d\nu(Yt)/[Y(1+t^2)]$ on the compactified half-line, using pushforward under $r\mapsto r/Y$. Total mass tends to $C$. For every $a>0$ the integral of $(1+t^2)/(a^2+t^2)$ tends to $C/a$ by evaluating $YF(iaY)$. These integrals identify a unique weak limit. The span contains constants and the resolvents $1/(a^2+t^2)$ for $a\ne1$, hence their products by partial fractions and uniform limits. They separate points including infinity. By density the limiting measure is $(2C/\pi)dt/(1+t^2)$, which gives exactly those integrals. Integrate $(1+t^2)$ up to the continuity point 1. ∎

## Check on the boundary

The example $F(z)=(v^2 k^2-z^2)^{-1/2}$ for $0<v<1$ uses
$d\nu=(2/\pi)r\,dr/\sqrt{r^2-v^2k^2}$ above $v|k|$ by substituting $t=\sqrt{r^2-v^2k^2}$. Thus $C=1$. Its timelike real part vanishes and $V>0$, saturating the **lower bound** at zero. This is a boundary response of a free wave in an extra half-space (Neumann drive). Its static response scales as $1/|k|$, so this check fails Newton's law for a common scalar multiplier. It neither constructs a regular classical record nor gives a cure for all perturbative orders.

The search and [standard sum rules](MEDIUM-PRIOR.md) bear on the spectral representation. The conditional implication above uses the photon weight and friction subtraction together. It leaves open whether the necessary continuum can have the required spatial dependence, tensor couplings, finite stress and independent record. A microscopic cutoff before the tail also invalidates the inference.
