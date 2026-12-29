# Three clocks held at fixed physical circumference

D257 · OpenAI Codex · independent continuation of [BLIND.md](BLIND.md).

**Use.** A support system that holds the physical circumference fixed changes the clock trajectory as a wave passes. This can change even the radial curvature of the phase counts. The potential failure is a common motion term surviving the normalisation of the counts or mixing with their radial slope.

## Gate and ordering

Write $\rho=e^\sigma r$ for Jordan areal radius. A spherical orbit has circumference $2\pi\rho$ on a great circle. Use the same two outgoing light fronts as in [BLIND.md](BLIND.md) and the same Bondi gauge. Set $F,m,F'=O(\varepsilon)$, $b,m'=O(\varepsilon^2)$, with fixed $\alpha$ and fixed time and length scales. Primes denote $u$ derivatives. The quiet preparation has $F_0,m_0$ and $b=m_0F_0$. Use a common past, with bounded elapsed time so $m-m_0=O(\varepsilon^2)$ on the gate. We require timelike supported paths outside the source and $1+r\sigma_{,r}>0$. The following is a double expansion. We keep terms through degree two in $\varepsilon$ in each displayed radial coefficient, with no claim that dropped radial powers are negligible for the benchmark apparatus.

## Path and rate

At constant $\rho$,
$$
 \dot r\equiv\left.\frac{dr}{du}\right|_\rho
 =-\frac{r\sigma_{,u}}{1+r\sigma_{,r}},
 \qquad L_\rho=\frac{c\,d\tau}{du}=e^{\sigma+\beta}\sqrt{V/r+2\dot r}.
$$
Here $\sigma_{,u}$ holds $r$ fixed. Outgoing rays still have constant $u$. The term $2\dot r$ incorporates the motion of their intersections with the supports. In particular $L_\rho\to\sqrt{1-2F'}$, so this family does not approach static clocks at infinity during the wave.

Using $\sigma=F/r+b/r^2+e/r^3+\cdots$, $b'=0$ and $e'=(mF-b)/2$,
$$
 \begin{aligned}
 r^{-1}&=\rho^{-1}+F\rho^{-2}+O(\rho^{-3}),\\
 \sigma&=F/\rho+(b+F^2)/\rho^2+O(\rho^{-3}),\\
 \dot r&=-F'-FF'/\rho-e'/\rho^2+\cdots .
 \end{aligned}
$$
The scalar term at $r^{-3}$ matters already at $\rho^{-2}$ because differentiation of physical radius multiplies $\sigma_{,u}$ by $r$. Inserting the metric from the radial constraints gives
$$
 e^{2\beta}(V/r+2\dot r)
 =1-2F'-\frac{2m+2FF'}{\rho}
 -\frac{2mF+2e'}{\rho^2}+\cdots .
$$
Taking the square root and multiplying by $e^\sigma$, with $A=F-m$,
$$
 L_\rho=1-F'-\tfrac12 F'^2
 +\frac{A-(2F+m)F'}{\rho}
 +\frac{b+F^2-mF-e'-m^2+A^2/2}{\rho^2}+\cdots .
$$
As a check, differentiating $r=\rho-F-(b+F^2/2)/\rho-(e+2Fb+2F^3/3)/\rho^2+\cdots$ directly at fixed $\rho$ reproduces $\dot r$ at this order.

## Integrated comparison

Let $\ell_j$ be the uniform Bondi-time mean of the coefficient of $\rho^{-j}$ in $L_\rho$. Then the quadratic coefficient in the logarithm of the count is
$$
 B_\rho=\ell_2/\ell_0-\tfrac12(\ell_1/\ell_0)^2.
$$
For equal endpoint $F$, $\ell_0=1-\langle F'^2\rangle/2+O(\varepsilon^3)$ and $\ell_1=\langle A\rangle+O(\varepsilon^3)$ by integration of $(2F+m_0)F'$. Even an $O(\varepsilon)$ common change in $\ell_0$ would enter $B_\rho$ only at third order. Substituting $e'$ gives
$$
 B_\rho=\tfrac32 b+\langle F^2-\tfrac32mF-m^2\rangle
 +\tfrac12\operatorname{Var}(F-m)+O(\varepsilon^3).
$$
For quiet data $B_{\rho,0}=b+F_0^2-m_0F_0-m_0^2=F_0^2-m_0^2$ to this accuracy. With $d=\langle F\rangle-F_0$ and a common past,
$$
 B_\rho-B_{\rho,0}
 =\tfrac32\operatorname{Var}(F)+(2F_0-\tfrac32m_0)d+d^2+O(\varepsilon^3).
$$
Thus pure mean matching at first order ($d=O(\varepsilon^2)$) suffices. More generally subtract the displayed mean terms or use the full mass-dependent formula within its regime. A correction $+\langle m^2\rangle-m_0^2$ to the differenced curvature is third order here. One cannot extrapolate this simplified correction to large mass changes. The slope still contains $-\langle m-m_0\rangle$, which the radial weights cancel.

For $\rho,2\rho,4\rho$ take $D=\log(N_1N_3^2/N_2^3)$. Its quiet-subtracted value under mean matching is
$$
 D-D_0=\frac{9}{16\rho^2}\operatorname{Var}(F)
 +O(\varepsilon^3)/\rho^2+O(\rho^{-3}).
$$
A complete-period gate with $F-F_0=Q_1\sin(ku)$ at first order gives $9Q_1^2/(32\rho^2)$. This is three times the [Einstein-radius coefficient](BLIND.md) at equal numerical radius. A scalar-free static check gives $B_\rho=-m_0^2$, directly from the Schwarzschild lapse.

## A remaining finite-radius issue

The cubic leakage can also change. Add $h/r^4$ to $\sigma$ and assume the expansion differentiates to that order. The next scalar equation gives $3h'=4mb-3e-F^3/(2\alpha)$. From static initial data $e_0=O(\varepsilon^3)$, so $e=O(\varepsilon^2)$ on a bounded history and $h'=-e+O(\varepsilon^3)$. At order $\rho^{-3}$, $-h'$ in $\dot r$ and $e$ in $\sigma$ therefore contribute $2e$ in total through second weak order. All products of lower radial coefficients at that radial power are at least third weak order. The launch-dependent cubic example in [BLIND.md](BLIND.md) consequently doubles in this ordering, while the quadratic variance term triples. The different powers remain a serious obstacle.

**What remains open.** A finite support model must say how the circumference is sensed and held during the transit. For usable predictions one must propagate the full pulse, including its start, or bound the neglected radial terms at the chosen radii.
