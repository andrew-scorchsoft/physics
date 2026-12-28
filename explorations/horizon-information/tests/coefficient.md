# D92 extension — checks before proving the limit

The candidate limit can fail if the normalised late influx through a large outgoing ray is of order one, or if the limiting linear solution can retain a positive part of its energy at bounded radius. Check those two possibilities before taking the duration to zero. A direct bound on Lμ gives θ² of order 1/r, whose time integral diverges. The boundary term from replacing τ by p matters.

## Candidate result and its scope

Use the notation, continuation and switch-off estimates in short.md. Put $a=1+2\eta E$. The limiting outer marginal mass deficit satisfies
$$
\lim_{d\downarrow0} d^{-3}\mathcal R_\eta
= C_*\, B_\eta^2/a^5,\qquad 0<C_*<3/160 .
$$
One linear initial-value problem gives the same constant in both cases. On a unit-radius Schwarzschild exterior, with zero further incident data, let $w=r\phi$ have initial value $-1/(2r^2)$ on $v=0$. Then
$$
 C_*=3/160-\tfrac12\int_0^\infty w_v(v,1)^2\,dv .
$$
This is an exact characterisation, without a numerical evaluation or a rate for the little-oh error. It holds trivially for $B_\eta=0$ by short.md. The same argument works for any next normalisation giving a nonzero limiting exterior profile with the bounds used below.

## Fixed finite times

Reset $v$ to zero at switch-off, put $h=d^{3/2}$ and write $H(v)=E-M(v)\le C_jh^2$. On any fixed interval $[0,T]$, throughout $r\ge1$, the integral evolution equation for $\psi$ gives $|\psi|\le C_T h/r^2$ by Gronwall (backward rays stay in the domain and the ratio of endpoint radii is bounded since $|c|$ is bounded). The $p$ equation gives $|p|\le C_T h/r^3$. The constraints then give $D=1+O_T(h^2)$ and $\mu=E+O_T(h^2)$, including the inner strip. Consequently $c,c_r$ converge uniformly to $c_0=(1-a/r)/2,c_0'=a/(2r^2)$. The rescaled pair $(\psi,p)/h$ converges uniformly to $(W,W_r)$ solving the limiting linear equations with $W(0,r)=-B_\eta/(2r^2)$. Indeed, subtract the limiting transport equations using the actual speed on the left. The terms from the speed difference multiply bounded $W_r,W_{rr}$, and the integral operator has bounded sup norm, so Gronwall applies. The linear solution and these finite-time bounds follow by characteristic iteration with the same integral operator, followed by differentiation of the $p$ equation. One may extend it down to $r=1$ since $c_0(1)\le0$.

In particular $H(T)/h^2$ converges by dominated convergence to
$$
 H_0(T)=\int_a^\infty \tfrac{c_0}2(W_r-W/r)^2dr
 =\tfrac12\int_a^\infty(c_0 W_r^2+c_0'W^2/r)\,dr .
$$
Here $R(T)\to a$ and integration by parts gives the second equality. The same convergence applies to the original energy integral above any fixed $K>a$. The linear flux identity gives $H_0'(v)=-W_v(v,a)^2/2$. Its limit $H_0(\infty)$ bounds $\limsup_{d\to0} \mathcal R_\eta/h^2$ from above.

## An exterior estimate uniform for all later times

For $r\ge K\ge4$, $c/(2D)$ is bounded below. Integrating $\phi_r=\tau/r$ from infinity yields $|\psi|\le Ch\sqrt r$ by Cauchy–Schwarz and $H\le C_j h^2$. Therefore $|L\psi|\le Ch/r^{3/2}$ by the integral equation. Put $F=c/D$ and
$$
 \widetilde\mu=\mu+F\psi^2/(2r).
$$
Since $\theta=L\psi-c\psi/r$ and $LF=mc/r^2-\eta L\mu/r$, the exact cancellation is
$$
 L\widetilde\mu=(L\psi)^2/(2D)+(LF)\psi^2/(2r)\le Ch^2/r^2 .
$$
Along the outgoing ray from $(T,K)$ one has $Lr\ge1/8$. Integrating and using $M\le\mu\le\widetilde\mu$ there gives
$$
 \mathcal R_\eta\ge E-\widetilde\mu(T,K)-Ch^2/K.
$$
In the fixed-$T$ linear limit the boundary term exactly cancels that from integrating the exterior energy by parts. Thus
$$
 \liminf_{d\to0}\mathcal R_\eta/h^2
 \ge H_0(T)-\tfrac12\int_a^K(c_0 W_r^2+c_0'W^2/r)\,dr-C/K .
$$
It remains to make the integral small with $K$ fixed. This argument never assumes uniform nonlinear decay near the hole.

## Elementary linear integrated decay

By scaling $W(v,r)=B_\eta a^{-2}w(v/a,r/a)$ it suffices to work at unit radius. Set $A=1-1/r$, $dx/dr=1/A$, $s=v-x$, $V=A/r^3$. The wave equation is $w_{ss}-w_{xx}+Vw=0$ with $x$ derivatives at fixed $s$. Put $P=w_s+w_x=A w_r$ where $w_r$ is at fixed $v$. The linear energy equals $\tfrac14\int(P^2+Vw^2)dx$ on each $v$ slice.

For $f=1-3/(2r)$, $g=f'/4$ with primes denoting $x$ derivatives, multiply the wave equation by $fw_x+gw$. This gives
$$
 \partial_s J^s+\partial_x J^x+
 \tfrac{f'}4(w_s^2+3w_x^2)+Q w^2=0,
$$
$$
 J^s=w_s(fw_x+gw),\quad
 J^x=-\tfrac f2(w_s^2+w_x^2-Vw^2)-gww_x+g'w^2/2,
$$
$$
 Q=-(fV)'/2+gV-g''/2
 =A(6r^2-14r+9)/(16r^6)\gtrsim A/r^4 .
$$
In $(v,x)$ the time current is $J^s+J^x=f(Vw^2-P^2)/2-gwP+g'w^2/2$. Its absolute integral is bounded by a constant times the initial energy since $g^2+|g'|\lesssim V$. Integrate first on a finite $x$ interval with $0\le v\le T$, then take the endpoints to infinity. For each fixed $T$, the finite-time bounds and the integral equation give $J^x\to0$ on the right. On the left $P\to0$ and $J^x\to w_v(v,1)^2/2$, integrable over all time by the horizon flux law. This proves
$$
 \int_0^\infty\int_1^\infty w^2/r^4\,dr\,dv<\infty .
$$

To recover the radial derivative without losing a weight at the horizon, use $p=w_r$, $c_0=A/2$ and integrate its transport equation:
$$
 \partial_v\int_1^\infty p^2dr
 =\int_1^\infty c_0'(-p^2+2pw/r)dr
 \le\int_1^\infty c_0'(-p^2/2+2w^2/r^2)dr ,
$$
where $c_0'$ now denotes $d c_0/dr$. Boundary terms vanish since $c_0(1)=0$ and the data decay. The initial unweighted integral is finite. Hence $\int_0^\infty\int_1^\infty p^2/r^2\,dr\,dv<\infty$. The compact energy in the lower bound tends to zero along some sequence $T\to\infty$ for each fixed $K$. Taking that sequence, then sending $K\to\infty$, proves the matching lower bound.

Scaling the energy gives the announced formula. The unit solution has $w_v(0,1)=1/16$ by its integral equation, giving the strict upper bound. Positivity follows by applying the existing escaping-ray lower bound in short.md to any test pulse with $B_0\ne0$. This establishes the coefficient conditional only on the earlier continuation, expansion and positivity estimates. No identification with a full scattering map is required.

## Search and limitations

I read p92.md and refshort.md and checked arXiv and web searches for short-pulse nonlinear absorption, high-frequency spherical scalar backreaction, backscatter bounds, Schwarzschild scattering and integrated local energy estimates, including indexed Zenodo and GitHub results. [Kehrberger, Theorem 6.1](https://arxiv.org/pdf/2105.08079#page=89) gives the relevant moment in an early asymptotic region, [de Cesare and Oliveri](https://arxiv.org/pdf/2305.04970) study low-frequency perturbations, and [Malec, Ó Murchadha and Chmaj](https://arxiv.org/pdf/gr-qc/9712022) study backscatter of outgoing radiation. Integrated decay is established technology, e.g. [arXiv:2403.02533, Theorem 1](https://arxiv.org/pdf/2403.02533), and no priority is claimed for the multiplier. I found no earlier example of the precise limiting nonlinear coefficient in these checks. This draft needs independent review.
