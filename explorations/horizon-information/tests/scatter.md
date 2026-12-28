# D92 extension. Coefficient of the final deficit

Failure test. Finite-time convergence can miss a positive amount of very late absorption. One needs both a bound on the future mass increase along a single escaping ray and a proof that the limiting linear energy inside sufficiently late outgoing rays is arbitrarily small. The latter uses only decay of energy on spacelike hyperboloids for smooth compact Cauchy data. We need no assertion of nonlinear scattering completeness or pointwise identification of a radiation field.

Search, 28 December 2026 (workspace date), supplementing p92.md and refshort.md. I searched web and arXiv full text for nonlinear Schwarzschild and Einstein scalar self-scattering, high-frequency short packets, reflected fraction, final Bondi mass, Goursat energy identity and completeness, including indexed GitHub and Zenodo and recent-date queries (coverage unreliable). [Kehrberger, Theorem 6.1, equations (6.4) and (6.15)](https://link.springer.com/article/10.1007/s00023-021-01108-2) contains both moments. [Luk, Oh and Yang, Theorem 1.2](https://arxiv.org/pdf/1702.05717) prescribe masses with an arbitrarily small error for collapse. [De Cesare and Oliveri](https://arxiv.org/pdf/2305.04970) treat low frequencies. The linear scattering ingredient is KNOWN. I found no earlier example of the nonlinear coefficient below in these searches. This is no claim of priority.

## Statement

With the conventions of short.md, put $A=1+2\eta E$. Then
$$
\lim_{d\downarrow0}\mathcal R_\eta/d^3 = C B_\eta^2/A^5,\qquad 0<C<3/160.
$$
Divide by $E$ for the fractional deficit. Here $A$ is the *limiting* final radius as $d\downarrow0$. Replacing it in the asymptotic by the actual final radius makes no difference.

Write $s=v-d$ and $F=1-A/r$. Evolve $h(0,r)=-1/(2r^2)$ by the **linear** post-pulse equations of short.md on $r\ge A$ with $c=F/2$, $D=1$, $m=A/2$, $f=0$, and $h$ standing for $\psi$. Define
$$
H_A(s)=\int_A^\infty \tfrac14 F(h_r-h/r)^2\,dr,\qquad C=H_1(\infty).
$$
The transport equation for $h$ is smooth on the compact interval $0\le 1/r\le 1/A$ (the source is $-(A/2)\int_0^{1/r} x h(s,1/x)\,dx$). Its speed vanishes at both ends and elementary Gronwall gives global smoothness on finite slabs. The same local energy identity gives $H_A'=-h_s(s,A)^2/2$. Scaling $h=A^{-2}h_1(s/A,r/A)$ gives $H_A(\infty)=C/A^5$. Since $H_1(0)=3/160$ and $h_{1,s}(0,1)=1/16$, the upper inequality is strict. Positivity follows by the two-ray argument of short.md applied directly to $h_1$ (initial difference exactly $3/(8K^2)$, changes $O(K^{-3})$).

## Fixed times and a single ray

Take $B_\eta\ne0$, $a=d^{3/2}B_\eta$, $w=\psi/a$. For each fixed $S$, $w,w_r$ converge uniformly to $h,h_r$ on $0\le s\le S$, $r\ge A$. To see it, solve the limiting linear transport also down to $r=1$ (outflow or tangent). In the full domain $r\ge1$, the bounded coefficients and two transport equations in short.md give $|w|\le C_S/r^2$ and $|w_r|\le C_S/r^3$ by Gronwall, using the initial estimates and bounded ray displacement on finite slabs. The radial constraints now give $|1-D|\le C_S a^2/r^6$, $|\mu-E|\le C_S a^2/r^5$. Subtract the two transport equations for $w,h$ along the actual rays, then those for $w_r,h_r$. The speed differences multiply bounded $h_r,h_{rr}$, all coefficient and kernel errors are $O_S(a^2)$ in sup norm and integrated kernel norm, and initial errors are $O_j(d)$. Gronwall proves the convergence. In particular
$$
\frac{E-M(d+S)}{a^2}\longrightarrow H_A(S)
$$
by dominated convergence and $R(d+S)\to A$. Monotonicity gives $\limsup_{d\downarrow0}\mathcal R_\eta/a^2\le H_A(\infty)$.

For each fixed $y>A$ start an outgoing ray $q_d$ at $y$ on $s=0$, with linear counterpart $q$. Since $m\le A/2$ outside $A$ and $D\ge1/2$, $q_d(s)\ge y+\kappa_y s$ where $\kappa_y=(1-A/y)/4$. Exterior wedge Gronwall gives $\sup_{r\ge q_d(s)}|w(s,r)|\le C_y$ for every $s\ge0$ and all sufficiently small $d$, because the kernel bound is $C/q_d^2$. Thus
$$
|\theta(s+d,q_d(s))/a|\le C_y/q_d(s)
$$
from $\theta=L\psi-c\psi/r$. Integrating $L\mu=\theta^2/(2D)$ from $S$ onwards costs at most $C_y a^2/(1+S)$. Since $M\le\mu$ there and $q_d(S)\to q(S)$, this gives
$$
\liminf_{d\downarrow0}\mathcal R_\eta/a^2
\ge H_A(S)-\int_A^{q(S)} \tfrac14 F(h_r-h/r)^2\,dr-C_y/(1+S).
$$

## Linear completeness in precisely the form needed

Set $x=r_*$, $dx/dr=1/F$, $t=s-x$, $u=t-x$. Then
$$
h_{tt}-h_{xx}+Vh=0,\qquad V=AF/r^3.
$$
The conserved current has density $(h_t^2+h_x^2+Vh^2)/4$ and spatial flux $-h_t h_x/2$. On $s=S$ between the horizon and $r=b$ its flux is
$$
\tfrac14\int_A^b(F h_r^2 + A h^2/r^3)\,dr
=\tfrac14\int_A^b F(h_r-h/r)^2\,dr+\tfrac{F(b)}{4b}h(S,b)^2 .
$$
Here $h_r$ holds $s$ fixed. The endpoint term has the useful sign.

Use [J.-P. Nicolas, *Conformal scattering on the Schwarzschild metric*, eq. (2.7), §3.2 and §3.4, Prop. 3.11 and its proof](https://www.numdam.org/article/AIF_2016__66_3_1175_0.pdf). For smooth compact Cauchy data at $t=0$ the flux on $S_T=\{t=T+\sqrt{1+x^2}\}$ tends to zero. The rescaled field is $h=r\phi$, mass $A/2$, with angular derivatives zero. His rescaled flux in §3.2 differs from ours just by angular integration and a factor two. We only need this compact-data decay.

Here are the details allowing its use for our characteristic solution. Extend $h$ to $s<0,t\ge0$ by solving $4h_{us}=-Vh$ in $u\ge0,s\le0$ with the known $s=0$ values and a smooth $u=0$ trace compactly supported towards negative $s$, smoothly extending the existing trace at zero. This is rectangular Volterra integration. All jets match on $s=0$ by successive differentiation and integration in $u$. The kernel is bounded by $C\exp((s-u)/(2A))$ in this quadrant, since $x=(s-u)/2\le0$. Integrating first in $s$ and applying Gronwall in $u$ gives a bounded field. Integrating the equation once gives $h_u=O(e^{-u/(2A)})$ (including the initial derivative on $s=0$) and $h_s=O(e^{s/(2A)})$ for sufficiently negative $s$ at fixed null coordinate $u$, uniformly in $u\ge0$. Hence the negative half of $t=0$ has finite energy. On $t=0,x\gg1$ the outgoing ray starts at tortoise coordinate $x/2$ on $s=0$. Exterior wedge Gronwall gives $h=O(x^{-2})$ on the entire ray and outside it. The radial transport for $h_r$ then gives $h_r=O(x^{-3})$ to the evaluation point, and $Lh=O(x^{-4})$. This bounds both Cauchy derivatives by $O(x^{-3})$. Thus the full smooth Cauchy data have finite energy and bounded field. Cutting them off at $|x|\sim N$ with derivative $O(1/N)$ approximates in energy. For differences the flux through each compact portion of $S_T$ is at most the initial energy by positivity and conservation in its backwards domain of dependence. Exhaustion and the triangle inequality for square roots of fluxes therefore transfer decay of the full $S_T$ flux to $h$.

Given $\epsilon>0$, choose $T$ with this flux below $\epsilon$. Fix $y>A$ by $-2r_*(y)=T+2$. The linear ray from $y$ has $u=T+2$. For $S\ge T+2$ the segment $A<r\le q(S)$ on $s=S$ satisfies $t-\sqrt{1+x^2}\ge\min(u,s)-1>T$. Its current flux is at most the $S_T$ flux, by the same backwards-domain argument on compact subsegments and exhaustion. Indeed both past null directions from each endpoint meet $S_T$ at finite $x$ because $u,s>T$. The flux on the extra bounding null segment is nonnegative. Thus the interior integral above is at most $\epsilon$. Let $S\to\infty$ at this fixed $y$, then $\epsilon\to0$. This proves the lower limit and hence the formula. For $B_\eta=0$ use the existing $O_j(d^5)$ bound.

The argument leaves open the next coefficient at cancellation and does not identify the nonlinear deficit with radiation on a completed null infinity. Written derivation only, no independent check or specialist review here.
