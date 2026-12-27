# A lower bound for arbitrary positive imaginary frequencies

This is an independent derivation using the G12 normalisation. All logarithms are natural, and all scales use the fixed boundary units of G12. The noise is absolute on each reading of $F=3B$. We compare the whole ray $\omega=i\kappa$, $\kappa>0$. Frequency derivatives are excluded.

## Statement and possible obstruction

For all sufficiently small $\delta>0$ there are two exteriors in a common analytic action with G12's measured $C_0,Q,g$, cap $K_q=1.002$ and strict mode and thermodynamic tests, such that
$$
 \sup_{\kappa>0}|F_2(i\kappa)-F_1(i\kappa)|\le 2\delta,
 \qquad |h_2^{-2}-h_1^{-2}|\ge c_*\delta\log^2(1/\delta).
$$
The positive constant is independent of $\delta$. The action may vary with $\delta$. The midpoint of the two response curves supplies a single adversarial transcript for any schedule. Thus half the area gap lower bounds worst-case absolute error, including for adaptive schedules. Both areas tend to one. This construction concerns the G12 parameter example, or a class containing it. It makes no assertion for every prescribed tuple of measured values.

The risk to this construction is that cancellations in the Laplace transform can require exponentially large signed coefficients. A change to the optical profile also costs exponentially much in radial derivatives as the horizon is approached. Both costs must fit inside the noise-dependent perturbation budget, while all nonlinear scattering errors must be smaller than the proposed signal. We check these separately.

## Geometry and coefficients

Fix the analytic replacement of branch I in [G12](../../papers/gravity/gravity-12/construction.tex), with strict margins. Write $b=b_1(z)$, $v=v_1(b)$, $h_1=1$, $\lambda=g=3/25$, $Q^2=18$ and $q(b)=(1-b^2/1000)^{-1}$. Here $C_0$ is the exact rational input of G12. Its first-order horizon zero gives $b'=v(b)\asymp e^{-\lambda z}$ for large $z$, $1-b=O(e^{-\lambda z})$ and $b^{(j)}=O_j(e^{-\lambda z})$ for fixed $j\ge1$. For instance, integrate $1/v$ after removing the simple pole, and invert the resulting analytic coordinate. Extend the radial reference a fixed short distance beyond 1 for comparisons.

Take
$$
 n=\lfloor\log(1/\delta)/24\rfloor,\qquad
 a=1/\lambda,\qquad L=4an,\qquad M=5an,
 \qquad \Delta=c\delta n^2,\qquad E=\Delta e^{2n},
$$
where $0<c\le1$ is fixed small at the end. Work with $n\ge1$. Define the polynomial
$$
 P_n(x)=\frac{1-T_n(2x-1)}{2n^2(1-x)}
       =\sum_{j=0}^{n-1}p_j x^j.
$$
Since $T_n(1)=1$ and $T_n'(1)=n^2$, $P_n(1)=1$. On $0\le x\le1$,
$|(1-x)P_n(x)|\le n^{-2}$. The coefficient norm of $T_n(2x-1)$ is at most $7^n$ in $\ell^1$, by the recurrence with factors $4x-2$ and $-1$ and initial norms $1,3$. Dividing a degree-$n$ polynomial vanishing at 1 by $1-x$ takes partial sums, hence $\sum |p_j|\le (1+7^n)/(2n)\le e^{2n}$.

Choose a fixed nonnegative $\rho\in C_c^\infty(0,a)$ with integral 1. Set
$$
 j'(z)=\Delta\sum_{r=0}^{n-1}p_r\rho(z-L-ra),\qquad j(0)=0.
$$
Then $j=0$ through $L$ and $j=\Delta$ from $M$ onwards. We have $\|j\|_\infty\le E$ and $\|j^{(k)}\|_\infty+\|j^{(k)}\|_1\le C_k E$ for every fixed $k\ge1$.

## Exact horizon and strict tests

Choose a smooth switch $\chi=0$ on $(-\infty,0]$ and $\chi=1$ on $[1,\infty)$. Put $r_*=(1+\Delta)^2$ and
$$
 b_2(z)= b(z)+j(z)+d(z),\qquad
 d(z)=\chi(z-M)\big[b(M+r_*(z-M))-b(z)\big].
$$
Define $d=0$ before $M$. For $t=z-M\ge0$ and fixed $k\ge0$, the mean value theorem in $r_*$ and the reference bounds yield
$$
 |d^{(k)}(M+t)|\le C_k\Delta(1+t)e^{-5n}e^{-\lambda t}.
$$
The inequality uses $\Delta>0$. Beyond $M+1$ the radial velocity is exactly $v_2(y)=r_*v(y-\Delta)$. Thus $h_2=1+\Delta$, $v_2(h_2)=0$ and $v_{2,b}(h_2)=-g h_2^2$. Keeping the same function $q(y)$ makes $C_2=(q_b v_2/q-v_{2,b})/y^2$ equal to $g$ at $h_2$. The original boundary data stay fixed.

On $[L,M+1]$, $b_2'\asymp b'\gtrsim e^{-5n}$ because $E e^{5n}\to0$, so this profile is strictly increasing. Also $b_2''/b_2'$ and $b_2'''/b_2'$ are bounded. The expression $b_2'-v(b_2)$ and its first three optical derivatives are $O(E)$ by the smooth reference and the bounds through order four above. Applying $(b_2')^{-1}\partial_z$ up to three times gives
$$
 \|v_2-v\|_{C^3([0,h_2])}\le C(Ee^{15n}+\Delta)
 \le C' n^2 e^{-7n}.
$$
Here the prefix is unchanged and the exact final tail costs $O(\Delta)$ radially. Since $q$ stays fixed, the strict inequalities of G12 survive. In detail, all changes occur away from the boundary, $C_2$ is close in $C^2$ there, and $S=0.008/(1-b^2/1000)$ stays fixed. The positivity tests for $u=-C_b$, $D_*$, the spectator potential (including the unchanged other-axis $Z''(0)$), both longitudinal conditions and the thermodynamic tests persist by continuity on the slightly extended interval. The cap has slack at $q(1)=1000/999$. The source-free boundary orders persist exactly. In particular the same $Q$ and $\mu=(C_0-g)/Q$ apply.

## Exact scattering estimate

Use the G12 shear potential $V_i=b_i''/b_i$ and incoming Jost solution $J_i=e^{-\kappa z}D_i$ at $i\kappa$. All bounds below are uniform in $n$ large, $0<c\le1$ and $\kappa>0$. Write $W=V_2-V_1$. It vanishes through $L$ and
$$
 W=j''+R,\qquad \|R\|_1\le C(Ee^{-4n}+E^2).
$$
Indeed
$$
 R=(b_2^{-1}-1)j''+d''/b_2
       -b''(j+d)/(b b_2).
$$
On this tail $b,b_2$ are bounded below and $|1-b_2|\lesssim e^{-4n}+E$. The displayed estimate follows by integration. In particular $\|W\|_1\le CE$. Also $|V_i|\le C e^{-\lambda z}$ on the tail. On the transition use $E\ll e^{-5n}$, and beyond it use the exact translated and rescaled solution. Hence $V_2\to V_1$ in $L^1((1+z)e^{\lambda z/2}dz)$.

The Volterra equation in [G12](../../papers/gravity/gravity-12/spectrum.tex) at $i\kappa$ has kernel bounded by $t-z$ and by $1/(2\kappa)$. Ordered iteration yields $|D_i|\le C$ everywhere and $|D_i-1|\le C e^{-\lambda z}$ for $z\ge L$. Moreover
$$
 \frac{\kappa^2}{|J_1(0,i\kappa)J_2(0,i\kappa)|}
   \le C(1+\kappa^2).
$$
To see this, at large $\kappa$ ordered iteration gives $J_i(0,i\kappa)=1+O(1/\kappa)$ uniformly. On compact positive intervals use weighted convergence and the absence of Dirichlet zeros as in G12. Near zero the same weighted convergence is uniform on complex discs $|\omega|\le\lambda/8$ by the Volterra kernel bound $(t-z)e^{2|\omega|(t-z)}$. All $J_i(0,0)=0$ since $J_i(z,0)=b_i(z)/h_i$. The simple derivative $\partial_\omega J_1(0,0)=-i h_1$ follows from the real-frequency flux Wronskian in G12. Divide by $\omega$ and use uniform convergence on a small disc to obtain the bound.

Integrating the Wronskian of the two Jost solutions gives exactly
$$
 F_2(i\kappa)-F_1(i\kappa)
 =\frac{\kappa^2}{J_1(0,i\kappa)J_2(0,i\kappa)}
  \int_L^\infty e^{-2\kappa z}D_1D_2 W\,dz .
$$
Thus replacing $D_1D_2 W$ by $j''$ inside the integral costs at most
$$
 C(1+\kappa^2)e^{-2\kappa L}(Ee^{-4n}+E^2)
 \le C' (\Delta e^{-2n}+\Delta^2 e^{4n})
 =o(\delta).
$$
This is a bound on the full nonlinear error. The remaining integral is
$$
 2\kappa\Delta e^{-2\kappa L}P_n(e^{-2\kappa a})
                 \int_0^a e^{-2\kappa t}\rho(t)\,dt.
$$
Since $1/(1-e^{-u})\le 1+1/u$ for $u>0$, its contribution to the response is bounded by
$$
 C\frac{\Delta}{n^2}(1+\kappa^2)e^{-2\kappa L}
        (2\kappa+1/a)\le C' c\delta .
$$
Take $c>0$ so that this is at most $\delta/2$. For small enough $\delta$ the smooth pair differs by at most $\delta$ on the whole ray.

## Uniform analytic transfer

Apply the G12 reciprocal-speed approximation to branch 2 at fixed $n$ with horizon and pole fixed. Retain boundary Taylor orders through at least $K-1$, $K\ge7$, and take smooth polynomial approximation in at least $C^4$ of the weighted regular part. This preserves the strict tests, mass, charge, chemical potential and area. For the resulting sequence $V_{2,m}$ one has
$$
 \int_0^\infty (1+z^{-2})|V_{2,m}-V_2|\,dz\to0.
$$
Indeed $v_{2,m}-v_2=O(\epsilon_m b^K)$ with differentiated bounds at the boundary, $\epsilon_m\to0$. Integrating the optical ODE gives $b_{2,m}-b_2=O(\epsilon_m z^{K+1})$ there and $V_{2,m}-V_2=O(\epsilon_m z^{K-2})$. On compact intervals use continuous dependence. At the common simple horizon a uniform positive lower bound for $v_{2,m}/(h_2-b)$ and uniform $C^1$ bounds give a common exponential tail, so convergence also holds with a small positive exponential weight at infinity.

Consequently the same bounds on Jost denominators and $D$ hold along this approximating sequence for fixed $n$. The exact Wronskian for $V_{2,m},V_2$ and $(1+\kappa^2)e^{-2\kappa z}\le C(1+z^{-2})$ give uniform convergence of the response on the entire positive ray. Choose the approximation error below $\delta$. The fixed reference and this analytic replacement then realise the target inequality. Use the two axes of G12 with $Z=Z_1Z_2$ and $U=U_1+U_2+6+500000\phi_1^2\phi_2^2$ to obtain a common analytic action. Finally, $1-(1+\Delta)^{-2}\ge\Delta$ for small positive $\Delta$, and $n\ge\log(1/\delta)/48$ eventually.

## Scope

The result leaves open the optimal leading constant, the same question in a fixed law, and which errors are physically achievable from a finite-duration causal record. It relies on the G12 physical reduction and strict-margin reference as inputs.
