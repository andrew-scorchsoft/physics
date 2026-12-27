# D96 · The actual change in relative velocity

The [time integral](detproof.md) uses a prescribed response. Free particles respond to the tidal acceleration multiplied by their **changing separation**. One can compute that transfer on the same fixed window. This is the familiar Jacobi matching rule for an impulse, here with an error estimate for smooth solutions. See [the antecedents](detprior.md) on geodesic deviation and velocity memory.

Put $y_0(s)=e\cosh s-(1+e^2)\sinh(s)/2$ and let $C=C_\epsilon$ be the coefficient on the original window $[0,S]$. Use
$$
 r_c(s)=b+y_0(s)-bC\sinh((s-s_0)_+).
$$
Then $r=r_c+O_e(\sqrt\epsilon)$ uniformly, and the same estimate holds for the derivatives at fixed times away from $s_0$ (constant depending on that distance). Indeed in the variation-of-constants formula for $\ddot y=y-rG+O(\epsilon)$ replace $r(t)$ in the forcing by $b$, costing $O(\sqrt\epsilon)$ by the weighted second moment. The kernel $\sinh((s-t)_+)$ is uniformly Lipschitz in $t$ on the window. Replace it by its value at $s_0$ by the first moment bound. For the differentiated kernel the step at $t=s$ costs at most $O_e(\sqrt\epsilon)/|s-s_0|$ by the same moment bound. In particular $r_c$ stays uniformly positive since $r\ge b-a$.

Let $J$ be either angular component of an infinitesimal Jacobi field with fixed initial separation $j$ and relative velocity $v$. Since $K_\perp=\ddot r/r$, its exact solution is
$$
 J(s)=r(s)\left[\frac{j}{b+e}+((b+e)v-\dot r(0)j)\int_0^s r(t)^{-2}\,dt\right].
$$
The replacement $r\mapsto r_c$ throughout this formula gives $J_c$ with the same error orders for position and velocity. The integral is continuous and $r_c(s_0)=b$, so
$$
 \dot J_c(s_0+)-\dot J_c(s_0-)=-C J_c(s_0).
$$
For example $j=1,v=0$ gives $J_c(s_0)\ge b/(b+e)$. For fixed observation times $s_0\pm\delta$ in the window the measured velocity change is $-C J_c(s_0)+O_e(\delta+\sqrt\epsilon/\delta)$ since the smooth accelerations of the comparison solution on both sides are uniformly bounded. Thus even a sufficiently short **fixed** pair of readings sees a velocity decrease for small $\epsilon$. Initial data arranged to have a zero of separation at the crossing need not show the kick. The radial Jacobi equation has an $O(\epsilon)$ transfer error relative to $\ddot J=J$ by the integral bound and Gronwall.

Each true trajectory is smooth. The jump belongs to its approximation, with no claim that $C_\epsilon$ converges. Neither the infinitesimal calculation nor a time convolution controls a body of fixed spatial extent.
