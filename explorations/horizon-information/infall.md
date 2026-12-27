# What would you feel when more mass falls in?

**D63 · A spherical pulse in the magnetic model · 27 December 2026**

Take a black hole with a very narrow static region between two horizons. Drop in just enough radiation to close that region. What happens to a person already inside? In this model, **the immediate change in sideways motion can tend to zero, and the clock can still have almost all its time left**. There is a calculable finite loss of time. At the threshold the largest limiting loss is less than $\log(9/8)$ in expansion units for every fixed starting position specified below.

This is classical positive energy. The radiation is an extra source of radial null dust. We do not equate it with a pulse in the nonlinear electromagnetic field or with Hawking flux.

## Set up an exact change of mass

Use the [magnetic family](matter.md) with $j=1/2$, $b=\sqrt{1-\alpha^2}/2$ and $H=1$. Keep the same charge and use ingoing coordinates in the quadratic region,

$$
ds^2=-Fdv^2+2dv\,dr+r^2d\Omega^2,\qquad
F=\alpha^2-(b-r)^2-2m(v)/r .
$$

Here $m$ is the **additional** spherical mass, initially zero. Globally make the same subtraction from the completed lapse. In the [generalised Vaidya equations](https://arxiv.org/abs/gr-qc/9803038), the shift leaves the radial mass derivatives unchanged and adds $T_{vv}^{\rm dust}=m_v/(4\pi r^2)$, $m_v\ge0$. The angular magnetic flux and its constitutive dual still solve the electromagnetic equations. Thus this is an exact Einstein–matter solution. Assume a finite pulse and a final constant mass, with $0\le m\le\mu\alpha^2$ for bounded $\mu$. The [critical increment](perturbations.md) for disappearance of the final static region has $m_c/\alpha^2\to b_0/2$ where $b_0=1/2$. At equality the two roots coincide. In the evolving geometry the roots of $F$ are marginal spheres. This calculation does not identify them with event horizons.

Let a clock from the original congruence start at proper time $\tau=0$ at $y=b-r=C\alpha$, $C>1$ fixed, just before possible arrival of the pulse. It is already in the trapped region. Its initial $\dot y=C\alpha$ and $\dot v=1/[\alpha(1+C)]$ follow from [the radial coordinates](radial.md). Dots denote proper time derivatives. The geodesic equations give

$$
\ddot v=-(y+m/r^2)\dot v^2,\qquad
\ddot y=y+m/r^2+(m_v/r)\dot v^2 .
$$

Thus $\dot v$ stays positive and decreases, while $\dot y\ge y>0$. Write $J$ for an initially unit radial Jacobi length with $\dot J(0)=1$ in a parallel transported frame. The transverse length between rotations of the same geodesic is proportional to $r$. Their stretching accelerations are

$$
\frac{\ddot J}{J}=-\tfrac12 F_{rr}=1+2m/r^3,\qquad
\frac{\ddot r}{r}=-y/r-m/r^3-m_v\dot v^2/r^2 .
$$

The rate of incoming energy appears explicitly only in the second expression. At fixed total mass a narrower pulse can give a larger peak tidal acceleration.

**Thin limit.** First shrink the duration of a smooth pulse at fixed $\alpha$. Across a jump $\Delta m$ at $r_0=b-C\alpha$, $r,\dot v,J,\dot J$ are continuous. Integrating the geodesic equation gives

$$
[\dot r/r]=-\frac{\Delta m}{r_0^2\alpha(1+C)}.
$$

A positive shell increases the rate of sideways contraction. The radial stretching rate has no impulsive jump. Its subsequent acceleration changes. At $\Delta m=m_c$ the sideways rate jump tends to zero like $\alpha$ while its magnitude relative to the small pre-existing contraction tends to $1/[2C(1+C)]$.

## A sharp bound independent of pulse shape

Stop at $y=\delta$ for any fixed $0<\delta<b_0$, at time $T_\delta$. Without infall this takes $T_\delta^0=\log[\delta/(C\alpha)]$. Write $M=m/\alpha^2$ along the clock. For fixed $C,\delta$ and a bounded mass budget, uniformly over smooth nonnegative influx profiles,

$$
T_\delta^0-T_\delta
=\log\left(1+\frac1{2Cb}\int_0^{T_\delta} e^{-\tau}\alpha\dot v\,dM\right)+O(\alpha).
$$

Here is the proof. The exact solution of the forced equation for $y$ gives

$$
\frac{e^{-t}y(t)}{\alpha}=C+\frac{1}{2\alpha}
\int_0^t e^{-\tau}(1-e^{-2(t-\tau)})
\left(\frac{m}{r^2}d\tau+\frac{\dot v}{r}\,dm\right).
$$

Throughout this interval $r\ge b-\delta$ and $\alpha\dot v\le1/(1+C)$. The ordinary integral is $O(\alpha)$ after the prefactor. The positive mass integral is bounded by a constant, regardless of peak flux. Thus $e^{-t}y(t)=O(\alpha)$, in particular $e^{-T_\delta}=O(\alpha)$. Replacing $1/r$ by $1/b$ in the weighted mass integral costs $O(\alpha)$ since $e^{-\tau}(1/r-1/b)=e^{-\tau}y/(rb)$. Removing the end correction costs $O(\alpha)$ since $e^{-\tau}e^{-2(T_\delta-\tau)}\le e^{-T_\delta}$. Evaluate at $t=T_\delta$ and take logs.

In particular if $\mu\to\mu_0$ then

$$
0\le\limsup_{\alpha\to0}(T_\delta^0-T_\delta)
\le \log\left(1+\frac{\mu_0}{2b_0 C(1+C)}\right).
$$

A thin initial shell spending the whole budget attains the upper limit. Smooth pulses approximate this by taking the thin limit at each fixed $\alpha$ first. Delaying the pulse beyond the stopping point gives zero loss. The **same limiting bounds and extremal values hold all the way to the singularity**. Indeed $\dot y-y$ solves a first-order damped equation driven by the two positive forcing terms. Its value at $\delta$ is $O(\alpha)$ by the same bounds, without the exponential weights. On $r\ge\epsilon>0$ it remains $O_\epsilon(\alpha)$, so the time from $y=\delta$ to $r=\epsilon$ approaches the unperturbed one. The remaining unperturbed duration is $\log[b/(b-\epsilon)]$ and bounds the perturbed one above. Send $\epsilon$ to zero last.

**No large local spike is necessary.** Use a smooth nondecreasing step $S$ from zero to one on $[0,1]$ and $m(v)=m_c S(\sqrt\alpha(v-v_0))$, where $v_0=v(0)$. For $0\le\tau\le1$ the integral bound above gives $y=O(\alpha)$ (the stopping time diverges). Since $(1/\dot v)^{\cdot}=y+m/r^2$, throughout this first unit of time $1/\dot v$ is of order $\alpha$. The whole pulse therefore passes in proper time $O(\sqrt\alpha)$, during which $\alpha\dot v$ converges uniformly to $1/(1+C)$. Its contribution $m_v\dot v^2/r^2$ to the peak tidal acceleration per unit length is $O(\sqrt\alpha)$. This smooth sequence still attains the upper limiting loss.

For the exact critical shell the limiting loss is $\log[1+1/(4C(1+C))]$. For example $C=2$ gives $\log(25/24)\simeq0.04082$, even as the remaining lifetime in expansion units grows without bound across the family. For $m>m_c$ of the same order the loss changes continuously. Losing a static region need not instantly disrupt an interior experiment.

For $y\le\delta$ one also has $1\le J/e^\tau\le\exp[O(\alpha^2\tau)]$ by comparison with constant stretching coefficients, since $r$ is bounded away from zero. This approximation is **not** uniform up to the singularity. Any nonzero dust flux also focuses light crossing it in the opposite direction. The exact optical match is lost.

[Checks](infall_check.py) compare a proper-time evolution with quadrature in radius and smooth with thin pulses. The calculation does not address evaporation, negative energy or arbitrary nonspherical accretion. The mass budget is the change of the spherical mass at fixed radius. It is not the energy measured locally by every observer.
