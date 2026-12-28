# The same two short records with an accreting outer horizon

[Regular interior construction](README.md) · D139 · 28 December 2026

Can the two interior laboratories coexist with identical *growing* event horizons? We change both models together, adding one standard kind of matter and a common incoming pulse. We do **not** identify the interior sheet with the horizon, prove collapse from untrapped data or suggest that a later pulse drives the local expansion.

## Precedents and failure tests

The independent search and lead search both found [Booth and Martin §III](https://arxiv.org/pdf/1007.1642), including the familiar advance of the horizon before the incoming flux. [Bičák and Hájíček §II](https://arxiv.org/pdf/gr-qc/0308013) give the ingoing solution, [Vaz, Witten and Singh §II](https://arxiv.org/pdf/gr-qc/0112024) the density multiplier and gradient potential. The latter conventions differ. A free canonical scalar is not a substitute for null dust, see [this discussion](https://arxiv.org/pdf/1812.06457). All the exterior physics here is known. Check for a corner at the join, an omitted constraint on the incoming shell, a dust source at a regular centre, a causal path round the join, or a shell specified only after fixing incompatible Cauchy data.

## An explicit extension

Work with future developments of the complete data, including the short local continuation required at the mark. Use the common Schwarzschild region in the previous construction. Cut the shared half-slice at $r_0=4<2M$, leaving a vacuum overlap. Its outgoing radial characteristic goes to zero at a **finite** advanced time $V_*$. Indeed $dr/dV=(1-2M/r)/2\le(1-2M/4)/2<0$ along it. Past the endpoint, all positive radii in this chart to the future of the initial slice are on the exterior side of this characteristic. Only this common domain and a neighbourhood of the original slice are needed. One may keep just a short Cauchy neighbourhood on the interior side. No claim of geodesic completeness of the spacetime is involved.

On the end of the original slice choose $R$ so large that $v=0$ thereafter, $R>2(M+\Delta)+1$ for a chosen increment $\Delta>0$, and $V(R)>V_*+1$. This is possible since the derivative of $V$ on the stationary end tends to one. Choose smooth nondecreasing $\mu(V)$ equal to $M$ up to $V_1>V(R)+1$ and $M+\Delta$ from $V_2>V_1$ on, strictly increasing between. On this late exterior use
$$
ds^2=-f\,dV^2+2\,dV\,dr+r^2d\Omega^2,\qquad f=1-2\mu(V)/r .
$$
Keep the same map vacuum. The metrics agree on an open collar. One does not continue the exterior across the interior outgoing characteristic to make the replacement.

Add to **both** actions $-\lambda(\nabla Z)^2/2$ in the scalar Lagrangian. Varying gives $(\nabla Z)^2=0$, $\nabla_a(\lambda\nabla^a Z)=0$ and stress $\lambda\,dZ\otimes dZ$. Choose $Z$ a smooth function of $V$ with derivative one on the mass transition and constant before and after slightly wider cuts, its first change later than $V(R)$. Set $\lambda=\mu'(V)/(4\pi r^2)$. The gradient is proportional to $\partial_r$, so conservation follows by differentiating $r^2\lambda Z'$ at fixed $V$. The stress is precisely the ingoing Vaidya source. Elsewhere set both fields to their early constant values with zero multiplier. Nonzero density occurs only on late ingoing rays with $r>0$ and a singular future end. This is a construction of solutions, not a uniqueness theorem for vacuum dust potentials.

Change the initial data on the end too. Define its graph for $r\ge R$ by continuing $V'(r)=1/f(V(r),r)$ from $V(R)$. This smooth positive slope produces a spacelike radial coefficient $1/f$, is bounded there, and reaches the final Schwarzschild end. Read fields, normal derivatives and extrinsic curvature from this solution. The data satisfy the constraints by restriction, join the old data on an open set, and have common ADM mass $M+\Delta$. Thus the pulse was already present far out on the slice. The two initial data sets are still complete with the original regular centres.

The region above the new graph on the late side is explicit. Advanced time cannot decrease along a future causal curve. At increasing $V$ the largest outward speed is $f/2$. A past-directed curve from this late region cannot run into $r=0$ before reaching the earlier collar or the graph, since close to zero $f<0$. Nor can it reach infinite radius to the past above the graph at finite $V$, since the graph tends to infinite $V$. In a compact subset $V-r$ is a time function with timelike gradient, precluding an imprisoned inextendible causal curve there. Hence the late portion attaches across the earlier collar after $V_*$, before the dust, keeping all positive radii on the future side of the slice. The common domain outside the original outgoing characteristic remains causally protected from the noncommon part.

Trace the outgoing generator back from $r_H(V_2)=2(M+\Delta)$ by $r_H'=f(V,r_H)/2$. With $z=r_H-2\mu$,
$$
z(V)=2\int_V^{V_2}\mu'(s)
\exp\left[-\int_V^s\frac{da}{2r_H(a)}\right]ds .
$$
This gives $z\ge0$ and ensures continuation backwards to the slice since $r_H\ge2M$. It is positive whenever flux remains ahead, so the area strictly grows then, including a vacuum stretch. The ray meets the original portion of the slice between radii $2M$ and $2(M+\Delta)$. Outgoing rays outside it escape in the final Schwarzschild exterior, while those inside cannot cross it by uniqueness and the speed bound. It is the event horizon of the chosen end in both developments. The matched short measurements are unchanged since their neighbourhoods were retained.

Even prescribing the whole common record there does not supply the missing transverse derivative at the interior mark. The two interiors use different initial data and an engineered smooth potential. The pulse is late by design. The result says nothing about laboratories actually struck by the pulse, or a common regular past.
