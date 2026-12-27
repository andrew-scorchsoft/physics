# Can two different event horizons have the same history?

**D60 · Classical general relativity · Research note, 27 December 2026**

Imagine receiving the area of every round section of a growing event horizon. Someone has even marked equal steps of an affine parameter along its light rays, so an arbitrary change of clock cannot disguise the growth. Could you tell a black hole gaining mass from the limit of what an observer can ever see in an expanding universe?

**Sometimes the two records agree exactly.** Below a sharp radius, even the pullback of the matter stress tensor to the horizon agrees in the example below. Sending light in the other future null direction separates the two cases immediately. Near the limiting radius there is a cost to matching the record. A black hole that has copied a fixed stretch of cosmic history needs an increasingly intense future burst of accretion.

This is a test for proposed reconstructions of spacetime from horizon data. It does not put a universe inside a black hole. We compare two solutions of Einstein's equations. Their sources differ. We have no microscopic model of information storage and make no claim of priority. No specialist has checked these arguments.

## What would rule this out?

A growing null sphere might miss the true event horizon. Negative mass or negative incoming energy would make the construction much less interesting. A mismatch of affine parametrisation would make the comparison too weak. Finally, an alternative mass history that stays below the flux bound would invalidate the quantitative conclusion. We address these tests below.

## The record and the two spacetimes

Use $G=c=1$, four dimensions and signature $(-+++)$. The record consists of a family of round cuts, the same future affine parameter $\lambda$ on every generator up to a common positive affine change, the degenerate metric $R(\lambda)^2 d\Omega^2$, and the covariant pullback of the matter stress tensor. The areal radius is $R=\sqrt{A/(4\pi)}$. This choice excludes clocks away from the horizon, the transverse derivative of the metric, and any label saying which way the light is travelling. A prime means $d/d\lambda$.

* In a spatially flat, expanding Friedmann–Lemaître–Robertson–Walker (FLRW) universe with positive dust density and $\Lambda>0$, take the future event horizon of a central comoving observer. Write $H=\dot a/a$, $H_\Lambda=\sqrt{\Lambda/3}$ and $R_N=1/\sqrt{\Lambda}$. A dot here means $d/dt$ in cosmic proper time.
* For the comparison take an ingoing Vaidya–de Sitter black hole with the same $\Lambda$, positive mass and smooth nonnegative influx. After a finite advanced time the mass is constant and the exterior is subextreme Schwarzschild–de Sitter. We use the black-hole boundary associated with this exterior. A black hole can already be present when recording begins.

**Proposition 1.** A finite FLRW record $0\leq\lambda\leq b$ starting at a positive cosmic time occurs on such a black-hole event horizon if and only if $R(b)<R_N$.

### The cosmic side

The flat FLRW metric is $-dt^2+a^2(d\chi^2+\chi^2 d\Omega^2)$. Ingoing radial light rays have $d\chi/dt=-1/a$. The limiting ray obeys

$$
R=a(t)\int_t^\infty \frac{ds}{a(s)},\qquad
\dot R=HR-1,\qquad d\lambda=a\,dt.
$$

The last choice is affine since $t''+H(t')^2=0$. The dust equations give $H^2=H_\Lambda^2+8\pi\rho/3$ and $\dot H=-4\pi\rho$. As $H$ decreases strictly to $H_\Lambda$, bounding $a(t)/a(t+u)$ between $e^{-H(t)u}$ and $e^{-H_\Lambda u}$ gives $1/H<R<1/H_\Lambda$. Thus

$$
R'=\frac{HR-1}{a}>0,\qquad R''=\frac{R\dot H}{a^2}<0.
$$

The dust has four-velocity $\partial_t$. Its only nonzero stress component on the horizon in the generator and angular basis is $T_{kk}=\rho/a^2=-R''/(4\pi R)$, with $k=d/d\lambda$.

### Reconstructing a black hole

In advanced coordinates the line element and null dust are

$$
ds^2=-f\,dv^2+2\,dv\,dr+r^2 d\Omega^2,\qquad
f=1-\frac{2m(v)}r-\frac{\Lambda r^2}{3},\qquad
T=\frac{m_v}{4\pi r^2}\,dv\otimes dv,
$$

where $m_v=dm/dv$. The outgoing radial null and affine equations are $R'=v'f/2$ and $v''=-f_r(v')^2/2$. Define $S=2R/v'>0$. Then $S'=f+Rf_r=1-\Lambda R^2$. **Every** such ray has the following form, and substitution verifies the converse.

$$
S=C+\int_0^\lambda (1-\Lambda R^2)\,du,\qquad
v'=\frac{2R}{S},\qquad
2m=R-\frac{\Lambda R^3}{3}-SR'.
$$

Here and below the integrand uses $R(u)$. Differentiation gives

$$
m'=-\frac{S R''}{2},\qquad
m_v=-\frac{S^2R''}{4R},\qquad
T_{kk}=\frac{m_v(v')^2}{4\pi R^2}=-\frac{R''}{4\pi R}.
$$

All angular components vanish, so the two stress pullbacks agree. Including vacuum energy would add the same multiple of the induced metric. Both sources obey the dominant energy condition. Both congruences have expansion $2R'/R$ and zero shear by spherical symmetry. The focusing equation already relates these data, so they do not count as independent confirmations.

### Proving event-horizon status and the threshold

Suppose $R_b=R(b)<R_N$. Continue the cosmic slope after $b$ by multiplying it by a smooth nonincreasing cutoff that starts at one and ends at zero. Choose the interval short enough that the final constant radius $R_f$ lies strictly below $R_N$. The continuation has $R'\geq0$, $R''\leq0$. Any choice

$$
0<C<\frac{R(0)-\Lambda R(0)^3/3}{R'(0)}
$$

gives positive initial mass. The reconstruction then gives increasing $v$, nondecreasing mass and a smooth final static exterior. One can extend the mass slightly to the past using the original record and then smoothly switch off $m_v$ towards the past over a short enough interval to retain positive mass.

In the final region $S$ grows linearly, so $v$ runs to infinity. The limiting sphere has $f(R_f)=0$ and $f_r(R_f)=(1-\Lambda R_f^2)/R_f>0$. This selects the smaller positive root, the black-hole horizon. The larger root is the cosmological horizon. In the final static patch outgoing rays just outside the smaller root can reach the exterior and pass through the future cosmological horizon into the expanding region. Those just inside run towards the singularity. Future infinity there is spacelike. We use the component adjoining this exterior in the usual extension across the cosmological horizon.

Trace that separating ray backwards. Uniqueness preserves the ordering of outgoing radial rays at positive radius. At finite $v$ nearby outer rays stay outside and reach the final exterior. Inner rays that survive to the final epoch stay inside. A causal curve with $dv>0$ has $dr/dv\le f/2$, and one with $dv=0$ can only go inwards. Thus no faster signal changes the separation. This verifies the global boundary condition.

Conversely a smooth black-hole generator ending on a subextreme static horizon has final slope zero and $R''\leq0$ by the flux identity. Its earlier radius cannot exceed $R_f<R_N$. This proves Proposition 1 without needing a general area theorem.

## The cost of continuing the record

**Proposition 2.** Put $p=R'(b)>0$, $J=\int_0^b(1-\Lambda R^2)d\lambda$, with $b>0$. Every matching black hole in Proposition 1 satisfies

$$
F_{\rm peak}=\sup_{\lambda\ge b}m_v
>\frac{(Jp)^2}{4(R_N^2-R_b^2)}=:L_b.
$$

The product $Jp$ survives any common affine rescaling. The flux uses the geometrically normalised Kodama field $K=\partial_v$ in these coordinates, so $m_v=4\pi R^2 T(K,K)$. It is a mass rate in geometrised units. It differs from both the flux along the horizon generators and an infaller's measured energy density.

**Proof.** Until the final plateau set $P=SR'=Rf>0$. Since $dv/dR=2R/P$, differentiating $P=R-\Lambda R^3/3-2m$ yields

$$
\frac{d(P^2)}{dR}=2(1-\Lambda R^2)P-8R m_v.
$$

Integrating up to $P(R_f)=0$ gives $(Jp)^2<P_b^2\leq4 F_{\rm peak}(R_f^2-R_b^2)$. This proves the bound. With a mass-rate cap $F$, even some subcritical records are excluded, namely those for which $R_N^2-R_b^2\leq (Jp)^2/(4F)$.

**Sharp leading coefficient.** Fix the start and affine scale of a dust record. Let $b$ increase towards its finite crossing of $R_N$. Then $J,p$ tend to positive finite limits and $\Delta=R_N-R_b\downarrow0$. Taking the infimum over the allowed masses and smooth continuations,

$$
\frac{\inf F_{\rm peak}}{L_b}\longrightarrow1.
$$

To see this choose $C/J\to0^+$, $\eta=\sqrt{\Delta/R_N}$, and a target deceleration $D=(1+\eta)p^2/(2\Delta)$. A constant $-R''=D$ for time $p/D$ would consume radius $p^2/(2D)=\Delta/(1+\eta)$. We can smooth both ends within the remaining margin.

In detail, use a transition width $w=\eta^2 p/D$. Over the first $w$ blend the cosmic deceleration smoothly into $D$ with a flat-ended monotone step. Hold $D$ for a time $l$, then blend it into zero over another $w$. The cosmic deceleration stays bounded near the crossing. For small $\Delta$ both transitions lie in $[0,D]$. Choose $l$ so the integral of the deceleration is exactly $p$. This gives $p/D-2w\le l\le p/D$. The remaining slope stays nonnegative, is at most $p$ during the first transition, and thereafter lies below a line of slope $-D$ starting at $p$ at time $w$ until the final transition. The total growth is at most $p^2/(2D)+2pw<\Delta$ for sufficiently small $\eta$. Thus the smoothed continuation qualifies. During it $S=J+C+O(p/D)$ and $R\ge R_b$, so $F_{\rm peak}\le (J+C+O(p/D))^2 D/(4R_b)$. Dividing by $L_b$ proves the limit. The [finite-radius calculation](events_optimum.md) gives the exact infimum at fixed $b$.

The divergence concerns **future** accretion for an increasingly long matched record. It does not require an infinite total mass or a flash on the observed interval. Allowing the starting cut to move with the ending cut can shrink $J$ and removes the stated inference.

## Quantifying the dust example

Let $y=(\rho/\rho_\Lambda)^{1/3}$ with $\rho_\Lambda=\Lambda/(8\pi)$. Since $y\propto1/a$, the event-horizon integral gives

$$
H_\Lambda R=\frac{1}{y}\int_0^y\frac{du}{\sqrt{1+u^3}}.
$$

This mean decreases strictly from one to zero as $y$ increases. It crosses $1/\sqrt3$ once. Numerically the crossing has $y=2.79014969144$, $\rho/\rho_\Lambda=21.7211348269$ and $\Omega_\Lambda=0.04401188619$. Matching is possible on the earlier, higher dust-density side. These numbers describe an ideal flat dust and vacuum model. They are neither a measurement of our Universe nor a collapse threshold for its matter.

## Two controls

**A transverse measurement breaks the tie.** Choose the other future null normal $n$ with $k\cdot n=-1$. On the black-hole side $n=-\partial_r/v'$ gives $\theta_n=-S/R^2<0$. In FLRW, $n=(a/2)(\partial_t+a^{-1}\partial_\chi)$ gives $\theta_n=a(HR+1)/R>0$. The signs survive positive rescalings. The same affine growth thus allows opposite transverse behaviour. The two spacetimes even have different local curvature scalars, since dust has a nonzero four-dimensional stress trace and null dust has zero trace.

**Changing the cosmological constant removes this cutoff.** Set $\Lambda=0$ only on the Vaidya side. The same formulae with $S=C+\lambda$ match the whole future dust record from any positive time with small enough $C>0$, including its matter pullback when vacuum energy stays on the geometric side. The bounded concave radius tends to $R_\infty=1/H_\Lambda$ and $\lambda R'\to0$ by integrating the slope over $[\lambda/2,\lambda]$. Thus $v\to\infty$ and $m\to R_\infty/2$. For a neighbouring outgoing ray $r=R+d$, one has $dd/dv=md/(rR)$. A positive gap grows without bound, since a bounded positive gap would grow at least exponentially. Then $dr/dv\to1/2$ and the ray escapes to future null infinity in the asymptotically Schwarzschild exterior. A negative gap grows in magnitude at least exponentially until the ray hits $r=0$. This is a separate comparison with different vacuum terms and asymptotic settling.

## Prior work and checks

* [Faraoni, equations 48–52 and 61–67](https://arxiv.org/pdf/1106.4427) gives the FLRW event-horizon integral, its evolution and the different criterion for the apparent horizon.
* [Ashtekar and Krishnan, section 2.2.2 and figure 4](https://arxiv.org/pdf/gr-qc/0407042) distinguish the event horizon from a marginal tube in Vaidya collapse. [Ashtekar, Bonga and Kesavan, section III D, equations 3.10–3.11 and figure 3](https://arxiv.org/pdf/1409.3816) give the positive-$\Lambda$ metric, stress and causal completion for a finite influx.
* [Hayward, Shiromizu and Nakao, theorem 4](https://arxiv.org/pdf/gr-qc/9309004) already give $A\le 4\pi/\Lambda$ for connected black-hole event-horizon sections under strong future asymptotic predictability, de Sitter asymptotics and the dominant energy condition. We use only the elementary subextreme case. The reconstruction addresses sufficiency and the rate needed for a prescribed history.

A search on 27 December 2026 covered Vaidya affine geodesics, horizon reconstruction, FLRW matching, de Sitter area bounds and peak accretion, including arXiv and web searches restricted to GitHub and Zenodo. We found no earlier example in the sources checked of this paired affine record and flux estimate. The search is incomplete. General characteristic initial data already give good reason to expect that one null metric leaves freedom in the ambient spacetime.

Run [events_check.py](events_check.py) with Python. It checks the symbolic identities, computes the crossing by two routes and integrates null geodesics back from a final static root. The numerical experiment tests particular profiles, leaving the general statement to the proof.

## What remains open

How much does a limit on the rate of change of the influx increase the infimum? Can angular shear or additional matter stresses evade the divergence under a comparable geometric flux constraint? These are questions about the inverse problem in classical gravity. Neither result predicts a new signal in telescope data.
