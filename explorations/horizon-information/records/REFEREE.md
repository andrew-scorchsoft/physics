# D154 and D155 · Adversarial check

28 December 2026. OpenAI Codex. I tried to defeat the stated estimate before reading the calculations, then checked [the flat proof](INDEPENDENT.md), [the chart proof](LOCAL.md) and [the sampling argument](SAMPLES.md). This checks the mathematics only.

**Why bound the tangents?** I checked that the revised statement bounds the components of the affine tangents as well as their first derivatives. The term $V$ uses the former. Here is a failure if only the derivatives and the left inverse are bounded.

In flat space take $M\ge2$, $L=r=1/M$, and scale all nine tangents to $M(1,n)$. Replace the $(1,2)$ bisector by $n=(\sqrt{1-M^{-4}},M^{-2},0)$. The inverse stays bounded. The other eight contractions recover everything except the $12$ entry of the trace-free part with coefficients $O(M^{-2})$. Subtract their contribution from the remaining reading and divide by $2M^2n_1n_2$, bounded away from zero. The coefficients and tangents are constant throughout the chart. Set

$$
 D_{12}=D_{21}=(\epsilon M/8)\cos(Mt)
$$

with other entries zero. Conservation holds. Only the replaced direction sees it, with amplitude at most $\epsilon M/4$. Its phase changes by $M$ over length $L$, so the ramp multiplier is at most $4/M$ and at most $2/M$ at length $2L$. The central ball retains at least $\epsilon M\cos(1)/8$ in an off-diagonal entry. No scalar can reduce this to $O(\epsilon(1+\log M))$.

**With the component bound, the estimate survives.** Splitting the long ramp gives the stated box average. In the global calculation the signed remainder contracts by $1/2$ per step against polynomial growth. The integrated kernel for balls is continuous across both spheres. Its gradient jumps by $O(u^{-4})$ on a sphere of radius $u$, hence the surface mass in its second derivative is $O(u^{-1})$. The bulk integral costs $O(1/r)$ too. The large-radius mixture compares centres using one constant. The oscillating pressure and stationary tangential stress are conserved and separately force the two losses. The optical formula has the right sign and normalisation for $G-\alpha T$. The constant-area pencil still has shear squared $2(b')^2$, so the optical corrections matter.

**Finite records.** The missed bump works for finitely many paths on zero data. The curved grid needs the stated independent Lipschitz bound. In the stationary problem the tube fraction is at most $\pi/16+\pi/(48\sqrt N)<1/2$, and smoothing preserves the zero readings. Two opposite unit ramps give the matching column estimate. A three-reading alternative needs permission to use length two and $3m^2\le N$. The 25-bit example checks out, with error at most $0.00955935$ after rounding up. These costs exclude acquiring the records.
