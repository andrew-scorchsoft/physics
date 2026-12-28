# Why the almost touching poses are impractical

D167 · [Geometry](TWO167.md) · [Positive contrast](BOUND167.md)

The enormous sufficient count does not establish a lower bound. Here is a different test of feasibility. Assume independent additive Gaussian noise of standard deviation $\sigma\ge10^{-12}$ in the ordinary G21 units. At either profile, $0<a\le10^{-3}$, the total variation distance between the noisy pair and the product of its noisy marginals is **below $10^{-980}$ per trial** for this design. Consequently even an unrestricted decision rule gains less than $N\,10^{-980}$ in success probability from sharing over $N$ independent trials at the same two settings, compared with using fresh points for both readings.

## Control the whole output law

Interpolate in the fraction of shared points as in (2), now differentiating the expected value of an arbitrary event on the two noisy outputs. The common insertion minus the two private insertions gives a mixed difference. Conditional on the two configurations, put $U_i=\Delta_r S_i$. Integrating out the read noise, this difference is the event integrated against the tensor product of two signed Gaussian shifts
$$
 [G_\sigma(\cdot-S_A-U_A)-G_\sigma(\cdot-S_A)]\otimes
 [G_\sigma(\cdot-S_B-U_B)-G_\sigma(\cdot-S_B)].
$$
Here $G_\sigma$ is the centred Gaussian density. Each factor has integral of its absolute value bounded by $|U_i|/\sigma$ by integrating the derivative of the density along the shift. Thus the absolute change of any event is bounded by
$$
 \sigma^{-2}\int_0^1 dt\int dr\,\lambda(r)\mathbb E_t|U_A U_B|.
$$
Expand using the triangle inequality and single out four endpoints exactly as in [§3](BOUND167.md). For any contributing pair per pose the time, axial and in-plane transverse coordinates at **each** of four endpoints are within $7\cdot10^{-7}$ of their faces. Each of those twelve factors is at most $\exp(-14^2)<10^{-85}$ since $1/4-v^2\le7\cdot10^{-7}<e^{-14}$. The other factors are below one. This is the loss caused by the smooth window weights.

Conditional on the fixed endpoints, $\mathbb E_t|D_A D_B|\le3200^2\exp(3135\cdot7\cdot10^{-12})<2\cdot10^7$ from the leg count bound. Each window has volume one, the insertion box has volume 2,400 and $\kappa<1$. The distance is therefore at most
$$
 10^{24}\cdot2400\cdot1.002\cdot10^{-1020}\cdot2\cdot10^7<10^{-980}.
$$
The bound for $N$ follows by replacing one pair law at a time. It also covers thresholds and further independent randomisation by data processing.

This compares shared and independent data **at each hypothesis**. It is not an upper bound of $10^{-980}$ on all information about the pulse. Independent observations may already distinguish the two profiles at a given budget. Nor does it contradict the asymptotic exponent. At sufficiently small amplitude the number of independent pairs available in an inverse-square budget can itself become enormous.

## What remains open

Can a substantially larger overlap, where the window weights are appreciable, produce a useful certified gain for two specified noisy thresholds? In that regime the private response and longer chains in (3) need quantitative control with their signs retained. The present result concerns a simulator of a finite random wave model. It does not predict a measured effect in spacetime, settle wave stability in Q0031 or show a limitation of computation on fixed data.
