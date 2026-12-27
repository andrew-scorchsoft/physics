# Can one wave detect an interior change?

D90 and D91 · 27 December 2026 · Before sampling

Keep the G21 cube, $R=4,L=1$, six count coefficients, original pulses and physical scale. Equal priors on $m=1\pm h$. The classifier sees only the noisy outputs from one realisation. No astronomical prediction is involved.

Put $S(u)=v(u)/(v(u)+v(1-u))$, $v(u)=\exp(-1/u)$ for $u>0$, zero otherwise. Use $w(t)=S((t-.55)/.2)S((3.45-t)/.2)$, $Q=4(z^2-y^2)$ and $F=\tanh(12Q)$.

1. Primary directional profile $h=.9w F$.
2. Multiply that profile by $\tanh(4(t-2))$ for an early/late reversal.
3. Positive control $h=.9w$ with no transverse variation.
4. Weaker control $h=.25w$.

The identical homogeneous endpoints give no information. Saturation avoids the factor 25 in D87. These are smooth fixed contrasts bounded by 0.9. The segment averages are $.486F,0,.486,.135$ since $\int w=2.7$. The line rule concerns corresponding local families decreasing as $1/X$. The scalar controls cannot establish directional recovery.

Given both windows let $D$ be their union of connecting diamonds in the slab. Access to every point there gives success at most
$$
 \tfrac12+\tfrac12\sqrt{1-\exp(-2\rho\int_D(1-\sqrt{1-h^2}))}
$$
by the affinity argument in FINITE87. The enclosing box inside the slab has volume at most $2.90\cdot 2\cdot25=145$ since $t-x\in[-1,1]$. Replacing the integrand by its maximum there gives a loose ceiling which does not exclude 55% at the densities here.

## Protocol

* Primary $\rho=12$ with 8 training blocks and 32 held-out blocks of 1,024 draws. Secondary $\rho=24$ with 4 training and 16 held-out blocks of 512. Seeds $900000+100\rho+i$, $i$ starting at zero, training first. Share endpoints, proposals and noise across signs and contrasts. Keep every draw. Check material positives in a separate simulation.
* Use independent Gaussian errors on each physical output at SD $10^{-10}$ (primary) and $10^{-14}$ (sensitivity). For scalar controls compare absolute unweighted reading with a single threshold, larger meaning denser. For directional profiles test the D87 broad odd pair, the eight mirrored bands in NOISE87 and a wider partition of positive $Q$ cut at $.025,.05,.09,.14,.21,.30,.45$ between zero and one. Band gains use $\operatorname{sign}z$ on the positive side with smooth $S$ gates over 5% of the band width at both edges, plus exchanged copies.
* Compare the two unweighted group energies for direction. Also compare counts of channels exceeding a magnitude threshold in each group. For both the scalar and the directional count rules select a threshold $10^k$, integer $-15\le k\le8$, by highest training accuracy, smallest $k$ on ties. Decision ties get half credit. Primary directional rule is the trained wider partition at primary density and noise.
* Estimate the all-decision ceiling for any fixed disjoint peak-one receiver gains at both noise levels and SD $.0096$. Average $\Phi(\sum_j|\Delta_j|/(2\tau))$ where $\Delta_j$ is the coupled difference of physical contributions from receiver point $j$ before gains. Use Gaussian translation and the triangle inequality.
* Use simultaneous 99% empirical Bernstein intervals for up to 128 held-out means with paired equal-prior success or ceiling in $[0,1]$, as in FINITE87 with log factor $\log(51200)$. Require lower bound above 55% for materiality. Report detectable effects over 50% separately.

For D91 try reversal for matched probes. Check whether weighting only the receiver breaks the cancellation. Require a smaller error than the correction on the full inverse including both end counts and the small projected overlap.
