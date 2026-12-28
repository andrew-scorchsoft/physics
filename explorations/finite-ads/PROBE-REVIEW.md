# Checks on the three probe examples

D166 · 28 December 2026 · Independent mathematical review of the specified measurements and finite examples. The question is whether a different decision rule can defeat a claimed observational limit with the same inputs. These checks concern the models, with no assessment of priority or specialist review.

## [Half-BPS labels](MICRO.md)

The moment collision, shared excitation $N^2/2$ and first unequal moment follow from the binary product and its first nonzero derivative at one. In particular, a level-zero measurement defeats any general copy bound. For the restricted instrument I checked the sign probability normalisation, the telescoping polynomial, both endpoint scalings and the threshold test.

The dangerous case is a nearly deterministic sign at unit visibility. For $M|t|\le4$ the double sum gives
$1-L^2\ge(M^2-1)t^2/72\ge M^2t^2/80$ since $M\ge4$. Beyond that range the geometric sum suffices. For $M|t|\le1$ the first sine costs an extra factor at most $3M|t|/4$ relative to the endpoint at $r=m$. Its square cancels the small denominator in the Hellinger bound. At $t=0$ the laws agree. Thus the per-step bound survives ideal visibility. Conditional affinity loss adds over the decision tree, including padded stops. The noise impossibility allows separate adversarial biases for the two states.

**NUMERICAL.** The original 50-digit check lost several per cent in a gap of order $10^{-51}$, well below its absolute tolerance. I changed [micro.py](micro.py) to check relative error at 85 and 120 digits. Both runs passed, with 14 binomial tests each. Separately, summing the small minus probabilities as $\sin^2((ft+\phi)/2)$ at $\phi=-(M-1)t/2$ and $M t=10^{-5},10^{-8},10^{-11}$ for $m=2,\ldots,8$ satisfied the same bound. Finite sampling cannot certify the supremum.

## [Circle](CIRCLE.md)

The threshold includes equality. The pair of real modes supplies the factor two. The null has only one history, and even after fixing a seed its probability under the alternative is at least $(1-p)^N$. Randomising the decision on that history gives the stated minimax error. The noisy lower bound uses the alternative relative to the null. The angular packing requires a continuous image interval, so a turning point in the radius dependence does no harm. The two-time cancellation requires calibrated noise and exactly one excited gap.

**NUMERICAL.** [circle.py](circle.py) reproduced nine and 63 slots. I also optimised mixtures of $3^3\,2^4=432$ deterministic two-slot strategies, allowing $0,T/2,T$ at each node and all terminal maps. With the script's mass, cutoff and time, $\beta=2$ and $R=0.8,R_c,1,1.5,2R_c,5$ ($R_c$ the first threshold), the noiseless answers agreed within $10^{-9}$. Summing over ordered records at lengths 3, 5 and 8 reproduced the affinity for flip rates 0, 0.05 and 0.2.

## [Three-qutrit benchmark](PRIOR-CODE.md)

For the first two shares the invertible map $(x,y)\mapsto(y-x,2y-x)$ modulo three leaves the decoded label and a partner equal to the third share. The partner pair is in the same maximally entangled state for every label, so coherence survives. I checked all three share pairs. At tree height two I enumerated all 81 random assignments per label and all 512 subsets of leaves. Exactly 256 subsets gave disjoint label supports, with 27 minimal-size sets of four. The remainder gave identical distributions. This agrees with two authorised branches per node and the backwards support bound for a fixed two-input circuit. It gives no physical radial scale.
