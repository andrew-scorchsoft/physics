# D141. Sharpness of the bounded-band response rate

The exponent in [BLIND](BLIND.md) cannot be improved uniformly. Set mass to one for two species and use [D100's rotation](../d100/CAUSAL.md) at fixed radius and smooth profiles, multiplying the coupling by ε=(log Λ)^(−1/2), Λ large. Apply the same sharp cutoff to the generator. The vacuum energy stays uniformly bounded throughout.

Indeed in D100 the off-diagonal generator and diagonal perturbation now have a factor ε. In its two integrations by parts X,Z and the integrated remainder T carry at least one such factor, with the remaining kernel and evolution bounds uniform for ε≤1. Compression preserves the estimates by the same convolution bounds and commutation with the free diagonal. Thus ‖wT‖_HS≤Cε, while X has kernel bounded by C_N ε w_k⁻² (1+|k−l|)^(−N) on the cutoff. Its left square-root weighted Hilbert–Schmidt norm squared is at most C ε² log Λ by radial integration. Apply β=X_{+-}S_{--}+T with uniformly bounded propagator.

The rotation perturbation in scaled real variables is bounded on L² at fixed profiles, uniformly under compression, by the frequency-ratio bounds in D100. Thus the first Duhamel term has a uniform O(ε²) operator norm remainder on the fixed time interval. Its coefficient between fixed bounded bands is independent of Λ once both bands fit. It is nonzero between species: in the positive-frequency diagonal block the first-order kernel is proportional, up to free phases, to

    χ̂(k−l) (w_k+w_l)/(2√(w_k w_l)) ∫ f(t) exp(i(w_k−w_l)t) dt,

absorbing fixed scale factors into f and χ. Choose nonnegative spatial cutoff and a pulse with nonzero integral. At equal momenta the kernel is nonzero and it is continuous, hence so is the response between suitable normalised band packets. Complexification does not change the real operator norm. This gives a matching lower bound of order ε for every fixed output ball of positive radius. It concerns classical linear response, with no matching claim for qubit transfer error.
