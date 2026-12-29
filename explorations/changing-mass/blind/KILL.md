# What would show each candidate answer is wrong

Written before any calculation was run. Units: D=2, null coordinates u=t+x, v=t-x, proper time^2 = uv, area = uv/2.

| # | Candidate answer | What would kill it | How I try that first |
|---|---|---|---|
| A | No exactly unbiased rule is quiet on all bounded measurable mu (even a rule told the positions). Reason: mu is only seen at the sprinkled points, so a finely chequered mu looks like random labels, and unbiasedness then fixes every "chaos" coefficient. | An unbiased rule whose second moment on random labels falls below the bound W(tau); or the bound failing to grow. | Compute E[K^2] exactly for the best rule I can write down and compare with W. Solve for the growth rate and check it by simulation. |
| B | A rule exists that is exact for all mu and quiet for a step across any spacelike (more generally achronal) boundary. | Mean differs from a PDE solution of the step problem; or second moment grows exponentially with tau. | Simulate mean against PDE; second moment to long tau. |
| C | An explicit rule using only the multiset of labels is exact and quiet when mu = f(u) g(v). | Same as B. | Same as B, with a mu that jumps many times. |
| D | A timelike step is genuinely harder for rule B, but not impossible for every rule. | Rule B turns out quiet there; or every unbiased rule is shown noisy there. | Simulate rule B on it, and an averaged (Rao-Blackwell) rule. |
| E | In the approximate sense (error to 0 as rho to infinity at fixed points) a quiet rule exists trivially by cutting off large values, so that notion is too weak. | The cut-off rule keeps a bias as rho grows. | Prove, check numbers. |
| F | In D=4 no exact rule exists even for one constant non-zero mass, and no rule at any density is uniformly accurate over continuous mu. | Any K(N) with the exact mean; or a rule that separates two backgrounds that differ in a tiny tube round the sphere where the light cones meet. | Look at the power series in volume; check the limit of the second-order term. |
| G | For slowly varying mu the forced extra noise is tiny (of order exp(-rho * cell area)). | A lower bound on slow classes that is not small. | Work out the exact bound for a cell model. |

Also check the definition itself: E[K^2] >= G^2, so if G grows exponentially (mass oscillating in time, parametric resonance) then nothing is "quiet". Any no-go must not be this triviality in disguise.
