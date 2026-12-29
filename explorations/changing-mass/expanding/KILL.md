# What would kill the frozen rule in an expanding universe?

*29 December 2026. Written before any code or run in this folder.*

**The rule.** K(y,x) = k_{μ(x)}(N(y,x)) − (1/ρ) Σ_z (μ(z) − μ(x)) k_{μ(x)}(N(z,x)) K(y,z). N counts the points between two events, and k_μ is exact on average in flat space for one constant mass.

**What it feeds:** whether a web can carry a field whose mass switched on while the universe was expanding, as real particles' masses did.

## Tests, cheapest first

| Test | Killed if |
| --- | --- |
| **X1. Constant mass, on paper** | A constant mass gives the rule nothing to insert, so it's k_μ(N), and N knows only volume. A heavy wave's phase is mass × elapsed time. If volume and time disagree by δτ in an expanding universe, the phase is off by mδτ. Killed if mδτ passes 1 while Hτ is still tiny, and it keeps growing |
| **X2. Real numbers** | X1's time is far shorter than the time the Higgs field took to switch on, or than a trapped electron is watched |
| **X3. Repair: a label for curvature** | A kernel exact in de Sitter space, put in the same formula, isn't exact or isn't quiet |
| **X4. Repair from order alone** | No cheap quantity read from the order gives the right phase, or the average gets no better as density rises, or the noise after a switch isn't below the step-by-step rule's |
| **X5. Can any rule do it?** | Killed for good, in a stated class, if being exact on average over curved webs forces exponential noise |

## What I expect, before running

- **X1 kills it.** On paper, in 2D de Sitter space, a diamond of duration τ has volume (4/H²) ln cosh(Hτ/2). So √(2V) = τ(1 − H²τ²/48 + …), and the phase error is about mH²τ³/48. That reaches 1 at τ = (48/mH²)^{1/3}, far less than 1/H when m is far more than H.
- **The step-by-step rule stays exact in every 2D spacetime** (KNOWN as a formal argument: [1701.07212](https://arxiv.org/abs/1701.07212), section 3.1), because each stop adds up a² with the density. It keeps its noise.
- **X3 should pass in de Sitter space**, because the exact wave there depends only on elapsed time, so only on volume. But H has to be told to the rule.
- **X4:** the longest chain between two events measures elapsed time in any smooth spacetime. It's the obvious thing to try.
- **X5:** I expect a no-go like Theorem C, with the bumps put in the geometry in place of the mass.

## Rules for the tests

- Two dimensions first, with the exact wave from a direct solution of the wave equation, checked against the closed form in de Sitter space.
- De Sitter (a grows exponentially) and a radiation-like universe (a grows like the square root of time).
- A step switch of the mass in time, on sprinkled webs, beside the step-by-step rule on the same webs.
- Four dimensions on paper or by an averaged equation only.
