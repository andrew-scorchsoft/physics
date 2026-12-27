# What would kill each idea (written before any proof or run)

| Idea | What would kill it | First test |
| --- | --- | --- |
| For K = f(L), f entire, repeated insertion gives F(L) with F = f/(1−λf), and noise grows exponentially only if F has a singularity | For exp(L), F is singular except at m² = 2e^{−γ} (m = 1.0597). If noise grows there, or stays flat at m = 1.2 or 1.5, the idea is dead | Scan m across 1.06 |
| So the fall at m = 1 is an artefact of finite time, close to that special mass | Noise at m = 1 still falling at τ of many hundreds, with no growing part when its nearest pole is run alone | Long sparse runs |
| Any bounded function of the *count* grows once it is repeated | A bounded k(n) whose repeated sum stays flat | k(n) = ½ L_n(m²/2), mass split between kernel and insertion |
| A localised potential is harmless | A static box whose noise grows however small the box or the potential | Exact 2D equation and runs |

## What happened

- Row 1 survived. Noise dies at m = 1.0597, and grows at 1.0 and 1.1.
- Row 2 survived. At m = 1 the noise falls until τ of about 200, then grows. The nearest pole alone reproduces it.
- Row 3 survived. 10% of m² added by insertion is enough to make the noise turn up.
- Row 4: harmless when small or weak, but **killed** for large or strong static boxes. Those grow.
- A fifth idea, that exp(L) makes the growth of light fields slower than any power of m, was **killed** by the runs: the rate goes like about m².
