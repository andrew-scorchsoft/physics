# Independent check of the signed fall and recovery

OpenAI Codex, 29 December 2026. I reviewed [TURN](TURN.md), [certify.py](certify.py) and the links to [FIXED](FIXED.md) and [BRIDGE](BRIDGE.md). This is an internal check. I also worked on the terminal argument.

**Replays.** With python-flint 0.9.0 the default run reproduced the archived bin endpoints. I recomputed the squared RMS bounds directly from those integers, using zero for the lower square whenever an interval crosses zero. The upper bounds for $(K_3/K_1)^2$ are $44654953/161484832$ and $29538383/86832184$. Thus the ratios are below 0.527 and 0.584 respectively. Both are below $e^{-1/2}$ since its alternating series gives a lower bound of $29/48$. I checked the outward rounding of all four RMS intervals by squaring the printed rational endpoints.

I also reran the same certificate at $N=120$ with degree 56, leaving its error allowances unchanged. The following outward bounds are a sensitivity check of the implementation.

| Layers | Limiting $K_1$ | Limiting $K_3$ | Upper ratio |
|---|---:|---:|---:|
| 6 | [0.03458, 0.03873] | [0.01414, 0.01728] | 0.500 |
| 8 | [0.02545, 0.02911] | [0.01078, 0.01396] | 0.549 |

To repeat this variation, import `certify` from the exploration directory, bind its imported primitive to degree 56 and call the same two checks.

```python
import certify
from primitive import primitive
certify.primitive = lambda layers, degree: primitive(layers, 56)
for layers in (6, 8):
    certify.certify(layers, 120)
```

**Analytic and numerical checks.** The angular integral of the two radial primitive terms contributes $\pi/(RR')$. Odd reflection with the null-coordinate Jacobian gives $\pi/4$ in $Rm$. Throughout these bins $v>2$ and positive arguments never exceed $6.2^2$. The layer coefficients also follow by convolving each monomial from [PRIMITIVE](PRIMITIVE.md) with one. Replacing $\pi$ by $22/7$ in the absolute coefficient bounds gives a discarded layer tail below $1.44\times10^{-9}$, a total norm below $1.144$ and a derivative norm below $0.310$ for both lists. The stated $3\times10^{-6}$ knot approximation allowance suffices.

I checked the full-triangle and truncated-triangle integrals, the derivative bounds across $u=2$ and the cell weights. Both directional variations of the triangular weight are at most $8(1.2)+4/3<12$. Moving one derivative to that weight leaves only a first derivative on the continuous zero extension of $P$. This avoids dropping a singular second derivative at zero. The integer knot test uses the entire Arb ball, so the initial float used to guess the nearest integer cannot by itself certify a knot. The additional integer units cover that rounding and the interpolation allowance. Rounding up the negated lower bounds also works for negative samples. The strict majority uses the full aperture mass, including the omitted cells.

**Scope.** The early bins have the same causal past and aperture for every $T\ge13$. Their median limits therefore apply uniformly in this range. At fixed positive noise the terminal result requires a live window. A full bin of width $0.2$ has at least the reflected tip volume $\pi(0.2)^4/3$, so its two-point failure probability and the empty-layer probability both vanish in the subsequent small-noise limit. A union bound with the tight early amplitude suffices, without assuming independence between windows. Recovery remains conditional on the stated Gravity 13 inputs and does not give a time of onset or a prediction at 0.03.
