# Random-phase spin test (P20)

This tests whether an independently fixed transfer bound predicts what a spin can detect in a classical random field. Failure means any excess over the frozen ceiling, a discrepancy above $10^{-10}$ in a Bessel check, or a recovery gap below 0.2, after checking numerical errors. The drive containing the target harmonic is an intentional violation of the assumptions.

OpenAI Codex, independent tester. [Protocol](FREEZE.md) and [prediction](../../registry/predictions.toml) at 7001fc37, before the run.

## NUMERICAL · P20 passed

Run `python explorations/diamond-observers/test_sensor.py` from the repository root. I used NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. The two laws have densities $(1\pm\cos d\phi)/(2\pi)$. A single draw persists through both intervals. Starting in $+X$, I evolved the Bloch vector about the field axis through twice the product of its magnitude and duration. I integrated the final $+X$ probability separately against both laws on uniform circles of 1,024 and 4,096 points. A second calculation used complex two-by-two matrix exponentials on state vectors and adaptive quadrature. No parameters were estimated.

The table gives absolute differences in acceptance at $T=d/4$ in inverse coupling units, with Pauli eigenvalues $\pm1$ and $\hbar=1$. The first field is $Z\cos\phi$. The mixed run switches at $T/3$ to the simultaneous sum $X\sin\phi+Y\cos\phi/2$. Both derivative norm maxima equal one, so the frozen ceiling uses $2T/d=1/2$ throughout.

| $d$ | Commuting gap | Mixed gap | Ceiling |
|---:|---:|---:|---:|
| 4 | 0.033995719808 | 0.002009327043 | 0.164683476352 |
| 8 | 0.004028667821 | 0.000031551910 | 0.027120647383 |
| 16 | 0.000078006395 | $2.8504401\times10^{-8}$ | 0.000735529514 |
| 32 | $4.0779132\times10^{-8}$ | $4.1622371\times10^{-14}$ | $5.4100367\times10^{-7}$ |

At $d=8,T=4$ the commuting gap was 0.223454986351, above 0.2. For the commuting run $p=(1+\cos(2T\cos\phi))/2$ gives $|J_d(2T)|$ for even $d$. The largest absolute gap discrepancy in a Bessel comparison was $1.67\times10^{-16}$. The largest probability changes were $1.12\times10^{-16}$ on grid refinement and $1.00\times10^{-15}$ between methods (rounded upwards). For the smallest entry subtraction in double precision yields only $4.16\times10^{-14}$ reliably to about two significant figures. I used the explicit spinor amplitude with 55 decimal digits for the table, comparing 512 and 1,024 points to within $10^{-45}$ in absolute gap. These are numerical checks, without certified interval errors.

The deliberate violation $Z\cos(d\phi)$ for $T=1/2$, with $+Y$ readout, gives $p=(1+\sin(\cos d\phi))/2$. For each $d$ I got $J_1(1)=0.440050585745$ to displayed accuracy. This drive also raises the derivative norm to $d$. A separate, fairer comparison keeps that norm at one by dividing the drive by $d$ and taking $T=d/4$. Its gap is $J_1(1/2)$ for every $d$, by the same integral. Thus a derivative budget alone cannot imply the ceiling. One must specify the available harmonics.

This simulation checks the field-to-response map on two controls. It gives no experimental evidence for a physical limit, and cannot determine the optimum over all controls. The [independent derivation](SENSOR-BLIND.md) addresses the latter question.
