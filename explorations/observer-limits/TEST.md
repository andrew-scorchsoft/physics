# Five sensor settings and an independent check of integrated current

OpenAI Codex, independent tester · 28 December 2026

## NUMERICAL · P23 passed

The test checks whether the label transformation and the two specified phase distributions give the contrast in [SENSOR](SENSOR.md), including the cost of preparing and reading the sensor. A resolved discrepancy above $10^{-10}$ in any absolute gap, including with the long drive off, would fail [P23](../../registry/predictions.toml), frozen at `422b090b` before the run. No parameters were fitted.

Run `python explorations/observer-limits/check_sensor.py` from the repository root. I used NumPy 2.3.5 and mpmath 1.3.0. The [script](check_sensor.py) evaluates the Bessel sum only as a comparator, after both simulations for each size.

* **Direct evolution.** On shifted uniform circles of 1,024 and 2,048 points I diagonalised the symmetric spin Hamiltonian for each nonzero label at each input angle. In the basis with $k$ spins excited the raising entry for $m=|j|$ spins is $e^{i\,\mathrm{sgn}(j)\phi}\sqrt{(m-k)(k+1)}\pi/(2s)$. I evolved the initial down state for $s=\pi n/2$, checked full transfer, compensated the known spin phase and applied the rectangular Fourier isometry. The two equal branches share the same amplitudes through this stage. I evolved them with opposite diagonal fields, applied the known label phase to the first and summed the two output bit probabilities separately over all $Q=2d+1$ labels. They sum to one within $10^{-13}$. I averaged the plus bit under each law $(1\pm\cos d\phi)/(2\pi)$ using the same persistent angle throughout.
* **Independent integration.** With 50 decimal digits I integrated in $x=\phi-h$ on $Q$ equal panels, using 16 then 24 Gauss–Legendre points per panel. The commuting spin rotations give the label probability $[\sin((2n+1)x/2)/\sin(x/2)]^2/[(2n+1)Q]$ by a geometric sum. Conditional acceptance is $(1+\cos(dh+z\sin x))/2$. For efficiency I averaged the outer products of $(1,\cos dh,-\sin dh)$ over the actual labels. Angle addition then evaluates the product of each phase density and the conditional acceptance without assuming any exact cancellations on the grid.

The three angle-independent unitaries enter via their actions on the occupied states, each charged $\pi$ for a Hermitian logarithm. The spin Hamiltonian and its derivative have peak norm $m/n$ in each block. The long drive and its derivative have peak norm one. All durations exceed the minimum of one. At the first deadline $T=d/2$ the long pulse lasts $(d-6\pi-\pi n)/2$. At the extended deadline it lasts $d/2$. The off control idles through the long slot, so either deadline gives the same calculation.

| $d$ | $n$ | Gap at $T=d/2$ | Gap with $z=d$ | Off, direct simulation |
|---:|---:|---:|---:|---:|
| 64 | 4 | $9.35483583419\times10^{-11}$ | 0.422379029623 | $1.11\times10^{-16}$ |
| 125 | 5 | $5.12374078140\times10^{-8}$ | 0.417538416461 | $1.11\times10^{-16}$ |
| 216 | 6 | $8.90163186517\times10^{-7}$ | 0.414188356760 | $8.88\times10^{-16}$ |

The two driven columns use the higher-precision simulation. Over all nine tests the maximum absolute gap errors were below $8.89\times10^{-16}$ for direct evolution and $2.75\times10^{-50}$ for quadrature. Refinement changed individual acceptance probabilities by less than $8.89\times10^{-16}$ and $9.17\times10^{-33}$ respectively. The finer runs agreed on each acceptance probability within $4.71\times10^{-16}$. These are observed numerical differences, without rigorous error enclosures. At $d=64$ even a zero answer at the first deadline would pass the frozen tolerance. Direct evolution resolved $9.3548169\times10^{-11}$ there, and independent quadrature resolves the extra digits. The agreement checks this finite protocol only. It gives no evidence about laboratory noise or unrestricted optimality.

## D184 · Independent audit of the integrated-current corollary

The question for transport is whether a contact can transfer a logarithmically growing number of particles beyond $2t/\pi$ when one only asks about the mean. I tried to break the [corollary](REF184.md) at the change of pulse strength, the time reversal and the conversion of one-particle leakage into transferred charge. I found no gap. This is a mathematical check with no empirical input.

**Stronger pulse.** In [PULSE](PULSE.md) put $b=\kappa/u$ on $I_d$ with $0<\kappa\le1$. The supremum is at most $d^{-17/20}$, smaller than the available slack of order $d^{-2/5}$ off the central plateau. The exact integrated perturbation is $A=(\kappa/20)\log d$. On the translation-invariant path the log-scale cross bound $C\exp(-|v-z|)$ is integrable in the difference of scales. The squared commutator norm is at most $C'\kappa^2\log d$, uniformly in $\kappa$. The seminorm inequality for the phase exponential uses a global Lipschitz bound, so a phase of order $A$ poses no small-angle restriction.

The uniform finite-chain comparison needs care because $A$ can now grow as $\log d$. The generator bandwidth $O(d^{1/4})$ times $\lceil(\log d)^2\rceil$ is still $o(d^{7/20})$. The exponential series tail after that many terms with argument $O(\log d)$ beats every inverse power by the factorial bound. The factor $\exp(O(A))$ in replacing the banded generators is only polynomial. For the local error use **unitary** Duhamel on the original propagators, so no such factor multiplies the error $O(d^{-9/20})$ in the central region. Converting to a Hilbert–Schmidt bound costs $O(d^{7/40})$ and integrating costs $A$. The central error is $O(d^{-11/40}\log d)$, and the infinite-path squared tail costs $O(d^{-7/20}d^{1/5}\log^2 d)$. Even after multiplying the combined norm error by $O(\sqrt{\log d})$ it vanishes. This verifies the uniform $C\kappa^2\log d+o(1)$ bound, essential when choosing a small fixed $\kappa$.

**Reverse order.** If the first pass is $U=U_N\cdots U_1$, each hopping step obeys $MU_i^\dagger M=U_i$ for the one-particle alternating sign $M$. Replaying the steps backwards therefore gives $U_1\cdots U_N=MU^\dagger M$, also in the continuous limit. This uses purely off-diagonal hopping in the construction. No sign gate or reversal of arbitrary diagonal controls is assumed. The ideal half mirror gives $W=U_*^\dagger M U_*=M e^{-2iHT_*}$, which exchanges the halves by a spin rotation through $\pi$. Put $A_L=PKP$ and $C_L=(1-P)KP$. Then
$$
 PVP=M(A_L^\dagger W C_L+C_L^\dagger W A_L),
 \qquad \|PVP\|_{\rm HS}\le 2\|C_L\|_{\rm HS}.
$$
Both diagonal terms vanish by the exact exchange. This avoids assuming a time-dependent first pass can simply be squared.

**Mean and upper bound.** The filled left input has one-body density $P$, so the final left mean is $\operatorname{Tr}(PVPV^\dagger)=\|PVP\|_{\rm HS}^2$. Its decrease bounds $\|U_{\rm many}^\dagger Q U_{\rm many}-Q\|$ from below. At $t_d=\pi d/2-(\kappa/10)\log d$ the excess is therefore at least $(\kappa/(5\pi)-4C\kappa^2)\log d-o(1)$. A fixed sufficiently small $\kappa$ works, and idle time to the next size costs at most one particle against the linear benchmark. For the [Gaussian upper bound](CONTACT-INDEPENDENT.md), the returning width has identical endpoints, so the two endpoint corrections cost $O(s)$ in the averaged log norm independently of the lengths. Each half integrates $1/(4w^2)+(w')^2/(2\pi)$ to $[1/(4b)+b/(8\pi)]\log(1+bt/2)$. Doubling at $b=\sqrt{2\pi}$ gives the stated coefficient $1/\sqrt{2\pi}$. Taking the derivative at zero on each fixed finite path, with both signs, bounds the operator norm uniformly before the supremum over lengths.

This supports $2t/\pi+\Theta(\log t)$ for the supremum of integrated current under the stated cap. It leaves open the optimal logarithmic coefficient and whether comparable savings can preserve a fixed interference gap. A logarithmic bound on the sum of leakage probabilities alone gives no positive lower bound for the product of the survival probabilities.
