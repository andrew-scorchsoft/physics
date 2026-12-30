# Independent recheck of the fixed-coupling test

OpenAI Codex · 30 December 2026 · No specialist review

I tried to break [the static comparison](ATTACK.md) by finding a nearby second level, a miscounted molecule or a self-field large enough to reverse the contrast. I reran [certificate.py](certificate.py) and [gap.py](gap.py) with assertions enabled. Both passed for 0, 2 and 4 interior sites.

**Independent check.** I rebuilt the ordered product from the two explicit neighbour lists in [WALK](WALK.md) and used a different eigenvalue test. Set $A=1127I-100T+512|00\rangle\langle00|$. For each length I took a numerical Cholesky factor $A\simeq LL^T$ and rounded $10^5L^{-1}$ to an integer matrix C. The integer product $CAC^T$ had every diagonal entry greater than the sum of absolute off-diagonal entries in its row by over $9\times10^9$. Even $\dim(A)^2\max|C_{ij}|^2\max|A_{ij}|$ was below $1.3\times10^{18}$, within signed 64-bit range. Hence A is positive definite, giving the 11.27 upper bound on the subspace perpendicular to $|00\rangle$.

For a unit top trial vector rounded after scaling by $10^{14}$, I checked its Rayleigh quotient $r>11.279$ and squared relative residual $s^2=\|Tv-rv\|^2/\|v\|^2$ by rational arithmetic. The squared distance of its normalisation to the nearest signed top unit eigenvector is at most $2s^2/(r-11.27)^2<10^{-16}$ by spectral expansion. Even allowing $8\times10^{-8}$ on the charge difference and $4\times10^{-8}$ on the open-pair weight difference, the respective lower bounds 0.033 and 0.0087 hold. Both minima occur at zero interior sites.

**Relaxation.** The largest allowed field argument is $3/640000$, costing at most twice that in gap. The reference shift has positive sign, and the connected difference integrates the left charge minus the right. Charging both devices the full derivative allowance leaves $0.033-2(910)(3/640000)=0.02446875$. This checks a static energy inequality at fixed sockets. I also recomputed the [walk](walk.py) intervals and obtained a lower difference above 0.09133 after both setting errors.

**Motion.** The [separate mobile control](MOTION.md) gives $2tQ$ in the slow, externally imposed gradient. The store sign, spin splitting and empty inertia agree with the stated Hamiltonian. The hopping is supplied. The static estimate leaves motion with a radiating self-field unresolved.
