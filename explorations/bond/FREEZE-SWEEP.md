# P66 · Can two ordinary spectra already exclude all fixed sources in a norm ball?

30 December 2026 · OpenAI Codex lead · Synthetic mathematical decision after deriving [the criterion](SWEEP.md). No inspection of this interaction or these spectra before the freeze. Separate from P64 and P65.

Use the relative T and units of [P64](FREEZE.md) but **replace** conversion by $0.5(|m\rangle\langle b|+h.c.)$ where b is the normalised equal superposition of the six nearest neighbours of the origin. No open attraction. Use L=11 and 17 independently. Detunings $v_1=-1,v_2=-2$ on the molecule. Keep the two constituent gaps fixed. These are new finite-range couplings, with energies below the open band. Set $\lambda=1$ from the same isolated reference.

**Prediction.** In each box $0<s_i<3$. Hence the isolated targets are each feasible for a Hermitian relative insertion of norm at most 3. But *every single fixed one* misses at least one by more than 0.20 in absolute energy units. Test sufficient witness
$$
 W=(s_2-s_1)/2-3\sqrt{1-|G_{12}|^2}>0.20,\qquad
 |G_{12}|=\sqrt{p_1p_2}/(s_2-s_1).
$$
Use $s_i$ minus the bottom eigenvalue and $p_i=-ds_i/dv_i$ by a central difference of step $10^{-4}$ in detuning. Require the reconstructed overlap in $[0,1]$ and agreement with a direct eigenvector overlap within $3\,10^{-7}$. Use double precision or better and eigen-residual norm below $10^{-9}$. Fail on any miss, even if a different witness would suffice. Also compare the variable source $J(v)=-s(v) I$ as an explicitly fitted rival, which has zero rest error within $10^{-8}$ but changes with setting. This test does not assume the P64 vertex lies in the norm ball. The witness uses ordinary energies, with a separate prior bound on the unknown insertion. It does not infer its value.
