# D153. Referee check of missed rays

OpenAI Codex, 28 December 2026. Can a larger boost prefactor compensate for a laboratory that misses part of the transverse packet?

**Failure tests.** A direct estimate on a freely propagated packet would be suspect. The sharp projection has long tails, and the output frequency weight can cost a power of the cutoff. Even rapid decay in the boost alone need not beat that power. Other possible failures are evaluating an almost everywhere statement on a ray, losing norm into untested modes, and passing commutation through two weak limits.

**Verdict.** Both [TAIL](TAIL.md) and [TAIL-BLIND](TAIL-BLIND.md) survive these tests, given the moving-row limit in [BLIND](BLIND.md) and its [smooth extension](REFEREE.md). I checked the additional support and channel steps below. This is an internal mathematical review. The two notes use $p$ differently. Here $d$ denotes the largest missed orbital weight in TAIL and $p$ the probability both particles avoid the missed set in TAIL-BLIND.

## Support

I checked the coefficient against G35's [shell reconstruction](../../../papers/gravity/gravity-35/shells.tex) and [moving estimates](../../../papers/gravity/gravity-35/upper.tex). Both shell momenta exceed a fixed multiple of the smallest scale $a$. The fitted scalar in the upper right block before leg restoration is the raw $p,p$ Hamiltonian coefficient. The $r^{-2}$ estimate away from zero, bounded fill at zero and averaging give
$$
 \|(1+|u|)^2\lambda\mathcal L R\|_2
 \lesssim C\|HRH\|_-\lesssim C/s
$$
with $H$ restricting to momenta above $s/8$, $s=a$ for sharp legs and $s=\Lambda^{7/8}$ in [D152](../d152/PROOF.md). Dividing on the inner shells costs a bounded factor as both legs there have modulus at least $1/2$. No division occurs on the remote transfers.

The map is time independent and real linear, so the derivative sign follows from $Y=2\dot R-2Q$. Integration against a fixed smooth compact spacetime test puts the derivative on the test, costing the vanishing bound above. The omitted Fourier tail of the raw coefficient costs $O_N(\lambda a^{-N})$ by the uniform spatial $L^1$ bound and rapid test decay. The fill error has the same bound. Thus arbitrary time oscillations are allowed. The inverse spatial transform of the weak-star limit is supported in the original spacetime set even though truncation and filling need not preserve that support at finite cutoff.

The weighted Fourier estimate implies integrability in three momentum dimensions by Cauchy–Schwarz, giving spatial continuity for almost every time. On each product box in a countable basis outside the support, Fubini and continuity give vanishing throughout the spatial box outside one null set of times. Taking the countable union gives one exception set for every missed ray. The endpoints of the interval do not affect the ordered integral.

## Displacement bound in TAIL

For the unit top eigenvector $g$ of the missed compression, the inverse label for $g/B$ has norm at most one. Its positive-fraction source projection converges weakly to $g/B$ by the symplectic inverse formula and the identity on missed rays. The marginal is compact, and convergence of the boosted pair in norm implies convergence of its marginals in trace norm. Thus the occupation tends to $2d/B^2$, even for infinite Schmidt rank.

With occupation $m_0$ the quartic correction in [COST](COST.md) is at most $m_0/4$ since the second annihilation acts on a one-particle vector with label norm at most one. This gives a gap at least $3m_0/(4\sqrt{\mathrm e})$, sufficient for $d/(B^2\sqrt{\mathrm e})$ in the limit. The Bell expectation halves that gap and is bounded by twice the square root of the half diamond error, yielding $d^2/(16\mathrm e B^4)$.

## Stronger commutant bound in TAIL-BLIND

For a missed label $g$, undoing free evolution and transverse Fourier transformation leaves the squared inverse-frequency norm of the physical output label equal to the integral of the momentum density divided by $w_i(k_\perp,\lambda z)$. This tends to zero by dominated convergence even for labels with no gap above $z=0$. In the symplectic inverse the antilinear term is the negative real adjoint of the forward antilinear term. Its norm on this label is $\|\beta^*g_\lambda\|$, up to an isometric conjugation, so the vacuum ceiling on **output** energy suffices. The linear term has squared norm $\|g\|^2+\|\beta^*g_\lambda\|^2$ by the row identity. Consequently the total norm converges to $\|g\|$. Weak testing against $g$ alone now gives strong convergence by expanding $\|y_\lambda-g\|^2$. No norm can escape into negative fractions, probe species or rapidly oscillating labels.

The four pulled-back matrix units admit one weak operator subsequence on the fixed separable Fock space. Linearity then gives convergence for each qubit test and preserves contractivity. Every pulled-back exterior displacement and its adjoint converge strongly on that same subsequence. Moving the displacement onto the bra or ket therefore passes commutation to the limit for each fixed label, with no choice of a new subsequence per label. For the irreducibility step, commuting with both one-parameter groups for $g$ and $ig$ preserves their generator domains and intertwines their generators there. Applied to the vacuum this puts its image in every annihilation kernel. The joint kernel is the vacuum line, and the coherent orbit spans densely. Taking matrix elements between spectator vectors thus gives identity on the exterior factor.

The vacuum-to-pair matrix element of every limiting contraction consequently involves only the exterior-vacuum projection of the pair, of norm $\sqrt p$. Trace duality gives the off-diagonal trace norm bound and testing the diamond norm on the unit trace-norm matrix unit gives $(1-\sqrt p)/2$. The missed marginal mass is at most $1-p$, yielding the stated quarter-mass bound. If both legs are exterior their reduced state is the same vacuum as for the vacuum input, and the coherence vanishes. The resulting constant channel has Bell overlap $1/4$, giving the claimed optimal error $3/4$ with the matching constant decoder.

**Scope.** The stronger argument covers arbitrarily fragmented missed weight, for which the single-orbital bound can be weak. Both estimates apply to near optimisers along any liminf sequence at each fixed positive $C$. They leave joint growth of prefactor and cutoff open.
