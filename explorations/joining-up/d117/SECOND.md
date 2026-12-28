# D117. Collecting one mode at a time

Independent construction using the question, D100 and the [pointer search](LOOPHOLES.md). No comparison with the other D117 answer. This argument has not been independently checked.

**Kill test.** Parallel swaps of many initially empty modes can cost arbitrarily much during the first shear. Even a single mode can have arbitrarily high frequency. Can we keep the energy bounded while serialising the swaps, given that the remaining packet spreads while the register travels?

**Claim under ideal port assumptions.** For any fixed normalised symmetric two-particle state of finite mean free energy in a massive scalar field, the vacuum and pair code admits deterministic transfer with vanishing worst trace distance including a reference. The interaction fits in a diamond of radius $R$ with duration $O(R)$. The mean canonical free energy stays uniformly bounded. There is no useful accuracy rate in this argument.

Use units $m=c=\hbar=1$. Allow arbitrarily many finite degenerate registers, transport at any speed below one, and arbitrary gates at the centre. In a bounded cell during a pulse allow the interaction density $j(t,x)B\phi(t,x)$ for a smooth real source and a **fixed** register observable $B$. Only the commuting algebra of $B$ is available over the cell. All noncommuting ports lie in the common causal past or future of that coupling. This last assumption gives an extended controlled source as a primitive. A point register alone does not supply it. We count $H=d\Gamma(\omega)$ with $\omega=\sqrt{1-\Delta}$, assigning zero free energy to the registers including their transport. The source, timing and transport mechanisms have no additional charged degrees of freedom in this model.

## Serial swaps with small angles

Choose a countable orthonormal basis of smooth compact momentum functions inside each open shell $\lambda<\omega<2\lambda$, $\lambda=1,2,4,\ldots$, by orthogonalising a dense sequence. The boundaries have measure zero. Enumerate the union. Initially use an ideal vacuum oscillator for each of the first $n$ modes. At the end replace these by finite registers.

Write $Q_f=(a^\dagger(f)+a(f))/\sqrt2$, $P_f=Q_{if}$ and use $q,p$ for one register. In the interaction picture apply in order

$$
 e^{-iaQ_f p},\qquad e^{ibP_f q},\qquad e^{-iaQ_f p},
 \qquad a=\tan(\theta/2),\quad b=\sin\theta .
$$

The position column $(Q_f,q)$ acquires in succession $q\gets q+aQ_f$, $Q_f\gets Q_f-bq$, $q\gets q+aQ_f$. Their matrix is the rotation through $\theta$, and its inverse transpose acts on momenta. Thus each complete triple preserves total particle number. For a mode in shell $\lambda$ repeat with $\theta=\pi/(2\lceil\sqrt\lambda\rceil)$ exactly $\lceil\sqrt\lambda\rceil$ times, then move to the next mode. Each shear strength $s$ obeys $|s|\le C/\sqrt\lambda$.

Give the register number operator the shell weight $\lambda$ for bookkeeping only. Each completed triple preserves the sum of the shell-weighted field and register numbers, which initially has mean at most the input energy $E_0$. Hence at these boundaries the field energy is at most $2E_0$. Throughout any one ideal triple the mean total unweighted number stays bounded by an absolute constant. Indeed it starts at most two, and the four active quadratures undergo at most three matrices of bounded norm, with the other modes unchanged. In particular the incoming register quadrature at each shear has bounded second moment.

## A late pulse still fits

For a fixed prefix choose $v<1$ strictly above the maximum group speed $|k|/\omega(k)$ on all its momentum supports. For $u=f$ or $if$ put

$$
 g_t=\omega^{1/2}\operatorname{Re}(e^{-it\omega}u),\qquad
 h_t=\omega^{-1/2}\operatorname{Im}(e^{-it\omega}u)
$$

in position space. Then $\phi_t(g_t)+\pi_t(h_t)=Q_u$. Average with a fixed real smooth unit-integral bump $\eta(t-T)$ of width two and integrate by parts. The source for $\phi$ alone is

$$
 j_T=\chi(x/T)[\eta g_t-\partial_t(\eta h_t)] ,
$$

where $\chi$ is one out to a speed strictly between the maximum and $v$, and zero outside $v$. Without the cutoff this gives $Q_u$ exactly. On the removed region the Fourier phase gradients for $g_t,h_t,\partial_t h_t$ have magnitude at least $c(|x|+T)$ for large $T$. Repeated integration by parts with the phase gradient divided by its squared length gives $C_N(|x|+T)^{-N}$ for every $N$, using compact smooth amplitudes. Constants here may depend on the prefix.

At any intermediate time $\tau$ the partial smear corresponds to

$$
 w_\tau=\int_{-\infty}^{\tau}e^{it\omega}\omega^{-1/2}j_T(t)\,dt,\qquad
 \|\omega^{1/2}w_\tau\|\le\int\|j_T(t)\|_2\,dt\le C\sqrt\lambda .
$$

The last constant is independent of the prefix since $\dot h_t=-g_t$. At completion $w_\infty\to u$ in the energy norm by the removed-tail estimate. Time ordering gives $\exp(-isQ_{w_\tau}B)$ times a register phase $\exp(i\gamma_\tau B^2)$ since the field commutator is scalar. Undo the known final phase at the centre. It never changes the field energy. The annihilator shift gives on any incoming vector $\psi$

$$
 \sqrt{E(\tau)}\le\sqrt{E_{\rm before}}
 + |s|\|\omega^{1/2}w_\tau\|\,\|B\psi\|/\sqrt2 .
$$

The two powers of $\sqrt\lambda$ cancel. Applying the same estimate to the ideal shears bounds the energy at every ideal shear boundary by a constant independent of $n$.

## Finite registers and timing

For fixed $n$ compress $q,p$ to levels $0,\ldots,L$ and extend by zero, writing $B_L$ for either. At the centre copy the finite eigenvalue label coherently into blank registers by controlled permutations. Send one copy to each cell of a finite smooth partition of unity on the compact support, multiplying the source by its partition function. On the equal-label subspace the summed source is exactly the one above. Return the copies and reverse the permutations before correcting the phase. This leaves no record of the label. During the coupling all spacelike densities commute, including on the full register space. Within a cell the same fixed observable occurs everywhere. Partitioning does not require a point source.

Choose $v<v'<1$ and put successive pulse centres at $T_i=T_1 A^{i-1}$ with $A>(1+v')/(1-v')$. The intervals $[(1-v')T_i,(1+v')T_i]$ are disjoint and allow each round trip, including a fixed cell margin and pulse width, at speed strictly between $v/v'$ and one for large $T_1$. Reserve slack for central gates. This also places every noncommuting central operation timelike to the corresponding support. For a fixed finite number $M$ of shears take $T_1=R/(4A^{M-1})$. The whole construction from time zero fits inside $|x|+|t|<R$ for large $R$.

Here is why the necessary finite approximations do not introduce a hidden energy cost. Write $K=1+H+\sum N_{\rm reg}$. At fixed prefix, corrected shear products converge on each code vector in the $K^{1/2}$ form norm as $L,T_1\to\infty$. For details set $G=Q_w B_L$ with $w=w_\infty$. Both $G$ and $[K,G]$ are bounded from $D(K)$ with its graph norm to Hilbert space uniformly in these limits. The commutator replaces $w$ by $\omega w$ up to signs and factors of $i$, or replaces $B_L$ by $[N,B_L]$. The latter obeys the same square-root number estimate as $B_L$ by the ladder formula. The field and register factors each cost a square root of their respective number plus one. Also $\|\omega w\|$ stays bounded at fixed prefix, by the same source estimate with one extra spatial derivative. These bounds hold for the ideal generator too.

For clarity, compress a generator by the spectral projection $K\le D$. Differentiating $\|K\psi\|^2$ along its unitary flow gives a bound by $C\|K\psi\|^2$ from that commutator. The same argument for $\langle K\rangle$ gives $C\langle K\rangle$ by putting the field factor on one side and the register factor on the other. Remove the projection by strong convergence of the unitaries and lower semicontinuity. Indeed the generators converge on the common finite-particle smooth core, also when $L,T_1$ tend to infinity. The core consists of analytic vectors for each limiting quadrature product since each application increases total number by at most two with linear norm growth. Thus core convergence gives strong resolvent convergence. For any fixed finite product the uniform $K$ graph bound and strong convergence imply form convergence on $D(K)$ by Cauchy–Schwarz, then on $D(K^{1/2})$ by density and the form bound.

Consequently choose $L$ and then $R$ sufficiently large at each prefix so every incoming field square-root energy and register quadrature norm differs from the ideal values by at most one, uniformly on the two-dimensional code. The partial smear bound now controls **all** intermediate energies with one constant for all prefixes. Constants in the convergence proof need not be uniform.

## Output and scope

At the centre map register vacuum and the normalised projection of the pair onto the first $n$ modes in both slots to the two qubit values with identical junk. This extends to a unitary for $L\ge2$ with a blank qubit. For large $n$ the projection is nonzero and its normalised vector tends to the input pair. On this projected code the ideal swaps leave the field in vacuum. The norm error on the true code is therefore bounded by the pair approximation error plus the finite implementation error, which can be made below $1/n$. The isometry norm bound survives tensoring with any reference and bounds reduced trace distance. Choose increasing radius thresholds tending to infinity and use the largest eligible prefix. This proves the stated asymptotic claim, with potentially very large thresholds.

**Left open.** Can a local microscopic model provide the commuting sources, transport and central gates with their own energy included? Can one attain the D100 radius scales even with ideal ports? Serialisation here makes no such claim.
