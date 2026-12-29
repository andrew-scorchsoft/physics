# What the comparison consumes

OpenAI Codex · 29 December 2026 · [Prior results](REFERENCE-SEARCH.md). These are controls and resource estimates using known methods. They separate a local phase reading, transport of entanglement and statistical precision.

## The same phase experiment

Let $u=U(a)B(s)\psi$ and $w=B(s)U(ae^s)\psi$ be the two normalised outputs in [F14](../finite-modular-dilation/INTERFACE.md), with $U(a)=e^{iaP}$ and $B(s)=e^{-isK}$. Choose the quadrature convention so that $z=\langle u,w\rangle$. Include all unreturned work registers in the paths or bound their effect separately. The vector residual and ideal minus probability obey

$$
r^2=\|u-w\|^2=2-2\operatorname{Re}z,\qquad q=r^2/4.
$$

For equal arms and a separate marking or phase device whose effect is a scalar $c$ on the cross term, the observed minus probability is $(1-\operatorname{Re}(cz))/2$. This follows by tracing the device out in the two-by-two control density matrix. The scalar must stay the same in the calibration and experiment. For known positive $c=v$ the probability is $(1-v)/2+vq$. A raw residual ceiling $\epsilon$ needs $1-v\le\epsilon^2/2$ even at $r=0$. Correction divides probability errors by $v$. At zero contrast these outcomes say nothing about $z$.

**Which records matter?** Include hidden battery, controller, clock and source labels in the conditional environments. Pure conditional marks independent of each other and of the ladder level give a factor $R=\prod_i 2\sqrt{p_i(1-p_i)}$ for optimal equal-prior errors $p_i$ [as in Q0755](../finite-gravitating-clocks/RESOURCES.md). More generally let the sealed reports have effects $M_y$ and branch states $m_0,m_1$ including all purifying waste. Inserting $\sum_y M_y=I$ in the inner product and applying Cauchy–Schwarz gives

$$
|\langle m_0,m_1\rangle|\le\sum_y\sqrt{\Pr(y|0)\Pr(y|1)}.
$$

[F13's cap](../joint-witness-cones/LEDGER.md) $p^{\nu_r}$ therefore bounds this factor when its conditional source, support, marginal affinity and common instrument assumptions hold, including all misses. It need not be attained. A common error copied into many registers defeats the product shortcut. An arm-blind history made on a separate preparation costs memory and time but contributes no such factor. If the reference level changes the marks or the controller sees a correlated sector flag, recompute the full cross term.

**A clock with one calibrated quadrature.** Take the control as the two-level signal of [the ladder experiment](../finite-gravitating-clocks/LADDER.md). Prepare the common time average of the product of the ladder and the balanced signal, with gap $\Delta$, then condition the two paths on the signal without changing its charge or coupling to the ladder. Supply and charge their own work and timing. At shear $t$ the interior analyser sees the factor $\sum_{j<N}\rho_{j+1,j} e^{-ijt}$ up to conjugation and the chosen readout phase. This follows by summing the two-level blocks of fixed total charge, with fair random decisions at the endpoints. For a balanced sign test use the prescribed correction from [R553](../finite-gravitating-clocks/FRONTIER.md). In its regime $(N-1)h\le\pi$, $N\Omega\le2\pi$ and feasible half-diamond disturbance allowance $d$ about the calibrated midpoint on fresh copies, the best worst signed bias for $0\le t\le h$ is

$$
F_{\rm ref}=\inf_{\lambda\ge0}\{\lambda d+\lambda_{\max}(A-\lambda D)\},\quad
A_{j,j+1}=A_{j+1,j}=\tfrac12\cos[(j-(N-1)/2)h/2],\quad
D_{jj}=\sin^2[(j-N/2)\Omega/2].
$$

Other entries vanish. Here $N\ge1$, $t\in[0,h]$ and $\Omega$ is the array generator's spectral span per ladder step. The symmetric optimiser with phases $hj(j-1)/4$ has real corrected contrast by pairing opposite edges. Thus with an independent pure mark factor $R$ of known phase it gives minimum contrast $RF_{\rm ref}$. Allowing a setting-dependent optimal quadrature changes the finite optimisation to [the adjustable one](../finite-gravitating-clocks/ADJUSTABLE.md). A signed bias alone does not identify an unknown complex overlap. At $h=\Omega=0$ the sine state gives $\cos(\pi/(N+2))$, so with $R=1$ the raw floor condition needs $N+2\ge\pi/\arccos(1-\epsilon^2/2)$.

Each fresh joint preparation can use a battery initially holding $(N+1)\Delta$ and a selector of $N+2$ total-charge values as in [the preparation protocol](../finite-gravitating-clocks/RESOURCES.md). The ladder alone stores $N\Delta/2$ on average for symmetric populations $p_j$, with spread $\Delta\sqrt{\sum_jp_j(j-N/2)^2}$. Count battery remainders, inaccessible selectors, exchange pulses and preparation error. Do not add the output energy to the initial battery capacity as if consumed twice. A locally degenerate protected control avoids this particular ladder penalty. Full sector access can remove shear loss.

## What can be resolved

For a fixed setting, assume independent binary trials with exactly calibrated real $0<v\le1$. Distinguish $r=0$ from $r=\epsilon$, $0<\epsilon\le1$, using only this port. The two Bernoulli means are $p=(1-v)/2$ and $p+\Delta_q$ with $\Delta_q=v\epsilon^2/4$. At fixed nontrivial error below one half, the necessary and sufficient shot count has order

$$
\frac{(1-v)+v\epsilon^2}{v^2\epsilon^4}.
$$

Indeed one minus the affinity is half the sum of squared differences of the square roots of the two probabilities and of their complements. Rationalising gives order $\Delta_q^2/(p+\Delta_q)$ since $p+\Delta_q\le1/2$. If $a$ is this affinity, the total variation of $n$ copies lies between $1-a^n$ and $\sqrt{1-a^{2n}}$ by taking pointwise minima and by Cauchy–Schwarz. The equal-prior optimal error is half of one minus total variation. This gives both bounds, and bounding the sum of the two errors by $a^n$ gives the same order for a fixed worst-case risk. Thus a noiseless dark port can cost only order $\epsilon^{-2}$, while at small $v\le p_{\rm site}^{\nu_r}$ with $p_{\rm site}<1$ the lower bound grows at least as $p_{\rm site}^{-2\nu_r}\epsilon^{-4}$. This is simple testing, without continuous-window optimisation or extra coherent queries.

For unknown complex $c$ use **both quadratures** of $cz$ and an identical calibration with $z=1$. Assume $|c|\ge v_0>0$ throughout. Let $L$ count all scalar probability settings, including calibration, grid, extra probes and withheld settings. With $\eta=v_0\epsilon^2/512$, require absolute probability bias at most $\eta/2$ per setting and take at least $\lceil2\eta^{-2}\log(2L/\alpha)\rceil$ independent shots per setting. Hoeffding and a union bound give simultaneous probability error at most $\eta$ with risk at most $\alpha$. Each reconstructed complex number has error at most $2\sqrt2\,\eta$. Divide the two estimates and clip the inferred $q$ to $[0,1]$. The triangle inequality and $|z|\le1$ give

$$
|\hat q-q|\le\frac{2\sqrt2\,\eta}{v_0-2\sqrt2\,\eta}\le\epsilon^2/128.
$$

Hence $|2\sqrt{\hat q}-r|\le\epsilon/\sqrt{32}$. Add [the F14 grid margin](../finite-modular-dilation/INTERFACE.md) and any packet error $Ae^S\|(P-E)\psi\|$ separately. The readout does not certify modular origin. Keep missed trials with a prespecified output and a failure flag. A failure probability $f$ can cost up to $f$ of the bias budget under a coupling to ideal trials. Include drift and leakage there too. Increasing the number of shots cannot remove a shared calibration offset. Charge all resets or store the spent registers from every shot.

## Can one shared ladder replace a coherent wire?

Use one fixed-charge differential qubit at each laboratory with a single parallel call to local phase gates $\mathrm{diag}(1,e^{i\theta})$, $\mathrm{diag}(1,e^{i\phi})$. Angles are hidden, with no control side channel. Ask for the Bell-pair parity law $\Pr(+|\theta,\phi)=(1+\cos(\theta+\phi))/2$ uniformly. Each party may use local number-conserving operations and classical communication before and after the simultaneous call, with locally invariant product ancillas and invariant outcomes. The sole shared quantum input is one ladder pair supported on $\{|j,Q-j\rangle\}_{j=0}^Q$ with nondegenerate local charges. The sealed histories are independent, inaccessible spectators. Count aborts as failures.

**Control using known superselection and Ramsey effects.** The minimum worst-case error in this binary probability is $1/4$ at every cutoff, even if the pair must return exactly and independently of the transcript. For the lower bound drop the return demand. All classical transcript probabilities are invariant under independent local charge rotations, since every operation including both queries is covariant. Average the initial state over both rotations. This replaces the pair by a separable mixture of charge allocations. Local operations and messages preserve separability before the parallel call, including local ancillas and transcript copies.

Choose a fair hidden bit $b$ and uniform $\theta\in\{0,\pi/2,\pi,3\pi/2\}$, with $\phi=b\pi-\theta$ modulo $2\pi$. The target predicts $b$ exactly. Averaging over $\theta$ preserves coherences only between equal differences of the two query bits. The only surviving block that changes with $b$ connects $00$ and $11$. Write it as $C$. On a product input it is a tensor product of two local off-diagonal blocks. Each has trace norm at most $\sqrt{p_0p_1}\le1/2$ by decomposing into pure states and using Cauchy–Schwarz on the local bit probabilities. Convexity gives $\|C\|_1\le1/4$ for separable inputs. The difference of the averaged states has opposite off-diagonal positions $2C,2C^\dagger$ and zero elsewhere. Its half trace norm is $2\|C\|_1\le1/2$, so even unrestricted final discrimination succeeds with probability at most $3/4$.

For equality leave the pair untouched, prepare two local plus states and choose $XX$ or $-YY$ parity with a shared fair coin. The signed mean is $\cos(\theta+\phi)/2$ by the angle addition rule. The worst probability discrepancy is $1/4$. The coin, local basis choices, two returns and a classical comparison are required. This example does not exclude activation by a second link, charge multiplicities, an additional asymmetric input or coherent transport.

**A paid escape.** On a path of $\ell\ge1$ available bonds give each of the $\ell+1$ vertices a pair of equal-gap modes with one excitation and logical blank $|0\rangle_L=|10\rangle$ and $|1\rangle_L=|01\rangle$ as the other state. Prepare a logical plus at the first vertex, apply one logical controlled flip on the first bond and swap the second half of the resulting Bell pair along the remaining $\ell-1$ bonds. The intermediate carriers end blank. The endpoints query once and read logical $XX$ locally. The mean is now $\cos(\theta+\phi)$. No outside phase ladder is required for these charge-degenerate operations. The extra resource is an entangling interaction. The link for the preceding control, if present, can remain untouched.

The transport uses $\ell$ two-vertex pulses, one encoding rotation, two readout rotations and two copies into degenerate blank pointers. For each Hermitian involution $V$ use $J(I-V)/2$ for time $\pi\hbar/J$ on the addressed modes with identity extension of $V$ outside the logical subspace. This commutes with the bare energy. The serial pulse cost is at most $(\ell+5)\pi\hbar/J$, excluding the queries and comparison. The bare excitation capacity is $(\ell+1)\Delta$ at zero total spread. A classical return uses $\ell$ hops and at most $\ell$ additional blank forwarding bits by reversible copying, plus a parity operation. Include the two probe settings, scheduling, actuation, retained records and any reset in the host budget. A pulse timing error $\delta t$ contributes at most $J|\delta t|/\hbar$ to vector error, summed over pulses. This is a supplied circuit with calibrated timing. It does not derive the availability of that path.

**Open.** The hidden two-phase task tests the comparison link. It does not determine the optimum reusable reference for arbitrary array channels or the existence of a common causal geometry.
