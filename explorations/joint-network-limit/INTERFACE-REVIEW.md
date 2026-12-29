# Which tests survive on one machine?

29 December 2026 · OpenAI Codex, separate AI review of [MODEL](MODEL.md) and [INTERVAL](INTERVAL.md). No specialist review. I checked the mathematical interfaces and tried to break the interval by increasing the number of cuts. I took the F13 graph count and F14 clock bounds as inputs. The extra parity calculation below is my own derivation. I do not count this note as an independent check of that calculation.

## How long can the same witness remain separated?

This checks whether adding more of [the finite cuts](INTERVAL.md) can turn the compiled example into a whole window of separations. The answer for this form of dressing is **no** at vanishing forward error. The argument also covers subspaces chosen afresh at each size, with no assumption on their dimension or conditioning.

**Claim, for the original nondegenerate packet only.** Use one calibrated A direction $w_j$ in each group and distinct energies $E_j=1+j\pi/4$ for $0\le j<M=2m$. Each squared packet weight is at most $1/m$. These hypotheses exclude both repeated-energy constructions. Keep the free translation, packet weights, faithful rotation $T$, allowed products and witness $Z$ of INTERVAL. Allow any orthogonal projection $Q$ on flavour A one-particle modes. Write $A$ for the projection on **odd** occupation of that subspace in Fock space, so $I-2A=\Gamma(I-2Q)$ with identity action on flavour C. Use $WY=Y-2AYA$ on the matrix space. This includes the single mode and the span of an arbitrary list of marked cuts.

Suppose at $t=1$ every allowed product of length at most $1\le L\le M$ is translated to within operator distance $\theta$ of a left contraction. Define
$$
 \mathcal S=\{a\in[1,2]:\ \sup_{R\in\mathcal M'_1}
 \|[U(-a)ZU(-a)^*,R]\Omega\|\ge1\}.
$$
Assume $1\in\mathcal S$. Set
$$
 \tau=4\|T-I\|,\quad \delta=\theta+\tau,\quad
 g_*=1-2\tau,\quad b=16\delta/g_*,\quad c=g_*/4-b,\quad
 u_b=-\tfrac12\log(1-2b^2).
$$
For $g_*>0$, $c>0$ and $b^2<1/16$,
$$
 |\mathcal S|\le \frac{16u_b}{L c^2},\qquad
 \#\{a\in\mathcal S\text{ in a list with orthonormal }v_{-a}\}
 \le \frac{M u_b}{L c^2}.                                            \tag{1}
$$
Here $|\cdot|$ means Lebesgue measure. The large constants serve the limiting argument. At $\theta=C\sqrt{L/m}$, $L^3\le m$, the measure is $O(1/m)$ and only $O(1)$ orthogonal cuts fit, with constants depending on $C$. Any sublist of $a=1+8j/m\le2$ has orthogonal packets by the uniform convolution factor. This does not bound the number of arbitrarily close cuts.

### Proof

Let $F_tY=e^{itH}Ye^{itH}$ for $H=d\Gamma(h)$, $\beta_t=\mathrm{Ad}_{F_t}$ and $A_t=e^{itH}Ae^{-itH}$. Write $W_t=F_tWF_t^*$, so $W_tY=Y-2A_tYA_{-t}$. Dropping $T$ changes each translated contraction by at most $\tau$. The remaining translation is $WF_tW=D_t F_t$ with $D_t=WW_t$. Its action on operators is $\mathrm{Ad}_{D_t}\beta_t$.

Put $\lambda=\|A-A_{-1}\|=\|A-A_1\|$. For $t=\pm1$ the two terms in the product difference give $\|D_t-I\|=\|W_t-W\|\le4\lambda$. At $-1$ the freely translated $Z$ acts on the left. Its commutator with every right contraction vanishes, so restoring the dressing and $T$ bounds the observed commutator by $16\lambda+2\tau$. Thus $\lambda\ge g_*/16$.

Take any allowed unitary left word $V$ with $x=V|0\rangle$ on Fock vacuum and $x_1=e^{iH}x$. Here $V$ denotes its left matrix as well. On $|0\rangle\langle r|$ at $t=1$, $D_1^*$ is inert because the left vacuum is even. The translated word with $T$ dropped gives $D_1(|x_1\rangle\langle r|)$. For right vacuum it gives exactly $|x_1\rangle\langle0|$. One and the same left representative within $\delta$ on both inputs therefore implies
$$
 \|(D_1-I)(|x_1\rangle\langle r|)\|\le 2\delta
 \qquad(\|r\|=1).
$$
Multiply by $W$ and restrict to $r\in\ker A$. The norm on the left becomes $2\|A_1x_1\|\,\|A_{-1}r\|$. Equal-rank finite projections satisfy $\|A_{-1}(I-A)\|=\|A-A_{-1}\|$. Indeed the two cross norms are equal by the identical singular values of the map between their ranges and its adjoint. The square of the difference is block diagonal relative to $A$, with the squared cross norms on the two blocks. Hence
$$
                         \|Ax\|\le \delta/\lambda\le b.                \tag{2}
$$
This step uses the operator norm requirement on the translated word, including all right inputs. Testing only the vacuum would lose it.

For $V=\gamma_A(v_0)$ this gives $\|Qv_0\|\le b$. For any subset $S$ of up to $L$ distinct groups use the product of the A fields of their calibrated unit vectors $w_j$ (the group copies of $w$). Its vacuum output is the normalised wedge of those vectors up to sign. On this wedge the mean parity is the determinant of the overlaps with the rotated wedge, so for $Q_S=(\langle w_i,Qw_j\rangle)_{i,j\in S}$,
$$
                   \det(I-2Q_S)\ge 1-2b^2 .
$$
In particular the diagonal entries are at most $b^2$. If the trace ever reaches $1/4$ along successive additions to $S$, the first such prefix has trace at most $1/4+b^2<1/2$. All eigenvalues are then below $1/2$ and the determinant is at most $\exp(-2\operatorname{Tr}Q_S)\le e^{-1/2}$ on that prefix, a contradiction. Thus the same exponential bound applies to the full subset, giving $\operatorname{Tr}Q_S\le u_b$. Average over uniform $L$-subsets to get
$$
                \sum_{j=0}^{M-1}\|Qw_j\|^2\le M u_b/L.                \tag{3}
$$

For $Z_s=i\gamma_A(v_s)\gamma_C(v_s)$ the parity operation rotates the A field by $I-2Q$ and fixes the C field. Consequently $\|[A,Z_s]\|=\|Qv_s\|$. Commuting the two copies of $W$ past $Z$ and its free translate costs at most $2(\|Qv_0\|+\|Qv_{-a}\|)$. Taking the commutator with any right contraction costs at most twice that, plus $2\tau$. Thus $\|Qv_{-a}\|\ge c$ throughout $\mathcal S$. Bessel's inequality on the span of the $w_j$ and (3) give the discrete count. For the measure use the energy spacing $\pi/4$ and $p_j^{\rm bin}\le1/m$ to integrate exactly,
$$
 c^2|\mathcal S|\le \int_0^8\|Qv_{-a}\|^2\,da
 =8\sum_j p_j^{\rm bin}\|Qw_j\|^2\le16u_b/L.
$$

**Check of the scale.** The single-mode dressing already gives a window of length at least $1/(8E_{M-1})$ for large $m$. On that interval to the right of 1, compare the translated $Z$ to $WZ_{-1}W$. Omitting $T$ and the inner sign costs at most $\tau+2q^m$. Shifting the free packet costs at most $2E_{M-1}|a-1|$ in $Z$ by the two field factors. The right field at $v_{-1}$ gives commutator norm two on every unit vector for the reference operator $WZ_{-1}W$. The losses in that commutator are at most twice the displayed operator costs, leaving norm at least one. Thus the order $1/m$ in (1) is attained in this family at the ordinary product tolerance. The argument does not require the same right field for the upper bound. It does require the same $Z$.

### What changes with repeated energies?

Only the use of (3) in the integral and the orthogonal list depends on nondegeneracy. Keep the same common parity projection, test at 1 and group products. Let $w_{j,i}$ be the individual calibrated A directions at energy $1+j\pi/4$ for $1\le i\le g_j$, $\sum_j g_j=M$. Take $e_j$ to be their normalised uniform sum and $v_t=\sum_j\sqrt{p_j}\,e^{itE_j}e_j$. The $e_j$ are orthonormal. Now the phase integral only removes terms between **distinct** energies. Therefore
$$
 c^2|\mathcal S|
 \le 8\sum_j p_j\|Q e_j\|^2
 \le 8(\max_j p_j)\,M u_b/L.                                           \tag{4}
$$
The last step uses the trace bound (3) on the full span of the individual directions. There is a second bound when $g_j\ge L$ for every $j$. Average the same subset estimate only within the $g_j$ groups at one energy. This gives $\|Q e_j\|^2\le\sum_i\|Qw_{j,i}\|^2\le g_j u_b/L$. Hence
$$
 c^2|\mathcal S|\le 8(\max_j g_j)\,u_b/L.                               \tag{5}
$$
Both estimates still need $Z$ fixed and the translated words close in operator norm.

* For the symmetric-spin version in manuscript §6 with $g_j=M/(r+1)$, (5) requires $\theta+\tau=\Omega(\sqrt{Lr/M})$ for a whole window, provided $L\le g_j$. At $L=1$ this matches the sufficient forward order $\sqrt{\log M/M}$ because $r=\Theta(\log M)$. Larger $L$ leaves a gap.
* For [the Fourier construction](CONTINUOUS.md), $\max_j p_j=\Theta(1/\sqrt r)$ by the central binomial estimates $\binom r{\lfloor r/2\rfloor}=\Theta(2^r/\sqrt r)$ and $\binom{2r}r=\Theta(4^r/\sqrt r)$. Equation (4) therefore requires $\theta+\tau=\Omega(r^{1/4}\sqrt{L/M})$ for a whole window. Here too $r=\Theta(\log M)$. In both constructions $\tau$ is negligible on these scales and $u_b=O((\theta+\tau)^2)$ as errors vanish. The bounds apply to forward inclusion alone conditional on reverse separation. They impose no additional cost on the word commutator by itself.

The distinction between the two constructions matters. A choice of multiplicities proportional to the packet mass near the peak can weaken (5) substantially. Neither (4) nor (5) rules out vanishing forward error with a continuum of marked cuts. Neither is a general theorem about all finite translations.

## Attacks on the shared protocol

**Graph versus copies.** The graph converse bounds the true event at the end of formation. Later audits cannot raise that probability. They can misidentify a graph, so a bound on an *announced* pass must add the appropriate false certification probability. At a fixed audit risk this additive term can dominate an exponentially rare graph. The [rank bound in GRAPH §5](GRAPH.md) transfers only if the separate $N$-bit uniform payload and disjoint exact raw banks are imposed in that unital resource model. A single marker sent to many latches with explicit erasures is a different requirement. Take the minimum over applicable bounds. The selector, clock phases, pilot history, routing tables, resets and graph correlations must all be counted in any attempted rank accounting. Giving the formation controller the private permutation or an audit readout breaks the transcript argument.

**Archive.** Conditional independence of fresh frames is a statement at fixed wiring and payload. In a frame all sites miss precisely when all $N$ arming bits vanish. Orthogonal successful marks and fully undone value distribution therefore give returned off-diagonal factors $2^{-N}$ and $2^{-2N}$ for one and two frames. This equality needs branch-independent waste on the all-miss event. The fair device obeys the site cap since every ball contains at least five sites, yet it does not attain the maximum over adversarially programmed source laws in general. If these same acquisitions mark the comparison arms, no fixed contrast lower bound survives the large-$N$ limit. The unmarked comparison on fresh inputs has no such suppression. A previously stored graph history that is identical on both paths is innocent provided subsequent control does not correlate it with the phase arms.

**Reach.** Including the starting site at time zero and recording all visits by the deadline is essential for matching a flood. The two-step endpoint statistic in the switch experiment need not equal a cumulative hit probability. On a path of length at most $R$ the hit bound $4^{-R}$ is sufficient. The ideal miss probability after $n$ walks is at most $\exp(-n4^{-R})$ per reachable pair. Summing over the stated menu gives the reserved risk even with dependence between detectors in one walk. In the cycle-square example the spacing $4r+1$ is in cycle indices, since an edge crosses up to two indices. Requiring that spacing in graph distance would spoil the stated $4/5$ sufficient fraction.

**Local interval.** Apply [ALT](ALT.md) to the half-commutator with $s=1/2$, $a=w=1$, the fixed state seminorm and fixed physical support of $X$. At order $j$ the sum over all allowed next interactions costs at most $2g(m+jk)$ in the notation of ALT. This bound is per linked sequence. Real-time conjugation preserves the norm, so summing on the imaginary segment gives the claimed strip bound. The finite Blaschke residue at a node has absolute coefficient $(1-x_j^2)\prod_{i\ne j}x_i/|\tanh(c(t_j-t_i))|$. The endpoint spacing and the factorial sum give the stated strictly positive floor, independently of extra on-site dimension. Thus a changing graph size alone cannot make the errors vanish in that class. Calling a compiled collective spin string a single letter does not shrink its support or turn the synthesis time into the translation parameter. The proof would also fail for unrelated time-dependent generators fitted separately to the sampled settings.

**Interval access.** The randomised product argument uses independent choices of matrices, so their expected product factorises in order even for noncommuting detectors. An OR calibration interprets the spectral event only for commuting projections. The higher-energy clock sectors need no boost cutoff fitted from the data. The Fourier recurrence gives the circle rms bound $\pi/(2n)$, and on the vacuum-column sectors the extra scalar from the logarithmic weight shift cancels between arms. Exact superpositions of the specified input lines are covered by orthogonal sectors. An entire spectral projection selected by energy alone is a stronger test. The right reflected input requires a suitable source. A pair of cheap left-only preparation filters is excluded by [F14](../finite-modular-dilation/MODULAR.md) in its resolved regime. Allowing a reusable vacuum filter, arbitrary operations of the private compiler or unrestricted feedback of translated words changes the test. Removing the touched groups once from an even target, before telescoping over packet letters, is essential for the $\sqrt{L/m}$ ordinary bound. Summing whole one-letter norms would instead give $L/\sqrt m$.

### Readout and apparatus

[REFERENCE](REFERENCE.md) uses normalised unitary branches. For contraction comparisons implemented with block dilations, let $x,y$ be the two unnormalised success-block outputs on the same unit input. At calibrated scalar cross factor $z$ the **joint**, unconditional plus and minus probabilities in that block are
$$
 p_\pm=(\|x\|^2+\|y\|^2\pm2\operatorname{Re}(z\langle x,y\rangle))/4.
$$
The offset is not generally $1/2$. Keep both counts, both quadratures and all failures. The signed difference estimates the real or imaginary part of $z\langle x,y\rangle$. Their sum estimates $(\|x\|^2+\|y\|^2)/2$. Calibrate $z$ separately with known unit paths. Thus the corrected target is one half the sum minus one half the recovered real overlap, equal to $\|x-y\|^2/4$. If every probability has error at most $\eta$, $|z|\ge v_0>0$, both complex estimates have error at most $2\sqrt2\eta$. After division the target error is at most
$$
 \eta+\frac{2\sqrt2\eta}{v_0-2\sqrt2\eta}.
$$
Taking $\eta=v_0\theta^2/1024$ for $0<\theta\le1$ suffices for $\theta^2/128$. An arm-dependent dilation record invalidates scalar correction unless its full effect is bounded. The success block is a tagged part of the recorded trial, never a postselected sample.

A finite uniform check of translated words must cover the translation parameter and all input vectors as well as the letters. For $G=\|P\|$ a commutator varies at speed at most $4G$, and a translated contraction at most $2G$. A mesh no coarser than $\theta/(32G)$ adds at most $\theta/8$ for the commutator. Distance to a fixed factor is 1-Lipschitz in the operator. Pure-input nets of radius $\theta/64$ add at most $\theta/32$ for differences of contractions, including dilated tests on the success output. Include only permitted inverses. General contractions can be singular. For coherent menus a physical address dimension must be declared before counting nets, including all intervening address gates. A dimension-free theorem on arbitrary ancillas is stronger than sampling a particular finite apparatus.

The clock, log weights and externally timed pulses are supplies. In particular, a vector error of order $m^{-6}$ is enough for several prepared-column estimates but cannot certify a logarithm on a sector with exponentially smaller population. Tomography needs the independent spectral floor and bias budget. A switching cost bound on the variation of mean drive energy in degenerate storage does not bound the battery fluctuations, preparation work or the cost of replacing the apparatus.

## Checks of the two continuous constructions

For the symmetric-spin construction, the distance modulo eight from the analyser centre $-3/2$ is at most $1/2$ on the desired negative window and at least $8-2e-3/2>1/2$ on the positive window. The stated threshold separates the two binomial laws. Hoeffding on the probabilities followed by a square root gives the claimed amplitude exponent. In the Fourier construction the positive-window gap is $8-9/4-2e>1/4$, and the negative window has the same minimum margin of $1/4$ to excluded bins. The squared binomial coefficients are necessary for that particular Fourier amplitude formula. The two choices of weights give different physical preparations.

For either projection, conjugation by the selected parity reflects the A mode and leaves C unchanged. The rank of its overlap with one individual group is at most one because it uses only the group's calibrated direction. Changing the basis of the projected subspace separately for each single-letter estimate leaves parity unchanged. This justifies the operator bound independent of the number of projected modes. Any fixed unit A direction in that nonempty subspace supplies the same right anticommuting field throughout the reverse window. The sharper word commutator in the Fourier version uses the backwards conjugate of $Z$ directly, retaining the right parity. Substituting the forward distance estimate instead would lose the claimed order. I find no conflict with (1) because the energy degeneracies invalidate its nondegenerate phase average.

The [growing-word argument](UNIVERSAL.md) combines the two stronger estimates under their additional occupation-reflection and uniform separation hypotheses.

## Further checks as the claims changed

**Rank and the two extrapolation proofs.** I checked the [rank estimate](RANK.md) and the alternative orbit argument in the working manuscript. The compressed operator is a contraction even if nonnormal. Cayley–Hamilton applies and the accumulated error on its first $d+1$ iterates is at most $(d+1)\epsilon$ per iterate. For the alternative polynomial proof the dependent projected orbit gives coefficients of Euclidean norm one. Multiplication by a monomial preserves both boundary modulus and coefficient norm. Replacing any root $\zeta$ outside the disc by $1/\bar\zeta$ changes its linear factor's boundary modulus by the constant $|\zeta|$. After making the polynomial monic, Parseval and the coefficient absolute sum bound $2^d$ control the total multiplier. The unitary spectral theorem then bounds the new polynomial residual. In both arguments the quotient of $z^{2d}$ by the degree-$d$ monic polynomial has coefficient absolute sum at most $\binom{2d}d$. No eigenbasis of the compression or invariance of the projected subspace is needed.

The crucial stronger premise is approximate **maximal** distance at the reverse cuts. The midpoint of the two parity blocks is a left operator and gives error at most $\|\Pi v_{-a}\|$ before the small rotation and inner-sign errors. This forces the packet close to the high-eigenvalue subspace of the compressed projection. An order-one commutator on a single input need not give this premise. Conversely, reverse commutators uniformly near two with right unitary fields do suffice. This is why the logarithmic rank conclusion does not follow from the weaker test used in (1). The subset averaging step uses $1\le L\le M$.

**Fourier lower and upper estimates.** In [SHARP](SHARP.md), inverse free translation takes the right vector $v_{-1}$ of a dyad to $v_{a-1}$. Reversing that sign would destroy the column comparison. Each of the four sign replacements costs at most twice the packet-tail norm on the ideal intermediate column. Taking half the difference between that column and the vacuum column gives the factor $4\delta$ in its equation (1). Address entanglement does not affect the right factor. The projection onto all the modes of a group has high rank. Its restriction to the selected Fourier subspace has rank at most one. Summing the masses $c/g_j$ and bounding the rank by $\min(K,L)$ gives the stated trace-norm upper estimate. In the balanced lower construction, restricting the multiplicity counts to the selected frequency span bounds the largest eigenvalue by $\max_j\#S_j/g_j$. Together with the trace lower bound this yields the matching sum of square roots. In a principal plane the two eigenphases of the squared reflection product are $\pm4\arccos\sqrt\lambda$ modulo $2\pi$, so one is $+4\arcsin\sqrt\lambda$ modulo $2\pi$. Choosing that sign in each plane and taking an exterior product adds the phases. Their sum tends to zero in the claimed range. The proof uses a many-particle input. For the coherent example the other-frequency vector satisfies $Qx=2\sqrt{c(1-c)}e_j-(1-2c)x$, giving the claimed sine coefficient. I found no inconsistency with the Fourier construction.

**Independent coherent check.** In [the alternative coherent proof](COHERENT-LOWER.md), annihilating one particle in the occupied wedge leaves $d-1$ particles entirely in $\operatorname{ran}\Pi$. Creating in its complement multiplies the norm by the norm of that empty mode and preserves the opposite parity. The orthogonal address labels allow squared norms to be added before any diffusion. The identities $(G-I)\psi=2D\psi-4P_sD\psi$ and $(G-I)D\psi=-2P_sD\psi$ follow by expansion. Summing the iterates costs $2L(L+1)d/M$ in vector norm before taking the commutator. Its ratio to the leading term vanishes for $d$ of order $\log M$ and $L\le M^{1/3}$. This proof needs only the full occupation oracle and fixed $L$. My subset proof in UNIVERSAL uses a larger query list. I do not count it as an independent check of my own result.

**Open.** Can a device with no access to arbitrary right-column inputs certify a useful analogue of the forward error? Can the ordinary and coherent costs be avoided by changing the form of the interaction? The controlled parity and the supplied measurements remain physical assumptions.
