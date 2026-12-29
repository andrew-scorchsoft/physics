# What changes when the observer can read one more mode?

D231 · OpenAI Codex · 29 December 2026. [Question](FREEZE.md) · [Prior work](ALGEBRA-SEARCH.md) · [Local obstruction](ALT.md). All errors below are ideal mathematical errors. Implementation and counting are separate.

**PROVED, finite word model.** More measurement access can *destroy* a proposed interval. With M individually accessible mode groups, if the backwards witness excites at least one of them with order-one probability but the reference is quiet, testing L successive elementary operations costs at least order $\sqrt{L/M}$ in commutator norm for $1\le L\le M$. For $L\le (M/2)^{1/3}$ we attain this order with a positive translation, exact reflection and vacuum, a genuine modular group, arbitrarily accurate F14 dilation on every designated line of a band, approximate forward inclusion and order-one reverse leakage on the very same modes. A word is a product, not an arbitrary linear combination. The operator producing the present commutator is collective. These distinctions matter.

## 1. A disturbance that a finite list of words must expose

Let $U=U(a)$ fix a unit vector $\Omega$, $Z$ a unitary, $D_j$ projections and $V_j=1-2D_j$ allowed letters in the left algebra. Put
$$
 H=\sum_{j=1}^M D_j,\quad \phi=U^*Z\Omega,\qquad
 d_L(x)^2=2\langle x,[1-(1-H/M)^L]x\rangle .
$$
If $\|[Z,U V U^*]\Omega\|\le\theta$ for every word of length at most L, then
$$
 \theta\ge d_L(\phi)-d_L(\Omega).                                      \tag{1}
$$
Choose each letter independently and uniformly, replacing it with the identity half the time. The mean product is $(1-H/M)^L$, even when the detectors do not commute. Thus $d_L(x)$ is the root mean square norm of $(V-1)x$. Expand the commutator by subtracting the identity twice and apply the reverse triangle inequality in this mean-square space. This proves (1) and supplies a randomised test with the same lower bound on root mean square error. It needs no dimension bound, geometry or operator norm tomography.

If the spectral weight of H above or at 1 on $\phi$ is at least $p$, (1) implies
$$
 \theta\ge\sqrt{2p[1-(1-1/M)^L]}-\sqrt{2L\langle H\rangle_\Omega/M}.
$$
For commuting detectors the first weight is the probability of any click. No lower bound on that probability follows just from a large variance of Z. A witness transported entirely outside the detector bank can evade the test. If measured separately, inverse translation and a single OR reading of the bank calibrate this premise. This extra intervention is not an elementary left letter. A random word comparison minus probability is the squared commutator on the input divided by four.

## 2. The same lines carry a clock and a moving excitation

Use integer $m\to\infty$, $M=2m$, $1\le L\le m^{1/3}$, $\xi=m^{-1}$, $S=A=1$. Take two flavours A and C and M groups $j=0,\ldots,2m-1$ with
$$
 E_j=1+\pi j/4,\quad n=\lceil 3\pi e E_{M-1}/(2\xi)\rceil .
$$
Each group in each flavour carries the *same* n-dimensional [F14 circle](../finite-modular-dilation/BLIND.md), with unit sine vector w, boost matrix k of frequencies $\pi l$, and compressed positive translation matrix $h_j=E_j h_0$. Explicitly in the position basis $x_r=2r/n$, put $p_r=\exp(\min(x_r,2-x_r))$, $w=\sum_l\sqrt{2/n}\sin(\pi l/n)f_l$ with $f_l(r)=\exp(2\pi i lr/n)/\sqrt n$, $Q=1-ww^*$, $h_0=ww^*+Q\,\mathrm{diag}(p_r)Q$. Then $h_jw=E_jw$ and, for $|a|,s\le1$, $s\ge0$,
$$
 \|(e^{ia h_j}-e^{ia E_j e^s})e^{-isk}w\|\le\xi .
$$
Indeed the squared norm after multiplication by $e^{i\pi(x_r-s)}-1$ is $4\sin^2(\pi/2n)$ by the sine recurrence, so rms circle distance is at most $\pi/(2n)$. The exponential is e-Lipschitz and compression costs at most twice the error at zero. Integrate the phase. This is F14 with a common size for all j.

Let $p_j^{\rm bin}$ be the law of the sum of independent uniform $\{0,\ldots,m-1\}$ and binomial $(m,1/2)$ variables. In each flavour form the unit packet
$$
 v_t=\bigoplus_j \sqrt{p_j^{\rm bin}}e^{itE_j}w,\quad b=v_{-1}.
$$
Each group has squared weight at most $1/m$ and $|\langle v_s,v_t\rangle|\le |\cos(\pi(t-s)/8)|^m$. Hence for differences in $[1,2e+1]$ the bound is $q^m$, $q=\cos(\pi/8)<1$. The uniform convolution flattens the weights. The [small control](FREEZE.md) checks just the binomial part.

Take the ordinary finite fermion Fock space F on these $d=2Mn$ complex modes, dimension $2^d$. We use its matrix representation on spins and permit odd fields as physical spin strings. There is no parity superselection assumption. Write $\gamma(u)=c^*(u)+c(u)$, $n_u=c^*(u)c(u)$ for unit u. The canonical anticommutation relations give $\gamma(u)^2=1$, $\{\gamma(u),\gamma(v)\}=2\operatorname{Re}\langle u,v\rangle$ and $\|\gamma(u)\|=\|u\|$ also for unnormalised u. Write $d\Gamma(h)$ for the sum of h over occupied particles. Its evolution rotates fields by the one-particle unitary, by acting on exterior powers. The accessible algebra $\mathcal M$ acts on the left of Hilbert–Schmidt matrices over F. Denote its vacuum dyad by $o=|0\rangle\langle0|$, and use $JX=X^*$.

Set $h=\bigoplus h_j$ and $k_* = \bigoplus k$ over both flavours. Take
$$
 \rho\propto\exp[-2\pi d\Gamma(k_*+\lambda I)],\quad
 \lambda=\log(d m^{12})/(2\pi),\quad \Omega=\sqrt\rho .
$$
This is faithful. A union bound gives $1-\rho_{00}\le m^{-12}$. Its modular action $B(s)X=\rho^{is/(2\pi)}X\rho^{-is/(2\pi)}$ is fixed. Let $P_0$ be left plus right multiplication by $d\Gamma(h)$, and W multiply a matrix X by the rule
$$
 W X=X-2 n_{b,A}X n_{b,A}.
$$
Finally let T rotate o to $\Omega$ in their real plane, complex linearly extended and identity on the orthogonal complement. Define
$$
 P=T W P_0 W T^*,\qquad U(a)=e^{iaP}.
$$
W is a self-adjoint unitary. Both W and T commute with J. Thus $P\ge0$, $JPJ=P$ and $P\Omega=0$. Dropping T changes any translated contraction in operator norm by at most $4\|T-1\|\le4\sqrt2 m^{-6}$ at *every* time. W fixes every vacuum-column and vacuum-row matrix. T fixes their off-diagonal parts. The vectors $|j,w\rangle\langle0|$ are exact eigenvectors. Their entire one-particle vacuum-column space reduces both evolutions, the common $\lambda$ contributes only a cancelling phase, and the direct sum estimate above gives the full comparison on their span with a reference, including both packets. The adjoint rectangle works by J. The left contraction $|u\rangle\langle0|$ prepares any such normalised vector from $\Omega$ with probability $\rho_{00}$. Preparing and filtering a vector and being granted the corresponding reflection as a native word are different. In particular no projector onto the entire vacuum is a free letter.

## 3. Which words and which direction?

An elementary letter is any contraction of the CAR algebra of a single group (both flavours, all internal modes), or a field $\gamma_A(v_t)$ or $\gamma_C(v_t)$ with $0\le t\le e$. Include the paired unitaries $Z_t=i\gamma_A(v_t)\gamma_C(v_t)$ at unit charge. Products have length at most L. The reference tests and right readouts are separate. The word list generates the entire matrix algebra without the length cut. It does not include a free left inverse translation, arbitrary mixtures with coherent amplitude gain, or unrestricted access to the compiler. Representatives of forward images lie in $\mathcal M$ and can be audited with packet offsets up to $2e$ as outputs. For the antiunitary and implementation conventions see the standard-form definitions above. The conclusion concerns distance to the factor, not closure of a finite list.

Take $Z=Z_0$, $X=\gamma_A(v_0)$. Z is a self-adjoint unitary with vacuum mean zero by independent flavour parity. $\|[Z,X]\Omega\|=2$. We prove uniformly
$$
\begin{split}
 \operatorname{dist}(U(a)V U(a)^*,\mathcal M_1)&=O(\sqrt{L/m}) && (0\le a\le e),\\
 \|[Z,U(a)V U(a)^*]\|&=O(\sqrt{L/m}) && (1\le a\le2)
\end{split}                                                           \tag{2}
$$
for every allowed word V. Here $\mathcal M_1$ is the contraction ball. To see this, first bound the commutator of V with a target field $\gamma(u)$ or $\gamma(iu)$ using the **graded** sign for odd homogeneous letters, or with an even product of two such fields using the ordinary commutator. We only need even targets, so arbitrary group contractions need no parity splitting. The targets are the number operator of b before and after free evolution, pulled back to $v_{-1-a}$, and the pulled-back Z built from $v_{-a}$ at $a\in[1,2]$. Each target mode overlaps each same-flavour packet letter by at most $q^m$.

Remove from each target mode the groups touched by individual letters of V. This costs at most $\sqrt{L/m}$ in vector norm, hence at most twice that in an even product. Do **not** renormalise. The truncated even product commutes exactly with every individual letter. Its factors have overlap with any packet letter bounded by $q^m+L/m$ by Cauchy–Schwarz on the removed groups. Anticommuting a field through two factors costs at most four times this bound, and through a paired letter at most eight times. The same estimate covers number operators by writing $c,c^*$ in terms of two fields. Telescoping gives a commutator at most
$$
 D=4\sqrt{L/m}+8L(q^m+L/m)=O(\sqrt{L/m}).
$$
Since $L^3\le m$ the last polynomial term fits. Commuting a left word past W costs at most $2D$. Twice, before and after free translation, this bounds the distance to the freely translated left word by $4D$ plus the T error. Its commutator with Z costs D more, plus twice the replacement error. This proves (2).

**Reverse leakage.** Use the right field $R_{\gamma_A(b)}$. At $a=-1$, omit T, and commute the inner W past Z at cost $O(q^m)$ by the same field calculation. The freely translated $Z_{-1}$ flips occupation in the A mode b. The outer W therefore turns it into left $Z_{-1}$ times right $(1-2n_{b,A})$. This anticommutes with the right field. The reverse commutator on $\Omega$ has norm $2-O(q^m+m^{-6})$. In particular the two factor balls are far apart in reverse and Z is far from the translated factor. The test fails badly for the nearly equal factors of F14. It would also fail the *forward* test here if b were freely available on the left. This is an operational interval with a restricted list of words, not an exact relative commutant.

**Matching.** Use $D_j$ for any A occupation in group j. They commute, $\langle H\rangle_\Omega\le M m^{-12}$. Replacing $\Omega$ by o and omitting T incurs $O(m^{-6})$ in vector norm. On o, $Z o$ has exactly one A particle. Under inverse dressed translation the right vacuum makes W inert, so that particle remains in the bank with certainty. Thus $p=1-O(m^{-6})$ in (1). The claimed order is necessary even in the vacuum norm. It also suffices in operator norm by (2). Taking $\theta$ a sufficiently large constant times $\sqrt{L/m}$ meets the frozen thresholds eventually.

**Offset tests.** At offsets u in $[0,1/2]$ replace Z by $Z_u$. The same estimate for the commutator at $a\in[u+1,u+2]$ uses differences from 1 to at most $e+5/2<2e+1$. For the reverse test at $a=-1-u$ the freely translated packet is again b. At present it anticommutes with its own X. Packets at distinct fixed offsets have exponentially small mutual overlaps. Include fields at common offsets for overlapping menus. This supplies jointly interrogable tests, not an intersection theorem for continuum von Neumann algebras. In the single-b version, for fixed $1<a\le2$, Z itself is close to the translated factor: $v_{-a}$ has exponentially small overlap with b. Sustained menu commutation alone is therefore too weak even in this example.

**Finitely many genuine separations for the same Z.** Fix any finite set of distinct cuts $a_i\in[1,2]$ containing 1. Replace $n_{b,A}$ in W by the projection onto odd occupation of the A subspace spanned by all $v_{-a_i}$. Its parity is the product of $1-2n$ for an orthonormal basis. The Gram matrix differs from identity by exponentially little in m because the cuts have fixed positive separation. Multiplying the column matrix by its inverse square root changes each vector by exponentially little (diagonalise the Gram matrix). Equivalently the basis change has uniformly bounded column sums. Each basis vector thus has group mass $O(1/m)$ and overlap with any forward packet, including its free shift by $a\le e$, of order $q_*^m$ where $q_*=\max_{1\le t\le2e+2}|\cos(\pi t/8)|<1$. The same truncation and telescoping proof works for each factor and for their fixed product. At $-a_i$ the freely translated Z flips subspace parity exactly, as does the corresponding right field. The reverse leakage follows at every chosen cut simultaneously. At cut $a_i$ the same argument works for $Z_u$ whenever $a_i-u$ is another chosen cut. For instance take cuts $1,5/4,3/2$. $Z_0$ works at all three, $Z_{1/4}$ at the last two and $Z_{1/2}$ at the last. For menu commutation at these cuts use $a_i-u\ge1$. No estimate uniform in the number of cuts follows.

**Which preparations can be repeated?** A sharp source here delivers the prepared state at initialisation. It does not hand the observer a reusable vacuum filter. For a deterministic approximate implementation a group field on $\Omega$ instead of o gives vector error $O(m^{-6})$ and never fails. Preparing the exact vacuum column directly is also possible by initialisation. On the k-particle vacuum column over designated lines, taking exterior powers and telescoping the one-particle estimate gives error $k\xi$. In particular $Zo$ uses two of these lines in superposition, and $Z\Omega$ differs by $O(m^{-6})$. The comparison does not cover the entire spectral projector between the endpoint energies.

**Access counterexample.** Give the left observer the reusable contraction $C=|u\rangle\langle0|$ from the preparation bound. Then $\|Z U C U^*\Omega\|=\sqrt{\rho_{00}}$, while $\|U C U^* Z\Omega\|=O(m^{-6})$ because the backwards state is within this error of a two-particle column. Even one such letter defeats the construction. The same holds for a reusable vacuum projector. Coherent choice of group is a different enlargement, quantified [separately](COHERENT.md).

## Limits

The scaled word error is sharp for the detector condition and the stated range of L. The clock register is intentionally large. These are not optimal physical gate counts. The individual group fields, packet fields, and modular comparison use the same degrees of freedom. A control that couples only a spectator clock to the reference would not establish the comparison on these packets. Nothing selects these weights or this synthesis dynamically. In particular the algebraic translation is compiled rather than a bounded-strength microscopic evolution for duration a. See [costs and access](MODEL.md).
