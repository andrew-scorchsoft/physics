# D100. Escape of one particle versus two

Use [BLIND](BLIND.md)'s massive free field, localisation conventions and algebraic gate budget. Let the excited codeword be any fixed complex symmetric normalised Schwartz wavefunction $F(x,y)$ in the two-particle sector. We allow infinite Schmidt rank. Define probabilities using $|F|^2$ in the annihilation-operator position representation,

$$
 q(r)=\Pr(\max(|x|,|y|)>r),\qquad
 b(r)=\Pr(\min(|x|,|y|)>r).
$$

Here $q$ counts **either** particle outside, unlike the single-particle tail in BLIND. These are parameters of the wavefunction. Neither probability assumes a physically accessible spatial particle counter.

## Bounds and sharp regime

**PROVED in this model, see [the independent check](GENERAL-REVIEW.md).** Take the worst trace distance including a reference. Put $c(q)=1-\sqrt{1-q}$ and

$$
 D(q,b)=\max_{0\le t\le1}
 \frac{bt+\sqrt{b^2t^2+4c(q)^2 t(1-t)}}2 .
$$

Equivalently $D=b$ if $b\ge c$, and $D=c^2/(2c-b)$ otherwise, where $c=c(q)$. Indeed the expression at fixed $t$ is the larger root of $\lambda^2-bt\lambda-c^2t(1-t)=0$. For $b\ge c$, substitution of $b$ gives $(1-t)(b^2-c^2t)\ge0$ with equality at $t=1$. In the other case substitution of $c^2/(2c-b)$ gives $(ct-\lambda)^2$, with equality at $t=\lambda/c$.

For a buffer $d\to\infty$ with $d\le R/6$, use subscripts $\pm$ for evaluation at $R\pm 3d$. There is a fixed finite mean free-energy allowance sufficient for

$$
 D(q_+,b_+)-C(q_+^2+e^{-md/128})
 \ \le\ \epsilon_*(R)\ \le\
 D(q_-,b_-)+C(q_-^2+e^{-md/128}).
 \tag{1}
$$

Constants may depend on the fixed state and mass. The exponent in the remainder is deliberately conservative. The lower bound needs only commutation with the exterior. The upper bound allows an entire finite set of local oscillators to be addressed at once. Its size need not stay bounded.

Thus if $q_\pm=q(R)+o(q(R))$, $b_\pm=b(R)+o(q(R))$ and $e^{-md/128}=o(q(R))$, the optimum is $D(q(R),b(R))+o(q(R))$. A sufficient shell condition for both probability estimates is $\Pr(R-3d<|x|\le R+3d)=o(q(R))$, by symmetry. Stability of the maximum alone need not control the minimum. Since $q/4\le D(q,b)\le b+c(q)/2$, stability of $q$ alone with the exponential condition suffices for order $q$. If $b_-=o(q)$ the sharp coefficient is $1/4$ in this notation, also without a reference by BLIND's equatorial test. If $b/q\to1$ under both stability conditions the coefficient is 1. Indeed $c(q)\le b$ then implies $D=b$ by squaring the inequality for each $t$. A pair that escapes together loses population at leading order.

## A finite set of modes for either side

Test the argument against a packet whose exterior mass is spread over arbitrarily many orthogonal modes. Controlling just the largest Schmidt coefficient would miss the signal. Use a real smooth multiplier $0\le\chi\le1$, supported on the chosen side at least $2d$ from the sphere, equal to one on that side at distance at least $3d$. Derivatives of each fixed order are uniformly bounded. For the exterior take the plateau all the way to infinity. All exterior smears below are Schwartz with a gap from the boundary. Cutting them off smoothly at infinity gives convergence in the one-particle norms, so their Weyl operators belong to the exterior von Neumann algebra by strong closure.

From two copies of real $L^2$ to one form the real integral operator

$$
 T=(\chi\,\mathrm{Re}\,F,\ \chi\,\mathrm{Im}\,F),
$$

where the multiplier acts on the output coordinate only. Its trace norm is bounded independently of the cutoff. Indeed the original Schwartz kernels factor through $(1-\Delta+|x|^2)^{-k}$ on the left, Hilbert–Schmidt for $2k$ greater than the spatial dimension by the Hermite spectrum. The remaining differentiated kernel is Hilbert–Schmidt. Multiplication by $\chi$ is contractive. Also $T$ has uniformly bounded Hilbert–Schmidt norm into every fixed $H^j$.

Keep left singular vectors $g_i$ with singular values at least $\tau$, let $P$ be their complexified orthogonal projection, and $n$ their number. Then

$$
 n\le C/\tau,\quad
 \|(1-P)_x \chi(x) F\|\le C\sqrt\tau,\quad
 \|P\|_{L^2\to H^j}\le C_j/\tau .
 \tag{2}
$$

The squared discarded singular values sum to at most $\tau\|T\|_1$. On the retained space invert the singular values and apply $T$ to obtain the last bound. Each mode is real, Schwartz and supported where required. Symmetry gives the corresponding second-leg estimates.

Let $X$ denote the indicator of the plateau side beyond distance $3d$. In either choice of side,

$$
 \|P^{\otimes2} F\|^2\ge\|X^{\otimes2} F\|^2-O(\sqrt\tau),\qquad
 \|(1-P)^{\otimes2} F\|^2\le\|(1-X)^{\otimes2} F\|^2+O(\sqrt\tau).
 \tag{3}
$$

For the first inequality put $h=\chi^{\otimes2}F$. Then $\|(1-P^{\otimes2})h\|=O(\sqrt\tau)$ and $a=\langle h,F\rangle\ge\max(\|h\|^2,\|X^{\otimes2}F\|^2)$. Hence $a\le\sqrt a\|P^{\otimes2}F\|+O(\sqrt\tau)$ and use twice the product bounded by the sum of squares. For the second replace $F$ after the two complementary projections by $(1-\chi)^{\otimes2}F$. The discarded terms contain a factor $(1-P)\chi$ on at least one leg and cost $O(\sqrt\tau)$ by (2). No commutation of $P$ and $\chi$ is assumed.

## Simultaneously local canonical pairs

Set $s=e^{-md/2}$ and take $s^{1/32}\le\tau\le1$. Apply the second cutoff of BLIND on the chosen side to $\omega^{1/2}g_i,\omega^{-1/2}g_i$, giving real smears $L_i,M_i$. The heat-kernel estimate there bounds each error in $L^2,H^1$ respectively by $Cs/\tau$, using (2) with $j=2$. The uncut norms are $O(1/\tau)$. Thus the matrix $A_{ij}=\langle L_i,M_j\rangle$ differs from identity in operator norm by $O(ns/\tau^2)=O(s/\tau^3)$. Replace the columns $M$ by $MA^{-1}$. The resulting oscillators $B_i=a(u_i)+a^\dagger(v_i)$ obey the exact joint canonical relations, with

$$
 \|\sqrt\omega(u_i-g_i)\|+\|\sqrt\omega v_i\|\le \delta=Cs\tau^{-5}.
 \tag{4}
$$

Indeed the additional error per column is at most $Cn\tau^{-1}\|A^{-1}-I\|$. Their matrix units act in a finite-mode Fock representation with multiplicity. Denote the ideal oscillators by $a_i=a(g_i)$. They are comparison operators only.

Here are details ensuring that the growing mode count causes no hidden loss. If $n=0$ use only the identity. Otherwise on any fixed finite total-particle sector range, the difference of the two total mode numbers $N_B-N_a$ has norm $O(n\delta)$ by expansion. Their spectral projections at any fixed integer differ there by $O(n\delta)$ by decomposing into ideal mode-number eigenspaces and using the unit spectral gap as in BLIND. Write $P^B_0,P^a_0$ for the two mode-vacuum projections.

Each matrix unit between occupation multi-indices of total degrees at most three differs on such sectors by $O(n^2\delta)$. To see this, write the unit as a normalised product of creators, the vacuum projection and annihilators. Replace the annihilators first at cost $O(\delta)$ since the normalised creators times $P^B_0$ are bounded by one. On the component orthogonal to $P^a_0$ the remaining expression costs $O(n\delta)$ by the projection estimate. On the ideal mode vacuum the cost of removing $P^B_0$ before the creators is bounded by a constant times
$\|(N_B)^2 P^a_0\psi\|$, since creation of at most three quanta grows at most as $(1+N_B)^{3/2}$ on positive levels. This is $O(n^2\delta)\|\psi\|$ by applying $N_B-N_a$ first and then $N_B$ on sectors enlarged by two. Replacing the remaining creators costs $O(\delta)$. This argument uses bounds on finite **physical** sectors and never assumes a finite cutoff of the field.

## Exterior obstruction including population

Take $P$ exterior, $\tau=s^{1/32}$. The ideal probabilities of at least one and exactly two in these modes are $q'=1-\|(1-P)^{\otimes2}F\|^2$ and $b'=\|P^{\otimes2}F\|^2$. By (3) they dominate $q_+,b_+$ respectively up to $O(\sqrt\tau)$. They are also bounded above by $q(R),b(R)$ by support.

The exterior event $1-P^B_0$ has vacuum amplitude norm $O(n\delta)$ and excited probability $q'+O(n\delta)$. BLIND's splitting of the coherence therefore bounds the modulus of the transmitted coherence by $\sqrt{1-q'}+O(n\delta)$ for large $R$. For population let $J$ be the pulled-back effect for output zero, so $0\le J\le I$, commuting with the exterior modes. Write $e$ for the receiver's worst error. Then $\langle\Omega,J\Omega\rangle\ge1-e$. If $b'>0$ let $V_B$ be the exterior matrix unit from its mode vacuum to the normalised pair with coefficients $P^{\otimes2}F/\sqrt{b'}$. Since the corresponding ideal unit sends $\Omega$ to this exact pair, the estimates above give

$$
 \|P^B_2 F-\sqrt{b'}V_B\Omega\|\le C n^4\delta.
$$

Here $P^B_2$ counts total exterior mode number two. There are at most $O(n^2)$ pair coefficients, each of modulus at most one. For $b'>0$ use $V_B^\dagger V_B=P^B_0$, the small vacuum contamination and commutation with $J$ to get the following bound, which holds trivially for $b'=0$,

$$
 \langle F,JF\rangle\ge\langle P^B_2 F,J P^B_2 F\rangle
 \ge b'(1-e)-O(n^4\delta).
$$

Use input $\sqrt{1-t}|00\rangle+\sqrt t|11\rangle$ on logical qubit and reference. Compress ideal minus actual output to these two basis vectors. The first diagonal entry is nonnegative, the second is at least $t b'(1-e)-O(n^4\delta)$, and the off-diagonal modulus is at least $\sqrt{t(1-t)}[c(q')-O(n\delta)]$. The positive part of the full difference has trace at least the largest eigenvalue of this compression. Maximising yields $e\ge D(q_+,b_+)-b_+e-O(\sqrt\tau+n^4\delta)$, since $D$ is locally Lipschitz near zero and increasing in both arguments. Divide by $1+b_+$ to obtain (1).

## Interior decoder and energy throughout

Now take $P$ interior and $\tau=(q_-+s^{1/128})^4$ at sufficiently large $R$. Define $q'=1-\|P^{\otimes2}F\|^2$ and $b'=\|(1-P)^{\otimes2}F\|^2$. These are bounded above by $q_-,b_-$ up to $O(\sqrt\tau)$ by (3). In the ideal modes exchange the normalised retained pair with probe zero and mode vacuum with probe one. Flip the probe on the entire mode-number-one sector and act identically elsewhere. The vacuum input is unchanged. The pair input becomes the sum of vacuum with probe one and amplitude $\sqrt{1-q'}$, the one-survivor component with probe one, and the two-missed component with probe zero. These field components are orthogonal. The coherence is multiplied by $\sqrt{1-q'}$ and excited population $b'$ is transferred to zero.

For any pure input $|0u\rangle+|1v\rangle$ with reference vectors and $\|v\|^2=t$, ideal minus decoded state is the sum of $-b'|0v\rangle\langle0v|$ and the two-dimensional block on the orthogonal directions $|0u\rangle,|1v\rangle$ with diagonal $0,b't$ and off-diagonal $c(q')\sqrt{t(1-t)}$ in the normalised basis. The triangle inequality gives half trace norm at most $D(q',b')$, with equality at the maximising $t$ for orthogonal reference vectors. Purification covers mixed inputs.

Use the same exchange $S$ in either oscillator system and $U_t=\exp[-it\pi(I-S)/2]$ for gate time $0\le t\le1$. The generator has norm at most $\pi$. The nonidentity part uses only levels up to two, so replacing ideal by true modes costs at most $C n^6\delta$ in vector norm on the code by the matrix-unit bounds. This already proves the error estimate provided energy remains bounded.

For ideal modes the images throughout are linear combinations with bounded coefficients of the initial and final vectors since $S^2=I$. It suffices to control the $H^1$ norms of all projected pieces of $F$. First $P_x\chi(x) F$ has uniformly bounded $H^1$ in $x$ because $PT$ equals $T$ times its retained **right** singular projection and $T$ is uniformly Hilbert–Schmidt into $H^1$. For the remainder interpolate (2) at order 16 with the norm-one $L^2$ bound to obtain

$$
 \|P_x (1-\chi(x))F\|_{H^1_x L^2_y}
 \le C\tau^{-1/16}\sqrt{q_-}\le C.
$$

A projection on the other leg is contractive in this norm. Interchange $x,y$ and subtract from $F$ for complementary projections. These estimates control the mean free energy of every ideal output.

Finally compare physical annihilation commutators as in BLIND,

$$
 [a(k),U^B_t]=\sum_i\{u_i(k)[B_i,U^B_t]-v_i(k)[B_i^\dagger,U^B_t]\}.
$$

For each finite mode set this follows by the Weyl integral of matrix units, with form-domain extension as in [REFEREE](REFEREE.md). The ideal identity has coefficients $g_i,0$. Both oscillator commutators are bounded uniformly since only levels through three occur. In the respective oscillator bases their coefficients are identical and bounded. There are $O(n^6)$ entries, so the difference per commutator on the code costs at most $Cn^8\delta$. Thus the difference of the two physical commutators applied to a code vector in $L^2(\omega(k)\,dk)$ is at most

$$
 Cn(\delta+\tau^{-1}n^8\delta)\le Cs\tau^{-15}=o(1).
$$

The ideal commutator has bounded weighted norm by the ideal output and input energies. Adding back $U_t^B a(k)\psi$ proves the uniform energy estimate for the actual gate. Also $n^6\delta=O(s^{1/2})$ and $\sqrt\tau\le2(q_-^2+s^{1/64})$, as required in (1).

## What remains open

For packets changing appreciably across the required buffer, (1) need not give a matching lower bound. Even in the sharp regime the energy estimate charges mean free energy on the code throughout the algebraic operation. It does not price the number of controls, transport a distributed probe to a point or supply a finite-speed gate. No claim of priority or laboratory prediction follows.
