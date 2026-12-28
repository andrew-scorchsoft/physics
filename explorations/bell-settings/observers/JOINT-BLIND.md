# Can Bob join a vanishing fraction of his qubits and still show a violation?

Blind derivation · 27 December 2026. AI-assisted, no specialist review.

## Answer

**No.** Fix $c>0$ and let $s\ge c\,n^{1/4}$. If Bob's largest block is $k=o(n)$, one local model reproduces every pair of settings with total variation error tending to zero. So no Bell inequality, with any number of settings, keeps a violation. The needed block size is linear in $n$. A linear fraction does work, if the noise constant is small enough for that fraction.

**Why, in one paragraph.** A test at scale $n^{1/4}$ turns two spin axes by angles of order $n^{-1/4}$. On the whole sample these turns fail to commute by a phase of order one. Split into $l$ blocks, each block carries a phase of order $l^{-1/2}$ with a random sign, but *the uncertainty costs add in absolute value*. The costs $D(\xi),D(\zeta)$ for two directions obey $D(\xi)D(\zeta)\gtrsim l$. So a product state of many blocks can be sharp along only one line of directions. A state that is sharp along one line and blurred across it has an essentially positive phase-space density. That density is the local model.

## Setting

Units: $\nu=n^{1/4}$. Alice's answer is $Y_a=J_a/\nu+cZ$ with $Z$ standard normal (more noise only helps the local side, since it is local processing). For each question $b$ Bob has a fixed partition into blocks of at most $k$ qubits. Every effect of his measurement is a product over the blocks, $M_\beta=\bigotimes_i M_{\beta,i}$. This covers separate block measurements, any adaptation between blocks, and local ancillas. It does not cover a partition that is itself chosen from earlier outcomes. Shared randomness is a mixture and changes nothing. Splitting each factor into rank-one pieces only gives Bob more information, so take rank one. Write $\tau$ for the normalised trace. Alice's unnormalised state with answer $\beta$ is $2^{-n}M_\beta^T$, a product of pure states. The average over $\beta$ is maximally mixed.

**Theorem 1 (PROVED below).** Let $k=o(n)$. There are local models, one for each $n$, with laws $Q_{ab}$ such that
$$\sup_{a,b}\|P_{ab}-Q_{ab}\|_1\longrightarrow 0 .$$
The supremum is over all unit vectors $a$ and all Bob measurements $b$ of the stated kind. In particular CHSH is at most $2+o(1)$.

**Reduction to few blocks (PROVED).** Fix any integer $l$. For large $n$ group Bob's blocks into $l$ groups, each of size $n_i$ within $k$ of $n/l$. Product effects over blocks are product effects over groups. So it is enough to show that, for exactly $l$ groups with $n_i/n\to1/l$, the limit superior of the error as $n\to\infty$ is at most $\epsilon(l)$ with $\epsilon(l)\to0$. The order of limits is always $n\to\infty$, then $l\to\infty$, then $\eta\to0$, then $\rho\to\infty$.

## Step 1. A small turn changes little (PROVED)

**Lemma 1.** Let $X,X'$ be Hermitian on Alice's side and add independent Gaussian noise of deviation $s$ to each. For any Bob measurement the two joint laws with $\beta$ differ in $L^1$ by at most $\|X-X'\|_{2,\tau}/s$, where $\|D\|_{2,\tau}^2=\tau(D^2)$.

*Proof.* Let $G_y(X)$ be the square root of the Gaussian density at $y-X$, so the effect density is $G_y(X)^2$. Let $\psi_\beta$ be the unnormalised vectors after Bob's (dilated) answer. With $\Delta_y=G_y(X')-G_y(X)$,
$$G_y(X')^2-G_y(X)^2=G_y(X')\Delta_y+\Delta_yG_y(X).$$
Cauchy–Schwarz over $\beta$ and $y$ bounds the $L^1$ distance by $2(\int\sum_\beta\|\Delta_y\psi_\beta\|^2dy)^{1/2}=2(\int\tau(\Delta_y^2)dy)^{1/2}$. In the two eigenbases $\int\tau(\Delta_y^2)dy=\sum_{x,x'}\tau(P_xP'_{x'})\,2(1-e^{-(x-x')^2/8s^2})\le\|X-X'\|_{2,\tau}^2/(4s^2)$. ∎

**Localising.** For a spin $J$ and resolution $r$ use $K^a_g=(2\pi r^2)^{-1/4}\exp(-(J_a-g)^2/4r^2)$ for the axes $x$, $y$, $z$ in turn. Take $r=\rho\nu$ with $\rho\ge1$. Forgetting $g$, each stage is a random turn about $a$ by an angle with law $N(0,1/4r^2)$. Hence:

* The maximally mixed state is kept.
* If this is done on each group separately, or on the whole spin, Heisenberg's $J_a$ becomes $\sum_i(R_i^{-1}a)\cdot J^{(i)}$ with $\mathbb E|R_i^{-1}a-a|^2\le 9/4r^2$. By Lemma 1 each such step costs at most $\sqrt{n/4}\,(3/2r)/(c\nu)=3/(4\rho c)$ in $L^1$.
* On average over all records, the variances of the three components after the step sum to at most $14r^2$. The last axis gives $r^2$. The middle axis has one later turn, which adds at most $\sqrt n/(2r)\le r$ to the root mean square. The first axis has two later turns. So the sum is at most $(1+4+9)r^2$.

We analyse the experiment in which Alice's side is first localised group by group (record $g$), then localised as a whole (record $g'$). Both are inventions of the analysis. The total change is at most $3/(2\rho c)$. Given $(\beta,g)$ Alice's state $\sigma_{\beta g}$ is still a product of pure group states.

## Step 2. The quasi-density as a local model (PROVED)

For a state $\sigma$ let $W_\sigma$ be the function on $\mathbb R^3$ whose Fourier transform is $\operatorname{tr}(\sigma e^{i\xi\cdot J/\nu})e^{-c^2|\xi|^2/2}$. It is real, integrates to one, and its marginal along $a$ is *exactly* the law of $Y_a$. It may be negative. It is linear in $\sigma$, so its average over Bob's records is
$\bar W$, with transform $\cos(|\xi|/2\nu)^ne^{-c^2|\xi|^2/2}$, for every question $b$.

**Lemma 2.** Let $N_b$ be the average over records of $\int (W)_-$. There is one local model with $L^1$ error at most $2N_b$ for every $a$ and $b$.

*Proof.* Share $T$ with density $\bar W_+/\!\int\!\bar W_+$. Put $q_\beta=\sum_g P(\beta,g)(W_{\beta g})_+$. Bob answers $\beta$ with probability $q_\beta(T)/\sum_{\beta'}q_{\beta'}(T)$. Alice answers $a\cdot T$. Since $\sum_\beta q_\beta\ge\bar W_+\ge$ the density of $T$, replacing the model's joint density by $q_\beta(T)$ costs $\int\sum_\beta q_\beta-1=N_b$. Replacing $q_\beta$ by $\sum_gP(\beta,g)W_{\beta g}$ costs at most $N_b$. That last function has the exact marginals. ∎

The second localisation turns $W_\sigma$ into an average of its rotations, $W(R^{-1}T)$. This cannot raise the negative mass.

**Lemma 3 (crude bound).** For any pure $\sigma$ with mean $m$ put $A=\langle|J-m|^2\rangle/\nu^2$ and $B=\langle|J|^2\rangle/n$. Then $\int|W_\sigma|\le C_c(1+A+B)^{3/4}$, with $C_c$ depending only on $c$.

*Proof.* For $\lambda>0$, Cauchy–Schwarz with weight $(1+|T|^2/\lambda^2)^2$ and Plancherel give
$$\int|f|\le C\lambda^{3/2}\big(\|\hat f\|_2+\lambda^{-2}\|\Delta\hat f\|_2\big).\tag{1}$$
Shift $T$ by $m/\nu$. By Duhamel's formula the second derivatives of $\langle e^{i\xi\cdot(J-m)/\nu}\rangle$ are integrals of terms bounded by products of two norms $\|(J_a-m_a)e^{it\xi\cdot J/\nu}\psi\|/\nu$. The unitary turns $J$ by an angle at most $|\xi|/\nu$, so each norm is at most $\sqrt A+|\xi|\sqrt B$. Take $\lambda^2=1+A+B$ in (1). ∎

## Step 3. Good records (PROVED)

Write $m_i$ for the mean spin of group $i$ in $\sigma_{\beta g}$. Call a record good if

1. $\sum_i\langle|J^{(i)}-m_i|^2\rangle\le 14\,l\,r^2/\eta$,
2. $\sum_i\langle|J^{(i)}|^2\rangle\le n/\eta$ and $\langle|J|^2\rangle\le n/\eta$,
3. $\sum_i\langle|J^{(i)}|^4\rangle\le n^2/(l\eta)$, where $|J|^4=(J\cdot J)^2$,
4. $\sum_i\langle(e\cdot J^{(i)})^2\rangle\ge n/8$ for every unit vector $e$.

The average state is maximally mixed, with $\tau(|J|^2)=3n/4$ and $\tau(|J^{(i)}|^4)\le15n_i^2/16$. Markov's inequality handles 1 to 3 with failure probability $O(\eta)$. For 4 the entries of $S=\sum_i\frac12\{J^{(i)}_a,J^{(i)}_b\}$ have mean $\delta_{ab}n/4$ and variance $O(n^2/l)$ under $\tau$, and $\langle S\rangle^2\le\langle S^2\rangle$, so Chebyshev gives failure $O(1/l)$ for all $e$ at once. Thus $P(\text{bad})\le C(\eta+1/l)$.

Bad records are harmless. After the whole-spin localisation the average of $A$ over all records is at most $14\rho^2$, and that of $B$ is $3/4$. By Lemma 3 and Hölder, bad records add at most $C_c\,P(\text{bad})^{1/4}(2+14\rho^2)^{3/4}$ to $N_b$.

## Step 4. The limit $n\to\infty$ at fixed $l$ (PROVED)

Fix $l,\rho,\eta$ and any sequence of good records. The vectors $m_i/\sqrt n$ are bounded, so pass to a subsequence with $m_i/\sqrt n\to v_i$. Let $\chi_{i,n}(\xi)=\langle e^{i\xi\cdot(J^{(i)}-m_i)/\nu}\rangle$. Second moments are bounded, so these are equicontinuous on compact sets, and a further subsequence converges locally uniformly to $\chi_i$.

*The limit is a quantum state of a flat phase space.* The product of two small rotations $\xi/\nu$, $\zeta/\nu$ is a rotation by $(\xi+\zeta)/\nu\pm\frac12\xi\times\zeta/\nu^2+O(\nu^{-3})$. The extra piece acts as the number $\pm\frac12(\xi\times\zeta)\cdot v_i$ up to $O(1/\nu)$. This follows by Duhamel, because $J^{(i)}-m_i$ is of size $O(\nu)$ on the state, also after a turn by $O(1/\nu)$. Therefore the matrices $\chi_i(\xi_b-\xi_a)e^{\frac i2 v_i\cdot(\xi_a\times\xi_b)}$ are positive semidefinite (flip the sign of every $v_i$ if needed). The usual quotient construction gives a unit vector $\Omega_i$ and unitaries with
$$W_i(\xi)W_i(\zeta)=e^{-\frac i2v_i\cdot(\xi\times\zeta)}W_i(\xi+\zeta),\qquad \chi_i(\xi)=\langle W_i(\xi)\rangle .$$
Write $W_i(\xi)=e^{i\xi\cdot X_i}$. The means of $X_i$ vanish and $\sum_i\langle|X_i|^2\rangle\le14l\rho^2/\eta$.

*Negative mass converges.* The transforms converge locally uniformly under a Gaussian envelope, so the densities converge uniformly. By (1) and the second-derivative bound in Lemma 3 the mass of $|W|$ outside a ball of radius $\Lambda$ is $O_l(\Lambda^{-1/2})$ uniformly. So the densities converge in $L^1$. Hence the limit superior of the worst negative mass over good records is at most the worst negative mass of the limit objects, which have transform $F(\xi)e^{-c^2|\xi|^2/2}$ with $F=\prod_i\chi_i$, and satisfy
$$\textstyle\sum|v_i|^2\le\frac1\eta,\quad |V|^2\le\frac1\eta\ \ (V=\sum v_i),\quad\sum|v_i|^4\le\frac1{l\eta},\quad\sum(e\cdot v_i)^2\ge\frac18 .$$
In the last bound the variances vanish in the limit, since they are $O_l(\sqrt n)$ against $n$. Hölder's inequality then gives, for all unit $e$,
$$\sum_i|e\cdot v_i|\ \ge\ \frac{(1/8)^{3/2}}{(1/(l\eta))^{1/2}}\ =\ c_0\sqrt{l\eta}.\tag{2}$$

## Step 5. Costs add across blocks (PROVED)

Put $d_i(\xi)=1-|\chi_i(\xi)|^2$ and $D=\sum_id_i$. Then $|F|\le e^{-D/2}$.

**Lemma 4.** Let $|\xi|,|\zeta|\le\Xi$ and $D(\xi),D(\zeta)\le M$, with $\Xi$, $M$ at most powers of $\ln l$. For $l$ large (given $\eta$), $|\xi\times\zeta|\le \kappa:=C_\eta M/\sqrt l$.

*Proof.* Let $\omega_i=(\xi\times\zeta)\cdot v_i$. Since $|v_i|\le(l\eta)^{-1/4}$, $|\omega_i|\le\pi$. Subtracting the means of the two unitaries leaves the commutator unchanged. Cauchy–Schwarz gives
$$2|\sin(\omega_i/2)|\,|\chi_i(\xi+\zeta)|=|\langle[W_i(\xi),W_i(\zeta)]\rangle|\le2\sqrt{d_i(\xi)d_i(\zeta)},$$
and $|\chi_i(\xi+\zeta)|\ge|\chi_i(\xi)\chi_i(\zeta)|-\sqrt{d_i(\xi)d_i(\zeta)}$. If both costs are at most $1/4$ this is at least $1/2$, so $|\omega_i|\le2\pi\sqrt{d_i(\xi)d_i(\zeta)}$. At most $8M$ groups fail that condition. They contribute at most $|\xi\times\zeta|\sqrt{8M}\,(\sum|v_i|^2)^{1/2}\le|\xi\times\zeta|\sqrt{8M/\eta}$ to $\sum|\omega_i|$, which is less than half of the bound (2) for large $l$. Hence $\frac12c_0\sqrt{l\eta}\,|\xi\times\zeta|\le2\pi\sum_i\sqrt{d_i(\xi)d_i(\zeta)}\le2\pi M$. ∎

## Step 6. Sharp along one line means positive (PROVED)

**A positive comparison.** Let $N=c^2uu^T+q^2(1-uu^T)$ or $N=q^2I$, with $q\ge c$ and $cq\ge|V|/2$. Then $F(\xi)e^{-\frac12\xi\cdot N\xi}$ is the transform of a probability density. Indeed $F$ satisfies the twisted positivity of Step 4 with $V$. The Gaussian satisfies it with $-V$. To see this, take out diagonal factors and use the entrywise exponential of the kernel $\xi^TN\zeta-\frac i2V\cdot(\xi\times\zeta)$. That kernel is positive because $(\xi^TN\xi)(\zeta^TN\zeta)\ge|N^{1/2}\xi\times N^{1/2}\zeta|^2\ge c^2q^2|\xi\times\zeta|^2$. The entrywise product of the two kernels has no twist, so Bochner's theorem applies. Take $q=\max(c,1/(2c\sqrt\eta))$, which does not depend on $l$.

So the negative mass is at most $\int|f|$, where
$$\hat f=F\,h,\qquad h(\xi)=e^{-c^2|\xi|^2/2}-e^{-\frac12\xi\cdot N\xi},\qquad 0\le h\le C\,\delta(\xi)^2e^{-c^2|\xi|^2/2},$$
with $\delta$ the distance from the line $\mathbb Ru$ (or from the origin when $N=q^2I$). Constants from here on depend on $c,\rho,\eta$ but not $l$.

**Derivatives of $F$.** With $t_i=\frac12v_i\cdot(a\times\xi)$ the Weyl relations give
$$\partial_a\chi_i=i\langle(X_{i,a}+t_i)W_i(\xi)\rangle,\qquad\partial_a^2\chi_i=-\langle(X_{i,a}+t_i)\Omega_i,\,W_i(\xi)(X_{i,a}-t_i)\Omega_i\rangle .$$
As $X_{i,a}$ has mean zero, $|\langle X_{i,a}W_i(\xi)\rangle|\le\|X_{i,a}\Omega_i\|\sqrt{d_i(\xi)}$. This square root is what gives spread $\sqrt l$ and not $l$. Sum over groups, using $\sum_i\|X_{i,a}\Omega_i\|\sqrt{d_i}\le(\sum\langle X_{i,a}^2\rangle)^{1/2}\sqrt D$ and $(\sum|v_i|)^2\le l/\eta$. Dropping one or two factors from the product costs at most $e$. With $L=C\sqrt l$,
$$|F|\le e^{-D/2},\quad|\nabla F|\le CL(1+|\xi|)(1+D)e^{-D/2},\quad|\Delta F|\le CL^2(1+|\xi|^2)(1+D)e^{-D/2}.$$
Hence $|\hat f|+L^{-2}|\Delta\hat f|\le C(1+|\xi|)^4e^{-c^2|\xi|^2/2}(1+D)e^{-D/2}\,[\delta^2+L^{-2}]$, and the last bracket may be replaced by a polynomial in $|\xi|$. Use (1) with $\lambda=L$, so the prefactor is $l^{3/4}$.

**Three regions.** Take $M=4\ln l$ and $\Xi^2=C\ln l$. Where $D>M$ or $|\xi|>\Xi$ the contribution is at most $l^{3/4}l^{-2}$ up to logarithms. The rest is the compact set $G=\{D\le M,|\xi|\le\Xi\}$. Let $\xi_*$ be its longest vector and $R=|\xi_*|$.

* If $R\ge l^{-1/4}$, take $u$ along $\xi_*$. By Lemma 4 every point of $G$ is within $w=\kappa/R$ of the line. So $G$ has volume at most $2\pi w^2R$, and $L^{-2}\le Cw^2$ up to logarithms. The contribution is at most
$$l^{3/4}\,w^2(w^2R)^{1/2}=l^{3/4}\kappa^3R^{-5/2}\le l^{3/4}\,l^{-3/2}\,l^{5/8}=l^{-1/8}$$
up to logarithms.
* If $R<l^{-1/4}$, take $N=q^2I$. Then $\delta^2\le l^{-1/2}$ and the volume is $O(l^{-3/4})$. The contribution is at most $l^{3/4}\,l^{-1/2}\,l^{-3/8}=l^{-1/8}$ up to logarithms.

So good records have negative mass $O(l^{-1/8}\,\mathrm{polylog}\,l)$ as $n\to\infty$.

**Conclusion.** Adding Steps 1 to 6,
$$\limsup_{n}\sup_{a,b}\|P_{ab}-Q_{ab}\|_1\le\frac{3}{2\rho c}+C_{c,\rho,\eta}\,l^{-1/8}\,\mathrm{polylog}(l)+C_{c,\rho}(\eta+1/l)^{1/4}.$$
Since $k=o(n)$, every $l$ is allowed. Send $l\to\infty$, then $\eta\to0$, then $\rho\to\infty$. This proves Theorem 1. ∎

## A fixed fraction can be enough

**Theorem 2 (PROVED).** For every $l$ there is $c_l>0$ such that, for $s\le c_ln^{1/4}$ and blocks of at most $\lceil n/l\rceil$ qubits, measured adaptively, CHSH stays above $2$ by a fixed amount as $n\to\infty$.

*Proof.* Let $N=n/l$ (rounding changes nothing), $t=2N^{-1/4}$, and let Alice answer $f(tY_x)$ or $f(tY_z)$ with $f=\operatorname{sign}\cos$, as in [SPIN](../counts/SPIN.md). Ignore her noise at first.

*Test.* On blocks $2,\dots,l$ Bob applies, for either question, a smooth two-outcome filter $g_1^2+g_0^2=1$ of $J_y/(\delta\sqrt N)$, with $g_1$ supported on $[-1,1]$. Turns by $O(t)$ move $J_y$ by $O(tN^{1/2})\ll\delta N^{1/2}$, so the filter commutes in the limit, in the trace mean square, with bounded functions of $tJ_x$ and $tJ_z$ of the Fejér type used in SPIN. The chance $p$ that all blocks pass tends to a positive number depending on $\delta,l$.

*Fail.* Bob measures $J_x$ sharply on every block and outputs $f$ of the total for *both* questions. He agrees with Alice's $x$ answer, so this part contributes $2(1-p)+o(1)$. The $z$ terms cancel exactly.

*Pass.* On blocks $2,\dots,l$ Bob measures $J_x$ with Gaussian resolution $\alpha/t$ and then $J_z$ sharply. The first step turns $J_z$ by an angle of deviation $t/2\alpha$, which moves $tJ_z$ by at most $t(t/2\alpha)\delta\sqrt N=2\delta/\alpha$ in root mean square, plus $o(1)$. So he knows both partial sums, in units of $1/t$, within $O(\sqrt l(\alpha+\delta/\alpha))$. On block 1 he uses the cubic observables of SPIN with $A=f(tJ_x+\phi)$, $B=f(tJ_z+\phi')$, where $\phi,\phi'$ are the known shifts. In the four-factor trace the shifts cancel, since only terms with $k+h=l'+q=0$ survive. So the block 1 value tends to at least $(9-e^{-2})/4>2.21$ uniformly in the shifts. Block 1 gives a uniform independent phase, so shift errors change Alice's effective answers with probability $O(\sqrt l(\alpha+\delta/\alpha))$. Choose $\delta=\alpha^2$ and $\alpha$ small. The pass part is at least $2.2p$.

*Noise.* The total is at least $2+0.2p-o(1)$. Alice's noise flips an answer with probability at most $\mathbb E|tsZ|/\pi=O(c\,l^{1/4})$. With $p$ fixed, take $c$ small. ∎

So the critical block size is linear in $n$. Which fraction is needed at a given $c$ is not settled here. Theorem 1 says it is positive for every $c>0$. Theorem 2 says it falls to zero as $c\to0$.

An equivalent form of Theorem 1: for each $c$ and $\epsilon$ there are $\delta>0$ and $n_0$ such that blocks of at most $\delta n$ qubits leave $L^1$ error at most $\epsilon$ for all $n\ge n_0$.

## Numerical checks (NUMERICAL)

All checks use the limit model of Step 4. Block $i$ has $[X_i,Z_i]=i\hbar_i$ with $\hbar_i=g_i/(2\sqrt l)$ and $g_i$ independent standard normals (the limit law of the $y$ spin of a block).

**Negative mass.** Give every block the same highly nonclassical state, Fock state 1 or 3. In the $(x,z)$ plane the transform is $\prod_iL_m(|\hbar_i|\xi^2/2)e^{-|\hbar_i|\xi^2/4}\,e^{-c^2\xi^2/2}$. Gauss–Legendre Hankel inversion keeps the total mass to $10^{-14}$. Mean over 20 draws of the $g_i$, $c=0.05$:

| blocks $l$ | 1 | 2 | 3 | 4 | 6 and more |
|---|---|---|---|---|---|
| Fock 1 | 0.188 | 0.024 | 0.008 | below $10^{-13}$ | below $10^{-13}$ |
| Fock 3 | 0.384 | 0.046 | 0.004 | below $10^{-13}$ | below $10^{-13}$ |

At $c=0.01$ the pattern is the same: 0.21, 0.009, 0.0003 for Fock 1 and $l=1,2,3$. These states are symmetric. They do not probe the sharp-line case, which the proof must handle.

**CHSH search.** Alice's functions are those of Theorem 2, with angle $2n^{-1/4}$ and $c=0.05$. Bob uses optimised product states on blocks $2,\dots,l$ through their whole translation orbit, then the best two-outcome observable on block 1. The block states are found by a see-saw from four starts, in finite clock-and-shift models. This is a family of legal strategies, not the best possible. Dimension 64, 60 draws:

| blocks $l$ | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|
| CHSH reached | 2.35(2) | 2.06(2) | 1.937(9) | 1.909(6) | 1.905(4) | 1.907(5) |

Bob gets 1.898 by simply measuring $J_x$ for both questions. The excess over that falls from 0.45 to below 0.01. The small remainder at $l\ge4$ is partly the rounding of phases to multiples of $2\pi/64$: with dimension 40 it is larger, 0.02 to 0.04. So two halves appear to suffice at $c=0.05$, by less than three standard errors. Three or more blocks gave no violation *with this test and this search*. That is weak evidence about the true critical fraction.

## Weakest points

* The proof has had no independent referee. The steps to attack first are the $L^1$ convergence in Step 4 and the treatment of bad records.
* The rate is poor and non-uniform. The proof gives no useful number of blocks for a given $c$.
* The local model approximates in total variation. We do not claim that the relative-entropy evidence $K$ of [SPIN](../counts/SPIN.md) also tends to zero.
* "Bob's partition is fixed for each question" is used so that the localised average stays the same for all questions. A partition chosen from earlier outcomes is not covered.
* Losing this violation means that this one coarse detector plus separate blocks can be imitated. It does not mean the state or Bob's qubits became classical.

No literature search was made for this note. No paper is cited as a source for any step. The tools used without proof are standard: Bochner's theorem, the entrywise product theorem for positive matrices, Duhamel's formula and Plancherel's theorem.

## What remains open

* What is the critical fraction $k/n$ as a function of $c$, and is it one half or less at $c=0.05$?
* Does the evidence $K$ vanish as well when $k=o(n)$?
* If the noise is $s=n^{\alpha}$ with $0<\alpha<1/4$, how large must blocks be? The proof uses that block phases $\sqrt k/s^2$ are small, which can fail there.
* Bob's blocks may overlap in a shallow circuit. Does a circuit whose light cones have size $o(n)$ also fail?
