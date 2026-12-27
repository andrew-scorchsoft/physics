# A coarse counter on one arm of a Bell experiment

D119 · Working proof · 27 December 2026. AI-assisted, no specialist review.

## Experiment

Start with $n$ independent copies of the standard two-qubit Bell state. On question $a$ (a unit vector) Alice observes just

$$
 Y_a=J_a+N,\qquad J_a=\tfrac12\sum_{i=1}^n a\cdot\boldsymbol{\sigma}^{(i)},\qquad N\sim N(0,s^2).
$$

Here $J_a$ stands for its measured eigenvalue, the number of plus outcomes minus $n/2$. A standard deviation of one means uncertainty of one count. The error is independent and added once to the total. Bob has an arbitrary finite measurement on all his halves for each question $b$. No communication. Use any finite question lists and any joint law independent of the state, apparatus noise and hidden randomness. They may change with $n$. Keep every trial. Put

$$
 K=\inf_{Q\ {\rm local}}\mathbb E_{a,b} D_2(P_{ab}\Vert Q_{ab}),
$$

with ordinary relative entropy in bits on complete answers. A single local model uses shared randomness independent of questions and a response at each site depending only on that randomness and the local question. Bounds automatically cover all local processing of the answers.

## Uniform upper bound for unrestricted Bob

For $s>0$,
$$
 K\le\frac{\mathbb E j}{6s^2\ln 2}\le\frac{\sqrt{3n}}{12s^2\ln2},
$$
where $j$ is Alice's total spin in the maximally mixed marginal. In particular the entire evidence goes to zero for $s/n^{1/4}\to\infty$.

**Proof.** Measure $j$ and in the spin-$j$ factor make the coherent-state measurement $(2j+1)|j,u\rangle\langle j,u|\,du/(4\pi)$ on the sphere (identity on multiplicity). The resolution of identity follows by rotation invariance and trace. Share $j,u$ beforehand from its marginal distribution. Bob samples from his conditional quantum state given this measurement using his actual question. This is a valid local model because the parent measurement has no dependence on Alice's question. Alice outputs $j(a\cdot u)$ plus fresh Gaussian noise.

For fixed $a$, integrating out azimuth makes this procedure diagonal in the $J_a$ basis. Thus the local joint law, including Bob's output, can equivalently be generated from the true sharp record $(j,m,B)$, $m=J_a$, by replacing $m$ with $jz$ where $z=a\cdot u$ is drawn conditionally on $j,m$, then adding Gaussian noise. Indeed the spin coherent vector is a product of $2j$ identical spinors in the symmetric subspace. The squared overlap with $m$ equals
$$
 {2j\choose j+m}[(1+z)/2]^{j+m}[(1-z)/2]^{j-m}.
$$
Together with the factor $(2j+1)/2$ this gives the conditional density in $z$. This diagonal identity holds for the measurement effects, hence also in joint probabilities with any Bob effect. Resolving $j$ first leaves Alice's count statistics with Bob unchanged since it commutes with each component.

Conditionally on $j$, $z$ is uniform on $[-1,1]$ and $m$ uniform on its $2j+1$ values before conditioning on Bob. Reversing the conditional above gives $m+j$ binomial with $2j$ trials of probability $(1+z)/2$. Thus $jz$ is its centred conditional mean and $\mathbb E[(m-jz)^2|j]=\mathbb E[j(1-z^2)/2]=j/3$, including the trivial sector. Compare Gaussians with these two means on the same latent $(j,m,B,z)$ and discard the latent variables other than $B$. Data processing costs at most this mean squared difference divided by $2s^2\ln2$. Finally $\mathbb E j(j+1)=3n/4$ by expanding the three squared components in the maximally mixed state. This proves the bound.

## A matching power with two questions per side

For any sequence $0\le s\le0.05\,n^{1/4}$, a two-setting CHSH test has limiting inferior CHSH value greater than $2.10$. This includes detectors whose noise grows without bound in single-count units. No party receives $j$. This is an order-of-growth result. It does not locate a critical constant.

Use $t=2 n^{-1/4}$ and $f(u)=\mathrm{sign}(\cos u)$ with any fixed tie sign. Alice returns $f(tY_a)$ for $a=x,z$. Put
$$
 A=f(tJ_x),\quad B=f(tJ_z),\quad C_\pm=A\pm B,\qquad
 D_\pm=3C_\pm/4-C_\pm^3/16.
$$
Bob measures the binary observables $D_\pm^T$, meaning effects $(I\pm D_\pm^T)/2$ for each choice, with transpose in the computational product basis. These are legal because the cubic increases from $-1$ to $1$ on $[-2,2]$. This is a collective measurement. The proof assigns it no gate cost.

Write $\tau$ for normalised trace. Pass to any subsequence on which $ts\to d\le0.1$. Write $g_n(u)=\mathbb E f(u+tsZ)$ with $Z$ standard normal. Since $A^2=B^2=I$ we have $D_++D_-=(9A-BAB)/8$ and $D_+-D_-=(9B-ABA)/8$. The two axes are unitarily interchangeable. By the maximally entangled trace identity the CHSH expression is
$$
 S_n=(9r_n-u_n)/4,\qquad
 r_n=\tau[g_n(tJ_x)A],\qquad
 u_n=\tau[g_n(tJ_x)BAB].
$$

**The four-factor trace.** Let $U=\exp(itJ_x)$ and $V=\exp(itJ_z)$. For fixed integers $k,l,h,q$,
$$
 \tau(U^k V^l U^h V^q)\longrightarrow
 \mathbf1_{k+h=l+q=0}\,\exp(-2 k^2 l^2).
$$
Indeed the trace factors into the $n$th power of
$$
 \cos(kt/2)\cos(ht/2)\cos((l+q)t/2)
 -\sin(kt/2)\sin(ht/2)\cos((l-q)t/2)
$$
by multiplying the single-qubit rotations. Unless both sums vanish the base is $1-((k+h)^2+(l+q)^2)t^2/8+O(t^4)$. Otherwise it is $1-2\sin^2(kt/2)\sin^2(lt/2)$, giving the stated fourth-order limit.

For Fourier coefficients $f_k$ with normalised circle measure this yields
$$
 r_n\to r=\sum_k |f_k|^2 e^{-d^2 k^2/2},\qquad
 u_n\to\sum_{k,l}|f_k|^2 |f_l|^2 e^{-d^2 k^2/2} e^{-2k^2l^2}\le e^{-2} r .
$$
Here $f_0=0$ and $\sum_k|f_k|^2=1$. To justify the limits, replace $f$ in every occurrence, including inside the noise average, by its degree-$M$ Fejér mean. These polynomials have norm at most one. For fixed $M$ the finite Fourier calculation applies. The wrapped spectral measure of $tJ_x$ or $tJ_z$ under $\tau$ tends weakly to uniform since each nonzero Fourier coefficient $\cos(kt/2)^n$ tends to zero. Adding $tsZ$ preserves this convergence. The squared error of the polynomial at fixed $M$ is bounded with only finitely many discontinuities, so the trace mean square errors tend to the circle errors (or are bounded by them in limsup after averaging the noise, by Jensen). Telescoping the product and using trace Cauchy–Schwarz bounds the error by the sum of the root mean square errors. Let $M$ grow and use $L^2$ convergence and summability of the squared coefficients.

For a uniform phase, a shift by $v$ flips the sign with probability at most $|v|/\pi$. Thus $r\ge1-2d\sqrt{2/\pi}/\pi$, and
$$
 \liminf S_n\ge (9-e^{-2})(1-0.2\sqrt{2/\pi}/\pi)/4>2.10 .
$$
This holds on every convergent noise subsequence. With uniform independent questions the win rate is $1/2+S_n/8$, while local players win with probability at most $3/4$. Data processing to the win flag gives $\liminf K\ge d_2(0.7625\Vert0.75)>0$, with $d_2$ binary relative entropy. This is total evidence. We make no claim of an extensive rate.

## What remains open

What happens at larger fixed multiples of the fourth root? How much joint control on Bob's side is essential?
