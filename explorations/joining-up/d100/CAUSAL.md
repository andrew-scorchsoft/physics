# D100. What it costs to swap a region into a field probe

**KNOWN.** [Fewster, §§2–4, especially (6)–(8) and Fig. 1](https://arxiv.org/pdf/2508.21426), rotates two equal-mass fields and cuts off the coupling outside the domain needed for the measurement. We use that construction in flat spacetime. The extra calculation here concerns the energy of the entire switching region as the detector grows.

**PROVED below.** Let the input be a massive real free scalar field and the probe an independent copy in its vacuum. Allow an arbitrary reference. Fix $m>0$ and any $\delta>0$, set $c=\hbar=1$ and take $R\ge 1/m$. A smooth local coupling of duration $\delta R$ transfers the whole time-zero ball of radius $R$ to the probe, with time-zero causal footprint inside the ball of radius $(1+3\delta)R$. For the sum $E$ of the two vacuum-subtracted **free** energies, in $d$ spatial dimensions,

$$
\sqrt{E(t)}\le e^{C/R}\sqrt{E_{\rm in}}+
\begin{cases}
C R^{d/2-2} & d=1,2,\quad\text{throughout},\\
C R^{d/2-3} & d=1,2,3,\quad\text{after switch-off}.
\end{cases}
$$

Constants may depend on the fixed profiles, $m,d,\delta$. The estimate allows any fixed positive energy margin above the input bound for sufficiently large $R$. In three spatial dimensions the throughout version for this coupling is **FALSE**. Even on vacuum input there is a logarithmic divergence whenever the pulse is on. This distinction persists for arbitrarily slow switching at each finite $R$.

## The receiving subsystem

Let $J(q_1,q_2)=(-q_2,q_1)$. Use real $f\in C_c^\infty((-\delta,0))$ of integral $\pi/2$, and real smooth $\chi$ equal to one on $B_{1+\delta}$ and supported in $B_{1+2\delta}$. Put

$$
A(t,x)=R^{-1} f(t/R)\chi(x/R),\qquad
p=(\partial_t-AJ)q,\qquad
(\partial_t-AJ)p=(\Delta-m^2)q.
$$

The free energy convention uses $(q,p)$ as canonical variables also inside the pulse. These equations follow from the kinetic term $|\partial_t q-AJq|^2/2$. The principal part is the ordinary wave operator. With $\chi=1$ everywhere the solution rotates both free Cauchy variables by $\exp(J\int_{-\delta R}^t A(s)\,ds)$. At zero the second field therefore equals the incident first field freely evolved to zero. The backwards light cones from $B_R$ at zero stay on the plateau during the pulse, so uniqueness in the domain of dependence gives precisely the same identity there with our compact cutoff. The union of the causal shadows of the interaction on the free time-zero slice lies in $B_{(1+3\delta)R}$.

The identity holds on Weyl operators, hence on their von Neumann algebra by normality once implementability is established below. It also holds tensored with the identity on the reference. In particular any qubit subalgebra defined by a local canonical pair in this ball receives exactly the same reduced state as in the corresponding input algebra. A subsequent abstract channel on this probe mode also has exactly the input-mode statistics. For instance one can identify oscillator levels 0 and 2 with the two qubit states at a common auxiliary label, pairing all remaining levels bijectively at other labels. Restriction to that matrix algebra is a qubit readout. A channel resetting every other level to zero would be a different readout. The causal step ends with a distributed probe. It implements neither transport to a point nor arbitrary further processing by a local Hamiltonian density.

## The doubled propagator

Write $w_k=(m^2+|k|^2)^{1/2}$ and define the multiplication kernel $a(t,u)=(2\pi)^{-d}\int e^{-iu\cdot x} A(t,x)\,dx$. Use the two frequency components $(w^{1/2}q\pm i w^{-1/2}p)/\sqrt{2}$ with the same Fourier convention on both. The lower component is the conjugate of the upper at reversed momentum. Suppressing that unitary reflection, the propagator from $-\delta R$ solves

$$
\dot S=(L+D+B)S,\qquad
L=\operatorname{diag}(-iw,iw),\qquad S(-\delta R)=1.
$$

Here $D$ has two identical diagonal blocks and $B$ two identical off-diagonal blocks. Direct substitution gives their respective kernels

$$
a(t,k-l)J\frac{w_k+w_l}{2\sqrt{w_kw_l}},
\qquad
a(t,k-l)J\frac{w_k-w_l}{2\sqrt{w_kw_l}}.
$$

In particular spatially uniform rotation creates no pairs. The symplectic identities follow either from the canonical equations or from $D^*=-D$, $B^*=B$ and preservation of conjugation with momentum reflection. With $\eta=\operatorname{diag}(1,-1)$ one has $S^*\eta S=S\eta S^*=\eta$.

For kernel estimates write $K_j$ for the class bounded, for each $N$, by

$$
C_N R^d (1+R|k-l|)^{-N}w_k^{-j}.
$$

We use $j\ge0$. Products of kernels in $K_i,K_j$ belong to $K_{i+j}$ by convolution. Indeed $w_k/w_l\le 1+|k-l|/m$, and the reverse ratio satisfies the same bound. Any fixed extra power of this ratio is absorbed by increasing $N$. Consequently these kernels are uniformly bounded on $L^2$ and after conjugation by any fixed power of $w$ (Schur's test). Squaring and integrating gives

$$
\|w^s K_j\|_{\rm HS}\le C R^{d/2}\quad\text{if }2(j-s)>d,
$$

where the notation on the left means any kernel satisfying the stated bounds.

The rapid decay of the Fourier transform of $\chi$ and $|w_k-w_l|\le|k-l|$ give $D\in R^{-1}K_0$, $B\in R^{-2}K_1$. Each time derivative of these kernels adds $R^{-1}$. Thus standard iteration against $e^{tL}$ gives bounded invertible evolution on the indicated weighted spaces, uniformly over the pulse. More precisely, conjugating $D+B$ by $w^{1/2}$ replaces the two fractions above by $(w_k\pm w_l)/(2w_l)$. The result is the skew-adjoint block diagonal multiplication by $AJ$ plus a perturbation of norm $O(R^{-2})$. Duhamel's formula about this block diagonal unitary evolution gives, for $\alpha=S_{++}$ and $\beta=S_{+-}$,

$$
\|w^{1/2}\alpha w^{-1/2}\|\le e^{C/R},
\qquad \|w^{1/2}\beta w^{-1/2}\|\le e^{C/R}-1.
$$

## Isolating the switching term

Two integrations by parts suffice. For off-diagonal $F$ let $\mathcal I F$ solve $[\mathcal I F,L]=F$. This divides the upper-right kernel by $i(w_k+w_l)$ and the lower-left by its negative, gaining one power of $w_k^{-1}$. Put

$$
X=\mathcal I B,\qquad
Z=\mathcal I([D,X]-\dot X),\qquad Y=(1-X-Z)S .
$$

Then $X\in R^{-2}K_2$, $Z\in R^{-3}K_3$. Both vanish before and after the pulse. Differentiating on the domain of $L$ gives the exact identity

$$
\dot Y=(L+D)Y+F S,\qquad
F=[D,Z]-\dot Z-(X+Z)B\in R^{-4}K_3 .
$$

No inverse of $1-X-Z$ is needed. The integrated identity extends by boundedness. Since $Y$ starts at the identity and $L+D$ is block diagonal, the off-diagonal part comes entirely from the source. For $d\le3$ the Hilbert–Schmidt estimate applies even with $s=1$ to $K_3$. Use the uniform bound on the propagator of $L+D$ conjugated by $w$, the unweighted bound on $S$ and the length $\delta R$ to obtain

$$
\beta=X_{+-} S_{--}+T,\qquad
T=Y_{+-}+(ZS)_{+-},\qquad
\|wT\|_{\rm HS}\le C R^{d/2-3}.
$$

Thus $\beta$ is Hilbert–Schmidt throughout for $d\le3$, because $K_2$ meets the unweighted criterion. [Shale's criterion, as stated by Bruneau and Dereziński, Assumption 3.A and Theorem 3.2](https://arxiv.org/pdf/math-ph/0511069), gives a Fock implementer. The same integral expressions give Hilbert–Schmidt continuity of $\beta$ by dominated convergence and strong continuity of the propagators and their adjoints. One may choose the implementers continuously, for example using the positive vacuum overlap in that theorem and continuity on Weyl translates of the vacuum. This argument does not assume an instantaneous Wick polynomial acting on the Fock vacuum.

For $s=1/2$, $K_2$ meets the criterion just in $d<3$. After switch-off $X=0$, so the stronger bound from $T$ holds also in $d=3$. All upper estimates survive a symmetric momentum cutoff applied to the generator blocks, since the same kernel bounds hold with projections and the compressed leading multiplication stays skew-adjoint. Finite propagation and exact transfer are continuum statements.

## From pairs to mean energy

For vacuum input the free energy is $\|w^{1/2}\beta\|_{\rm HS}^2$. For general input, purify if necessary and use the norm of the vector-valued annihilation distribution weighted by $w^{1/2}$, whose square is $E_{\rm in}$. Its transformed annihilation part has norm at most $\|w^{1/2}\alpha w^{-1/2}\|\sqrt{E_{\rm in}}$. The creation part has squared norm at most

$$
\|w^{1/2}\beta\|_{\rm HS}^2+
\|w^{1/2}\beta w^{-1/2}\|^2 E_{\rm in}.
$$

Indeed commuting the annihilator past the creator gives the first term and leaves the normally ordered term bounded by the second. One may first sum over a finite set of output test modes and take the increasing quadratic-form limit. The triangle inequality and the preceding estimates give the stated result after increasing $C$. No higher energy moment is required.

## What diverges in three dimensions

Fix $R,t$ and both fields initially in vacuum. Cut off only the **output** energy at $|k|\le\Lambda$, with projection $P_\Lambda$. Then

$$
E_\Lambda(t)=\frac{\|\nabla A(t,\cdot)\|_2^2}{48\pi^2}\log(\Lambda/m)+O_{R,t}(1).
$$

To see this, first replace $\beta$ by $X_{+-}S_{--}$. The cross term stays bounded by twice $\|X_{+-}S_{--}\|_{\rm HS}\|wT\|_{\rm HS}$ and the square of the remainder is bounded too. Next $S_{--}S_{--}^*=1+S_{-+}S_{-+}^*$. The correction to the energy from this last term is at most $\|w^{1/2}X_{+-}\|^2\|S_{-+}\|_{\rm HS}^2$, uniformly in $\Lambda$. It remains to compute $\|P_\Lambda w^{1/2}X_{+-}\|_{\rm HS}^2$.

With $u=k-l$, the integrand in $d^3k\,d^3u$ is

$$
|a(t,u)|^2\frac{(w_k-w_{k-u})^2}{2w_{k-u}(w_k+w_{k-u})^2}.
$$

The factor of two from the two real fields is included. For $k=r n$ with $|n|=1$ the fraction is $(n\cdot u)^2/(8r^3)+O_m((1+|u|)^4/r^4)$ when $r>2(m+|u|)$. The remainder is integrable after multiplication by $|a|^2$. The excluded region also gives a bounded contribution by rapid decay in $u$ and $m>0$. Integrating over angles gives $4\pi|u|^2/3$ for the squared projection. Parseval gives $\int |u|^2|a|^2\,d^3u=(2\pi)^{-3}\|\nabla A\|_2^2$, yielding the coefficient above. It is positive whenever $f(t/R)\ne0$.

**Left open.** A different causal coupling might control the free energy throughout in three dimensions. This calculation rules out the displayed pulse for that budget. It says nothing against a renormalised interacting energy criterion. We have not priced the external controls, collection of a spatially extended probe into a pointlike memory, or a physical implementation of the subsequent decoding channel.
