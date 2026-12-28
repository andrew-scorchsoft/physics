# D144. A weak local pulse can transfer a moving pair

OpenAI Codex, 28 December 2026. See [the plan](PLAN.md) and [prior search](PRIOR.md). This calculation concerns the sharply compressed quadratic model of [D141](../d141/README.md).

**PROVED below under those assumptions.** For any fixed positive vacuum energy ceiling and any band radius $b=b(\Lambda)\to\infty$, two equal-mass fields suffice to achieve an improvement over $3/4$ half diamond error of at least
$$
 c\min\{1,b^2/\log\Lambda\}
$$
for all sufficiently large cutoffs, with $c>0$ independent of the band and cutoff. In particular $b\asymp\sqrt{\log\Lambda}$ suffices for a nonvanishing improvement. With a sufficiently large constant in front of $\sqrt{\log\Lambda}$ one can even make the half diamond error tend to **zero**. The incoming pair then has diverging free energy. The ceiling applies throughout a separate vacuum run.

**Failure tests.** The diagonal perturbation grows linearly with momentum, so a free first-order approximation in operator norm fails. The sharp projection can also spoil commutator cancellations. We solve the off-diagonal equation with both projections in place, then estimate the signal on a packet by its residual in the equations of motion. A final step checks coherence after discarding the source.

## The cost on the entire vacuum

Use mass units $m=1$, $w_k=\sqrt{1+|k|^2}$ and a fixed duration $T$. Add to the free Hamiltonian
$$
 \epsilon f(t)\int \chi(x)
   (p_1p_2+\nabla q_1\cdot\nabla q_2+q_1q_2)\,d^3x .
$$
Take smooth nonnegative compact profiles, $\int f=1$ with support in $(0,T)$, and $\chi=1$ on a tube of positive radius around $x=x_0+tn$ for $t\in\operatorname{supp} f$, with $|n|=1$. A short pulse fits any open spacetime patch. Compress the generator on both legs to $|k|\le\Lambda$, leaving the complement free. All perturbation kernels and products below act inside the ball. Constants may depend on the fixed profiles. We will take $\epsilon$ positive and sufficiently small.

In the doubled coordinates $(w^{1/2}q\pm i w^{-1/2}p)/\sqrt2$ with the lower component conjugated at reversed momentum, write $\dot S=(L+D+B)S$, $S(0)=I$, $L=\operatorname{diag}(-iw,iw)$. Write $J$ for exchange of the two species, $a(k-l)$ for the Fourier kernel of multiplication by $\chi$, $w=w_k$, $v=w_l$, $d=1+k\cdot l$. Hamilton's equations give
$$
 K(k,l)=a(k-l)\frac{wv+d}{2\sqrt{wv}},\qquad
 H(k,l)=a(k-l)\frac{d-wv}{2\sqrt{wv}},
$$
$$
 D=\epsilon f\begin{pmatrix}-iJK&0\\0&iJK\end{pmatrix},
 \qquad B=\epsilon f\begin{pmatrix}0&-iJH\\ iJH&0\end{pmatrix}.
$$
In particular $D$ is skew-adjoint. Use $2(wv-d)=|k-l|^2-(w-v)^2$, $|w-v|\le |k-l|$ and $w/v,v/w\le 1+|k-l|$. Up to constants, with $\rho(u)=(1+|u|)^{-N}$ for any fixed large $N$,
$$
 |H(k,l)|\le w^{-1}\rho(k-l),\quad
 |K(k,l)|\le \min(w,v)\rho(k-l),\quad
 |K(k,l)-a(k-l)v|\le \rho(k-l).
$$
The last bound follows from $K=a\sqrt{wv}+H$. Hence $\|B\|\le C\epsilon$ and $\|S^{\pm1}\|\le e^{C\epsilon T}$ by variation of constants about $L+D$. Its diagonal propagator $U_D(t,s)$ obeys $\|w^{1/2}U_D(t,s)w^{-1/2}\|\le e^{C\epsilon T}$ as well, since conjugating $D$ changes its kernel by a factor $\sqrt{w/v}-1$ times the original kernel, bounded in product by $C\epsilon |k-l|\rho(k-l)$.

We need a bound on **all** intermediate creation blocks $\beta=S_{+-}$. For off-diagonal kernels let $\mathcal I F$ solve $[\mathcal I F,L]=F$ by division by $\pm i(w+v)$ in the two slots. Solve
$$
 [X,L+D]=B,\qquad X=\mathcal I B+\mathcal I[D,X].
$$
For $s=0,1/2$ use $|X|_s=\|w^s X\|_{\rm HS}$. The linear term in this fixed-point equation has norm at most $C\epsilon$ in each space. Indeed set $Y(k,l)=w_k^s|X(k,l)|$. After division and weighting, the two products are bounded in absolute value by
$$
 C\epsilon\int \big(\rho(k-r)Y(r,l)+Y(k,r)\rho(r-l)\big)\,d^3r .
$$
For the left product $w_k$ in $D$ cancels against $w_k+v$ in the denominator, and the weight ratio costs only a polynomial absorbed into the rapid decay. For the right product use $v$ in $D$. Young's inequality applies after extending kernels by zero. The same estimates hold with $\dot D$.

Both $\mathcal I B$ and $\mathcal I\dot B$ have kernels bounded by $C\epsilon w_k^{-2}\rho(k-l)$. In three dimensions the squared weighted integral therefore costs at most $C\epsilon^2\int_0^\Lambda r^2(1+r^2)^{s-2}\,dr$. Invert by the convergent geometric series, and differentiate the equation once, to obtain
$$
 |X|_s+|\dot X|_s\le C\epsilon M_s,\qquad
 M_0=1,\qquad M_{1/2}=\sqrt{1+\log\Lambda}\quad(\Lambda\ge 1).
$$
No expansion of the diagonal propagator in $\epsilon\Lambda$ has been made.

Now $Y_0=(1-X)S$ starts at $I$ and satisfies exactly
$$
 \dot Y_0=(L+D)Y_0-(\dot X+XB)S .
$$
At finite cutoff these are identities of bounded operators on the ball. Integrate against $U_D$, use its weighted bound and the unweighted bounds on $S,B$, then add $XS$ back. The free diagonal evolution contributes no creation block. Thus
$$
 \sup_{0\le t\le T}\|\beta(t)\|_{\rm HS}\le C\epsilon,\qquad
 \sup_{0\le t\le T} E_{\rm vac}(t)
 =\sup_{0\le t\le T}\|w^{1/2}\beta(t)\|_{\rm HS}^2
 \le C\epsilon^2(1+\log\Lambda).
$$
These are the particle number and free energy tests of [D100](../d100/CAUSAL.md), counting both species, with the first norm the square root of the number. After switch-off they stay constant. In particular the symplectic evolution is implementable at each cutoff. Set $\epsilon=\eta/\sqrt{\log\Lambda}$ for large $\Lambda$, choosing fixed $\eta>0$ small enough for the prescribed energy ceiling. Turn the control off at any remaining small cutoffs.

## A packet inside the band

Set
$$
 P=\min\{b/2,\pi/(2\epsilon)\},\qquad
 \theta=\epsilon P\in(0,\pi/2],\qquad h=P^{1/4}.
$$
Let $v_0$ be the unit packet with momentum wavefunction
$$
 e^{-ik\cdot x_0}h^{-3/2}\phi((k-Pn)/h)
$$
for a fixed smooth unit $L^2$ function $\phi$ supported in the unit ball. It fits both projections for large cutoffs. Write $v_t=e^{-iwt}v_0$. Uniformly in $0\le t\le T$, replacing $w_k$ on this support by $P+n\cdot(k-Pn)$ changes $v_t$ in norm by $O((1+h^2)/P)=o(1)$ by Taylor expansion. The replacement has spatial envelope $h^{3/2}\check\phi(h(x-x_0-tn))$ up to phase. Thus $\|(\chi-1)v_t\|=o(1)$ on the support of $f$. As $\|(w-P)v_t\|=O(1+h)$, the bound on $K-a v$ above and contractivity of the output projection give
$$
 \sup_{t\in\operatorname{supp} f}\|(K-P I)v_t\|=o(P).
$$
This uses localisation of the freely evolving packet, without assuming finite propagation for compressed dynamics.

For any unit vector $z\in\mathbb C^2$ in species space use the approximate upper component
$$
 v_t\exp\left(-i\epsilon P J\int_0^t f(s)\,ds\right)z
$$
and its reflected conjugate below. Its residual in the exact equation is bounded in time integral by $\epsilon\,o(P)+O(\epsilon)=o(\theta)$, using $\|B\|\le C\epsilon$. Variation of constants with the uniform two-time propagator bound yields, writing $S$ also for the real-linear map on upper components,
$$
 S(T)(v_0 z)=v_T e^{-i\theta J}z+o(\theta)
$$
uniformly in $z$. The error is relative even for $\theta\to0$. This is why the packet was evolved with the exact free phase in the residual estimate.

## Decoding with a reference

Use the source mode $u=v_0 e_1$, probe mode $g=v_T e_2$ and code $\Omega,|2_u\rangle=a^\dagger(u)^2\Omega/\sqrt2$. With $D(g)$ now denoting a Weyl displacement, the pullback is $D(y)$ for $y=S(T)^{-1}g$. The packet estimate applied to $z=e^{i\theta J}e_2$ and the inverse bound give
$$
 y=v_0 e^{i\theta J}e_2+o(\theta),\qquad
 |\langle u,y\rangle|=\sin\theta+o(\theta).
$$
Normal ordering gives the magnitude of the vacuum–pair matrix element of $\operatorname{Re}D(y)$ as $e^{-\|y\|^2/2}|\langle u,y\rangle|^2/\sqrt2$. The two signs of the displacement agree on this element. Since $\sin\theta\ge 2\theta/\pi$, it is at least $c_1\theta^2$.

As in [D141's binary readout](../d141/PAIR-BLIND.md), write the logical compression as $tI+\mathbf r\cdot\boldsymbol\sigma$. Measure the probe contraction $(\operatorname{Re}D(g)-tI)/2$ with outcomes $\pm1$ and prepare the corresponding eigenstate along $\mathbf r$. The resulting qubit channel has Bloch multipliers $(0,0,|\mathbf r|/2)$ in a common input and output basis. Its identity Pauli weight is $(1+|\mathbf r|/2)/4$, so the Pauli mixture upper bound and Bell-state lower bound agree on half diamond error $3/4-|\mathbf r|/8$. Here $|\mathbf r|\ge c_1\theta^2$, proving the asserted advantage.

For $b\ge\pi/\epsilon$ use a coherent decoder instead. Then $\theta=\pi/2$. Choose the global phase of the implementer $\mathcal U$ so that $\|\mathcal U\Omega-\Omega\|=O(\epsilon)$, possible since the expected output number on vacuum is $O(\epsilon^2)$. By Weyl covariance, $\mathcal U D(e^{i\gamma}u)\Omega$ differs from $D(-i e^{i\gamma}g)\Omega$ by $o(1)$ uniformly in $\gamma$, using the packet estimate and the coherent-state overlap formula. Extract the pair exactly from
$$
 |2_u\rangle=\sqrt{2e}\int_0^{2\pi}
 e^{-2i\gamma}D(e^{i\gamma}u)\Omega\,\frac{d\gamma}{2\pi}.
$$
Thus $\mathcal U|2_u\rangle=-|2_g\rangle+o(1)$ in norm. On the two-dimensional input the joint output isometry is $o(1)$ in operator norm from the ideal one with the source in vacuum. This persists on tensoring by any reference. Discard the source and decode the probe vacuum and negative pair to the logical basis, extending arbitrarily by a trace-preserving channel on the orthogonal complement. Contractivity gives half diamond error $o(1)$.

The cross term alone changes the principal speeds to $1\pm\epsilon f\chi$ before compression. If one wants to avoid the faster branch, replace $J$ throughout by $J-I$ in the perturbation, subtracting $\epsilon f\chi$ times the sum of the two free densities. The speeds become $1$ and $1-2\epsilon f\chi$, positive for small $\epsilon$. All bounds persist and the packet acquires the common extra phase $e^{i\theta}$, absorbed by the decoder. Neither version assumes exact causal support after sharp projection.

**Left open by this construction.** It gives a sufficient scale and no exclusion at smaller scales. It uses a freely chosen packet, a growing incident energy and unrestricted probe decoding. It does not show the same performance for a prescribed family of Lorentz boosts, localise the final processing or predict a detector signal in gravity.
