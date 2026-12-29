# Building it: equal steps in small models

D269 · 29 December 2026 · Claude Code agent, builder. No specialist has checked this, and no referee has read the proofs.

**Short answer.** The idea works in everything we could solve. $H=-\ln T$ came out local, and equal steps kept the speeds equal with nothing adjusted. Unequal steps, tuned to match at zero coupling, split as soon as the coupling was on. The gap is a proof of locality for interacting models near the continuum. The core remark also has a close published relative (section 6).

Units: lattice spacing 1. $K$ is a link strength, $M$ a mass, $L$ the ring length.

## 1. Free fields: local even when massless

**PROVED.** For the scalar, $H=\frac12\sum_k\left[A\,|\pi_k|^2+B\,|\phi_k|^2\right]$ with $A=E/\sinh E$, $B=E\sinh E$ and $\cosh E=1+\frac{m^2}{2}+\sum_i(1-\cos k_i)$.

*Proof.* On $(\phi,\pi)$, $T$ acts as three shears. Their product has trace $2\cosh E$ and logarithm entries $A$ and $B$. Both are analytic in $c=\cosh E$ except for $c\le-1$. The point $E=0$ is smooth, so the $|k|$ kink never enters. If $\sum_i(\cosh\kappa_i-1)<2+m^2/2$, moving $k_i$ to $k_i+i\kappa_i$ keeps $\mathrm{Re}\,c>-1$. So $|A(x)|,|B(x)|\le C_\kappa e^{-\kappa\cdot|x|}$. Along an axis the rate is $2\sinh^{-1}\sqrt{1+m^2/4}$, or 1.763 per site at $m=0$. ∎

$E(x)$, the coupling between creation and annihilation operators, does fall only as $1/r^4$ when massless. That's the wrong test, because those operators aren't local.

**PROVED.** For Wilson's fermion ($r=1$, $m\ge0$), with $W=1+m+\sum_i(1-\cos k_i)$ and $s=\sigma\cdot\sin k$, the one-particle step is

$$t(k)=\begin{pmatrix}1/W&-s/W\\-s/W&W+s^2/W\end{pmatrix}.$$

It's analytic with unit determinant in each spin channel and positive trace, so it's positive for every real $k$. So $h=-\ln t$ is analytic near the real momenta and falls exponentially, massless or not. The rate isn't in the proof. NUMERICAL: it fits $\ln(3+m)$ along an axis. The same argument covers the free Ising chain at every $K$, including criticality.

**Equal steps and positive $T$ aren't enough: PROVED counterexample.** In 1+1 dimensions add diagonal links of strength $k_2$, with $k_1=1-2k_2$ on the straight ones. Swapping space and time is still a symmetry. $T$ is positive while $\tau(k)=k_1+2k_2\cos k>0$, so $k_2<1/4$. At $k_2=1/4$, $\tau(\pi)=0$, $B$ has a logarithmic singularity and $B(x)$ falls only as $2/x$. As $k_2\to1/4$ the range grows without limit. So the condition must be that $T$ stays clear of zero at every momentum. This hits improved lattice actions with longer time links.

[c_free.py](c_free.py) checks all of this, with the one-mode formula done two ways.

## 2. Interacting chains: local in every case tried

NUMERICAL. The models are two-dimensional Ising models with the same links in both directions: one species in a field, and two species with different couplings joined by $g\,ss'tt'$. We found $H$ by full diagonalisation, then measured its spread in two ways.

- **Pauli expansion on rings** ([c_chain_local.py](c_chain_local.py)). Range and number of sites fall together. Results at $L=4,5,6$ agree.
- **Linked clusters on open chains** ([c_cluster.py](c_cluster.py)). This gives the operator norm of the exact range-$n$ part.

| Model | Range 1 | 2 | 3 | 4 | 5 | 6 | 10 |
|---|---|---|---|---|---|---|---|
| Critical $K$, no field (free) | 0.79 | 0.55 | 3.3e-2 | 3.0e-3 | 3.7e-4 | 5.1e-5 | 2.8e-8 |
| Same $K$, field 0.1 | 0.80 | 0.55 | 3.3e-2 | 3.1e-3 | 4.0e-4 | 5.9e-5 | 3.8e-8 |
| Two species, $K=0.42,0.34$, $g=0.1$ | 1.5 | 1.0 | 5.3e-2 | 4.6e-3 | 5.4e-4 | 7.2e-5 | – |

The one-species rows lose a factor of about 6 per site. The two-species row stops at six sites, and its last ratio (0.135) is still rising.

## 3. Speeds

**PROVED, given an isolated one-particle pole that continues analytically.** Swapping space and time makes the pole condition symmetric: $f(k^2,-E^2)=0$ with $f(a,b)=f(b,a)$. So each species has $E(k=iM)=0$. Its time-direction mass equals its static screening rate, exactly, at any coupling. With $c^2=M E''(0)$, we get $c^2=f_a/f_b=1+O(M^2)$, up to logarithms from loops.

NUMERICAL ([c_chain_speed.py](c_chain_speed.py)), from the spectrum of $H$ on rings of up to 10 sites. Let $v=M/\kappa$, where $E(i\kappa)=0$.

- Equal steps, $K=0.30,0.20$. At $g=0.05$, $L=9$: $v=1.0012,1.0009$. At $g=0.1$: $1.0040,1.0113$ at $L=8$, falling to $1.0013,1.0063$ at $L=10$. For both couplings $(1-c^2)/M^2$ is 0.13 to 0.15.
- The slope of $\ln(v_1/v_2)$ in $g$, by two independent methods, is below. In the two lower rows, both species were tuned to match at $g=0$.

| Lattice | Infinite chain, first order | Diagonalised |
|---|---|---|
| Equal steps | 0 | +0.014, +0.009, +0.006 ($L=7,8,9$) |
| Unequal steps, equal $g$ on both links | −0.331 | −0.323 ($L=9$) |
| Nearest-neighbour $H$ (slope of $\ln c_1^2/c_2^2$) | −0.188 | −0.213 ($L=8$) |

With unequal steps, the split vanishes at first order only if the time coupling is about 2.26 times the space one. That's the tuning that equal steps avoid.

At $g=0.2$ the rings were too small. In a trial run (not in the final script), $v_2$ was 1.08 at $L=9$ and hadn't settled, so we claim nothing there.

## 4. A bound for interacting models in any dimension

**PROVED.** Take any graph with finitely many states per site, any on-site $B$ however large, and link terms $\kappa v_b$ with $\|v_b\|\le1$. Let $Q=e^{-B/2}e^{-\kappa V}e^{-B/2}$ and split $-\ln Q=\sum_S h_S$ over connected sets $S$ of links. If $S$ has $n$ links and $2n\kappa<\pi$,

$$\|h_S\|\le\frac{2\,(4n\kappa/\pi)^n}{1-2n\kappa/\pi}.$$

*Proof.*

1. For complex $\kappa$, $\langle\psi,Q\psi\rangle=\sum_j|\chi_j|^2e^{-\kappa V_j}$ with $\chi=e^{-B/2}\psi$. This lies in the sector $|\arg|\le\theta=|\mathrm{Im}\,\kappa|\,\|V\|$. So $\ln Q$ is analytic for $|\kappa|<\pi/(2\|V\|)$.
2. If $\mathrm{Re}\,P>0$, then $\ln P=\int_0^\infty i\,d\tau\left[(1+i\tau)^{-1}-(i\tau+P)^{-1}\right]$, so $\mathrm{Im}\ln P\le\pi/2$. The mirror contour gives $\ge-\pi/2$. Applying this to $P=e^{\pm i(\pi/2-\theta)}Q$ gives $\|\mathrm{Im}\ln Q\|\le\theta$.
3. The coefficients of $\kappa^j$, $j\ge1$, follow from the imaginary part on a circle: $\|a_j\|\le2(2\|V\|/\pi)^j$. This doesn't depend on $B$.
4. $-\ln Q$ adds over disconnected pieces, so $h_S$ vanishes for disconnected $S$ and starts at order $\kappa^n$. Inclusion and exclusion over at most $2^n$ subsets, each with $\|V\|\le n$, gives the bound. ∎

It covers finite-group gauge theories at strong coupling too, with plaquettes as links. High-precision runs respect it.

**Its limit.** The bound falls only up to $n\approx\pi/(4e\kappa)\approx0.29/\kappa$ links, where it has reached about $e^{-0.29/\kappa}$. It says nothing about larger pieces. We tried to close this with the exact flow $dH/ds=W(\mathrm{ad}_H)[V]$, $W(\omega)=\frac{\omega}{2}\coth\frac{\omega}{2}$, as $\kappa$ is switched on. The identity is right: integrating it reproduces $-\ln T$ to $10^{-10}$. Our estimate of the range-$n$ part lost a factor $n\ln n$, and only $n$ can be absorbed. So full exponential locality is a **CONJECTURE**, and the data show no sign of a tail.

**What fails at strong coupling.** Not locality. The masses become of order one, so there's no long-distance regime to share a speed. The bound sits there, and not near the continuum. $T$ can also lose positivity: in our two-species model that happens at small $K$ if $g$ is negative enough.

## 5. One loop in 3+1 dimensions

NUMERICAL ([c_loop.py](c_loop.py)). A scalar and a Wilson fermion with a $g\phi\bar\psi\psi$ coupling. $T$ is positive if $|g\phi|$ stays below the bare mass, so the field must be bounded. Both physical masses are held at $M$. The leak is the order-$g^2$ shift of $c^2_{\rm scalar}-c^2_{\rm fermion}$.

| $M$ | Equal steps | Leak$/M^2$ | Time step halved |
|---|---|---|---|
| 0.4 | −0.000159 | −0.0010 | +0.0110 |
| 0.3 | −0.000178 | −0.0020 | +0.0126 |
| 0.2 | −0.000162 | −0.0041 | +0.0141 |
| 0.15 | −0.000135 | −0.0060 | – |
| 0.1 | −0.000091 | −0.0091 | – |

With equal steps the leak heads to zero. Leak$/M^2$ grows slowly, as $M^2\ln M$ would, but the masses are too few to pin that form down. Symmetry forbids a constant or linear term, because no rotation-breaking operator exists below dimension six here. With the time step halved, the leak tends to a constant times $g^2$. A position-space calculation confirms the zero-momentum parts of both loops. With unequal steps, the Wilson fermion's speed is already off by order $M$ before any loop.

## 6. What it doesn't settle

- **It's half tuning, half symmetry.** Multiply one free species' $H$ by $1+\epsilon$ and its speed shifts by $\epsilon$, with locality intact. Nothing in $H$ alone forbids that. The protection is the statement $e^{-H}=T$ with $T$ symmetric.
- **A close relative is published.** [Lamm, Lawrence and Yamauchi (2019)](https://arxiv.org/abs/1903.08807), section III, say that with a time step equal to $a$, quantum evolution "is simply an analytic continuation of the usual isotropic lattice calculations", which "implies that Lorentz invariance is recovered in the continuum limit". They mean a product of real-time steps. We use $e^{-iHt}$ with $H=-\ln T$. [Polchinski](https://arxiv.org/abs/1106.6346) says real steps have no such symmetry, so the two may differ. We haven't tested theirs.
- **Polchinski's objection.** Every $T$ here is positive, so $H$ is Hermitian and the evolution unitary. The extra structure in the propagator comes from sampling at whole time steps.
- The interacting chains are 1+1 dimensional. The 3+1 test is one loop.

We ran only a few web searches on locality of $-\ln T$ and found no earlier proof. The search agent has the full job. Lüscher (1977) wasn't opened here.

**Leaves open.** Is $-\ln T$ exponentially local for interacting models near the continuum? Can a local rule on $H$ alone pick out the equal-step ones?

## Verdict

**Alive.** We found no counterexample while $T$ stays clear of zero. Chance that a further round gives something specialists would use: 35 in 100. The physics may be judged obvious, so the value would be in the locality theorem and a clear answer to Polchinski.

**Best next calculation.** Remove the logarithm in the flow argument for one space dimension, where Lieb–Robinson bounds are strongest. A cheaper one: repeat section 5 with a product of real-time steps.

**What would change our mind.** A range-$n$ part of $H$ that stops falling exponentially, a published proof, or a one-loop leak that survives as $M\to0$ with equal steps.
