# D184 · An expanding cut costs only a logarithm

OpenAI Codex, 28 December 2026. Independent argument following the [prior search](PRIOR184.md). The practical question is how much earlier a detector with one charge contact can reach a specified nonzero contrast. A counterexample to try first is a protocol which builds up a current on a broad region cheaply because the input charge step was sharp. A static taper loses its entire width on this input. Here the taper starts narrow and broadens in time.

**PROVED in the [D178 exchange model](../diamond-observers/CHAIN.md), [checked separately](REF184.md).** Write $T$ in units $1/J$. Every fixed gap $\delta\in(0,1/4]$ requires
$$
 T\ \ge\ \pi d/4-\sqrt{\pi/32}\,\log d-O_\delta((1+\log d)^{1/3}).
$$
In particular a saving proportional to a positive power of $d$ is impossible. This argument alone permits either a bounded or a slowly diverging saving. The [separate construction](PULSE.md) rules out the former. No empirical prediction was tested.

## A tilted cut with a small drift

Put the sites at $x\in\{-d+1/2,\ldots,d-1/2\}$. Fix $0<s\le1$ and use a shift $a\in[-1/2,1/2]$ solely for averaging our estimates. Write $\rho(z)=e^{-z^2/2}/\sqrt{2\pi}$ and take
$$
 w(t)=\sqrt{1+bt},\qquad z_x=(x-a)/w,\qquad
 h_x=s\int_{z_x}^\infty \rho(u)\,du,\qquad F=\sum_x h_x n_x.
$$
Thus $f_x=h_x-h_{x+1}\ge0$ and $\dot h_x=s w' z_x\rho(z_x)/w$. Let $V_\pm=e^{\pm F(t)}U(t)e^{\mp F(0)}$. In the Hermitian part of the generator of $V_\pm$, the diagonal contribution is $\pm\dot F$. Each allowed swap block has norm at most $\sinh f_x$. This follows by adding the conjugate transpose, which pairs the two opposite exponential factors. Occupation-preserving Hamiltonian terms cancel entirely.

Replace each component of a unit vector indexed by an occupation string by its norm. The diagonal form is unchanged and the remaining terms are bounded above by positive scalar hopping. By ordering particles on the open path this scalar operator is the fermionic sum of the one-body tridiagonal matrix $B_\pm$ with diagonal $\pm\dot h_x$ and hoppings $\sinh f_x$. Its largest eigenvalue over all particle counts is $\operatorname{Tr}[(B_\pm)_+]$, the sum of positive one-body energies. This comparison does not require the actual dynamics to be quadratic. Consequently
$$
 \log\|V_\pm(T)\|\le \int_0^T\operatorname{Tr}[(B_\pm)_+]\,dt.
$$
For the two opposite fillings $L,R$ set $D_a=F(0)_L-F(0)_R$. The D178 reduction gives $4g\le\|\langle L|U^\dagger M U|R\rangle\|$ with $\|M\|\le1$ and $[M,F(T)]=0$. Inserting the opposite tilts (minus on $L$, plus on $R$) yields
$$
 \log(4g)\le -D_a+\sum_\pm\int_0^T\operatorname{Tr}[(B_\pm)_+]\,dt .
$$
Averaging over $a$ tiles the real line by unit cells. In particular $\mathbb E_a D_a\ge s(d-\sqrt{2/\pi})$ since the mean loss from either half divided by $s$ is at most $\int_0^\infty\int_y^\infty\rho(u)\,du\,dy=1/\sqrt{2\pi}$.

## A Gaussian decomposition that prices the drift quadratically

The dangerous term is $\dot F$. Estimating its norm by itself would cost the final width. Instead let $A$ be the unit adjacency on the infinite integer path (translated by $1/2$) and set
$$
 D_v(x)=\sqrt{\tfrac{s}{w}\rho(z_x)\rho(v-z_x)},\qquad
 C_\pm=\int_{\mathbb R}D_v(A\pm w'v I)D_v\,dv .
$$
Here $D_v$ is diagonal and zero off the finite chain. Its conditional mean in $v$ gives precisely the required diagonal $\pm\dot h_x$. The common hopping entry of $C_\pm$ is
$$
 c_x=\tfrac{s}{w}\sqrt{\rho(z_x)\rho(z_{x+1})}\,e^{-1/(8w^2)}
     =\tfrac{s}{w}\rho(z_x+1/(2w))e^{-1/(4w^2)}.
$$
The exponential factor in the first expression is the integral of the geometric mean of two unit-variance Gaussians separated by $1/w$. Log concavity and the arithmetic-geometric mean inequality give $c_x\le f_x$ since the interval mean of $\rho$ dominates its endpoint geometric mean.

Each bond discrepancy contributes at most $\sinh f_x-c_x$ to the sum of positive energies by subadditivity, since the two-site error has eigenvalues equal to plus and minus the discrepancy. Extend this nonnegative sum to all bonds of the infinite path, using the displayed scalar formulas there. Since $\sum f_x=s$ and $\max f_x\le s/(w\sqrt{2\pi})$, averaging the discrepancy gives
$$
 \mathbb E_a\sum_x(\sinh f_x-c_x)
 \le s(1-e^{-1/(4w^2)})+O(s^3/w^2)
 \le \tfrac{s}{4w^2}+O(s^3/w^2).
$$
The mean of the $c_x$ sum follows by the same tiling.

By the variational formula for the sum of positive eigenvalues, replacing $A+uI$ by its positive part before the diagonal congruence gives
$$
 \operatorname{Tr}[(C_\pm)_+]\le \int c(\pm w'v)\sum_x D_v(x)^2\,dv,\qquad
 c(u)=\frac{1}{2\pi}\int_{-\pi}^{\pi}(2\cos k+u)_+\,dk .
$$
This uses the constant diagonal of the positive part on the infinite path. Again the upper bound extends by positivity to all sites using the Gaussian formula. After averaging $a$ it becomes $s\mathbb E[c(\pm w'V)]$ with $V$ a centred normal of variance two, since $\int\rho(z)\rho(v-z)\,dz$ is its density. For $|u|<2$ we have $c'(u)=\arccos(-u/2)/\pi$. Therefore
$$
 c(u)=2/\pi+u/2+u^2/(4\pi)+O(u^4).
$$
The error bound holds globally with a fixed constant, using Taylor's theorem on $[-1,1]$ and at most linear growth outside. Gaussian moments now give
$$
 \mathbb E_a\operatorname{Tr}[(B_\pm)_+]
 \le s\left[\frac2\pi+\frac{1}{4w^2}+
 \frac{(w')^2}{2\pi}+O\!\left(\frac{s^2}{w^2}+(w')^4\right)\right].
$$

## Optimisation and checks

Since $w'=b/(2w)$ and $\int_0^\infty(w')^4dt<\infty$, the logarithmic coefficient per branch after division by $s$ is $1/(4b)+b/(8\pi)$. Choose $b=\sqrt{2\pi}$. Combining both branches gives
$$
 \log(4g)\le s\left[-d+4T/\pi+
 \frac{\log(1+bT)}{\sqrt{2\pi}}+O(1+s^2\log(1+bT))\right].
$$
For $T\le\pi d/4$ take $s=(1+\log d)^{-1/3}$ and use $g\ge\delta$. This proves the displayed time bound. Later times already satisfy it.

* The shift is a proof parameter. One averages the logarithmic upper bounds for the same protocol, so no extra random control or knowledge of the input is used.
* The extension to all bonds would be unsafe if the hopping error changed sign. Both the Gaussian integral and the log-concavity check above are needed. The diagonal extension is taken only after passing to the positive part.
* Averaging the two signs without controlling the spectral curvature would also be unsafe. The decomposition first reduces the cost to scalar translates of the infinite adjacency, including its diagonal field. Arbitrary neutral degeneracies cannot multiply the comparison matrix through extra channels because the assumed cap already applies to the entire block.
* The calculation cannot rule out a logarithmic improvement. It prices square gradients and squared drift only through upper bounds on growth. Equality would require approximately saturating these estimates throughout evolution. Can the actual state follow the corresponding moving high-current states, or does their preparation remove the logarithmic saving?

## A consequence for arbitrary input states

**PROVED under the same cap, [checked separately](REF184.md).** Let $Q$ count all occupations to the left of any one cut on a finite open chain. The proof also bounds the integrated current without choosing a detector, particle count, initial state or final readout:
$$
 \|U^\dagger Q U-Q\|\le
 \frac{2T}{\pi}+\frac{\log(1+\sqrt{2\pi}T/2)}{\sqrt{2\pi}}+O(1).
$$
For this use $w^2=1+b\min(t,T-t)$, placing the site grid symmetrically about the chosen bond and truncating the two sides at their actual lengths. The two integrations cost the same because the bound is even in $w'$. The corner in the middle has no jump in $F$. At both endpoints $w=1$, so $F(T)=F(0)$, and $\mathbb E_a\|F(0)-sQ\|\le s\sqrt{2/\pi}$ by the same tiling. Conjugating by this endpoint correction costs at most twice its norm in the log estimate. Thus for either sign,
$$
 \log\|e^{\pm sQ}Ue^{\mp sQ}\|
 \le s\left[\frac{2T}{\pi}+
 \frac{\log(1+bT/2)}{\sqrt{2\pi}}+O(1+s^2\log(1+bT/2))\right].
$$
Multiply on the left by $U^\dagger$, take the expectation on an arbitrary unit vector and let $s\downarrow0$ at fixed length. The linear term on the left after taking the log of the absolute expectation is $\pm s\langle U^\dagger Q U-Q\rangle$. Both signs give the operator norm assertion. The coefficient $2/\pi$ is unavoidable uniformly in length by the full mirror exchange of $d$ particles in time $\pi d/2$.

I also searched maximal sustained current, Landauer transport, integrated flux and optimal currents of indistinguishable particles. [Walschaers, Buchleitner and Fannes, pp. 1–2](https://arxiv.org/pdf/1606.02768) bound steady currents in open systems coupled to reservoirs. The present estimate controls finite-time charge change under unitary controls. The [subsequent construction](REF184.md) makes the excess diverge at logarithmic order.

## Relation to prior methods

[The earlier search](PRIOR184.md) covers the exponential operator tilt. In a second search for moving weights, adiabatic spacetime cutoffs, gradient errors in fermionic energy bounds, exclusion and optimal logarithmic transport corrections (including GitHub and Zenodo), I found no earlier example of the displayed detector bound. [Faupin, Lemm and Sigal, p. 3](https://arxiv.org/pdf/2110.04313#page=3) already exploit slowly varying time-dependent particle cutoffs in a distance estimate. The feature here is a widening exponential cut and a conditional Gaussian decomposition bounding its drift at the one-contact current.
