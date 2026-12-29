# Route A: can one medium make masses attract and spins behave as Einstein says?

D260 · 29 December 2026 · Claude Code agent, calculator. No specialist has checked this.

**Short answer.** Yes for the signs. Spins get Einstein's sign from any stable medium whose vector charge is momentum. Masses can't attract as charges of a stable quadratic medium. They can if they pull through an ordinary settled scalar. The price then moves to light bending and gravitational waves.

Scripts: `a_signs_symbolic.py`, `a_signs_lattice.py`, `a_signs_radiation.py`. All results are at quadratic order unless stated.

## Set-up

- Fields $h_{ij},\pi_{ij}$. Kinetic energy $\frac A2\pi_{ij}^2+\frac B2\pi^2$, bounded when $A>0$, $B\ge-A/3$. Einstein's value is $B=-A/2$.
- **Charge**: a source fixed by a constraint, like electric charge. **Settled**: a source the medium relaxes around, like a current.
- **Lemma 1 (PROVED).** If the vacuum is the lowest state, a charge pair costs $\frac12G(k)|\rho_k|^2$ with $G\ge0$. A settled source costs $-\frac12G(k)|J_k|^2$ with $G\ge0$. *Proof:* the first is the minimum of a non-negative form under a linear constraint. The second is completing the square.

So with a $1/k^2$ law, like charges repel and like settled sources attract. The lattice check with electrodynamics gives $+1/4\pi r$ for charges, and attraction for parallel current loops, as it should.

## Signs

| Medium | Two masses | Coaxial spins, parallel | Stable? |
|---|---|---|---|
| (i) $\partial_j\pi_{ij}=P_i$ | No mass charge. Local gauge-invariant couplings give contact forces only | $+AS_1S_2/4\pi r^3$: **Einstein's sign** | Yes |
| (ii) $\partial_i\partial_j\pi_{ij}=\rho$ | Repel, energy $-A c_L\,q_1q_2\,r/8\pi$ | No momentum charge. Settled currents have the wrong sign | Yes |
| (iii) both, $V\sim(\partial h)^2$, $B=-A/2$ | **Attract**, $1/r$ | $+AS_1S_2/4\pi r^3$: **Einstein's sign** | Only if the mass constraint is exact |
| (iii) both, $V=R_{ij}^2$ | Contact only | Contact, if the kinetic term is Gu and Wen's $C^2$ | Yes |
| Hybrid: (i) plus settled scalar | **Attract**, $1/r$ | **Einstein's sign** | Medium yes |

Antiparallel spins flip sign. Here $c_L=(A+3B)/(A+2B)$.

- **The trace coefficient never enters the spin result (PROVED).** Spins make a divergence-free $P$, and then $\pi$ is traceless.
- It does enter for straight-line momenta: $\frac{A}{8\pi r}[(2+c_L)\,p_1\!\cdot p_2+(2-c_L)(n\!\cdot\! p_1)(n\!\cdot\! p_2)]$. Bounded media have $0\le c_L<3/2$. The edge $B\to\infty$ gives Einstein's 7:1 ratio, which is what the gauge $\pi_{ii}=0$ does ([Schäfer and Jaranowski](https://arxiv.org/abs/1805.07240), eq. C.5).
- In (ii), $c_L\to0$ at $B=-A/3$. The linear law goes, and gradient terms leave $1/r$. It still repels.

**Checks (NUMERICAL).** Real-space matrices on a $6^3$ lattice, solved without Fourier, match the formulas to nine digits in every row with a $1/r$, $r$ or $1/r^3$ law except the hybrid, which is the sum of two checked parts. On $96^3$, $r^3$ times the spin energy is within 0.2% of the continuum value at $r=14$.

**KNOWN.** [Gu and Wen](https://arxiv.org/abs/0907.1203), section IV D, already have (iii): waves with $\omega\propto k$ and like masses attracting. They read vector defects as momentum. We saw no spin force there. For $V=R_{ij}^2$ they state a repulsive force falling as $r^{-4}$. We get a contact term and couldn't reproduce theirs.

## Why (iii) can't be a stable quadratic medium

**Lemma 2 (PROVED).** Take $V$ local, quadratic in $h$, with two derivatives, unchanged by $h_{ij}\to h_{ij}+\partial_i\xi_j+\partial_j\xi_i$. It is unique up to scale, even with no lattice symmetry. (Rank computation: one invariant out of 126 coefficients.) For $k\parallel z$,
$$V=v k^2\left(h_+^2+h_\times^2-\tfrac14T^2\right),\qquad T=h_{xx}+h_{yy}.$$

The minus sign is the conformal mode. It gives the attraction, and it is tied to the waves' own stiffness. A penalty $\frac12UC^2$ for breaking the mass constraint adds $\frac12Uk^4T^2$, which loses at long wavelength. On our lattice with $U=v$ the vacuum is stable up to $L=8$ and unstable from $L=9$, as predicted.

So if $V$ is bounded, $v=0$, and one helicity-2 wave has $\omega=O(k^2)$ or slower. This assumes any extra fields don't transform under $\xi$. [Xu and Hořava](https://arxiv.org/abs/1003.0009) say a local theory giving $\omega\propto k$ "is still unavailable", and blame gauge invariance that holds only up to a boundary term. Lemma 2 adds that boundedness fails too.

If masses come in lumps of cost $U/2$, the vacuum is only locally stable. A ball of unit density pays when $R^2>5U/v$. That is Newtonian collapse. Any bounded model with $1/r$ attraction must stop being linear by $GM/Rc^2\approx5/3$ (static uniform ball). Einstein's theory does this through its non-linear terms.

## What fixes the ratio

**In (iii) it isn't free (PROVED at linear order).** The two constraints fit together only at $B=-A/2$. Then the mass constraint obeys $\dot\rho=-\partial_iP_i$ by itself, which fixes its normalisation. The result is
$$8\pi G_{\rm spin}=A,\qquad G_{\rm mass}=G_{\rm spin}\,c_g^2 .$$
One number is left: the wave speed $c_g$. If matter and light read $h$ as the metric (our own reading, not refereed), $\gamma=c^2/c_g^2$ and $\alpha_1=4(\gamma-1)$. Both are right only if $c_g=c$. That is an input.

**In the hybrid it is free.** Boost symmetry needs $G_{\rm spin}=G_{\rm mass}(1+\gamma)/2$ and the $n\!\cdot\!p$ term equal to $\frac12G$. We got this by solving the Poincaré algebra at order $1/c^2$.

## Can the charges move?

- In (i), a vector charge can hop only along its own direction ([Pretko](https://arxiv.org/abs/1604.05329): "one-dimensional particles"). A free particle does the same.
- In (iii), a mass alone can't move, because $\int\rho x$ is conserved. With momentum it moves at $P/m$.
- **But the charge can't be real momentum in a linear model (PROVED).** Let $G_i=\partial_j\pi_{ij}-P_i$ vanish on physical states, with $P_i$ matter's true momentum density. Then $[G_i(x),G_j(y)]=[P_i(x),P_j(y)]$ also vanishes on them. Smeared momenta obey $[P(\xi),P(\eta)]\propto P([\xi,\eta])$, and commutators span all vector fields, so $P=0$. Real momentum needs the non-linear constraint, with $h$'s own momentum included. In these lattice models "momentum" is a label.

## The surprise: how close a stable medium gets

Lemma 2 fails if $\pi_{ij}$ needn't be symmetric. Then (i) is three ordinary photons, whose charges are $P_x,P_y,P_z$. It is local and bounded, and all six waves, helicity $\pm2$ included, have $\omega=ck$. (Gauging translations is an old idea; [this paper](https://arxiv.org/abs/1811.03810) discusses it.) Add a light-speed scalar coupled to $T_{00}+T_{ii}$. Up to an overall constant, exchange gives
$$\tfrac12(T_{00}+T_{ii})^2-2T_{0i}^2+2T_{ij}^2=\text{Einstein}+T_{ij}T_{ij}+T_{ii}^2 .$$
The extra terms are $O(v^4)$. So attraction, $1/r$, $\gamma=1$, frame dragging and the 7:1 law all match at first order in $G$. The couplings are put in by hand.

It fails on waves. A circular pair radiates **3.5 times** Einstein's power.

**Lemma 3 (PROVED under its assumptions).** Let mass and stress both be settled sources, with exchange Einstein$\,+\alpha T_{ij}T_{ij}+\beta T_{ii}^2$. Take static stress $T_{ij}=\tau(\delta_{ij}-\hat k_i\hat k_j)$. Lemma 1 needs
$$\tfrac12T_{00}^2+2T_{00}\tau+(2\alpha+4\beta)\tau^2\ge0\ \Rightarrow\ \alpha+2\beta\ge1 .$$
Einstein's $\alpha=\beta=0$ fails. Light bending couples mass to stress, so a stable medium must also make stress attract stress.

| Extra radiated power, all waves at $c$ (CONJECTURE) | Double Pulsar | Hulse-Taylor |
|---|---|---|
| Least trace-only case, $\alpha=0,\beta=\frac12$ | $5.9\times10^{-4}$ | 1.5% |
| Double Pulsar tuned to zero | 0 | 1.4% |
| Measured agreement | $1.3\times10^{-4}$ ([Kramer and others](https://arxiv.org/abs/2112.06795)) | $0.9983\pm0.0016$ ([Weisberg and Huang](https://arxiv.org/abs/1606.02744)) |

It is a conjecture because it assumes one light-speed pole, a total source conserved as in Einstein's theory, no other scalar effects on the orbit, and a residue independent of $k$.

Loopholes: extra waves much faster than light (a preferred frame), an exact constraint, or mass that is both charge and settled source.

## Inputs and outputs

| Put in | Comes out |
|---|---|
| Momentum as vector charge, matter's couplings, one shared speed | Spin sign, $1/r$ and $1/r^3$, no trace dependence |
| Exact mass constraint in (iii) | Attraction, one ratio $c_g^2$ |

The equal-energy test isn't derived. It holds only if the charges are total energy and momentum.

## Leaves open

- Does Lemma 3 survive general non-local residues, mixed charge-and-settled mass, and gravity's own stress?
- Is there a bounded lattice model where the mass constraint becomes exact at low energy and the collapse stops by itself?

Search: short, by design. About ten papers opened, mostly read in part, ten arXiv queries and one web search. Several queries returned nothing. No claim about priority.

## Verdict

**Alive, but narrower.** Signs alone don't rule out one stable medium. The stable quadratic version of (iii) is dead. The hybrid passes the signs and seems to fail binary pulsars.

- **Chance a further round gives something specialists would use: 25 out of 100.**
- **Best next calculation:** prove or break the radiation floor. For any stable, local medium with $\gamma=1$, find the least extra power from an eccentric binary, as a function of the extra waves' speed.
- **What would change my mind:** a paper with that floor, or a bounded medium with settled mass, $\gamma=1$ and no stress-stress attraction.
