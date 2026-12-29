# Route R: is there a least amount of extra gravitational radiation?

D263 · 29 December 2026 · Claude Code agent, prover. No specialist has checked this.

**Answer.** Yes, but only relative to a speed. If mass and stress are both settled sources, extra waves must carry at least $K(e)/\bar u$ of Einstein's power. Here $\bar u$ is the mean speed, in units of $c$, of the waves that carry the ordinary pull between masses. The Double Pulsar then needs $\bar u>4$. As $\bar u\to\infty$ the floor is **zero**, and we give a stable local medium that gets there. So the conjecture as first stated, with an absolute floor, is **FALSE**.

> **Correction by the lead, after a [referee's report](R-REFEREE.md).** The inequality stands and the referee gets the same $K$. Two things are too strong below.
>
> - **The pulsar limit.** The Double Pulsar's masses come partly from its periastron advance. So the test needs that advance to match Einstein's to about $5\times10^{-5}$, an assumption we didn't list. Without it, the referee's error is $1.4\times10^{-3}$ and the Double Pulsar gives no useful limit on $\bar u$.
> - **What carries the floor** is that active mass equals total energy, for moving neutron stars too. Without that, it can be zero. "Close to sharp" is wrong for the Double Pulsar.

Scripts: [`r_floor_power.py`](r_floor_power.py), [`r_floor_medium.py`](r_floor_medium.py).

## Assumptions

1. **Settled.** The Hamiltonian is bounded below. $T_{00}$ and $T_{ij}$ enter as $-J_AO_A$, and the medium starts in its lowest state. So absorption is a positive matrix at every $k$ and $\omega$, and so is the static response. Terms like $J^2$ may be added if they are local.
2. The background is rotation invariant. There is a rest frame, and no Lorentz invariance is assumed. The binary moves slowly through it compared with the waves.
3. **Momentum** may be the charge of an exact constraint. Mass is not.
4. **Scale-free response.** From the size of the orbit to the wavelength ($10^9$ to $10^{13}$ m), response is $k^{-2}f(\omega/k)$.
5. The static tests hold: attraction, $1/r$, $\gamma=1$. A static self-gravitating body also pulls with its total energy.
6. The tensor waves carry Einstein's power. The static tests don't imply this. We relax it below.

## Static inequality (PROVED)

For static conserved stress, rotations about $k$ separate three pieces: $(\rho,\tau)$ with $T_{ij}\supset\tau(\delta_{ij}-\hat k_i\hat k_j)$; the momentum across $k$; and the transverse traceless part $\sigma$. Write the exchange energy as $-4\pi G\,X/k^2$. Einstein's theory, with $w=\omega/ck$, gives

$$X=\tfrac12(1-w^2)\rho^2+2\rho\tau-2T_{0\perp}^2+\frac{\sigma_{ij}\sigma_{ij}}{1-w^2}.$$

It has no $\tau^2$ term, so its $(\rho,\tau)$ matrix has determinant $-1$. A settled medium needs a positive matrix. With $\tfrac12$ and $1$ fixed by experiment,

$$X_{\tau\tau}(k)\ \ge\ \frac{X_{\rho\tau}^2}{X_{\rho\rho}}=2\quad\text{at each }k\text{ where the tests hold.}$$

- **Contact terms don't help.** They are polynomials in $k$, so they lose to $1/k^2$ at long range.
- Residues may vary with $k$. The bound holds at each $k$.
- The condition is $\alpha+2\beta\ge1$ in A-SIGNS's notation. The longitudinal and tensor parts aren't bounded.

## From static to radiated

**Lemma (PROVED).** If a response is exactly $k^{-2}f(w)$ and no signal beats speed $V$, it absorbs nothing at $\omega/k>V$. *Proof.* The response $F(k,\omega)$ is analytic for $\mathrm{Im}\,\omega>V|\mathrm{Im}\,k|$, and there $F(\lambda k,\lambda\omega)=\lambda^{-2}F(k,\omega)$. For real $|\omega|>V|k|$, turn $\lambda=e^{i\varphi}$ from 0 to $\pi$. The path stays inside, so $F(-k,-\omega)=F(k,\omega)$. A real response has $F(-k,-\omega)=F(k,\omega)^*$. So $F$ is real. ∎

Everything therefore radiates at phase speeds $u\le V$, with no need for sharp particles. A gapped medium isn't a way out in ordinary lattice systems: [Hastings and Koma](https://arxiv.org/abs/math-ph/0507008) prove that a gap makes correlations decay exponentially.

A source much smaller than the wavelength emits power proportional to $\sum_i u_i^{-1}|g_i\cdot J|^2$. The static response is $\sum_i g_ig_i^{T}$, with the same couplings $g_i$. (Read sums as integrals over $\mathrm{Im}f\,dw/w$.) So

$$\sum_i\frac{(g_i\!\cdot\!J)^2}{u_i}\ \ge\ \frac{\big(\sum_i g_{i\rho}\,g_i\!\cdot\!J\big)^2}{\sum_i g_{i\rho}^2u_i}=\frac{2\,(c\!\cdot\!J)^2}{\bar u},\qquad \bar u=\frac{\sum g_{i\rho}^2u_i}{\sum g_{i\rho}^2}.$$

This is Cauchy–Schwarz. The top line contains only $c\cdot J$, **the source's cross-response with a distant mass**. Static tests fix most of it, and couplings hidden from masses drop out.

**Binding stress.** Gravity's own stress matters as much as $mv^2$ here, and a medium might couple to it differently. With $B=GM/r$ and unit reduced mass, the most general source at this order is

$$c\!\cdot\!J=\tfrac12v^2+g_2(v\!\cdot\!\hat k)^2+g_3B+g_4B(\hat n\!\cdot\!\hat k)^2 .$$

Light bending fixes the $\tfrac12$. For a static spherical body $\sum mv^2$ equals its binding, so assumption 5 needs $\tfrac12+\tfrac13g_2+g_3+\tfrac13g_4=0$. That test is sharp: [Voisin and others](https://arxiv.org/abs/2005.01388) find that a neutron star falls like a white dwarf to about $2\times10^{-6}$ (abstract read). We then minimise over what is left.

## Theorem

**Under assumptions 1 to 6, to leading order in $v/c$ and with weak fields, $P/P_{\rm Einstein}\ge1+K(e)/\bar u$.**

| Source coupling | $K$, Double Pulsar ($e=0.088$) | $K$, Hulse–Taylor ($e=0.617$) |
|---|---|---|
| To the trace $T_{ii}$ | $5.89\times10^{-4}$ | $1.47\times10^{-2}$ |
| Any coupling to conserved stress | $5.89\times10^{-4}$ | $1.46\times10^{-2}$ |
| **Any coupling, binding stress included** | $\mathbf{5.17\times10^{-4}}$ | $\mathbf{1.29\times10^{-2}}$ |

The trace row has a closed form (matched to the time integral by computer):

$$K_{\rm trace}=\frac{5}{64}\,\frac{e^2+e^4/4}{1+\frac{73}{24}e^2+\frac{37}{96}e^4}.$$

- **Circular orbits have no floor.** The trace of $\ddot I_{ij}$ is then constant. Eccentricity does all the work.
- Status: static part, lemma and inequality PROVED. The last row of $K$ is NUMERICAL (a least-squares minimum).
- The bound survives 20,000 random media with up to five waves, and is reached when each wave has $g_\tau\propto g_\rho u$.

This turns A-SIGNS's $5.9\times10^{-4}$ and 1.5% from a special case into a floor, slightly lower, with its speed dependence.

## Excluded region

| Data | $\bar u$ must exceed (95%) |
|---|---|
| Double Pulsar, using its [quoted](https://arxiv.org/abs/2112.06795) $1.3\times10^{-4}$ | **4.0** (4.5 for conserved stress) |
| Hulse–Taylor, $0.9983\pm0.0016$ ([Weisberg and Huang](https://arxiv.org/abs/1606.02744)) | 5.8 |
| Hulse–Taylor, more cautious: $1\pm0.0025$ | 2.6 |
| Both, tensor strength free but common to both | 5.5 (uses 0.0016) |

We lead with the Double Pulsar. Hulse–Taylor depends on its distance: [Deller and others](https://arxiv.org/abs/1806.10265) moved it and got a 1.6σ disagreement. [PSR J1757−1854](https://arxiv.org/abs/2606.23926), $e=0.61$, has no usable limit yet for the same reason.

Slow waves make things worse: the floor rises, and waves slower than light also face cosmic-ray limits ([Elliott, Moore and Stoica](https://arxiv.org/abs/hep-ph/0505211), abstract). So the allowed region is one-sided: **the waves that carry Newton's force must average at least four times light speed, while tensor waves travel at $c$.**

Changes to the orbit itself: extra $\tau\tau$ attraction enters at second post-Newtonian order. If it is no bigger than Einstein's own term, it shifts the Double Pulsar's predicted decay by under $10^{-4}$. That can't rescue $\bar u=1$, but matters near 4.

## Where the floor is zero

1. **Infinitely fast carriers.** A field with energy $\frac12(\nabla\phi)^2$ and no kinetic term is local and bounded. It settles at once and radiates nothing.
2. **An exact mass constraint.** Then $X_{\rho\rho}$ and $X_{\rho\tau}$ needn't come from a positive matrix. Einstein's theory does this. In Einstein-aether theory, [Foster](https://arxiv.org/abs/gr-qc/0602004), around eq. 114, finds a family with $\alpha_1=\alpha_2=0$ and exactly Einstein's damping. It isn't a counterexample, because its mass is a charge.
3. **Mass both charge and settled.** The cross term is free.
4. **Response that isn't scale-free** between orbit and wavelength. We have no bound.

**The first case is realised (NUMERICAL).** Take the nine-component field of A-SIGNS with separate stiffnesses for the tensor, trace and antisymmetric waves, plus a scalar of speed $u$ coupled to $T_{00}+T_{ii}$. All energies are positive. We tune it so that attraction, $\gamma=1$, frame dragging and the $\omega^2\rho^2$ term all equal Einstein's.

| $u$ | $\tau\tau$ (least: 2) | $P/P_E$, $e=0.088$ | $P/P_E$, $e=0.617$ |
|---|---|---|---|
| 1 | 3.000 | 1.997 | 2.024 |
| 10 | 2.010 | 1.0067 | 1.0082 |
| 30 | 2.001 | 1.00076 | 1.0012 |
| 100 | 2.0001 | 1.00007 | 1.0002 |

At large $u$ the excess approaches $K_{\rm trace}/u$, so the floor is close to sharp there. This medium passes both pulsars at $u=100$. It is linear and tuned by hand, and it inherits A-SIGNS's problem that its "momentum" is only a label.

## What others have

- [Baryshev 1999](https://arxiv.org/abs/gr-qc/9911081), eqs. 39 and 40, has the same eccentricity formula with $5/128$, half ours: 0.735% for Hulse–Taylor. It comes from splitting the graviton field into spin 2 and a positive spin 0, not from a stability bound. The formula's shape is KNOWN.
- [Blas and Sanctuary](https://arxiv.org/abs/1105.5149), section 7, use pulsars to push wave speeds towards $c$ in Hořava gravity. Ours push the other way, because there mass is a constraint charge.
- We found no earlier version of the static-to-radiated inequality. Search: about 25 arXiv queries, six web searches, one Zenodo query, 29 December 2026. Many returned nothing, so it's thin.
- **Not opened:** Will (1977), Deser and Laurent (1968), Moore and Nelson.

## Who might use it

Anyone building gravity from a lattice or condensed medium. If mass is a settled source, force-carrying waves at light speed are ruled out.

## Leaves open

- Can $\bar u$ be bounded above? The tuning at order $\omega^2\rho^2$ gives no limit here.
- Does the floor survive strong fields inside neutron stars, where bodies could also emit dipole waves?
- What replaces the lemma when the response isn't scale-free?

## Verdict

**Alive, as a conditional theorem.** It rules out light-speed settled media, not all settled media.

- **Chance a further round gives something specialists would use: 30 out of 100.**
- **Best next calculation:** give the tuned medium its first non-linear terms, and ask whether carriers faster than $4c$ can keep the preferred-frame limits without retuning.
- **What would change our mind:** an earlier paper with the inequality, or a settled, scale-free medium with $\gamma=1$ and $\bar u\approx1$ that radiates less than $K(e)$.
