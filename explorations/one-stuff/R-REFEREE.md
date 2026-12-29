# Referee report on R-FLOOR: the floor holds, but preferred-frame tests bite far harder

D263 · 29 December 2026 · Claude Code agent, fresh hostile referee. No specialist has checked this.

**Answer.** The inequality survives, and I recomputed $K$ independently. Its *use* of the Double Pulsar needs an unlisted assumption: that Einstein's periastron advance holds to about $5\times10^{-5}$. More important, one natural sub-class obeys $\alpha_2\ge\langle c^2/u^2\rangle$. There $\bar u>4$ becomes roughly $u>25{,}000$. That is the better result, but it is mine and unrefereed.

> **Note by the lead.** A [blind solver](S-BLIND.md) has since proved the $\alpha_2$ bound for stress coupled only through its trace, and shown that it is tight. It fails, with one tuning, for longitudinal stress, a non-symmetric momentum field or an extra vector. The premises also clash at long range: a symmetric gauge field with positive local energy can't have the stiffness assumed. So this limits a narrow class.

Scripts: [`r_ref_calc.py`](r_ref_calc.py) (written before I read R-FLOOR's scripts), [`r_ref_alpha2.py`](r_ref_alpha2.py) (reuses R-FLOOR's medium).

## Verdicts

| Item | Finding | Verdict |
|---|---|---|
| 1. Static inequality | I rebuilt $X=\tfrac12(1-w^2)\rho^2+2\rho\tau-2T_{0\perp}^2+\sigma^2/(1-w^2)$ from $T_{\mu\nu}T^{\mu\nu}-\tfrac12T^2$. Light bending fixes the cross term. Static conserved stress has $T_{0L}=0$, so a momentum constraint doesn't enter. $X_{\tau\tau}\ge2$ stands | Fine |
| 2. Lemma | Right for exactly $k^{-2}f(w)$: turning by $e^{i\varphi}$ gives a smooth function off the cone. But **the floor doesn't need it**. The lemma only says $\bar u\le V$ | Fine |
| 2. Continuum | Cauchy–Schwarz works for any positive measure in $w$. An instantaneous term counts as $u=\infty$. Weight at $w=0$ doesn't answer moving bodies. Weight at $u\lesssim v_{\rm orbit}$ breaks the small-source formula, so assume $u\gg v$ | Wording |
| 3. Power | Extra adds to Einstein. His $\rho\rho$ and $\rho\tau$ terms have no pole after conservation, so only $\sigma$ radiates. Helicities don't interfere in total power | Fine |
| 3. $K$ | Mine: $5.17\times10^{-4}$ and $1.287\times10^{-2}$. The closed form is rederived too | Fine |
| 4. Conservation | Dipole vanishes at leading order. Corrections are relative $v^2/c^2=4\times10^{-6}$, far below $K$ | Fine |
| 4. Assumption 5 | It carries the floor. With coupling $\tfrac12v^2-GM/r$ the floor is **exactly zero** | Wording: say so |
| 4. Neutron stars | The $\tfrac12$ is measured with light and weak-field masses. A moving neutron star's $v^2$ coupling could differ if boosts aren't a symmetry | Wording: add an assumption |
| 5. Data | See below | **Serious, repairable** |
| 6. $\alpha_2$ | See below | **Changes the headline** |

"Close to sharp" is wrong for the Double Pulsar. At $u=100$ the tuned medium's extra is $7\times10^{-5}$, about 12 times $K_{\rm trace}/u$.

## Item 5: the masses

[Kramer and others](https://arxiv.org/abs/2112.06795), section VI, get $0.999963(63)$ and say they "calculate the masses (from $k$ and $s$)", where $k$ is the periastron advance. At fixed $s$, I find $\dot P\propto\dot\omega^{2.5}$.

- So the $1.3\times10^{-4}$ test needs $\dot\omega$ to equal Einstein's to about $5\times10^{-5}$. R-FLOOR checks second-order terms, but never assumes $\beta=1$ or the strong-field equivalent.
- Drop $\dot\omega$ and use time dilation, Shapiro shape and mass ratio. The decay is then predicted only to $1.4\times10^{-3}$ (1σ, my propagation of the quoted errors, ignoring correlations). The Double Pulsar then gives **no useful limit**.
- Hulse–Taylor is sturdier: hiding $K$ needs about a 0.5% shift in $\dot\omega$. It still needs $\dot\omega$ to get masses.

Repair: add "the orbit obeys Einstein's equations at first post-Newtonian order, strong fields included, to $5\times10^{-5}$". The 95% limit itself is used cautiously.

## Item 6: does $\bar u\ne1$ break $\alpha_2=0$?

**Not by itself.** The $w^2\rho^2$ term must equal $-\tfrac12$. In a medium it is

$$\tfrac12\Big\langle\frac1{u^2}\Big\rangle+2\sum_i g_{i\rho}g_{iL}-C=-\tfrac12 .$$

Here $g_{iL}$ is the coupling to stress along $k$, and $C\ge0$ is the momentum constraint's longitudinal strength. Both are adjustable, so any $u$ can be tuned. Slow and fast mixtures don't settle it, since $g_{iL}$ is free. The formula "$\alpha_2=-$share$(1-1/c_S^2)$" belongs to a special coupling. **There is no general combined no-go.**

**But restrict to simple media and there is one.** Assume:

1. mass couples to settled scalars $\phi_i$, bounded below, with static values $\hat\phi_i$ and speeds $u_i$;
2. momentum is the charge of a **symmetric** field, $\partial_i\pi_{ij}=T_{0j}$, with an algebraic, positive, rotation-invariant energy;
3. $\phi_i$ meets stress only through the trace $T_{ii}$. It may mix with the momentum field's trace;
4. no other field couples to momentum;
5. $\gamma=1$ and $\alpha_1=0$.

Then, in units where the mass–mass term is $\tfrac12\rho^2$,

$$\boxed{\ \alpha_2\ \ge\ \sum_i\hat\phi_i^2\,\frac{c^2}{u_i^2}\ },\qquad\text{which is }\Big\langle\frac{c^2}{u^2}\Big\rangle\ge\frac{c^2}{\bar u^2}\ \text{without mixing.}$$

*Proof sketch.* Let $\hat h$ be the part of the static $\gamma=1$ potential carried by the momentum field. Coupling to $T_{LL}=w^2\rho$ gives $1-\hat h$. Put $\pi_{LL}=w\rho$ and transverse part $y\,w\rho$. The momentum energy is $(1+2y^2)+\beta(1+2y)^2$ with $\beta\ge0$, and the moving field adds $-2y\hat h$. The true response is the **maximum** over $y$ and over the scalar momenta. Try $y=-\tfrac12$, where the trace vanishes: the momentum sector gives $\hat h-\tfrac32$, cancelling everything except scalar inertia $\tfrac12\sum\hat\phi_i^2/u_i^2$. For $-\tfrac13\le\beta<0$ the same trial point works. ∎

Status: proof sketch, unrefereed. NUMERICAL support: 4,000 random positive one-scalar media with mixing never went below the bound beyond the $5\times10^{-6}$ solver error. Unmixed media reach it exactly.

In words: a settled field has inertia, so a moving mass drags a preferred frame. Only instantaneous carriers avoid it.

[Shao and others](https://arxiv.org/abs/1307.2552) give $|\hat\alpha_2|<1.6\times10^{-9}$ at 95% (abstract). So the r.m.s. slowness needs $\langle c^2/u^2\rangle^{-1/2}>25{,}000$. This applies a weak-field formula to pulsars, and takes the medium's rest frame to be the microwave background's. The Sun's spin gives a weak-field $|\alpha_2|<2.4\times10^{-7}$ (their eq. 2, citing Nordtvedt), so $u>2{,}000$.

**R-FLOOR's tuned medium escapes** by adding an antisymmetric momentum field, tuned to nine decimal places. It pays for it. $\alpha_1=\alpha_2=0$ needs a symmetric stiffness at least $1+\langle c^2/u^2\rangle/3$. When that field also carries tensor waves at $c$, their power rises by the same factor. Numerically the whole extra is

$$P/P_E-1\simeq\frac{2}{3u^2}+\frac{K_{\rm trace}}{u}+\frac{1}{6u^5}\quad(\text{small }e),$$

even for **circular** orbits. The Double Pulsar then needs $u>70$, not 4. (NUMERICAL, for this family. A separate tensor field could avoid it.)

## Item 7: prior work

- Baryshev's eq. 40 (opened) gives 0.735%, half R-FLOOR's trace value, as R-FLOOR says. Blas and Sanctuary (opened) include $\alpha_2$ and $c_s\ge1$ limits for a theory with a mass constraint. Neither has a floor of this kind.
- [Yagi and others](https://arxiv.org/abs/1311.7144) was downloaded but not read closely.
- Mansbach's 1974 [abstract](https://link.springer.com/article/10.1007/BF02724029) studies the Deser–Laurent theory. **Not opened:** Deser and Laurent, Will 1977, Will and Nordtvedt.
- We found no earlier version of either inequality: eight arXiv queries (seven empty) and five web searches, 29 December 2026. That is thin, especially for the $\alpha_2$ bound.

## Strongest correct statement

*Take a stable, rotation-invariant, scale-free linear medium in which mass density and stress are settled sources. Suppose it has $\gamma=1$, active mass equal to total energy (moving neutron stars included), Einstein-strength tensor waves, and Einstein's first post-Newtonian orbit. Then $P/P_E\ge1+K(e)/\bar u$, and the Double Pulsar needs $\bar u>4$. If momentum is carried by a symmetric constraint field alone and stress couples through its trace, $\alpha_2\ge\langle c^2/u^2\rangle$, and pulsar spins need carriers faster than about $25{,}000c$.*

## Leaves open

- Which couplings, besides an antisymmetric field or an extra vector, evade the $\alpha_2$ bound? Is there a symmetry that protects one?
- In the instantaneous limit the settled field obeys an equation with no time derivatives. Is that just a mass constraint under another name?

## Verdict

**Alive, with a changed headline.** Nothing is fatal. Lead with $\alpha_2$, not the pulsar floor.

- **Chance a further round gives something specialists would use: 35 out of 100.**
- **Best next calculation:** a blind proof of the $\alpha_2$ bound with several scalars, plus a full prior search in Einstein-aether, Hořava and massive-gravity papers.
- **What would change our mind:** a symmetric, trace-coupled, stable medium with $\alpha_1=0$, $\gamma=1$ and $\alpha_2\le0$, or an earlier paper with the bound.
