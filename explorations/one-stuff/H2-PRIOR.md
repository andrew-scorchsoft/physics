# H2: slow scalars and the preferred-frame limit, priority and physics check

D263 · 29 December 2026 · Claude Code agent, priority searcher and physics critic. No specialist has checked this.

**Short answer.** Don't use the claim for dark energy. The slow-wave formula was published in 2006 for one theory. A 2024 paper gives $\alpha_2$ for the dark-energy theories where the calculation is safe. In the theories left over, the same physics that slows the wave makes the scalar non-linear long before you reach the Sun. The boxed relation in [H-FINGERPRINTS.md](H-FINGERPRINTS.md) also fails for a healthy, wider class.

Notation: $\epsilon$ is the scalar's share of static gravity, $c_S$ its speed (light = 1).

## (a) Who has what

| Paper, opened | What it has | Verdict |
|---|---|---|
| [Cheng, Luty, Mukohyama, Thaler, hep-th/0603010](https://arxiv.org/abs/hep-th/0603010), Eqs. 4.16 and 4.17 | Gauged ghost condensate. $V=-\frac{G'M}{r}\left[1+\frac{\epsilon^2}{1-\epsilon^2}\left(1+\frac{v^2}{2c_s^2}\sin^2\theta\right)\right]$, so $\alpha_2=\frac{\epsilon^2}{(1-\epsilon^2)c_s^2}$. They apply the solar-spin limit and say the expansion needs $v<c_s$ | **KNOWN**: our slow limit, with share $\epsilon^2/(1-\epsilon^2)$ |
| [Saito, Yao, Kobayashi, 2402.10459](https://arxiv.org/abs/2402.10459), JCAP 06 (2024) 040, Table I, Eqs. 63 and 70 | All ten parameters for higher-order scalar-tensor theories, in dark-energy $\alpha$ functions. Uses the pulsar $1.6\times10^{-9}$ | **KNOWN** for $\alpha_L\ne0$. They exclude $\alpha_L=0$, and omit the $Q(\phi,X)\Box\phi$ term. No $c_S$ relation |
| [Ip, Sakstein, Schmidt, 1507.00568](https://arxiv.org/abs/1507.00568), Sec. 4 | Cosmic $\dot\phi$ sets a rest frame. $\alpha_2$ gives the tightest limit, for a disformal coupling | Same strategy, different cause: matter and gravitons get separate light cones |
| [Schumacher et al., 2304.06801](https://arxiv.org/abs/2304.06801) | The $c_S$ relation for Einstein-aether theory | KNOWN, credited in route H (not reopened) |
| [Brax, Valageas, 1408.0969](https://arxiv.org/abs/1408.0969), Sec. III; [Barreira et al., 1504.01493](https://arxiv.org/abs/1504.01493) | K-mouflage. "All astrophysical objects are far in the screened regime"; the Solar System out to Neptune is screened | Blocks the claim for its main target |

**Searched on 29 December 2026:** 22 arXiv abstract queries, INSPIRE full-text queries pairing "preferred frame" with k-essence, K-mouflage, effective field theory of dark energy and superfluid dark matter, four web searches, and one Zenodo query (none found). We found no earlier example of the formula with a free $c_S$ and a free matter coupling. It is a short step from Cheng et al. INSPIRE's citation search failed, so I haven't checked everything citing them.

## The boxed relation isn't general

I solved the linear scalar sector of the 2024 paper's theories with $c_T=1$ (sympy). To first order:

$$\epsilon=\tfrac12\beta_3-2\alpha_H,\quad c_S^2=\frac{2\alpha_L}{3(4\beta_1+\beta_3)},\quad \alpha_2=-\epsilon+\frac{3}{\alpha_L}\left(\beta_1-\alpha_H+\tfrac12\beta_3\right)^2 .$$

- The $\alpha_2$ part agrees with their Eq. 70, which I didn't use in the derivation.
- With $\alpha_H=\beta_1=0$ this gives $\alpha_2=-\epsilon(1-1/c_S^2)$.
- Otherwise it doesn't. Take $\beta_1=0$, $\beta_3=6\times10^{-5}$, $\alpha_H=10^{-5}$ and small $\alpha_L>0$. The kinetic and gradient signs are healthy, but the measured ratio gives $1-1.33/c_S^2$, not $1-1/c_S^2$.

So "every medium that adds one massless scalar wave" is **FALSE**. The scalar must also not couple to $\partial_i\partial_jT^{ij}$, which route H assumed when it chose the source.

## (b) Which theories are left?

With gravitons at light speed, ordinary (Horndeski) dark energy has a general kinetic term $P(\phi,X)$, a braiding term $G_3\Box\phi$ and a coupling $f(\phi)R$. In the convention DESI uses ([2411.12026](https://arxiv.org/abs/2411.12026), Sec. 4.2):

$$\epsilon=\frac{2(\alpha_M+\frac12\alpha_B)^2}{c_S^2\alpha},\qquad \alpha=\alpha_K+\tfrac32\alpha_B^2 .$$

Taken at face value, the claim becomes $2(\alpha_M+\frac12\alpha_B)^2\,|1-c_S^{-2}|<2.4\times10^{-7}\,c_S^2\alpha$. Three cases:

| Theory | $c_S$ | Result |
|---|---|---|
| Ordinary kinetic term plus $f(\phi)R$: the unscreened models now fitted to DESI, such as [2606.14014](https://arxiv.org/abs/2606.14014) and [2609.10133](https://arxiv.org/abs/2609.10133) | 1 | $\alpha_2=0$. No new limit. |
| Braiding, so $\alpha_B\ne-\alpha_M$ | Not 1 | Vainshtein screening. The Sun's screening radius is about 120 pc for order-one coefficients (my estimate; I didn't check tiny braiding) |
| General $P(X)$ plus $f(\phi)R$, so $\alpha_B=-\alpha_M$ | Not 1 | $\epsilon=\alpha_M^2/(2c_S^2\alpha)$. Fails below |

**Would DESI or Euclid use it?** No. In the last case, with $w=-0.9$, Cassini alone would already need $\alpha_M\lesssim2\times10^{-3}$ if nothing were screened. DESI's full-shape limit is $\alpha_{M0}<0.0445$ (95%, one parametrisation). Models with couplings that large have to rely on screening, and then neither local number applies. Tightening an already empty region changes nothing.

## (c) What spoils the limit

**The main problem (derivation mine, short algebra).** In $P(X)$ theories $c_S\neq1$ needs $P_{XX}\neq0$:

$$\frac{1}{c_S^2}-1=\frac{\dot\phi^2P_{XX}}{P_X}.$$

But $P_{XX}$ also makes the static equation $\nabla\!\cdot(P_X\nabla\phi)\propto\rho$ non-linear. Its first fractional correction has size

$$N=\left|\frac1{c_S^2}-1\right|\frac{(\nabla\phi)^2}{2\dot\phi^2}.$$

Now use $P_X\dot\phi^2=\rho_\phi+p_\phi$ and $P_X(\nabla\phi)^2=2\epsilon\,g^2/(8\pi G)$. The share $\epsilon$ cancels:

$$\boxed{\,N=|\alpha_2|\;\frac{g^2/8\pi G}{\rho_\phi+p_\phi}\,}$$

The linear formula holds only if $N\ll1$. **The medium's own $\rho+p$ must exceed $|\alpha_2|$ times the local gravitational energy density.** Solving the non-linear equation for two test functions $P$ matched the correction (NUMERICAL).

| Place | $g$, m/s² | Largest linear $\alpha_2$, dark energy ($w=-0.9$) |
|---|---|---|
| Sun's surface | 274 | $1\times10^{-24}$ |
| Earth's orbit | 0.0059 | $3\times10^{-15}$ |
| Galaxy's field at the Sun | $2\times10^{-10}$ | about 1 |

The solar-spin limit rests on the Sun's own gravity. It probes $2.4\times10^{-7}$, which is $10^{17}$ times above where the formula works. At that value the Sun's field turns non-linear about 100 au out. Dark matter's local density, 0.4 GeV/cm³, only raises the surface figure to $10^{-18}$, so $P(X)$ dark-matter fluids fail too.

Closer in, the scalar's gradient beats its cosmic drift, so it should mostly follow the Sun, not the cosmos. Strong suppression of $\alpha_2$ there is a **CONJECTURE**. I didn't compute it.

This is K-mouflage screening, which is **KNOWN**. We found no earlier example of the version with $\epsilon$ removed, but ran no separate search for it.

**Other checks**

- *Compton wavelength.* Fine for dark energy with mass near $H_0$.
- *Speed.* The expansion is in $w/c_S$, and the Sun moves at $1.2\times10^{-3}$ of light speed. It needs $c_S\gtrsim0.01$.
- *Milky Way.* Its field isn't enough to screen at the solar limit. It can tilt the local rest frame by $|\nabla\phi/\dot\phi|\approx3\times10^{-3}c$ at $\epsilon=10^{-5}$, more than the Sun's own motion. At $\epsilon=10^{-9}$ that falls to $3\times10^{-5}c$.
- *The solar limit.* It is weak-field, but assumes the Sun's spin was aligned at birth ([1307.2552](https://arxiv.org/abs/1307.2552), Sec. 1). [Iorio, 1210.3026](https://arxiv.org/abs/1210.3026) questions it and gets only about $10^{-5}$ from planets. Lunar ranging gives $(1.8\pm5.0)\times10^{-5}$.
- *The pulsar limit.* It is on a strong-field $\hat\alpha_2$. The authors say theories must allow for the difference, so it can't be read as $\epsilon$ directly.

**Where the claim survives.** Clock and aether theories with $\alpha_L\ne0$. There the wave speed comes from the clock's own stiffness, not from $P_{XX}$, and the 2024 paper says the usual non-linear terms can be ignored. Those limits are already published.

## Verdict

- **Formula:** KNOWN in the slow limit for one theory, implied more widely. With free $a$ and $c_S$, no earlier example found.
- **Dark-energy limit:** **dead**. Zero, screened, or already published, depending on the theory.
- **Useful?** Not to survey groups. The $N$ relation is a handy one-line test for anyone who quotes $\alpha_2$ for a fluid-like medium.

**Chance that a further round gives something specialists would use: 4 out of 100.**

**Best next calculation.** Compute $\alpha_2$ for a moving Sun inside the non-linear region of one $P(X)$ model. I wouldn't spend a round on it.

**What would change my mind.** A luminal theory with $\alpha_L=0$, $c_S\ne1$ and a scalar that stays linear at the Sun, or a survey paper that uses unscreened local limits with $c_S\ne1$.
