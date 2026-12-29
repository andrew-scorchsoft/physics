# Route G: gravity from a relativistic medium

D263 · 29 December 2026 · Claude Code agent, route G. No specialist has checked this.

**Answer.** The class is dead at linear order, and that is **KNOWN**. If matter couples to a true Lorentz-covariant tensor operator of a positive system, the massless graviton share is exactly zero. Light then bends by at most 3/4 of Einstein's amount, against a measurement good to about one part in 100,000. The one way out inside the class is a response that is already nonlinear around every body tested. We add one set of limits for any positive mixture of ranges, and a map of where they stop working.

Scripts: [`g_algebra.py`](g_algebra.py), [`g_bounds.py`](g_bounds.py).

## 1. What follows from positivity

**Inputs:** flat space, Lorentz-invariant vacuum, positive norms, matter coupled as $\tfrac12 O_{\mu\nu}T^{\mu\nu}$ with $T$ conserved, linear response. The medium can interact strongly. Between separated bodies, contact terms and the spin-1 part drop out. The exchange is

$$\int d\mu^2\,\frac{\rho_2(\mu^2)\,(T\!\cdot\!T'-\tfrac13 TT')+\rho_0(\mu^2)\,TT'}{p^2+\mu^2}+\frac{\rho_g\,(T\!\cdot\!T'-\tfrac12TT')}{p^2},\qquad \rho_i\ge0 .$$

Let $f_g,f_2,f_0$ be the shares of the static force, so $f_g+f_2+f_0=1$, at distances well inside every range that counts.

| Quantity | Result | Status |
|---|---|---|
| Static masses | Always attract. The effective $G$ never grows with distance | KNOWN: [Brustein, Dvali and Veneziano](https://arxiv.org/abs/0907.5516), eq. 12 |
| Light bending | $x=f_g+\tfrac34f_2$, so $1-\gamma=\tfrac12f_2+2f_0\ge0$ | Exact algebra. The 3/4 is KNOWN: [Dvali, Gabadadze and Porrati](https://arxiv.org/abs/hep-th/0002190), eq. 25 |
| Frame dragging | Einstein's sign, and $\mu=x$ | Exact algebra |
| Waves from a slow circular binary, ranges beyond the wavelength | Power $=f_g+\tfrac{19}{24}f_2+\tfrac16f_0$ of Einstein's | Exact algebra. The underlying 19/18 is in [Poddar et al.](https://arxiv.org/abs/2105.13335), eq. 2.34 |
| Equal energy, different insides | Same far field at leading order, since stresses integrate to zero in a steady body | KNOWN |

So $x\le3/4$ for everything except the massless part. A covariant medium passes the sign test that a settling medium with a rest frame fails in [D259](../same-mass-clocks/THEOREM.md), and then fails on size.

## 2. The massless part cannot be there at all

**KNOWN.** A state $|k,\pm2\rangle$ is unchanged by null rotations. A symmetric tensor of helicity $\pm2$ is not. So $\langle0|O_{\mu\nu}|k,\pm2\rangle=0$. Only $k_\mu k_\nu$ and $\eta_{\mu\nu}$ survive (checked in the script). [Guo, 2607.21621v6](https://arxiv.org/abs/2607.21621) (15 December 2026), Theorem 2.3 and Proposition B.1, proves it for the stress tensor's whole spectral measure, without assuming particle states, and credits Weinberg for the particle version.

Weinberg–Witten is different: it concerns the energy the graviton *carries*, not the operator matter *couples to*. [Jenkins](https://arxiv.org/abs/0904.0453), section III, lists the ways round Weinberg–Witten.

**The tail has a ceiling (PROVED here, short).** The vacuum correlator of $O_{00}$ contains $\tfrac23\rho_2\,|p|^4/\mu^4$. The other spins add positive terms, so nothing cancels it. A finite correlator needs $\int_0 d\mu^2\,\rho_2/\mu^4<\infty$ (Guo, eq. 2.39, states this for the stress tensor). Then

$$r^5V_2(r)\propto\int d\mu^2\,\frac{\rho_2}{\mu^4}(\mu r)^4e^{-\mu r}\to0$$

by dominated convergence. So a gapless covariant medium has a spin-2 force whose potential falls faster than $1/r^5$ at long range. A $1/r$ spin-2 force can only be temporary, from weight peaked at nonzero $\mu$. Only a scalar can give $1/r$ for ever.

- **Conformal media.** A traceless spin-2 operator needs dimension at least 4 ([Grinstein, Intriligator and Rothstein](https://arxiv.org/abs/0801.1140), eq. 1.3), which gives $1/r^7$ or steeper. So conformal "ungravity" can't supply $1/r$ either. [Goldberg and Nath](https://arxiv.org/abs/0706.3898) say so with a weaker bound, $d_U>3$.
- **DGP continua.** These have $1/r$ and then $1/r^2$, which breaks the ceiling. Their brane field is a gauge potential, not a covariant operator, so there is no clash.

## 3. Limits on everything except the massless graviton

Now allow a massless graviton plus any positive medium. No weight can cancel another, so single-range limits become limits on any mixture. A linear program maximises the total extra strength over all mixtures of spin 2 and spin 0. All limits are 95%, with a flat prior on the allowed side.

| Data | Spin-2 share | Spin-0 share |
|---|---|---|
| Cassini, $\gamma-1=(2.1\pm2.3)\times10^{-5}$ | $6.7\times10^{-5}$ | $1.7\times10^{-5}$ |
| LARES 2, $\mu=1.001\pm0.001\pm0.002$ | 0.015 | 0.004 |
| [Double pulsar](https://arxiv.org/abs/2112.06795) wave power, $0.999963(63)$ | about $7\times10^{-4}$ | about $2\times10^{-4}$ |
| [Lens ESO 325-G004](https://arxiv.org/abs/1806.08300), $\gamma=0.97\pm0.09$ | 0.39 | 0.10 |

The pulsar row is an estimate, with masses held fixed and strong self-gravity ignored. Cassini alone puts a medium with no massless part ($\gamma\le\tfrac12$) about 20,000 standard errors out.

| Range of the extra force | Largest total share, any mixture | Set by |
|---|---|---|
| $10^8$ to $10^9$ m | $2\times10^{-11}$ | Moon |
| $10^9$ to $10^{11}$ m | $9\times10^{-10}$ | Moon, inner planets |
| $10^{11}$ to $10^{13}$ m | $4\times10^{-9}$ | Mars |
| $10^{13}$ to $2\times10^{15}$ m | $1.3\times10^{-4}$ without using Cassini | Mars |
| Longer, **if response is linear** | $6.7\times10^{-5}$ | Cassini |

Inputs: a [lunar workshop slide](https://ilrs.dgfi.tum.de/lw23/docs/presentations/S03/S03-03_LLR-ILRS-WS2023JM_Jurgen_presentation.pdf) with $\alpha=(-3.7\pm4.5)\times10^{-12}$ at 400,000 km, and extra perihelion advances from [Pitjeva and Pitjev](https://arxiv.org/abs/1306.3043), Table 4. We take those errors at face value. A proper ephemeris refit could loosen the limits. In the laboratory, a share of order one is still allowed below $38.6\ \mu$m ([Lee et al.](https://arxiv.org/abs/2002.11761)).

**Closest earlier work.** For one massive mode in bimetric gravity, [Hohmann](https://arxiv.org/abs/1701.07700), section VI, turned Cassini into an exclusion region. [Högås and Mörtsell](https://arxiv.org/abs/2101.08795), section 4, and [Lüben et al.](https://arxiv.org/abs/1812.08686) added screening and galaxies. We found no earlier limit for an arbitrary spin-2 plus spin-0 mixture (arXiv, web and Zenodo searches, 29 December 2026).

## 4. The loopholes

| Loophole | Verdict |
|---|---|
| Contact terms | Act only where bodies overlap. They don't help |
| Continuum instead of a mass | Doesn't help. [Dvali, Hofmann and Khoury](https://arxiv.org/abs/hep-th/0703027), after eq. 8, say the objection applies to each mass in the spectrum |
| Large nonlinear response (Vainshtein) | **Open.** [Dvali 2006](https://arxiv.org/abs/hep-th/0610013), section 4, already says any such theory must be strongly coupled in the solar system or is ruled out |
| $O_{\mu\nu}$ defined only up to a gauge change | **Open.** This is Einstein's route. Matter then carries the charge of a constraint |
| No Lorentz invariance | Leaves this class. D259's sign theorems then apply |

**How far the nonlinear loophole reaches.** The $1/\mu^4$ in section 2 is also its source: once $T$ stops being exactly conserved because of the field itself, those terms no longer drop out (heuristic here, worked out by Dvali). In the best-behaved known case, response is linear only outside $r_V=(r_g\lambda^2)^{1/3}$.

| Test | Linear only for ranges below |
|---|---|
| Cassini's ray | $7\times10^{11}$ m |
| Mars's orbit | $2\times10^{15}$ m, or 0.065 parsec |
| ESO 325-G004 at 2 kpc (our mass estimate, $1.5\times10^{11}$ Suns) | 0.75 Mpc |

So Cassini's limit is not safe exactly where it is needed. For a range as long as the horizon, linear response needs a mean density below about the critical density. No bound object qualifies. Only gentle cosmological structure does, and there a screened spin-2 share $s$ gives extra growth $s/3$ and no extra lensing. That follows from Högås and Mörtsell, eqs. 4.2a and 4.2b. [DESI with other data](https://arxiv.org/abs/2411.12026) gives $\mu_0=0.05\pm0.22$, which allows even $s=1$ (rough, since the time dependence may differ).

Two further checks don't close it:

- **Moon.** For a DGP-type medium, the formula of [Dvali, Gruzinov and Zaldarriaga](https://arxiv.org/abs/hep-ph/0212069) (eqs. 13 and 14) and the lunar value above give a crossover beyond about 0.6 Gpc. The horizon is near 4.4 Gpc.
- **Scattering positivity.** [Bellazzini et al.](https://arxiv.org/abs/1710.02539) conclude that ghost-free massive gravity fails near or below the Moon's distance. [De Rham, Melville and Tolley](https://arxiv.org/abs/1710.09611) reply that the bounds only lower the cutoff and don't rule it out.

## 5. What is left

"A relativistic medium passes only if it contains an exactly massless helicity-2 state" is **too loose in one way and too strong in another**. A covariant operator can't reach such a state even if the medium has one. And a light massive state isn't excluded if every tested body is screened. A better statement:

> In a positive, Lorentz-invariant system, either matter couples to a tensor defined only up to a gauge change, or linear response has failed around every body used to test light bending.

**To derive.** Why the coupling has that redundancy. D259 reached the same constraint from the other side. The other branch needs the medium's three-point function, because the two-point function can't decide it. [Betzios, Kiritsis and Niarchos](https://arxiv.org/abs/2010.04729), sections 1.2 and 7, name this as open for hidden theories, along with the light scalar partner.

**To measure.** The screened share $s$ for ranges longer than 0.065 parsec. A 95% limit of $s<0.1$ needs growth measured to about $\pm0.02$ in $\mu_0$, roughly ten times better than now.

**Not opened:** van Dam and Veltman, Zakharov, Weinberg (1964), Weinberg and Witten.

## Verdict

**Known.** Dead at linear order. The two survivors are Einstein's constraint and strong nonlinearity.

**Chance that a further round gives a result specialists would use: 12 out of 100.**

**Best next calculation.** Take a solvable large-$N$ medium with a light spin-2 pole. Compute its three-point function and ask whether the nonlinear terms screen or anti-screen the extra 1/3 pull. If positivity fixes that sign as anti-screening, the last branch inside the class closes.

**What would change our mind.** A covariant positive medium shown to screen, or $\gamma>1$ confirmed at long range.
