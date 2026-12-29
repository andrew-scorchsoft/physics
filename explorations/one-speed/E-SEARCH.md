# Route E: can shared speed and gravity's gauge rule emerge at long distances?

D268 · 29 December 2026 · Claude Code agent, searcher (route E). No specialist has checked this.

**Answer.** Matter speeds can converge, but slowly unless strongly coupled. Gravity doesn't help. A photon phase survives small breaks. We found no proof of this for a graviton with $\omega=ck$, and the time part of gravity's rule is the weak point.

## 1. Matter only

**Limits.** From the [January 2026 SME tables](https://arxiv.org/abs/0801.0287) (Tables D11 and D20). Each assumes other species behave normally.

| Pair | Size of limit |
|---|---|
| Electron and photon | $6\times10^{-21}$ on one side, $9\times10^{-16}$ on the other |
| Proton and photon | $6\times10^{-20}$, one side |
| Proton and electron | $\pm10^{-21}$ |
| Gravitational waves and light | $-3\times10^{-15}$ to $+7\times10^{-16}$ ([1710.05834](https://arxiv.org/abs/1710.05834), eq. 1; assumes emission within 10 s) |
| Gravity slower than matter | $2\times10^{-15}$, or $2\times10^{-19}$ if the cosmic rays are extragalactic ([hep-ph/0106220](https://arxiv.org/abs/hep-ph/0106220), abstract) |

**Rates.**
- *Weak coupling.* The mismatch falls only as a power of a logarithm. [Anber and Donoghue](https://arxiv.org/abs/1102.0789), section 7, need $\log(\Lambda/m_e)\sim10^{13}$. [Iengo, Russo and Serone](https://arxiv.org/abs/0906.3477) agree for Lifshitz theories.
- *Strong coupling.* A power law, $\eta\propto(\mu/M)^{\theta}$. [Bednik, Pujolàs and Sibiryakov](https://arxiv.org/abs/1305.0011), section 1, give the reason: near a relativistic fixed point, spin-2 operators other than the energy-momentum tensor are irrelevant. Their Lifshitz flows have $\delta c\sim(\Lambda/\Lambda_*)^{2\alpha}$ with $\alpha\lesssim0.35$; the best case is two powers. [Kharuk and Sibiryakov](https://arxiv.org/abs/1505.04130) estimate a floor near $10^{-22}$. [Baggioli and others](https://arxiv.org/abs/2407.11552), section 3, raise the exponent $\kappa$ to 1 to 2.
- *Supersymmetry.* It forbids the bad terms below dimension five ([hep-ph/0404271](https://arxiv.org/abs/hep-ph/0404271)), but must break somewhere.
- *Many species.* [Roy, Juričić and Herbut](https://arxiv.org/abs/1510.07650) (electron materials) and [Zeng, August 2026](https://arxiv.org/abs/2608.15661) (Yukawa networks) find a common final velocity at one loop.

**Flow needed** (arithmetic, from the Planck energy down to 1 TeV, 16.1 powers of ten):

| Start | $10^{-15}$ | $10^{-20}$ | $10^{-22}$ |
|---|---|---|---|
| 1 | $\theta=0.93$ | 1.24 | 1.37 |
| $10^{-3}$ | 0.75 | 1.06 | 1.18 |

So a small start saves little.

**The gap for gravity.** The energy-momentum tensor itself stays exactly marginal. Alone, it only rescales time. If the graviton has its own speed, that rescaling isn't free. Bednik and others conclude that Lorentz invariance "does not emerge in this sector". [Pospelov and Shang](https://arxiv.org/abs/1010.5249), section 6, see "no good arguments" for equal matter and graviton speeds. KNOWN.

## 2. Gauge symmetry

**Photons.** [Hastings and Wen](https://arxiv.org/abs/cond-mat/0503554) argue that no local perturbation breaks the emergent gauge rule. [Pace and Wen](https://arxiv.org/abs/2301.05261) recast it as exact emergent higher-form symmetry.

**Gravitons on lattices.**
- [Xu](https://arxiv.org/abs/cond-mat/0602443), and [Xu and Hořava](https://arxiv.org/abs/1003.0009): stable phases, but $\omega\propto k^2$ or $k^3$. They say a local theory with $\omega\propto k$ "is still unavailable".
- [Gu and Wen](https://arxiv.org/abs/0907.1203): the $k^3$ model is controlled. For the $\omega\propto k$ model they say "our result ... is not reliable".
- [Rasmussen and Jermyn](https://arxiv.org/abs/1703.04772): exactly stable, "provided that the low-energy subspace enforces the gauge constraints". That proviso is the question. We found nothing later that settles it.

**Time reparametrisations.** Here gravity differs from light. The lowest-order local energy with exact spatial gauge symmetry, for $h_{ij}=\psi(\delta_{ij}-\hat k_i\hat k_j)$, is
$$V=-\tfrac12k^2\psi^2+4Uk^4\psi^2,\qquad V_{TT}=+\tfrac14k^2h_{TT}^2 .$$
The $U$ term is the energy penalty $U(R^{(1)})^2$ for breaking the scalar (time) constraint. It loses at long distances. With kinetic energy $E_{ij}^2-\kappa E^2$, the scalar is unstable for $\kappa<\frac12$, a ghost for $\kappa>\frac12$, and has energy unbounded below at the relativistic value $\frac12$. A penalty that works for photons therefore fails here, for every finite $U$, below $k^2=1/(8U)$. PROVED at quadratic level only (checked by diagonalising all six components). KNOWN: [Blas, Pujolàs and Sibiryakov](https://arxiv.org/abs/1007.3503), eq. 3.4. Strong lattice effects could still gap the scalar. Gu and Wen argue this but don't show it.

**Extra mode?** Yes, in the known continuum theories. The stable version lets the time-slicing vary in space. It has a gapless third mode, the khronon (same paper, eq. 5.7). So the theory "cannot flow to GR".

**Beyond linear order.** [Marolf](https://arxiv.org/abs/1409.2509) argues that gravity with universal coupling to energy can't emerge from a system with ordinary local operators, on a lattice or not, unless bulk dynamics freezes. He exempts linear gravitons and Hořava gravity. [Barceló and others](https://arxiv.org/abs/2108.06582) say emergent gauge rules evade this, but assume Lorentz invariance first.

**Higher-form symmetry.** [Hofman and Mathys](https://arxiv.org/abs/2205.12272) treat the linear graviton as a gapless phase. [Hull and others](https://arxiv.org/abs/2409.00178) note that Einstein's non-linear terms break those symmetries. [Etezad-Razavi and others, 23 December 2026](https://arxiv.org/abs/2612.39790) (abstract read) recover them for soft gravitons.

## 3. Does gravity pull matter speeds together?

Asked already, at one loop or in truncations.

- **[Burgess and others, 2002](https://arxiv.org/abs/hep-ph/0201082)**, eqs. 32 to 36, de Donder gauge. With graviton speed $1+\epsilon$, photon speed doesn't shift. A fermion shifts by $-\tfrac{56}{3}m^2\lambda_4\epsilon$, with $\lambda_4=\frac{G}{8\pi}\log(\Lambda^2/\mu^2)$. The sign is *away* from the graviton's speed. For a top quark it is about $10^{-34}\epsilon$ per unit of log.
- **[Knorr, 2018](https://arxiv.org/abs/1810.07971)**: breaking inside gravity grows towards long distances, by a factor of order one, then stops because $G k^2$ dies.
- **[Eichhorn, Platania and Schiffer](https://arxiv.org/abs/1911.10066)**, eq. 13. Setting gravity's own breaking to zero there, we get $\beta_\zeta=-\frac{1.75}{\pi}g\,\zeta$ at zero cosmological constant. So exact gravity makes a photon mismatch *grow*. We didn't see them remark on it.
- **Caution.** [Wang and Saueressig, 10 December 2026](https://arxiv.org/abs/2612.16537) show that some Lorentz-breaking flows come from the choice of field variables.
- [Coates and others](https://arxiv.org/abs/1805.10299): Hořava gravity splits matter speeds by a power of the cutoff.

**Our check** ([e_loop.py](e_loop.py), and [e_quad.py](e_quad.py) for section 2; NUMERICAL, plus the same sum by hand in one gauge). One scalar with $\frac12\sqrt g\,(g^{\mu\nu}+\zeta N^{\mu\nu})\partial_\mu\phi\,\partial_\nu\phi$, exact Einstein gravity, one loop, cutoff $\Lambda$. The change is $\delta\zeta=a\,\zeta\,\frac{2G\Lambda^2}{\pi}$.

| Frame held fixed as | $a$, de Donder | Range over 8 gauges |
|---|---|---|
| upper-index vector | $-1.75$ | $-2.5$ to $-1.25$ |
| lower-index vector | $+1.75$ | $+1.25$ to $+2.75$ |
| unit normal | $-0.75$ | $-1.75$ to $-0.23$ |

The sign depends on how the frame is frozen. It's a cutoff effect, not an observable.

**A ceiling.** Below gravity's cutoff the total pull is $\int g\,d\ln k\sim G\Lambda^2/2\lesssim1$. More species strengthen the pull but lower the cutoff. So weakly coupled gravity can change a mismatch by a factor of order one, never $10^{-17}$. This is an estimate, not a proof. The escape is a long strongly coupled stretch above the Planck energy. There the published signs point the wrong way.

## Known and open

| Question | Status |
|---|---|
| Matter speeds converge: logarithm if weak, power law if strong | KNOWN (the second in holographic models) |
| Strong matter also fixes the graviton's speed | KNOWN not to, in the models studied |
| Weak gravity equalises matter speeds | FALSE as a general one-loop claim |
| Photon, and $k^2$ or $k^3$ graviton, phases survive small breaks | KNOWN (published arguments) |
| $\omega\propto k$ graviton phase, two modes, local lattice | Open since 2009 |
| Soft penalty for the time constraint | Fails at quadratic level |
| Full non-linear emergence | Excluded, under Marolf's assumptions |

**Can the "dynamics" half be posed as a calculation?** Yes, as this: *can a local lattice model with exact spatial constraints gap the scalar while two $\omega\propto k$ modes stay gapless?*

**Not opened:** Chadha and Nielsen (1983); Foerster, Nielsen and Ninomiya (1980); O4b gravitational-wave tests. **Searched:** arXiv, INSPIRE citing lists for nine key papers, web, and Zenodo public records, whose hits we judged by title only.

**Leaves open.** Does anything short of full spacetime gauge symmetry tie the graviton's speed to a strongly coupled matter sector's?

**Verdict.** Known, mostly negative. The lead's second guess holds up. One narrow part is alive.
**Chance a further round helps specialists:** 12 out of 100.
**Best next calculation.** Take Gu and Wen's $\omega\propto k$ model at small size. Test by exact diagonalisation or a variational state whether the scalar gaps, or condenses at $k^2\sim1/(8U)$.
**What would change my mind.** A controlled lattice phase with $\omega\propto k$ and no third mode; or a gauge-independent, on-shell pull that is attractive and strong over many powers of ten.
