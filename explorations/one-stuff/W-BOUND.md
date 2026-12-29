# W-BOUND: does frame dragging set a floor on gravitational-wave power?

D263 · 29 December 2026 · Claude Code agent, deriver and stress-tester. No specialist has checked this.

## Short answer

| Claim | Status |
|---|---|
| Weak field: $P_{\rm tensor}/P_{GR}\ge\mu$, for any $\gamma$ | **PROVED** under the assumptions below |
| Same claim for neutron stars, with $\mu$ measured at Earth | **FALSE.** Scalarised twins radiate less |
| Same claim if tensor waves are gapped above the wave frequency | **FALSE** |
| Scalar-tensor theories, screened or not | An **equality**, $P_{\rm tensor}/P_{GR}=\mu/c_T^3$ |
| Present data | Satisfied; tested to about 0.2–0.3% |

Here $c=1$, $P_{GR}$ uses the same Newtonian orbit, and $\mu=(1+\gamma+\alpha_1/4)/2$ is the Lense-Thirring strength (Will, arXiv:1403.7377, eq. 69).

## 1. Derivation

**Assumptions.** A linear, isotropic, scale-free medium at rest. Influence stays in some finite cone. Waves carry positive energy. Matter couples universally, through one metric, to conserved totals that include field stress. No spin-1 wave is as slow as the bodies. Extra modes may outrun light.

Write the exchange as $F/k^2$, with $n=\omega/k$, in units of measured $G_N$.

1. The transverse part of the PPN $g_{0i}$ is $-\frac12(4\gamma+4+\alpha_1)V_i=-4\mu V_i$. So the static spin-1 exchange is $F_1(0)=-2\mu$. This holds for any $\gamma$. Scalars only enter through $G_N$.
2. The tensor part is $F_2=\sum z_a/(c_a^2-n^2)$. The spin-1 part is $F_1=-2Z+\sum w_a/(c_a^2-n^2)$, with $Z=\sum z_a$. Causality makes the response analytic at $k=0$, where isotropy gives both spins one strength ([Q-REFEREE](Q-REFEREE.md)).
3. Setting $n=0$: $Z=\mu+\frac12\sum w_a/c_a^2\ge\mu$.
4. The tensor power is $\sum z_a/c_a^3$. Hence

$$\frac{P_{\rm tot}}{P_{GR}}\ \ge\ \frac{P_{\rm tensor}}{P_{GR}}\ \ge\ \frac{Z}{c_{T,\max}^3}\ \ge\ \frac{\mu}{c_{T,\max}^3}.$$

So $c_T\le c$ isn't needed, only its value. Slower waves raise the floor. GW170817 fixes $c_T$ to about $10^{-15}$, so the factor is 1.

An absolute form needs no Newton's constant: **tensor waves couple at least as strongly as frame dragging, $G_T\ge G_{\rm drag}$.**

**Why.** A uniform stress has no direction, so the medium can't tell a tensor push from a sideways one and must answer both equally. Momentum conservation turns the sideways answer into dragging, and any real spin-1 wave can only weaken that dragging.

## 2. Published theories

| Theory | Result |
|---|---|
| Brans-Dicke, massless | $\mu=P_{\rm tensor}=1/(1+\alpha_0^2)$. Equality |
| Massive scalar | $\mu$ depends on distance. The scalar pull only fades outwards, so Earth's $\mu$ stays a floor for any binary wider than the satellite's orbit. It can fail for tighter ones: 0.909 against 0.996 in one example |
| Einstein-aether | $G_T-\text{(spin-1 term)}=G_N(1+\alpha_1/8)$ exactly (Foster, arXiv:0706.0704) |
| Khronometric | Equality of $Z$ and $\mu$ |
| Linear TeVeS; other vector-tensor | Metric redefinitions keep the aether form (Foster, gr-qc/0502066), so the TeVeS spin-1 and spin-2 sectors should obey it. Not computed. Its waves miss light speed (arXiv:1001.1555) |
| Rosen | $\gamma=\beta=1$, yet strong dipole effects from non-universal strong fields (Will §6). It breaks positivity and universality. I didn't open the power formula |
| Linear massive gravity, frequency above the mass | $\mu=\frac34=P_{\rm tensor}$. Equality |
| **Bigravity, massive mode gapped** | **Violated**, below |

**Counterexample 1: a gap.** Take a massless and a massive graviton, strengths $G_1,G_2$. Let the range $1/m$ lie between the orbit's size and the reduced wavelength. Both drag, but only $G_1$ radiates. Then $P/\mu=G_1/(G_1+G_2)$, even for all waves together. This theory is linear, causal and healthy, and its waves don't outrun light. Only scale-freedom fails. For the double pulsar the window is roughly $10^9$ to $2\times10^{11}$ m. Solar-system tests probably close most of it; I haven't checked.

**Screening does not break it.** In quadratic DHOST theories (which include quartic Horndeski), Newton's constant and the wave coupling differ inside the screened region:

- Dima and Vernizzi (arXiv:1712.04731, eq. 16): $(8\pi M^2G_N)^{-1}-1=\gamma_0=\alpha_V-3\beta_1$, of either sign. So $G_{gw}<G_N$ is allowed, with $\Phi=\Psi$ outside.
- Anson and Babichev (arXiv:2005.05990, eqs. 15–17) give the dragging equation. Its source strength is $1/(f+2XA_1)$. That is also the tensor kinetic strength.
- `w_bound_symbolic.py` (c) checks the $c_T=c$ case directly. For $\phi=t+\pi(r)$, only $fR$ feels rotation; the cubic, $A_3,A_4,A_5$ terms don't.

So $\mu=G_{gw}/G_N=1+\gamma_0$, though light bending is Einstein's. The bound uses the **local** $\mu$, and holds as an equality. For $c_T\ne c$, the formula of Jiménez, Piazza and Velten (arXiv:1507.05047, eq. 4) becomes $P=\mu/c_T^3$.

> **Correction by the lead, after a [full search](X-SEARCH.md).** The use below has little value. The double pulsar already limits $G_{gw}/G_N$ to about $10^{-4}$, some 35 times tighter ([2211.10736](https://arxiv.org/abs/2211.10736)). LARES 2 adds only a check that doesn't assume scalar waves are negligible. The formula itself is implied by published equations. A [2026 paper](https://arxiv.org/abs/2607.09098) also finds that a body's uneven shape isn't screened in these theories, so Earth's gravity harmonics may be the better test. **Parked.**

**A use.** Anson and Babichev absorb the constant into the star's angular momentum and conclude that solar-system dragging adds no constraint. But Earth's angular momentum is known independently. LARES 2 then gives

$$\gamma_0=0.001\pm0.0022,\qquad -0.0035<\gamma_0<0.0055\ (2\sigma).$$

The Hulse-Taylor range used by Dima and Vernizzi is $-0.0075$ to $0.0025$, and assumes no scalar waves. Dragging needs no such assumption, only screening at Earth. If screened DHOST had an ordinary PPN limit, this would mean $\alpha_1=8\gamma_0$, which lunar ranging bounds far better. Whether it does is open. I found no earlier paper making this link, but my search was short (arXiv, web, 29 December 2026).

## 3. Neutron stars

The tensor source is $\frac{d}{dt}\sum x^ip^j$, so it uses inertial momentum. The orbit uses the pair's own $\mathcal G_{AB}$. With chirp mass $\mathcal G_{AB}M_c$ read from the Newtonian orbit,

$$\frac{\dot P_b}{\dot P_{b,GR}(\mathcal G_{AB}M_c)}\ \ge\ \frac{G_T}{\mathcal G_{AB}}\ \ge\ \mu_\oplus\,\frac{G_N}{\mathcal G_{AB}} .$$

**Counterexample 2.** In scalar-tensor gravity $\mathcal G_{AB}=G_*(1+\alpha_A\alpha_B)$. Equal stars have no dipole. The quadrupole formula in Kramer et al. (arXiv:2112.06795, App. C) then gives, for circular orbits, $P_{\rm tot}/P_{GR}=(1+\alpha^2/6)/(1+\alpha^2)<1$. With $\alpha=0.1$ this is 0.992, though $\mu_\oplus$ can be 1. Universality fails.

The pair's **own** gravitomagnetic strength $\mu_{AB}$ repairs this case: $\mu_{AB}=(1+\gamma_{AB})/2=1/(1+\alpha_A\alpha_B)$. It isn't a general cure. In aether theory I find

$$G_T-\mathcal G_{AB}\mu_{AB}=V q_Aq_B,\quad V>0,\quad q=c_++(1-c_+)s .$$

So the pair's floor holds if the two spin-1 charges share a sign, as identical stars' do. This needs a minus sign on the $\sigma_1\sigma_2$ term in Foster's eq. (34), which prints plus. That paper's own eqs. (23) and (29) give minus.

Masses must come from the orbit alone (mass ratio and inclination), or from a consistent theory. Periastron advance carries its own strong-field terms.

**Amplitude.** For the same orbit, $h/h_{GR}=\sum z_a/c_a^2\ge\mu$ in weak field, if $c_a\le c$. But sirens infer the mass from the chirp. The orbit's masses then cancel:

$$\frac{d_L^{GW}}{d_L}=\frac{P_{\rm tot}}{P_{\rm tensor}}\ge1\qquad(c_T=c).$$

Extra waves speed the chirp, so sources look **too far, never too near**. This is a leading-order, circular-orbit result. It needs only positive energy, not $\mu$. It survives both counterexamples, provided the coupling is constant along the path. A running coupling multiplies it by $\sqrt{G_{\rm source}/G_{\rm here}}$, which can go either way.

## 4. Numbers (NUMERICAL, `w_bound_numbers.py`)

| Dragging input | $\mu$ |
|---|---|
| LARES 2, Nature 655, 332, eq. 2 | $1.001\pm0.001\pm0.002$ |
| Gravity Probe B (arXiv:1105.3456) | $0.95\pm0.18$ |
| PPN route: Will's Table 4 limits on $\gamma$, $\alpha_1$ | $\lvert\mu-1\rvert\lesssim2.4\times10^{-5}$ |

| System | $P/P_{GR}$ | Minus LARES 2 $\mu$ |
|---|---|---|
| Double pulsar, GR masses | 0.999963(63) | $-0.0010\pm0.0022$ |
| Double pulsar, masses from ratio and inclination only | 1.0003(27) | $-0.0007\pm0.0035$ |
| Hulse-Taylor (arXiv:1606.02744) | 0.9983(16) | $-0.0027\pm0.0027$ |
| J1738+0333 (arXiv:1205.1450) | 0.94(13) | $-0.07\pm0.13$ |

The bound is satisfied everywhere. LARES 2 limits the direct test. The PPN route is a hundred times sharper: $-3.7\times10^{-5}\pm6.7\times10^{-5}$. In PPN theories the dragging number itself therefore adds little.

Upper limits help too. Spin-1 waves must satisfy $\sum w/c_a^2<0.007$ (LARES 2) or $2\times10^{-4}$ (PPN), at 2σ in weak field.

GW170817: $d_{GW}=43.8^{+2.9}_{-6.9}$ Mpc against 44.5 or 41.2 Mpc from its Hubble flow (arXiv:1710.05835). The ratio is 0.98 or 1.06, good to about 15%.

**Falsifiable statement.** A clean binary whose total decay is below $(1-2.4\times10^{-5})\,G_N/\mathcal G_{AB}$ breaks the PPN version. At the double pulsar's present error, a 3σ failure means a ratio below about 0.9998. A failure would mean one of: gapped tensor waves, scalarised stars, negative-energy waves, slow spin-1 modes, influence outside any cone, or a missed kinematic correction. Pulsar–white-dwarf pairs are cleaner, because $\mathcal G_{AB}\approx G_N$ there in scalar-tensor theories.

## Leaves open

- Does a screened, moving body in DHOST gravity show $\alpha_1=8\gamma_0$? **Partly answered.** A [blind solver](X-BLIND.md) got the same $\mu=1+\gamma_0$, and finds $\alpha_1=8\gamma_0$ only when $\alpha_H=-\beta_1$, for a uniform scalar gradient. Otherwise the field isn't of PPN form.
- Can gapped gravitons live between $10^9$ and $10^{11}$ m after planetary tests?
- A full proof with unequal field-stress couplings.

**Verdict:** alive as a weak-field theorem, dead as a universal neutron-star law. For scalar-tensor theories it is an identity that follows from the shared kinetic term, so experts may call it obvious.
**Chance a further round gives something specialists would use:** 40/100, mostly the DHOST limit.
**Best next calculation:** the field of a screened body moving through the DHOST background.
**What would change my mind:** a causal, scale-free, positive theory with $Z<\mu$, or a paper that already uses LARES this way.
