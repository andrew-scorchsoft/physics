# Route H: what one medium would get slightly wrong

D263 · 29 December 2026 · Claude Code agent, observational fingerprints. No specialist has checked this.

> **Correction by the lead, after a [prior search](H2-PRIOR.md).** The text below is kept as first written.
>
> - "Every medium that adds one massless scalar wave" is **FALSE**. The boxed ratio fails for theories with extra derivative couplings ($\alpha_H$ or $\beta_1$ not zero), including a healthy one. It holds only for a minimal, linear scalar wave.
> - Part of it is **KNOWN**: [Cheng, Luty, Mukohyama and Thaler](https://arxiv.org/abs/hep-th/0603010) (eq. 4.17) have $\alpha_2$ as share over $c_S^2$ for one theory, with the solar-spin limit.
> - The suggested limit on slow, unscreened dark energy is **dead**. In $P(X)$ models, the term that slows the waves also makes the field non-linear near the Sun, so the linear formula doesn't apply there. The unscreened models we found being fitted to data have $c_S=1$, where $\alpha_2=0$.

**Short answer.** Two relations survive the free parameters. The better one ties three measurable numbers together and holds for every medium that adds one massless scalar wave to Einstein's gravity. Its core is already published for Einstein-aether theory. No unexplained signal in our list fits. This doesn't meet the bar for a breakthrough.

Scripts: [h_scalar_speed.py](h_scalar_speed.py), [h_bounds.py](h_bounds.py). I used published limits only and opened no dataset.

## The list

$L$ is the medium's scale. "Mine" marks a conversion I did.

| Deviation | Best limit opened | What it means for the medium |
|---|---|---|
| Energy cost of breaking the constraint, so an extra gapped force | Range below 38.6 µm at gravity's strength ([2002.11761](https://arxiv.org/abs/2002.11761)) | Gap above $5\times10^{-3}$ eV (mine) |
| Graviton dispersion, $\omega^2=k^2+Ak^4$ | $A$ from $-620$ to $190$ eV$^{-2}$, 90% ([2603.19020](https://arxiv.org/abs/2603.19020), Table 5) | $L\gtrsim0.04$ to $0.07$ eV (mine). Very weak |
| Graviton speed against light | $-3\times10^{-15}$ to $7\times10^{-16}$ ([1710.05834](https://arxiv.org/abs/1710.05834)) | Must be built in at $L$. Ordinary matter below $L$ shifts it by only about $10^{-33}$ (mine, dimension counting), so it can't repair a mismatch |
| Gravitational Cherenkov loss | $c-c_g<2\times10^{-15}c$, or $2\times10^{-19}c$ if the cosmic rays are extragalactic ([hep-ph/0106220](https://arxiv.org/abs/hep-ph/0106220)) | Gravitons can't be slower. Applies to scalar waves too, but weakens as their coupling falls |
| Different light cones by species | Photon against electron: $-6\times10^{-21}<\kappa<6\times10^{-20}$, 98% ([2106.01012](https://arxiv.org/abs/2106.01012), Eq. 9; [2303.05849](https://arxiv.org/abs/2303.05849)) | See the next row |
| Loops spreading the violation | Percent level if untuned ([Collins et al., gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053)) | $\alpha/\pi$ is $4\times10^{16}$ times too big. $L$ doesn't help |
| Matter's own dispersion | Crab nebula: $L>2\times10^{16}$ GeV for coefficient 1 ([1207.0670](https://arxiv.org/abs/1207.0670)). Photon timing: $7\times10^{11}$ GeV ([2402.06009](https://arxiv.org/abs/2402.06009)) | See relation 2 |
| Extra polarisations and preferred frame | $\hat\alpha_1=-0.4^{+3.7}_{-3.1}\times10^{-5}$, $\lvert\hat\alpha_2\rvert<1.6\times10^{-9}$, 95%, pulsars; $\lvert\alpha_2\rvert<2.4\times10^{-7}$, Sun ([1307.2552](https://arxiv.org/abs/1307.2552)) | See relation 1 |
| Dephasing | $\Gamma_0\le1.17\times10^{-15}$ eV for neutrinos ([2308.00105](https://arxiv.org/abs/2308.00105)) | No link to $L$ without choosing a noise spectrum |
| Changing $G$ | $(-5.0\pm9.6)\times10^{-15}$ a year ([2012.12032](https://arxiv.org/abs/2012.12032)) | $\lvert d\ln G/d\ln a\rvert<3.5\times10^{-4}$, two sigma (mine). A medium that dilutes with expansion is excluded unless $G$ ignores density |
| Falling that depends on composition | $(-1.5\pm2.3\pm1.5)\times10^{-15}$, titanium against platinum ([2209.15487](https://arxiv.org/abs/2209.15487)) | Universal coupling must hold at this level |

Newer results may exist. I didn't run a full search on every row.

## Relation 1: strength, preferred frame and speed

**Assumptions.** Gravitons move at light speed. Matter falls in one metric. Fields are weak and unscreened. The medium adds one massless scalar wave of speed $c_S$ (light = 1). It carries a share $\epsilon$ of static attraction, and is sourced by $T^{00}+a\,T^{ii}$ with $a$ free.

**Result (PROVED at first order in $\epsilon$; short algebra).** Matching to Will's two-body form gives

$$\gamma-1=(a-1)\epsilon,\qquad \alpha_1=-4(1+a)\epsilon,\qquad \alpha_2=-\epsilon\left(1-\frac1{c_S^2}\right).$$

Both unknown couplings drop out:

$$\boxed{\;\frac{8\,\alpha_2}{\alpha_1+4(\gamma-1)}=1-\frac1{c_S^2}\;}$$

*Proof.* A moving mass has source $m[1+(\tfrac12+a)v^2]$. The scalar kernel $4\pi/(k^2-\omega^2/c_S^2)$ adds $\epsilon Gm_1m_2[\mathbf v_1\!\cdot\!\mathbf v_2-(n\cdot v_1)(n\cdot v_2)]/(2c_S^2r)$. Subtract Einstein's Lagrangian, rescaled to the measured $G$, and read off the coefficients of $v_1^2$, $\mathbf v_1\!\cdot\!\mathbf v_2$ and $(n\cdot v_1)(n\cdot v_2)$. $\square$

**Checks.**

- Matching the metric instead of the Lagrangian gives the same answer.
- Brans-Dicke ($a=-1$, $c_S=1$) gives $\alpha_1=\alpha_2=0$, as it should.
- The published formulas for Einstein-aether theory ([gr-qc/0509083](https://arxiv.org/abs/gr-qc/0509083)) and khronometric gravity ([1105.5149](https://arxiv.org/abs/1105.5149), Eq. 46) obey it *exactly* in their couplings once tensor waves move at light speed. When they don't, it fails.

**Why it works.** Add a preferred clock to Einstein's theory and solve for the clock. What remains is a force between $\rho+3p$ and $\rho+3p$, with a pole at $c_S$. This follows from $\nabla^2n-\dot K=4\pi G(T^{00}+T^{ii})$, checked symbolically. So $a=1$ is forced, light bends correctly, and frame dragging drops by exactly $\epsilon$. The clock part behaves like the settling medium of [D259](../same-mass-clocks/).

**What is known.** For Einstein-aether theory it is **KNOWN**: [Schumacher et al., 2304.06801](https://arxiv.org/abs/2304.06801), Eq. 5.23, writes $c_S^2=\alpha_1/(\alpha_1-8\alpha_2)$, and Eq. 5.26 adds the nucleosynthesis limit. The zero at $c_S=1$ is in [1104.3579](https://arxiv.org/abs/1104.3579). We found no earlier example of the version with $\gamma$ and any coupling $a$. That search was arXiv abstracts, INSPIRE titles of 50 recent papers citing Foster and Jacobson, Zenodo and two web searches, on 29 December 2026. Some arXiv queries were refused. It is not a full search.

**Several waves.** Shares add. If all are healthy ($\epsilon_n\ge0$) and none is slower than light, then

$$\alpha_1+4(\gamma-1)\;\le\;8\alpha_2\;\le\;0 .$$

**What today's limits then say (mine).**

- *Any speed, any $a$.* $\epsilon<1.7\times10^{-5}$ (95%, flat prior on $\epsilon\ge0$) with the pulsar $\hat\alpha_1$, or $3.1\times10^{-5}$ with the lunar value. Both use Cassini's $\gamma-1=(2.1\pm2.3)\times10^{-5}$ ([Will, 1403.7377](https://arxiv.org/abs/1403.7377)). D259 had the first number for a medium that doesn't mix with the metric. The aether and clock theories mix, and obey it too.
- *Speed not close to light.* $\epsilon<1.6\times10^{-9}/\lvert1-c_S^{-2}\rvert$. For $c_S\gg1$ that is $1.6\times10^{-9}$, and $\lvert\alpha_1+4(\gamma-1)\rvert<1.3\times10^{-8}$. This is about 3,000 times below direct limits on $\alpha_1$.
- *The loophole.* A share of $5\times10^{-6}$ needs $\lvert c_S-1\rvert<1.6\times10^{-4}$.
- *Slow scalars.* Dark energy with $c_S=0.1$ that couples to matter and isn't screened gets $\epsilon<2.4\times10^{-9}$ from the Sun alone. Cassini gives about $10^{-5}$. This needs its own search before anyone relies on it.

## Relation 2: the medium's scale cancels

Suppose matter and gravity share one scale $L$. Matter bends its dispersion by $\eta k^4/L^2$, and graviton loops split the speeds of different species by $\Delta c\approx C L^2/(24\pi^2M_P^2)$. Pospelov and Shang ([1010.5249](https://arxiv.org/abs/1010.5249), Eq. 59) computed this for a photon and a scalar, up to a logarithm. Multiply:

$$\Delta c\times\frac{\eta}{L^2}=\frac{C\,\eta}{24\pi^2M_P^2}.$$

| | Product, GeV$^{-2}$ |
|---|---|
| Expected | $7\times10^{-40}\,C\eta$ |
| Allowed (Crab times air showers) | $1.5\times10^{-52}$ |

The gap is $5\times10^{12}$, whatever $L$ is. A bigger $L$ hides the dispersion but worsens the loops. So matter made from the same medium needs $C\eta\lesssim2\times10^{-13}$: a symmetry, or tuning. **This is an estimate, not a prediction.** $C$ can be cancelled by hand, and I carried it from a photon-scalar pair to photon-electron. The clash of scales is KNOWN in kind ([1207.0670](https://arxiv.org/abs/1207.0670) uses strong coupling instead of loops).

## A third idea that failed

If gravity comes entirely from matter's vacuum loops, the graviton's speed is a weighted mean of the species' speeds. With textbook weights the Standard Model gives scalars 4, fermions 45 and vectors $-48$, which sum to 1. The weights are huge, cancel, and change with the cutoff. **CONJECTURE at best, with no usable number.**

## Do any logged anomalies fit?

No. I read all 17 entries.

- A11 (star speeds leaning to one side of the sky) is a 0.9% effect. The largest allowed preferred-frame term is about $5\times10^{-11}$. Its ordinary cause is also identified.
- A17 (pulsar distances) has a known error-bar explanation.
- The rest have no link to two or more rows above.

## Forecast to freeze (lead's decision)

If a non-zero $\alpha_2$ and a non-zero $\alpha_1+4(\gamma-1)$ are both found, their ratio $8\alpha_2/[\alpha_1+4(\gamma-1)]$ must lie between 0 and 1. It then gives the speed of a scalar gravitational wave with nothing left to fit. A ratio outside that range excludes every healthy scalar-only medium with $c_S\ge1$. A medium that also settles around momentum can reach 4.

For now this can't be passed, only failed, because every input is consistent with zero.

## Free parameters

- **Free:** $\epsilon$, $a$, $c_S$, $L$, $\eta$, $C$ and all noise strengths.
- **Not covered:** screening, massive waves, sources beyond $T^{00}$ and $T^{ii}$, solids, media that set a separate light cone for matter (see [1507.00568](https://arxiv.org/abs/1507.00568)), and strong damping.
- Pulsar $\hat\alpha$ values are strong-field. I treat them as weak-field ones. All assume the microwave background is the rest frame.
- Relation 1 needs source speeds well below $c_S$.

## Verdict

**Alive as a small tool, dead as a discovery channel.** The generic fingerprints give limits, not a signal. Relation 1 would let builders of emergent or dark-energy models turn $(\gamma,\alpha_1,\alpha_2)$ into a share and a speed.

**Chance that a further round gives something specialists would use: 25 out of 100.**

**Best next calculation.** Take unscreened dark energy with sound speed below light, coupled to matter. Work out $\alpha_2$ on its real background, including the flow of the field past the Sun. Then see whether the solar limit really beats Cassini. Search for it first.

**What would change my mind.** A published general formula would kill it. So would a healthy scalar medium with light-speed gravitons that breaks the boxed relation. A measured non-zero $\alpha_1$, $\alpha_2$ or $\gamma-1$ would raise it sharply.
