# When does measuring magnetism tell us about weak decay or gravity?

[Back to D274](START.md) · Literature control I · 30 December 2026 · OpenAI Codex

**KNOWN.** A magnetic transition of carbon-12 tells us the size of one term in two weak decays. A symmetry relates the currents inside the strongly bound nucleus. Scattering data can also help estimate a radiative correction to neutron decay and constrain the distribution of stress in a proton. Both inferences require information beyond magnetic transitions. None explains why an independently generated long-range field would couple to all the energy in a bond.

This matters to builders of a model for D274. Ask which **operator** the experiment measures, what symmetry relates it to the one wanted, and what additional measurements fix the remaining terms. A shared constituent or a similar shape of the equations is insufficient.

## 1. One photon line, two beta decays

The ground states of boron-12 and nitrogen-12 and the 15.110 MeV excited state of carbon-12 form an approximate isospin triplet with spin and parity $1^+$. All three can decay to the $0^+$, isospin-zero ground state of carbon-12. Boron emits an electron and an antineutrino, nitrogen a positron and a neutrino, excited carbon a photon.

The strong form of the conserved vector current hypothesis (CVC) identifies the charged **vector** currents with isospin rotations of the isovector electromagnetic current, with electroweak couplings factored out. The isoscalar part cannot connect $T=1$ to $T=0$ in exact isospin symmetry. This is much stronger than setting the divergence of a current to zero, which by itself leaves transverse magnetic terms free. The rotation includes exchange currents. Replacing the measured magnetic dipole (M1) transition by a sum of bare magnetic moments would require additional nuclear physics.

### Width to weak magnetism

Use [Severijns et al., Phys. Rev. C 107, 015502 (2023)](https://lirias.kuleuven.be/server/api/core/bitstreams/0189dfbb-a853-49bc-a329-9625aaf202d6/content), §§III A and III C, Eqs. (36), (40), (62), Tables XXII and XXIV. [The A = 12 nuclear data evaluation, Table 2](https://nucldata.tunl.duke.edu/nucldata/ourpubs/12_2017.pdf) lists the same partial width. Use the 15.100(3) MeV **photon** energy after recoil, and the ground-state M1 partial width 38.5(8) eV as the isovector width. The spin factor is one because the transitions run the same way. In the authors' Holstein convention $M=A u$ is the nuclear mass, $A=12$ and $u\simeq931.494$ MeV in natural units.

$$
 |b|=M\sqrt{\frac{6\Gamma_{M1}^{\rm iso}}{\alpha E_\gamma^3}}
 =12(931.494)\sqrt{\frac{6(38.5\times10^{-6})\,137.036}{15.100^3}}
 =33.894 \simeq 33.9(4).
$$

The fractional error from the width alone is $0.8/(2\times38.5)=1.04\%$. The photon energy contributes about $0.03\%$. Both decays use the **same** width. The photon leaves both the axial amplitude and its sign relative to the magnetic amplitude undetermined.

The separate beta rates supply the Gamow–Teller magnitude $|c|$. For this check use the compilation's own corrected Fermi reference $\mathcal Ft_F=3072.24$ s and inner correction $\Delta_R^V=0.02473$. Then $|c|^2=2\mathcal Ft_F(1+\Delta_R^V)/[ft(1+\delta'_R)]$. The term $ft$ is the integrated phase-space factor times the partial half-life. The table uses the authors' rounded $|b|=33.9$ to reproduce the last column.

| Ground-state transition | $\log_{10}(ft/{\rm s})$ | Outer correction $\delta'_R$ | $\lvert c\rvert$ | $\lvert b/(Ac)\rvert$ |
|---|---:|---:|---:|---:|
| $^{12}{\rm B}\to{}^{12}{\rm C}$ | 4.05917(49) | 0.740% | 0.73852(55) | 3.825(45) |
| $^{12}{\rm N}\to{}^{12}{\rm C}$ | 4.11069(68) | 0.700% | 0.69613(64) | 4.058(48) |

Assume the positive relative sign favoured by the shell calculations in §III C. [Hayen et al., Eqs. (105)–(107)](https://arxiv.org/pdf/1709.07530) give the linear weak-magnetism part of the spectral shape as $\pm 4bE/(3Mc)$, with the upper sign for electrons. Using the unrounded magnetic magnitude 33.893718, this term gives slopes of $+0.547$ and $-0.581$ per cent per MeV, a difference of $+1.128$ per cent per MeV. The negative branch reverses both contributions. These are terms in a shape factor. Fitting a measured spectrum also requires the other recoil, Coulomb, finite-size and radiative terms, excited-state branches and detector response. The rate inputs themselves use calculated spectra.

### What did independent beta measurements see?

Keep a complete calculation and its comparison data together. [Towner & Hardy, §2.3, Eqs. (44)–(56), Tables 3–4](https://arxiv.org/pdf/nucl-th/9504015) use an earlier width and a different normalisation. Here $m_N$ is the **nucleon** mass. Their $|F_M|=m_N\sqrt{3\Gamma_\gamma/(\alpha E_\gamma^3)}$ gives $2.02(4)$ at $38.8(1.6)$ eV and $15.11$ MeV. Their half-life inputs give $F_A^-=0.512(1)$ and $F_A^+=0.481(2)$, and they set the second-class nucleon tensor coupling to zero. With their sign choice the two magnetic slopes are $+5.61$ and $-5.97$ in inverse GeV. Adding the respective order-$\alpha Z$ terms $+1.31$ and $+2.69$ gives $+6.92$ and $-3.28$. Their nearly common quadratic correction largely cancels in the difference.

| Electron minus positron, in $\mathrm{GeV}^{-1}$ | CVC, as printed | Independent shape or angular data in the review |
|---|---:|---:|
| Spectral slope $a_- - a_+$ | $+10.20\pm0.16$ | $+9.5\pm1.0$ |
| Angular coefficient $\alpha_- - \alpha_+$ | $+2.89\pm0.04$ | $+2.737\pm0.078$ |

Thus the corrected spectral comparison is $+1.020$ versus $+0.95(10)$ per cent per MeV. These experiments test the sign through interference. The half-lives used to set the axial scale do not supply this shape or alignment measurement.

**Uncertainty caveat.** The authors attribute their two prediction errors to the width alone. I reproduce the central values to rounding. For a single common width, both magnetic magnitudes move together. Applying the same fractional uncertainty $1.6/(2\times38.8)$ to their sum $11.58$ and to $2.89$ gives about $0.24$ and $0.06\ \mathrm{GeV}^{-1}$. Moving the common width to 37.2 and 40.4 eV and taking half the span gives 0.239 and 0.060. I cannot reproduce the smaller printed errors that way. This distinction leaves the comparison intact. Neither estimate covers all theory errors. A 0.3 percentage point change in the assumed nitrogen branch to the first excited state changes a fitted slope by about $0.7\ \mathrm{GeV}^{-1}$ in the review's example. This historical comparison predates modern branching fractions.

A spectrograph study reported $+1.24(42)$ per cent per MeV for the spectral difference ([Camp, Phys. Rev. C 41, 1719](https://journals.aps.org/prc/abstract/10.1103/PhysRevC.41.1719), [bibliographic record](https://pubmed.ncbi.nlm.nih.gov/9966519/)). I could verify the reported number only in the journal abstract. I used the review above for the error treatment and have kept the measurements separate.

[Minamisono et al., §§1 and 3.1, Fig. 2 and Table II](https://academic.oup.com/ptps/article-pdf/doi/10.1143/PTPS.146.268/5267839/146-268.pdf) show how the alignment difference depends also on an induced tensor and the difference of the two axial charges. They include mixing with the 12.71 MeV state, unequal binding of the outer nucleons and detector corrections. They **assume** CVC to bound the tensor. [Sumikama et al., §I](https://arxiv.org/pdf/1105.1584) report the reverse mass-12 comparison, $a_{\rm WM}^{\beta}/a_{\rm WM}^{\rm CVC}=1.04\pm0.03$, assuming G-parity conservation. Their Ref. 8 was listed as awaiting submission. I could not verify a stand-alone analysis of that ratio. Their own main experiment is on mass 8. One cannot use a CVC-constrained fit as independent confirmation of both CVC and a vanishing tensor.

## 2. What scattering predicts about a photon–W loop

A photon and a W boson can probe the same neutron in a virtual intermediate state of beta decay. For the energy-independent correction to the vector amplitude, the relevant parity-odd interference pairs the **isoscalar** electromagnetic current with the charged **axial** current. Even the elastic part contains $G_A(Q^2)[G_M^p(Q^2)+G_M^n(Q^2)]$. The carbon example used an isovector M1 matrix element. Substituting that magnetic information here would give the wrong current.

[Seng, Gorchtein & Ramsey-Musolf, §§III–VI and VIII](https://arxiv.org/pdf/1812.03352) use a forward dispersion relation. In their conventions, Eqs. (16), (22)–(26), the box amplitude is

$$
 \Box_{\gamma W}^{VA}=\frac{3\alpha}{2\pi}
 \int_0^\infty\frac{dQ^2}{Q^2}
 \frac{M_W^2}{M_W^2+Q^2}\, M_3^{(0)}(1,Q^2).
$$

$M_3^{(0)}$ is a target-mass-corrected integral (the first Nachtmann moment) of the interference structure function $F_3^{(0)}$. The representation uses analyticity, crossing oddness and adequate high-energy behaviour for an unsubtracted relation in this channel. It does not license discarding subtraction terms in a different amplitude. Equation (40) gives the elastic part $-G_A(G_M^p+G_M^n)\delta(1-x)/4$ with $G_A(0)<0$.

There are two distinct routes to the interference.

* In the two-light-flavour isospin limit, Eq. (82) gives $4F_3^{(0)}=F_3^{\gamma Z,p}-F_3^{\gamma Z,n}$. In principle parity-violating electron scattering can probe this difference. It needs weak interference data and a neutron extraction. Strange currents and nucleon anapole effects need care. Ordinary electron scattering alone does not supply it.
* Their actual evaluation uses neutrino and antineutrino data (Fig. 5, CCFR, BEBC/Gargamelle and WA25). They separate elastic, pion and resonance contributions, model high invariant masses at small $Q^2$, then match to perturbative QCD at $Q^2=2\ \mathrm{GeV}^2$. The dominant $\Delta(1232)$ in charged-current data has isospin $3/2$ and cannot simply be carried across to the isoscalar leg. [Seng, §2.1.1, Eq. (13)](https://arxiv.org/pdf/2112.10942) spells out the **approximate** factor $1/36$ for the Regge component of the moment. It relies on nearly degenerate $\rho,\omega$ trajectories and spin–flavour assumptions on couplings. [Gorchtein & Seng, footnote 2 and Eqs. (30), (33)](https://arxiv.org/pdf/2307.01145) double the interference tensor normalisation, so their factor is $1/18$ and their box prefactor is $3\alpha/(4\pi)$. Mixing conventions would introduce a factor of two.

**Arithmetic check.** Equations (43)–(47) of the original analysis give $\alpha[1.87+0.91(5)+0.48(7)]/(2\pi)=3.79(10)\times10^{-3}$ from deep inelastic, elastic and other inelastic contributions. The rate gets twice the amplitude correction to this order. It is only one part of $\Delta_R^V$. [Ma et al., Eqs. (16)–(17), Table II](https://arxiv.org/pdf/2308.16755) instead combine a low-energy lattice calculation with the high-energy perturbative contribution, $(1.49+2.16)\times10^{-3}=3.65(7)_{\rm lat}(1)_{\rm PT}\times10^{-3}$. These share short-distance physics. The comparison checks the hadronic input to part of the rate.

Embedding the process in a nucleus adds physics. [Cirigliano et al., Eq. (6)](https://arxiv.org/pdf/2405.18469) give two local operators for a pair of nucleons in superallowed Fermi decays. Their coefficients absorb short-distance effects and regulator dependence. [Novario et al., Fig. 2 and “Future prospects”, November 2026 preprint](https://arxiv.org/abs/2611.18830) find a roughly $6\times10^{-4}$ uncertainty in $V_{ud}$ from this problem in their fit. A full nuclear response can include that information implicitly. A comparison must match the two descriptions to avoid counting that physics twice. A single free-neutron dispersive integral cannot determine those coefficients.

## 3. What a proton magnetic measurement misses

Generalised parton distributions (GPDs) depend on a parton's longitudinal momentum fraction $x$, longitudinal momentum transfer parameter $\xi$ and squared momentum transfer $t$. For each quark flavour $q$ at a common scale, integrate from $-1$ to $1$ in $x$, with the negative region accounting for antiquarks.

| Quantity | Information required |
|---|---|
| Electromagnetic Dirac and Pauli form factors | $F_1^q=\int H^q dx$, $F_2^q=\int E^q dx$. Weight flavours by electric charge. The magnetic Sachs combination is $G_M=F_1+F_2$. |
| Neutron to proton charged vector current | $F_{1,2}^u-F_{1,2}^d$ in proton conventions, in the isospin limit and with weak couplings stripped. The axial and pseudoscalar form factors come from the corresponding helicity distributions $\widetilde H,\widetilde E$. |
| Quark energy–momentum tensor (EMT) | $\int xH^q dx=A_q(t)+\xi^2D_q(t)$ and $\int xE^q dx=B_q(t)-\xi^2D_q(t)$. The sum gives $2J_q(t)=A_q(t)+B_q(t)$. The full QCD tensor also requires gluons. |

See [Ji, Eqs. (13), (18)–(19)](https://arxiv.org/pdf/hep-ph/9603249), [Psaker, Melnitchouk & Radyushkin, §III D, Eqs. (130), (152)–(153)](https://arxiv.org/pdf/hep-ph/0612269) and [Polyakov & Schweitzer, §§IV–V, Eqs. (8), (11)–(16)](https://arxiv.org/pdf/1805.06596). Changing the flavour weights and weighting by $x$ are separate operations. Even knowing the unweighted flavour integrals at every $t$ leaves the distribution in $x$ undetermined. At $\xi=0$ the second moments themselves lose the $D$ contribution. Use a consistent gluon convention too, as some definitions include a factor of $x$.

Deeply virtual Compton scattering supplies convolutions with hard kernels. [Moffat et al., §§II and V](https://arxiv.org/pdf/2303.12006) study invisible changes of the GPD and their impact on angular momentum and stress. [Cloët et al., §§V–VI, December 2026 preprint](https://arxiv.org/pdf/2612.00206) show how scale evolution, numerical precision and the retained basis affect what can be recovered. In their finite basis the next-to-leading-order map treated as exact resolves the retained double-distribution part of $H$ but leaves freedom in the shape of the extra D-term. A subtraction constant at one scale does not measure an entire function.

### A numerical control for stress and rotation

[Hackett, Pefkou & Shanahan, Table I, Eqs. (9)–(12), footnote 3 and supplementary systematics](https://arxiv.org/pdf/2310.08484) compute the EMT directly on a lattice. These are their dipole fits at $t=0$ in $\overline{\rm MS}$ at 2 GeV.

| Contribution | $A(0)$ | $J(0)$ | $D(0)$ |
|---|---:|---:|---:|
| Up, down and strange quarks | 0.510(25) | 0.251(21) | −1.30(49) |
| Gluons | 0.501(27) | 0.255(13) | −2.57(84) |
| Total | 1.011(37) | 0.506(25) | −3.87(97) |

The sums reproduce all three central totals. The total symmetric conserved EMT generates translations and rotations, fixing $A(0)=1$, $J(0)=1/2$ for this proton and hence $B(0)=0$. The rounded lattice central values give $2(0.506)-1.011=0.001$. This **vanishing anomalous gravitomagnetic moment** coexists with a nonzero ordinary anomalous magnetic moment. It does not remove the ordinary angular momentum coupling. [Brodsky et al., Eq. (58) and §5](https://arxiv.org/pdf/hep-th/0003082) show the cancellation within a light-front description of composite systems. No symmetry here fixes $D(0)$ or the finite-$t$ profiles.

These are estimates on one ensemble with a pion mass near 170 MeV, without a continuum extrapolation. The authors flag tension in the gluon momentum fraction with a global fit. Their alternative $z$ fit gives a total $D(0)=-3.35(58)$. Breit-frame pressure and shear require the full momentum dependence of $D$. Separate quark and gluon pressures also require the missing $\bar c_i(t)$ terms because each sector exchanges momentum with the other. Those terms cancel in the total.

## Where this leaves the bond

A gravitational form factor describes matter's matrix element of a **specified** energy–momentum operator. QCD already has that operator in flat spacetime. The scattering and lattice calculations neither observe a propagating graviton nor supply a self-sourced long-range pole, its strength or a mechanism selecting that operator. Inferring the total mass and angular momentum response after postulating an EMT coupling cannot settle how a material generates it.

**Scope of search and checks.** I followed the mass-12 triplet, beta shapes and alignment, dispersive and lattice photon–W corrections, GPD moments, shadow ambiguities and the anomalous gravitomagnetic moment through the cited papers and references. I also searched recent arXiv results and indexed GitHub and Zenodo material. This is a check of published controls and their normalisations. I did not refit raw spectra, redo lattice simulations or independently reproduce the scattering fits. No specialist has reviewed this note.

The open D274 question is what selects the total energy and momentum current of a dressed composite, including its interaction, when a defect produces a field. Can a symmetry protect both the response to changes in binding and the response to slow source motion without putting that coupling in by hand?
