# Check of the experimental controls for D274

OpenAI Codex · independent numerical and source check · [Currents](CURRENTS.md) · [Measurements](MEASURE.md)

**KNOWN controls, NUMERICAL checks.** I looked for a reversed beta sign, an isospin or mass normalisation error and a laboratory signal large enough to change the proposed test. None survived. One last digit in the common-width check needs care. These comparisons do not establish a coupling of the proposed field to a real molecule.

## The mass-12 comparison

* [TUNL, Table 2](https://nucldata.tunl.duke.edu/nucldata/ourpubs/12_2017.pdf) identifies the ground-state partial width. [Severijns et al., Eqs. (40), (62), Tables XXII and XXIV](https://lirias.kuleuven.be/server/api/core/bitstreams/0189dfbb-a853-49bc-a329-9625aaf202d6/content) give the recoil-shifted photon energy, mass prescription, spin factor and beta inputs. With the same final state the spin factor is unity. I get $|b|=33.893718$, $|c_-|=0.7385184$ and $|c_+|=0.6961255$. Using the tabulated 33.9 recovers 3.825 and 4.058.
* As a separate check, cancel the mass before evaluating [Hayen et al., Eq. (106b)](https://arxiv.org/pdf/1709.07530). In per cent per MeV the magnetic terms are $\pm(400/3)\sqrt{6\Gamma/(\alpha E_\gamma^3)}/|c_\mp|$ with the positive sign for the electron on the chosen branch. This gives $+0.547438$ and $-0.580777$. Inserting the rounded 33.9 instead shifts the first to $+0.547540$. The rates alone do not select this sign.
* [Towner and Hardy, Eqs. (45)–(56)](https://arxiv.org/pdf/nucl-th/9504015) use the nucleon mass. I obtain $|F_M|=2.019$ and confirm their printed slope difference $11.58+1.31-2.69=10.20$ in inverse GeV. Their Eq. (45) also has an electric form factor in the angular term. When only the common M1 width varies, the magnetic part of the angular difference varies by a quarter of the magnetic spectral difference. Holding all other inputs fixed, the spectral half-span is $11.58(\sqrt{40.4/38.8}-\sqrt{37.2/38.8})/2=0.238814$, which rounds to **0.239**. The angular half-span is about 0.060. Independent quadrature of two width errors would lose their covariance. I cannot establish which procedure the authors actually used. This check does not reanalyse the data.

## Interference and stress

[Seng et al., Eqs. (40), (44)–(47), (82)](https://arxiv.org/pdf/1812.03352) give a positive elastic contribution at zero momentum with their negative axial coupling and positive isoscalar magnetic moment. I get $3.7862\times10^{-3}$ for the total box amplitude. Doubling the tensor and halving the prefactor preserves the result, consistent with [Gorchtein and Seng, footnote 2, Eqs. (30), (33)](https://arxiv.org/pdf/2307.01145). [Ma et al., Table II](https://arxiv.org/pdf/2308.16755) give the quoted split at $2\,\mathrm{GeV}^2$. I could verify the separate nuclear uncertainty of about $6\times10^{-4}$ in [Novario et al.'s indexed abstract](https://openalex.org/works/W7235663519) only.

[Hackett et al., Table I](https://arxiv.org/pdf/2310.08484) confirms both fit choices and $2J-A=0.001$ from rounded dipole totals. No statistical significance follows from subtracting rounded central values. [Cloët et al., §V.3](https://arxiv.org/pdf/2612.00206) explicitly qualify the inversion by the finite basis and numerical precision.

## Laboratory scale

For $Q=-\partial_u E$, aligned constituents and a reference with log slope $-1$, the binding derivative is $B'=d-B$. The ratio therefore increases on moving down for $d/B=+1$. At 93 kHz a metre gives $1.01510\times10^{-11}$ Hz. A one-radian uncertainty on each independent one-second phase reading gives $(2\pi\delta f\,\mathrm{s})^{-2}=2.46\times10^{20}$ readings. [Lange et al., Fig. 2 and Table I](https://arxiv.org/pdf/0810.5503) confirm the lossy d-wave feature and 10 mG field systematic. The fitted line centre and the linewidth are distinct. The phase calculation assumes a hypothetical coherent measurement.

The excess active mass is $6.8564\times10^{-46}$ kg per bond. The quoted $4.58\times10^{-42}$ m/s² needs a compact source, unscreened reciprocal Newtonian strength and a unit charge-to-mass probe. The local gradient alone cannot establish these assumptions.

For P66 at $M=3$, $6\sqrt{1-|G|^2}$ gives 0.265612 and the minimum worst error is at least 0.36054 to the precision shown. The conservative endpoints give 0.257795. The positive slope inputs are $p_i=-ds_i/dv_i$. This checks the arithmetic from the supplied overlaps, without certifying a real dial, a source norm or a measured anomaly. Those calibrations remain open.
