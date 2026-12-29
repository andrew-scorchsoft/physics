# Route D: can the vacuum's own jitter make gravity?

D263 · 29 December 2026 · Claude Code agent, route D (vacuum jitter). No specialist has checked this, and no second agent has refereed it.
Scripts: `d_counting.py` (2 s), `d_ghost.py` (5 s), `d_qtheory.py` (30 s).

> **Correction by the lead, after a [referee's report](D-REFEREE.md).** The text below is kept as first written.
>
> - **Ghost lemma:** sound, but "keeping Newton's law forces a ghost" misleads, because every one-vector case tested was already sick. It is largely implied: the authors themselves call the one-vector version "most likely, pathological" ([1204.5085](https://arxiv.org/abs/1204.5085), section I), and [0912.0481](https://arxiv.org/abs/0912.0481) has the general flat-space argument. It doesn't cover their final model ([1109.4915](https://arxiv.org/abs/1109.4915)).
> - **Dark-energy fit:** a second, separate code gives $\Delta\chi^2=+380$ (we had $+378$), and $+15.8$ with BAO alone (we had $+15.5$). The paper's own extension at $\zeta=1$ is still worse by 55, so 378 is only the simplest case.

**Short answer.** Jitter can set the *size* of gravity only after a metric and its symmetry are put in by hand. The finite versions we built need about 60 new fields, and the rules don't fix whether gravity attracts. A self-tuning vacuum fits Einstein's frame dragging only because Einstein's equations are an input. Three sharper results:

1. In one class of self-tuning vacuum, made of growing vector fields, keeping Newton's law forces a ghost (PROVED, with the assumptions below).
2. The one q-theory dark-energy model with no free shape is excluded by DESI plus the CMB, $\Delta\chi^2=+378$ (NUMERICAL).
3. In the one strongly coupled case where the cutoff really drops out, $\rho_{\rm vac}G^2\approx-0.015$. Observation needs about $10^{-123}$.

## 1. If all of $1/G$ is induced, what survives without the cutoff?

**The count is KNOWN.** One loop gives $1/G=\frac{\Lambda^2}{12\pi}K$ with $K=n_{\rm scalar}+n_{\rm Weyl}-4n_{\rm vector}$, minimal scalars. [Volovik, 2202.12743, Eq. 1](https://arxiv.org/pdf/2202.12743) has it, and notes $1/G$ can vanish or go negative. For the known particles $K=+1$, or $+4$ with three right-handed neutrinos ([Kulkarni, October 2026](https://www.mdpi.com/2624-960X/8/4/109), has $+4$; a GitHub page, `induced-gravity-count`, has both).

**A trap for the idea.** With three right-handed neutrinos and a conformal Higgs, $K=0$ but the quartic vacuum energy stays. That is backwards. [Boyle & Turok, 2110.06258, Eq. 17](https://arxiv.org/pdf/2110.06258) cancel the quartic term by adding 36 dimension-zero scalars. Those scalars also feed $1/G$. NUMERICAL: $K=+36$ with a covariant cutoff on the operator, $+144$ with a cutoff on energy. So the leading vacuum energy cancels and gravity attracts. But [Cline & Hell, 2603.05683](https://arxiv.org/pdf/2603.05683) argue that the cancellation needs a ghost, and particle masses bring vacuum energy back.

**If the metric fluctuates too**, [Donà, Eichhorn & Percacci, 1311.2898, Eq. 35](https://arxiv.org/pdf/1311.2898) replace $K$ by $K-46$. Fully induced gravity ($1/G=0$ at the cutoff) then needs $K>46$. Their fixed point needs $K<46$. In that approximation the two ideas exclude each other.

**The finite version.** [Visser, gr-qc/0204062, §§5–6](https://arxiv.org/pdf/gr-qc/0204062) and [Frolov & Fursaev, hep-th/9607104, Eqs. 2.4–2.11](https://arxiv.org/pdf/hep-th/9607104) demand that every divergence cancels. (We use Frolov–Fursaev's sign for $1/G$, checked on a sphere.) For minimal coupling the conditions simplify:

$$n_S=n_W=2n_V,\qquad \sum_S m^2=\sum_V m^2=\tfrac12\sum_W m^2,\qquad \mathrm{str}\,m^4=0,$$
$$\frac{12\pi}{G}=\sum_S m^2\ln m^2-3\sum_V m^2\ln m^2+\sum_W m^2\ln m^2 .$$

$W$ means two-component fermions. Counts are before symmetry breaking. PROVED: two lines of algebra from their conditions.

| Test on known particles | Result |
|---|---|
| $\sum_S,\ \sum_V,\ \tfrac12\sum_W$ of $m^2$ | 15,675; 21,234; 89,433 GeV². They should be equal |
| Quartic and $m^4$ rules | Fail. KNOWN: [Visser, 1808.04583](https://arxiv.org/pdf/1808.04583) (at least 69 new bosonic states), [Ejlli, 1709.04677](https://arxiv.org/pdf/1709.04677), [Kamenshchik et al., 1604.02371](https://arxiv.org/pdf/1604.02371) |
| Least new content (adding the $1/G$ count) | 11 new vectors and 42 new real scalars |
| Known particles' share of the finite $1/G$ | $10^{-35}$ |

*Does it name particles?* No. Free scalar–curvature couplings loosen it further.
- We built two explicit spectra that meet every rule and have zero one-loop vacuum energy. One adds 63 heavy fields and attracts, with masses $9\times10^{18}$ to $8\times10^{19}$ GeV. The other adds 59 and **repels**.
- One hint died. $n_W=48$ gives $n_V=24$, exactly SU(5)'s number. But three heavy neutrinos and twelve equal heavy vectors cannot give $\mathrm{str}\,m^4=0$ (PROVED: bosons reach at most $0.3125\,(\sum_W m^2)^2$, fermions at least $0.667$).
- $\mathrm{str}\,m^4\ln m^2=0$ must hold to about one part in $10^{120}$.

**A calculable cutoff-free case.** In a theory whose only scale comes from strong coupling, the Adler–Zee formula fixes both numbers. [Donoghue & Menezes, 1712.04468, Eqs. 43–44](https://arxiv.org/pdf/1712.04468) get $1/16\pi G=0.0095\pm0.0030$ GeV² and $\Lambda=-0.0034$ GeV⁴ for QCD. So $\rho G^2\approx-0.015$ (range $-0.009$ to $-0.032$), whatever the overall scale. At the real $G$ that is Planck-sized and *negative*.

## 2. Can a self-tuning medium do that and still be Einstein?

| Version | Vacuum energy | Frame dragging, tensor waves | What is input |
|---|---|---|---|
| Four-form $q$ ([0907.4887](https://arxiv.org/pdf/0907.4887)) | Zero for one value of $\mu$, a "fine-tuning problem of the integration constant" | Einstein's | Einstein term, metric, $\mu$ |
| Same, with particle creation ([1601.00601](https://arxiv.org/pdf/1601.00601)) | Reaches zero from a range of starts | As above | As above, and the creation rate |
| Scalar damping ([1810.12336](https://arxiv.org/pdf/1810.12336)) | Small, not zero, from a "hierarchy of couplings" | Not checked here | Einstein term |
| One growing vector | Tunes itself | Wrong Newton law and waves ([Rubakov & Tinyakov, hep-ph/9906239](https://arxiv.org/pdf/hep-ph/9906239)) | Einstein term, preferred frame |
| Two growing vectors ([1107.0961](https://arxiv.org/pdf/1107.0961)) | Tunes itself | Newton's law restored; waves, [1705.04897](https://arxiv.org/pdf/1705.04897) | Same. **Ghost, below** |
| Vacuum crystal ([1812.07046](https://arxiv.org/pdf/1812.07046)) | Zero in equilibrium | Not derived | Metric theory |
| Sequestering, unimodular | Constant part drops out | Einstein's for local sources ([1706.04778, Eq. 12](https://arxiv.org/pdf/1706.04778); [2207.08499](https://arxiv.org/pdf/2207.08499)) | Einstein term, global constraint or fixed volume |

The zero-pressure argument survives, but as a separate module. The four-form has no rest frame and no waves of its own, so D259's wrong-sign theorem doesn't touch it. **We found no single medium that derives both.** In superfluids the Einstein term exists, but flow energy swamps it ([Volovik, gr-qc/0005091, §I.H](https://arxiv.org/pdf/gr-qc/0005091)).

**Lemma (PROVED, short wavelengths, classical).** Take $L=\epsilon(Q_1,\dots,Q_N)$ plus Einstein, $Q_n^2=A_{n\,\mu;\nu}A_n^{\mu;\nu}$, with $\epsilon$ smooth and growing time components $A_n$ that cancel an arbitrary $\Lambda$. Assume $Q_n$ tends to constants, or $\epsilon$ depends only on ratios of the $Q_n$ at late times (the two published cases). If the late shift in Newton's constant stays bounded, a transverse vector mode is a ghost.

*Proof.* Let $\xi_n=\epsilon_{,Q_n}/2Q_n$.
- For a transverse wave, $\delta(Q_n^2)$ has no first-order part, so second derivatives of $\epsilon$ drop out. The quadratic term is
$$\xi_n\Big[-\dot c_n^2+(\partial_zc_n)^2-A_n\,\partial_zc_n\,\partial_zh_{0x}+\tfrac12A_n^2(\partial_zh_{0x})^2\Big].$$
- $h_{0x}$ has no time derivative, here or in Einstein's action, so the kinetic matrix is $-\mathrm{diag}(\xi_n)$.
- Newton's constant shifts by $\sum\xi_nA_n^2$ (1705.04897, Eq. 4.29). $A_n$ grows without limit.
- If the $\xi_n$ have both signs, one mode is a ghost. If not, a bounded sum means every $\xi_nA_n^2$ is bounded, so $\epsilon$ tends to a stationary value. Those values form a set of measure zero, so they cannot match an arbitrary $\Lambda$. $\square$

Eliminating $c_n$ leaves $\tfrac14\xi_nA_n^2(\partial h_{0x})^2$. So frame dragging shifts by the same sum. The authors left unitarity open (1107.0961, §II). We found no earlier version in the titles of papers citing 1107.0961, 1109.4915 or hep-ph/9906239 (INSPIRE), a keyword search of the closest four, or three arXiv searches, on 29 December 2026. A full search is still needed.

## 3. What can dark-energy data test?

Perfect equilibrium predicts *zero* dark energy. Two versions add some.
- **Electroweak remnant** ([0905.1919](https://arxiv.org/pdf/0905.1919)): $\rho\sim E_{\rm ew}^8/E_{\rm P}^4$, constant, $w=-1$. DESI's hint of evolution counts against it.
- **Gluon condensate** ([1005.2885](https://arxiv.org/pdf/1005.2885)): $f(R)=R-|R|^{1/2}/L_0$, no vacuum energy. $w_X=-0.66$ now, approaching $-1$ from above.

Tested on [DESI DR2, 2503.14738](https://arxiv.org/pdf/2503.14738), Table IV and Eqs. A1–A2.

| Model | $\chi^2$, BAO + CMB prior | BAO alone, free ruler |
|---|---|---|
| $\Lambda$CDM | 15.1 | 10.6 |
| $w_0w_a$ | 7.0 | – |
| Gluon $\lvert R\rvert^{1/2}$, as many parameters as $\Lambda$CDM | **392.7** | 26.1 |

Checks: the code reproduces the author's four numbers (0.917, −0.662, 0.523, 0.7259) and DESI's $\Delta\chi^2=-8.0$. Three starts agree. It leans on the CMB and a standard early universe. Its fifth force also reaches about 1,400 Mpc with $f_{R0}=-0.225$. DESI's growth limits, for a similar model, are 18 Mpc and $2.6\times10^{-5}$ ([2604.26915](https://arxiv.org/pdf/2604.26915)).

A [2014 thesis (Alavirad)](https://inspirehep.net/files/5d26b710fbd94ccd5abe77459cb24519) found this model viable with WMAP-era data but failing local tests. This kills one term, not q-theory's cancellation. Neither version crosses $w=-1$, as DESI prefers.

## 4. Equal-energy test, inputs and what is left open

Equal-energy bodies agree, because one $G$ serves all. They also share $1/r$, light bending, frame dragging and waves at $c$, all by input. **Input:** metric and its symmetry, light cone, universal coupling, no bare term, regulator or full spectrum. **Derived:** the size and sign of $G$, once the spectrum is given. **Not derived:** a tiny vacuum energy.

**Not opened:** the GitHub page (404), Adler's and Zee's originals, the species-bound papers, and all but the abstract of Cherkas (July 2026) on Pauli sum rules.

**Open questions**
- Is there any strongly coupled theory with $\rho=0$ but $1/G>0$, both computed?
- Does the ghost lemma hold for every self-tuning vector theory?

## Verdict

**Known, and mostly dead as an origin of gravity.** The bar is not met. Self-tuning specialists could use the ghost lemma and the DESI exclusion.

**Chance that a further round gives a result specialists would use: 15 out of 100**, nearly all from extending the ghost lemma.

**Best next calculation.** Allow every derivative contraction of the vectors, not just $Q^2$. Compute the transverse kinetic matrix and the shift of $G$ together. Does "Newton safe" still force a ghost when the vacuum relaxes fully to zero?

**What would change our mind.** A ghost-free vector example with Newton's law intact. Or a computed theory with $\rho G^2$ tiny and $1/G>0$ without tuning.
