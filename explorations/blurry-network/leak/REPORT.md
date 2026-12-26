# Does blur stop a network's hidden frame leaking out?

26 December 2026. One agent's work, corrected after a [referee's report](../referee/REFEREE.md). The corrections are listed at the end, and nobody has refereed them. No specialist has checked any of it. It doesn't meet the bar. Workings: [PROOF.md](PROOF.md).

**Verdict: in every version we could calculate, blur doesn't help. The most natural version, with frames that vary over distances as short as the network's own spacing, hasn't been worked out properly.**

## The problem

If a network picks a frame, loops of virtual particles carry that choice down to everyday energies, however fine the network is. [Collins et al.](https://arxiv.org/abs/gr-qc/0403053) put the size at g²/6π² times 1 or more, where g is the interaction strength. We reproduced their formula for four cutoffs, one of them by three methods (KNOWN).

With g as strong as electromagnetism, speeds shift by about 8×10⁻⁴. In this model light outruns electrons, and that's limited to about 4×10⁻¹⁹ by light of 10¹⁵ eV ([our estimate](../../pick-two/data/REPORT.md)), or [8×10⁻¹⁷](https://arxiv.org/abs/1306.6095) in an older published limit. That's a miss by 10¹³ to 10¹⁵.

## What blur does

| Kind of blur | Effect | Status |
| --- | --- | --- |
| Random frames in regions much bigger than the network's spacing, and much smaller than the particle's wavelength | Leak multiplied by 1 + (4/3)⟨sinh² η⟩, where η is a frame's rapidity. Never below 1. Grows like e²ᴿ/6 for spread R | PROVED at one loop, to first order in the leak |
| Superposition of whole worlds | No averaging. Each world keeps its own full leak | PROVED |
| Random frames in regions as small as the network's spacing | Unknown | Not covered |
| Frame blurred separately for each particle in the loop | Leak rises, at most doubling. The model also breaks down: probabilities stop adding up | NUMERICAL, three cutoff shapes, two of them the referee's |
| Frames flickering at random in time | Also heats empty space | NUMERICAL in 1+1, estimate in 3+1 |
| Exactly invariant cutoff | No leak | KNOWN |

**Why averaging fails.** To cancel, the average of sinh² η would have to be −3/4. No spread of real frames does that. Negative weights can, but they mean negative probabilities.

**The invariant cutoff has a price.** If every state has positive probability, an exactly invariant propagator can't fall fast enough to act as a cutoff (PROVED, standard). This is about propagators only. Cancellation between particles, or softer interactions, can also tame loops.

## What survives the data?

- **Any R or L:** none. The best case is no blur, which already misses by at least 10¹³.
- **Something invariant that softens loops first:** works if it acts far enough below the frame's energy scale. The idea is [known](https://arxiv.org/abs/1601.06700), and [supersymmetry](https://arxiv.org/abs/hep-ph/0404271) could do it.  But the softening does the work, not the blur.

## Would we see blur another way?

This only matters if something else removes the main leak. Here σ is the scatter in speed between regions.

| Effect | Our scaling | Best limit opened | Applies? |
| --- | --- | --- | --- |
| Heating | σ²/L⁵ | Universe's critical density (ours) | Yes, for classical flicker: L above 2 m if σ = 10⁻³ |
| Interferometer noise | σ√(L/c), thin ray: 2×10⁻²⁵ per √Hz at Planck size | [3×10⁻²⁰](https://arxiv.org/abs/2410.09175) | Too weak by 10⁵ |
| Blurred quasars | σ√(LD) over distance D, thin ray | [Random-walk foam excluded](https://arxiv.org/abs/1411.7262) | Not safely: real beams average over many regions |
| Arrival times | Same at all photon energies | [2.8 Planck energies](https://doi.org/10.1038/nphys3270) (search summary only) | Not directly |
| Neutrino decoherence | Not derived | [1.17×10⁻¹⁵ eV](https://arxiv.org/abs/2308.00105) | No link we can justify |

## What this rules out, and what's next

[Corichi and Sudarsky](https://arxiv.org/abs/gr-qc/0503078) suggested in 2005 that superposing boosted states would avoid these limits. A finite spread doesn't: each world in the superposition keeps its own leak. We found no earlier example of the factor or the decay, but the factor is simple and may be known.

So rung 4 fails for a frame that's uncertain in the ways above. What's left:
1. Links that carry no frame, which leads back to the invariant cutoff and its price.
2. A second symmetry that forbids the leak.
3. A full sum over all boosts. That isn't a probability, so nothing here covers it.
4. Frames that vary at the network's own spacing.
5. The same leak for every kind of particle, gravity included, which nobody could see. Collins et al. say why that's unlikely.

**Best next test.** Aslanbeigi, Saravani and Sorkin [suggest](https://arxiv.org/abs/1403.1622) a causal-set propagator that would make loops finite with exact symmetry. By our lemma its spectrum can't be all positive. Do its one-loop decay rates stay positive anyway?

## Limits

Everything is one loop, with a scalar and a fermion. Heating in 3+1 and beam averaging are estimates.

## What the referee corrected

- We'd compared with the limit on electrons outrunning light, 5×10⁻²¹, and so claimed a miss by 10¹⁷. **FALSE:** the model goes the other way.
- We'd said superposed worlds average. **FALSE.**
- We'd said the averaging theorem holds at any number of loops, and that region size never matters. **Not justified.**
- We'd given a limit of 10⁻³⁸ on blur inside loops, and a softening scale of 4×10⁹. **Withdrawn.**
