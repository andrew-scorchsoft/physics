# K01: prior work

Search done on 27 December 2026 by one agent, before any derivation. Nobody else has checked this page.

## Verdict: the general formula is KNOWN

**The formula was in print by 2018, and the exact version for any starting wave state came out in July 2026.** What's left is a few special cases that the six problem papers ask about.

| Piece | Where it is in print | What it covers |
| --- | --- | --- |
| Blur from any pair of stress tensors T and T′, thermal gravitons | Wilson-Gerow, DeLisle and Stamp, [1808.01372](https://arxiv.org/abs/1808.01372), section II.2(b), `eq:QGIF` and `Dgrav` | Finite times, wave-only (TT) kernel, factor coth(βq/2). It credits Oniga and Wang |
| The same with matter as quantum operators, not fixed histories | Oniga and Wang, [1511.06678](https://arxiv.org/abs/1511.06678), `Phi` and `maseqn` | Any boson field, thermal bath, no gauge fixing |
| The same for fermions | Oniga and Wang, [1701.04122](https://arxiv.org/abs/1701.04122), after `TS` | See Q0311 below |
| Exact, conserved source pair, **arbitrary** starting state | Matsui, [2607.20867](https://arxiv.org/abs/2607.20867), `eq:exactD` | The coherence is Tr[ρ D(Δα)], so its size is at most 1 for every state |
| Squeezed waves, exactly | same, `eq:Gammasq`, `eq:squeezedbounds` | Each wave's weight lies between e^(−2r) and e^(2r) |
| Only the quadrupole difference counts for small slow bodies | same, `eq:quadrupole`; also Angeli, Gundhi and Bassi, [2608.06121](https://arxiv.org/abs/2608.06121), after `cohDecay` | Both say mirror-image branches don't blur at leading order |
| TT sum = T\*·T − ½\|trace\|² for a conserved source | 2607.20867, `eq:covariantidentity`, citing Weinberg's textbook | Frame independence in empty space follows at once |
| Electromagnetic twin, all temperatures | Breuer and Petruccione, [quant-ph/0210013](https://arxiv.org/abs/quant-ph/0210013), `eq:157` | ln Ωt + ln[sinh(t/τ_B)/(t/τ_B)] |
| Electromagnetic twin, squeezed light | Hsiang and Ford, [0806.1512](https://arxiv.org/abs/0806.1512) | Limits on how much coherence can come back |
| A thermal bath seen by a moving detector | Hsiang and Hu, [2611.04512](https://arxiv.org/abs/2611.04512), November 2026 | Scalar field, not gravitons. Gives the factor η/sinh η |
| A superposition held open in a thermal bath | Danielson, Satishchandran and Wald, [2407.02567](https://arxiv.org/abs/2407.02567), `eq:NHH3` | Scaling m²d⁴T/(ramp time)³, with no growth while held |

## The six problems

| Problem | In print already? |
| --- | --- |
| Q0310, moving bath | **Ingredients known, not put together.** We found no graviton paper that states the rule. 2611.04512 does the same step for a scalar field |
| Q0299, fourth-power law | **Half known.** [2609.08584](https://arxiv.org/abs/2609.08584) says its own T⁴ comes from the sharp cut and "is not a universal finite-time law". 2607.20867 has one smooth path. The repo's own [leads page](../../open-problems/LEADS.md) already had the three growth laws, from numerics |
| Q0293, two different bodies | **Follows from known formulas.** We found no paper that makes the comparison |
| Q0295, cold noise | **Mostly known.** [2504.11991](https://arxiv.org/abs/2504.11991) gives both temperature limits and four terms of a series. The electromagnetic twin has the full curve |
| Q0292, sign change | **The answer is in the source's own appendix**, [2309.07236](https://arxiv.org/abs/2309.07236). See the report |
| Q0311, fermions | **The general equation is claimed in print.** 1701.04122 says "we can extend the validity of the gravitational influence functional derived in [1511.06678] for fermionic as well as bosonic particles". Our registry missed it. It gives no rate for electrons. [2012.01326](https://arxiv.org/abs/2012.01326) has a slow spin-half version for classical random gravity |

## Also opened

- [1305.5231](https://arxiv.org/abs/1305.5231) (Anastopoulos and Hu), source of Q0310, and [1211.4751](https://arxiv.org/abs/1211.4751) (Blencowe).
- [2007.09838](https://arxiv.org/abs/2007.09838) (Kanno, Soda and Tokuda) and [2010.08205](https://arxiv.org/abs/2010.08205) (Parikh, Wilczek and Zahariade): graviton noise in several states.
- [2205.06279](https://arxiv.org/abs/2205.06279) and [2112.10798](https://arxiv.org/abs/2112.10798) (Danielson, Satishchandran and Wald).
- [1603.09193](https://arxiv.org/abs/1603.09193) (Oniga and Wang): free particles don't lose coherence in the long run unless the waves pile up at zero frequency, as they do in 1305.5231.
- [2605.12955](https://arxiv.org/abs/2605.12955), [2608.07257](https://arxiv.org/abs/2608.07257) and [2602.22517](https://arxiv.org/abs/2602.22517): abstracts and the relevant sections only.
- [2510.18833](https://arxiv.org/abs/2510.18833): the electromagnetic version by some of the authors of 2309.07236.
- [2512.02052](https://arxiv.org/abs/2512.02052): credits Weinberg with the point that a change of frame acts on a massless field as a frame change plus a gauge change. We didn't open Weinberg's own papers.

## What was searched

- INSPIRE: titles on graviton or gravitational decoherence, influence functionals, moving baths, fermions, recoherence, squeezed waves and the equivalence principle.
- INSPIRE: papers citing 2607.20867 (4), 2609.08584 (1), 2309.07236 (27), 2504.11991 (8) and part of the lists for 1511.06678 (60 of 92), 1305.5231 (60 of 158) and 1211.4751 (60 of 200). We read titles, then opened the closest.
- Zenodo: four searches, nothing relevant.
- Two web searches on moving baths and fermions, and one each on the Breuer and Petruccione result and Weinberg's.
- arXiv's own search returned nothing for our three queries, which looks like a fault, so treat it as not searched.
- We read arXiv versions, not the journal versions.
