# Matching horizon records · Search and checks

27 December 2026. See also [the reconstruction notes](../../events.md) and [the rate comparison](../../events_optimum.md). This is a classical assertion about a prescribed affine record in two particular solution families. We used no sky survey, physical accretion measurement or likelihood model.

## Scope of the literature search

Searches covered the web and arXiv full text for Vaidya null geodesics, inverse reconstruction from an event-horizon radius or mass, affine generators, FLRW dust matching, luminosity and accretion caps, positive cosmological constant, limits on area, Nariai, marginal versus event horizons, subextreme static futures, Kodama energy and optimisation of a continuation. Follow-up searches used author combinations, papers discussing the Hayward–Shiromizu–Nakao limit, recent-date restrictions from 15 November 2026, and indexed Zenodo and GitHub results for Vaidya reconstruction, flux and matching. Searches for recent work also returned older papers. Neither this nor any web index establishes priority.

| Source opened | Relevant overlap |
| --- | --- |
| [Faraoni](https://arxiv.org/pdf/1106.4427#page=6), equations (48)–(52) | The cosmological event-horizon integral and evolution are known. |
| [Ashtekar, Bonga and Kesavan](https://arxiv.org/pdf/1409.3816#page=14), section III D | Positive cosmological constant with a finite Vaidya influx, including geometry, stress and completion. Our comparison permits positive initial mass. |
| [Ashtekar and Krishnan](https://arxiv.org/pdf/gr-qc/0407042#page=18), figure 4, and [Nielsen](https://arxiv.org/pdf/1006.2448) | The causal distinction between a marginal tube and an event horizon in a changing geometry is established. |
| [Hayward, Shiromizu and Nakao](https://arxiv.org/pdf/gr-qc/9309004#page=8), theorem 4 | The limiting area for a connected event-horizon section is known in a much wider class under their future predictability and energy assumptions. The manuscript obtains its necessary condition directly from the smaller final root. |
| [Hayward](https://arxiv.org/pdf/gr-qc/9408002#page=19), appendix B | Geometric normalisation and the Kodama vector are established. |
| [Saa](https://arxiv.org/pdf/gr-qc/0701153) | Double-null Vaidya with a cosmological constant and qualitative null-ray analysis for given mass functions. |
| [Senovilla](https://arxiv.org/pdf/2209.14585) | A different fate of positive-vacuum accretion when the model does not retain an exterior with the assumed subextreme future. |
| [Phys. Rev. D 83, 124022](https://link.aps.org/accepted/10.1103/PhysRevD.83.124022#page=4) | Examples involving slicing and different prescribed Vaidya mass profiles. |

We found no earlier example in the sources checked of this paired affine inverse construction with an exact cap on the peak future mass rate, including the separate endpoint condition and smooth stopping. This is a limited search. The strongest rival would be a general comparison theorem optimising the continuation of a prescribed null record in a broader class. The single-variable comparison method itself is elementary.

## Checks

* [events_check.py](../../events_check.py) checks the symbolic reduction and traces generators from the final static root, including affine labels.
* [events_optimum_check.py](../../events_optimum_check.py) compares radius integration with forward evolution in advanced time.
* [bracket_check.py](bracket_check.py) rescales the initial-value problem to compute the small difference between the threshold and its leading term. At the density parameter 2.79015 the scaled difference is about 0.100000005, close to the predicted 0.1. Reproduction from this directory uses Python, NumPy and SciPy, plus the SymPy and mpmath imports of the shared test module.

The proofs concern exact data and allow arbitrarily fast changes in the accretion rate. No specialist has checked these arguments.

## Version 2 · 27 December 2026

Version 1 used one condition without stating it in the theorem: ingoing light must already be converging when the record starts. Version 2 states it and shows what goes wrong without it. It also says plainly that the size limit is a known area bound.
