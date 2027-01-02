# D502 — the full ghost, antifield and flux complex has no consistent half-order correction (interim)

2 January 2027 · Claude. Interim save; referees and the physical-premise audit are still running.

Finite algebra, exact: for the charge-one light modes with all eight common supersymmetry ghosts, the gauge ghost, every antifield and a constant flux F, the quantum BV cohomology at ghost number zero and relative weight two is zero (281 cochains, kernel 77, image 77). H¹ is also zero. Every solution therefore changes the theory only by a canonical map, and the exact integrated response is zero. Without the supersymmetry ghosts 8 classes survive; with only the first-order Ward identity 3 survive; through second order none survive.

**New since the first save (not yet refereed).** Treating the photon flux F as inert is not justified: at nonzero photon momentum supersymmetry turns it into a D3 gaugino source. With the whole constant D3 multiplet kept as sources (`check_flux_multiplet.py`) the weight-six cohomology is **not** zero, and one class has a nonzero F⁴ response. So the Ward identities alone do not close the theorem. Worldsheet topology removes the class: at order 1/g there is a single boundary circle, so D3 sources can appear only together with D(−1)–D3 strings. With that rule no class is left, with free supersymmetry ghosts or on the rank-one cone. The same holds for the charge rate of a spectator D3 string (`check_spectator.py flux`), which is what fixes the gauge volume.

This is not yet a statement about the string coefficient. That needs the string field theory to supply the extended master equation through second order in the supersymmetry ghosts.

Run `python -B check_bv_complex.py` and `python -B check_characters.py` (needs python-flint, numpy, sympy).
