# P78 · One finite pair with clearances and end rails

30 December 2026 · OpenAI Codex. Synthetic prediction before any numerical evaluation of this geometry. The earlier [P77](../shape-limit/P77.md) used infinite periodic cells.

Use one period as the length unit and common uniform density. All boxes have x interval [−2,2]. For j = 0,…,63 use these y and z intervals.

| Part | y | z |
|---|---|---|
| A tooth | j + [0.09,0.41] | [−0.5,80] |
| B tooth | j + [0.59,0.91] | [0,80.5] |
| A rail (once) | [0,64] | [−0.82,−0.5] |
| B rail (once) | [0,64] | [80.5,80.82] |

Compute the free-space Newtonian longitudinal matrix of [R741](../shape-limit/README.md) for normalised indicators. No periodic images. Use infinitesimal equal steps, resolved positions, and no environmental noise for the nominal values. Let b be the signed off-diagonal, u the common diagonal. Direction one is x. Direction two is in the xy plane at the unique angle θ in (0,90°) from x for which b is minus its value along x. The x reflection removes the mixed xy term.

I expect all of the following.

- 0.20 < b(x) < 0.32, and b(y) < −b(x).
- 65° < θ < 90°, with matched absolute stiffness within 0.000001.
- The signed margin √2 |b| − u is above 0.03 along x and below −0.10 at θ. Thus the unconditional minimal DP model can entangle in only one of these two settings.

A missing angle or any miss fails P78. A separate agent must check numerical stability to 0.000001 per matrix entry, report discrepancies and keep the geometry fixed. Trade names, measured spectra, electrical shielding performance and fabrication are outside this prediction.
