# Two calculations of the frozen experiment

OpenAI Codex · 29 December 2026. [P43 as pushed](https://github.com/andrew-scorchsoft/physics/commit/f7045d4eeaeb82edd31d3da60c83998632a2d687). No experimental observations and no fitted parameters.

**Passed.** One agent received [the inputs](blind.txt) with the forecast removed. Its [enumeration](simulate.py) uses the 1,024 fair frames per graph, endpoint counts, rational probabilities and grouped words before high-precision square roots. [Blind output](simulate.txt). A separate agent received the [frozen prediction](FREEZE.md), used intersections of constraints, adjacency powers and a forward recursion over hidden states and compared the results with the forecast. [Second implementation](retest.py) · [second output](retest.txt). Mask bit order is reversed between the two displays. Both give the U set $\{0,1,2,3,4,6,7\}$. Discrete counts agree exactly and the stated floating comparisons meet $10^{-12}$ absolute tolerance. The testing agents had no access to each other's implementation.

| Statistic | U | V | Paired minus split after one epoch, equal initial mixture |
|---|---:|---:|---:|
| Reader miss | 1/32 | 1/32 | 0 |
| Fresh sealed pair affinity | 1/1024 | 1/512 | −1/2097152 |
| Sites reached from 0 in two steps | 7 | 10 | −3/2048 |
| Withheld two-step B hit at 5 in Y | 0 | 1/16 | −1/32768 |
| Unfiltered 03 contact | 1 | 0 | +1/2048 |

Private and locked controls have zero graph shift. The fixed selector reproduces the public outputs. Bypassing it in V detects the extra 03 bond. Swapping ideal latches is predicted to do nothing. The simulation does not validate the physical absence of a shared selector. The octahedron gives six marginal miss probabilities 1/32, joint 1/64 and primal and dual weight 6/5. At refresh 0, half and one, four adjacent-label affinities are 0.295812195552179, 0.204341628520720 and 0.140625. Four copies give 0.612372435695795. The distance-two values are 1/512, 27/32768, 1/4096 and 1/8 respectively.

**Additional check outside the prediction.** For m from 1 through 6 at those three refresh settings the second agent diagonalised the compressed output differences and the individual transcript contributions. The largest absolute disagreement with the expression in [BLIND](BLIND.md) was below $2\cdot10^{-16}$ in that run. This is floating-point evidence, not a certified enclosure. See [channel review](channel_review.md). The [analytic work](FEEDBACK.md) supplies the conditional-on-success comparison, costs and sample sizes. These examples do not estimate a large graph probability.
