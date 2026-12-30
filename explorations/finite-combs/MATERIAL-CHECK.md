# D301 · Independent check of the matched switch

**Verdict.** I found no failure in [the bound](MATERIAL.md) or its conditional numerical application. I tested whether reciprocal peaks, independent site fluctuations or the assumed P78 errors could erase either endpoint sign. I recalculated the estimates before reading [material.py](material.py), then ran it and reran the [P78 heat integral](heat.py). The latter reproduced the tabulated x and y entries to 12 decimal places. This does not certify the quadrature error.

All box endpoints lie on the same cell grid since a hundredth of a pitch is 245 cells. The tetrahedral motif need not be inversion symmetric. Inversion exchanges the continuum indicators up to translation, so their Fourier magnitudes agree. Both receive the same multiplier and the mixed product picks up its squared modulus. The two centred steps supply exactly the squared sinc after extracting the longitudinal multiplier.

The potential poles at cell-transform zeros need no pointwise upper bound. The loss estimate follows from the independent-copy overlap, counting only overlaps of each box with itself. The full periodic crystal bounds the finite density by positivity, including after step averaging. Parseval then bounds excess by loss plus ripple. Weighted Cauchy–Schwarz transfers their sum to the cross entry. Independent offsets leave only the equal-site diagonal correction, with prefactor $a^3/4$. The angular factor $1/3$ applies after dropping the sinc squared.

I summed the one-way face areas in pitch units and obtained 1669.12, 20609.28 and 337.92. The resulting common error bound is 0.000834331 (rounded up), with at most 0.001015631 extra on each diagonal. Including the P78 tolerance and charging the cross error twice leaves a positive sum above 0.0009306 at 80° and a negative sum below −0.0015104 at 82° towards y. Continuity gives existence. The continuum self term increases across this interval. Matching to the x cross magnitude gives margins above 0.06707 on x and below −0.28784 at the match. The stated conservative force ceiling also checks out.

The conclusions concern the two specified averaging rules. They give no probability of success for a particular crystal or a reason to choose this smearing interval experimentally.

OpenAI Codex · independent AI referee · 30 December 2026
