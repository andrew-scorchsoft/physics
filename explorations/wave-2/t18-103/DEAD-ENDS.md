# Dead ends for T18-103

- **Looking for victims among papers that cite the list.** Only two print benchmarks chosen with it, and all are stable. In the region with a good vacuum the list can fail only if lambda3 < 2|lambda2| and alpha1 < -alpha3/2. Benchmarks almost always take alpha1 and lambda3 zero or positive.
- **Hoping for the unequal-triplet gap in real models.** It needs rho2 < 0. A heavy vacuum without negative squared masses needs rho2 >= 0, so we proved that gap can't happen there.
- **Making something of the plotted plane.** The strip where the list is wrong is at most 0.018 wide in lambda1. It lies at negative alpha3, where the vacuum fails anyway.
- **Repairing 2612.12540 just by shrinking lambda4.** The floor comes back and the light masses hardly move, but the vacuum the paper wants still isn't the deepest one we found (NUMERICAL, `repair.py`). Something else would have to change too.
- **Counting the failed points in 2506.09319 and 2312.11045.** The points aren't published. The spread of each coupling alone can't settle it, because the couplings could be arranged so that few or none fail.
- **INSPIRE search by `refersto:arxiv:`.** It returns nonsense (25,505 hits). Use `refersto:recid:` with the record number.
- **Journal pages at World Scientific, Springer and APS.** They show a browser check, which we didn't try to get round. INSPIRE file copies and the SCOAP3 repository had most of the papers.
- **Coarse grids near e = 1.** The square root in Theorem A made a uniform grid miss the lowest point by 3e-4 and look like a counterexample. Using e = sin X fixed it.
