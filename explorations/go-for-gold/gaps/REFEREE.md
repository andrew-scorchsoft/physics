# Referee report on MAX.md

30 December 2026. Hostile check by a fresh Claude agent, after reading MAX.md. No specialist has checked this. Scripts: `ref_*`, seconds each.

## Verdicts

| Claim | Verdict |
|---|---|
| Lemma 1, k = N / (largest subgroup in the massless phase set) | **STANDS** |
| k at most 8 for circle momentum, 16 supercharges, attained once | **STANDS** |
| k exactly 15 for every charge | **STANDS WITH FIXES** (scope and proof gaps) |
| k = 24, 8 supercharges, circle momentum | **STANDS** for the model |
| 24 is the maximum (Theorem 4) | **STANDS WITH FIXES** (one missing argument) |

Not re-checked: BPS-only, type II, k = 56 and phenomenology rows.

## 1. Definition

- 1606.08437, sec. 2.2: coarseness is "the smallest integer N such that N q ∈ Γext for any q ∈ Γ".
- 1606.08437, eq. 1.1: superextremal means charge-to-mass "greater than or equal to that of a large, non-rotating, extremal black hole of proportional charge".
- 2201.08380 and 2502.14951 agree: every kq, for any q in the charge lattice, needs a superextremal particle.

None restricts to BPS charges. MAX.md's k matches.

**The bound for left-moving charges is sound.** 1606.08437 eq. 3.17 gives max(Q_L², Q_R²), "checked explicitly in the literature" for heterotic tori. It passes to orbifolds because the surviving gauge fields are invariant.

**One remark is wrong.** MAX.md says the failing charges are not BPS, "which may be why nobody listed them". The k = 3 example in 1606.08437 (eqs. 3.33 to 3.35) is already a non-BPS, left-moving failure. That helps: the inventors count such charges.

**Scope is overstated.** Only perturbative electric charges were tested. In 5D the dual of the B-field is another gauge field, carried by wrapped five-branes. In 4D there are magnetic charges. So for the full lattice, 15 is only a lower bound. Non-cyclic 4D orbifolds aren't covered either.

## 2. Theorem 2 (k = 15)

**Existence.** The exact Co0 table gives 42 classes fixing at least three directions. All fix at least four, and match the list used. So N = 11, 14 and 15 exist on T^4, hence in 5D and 4D. They aren't geometric K3 symmetries.

**Twisted spectrum, own code (`ref_twisted.py`).** The transformed untwisted trace agrees with a direct state count to 1 part in 10^12 for N = 5, 7, 11 and 15. The lowest level is -1/N, with one state. Only Q²/2 = 0 or 1/N (mod 1) is light.

So 3/5 of g-sector classes fail at N = 5 and 13/15 at N = 15. Every k below N fails, not just divisors. For Q²/2 = 2/15 the lightest state has m² = Q_L² + 26/15, so m/Q_L is at most 2.74, as claimed.

**N = 2** gives k = 1, not 2, as 2603.04494 finds.

**Upper bound: the proof has two holes, both of which I could fill.**
1. *Order doubling.* The string lift of g has order 2N for 2^12, 4^6, 6^4, 2^3 6^3 and 2^2 10^2. For 2^2 10^2 the naive bound is then 20, above 15. `ref_doubling.py` finds 20 massless states with full orbits of length 10 in the shifted sector, so 10Q is always light and k = 10. The other four stop at N too.
2. *"T^5 gives nothing beyond T^4"* is true for eigenvalues, false for lattices. Eight shapes have extra T^5 versions (g plus a translation in the Leech lattice). They all have N at most 8 with every phase present; the doubled ones have 2N at most 12. So 15 survives.

The bound has a shorter route when there is no level-matching failure. 1606.08437 sec. 3.1 proves the dual charge lattice is superextremal, and 1504.07260 eq. 4.15 gives the charge lattice. **Cite both.** What is ours is that 15 is attained.

## 3. Eight supercharges

**Exact class lists replace the sampling.**
- Co0: 167 classes, 160 spectra. The top is 24, from one only; next is 8.
- E8, E7, E6 and D4 with outer symmetries: 112, 60, 50 and 25 classes, giving 106, 54, 40 and 17 spectra. The first three match the sampled counts. Rerunning `niemeier8.py` with these still gives 12.

**Remaining hole.** The proof drops models with *neutral* massless roots without saying why. I think it closes. A finite-order symmetry of a semisimple Lie algebra always fixes something, so extra gauge fields survive. Rebuilding the Cartan around them turns g into another symmetry plus a Wilson line, which neutral states don't see. This needs writing out.

**The k = 24 model.**
- Left energy -13/72, so lambda = 3 and the shift has order 72: confirmed.
- The lift doesn't double on neutral charges, so the momentum unit really is 1/24.
- The 6D parent has 16 supercharges, so its massless spectrum is exact. At large radius loops can't fill charges 8, 12 and 16.
- At small radius there is no proof. I relied on the existing lattice constructions.

## 4. Does it matter?

- **Multiparticle states fill the gaps at threshold** for circle momentum (1 + 7 make 8). Ordinary weak gravity is safe.
- **For k = 15, `kfull.py` finds no failing BPS charge.** The excess in m² is fixed in string units, so the mass ratio tends to one at large charge.
- **k alone misleads.** 15 is common but mild; 24 is rare (3 charges in 24) but severe.
- **The review's authors would probably say** 15 and 24 are still O(1), and that they already noted that "n divides the order of the orbifold group". 1606.08437 sec. 3.2 says another measure "could be more physically relevant". They would accept that their maximum of 3 is out of date, but wouldn't loosen any bound.

**Fixes needed:** narrow the headline to "perturbative electric charges, cyclic twists"; put the missing cases in both proofs; correct the "nobody listed them" remark; always give the failing share and size next to k.

A sound, narrow result, not a breakthrough.
