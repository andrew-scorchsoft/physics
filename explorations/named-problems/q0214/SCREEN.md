# Q0214 screen: why is the rank always even when there are no hypermultiplets?

Screened 26 December 2026. **Verdict: go, with new wording.** Nothing here is proved. One agent did the sums, once.

**New question:** Does a non-cyclic (Q8) orbifold of type II strings give an odd number of vector multiplets with no hypers? If not, does a mod 2 anomaly of a discrete SU(2)_R symmetry forbid it?

## What is open

[2309.15152](https://arxiv.org/abs/2309.15152), section 5, asks for "the evenness of rank as well as the bound on the rank" to be explained, or broken.
- Setting: flat 5d supergravity, 8 supercharges, no massless neutral hypers.
- "Rank" means n_V, the number of vector multiplets (graviphoton excluded). In M-theory n_V = h11 - 1.
- On a circle n_V rises by one, so even in 5d matches odd in 4d.
- The authors say an anomaly could only work through "a symmetry that exists if and only if there are no hypermultiplets, and we are not aware of any such symmetry".

## Known examples

| n_V | Construction | Source |
|---|---|---|
| 2, 4 | type II, D4 lattice, order 12 | 2309.15152, freely acting table |
| 6, 8, 14 | type II, orders 6, 4, 2 | [2302.09112](https://arxiv.org/abs/2302.09112); 14 also in [0712.2867](https://arxiv.org/abs/0712.2867) |
| 12, 14, 20, 22 | heterotic, cyclic | 2309.15152 |
| 14, 22 | 6d models on a circle | 2309.15152 |
| 2, 10, 18 | quasicrystalline | [2406.00129](https://arxiv.org/abs/2406.00129) |
| 4d only: 15, 7 | type II | [hep-th/9508064](https://arxiv.org/abs/hep-th/9508064), N=2 examples A and B |

We found no odd 5d example. Two leads:
- The "real magical" theory, SL(3,R)/SO(3), has **n_V = 5** and no hypers. 0712.2867 lists its string origin as open. [1903.02323](https://arxiv.org/abs/1903.02323) says in passing that it "can be obtained by orbifolding", with no construction. Check this first.
- 2406.00129 says non-cyclic orbifolds "may be more promising to provide the odd rank cases". We found no such paper.

## Why the examples prove little

In type II, one twist lies in USp(6), and n_V is the number of invariants in its 14. The 14 has two zero weights and the rest come in ± pairs. So **any single twist gives an even number**. So far people have mostly used cyclic orbifolds.

A non-cyclic group can differ. Let Q8 act as three copies of its 2-dimensional representation. The untwisted sector then has n_V = 5, no hypers and 8 supercharges. The generator i alone gives 8, and -1 gives 14, matching the table. But -1 is a commutator, so shifts along the fixed circles cannot lift its twisted sector, which may add multiplets.

## The proposed anomaly: plausible, and better than expected

- Gaugini and gravitini are SU(2)_R doublets. Vector-multiplet bosons are neutral. Hyper scalars are doublets, so they break SU(2)_R. So it may be the symmetry the authors wanted.
- A 5d doublet has a mod 2 anomaly, seen on S4 x T2 with one instanton. [1810.00844](https://arxiv.org/abs/1810.00844), section "Five Dimensions", finds two independent 6d invariants for Spin-SU(2).
- Gravitino: the 6d operator is Dirac x (T - k) with k even ([2210.04911](https://arxiv.org/abs/2210.04911)). On S4 x T2 it gives 4 + 2 - k, which is even. So the condition is **n_V even in 5d**, and n_V odd in 4d.
- No SU(2)_R gauge field exists, so at most a finite subgroup is gauged. Cyclic subgroups give nothing. Q8 does: on K3/(Z2 x Z2), a smooth manifold found by Hitchin, the twisted index is 2 x 2/4 = 1, and the gravitino's is -20 plus an even number.

The same count, assuming an SU(2) inside the R-symmetry, matches:

| Theory | Predicts | Observed |
|---|---|---|
| 5d, 32 supercharges | 14 spin-1/2 doublets plus an even gravitino: cancels | consistent |
| 4d, 32 supercharges | 15 plus an odd gravitino: cancels | consistent |
| 5d, 16 supercharges | odd number of vector multiplets | odd (2302.09112) |
| 4d, 16 supercharges | even | even (cited there) |

The rank rules argued for 16 supercharges ([2008.11729](https://arxiv.org/abs/2008.11729)) use reflections and I-folds above six dimensions, a different mechanism. We found no paper using our route, after searching INSPIRE citations of 2309.15152, 2302.09112, 0712.2867 and 2509.18042, and the web.

## What could kill it

1. Q8 need not be gauged. On the D4 lattice it seems to be (right multiplication by unit quaternions). For the A2 x A2 models (6, 12, 20) it looks cyclic at generic points, with Q8 only at special ones.
2. The term A^p1 puts charge on the test manifold. Cancelling it needs flux or particles, which may change the parity.
3. Massive charged hypers may tie -1 in SU(2)_R to a gauge charge, changing the allowed bundles.
4. It says nothing about the bound of 22.

## Smallest decisive calculation

**Build the Q8 orbifold of type II.** Use the D4 lattice, with Z2 x Z2 on three left directions and Q8 on four right ones. Find the massless spectrum with the -1 twisted sector projected by the whole group.
- Check values: untwisted n_V = 14, 8 and 5 for groups Z2, Z4 and Q8.
- Consistency: [2607.15349](https://arxiv.org/abs/2607.15349) has worked 4d models with a closely related Q8 action. [2612.19257](https://arxiv.org/abs/2612.19257) shows Q8 can fail even when level matching passes.
- Do 4d first (is n_V odd?), then try 5d, where both shifts must share one circle.

An odd 5d total settles the question as "accident". An even one supports the anomaly, to be tested next against points 1 to 3. It fits four cores and a few hours.

**Chance of a clean finish:** about 45% for the orbifold, 25% for a conditional theorem. **Payoff:** 3.
