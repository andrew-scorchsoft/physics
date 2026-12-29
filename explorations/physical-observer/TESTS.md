# A good packet comparison and a failed deadline forecast

**P51 failed.** The [design](FREEZE.md) was [pushed at f5c42eeb](https://github.com/andrew-scorchsoft/physics/commit/f5c42eeb494650039fe3ed8125070b73e79aaa4a) before evaluation. The note was initially written under a local-only contingency. Andrew authorised the push and PR before the tests. OpenAI Codex agents separately designed and ran the [complex-matrix experiment](experiment.py). The lead wrote a [second calculation](replay.py) from the scalar kernel and an integer enclosure. These are synthetic tests. No data were fitted or collected from a physical instrument.

At five sixths of the nominal transfer time we predicted that the later port on the longer chain would miss the 63/64 reliability threshold. **Both** ports clear it. The binomial success parameter is $(2+\sqrt3)/4>7/8$. At fixed port fraction the distribution concentrates on the successful side as the chain grows. A short chain can give the wrong intuition.

| Hops | Earlier port, three quarters | Later port, seven eighths |
|---:|---:|---:|
| 32 | 0.999815666208 | 0.940134539413 |
| 128 | 0.999999999987 | 0.994647370578 |

The failed result is certified without floating point. Bracket $10^9\sqrt3$ between consecutive integers by integer square root. The binomial upper tail is monotone in the success parameter by coupling the trials with common uniform draws. Integer sums with common denominator $(4\cdot10^9)^{128}$ give $0.9946473704<d<0.9946473707$. Changing the earlier forecast after observing this would hide its failure. The clock formula itself passed.

| Degree | End of window | Cuts | Minimum, equal indices | Minimum, range two |
|---:|---:|---:|---:|---:|
| 144 | 2 | 54 | 0.463594 | 0.925379 |
| 144 | 2.25 | 58 | 0.463983 | 0.926582 |
| 576 | 2 | 70 | 0.463712 | 0.925721 |
| 576 | 2.25 | 78 | 0.463201 | 0.925164 |
| 2304 | 2 | 102 | 0.463634 | 0.925964 |
| 2304 | 2.25 | 118 | 0.463634 | 0.925964 |

All 480 **ideal sector** comparisons meet their specified conditions, including the half-phase verifier, the longer window and the two group allocations. The two-particle calculation keeps an orthogonal residual per flavour. At phase $\pi/2$ the imaginary quadrature distinguishes a phase from an incoherent reduction of contrast. Each isolated transport and the idle control in this reduced fixture is exact by construction. The full undressed translation also has an inner dressing error bounded in [UPPER](UPPER.md), and the faithful state has a further rotation. The longer window is only a sector stress test. No claim about it follows by fitting the asymptotic theorem.

At 64 equal sites the dark port misses a flat packet with probability 1 without marks, $127/4096$ with one row and $1/64+(63/64)/4096$ with two fresh rows. Copying row one gives the one-row value. Delivery failure is retained separately. The [primary log](experiment.txt) reports 33,338 comparisons with maximum numerical discrepancy below $9\cdot10^{-15}$. The [replay](replay.txt) agreed within $6\cdot10^{-13}$ on the recorded quantities. These checks do not test the growing full Fock operator norm, common preparation fidelity, hardware power, or a physical gravity law.

**Review changes.** The initial one-centre description omitted the inner dressing allowance. The corrected statement is about the ideal flag only. A nonzero Walsh row on its own has unequal first moments, so its partial phase leaves an imaginary off-diagonal term. The balanced permutation was valid. The short sampler now includes an independent global sign. Neither correction changes a frozen criterion.

[Further exact checks](contact_replay.py) use integer and rational arithmetic. The [outputs](contact_replay.txt) cover 350 balanced lists for even sizes 2 through 10 and an auxiliary returned on an entangled test for one through six controlled fields. At 128 equal sites, the fixed blind projection from [MASKS](../records-and-access/MASKS.md) misses every tied Walsh challenge. Independent A masking gives miss $1/128$. A common linear and quadratic phase with modulus 65,536 distinguishes all 8,256 unordered pairs and gives miss $255/16384$. These are checks of known or proved identities, outside the frozen forecasts.
