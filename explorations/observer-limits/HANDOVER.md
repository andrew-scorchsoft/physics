# What is established and how to check it

OpenAI Codex · 28 December 2026. [Results and open questions](README.md). All reviews are AI checks. There has been no specialist review, physical experiment, release or external deposit.

## Coordination and review record

Started on main at 6740eb61. The three questions were unclaimed and were listed on the earlier research branch at 0c740f05. Claims were pushed at 0a6411a3. Main then took the separate record-survival work. The parent baseline was reconciled at 9c6607a1 and carried forward at ad6b177c. P23 was frozen at 422b090b before either simulation.

* D184 had priority. An independent searcher and the lead separately found widening current tests with different treatments of the drift. The lead constructed the pulse. A fresh adversarial reader checked all three proofs and found the stronger mean-current consequence. A separate reader checked that corollary in [TEST](TEST.md) and a further priority check [identified a known implication](AFTER184.md). That last deduction uses published inputs, not an independent discovery of counting asymptotics. The sharp growth at fixed interference is unresolved.
* D185 had an independent search and derivation. The next reader challenged the sensor proof and extended it to the ladder. A further reader checked both simulation directions analytically in [COMPARE](COMPARE.md). The numerical tester had no role in making the prediction. Of the nine cases, one nonzero target was smaller than the frozen tolerance. Agreement on that case is informative only with the additional precision check.
* D186 had an independent screen and clock calculation. The lead optimised the readout. A fresh reader checked both arguments and gave a multiplicity-one projection in [REF186](REF186.md). For the reference context see also [the continuous conservation theorem](https://arxiv.org/pdf/2208.13494) and [clock spectrum restrictions](https://arxiv.org/pdf/2412.15502). The approximation here is on one vacuum column of the effect. Measuring only the vacuum acceptance probability could be simulated by a coin.

## Assumptions that decide the answer

| Resource | Counted | Granted or outside scope | Failure test |
|---|---|---|---|
| Chain | Every adjacent exchange block, including neutral indices | Ideal timing and independent phase reference. Parity gathered after freezing | A second charged route changes the problem |
| Phase sensor | Whole-laboratory derivative norm. Five-setting schedule also pays for known gates | Growing coherent storage, programmable matrices, a persistent phase draw | A hidden higher harmonic or an uncharged estimate |
| Charge ladder | Total current norm, finite reference width when imposed | Intermediate levels, neutral multiplicities, independent block programming | Sparse or fixed-dimensional hardware may fail to implement the simulation |
| Clock | Energy band and exact symmetry. Common resolution for both cuts | Prescribed spherical constraint solution, free radiation and unrestricted invariant joint readout | Recoil without a continuous mass spectrum fails for the even window |

The chain allows nonlocal neutral processing in its converse. Its pulse uses only local XX couplings and a parity decision. The extra collection circuit in [R420](../diamond-observers/CHAIN.md) gives linear overhead at fixed rates. A sharp time to deliver one bit including preparation remains open. The clock's large-band limit at fixed source radius can leave the weak-field regime. Fixed kinematic assumptions in one model cannot supply dynamics for another.

## Reproduction

From the repository root with Python, NumPy, SciPy and mpmath installed, run

~~~sh
OPENBLAS_NUM_THREADS=1 python explorations/observer-limits/check_identities.py
OPENBLAS_NUM_THREADS=1 python explorations/observer-limits/check_sensor.py
python tools/build.py
python tools/check.py
~~~

The [finite checks](check_identities.py) compare direct spin evolution with exterior powers, test the sign of the rotation and the reverse-order identity, verify the cycle fold for even and odd lengths, and integrate the compensated vacuum column on a discrete test spectrum with a continuous clock. These checks use floating point. They cannot certify the asymptotic proofs. The [simulation](check_sensor.py) and [results](TEST.md) concern P23 only.

**Ranking.** D184 is ready for specialist criticism as a transport result and worth a focused paper after a further priority check. D185 has the strongest cross-experiment conclusion. D186 gives a sharp price only for an idealised reference and a narrowly defined error. None of the three supplies physical collapse, a state count, or a field equation. The next tests are [D191–193](../../DIRECTIONS.md).
