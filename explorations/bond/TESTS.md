# Decisions, checks and reproducibility

D274 · 30 December 2026 · OpenAI Codex · [Decision](README.md)

**Scope.** Andrew Ward asked for a test that followed the energy released by a bond into a source measurement. He added the size, composition and cross-interaction questions. AI agents did the mathematical, literature and numerical work. The [public claim](https://github.com/andrew-scorchsoft/physics/commit/9dbeab7495cad46f711294f42cf5faee9f31f434) followed the merged #133 and the local overlap checks. [P64–65](https://github.com/andrew-scorchsoft/physics/commit/91228e79429d03d6e9fd095979590188dc280ca4) and [P66](https://github.com/andrew-scorchsoft/physics/commit/e2fb596aec6f4af7116a151ff95cecd8ae11d52b) preceded access to their holdouts. The separate tester knew the public decisions before coding. No experiment or outside specialist review took place.

## Run from the repository root

Tested with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The new calculations use no downloaded data. These are floating-point checks, without certified roundoff intervals.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in holdout witness angular flow attack controls exchange
do
  python -B "explorations/bond/$script.py"
done
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

[P64 and P65 rules](FREEZE.md) · [P66 rule](FREEZE-SWEEP.md) · [Real-space solver and source sums](holdout.py) · [Six-neighbour solver](witness.py)

| Synthetic holdout | Result | Decision |
|---|---|---|
| P64, nine periodic molecules | Maximum absolute discrepancy in binding $2.23\times10^{-15}$ or less, closed probability $2.67\times10^{-15}$ or less, charge $2.08\times10^{-10}$ or less. The independent calculation uses real-space sparse diagonalisation and central energy differences. | Pass, including the imposed scaling control. |
| P65, six sources, two mixtures and four positions | Maximum matrix entry error $1.04\times10^{-8}$, row and column errors below $4.43\times10^{-9}$. Maximum relative field error $9.12\times10^{-8}$ or less. | Pass under the stipulated point kernel. All-aligned contrasts vanish. |
| P66, independent finite-range conversion | Two inferred overlaps within $4\times10^{-11}$ of the wavefunctions. Lower bounds 0.360386 and 0.360542 against the target 0.20. Largest eigen-residual below $7\times10^{-15}$. | Pass. A separately fitted operator can hit both targets one at a time. |

At internal side 24, the contact case has $B=0.509376544$, $Z=0.745300442$, $d=0.475513219$, $\Delta_B/B=-0.933520$. Leaving out the contact contribution predicts only 0.11179507 for d. A constituent counter gives 0.509376544. The deep case has $B=2.264749258$, $d=2.208968991$, $\Delta_B/B=-0.975370$. The aligned case has $B=0.135662624$ and zero d to tolerance. These pass the forecast **of a failure of universality**. They are not a successful prediction of gravity.

## Additional checks after the holdouts

* [flow.py](flow.py) uses momentum overlaps rather than the real-space eigensolver for P66. It uses the infinite-volume heat kernel for P64. At sides 24, 48 and 96 the largest discrepancies in B from the infinite-volume values are about $5.04\times10^{-6},3.70\times10^{-10},1.4\times10^{-14}$. Increasing the box is essential near a threshold. [angular.py](angular.py) independently integrates the zero-energy loop after removing one momentum analytically. Both give 0.252731009858663.
* [attack.py](attack.py) uses elliptic integrals and displaced poles. [controls.py](controls.py) checks the mass by finite total momentum, the zero-drift crossing, flag rotation, finite-penalty calibration and the extensive, boundary and fluctuation counts. The original field gives $\Delta_B/B\to+0.511959$ at zero first-order threshold drift. [BULK](BULK.md) gives a geometric check on the withheld pattern and the independent assumptions needed to turn a source difference into differential acceleration.
* P65 assembles the matrix from measured charges. It cannot independently test factorisation. [exchange.py](exchange.py) instead uses the same six finite cells and solves the **joint** classical static displacement, recalculating the local bound energy in the displaced field. Each point cell samples one value of u. This is a macroscopic point reduction with grid spacing $a_s$ and the selected spring, not a finite-coupling simulation of the quantum field. The lattice Green function at r grid steps after factoring out $\epsilon=G_*/a_s$ is $D_r=4\pi\int_0^\infty e^{-6t}I_r(2t)I_0(2t)^2dt$ on a coordinate axis, by Fourier inversion. For $r=8,32,128$, $rD_r$ is 1.004108, 1.000245 and 1.000015. An initial library evaluation gave a nonfinite scaled Bessel value at very large argument. The script uses the large-argument expansion through cubic order there.
* For two sampled sites put $S=\epsilon D$ restricted to those sites. The stationary equation is $x=S\,Q(x)$ for energy $\sum E_i(x_i)+x^T S^{-1}x/2$. Use the branch near zero, stable by the positive quadratic form at small $\epsilon$. Subtract both independently relaxed one-body energies and divide the **negative** connected energy by $\epsilon D_r$. All ordered pairs attract and agree under interchange. At r=8, reducing $\epsilon$ from $10^{-5}$ to $10^{-6}$ to $10^{-7}$ takes the largest absolute error against $QQ^T$ from 0.01087 to 0.00109 to 0.000108. At the last strength over all three distances the second-to-first singular ratio is below $8\times10^{-9}$ and the two binding row and column errors are below $7\times10^{-5}$. Subtracting nearby energies eventually loses precision. An independent elliptic-integral calculation agreed on the four Green values within $6\times10^{-15}$. A separate diagonalisation and five-point derivative gave $Q_C=24.96613667479$ for the contact case. The review caught a units label. For the microscopic spring use $a_s=a_0$, for a unit macroscopic grid use $a_s=1$. The extracted products are unchanged. This supports only the leading weak coefficient.
* [CURRENTS](CURRENTS.md) and its [independent arithmetic review](REVIEW-DATA.md) compare published measurements. The common-width uncertainty is flagged separately. It does not alter the decision. [MEASURE](MEASURE.md) gives detection costs. Neither was used as a holdout.

## How effort moved and what failed

The [two initial](THRESHOLD-PRIOR.md) [physics screens](FIELDS-PRIOR.md) and the independent current search preceded the central proof. The leading question became the inverse problem because it can exclude a whole source class. Resonance sensitivity alone was already known. The two-channel calculation and the assembly test came next because they turn the obstruction into signed responses. The [outsider](OUTSIDER.md) received the motivating question and earlier failures without the preferred solution. The [blind solver](BLIND.md) had the block question, not the proposed answer. Two analyses then shared the actual molecule. The bulk calculation tried changing the source operator and the current calculation tested that freedom against spectroscopy, motion and extended matter. [The final search](FINAL-SEARCH.md) checked adjacent mathematics.

[An adversarial reader](REFEREE.md) tested both proofs and extended the necessary condition. [Another](ATTACK.md) checked the extension and the crossing, and challenged an uncontrolled fluctuating edge and possible trimer breakup. [A final reader](LAST-REVIEW.md) checked those restrictions, both flag mechanisms and the sign change of the moving charge. We retained the finite-penalty failure, the distinction between an ordinary and a completely positive relative change, and the limit on an unbounded generator. Matching one material, the pole rank, zero threshold drift, bulk averaging and an electromagnetic inference all fail as sufficient explanations. Nothing in this investigation establishes microscopic tensor dynamics.

## Earlier work

The two regression blocks in [the predecessor instructions](../relational-response/TESTS.md) give the five D273/D270 programmes and twelve older calculations. Run the five in their own folder if desired. We also ran the following.

~~~sh
for script in charge_pair charge_cavity charge_sphere charge_rigid pole_spectral
do
  (cd explorations/same-mass-clocks && python "$script.py")
done
~~~

All 22 named predecessors ran successfully. The F20 replay separately reproduced the expected **failed** P51 forecast to a maximum difference of $5.23\times10^{-13}$, with a matching contact output. The timing regression changes no D275 work.

**Open check.** The source-norm budget in P66 and the independence of the tuning actuator need a physical implementation. D276 sets the next test.
