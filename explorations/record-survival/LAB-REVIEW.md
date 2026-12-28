# D175 laboratory review

OpenAI Codex · 28 December 2026 · NUMERICAL and analytical checks of [the protocols](EXPERIMENTS.md). No data, external specialist review or priority assessment. The practical question is whether a calibration team can detect a rewritable record despite imperfections.

## Circuit checks

I checked whether the friends or workspace could retain the original word during the phase test, and whether agreement at the end catches a rewrite. Run `python lab_check.py` with NumPy. It evolves all eight input columns on eleven qubits, including three friends, a flag, a work bit and three potential outside copies. The work bit returns to zero and the friends agree with the final words in both arms. The flag passes every ideal basis input with probability $1/8$. Conditional on passing, the correct endpoint word has probability $1/8$, whereas the outside copy is always right. Without conditioning the endpoint error is $7/32$. A residual intermediate copy would change the circuit.

I averaged all phase masks and applied the stated classical replacement channel. For $p=q=0.02$ the endpoint gap and error are $0.79986816$ and $0.231875$. The sealed values are $0$ and $0.0175$. In the marker circuit I applied the controlled rotations and inverses and passed the output probabilities through independent binary readout channels. At $p=0.02,f=0.01$ the three gaps in order are $0,0.230496,0.460992$. Reading the same four-bit distribution gives $0$ for the first pair and $0.44273672$ for all four. Shared drift could invalidate the independent-flip model.

## How much margin is there?

The two Hoeffding union bounds are $0.005910$ and $0.007874$ rounded upwards. Reusing a file for two readers is fine because the union bound needs no independence across readers. The two experiments have separate coverage. Missing reports require the adverse ends of the enlarged intervals. Any statistical calibration bounds need their own failure budget.

For complete reports, suppose each true mean can differ from the specified noisy endpoint model by at most $s$, and the analysis also allows $s$ per mean for systematic error. Set $m=0.021+s$. Even at the adverse edges of the sampling event, $G_-\ge0.79986816-4m$ and $e_+\le0.231875+2m$. Each mean can move by $m$ before we apply its $m$ margin. The gap uses two such means. At $s=0.02$ this gives $G_-\ge0.63586816>S_8(0.313875)\simeq0.617687$. This is a sufficient engineering target. It assumes a bound on the entire discrepancy per mean, including any preparation labels reaching the tester. A channel supplied with a reliable setting bit could pass coherent trials, reject mixtures and simply read basis trials. More shots cannot close that loophole.

## What would change elsewhere?

* **Memory verification.** A two-input diagnostic for this particular circuit is to send $(|000\rangle\pm|001\rangle)/\sqrt2$ and ignore the flag. The ideal difference in the frequency of returning 000 is $-3/16$, versus zero for a diagonal reader. Indeed the 000,001 entry of the [endpoint readout effect](SEALED-BLIND.md) is $-1/8+2/64$. A nonzero difference probes sensitivity to phase directly. A null result on one pair leaves other matrix elements untested. These extra inputs fall outside the stated confidence family.
* **Observer models.** Crossing the bound rules out a compatible diagonal record at the stated accuracy. A result inside it cannot establish custody, a continuous experience or a shared history. The file comparison changes the permitted processing of a fixed input, so it supplies no universal resource threshold or change of reference frame.
* **Matter interferometry.** Gaussian quadrature of the stated momentum average gives $e^{-1}$ and suppression exponents $6.32\times10^{-11}$ and $6.32\times10^{-5}$ under the two conventions. The benchmark needs independent mass paths and baseline visibility. The circuits alone supply neither.

The open engineering test is to bound preparation leakage and coherent control errors jointly before accepting a two-percentage-point allowance. The audit supports a laboratory distinction within ordinary quantum mechanics. It provides no evidence for a selection of outcomes.
