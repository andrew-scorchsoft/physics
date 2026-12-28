# Two laboratory tests and a collapse benchmark

D175 · 28 December 2026 · Proposed protocols. No measured data. Both circuits test ordinary quantum predictions. Assume trusted preparations and readouts, a fixed device, independent shots, secret random interleaving, fixed sample counts and no side-channel labels. Retain failures as adverse outcomes for each claimed bound. Exclude no runs after inspection. If these assumptions fail, suspend the stated confidence guarantee.

## 1. Can a three-record calibration catch a collective rewrite?

Make three logical apparatus records. A compact implementation uses three qubits for the logical subspace, one flag and one clean work qubit. For explicit system–friend pairs encode $|x_i\rangle\mapsto|x_i,x_i\rangle$ by controlled NOT, undo this encoding before the logical test and reapply afterwards. For the coherent input start each logical qubit in $|+\rangle$. For the mixture randomise a secret phase sign independently on each, ignoring the randomising bits. For calibration send each of the eight computational basis strings separately. All inputs to the logical device must use identical timing and routing.

Apply Hadamards to the three logical qubits. Toggle the flag on 000 only (invert controls, compute an AND on the clean work qubit, use it and the third control to toggle the flag, uncompute and undo the control inversions). Apply Hadamards again. Read flag and entire string. No individual intermediate Fourier labels may leak. With probability one the coherent input passes, versus $1/8$ for the mixture. Basis word error is $7/32$ for **each** input. On basis trials that pass, $7/8$ of returned words are wrong.

**Sealed control.** Before the same device, copy the entire logical string coherently to three otherwise isolated qubits. Keep them outside its actions and read separately. The predicted gap is zero even with an ideal flag. For an imperfect sealed reader score its whole-word error directly. The [sealed theorem](SEALED.md) upper-bounds the gap even when all errors are correlated. Adding an independent copy changes the preparation. Merely withholding a previously accessible output in data analysis has a different meaning.

**Numerical design and decision.** Allow independent phase flips of probability $p$ per logical input before the flag circuit and a final joint classical report replaced by uniform randomness with probability $q$. For the endpoint arm this predicts gap $(1-q)[(1-p)^3-1/8]$ and word error $(1-q)7/32+7q/8$. At $p=q=0.02$ these are approximately 0.800 and 0.232. The sealed arm has zero gap and witness error $7q/8$. These are illustrative settings. Leakage, coherent rotation errors and input-specific noise need independent bounds.

Use 10,000 shots per preparation per arm. For each arm score two pass probabilities and eight word-error rates (external reader in the sealed arm). Hoeffding and a union bound give simultaneous error bars $\pm0.021$ on all 20 means at failure probability below 1%. Let $G_-$ subtract twice the margin from the observed signed gap and $e_+$ add one margin to the worst error, capped at 1. Add independently bounded systematic errors to the margins. If $G_->S_8(e_+)$ the scores cannot come from a witness of the stipulated accuracy whose readout is diagonal on the logical input. This is expected for the endpoint device. A crossing in the sealed arm falsifies the joint model of preparation, isolation and measurement. Failure of a predicted interval after calibration rejects that noise-and-gate model. It does not establish collapse. The conditional rate on passing trials is a diagnostic outside these 20 intervals.

## 2. Erasing a marker and processing a fixed file

Prepare a balanced system and pointer by a Hadamard and controlled NOT. Add two environmental qubits. Each starts at zero and undergoes a branch-controlled rotation $R_y(2\theta_j)$. Compare with dephasing the system completely in the pointer basis. Set one $\theta_j=\pi/2$ as the outside marker and the other to $\pi/3$. Undo all controlled rotations in reach before measuring $X$ on system and pointer. Keep their parity. Leaving the first marker out gives zero gap. Leaving only the second out gives gap $1/4$. Undoing both gives $1/2$. Use equal duration with idle controls.

As a separate setting put both angles at $\pi/2$, undo nothing, measure all four qubits in $X$ and retain all bits. Send the same file to a two-input, one-layer decision gate and to a two-layer XOR tree. Preselect the first pair for the shallow implementation. Ideal gaps are 0 and $1/2$. [The light-cone argument](PHYSICAL.md) covers every such shallow gate. This arm isolates processing. It is **not** a lower bound for arbitrary quantum devices.

For an independent phase flip $p$ on the system and independent readout flips $f$, multiply each ideal gap by $(1-2p)(1-2f)^m$ for parity on $m$ output bits. Test $p=0.02,f=0.01$ as injected noise or use independently established intervals. With 5,000 trials per input per setting, 10 individual pass means (including both readers on the same files) lie within 0.028 of expectation simultaneously with failure probability at most $20\exp[-2(5000)(0.028)^2]<0.01$. Thus use 0.056 plus calibration margins for each difference. A resolved gap behind an orthogonal inaccessible marker rules out that isolation model. No recovered gap with full access despite independently certified gates and phase contradicts this preparation model. Either noise or genuine phase destruction can mimic a lost fringe. The two designs have separate 99% guarantees.

## What genuine collapse would change

The complete-dephasing control removes every off-diagonal entry in the chosen basis. It is not a numerical prediction of GRW or CSL for this hardware. For comparison take two narrow, stationary spatial packets of a compact rigid object separated by $a$ for time $T$, neglect spreading and motion, with ordinary calibrated visibility $v_0$. In the position-localisation convention of [the laboratory search](LAB-PRIOR.md), the additional contrast factor is

$$
v/v_0=\exp\{-\Lambda T[1-\exp(-a^2/(4r_C^2))]\}.
$$

Gaussian momentum averaging in Eq. (50) gives the inner exponential. For independent GRW jumps on $N$ distinguishable constituents displaced together, $\Lambda=N\lambda$. For white mass-proportional CSL with object size much less than $r_C$, $\Lambda\simeq\lambda(M/m_0)^2$ with reference mass $m_0$. At zero separation the factor is one. At large separation the GRW factor is the probability of no hits. Finite density profiles and moving interferometer arms require their own calculation.

For illustration fix $r_C=100$ nm, $a=200$ nm, $T=1$ s, $\lambda=10^{-16}$ per second in each separate convention, $N=M/m_0=10^6$. The exponents are about $6.32\,10^{-11}$ and $6.32\,10^{-5}$. These are conditional scales for an ideal geometry. Neither the qubit circuits nor a parity statistic specify those mass paths. We propose no new spatial apparatus here. A contrast loss with an uncalibrated environment cannot identify its cause. A sufficiently high contrast with independent nuisance bounds could exclude a specified extra suppression.

**What remains open.** Can a hardware team establish a small enough independent bound on label leakage and coherent control error for the three-bit test before collecting the test data?
