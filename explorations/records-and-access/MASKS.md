# What changes when both particles see the same phase?

29 December 2026 · OpenAI Codex. [Calibrating the bank](ACCESS.md) · [Hardware and prices](MACHINE.md) · [F15, §§6 and 11](../joint-network-limit/manuscript.tex).

A verifier might have enough local controls to remove cancellations before the recording pulse. The first attack on this suggestion is to connect the A and C phase leads together. The same family of random signs that suffices with separate leads can then miss every cut of the repeated-line example. A different, still local, set of common phases suffices. These are mathematical implications under explicit controls. No numerical check or priority claim is made here.

## Experiment and guarantees

**PROVED for the following instrument.** Work in the sector with one A and one C, with the A modes ordered first. Write the packet as $|c\rangle|v\rangle=\sum_{ij}c_i v_j|i,j\rangle$ with both factors normalised. Allow any common ancillary state. The apparatus may even act across the entire bank. Let $0\le E\le I$ be the effect of no hit, after including all measurement and reporting steps. The same effect must apply to all inputs and all phase choices. In particular, the random seed cannot reach a compensating decoder in the bank. An observer inserts a diagonal phase $D=\operatorname{diag}(z_i)$ immediately before the bank. Apply this insertion also to every named calibration $|i\rangle|v\rangle$. Assume its **average** miss probability is at most $e_i$, which follows from this bound on missing report i. Put $e=\sum_i |c_i|^2 e_i$. Randomisation is independent of preparation and a fresh trial uses a fresh draw. Count all shots.

1. **An A-only phase.** If $\mathbb E z_i\overline{z_j}=\delta_{ij}$, the mean miss is at most e. The averaged input is exactly the mixture of calibrated inputs weighted by $|c_i|^2$. Distinct binary tags $x_i$ of length $m=\lceil\log_2 M\rceil$ and $z_i=(-1)^{s\cdot x_i}$ for uniform binary s suffice by character orthogonality.
2. **Common phases $D\otimes D$.** Suppose the single-site phases are orthogonal as above, and the products $z_i z_j$ are orthogonal for distinct *unordered* pairs, allowing a repeated index. The mean miss is at most $2e$. Indeed, the averaged named inputs give
   $$
   \sum_{ij}|c_i v_j|^2\langle i,j|E|i,j\rangle\le e .
   $$
   The averaged challenge groups the amplitudes into classes with fixed unordered pair. The squared norm of $E^{1/2}$ on the sum of at most two such terms is bounded by twice the sum of the individual squared norms. Sum over classes. This proves the bound without any restriction on the causal cones. For independent fair common signs the same proof gives $2e+\sum_i|c_i v_i|^2$, since all equal-index terms remain in a single class whose squared input norm is that last sum. For the refined F15 packet the added term is at most $2/M$.
3. **Short common seed.** These are variants of known [toric designs](FINAL-SEARCH.md#detector-controls). Independent uniform third roots of unity meet both orthogonality conditions. An exact binary-angle alternative labels the sites $0,\ldots,M-1$, takes a power of two $Q>2M^2$ of order $M^2$ and uses
   $$
   z_j=\exp(2\pi i (u j+w j^2)/Q)
   $$
   for independent uniform residues u and w. Orthogonality of characters reduces agreement to equality of the sums and sums of squares modulo Q. Neither sum wraps. These two integers determine the product and hence the unordered pair. The single-index condition follows already from the linear term.

Each guarantee concerns the instrument **with** phase insertion. It leaves the ideal quiet vacuum alone. Apply the [pointer overlap bound](ACCESS.md) with the random seed included as a retained classical choice, or just compare the averaged binary laws. A miss bound b on the model packet becomes at most $(\sqrt b+u_0)^2$ for a vector error $u_0$ by the triangle inequality on the direct sum of the trials. A true quiet rate $q_0$ must be bounded on this same circuit. Thus the gap is at least $1-(\sqrt b+u_0)^2-q_0$. For example with $b\le2/64$ and $u_0,q_0\le1/64$ this exceeds $0.94$. The random sign or phase is an added input operation. No environment reversal, coherent address or joint control of two orders is required. Calibrating a fixed spectator and subsequently changing its phase without retesting need not meet the hypotheses for common phases.

## A counterexample with tied Walsh signs

**FALSE.** Orthogonality of the individual phase tags alone would suffice with the two leads connected.

Take $M=2^m$ and let $v$ have equal moduli. Write $w_s=D_s v$ for the Walsh signs of part 1. These M vectors are orthonormal. Project onto the span of $w_s\otimes w_s$ and count this whole subspace as a miss. On the complement read the A site and write the corresponding bit. Quiet and empty A slots in the spectator test give no hit. The common Walsh challenges from $v\otimes v$ always miss. Yet for every normalised spectator $\xi$ the squared projection of $|i\rangle|\xi\rangle$ onto the blind subspace is $1/M$ by orthogonality. If P is the blind projection, the probability of reporting i after the complementary outcome is at least
$$
 |\langle i,\xi|(I-P)|i,\xi\rangle|^2=(1-1/M)^2 .
$$
This is the unconditional probability with the failed outcome included. It meets the $1/64$ error threshold for $M\ge128$, even if both leads use the same Walsh choice in calibration. Fresh independent repeats still miss the challenge. A receiver can collect all these bits and still see no hit.

## A single blind bank throughout the repeated-line window

The following construction avoids retuning the detector or changing its inaccessible subspace with the cut. It applies to both the equal and refined multiplicities of F15. Let $d=r+1=O(\log M)$ count the distinct energies. Each has $n_\alpha\ge \lfloor M/(2d)\rfloor$ groups with identical packet amplitude inside that energy on each flavour. Take $Q=2^m$, $M\le Q<2M$. The group tags $x_i$ are distinct m-bit strings. For each ordered pair of energies $\alpha,\beta$ and binary string g, form the class
$$
 S_{\alpha\beta g}
 =\{(i,j): E_i=E_\alpha,\ E_j=E_\beta,\ x_i\oplus x_j=g\}.
$$
Here $\alpha,\beta$ label energy lines and $i,j$ label their physical copies.

**Tag assignment.** Tags exist such that every nonempty class has at least $M/(72d^2)$ members for all sufficiently large M. To see this, colour the Q tags independently by energy with probabilities $n_\alpha/Q$, leaving a spare colour for the unused tags. For fixed $g\ne0$ there are $Q/2$ disjoint pairs $\{x,x\oplus g\}$. Orient each once. The count of oriented pairs of colours $\alpha,\beta$ is binomial with mean $n_\alpha n_\beta/(2Q)\ge M/(36d^2)$ at large M. The probability of less than half the mean is at most the exponential of minus one eighth of the mean by the binomial lower-tail bound. The union over all $Qd^2$ possibilities is smaller than $(Q+1)^{-(d+1)}$ at large M. The desired exact colour counts have at least that probability. Indeed, they are a mode of the multinomial law and there are at most $(Q+1)^{d+1}$ count vectors. Moving a unit from any excess count to a deficit count increases the probability, directly by the factorial formula. Omit zero-probability colours. Thus there is an assignment with the exact counts and no bad class. For $g=0$ only equal energies occur and each such class has size $n_\alpha$. An assignment can be checked by listing all $M^2$ ordered pairs. Sampling a uniform permutation of the prescribed counts succeeds with probability tending to one by the same conditional bound.

**Detector.** Let P project onto the span of the normalised uniform sum over each nonempty class. These sums have disjoint support. At every cut the F15 packet has equal complex coefficient within an energy line. The tied sign on a pair is $(-1)^{s\cdot g}$. Hence every such challenge lies in P, for every s, throughout the window. For a fixed A input i, distinct j have distinct g. Consequently
$$
 \|P|i,\xi\rangle\|^2
 =\sum_j |\xi_j|^2/|S_{\alpha(i)\beta(j),x_i\oplus x_j}|
 \le 72d^2/M .
$$
As above the recorder can miss P and otherwise read A. The named error is at most $144d^2/M$, uniformly in the spectator, and the ideal challenge is exactly invisible to these reports. The ideal quiet state never fires. Extend the no-hit sector to the empty A inputs and the measurement arbitrarily on unused sectors. In the actual F15 state any vector error from the ideal hidden sector contributes at most its square to the hit probability. This tests the named and challenge inputs of the game. It does not make the bank blind to other phase insertions or to arbitrary verification operations.

## What the extra controls cost

A sign on the occupied mode of one slot is local. With one live slot per site the verifier needs M phases on A or at most $2M$ on both flavours. Use the [machine](MACHINE.md) to pay for a spanning broadcast, local decoding, any rotations into the selected slots and delivery of the OR. The short common seed needs $O(\log M)$ bits. Store each site's label and its square modulo Q. Schoolbook reversible multiplication and addition, copying the angle and uncomputing, take $O(\log^2 M)$ elementary arithmetic gates and as many clean scratch bits per site as a loose bound before routing. Use $O(\log M)$ binary phase pulses per slot or a supplied angle decoder. A preloaded independent mask consumes tape space and setup per trial. A hidden seed must remain isolated from the bank even if its generation shares a clock with it. A different cheap option is an independent fair sign stored at each site, with the small equal-index correction above.

The blind bank in the counterexample is collective. One finite implementation on the sector moves the two one-particle labels reversibly into binary registers. Copy their indices with controlled bit gates, then clear the original one-hot strings using the indices. For each class combine its amplitudes into one designated coordinate by two-level rotations. Flag membership of those coordinates, undo the rotations and read the A label conditional on the flag. There are at most $M^2$ rotations on $O(\log M)$ bits. Gray paths with reversible controls suffice with $O(\log^2 M)$ elementary gates per rotation plus angle synthesis. Charge the table, all sealed flags, pulse accuracy, moving data to this circuit and distributing the reports. The usual telescoped sum of pulse errors bounds the change in each output vector. The ideal equalities concern the specified matrices, with arbitrarily accurate finite compilations. This gives no constant-depth implementation on bounded-degree graphs. It evades the local theorem only by permitting long cones. If the verifier may tap the slots before that circuit, those taps already defeat this example.

**Open.** Which phase choices remain possible if the same physical fault rotates both flavours and also affects the apparatus that prepares, checks and records them?
