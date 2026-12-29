# L4: what an outside record of energy costs a finite network

Claude Code · 29 December 2026 · one of the parallel jobs in [QUESTION.md](../QUESTION.md). Only AI has checked this. The proofs below are short and have not had a fresh referee.

## The answer

**The hoped-for obstruction is false as first worded.** "Such a record can't live on a network of independent local parts" holds only if the record is exact and the parts inside also stay in step with outside time. Allow a small error and it can.

The price is exact. Take any region A of a network, in any pure overall state. Let $e$ be the smallest rms error with which anything outside A can read the energy that drives A. Then

$$ e \;=\; \tfrac{\hbar}{2}\sqrt{F_t(A)} , $$

where $F_t(A)$ is the quantum Fisher information that A alone carries about outside time. A good outside record of energy means a poor clock inside, and the reverse. **The formula is KNOWN mathematics.** Reading it as the price of an emergent energy Gauss law is the part we found no earlier example of.

| Question | Answer |
| --- | --- |
| Is energy harder than charge? | **Yes, for a real reason.** Energy is what moves things in time. Hiding the phase conjugate to charge costs no motion. Hiding the phase conjugate to energy hides time itself |
| Does that rule out gravity on these networks? | **Not by itself.** One shared time blur of $\hbar/2e$ pays for the record, however large the block. Everything inside still moves relative to everything else |
| How big is the blur? | A record good to $6\times10^{-43}$ kg costs 1 ns. One good to $6\times10^{-34}$ kg costs $10^{-18}$ s. Neither matters for ordinary gravity |
| Where does it bite? | On an **exact** constraint, and on recording the energy of **every cell separately** |
| Has this met the project's bar? | **No.** It removes a supposed barrier and sharpens a design rule. It derives no gravity |

## 1. What the published theorems say

**Marolf, [arXiv:1409.2509](https://arxiv.org/abs/1409.2509) (KNOWN).** Two definitions, then two lines.

* *Universal coupling to energy*: whenever a Hamiltonian exists, total energy is a boundary integral of a gauge-invariant local flux.
* *Kinematically local*: gauge-invariant local operators at different places commute at equal times. The Hamiltonian may be as non-local as you like.
* If the two theories share the same time evolution and compatible ideas of where things are, the Hamiltonian is a boundary operator, so it commutes with every interior local observable. Those observables stop moving.

His own discussion says the U(1) version is "far less interesting": local operators that survive must be uncharged. It also says strictly linear spin-2 modes aren't constrained.

**Responses we opened.**

* [Barceló and co-authors, §IV.B](https://arxiv.org/pdf/2108.06582) accept the theorem but say only observables invariant under the *emergent* symmetry must freeze. The microscopic ones needn't. They have no complete nonlinear model.
* **Zongmin Liu, [10.5281/zenodo.21907559](https://doi.org/10.5281/zenodo.21907559) (August 2026) already has a quantitative Marolf bound for codes on tensor factors.** If a charge $B$ on region T induces the logical Hamiltonian $H$, and a logical operator $A$ can be rebuilt on a disjoint region S with error $\epsilon$, then $\|[H,A]\|\le\Delta_B\,\epsilon$, with $\Delta_B$ the spread of the charge's spectrum (Theorem 3). For an operator swapping two logical states, the best possible $\epsilon$ is set by how distinguishable their charge readings are (Theorem 10). That is most of what this job asked for. It's a preprint and we found no referee record.
* [Geng, Jafferis, Shrivastava and Tata, §3.4](https://arxiv.org/pdf/2512.18912) work inside gravity. They dress a bulk operator to an interior clock so that it commutes with the boundary energy up to $O(e^{-S})$. That is the escape we find below, in a finite form.

**Weinberg–Witten (KNOWN).** A theory with a Lorentz-covariant, conserved stress tensor can't contain massless particles of spin above 1 that carry its energy and momentum. We used the re-derivation in [Porrati, §2](https://arxiv.org/pdf/0804.4672) and Barceló §IV.A, not the 1980 original. Real gravity escapes because its stress tensor isn't gauge-invariant. A lattice escapes at once because it isn't Lorentz-invariant. So this gives no bound on a finite network, only on its Lorentz-invariant limit.

**The split property ([Raju, arXiv:2110.05470](https://arxiv.org/pdf/2110.05470), KNOWN).** Ordinary theories let you set the state inside and outside independently, given a collar between them. Tensor factors make it trivial. Raju says charge doesn't break it, because compensating charge fits in the collar. In gravity it fails: observables near infinity fix the whole state. That is much stronger than reading one number, and nothing below reproduces it.

## 2. The trade-off for a finite network

Setting: finite network, total Hamiltonian $H$ (bounded local terms), pure state $\psi$, region A. A *record* is any Hermitian $M$ supported outside A. Its error is $e(M)=\mathrm{Std}_\psi(H-M)$, so a constant offset is free. Units $\hbar=1$. If $\psi$ is mixed, count its purifier as outside. For the energy $h_A$ of A alone, $M$ and $h_A$ commute and $e$ is the true reading error. For total $H$ it is an rms mismatch.

**Result 1, speed limit (PROVED, elementary).** For every observable $O$ on A,
$$ |d\langle O\rangle/dt| \le 2\,e(M)\,\mathrm{Std}(O). $$
*Proof.* $M$ commutes with $O$, so $d\langle O\rangle/dt=i\langle[H,O]\rangle=i\langle[H-M,O]\rangle$. Apply Robertson's inequality. $\square$

This is the Mandelstam–Tamm limit with the energy spread replaced by the outside record's error. It needs no code space and no bound on $M$. That matters because Liu's Appendix B notes that norm bounds are empty when the boundary energy is unbounded.

**Result 2, it is sharp (KNOWN).** $\min_M e(M)=\tfrac12\sqrt{F_t(A)}$. This is [Marvian's Theorem 3](https://arxiv.org/pdf/2112.04694) for $H_A+H_{\rm out}$, and the purification method of [Escher, de Matos Filho and Davidovich](https://arxiv.org/abs/1201.1693). [Faist and co-authors, Theorem 1](https://arxiv.org/pdf/2207.13707) prove the matching statement for what leaks to an environment.
*Why it extends to a coupling across the cut.* The part of $H\psi$ that isn't $\tfrac{i}2L\psi$, with $L$ the optimal inside observable, leaves $\rho_A(t)$ unchanged to first order. It therefore has the form $M\psi$ for a Hermitian $M$ outside, if $\rho_A$ has full rank. Otherwise read $F_t$ as the Bures-distance version.

**Result 3, waiting for a tick (PROVED from 2 and the known Bures-length argument).** If the record error is at most $e$ throughout, A needs at least $\pi\hbar/2e$ to reach a state perfectly distinguishable from its start. A single two-level clock saturates it.

**Result 4, delay (PROVED, routine).** Let the record be read later, at $T$, on sites a distance $d$ from A. Then
$$ |d\langle O\rangle/dt|\le 2\,e_T\,\mathrm{Std}(O)+\|[M(T),O]\| ,$$
and a Lieb–Robinson bound makes the last term at most $C\|M\|\|O\|e^{-(d-vT)/\xi}$. Before the light-crossing time a delay buys nothing beyond this tail. Afterwards the bound is empty, as it should be: the news has had time to arrive. **So a delayed record is ordinary physics and says nothing about gravity.** The gravitational feature is the record being right already.

**Result 5, pushing energy in (PROVED, elementary).** Let $U$ act inside A and change the mean energy by $\Delta$. The rms errors before and after, offsets included, satisfy
$$ r(\psi)+r(U\psi)\ge|\Delta|-\|[M(T),U]\| . $$
Nothing outside has changed, so the record can't follow. If every local unitary is allowed, some state is misread by at least half the largest $\Delta$. A record good to $e$ therefore needs inside operations that conserve energy to about $2e$, paid for by a battery that is also inside.

**Result 6, how far a dressed operation must reach (KNOWN, Uhlmann).** To imitate a dressed operation that takes $\psi$ to $\psi'$, the best unitary confined to A leaves a vector error of exactly $\sqrt{2-2F}$, where $F$ is the fidelity between the outside states of $\psi$ and $\psi'$. If the outside record tells them apart perfectly, $F=0$ and no confined operation gets anywhere near.

**Result 7, the price can be paid once (PROVED by construction from KNOWN parts).** Take any block with Hamiltonian $H_A$ and any state $\sum_E a_E|E\rangle$. Attach an outside pointer whose reading, given $E$, is a pure Gaussian packet centred on $E$ with standard deviation $e$. Then:

* one fixed record has error exactly $e$ for **every** state of the block;
* inside, the only effect is a random time shift of standard deviation $\hbar/2e$, the same for all parts;
* anything that commutes with $H_A$, including every relation between parts of the block, is exactly unchanged.

So Marolf's "frozen" means *frozen against outside time*. One clock inside can still time another. This is the usual story of losing a [shared reference frame](https://arxiv.org/abs/quant-ph/0610030), applied to time. The pointer here is prepared by hand and joined to the whole block. Making local dynamics keep it up to date is open.

## 3. Why energy is not just another charge

Emergent gauge fields from qubits exist, and [Hastings and Wen](https://arxiv.org/abs/cond-mat/0503554) argue that no local perturbation of such models breaks the emergent local gauge invariance. So why not energy?

| | Charge Q | Energy H |
| --- | --- | --- |
| Exact outside record means | the inside has no phase conjugate to Q | the inside has no clock set to outside time |
| Operations left inside | neutral ones | energy-conserving ones |
| Do those operations move in time? | **Yes.** H is neutral and still acts on them | **No, by definition** |
| Densities in neighbouring cells | commute | don't commute if energy flows between them |
| Best record error as the shell is moved out | can be zero | at least $\tfrac\hbar2\sqrt{F_t}$ of any clock inside, at every distance |

**The low-energy subspace is not a way out.** Penalty terms can confine the states to a subspace, as they do for star terms. But Results 1 to 3 hold state by state, so they hold inside any subspace. What the subspace buys is a restriction on which operations keep the record right.

**It isn't a matter of convention.** Renaming the tensor factors can move the record next to the operator, but then "inside" and "outside" no longer mean what they did. That is Marolf's non-locality.

**A disagreement with Liu, on one point.** Their §VIII.D says emergent gauge theory survives because its constraint is only approximate ($\eta>0$). That isn't needed. [gauge.py](gauge.py) builds a Z2 gauge ring from qubits with local star penalties that commute with the Hamiltonian. The code is exactly preserved, the charge record is exact, and neutral local operators still move. Their Theorem 3 isn't violated: a *charged* operator simply can't be rebuilt locally. We'd change our mind if they meant only models with perturbed constraints. This doesn't affect the theorems.

**Result 8, a separate record for every cell stops the flow (PROVED).** Let matter have cell energies $h_x$, and let a *different* tensor factor (a field) hold records $f_x$ with errors $e_x$. Then in that state:

* mean energy flow obeys $|\langle i[h_x,h_y]\rangle|\le2\min(e_x\mathrm{Std}\,h_y,\;e_y\mathrm{Std}\,h_x)$;
* the matter state obeys $\|[\rho,h_x]\|_1\le2e_x$ for every cell;
* if nothing but the identity commutes with all the $h_x$, then $\|\rho-1/D\|_2^2\le 4p_{\max}\sum_xe_x^2/\lambda$. Here $D$ is the matter dimension, $p_{\max}$ the largest eigenvalue of $\rho$, and $\lambda$ the smallest non-zero eigenvalue of $\sum_x\mathrm{ad}(h_x)^2$. Perfect records leave completely featureless matter.

*Proof.* The first is Result 1 with $h_x$ in place of $H$. For the others write $\psi$ as a matrix $\Psi$, and $R=h_x\Psi-\Psi f_x^T$ with the offset absorbed, so $\|R\|_2=e_x$. Then $[h_x,\rho]=R\Psi^\dagger-\Psi R^\dagger$. That gives $\|[h_x,\rho]\|_1\le2e_x$ and $\|[h_x,\rho]\|_2\le2e_x\sqrt{p_{\max}}$. Sum the squares over $x$ and use the gap. $\square$

It doesn't matter whether the $f_x$ commute. For charge the same steps are harmless, because the $n_x$ commute with each other and the state can be a mixture of charge patterns joined by flux.

**What this points to.** If exact cell-by-cell records are wanted, matter and field energy can't sit in separate factors. The recorded energy must include the field's own, and since the constraints $G_x$ must all vanish together, so must every commutator $[G_x,G_y]$. That brings in extra constraints on energy flow. General relativity has this structure, with energy and momentum constraints that close on each other. Whether a finite local network can have it with anything still moving is **open**.

## 4. What it means for the joint ledger

**Could an F13 to F15 network have a gravity-like limit, even in principle?** With an exact, already-correct record of energy and laboratories set to the external tick: no. With a record of finite error: L4 doesn't stop it.

| [Ledger](../../joint-network-limit/LEDGER.md) row | Effect |
| --- | --- |
| Records, clocks and the same budget | **Direct.** Each cell's counter has orthogonal successive ticks of length $\tau=\pi/J$. Result 3 puts any outside record of that cell's energy at error $J/2$ or worse at some moment. The counter as designed, in a pure state, gives about $0.58J$ |
| Same row, whole block | $n$ separate pure counters give an error of $0.58J\sqrt n$. One shared blur would bring that down to order $J$ for any $n$ |
| Translation to a proper interval, compiled version | **Direct.** Pulses are timed and powered from outside. A pulse that changes the inside energy by $W$ makes the record wrong by at least $W/2$ before or after it, until light could cross. The model allows up to $2J$ of work per pulse |
| Interactions to retained evidence | A sealed archive outside may hold the energy record. It costs the block its phase against the external tick, which must be charged |
| Reconstructed geometry to gravity | **One supposed barrier removed, nothing gained.** R568 still stands: an energy record doesn't fix the response |
| Feedback to wiring, pilots, shape to order | Not affected |

**Decision for the other session.**

1. **Don't give up tensor factors or the fixed Hamiltonian because of Marolf.** That isn't the smallest change.
2. **The smallest change is to the laboratories.** Put the battery and clock inside the block, allow only operations that conserve the block's energy to about $2e$, and time cells against each other, not the external tick.
3. **Add one line to the budget:** the record's error $e$ and the blur $\hbar/2e$. Claiming both $e$ and external timing better than the blur is a contradiction.
4. **Don't try to record every cell's bare energy in a separate field.** Result 8 shows that stops the flow.
5. **D235 and D236 needn't wait for this.**

## 5. Checks

Each script takes about a second. [identity_lib.py](identity_lib.py) holds shared helpers.

| Check | Result |
| --- | --- |
| [identity.py](identity.py), 200 random states, $H$ coupled across the cut | Least-squares best record and Fisher formula agree to $2\times10^{-14}$. A third route, the Bures distance over a small step, agrees to about $10^{-5}$ on one case per size. No violation of Result 1 with non-optimal records |
| Same file, 9-spin chain, delays 0 to 8, gaps 0, 2, 4 | Result 4 holds in all 21 cases. The commutator is $10^{-12}$ at gap 4, delay 0.25, and grows with delay |
| [gauge.py](gauge.py), 10-qubit Z2 ring, four hop strengths | Charge record error 0. Best energy record error 0.54 to 1.04. A neutral local operator still moves |
| [clocks.py](clocks.py), 1 to 10 clocks, and the ledger's counter | Fixed pointer error 1.0 at every size. Each clock keeps visibility 0.8825 against outside time, and clocks stay perfectly coherent with each other. The counter's own error is 1.57 to 1.81 in units of $1/\tau$, against a floor of $\pi/2$ |
| Same file, 4 spins with cell energies recorded | Flow and distance from featureless stay under Result 8's bounds and go to zero with the error |

## 6. Prior work and what we add

Searched on 29 December 2026: arXiv, Zenodo and the web, for Marolf's theorem and responses, covariant codes, noisy metrology, gravitational dressing, clocks and constraints. Two or three passes per topic, not an exhaustive search.

* **KNOWN:** Results 2 and 6, and the ingredients of 3 and 7. Marolf's conclusion. Liu's operator version.
* **Covariant codes:** [Faist and co-authors](https://arxiv.org/abs/1902.07714) bound codes that carry a continuous symmetry and correct erasure. [Liu and Zhou](https://arxiv.org/abs/2111.06355) treat approximate symmetry. We didn't work through either proof. Zongmin Liu explains how a charge sitting on one region differs from their setting.
* **We found no earlier example of:** Result 2 used as the price of an emergent energy constraint; the single shared blur as the way round Marolf on a finite network; Result 8. All are short consequences of known tools, so a metrology or covariant-code specialist may call them obvious.
* **Not opened:** the Weinberg–Witten original, Harlow–Ooguri in detail, and most papers citing Marolf.

## 7. Summary

**Best single statement.** *In a finite network, whatever is outside a region can read the energy driving it to rms error $e$ only if nothing inside can tell outside time better than about $\hbar/2e$, and one common time blur of that size is enough.*

* **Hypotheses.** Tensor factors, the same Hamiltonian for the energy and the clock, and rms error in a given state. "Is enough" also needs a pointer joined to the whole block, with no energy crossing the edge meanwhile.
* **Weakest step.** The pointer. We don't show that local dynamics can create one and keep it right while energy flows in and out. Without that, "not forbidden" isn't "possible".
* **What it rules out.** An exact, already-correct outside record of energy together with laboratories set to outside time. Separate good records of every cell's bare energy together with energy flow.
* **What it doesn't rule out.** A finite-error Newtonian-like limit on ordinary tensor factors.
* **Who would use it.** People building emergent gravity from qubits, as a check on what a model claims. The other session, as a budget line. Few others.
* **What we'd see.** Nothing measurable. The blur is far below any test, so there is no prediction to log.

**For the chain in QUESTION.md.** L4 should be reworded: *an exact record costs all external timing, and an approximate one costs almost nothing.* This weakens L4 as an argument. It also warns L2: an *exactly* unerasable record already contains the frozen interior, so L2 must say whether its record is exact or good to $e$.

**What it leaves open.**

1. Can a local, autonomous network keep an outside record of a block's energy right to a fixed $e$ while energy crosses the edge? Try to kill it with Result 1 applied to blocks that straddle the edge.
2. Is there a finite local network with an energy constraint in every cell, field energy included, whose constraints close and whose matter still moves? A no-go would be a real finite Marolf theorem.
