# Referee report on HEAT.md

D123 · 27 December 2026 · AI-assisted, no specialist review. The referee did not write [HEAT.md](HEAT.md) and has not edited it.

## Verdict in brief

- **The mathematics of Theorems 1 and 2 stands**, once one hidden assumption is written down: coolant batches that arrive at different times must not be entangled with each other. Without it there is a counterexample.
- **The headline is not ours.** John Tripodo, "The entropy budget of a quantum machine: a sharp heat and purification frontier", [Hexagon 2612.06790](https://hexagonmath.org/2612.06790), dated 23 December 2026, Theorem 10, has the same floor of $2\gamma+1/T_\varphi$ bits per second per logical qubit. It covers any code and any decoder, with a free classical record. The proof is essentially the same. HEAT.md should mark this part **KNOWN** and credit it.
- **One corollary fails as written.** The logarithmic lifetime "with no export" is false for thermal noise. The matching "rare refresh" row in the escapes table is false for thermal and for dephasing noise.
- What is left over is modest: thermal product noise with its bath entropy counted, general coolant, the $T_1$ and $T_2$ form, the clean-qubit statement, and the explicit area corollary. No part of it is a breakthrough.

## 1. Verdict on each statement

| Statement | Verdict |
|---|---|
| Theorem 1 | **Stands with correction.** State the coolant assumption (section 2). For unital noise it is **KNOWN** (Tripodo, Theorem 10). |
| Theorem 2 | **Stands with the same correction.** **KNOWN** (Tripodo, Lemma 9 and Theorem 10). |
| $T_1$, $T_2$ corollary | **Stands with correction.** The dephasing must be in the eigenbasis of $\sigma_i$. The gap $T_1<T_2\le2T_1$ can be closed at infinite temperature (section 4). |
| Clean-qubit corollary | **Stands**, but the wording is loose (section 5). |
| Logarithmic lifetime with no export | **Fails** for thermal $\sigma_i$. Stands for $\sigma_i=I/2$. |
| "$N$ must grow like $e^{\gamma t}$" between exports | **Fails** in general. Needs depolarising noise and no blank memory in $M$. |
| Constants 2, 7.75, 7.9 and 3.8 in section 4 | **Stand** as arithmetic: 7.745 at 2.12% with $N/k=1.223$, 7.918 at 11.6%, and 3.806 at 5.52%. The code facts behind them remain unchecked, as HEAT.md says. |
| Surface corollary | **Stands with correction** (section 6). |
| "What equilibrium requires" | The inequality **stands**. The sentence "slow collective relaxation is the only door" is **not proved**. |
| Mixed case | **Stands** for Markovian thermal dynamics plus replacement noise. A cleaner proof is in section 7. |
| Escapes table | "Rare refresh" **fails** as stated. The other rows stand as rough statements. |
| Factor of two between classical and quantum bits | **Stands**. The missing line is in section 7. |
| Numbers in section 7 of HEAT.md | **Stand.** Every entropy, power, flux and crossover figure was recomputed. The KIDE specification was not reopened. |

## 2. The counterexample that exposes the hidden assumption

H2 and the definition of $B$ say that coolant "arrives uncorrelated with the rest". They do not say that a later batch is uncorrelated with an *earlier batch*. The proof needs this twice: in Step 1, where later coolant must be "fresh", and in the export definition, where joint and summed entropies are treated alike.

**Protocol.** Take $k=N=1$, $M$ with 2 bits, and two coolant qubits $B_1B_2$ in a Bell pair. The total incoming entropy is zero.

1. At time $0^+$, $B_1$ arrives. Make a Bell measurement on the data and $B_1$. Store the two outcome bits in $M$ and expel $B_1$, now pure.
2. Let the noise act on the empty register for any time $T$.
3. At time $T$, $B_2$ arrives. Correct it using $M$ and swap it into $A$.

**Result.** The data come back perfectly. The joint export is 1 bit for every $T$. Theorem 1 demands at least $2\gamma T-4$ bits. An exact density-matrix run gave fidelity 1 and export 1.000 bit, where the bound at $\gamma T=100$ would be 196 bits.

Nothing returned, so H3 as worded is obeyed. The data waited in coolant that had not yet arrived. In spirit this is the hidden quantum store that H3 meant to forbid.

**Correction needed.** Add to H3: "Incoming coolant is in a product state across arrival times. Entangled pairs supplied in advance count as part of $A$." Shared classical randomness between batches does not break the argument, provided every entropy is conditioned on it. With product inputs, the joint export is at most the sum of the separate exports, so the theorem holds for either definition. The joint entropy is the stronger choice for a lower bound. Correlations between *outgoing* batches do no damage.

**Other attacks that failed.**

- **Data held in $M$.** A classical register cannot give $S(R|\cdot)<0$. This is Step 2.
- **Teleportation within $A$.** The waiting half is in $A$ and is noisy.
- **A large initial resource state.** It enters only through $N$ in the bracket.
- **Noise used as a refrigerator.** Its heat is counted.
- **Coolant that interacts for a finite time.** While it holds data it must count as $A$. HEAT.md should say so.

## 3. Independent derivation and line check

The derivation was done from H1–H4 before the proof was compared.

- **Step 1** is right and slightly generous. The unnormalised reference has weight $1/2$ on $\Phi$ and $3/2$ off it, which gives $1-\varepsilon-\varepsilon\log_23-h(\varepsilon)$. HEAT.md uses the smaller $1-2\varepsilon-h(\varepsilon)$. It vanishes near $\varepsilon=0.17$, as stated.
- **Step 2** is right. It needs $M$ to have a perfect classical copy in the environment, which H2 supplies.
- **Step 3** is right. With unequal rates, each bracket is non-negative by data processing, so using the smallest $\gamma$ is allowed.
- **Step 4** has the correct sign. With $\log_2\sigma_i=-H_i/(k_BT\ln2)-\log_2Z_i$, the quantity $\gamma\sum_i\mathrm{tr}(\sigma_i-\rho_i)\log_2\sigma_i$ is the heat given to the bath divided by $T$, in bits.
- **Continuous control** is allowed. Unitary control leaves $S(AMB|R)$ fixed, so the control and noise terms in the rate simply add. For states without full rank the rate may be infinite, so integrate over finite steps and use concavity.
- **Theorem 2** is right, including the order in which $B$ is discarded.
- **Units** are consistent. Rates use natural time and entropies use bits.

**A stronger form (PROVED here, not independently checked).** The Clausius term diverges as the bath temperature goes to zero. For a cold bath it can then satisfy the bound alone, which makes the floor nearly empty. It also overstates the entropy a cold bath actually receives. If each replacement is a swap with a fresh $\sigma_i$, the bath's real change per event is $S(\rho_i)-S(\sigma_i)$. By concavity,
$$\dot S(AX)+\gamma\sum_i[S(\rho_i)-S(\sigma_i)]\ge\gamma\sum_iI(i:{-i},X)\ge\gamma\,I(A:X)\ge2\gamma k'.$$
The middle step uses $\sum_iS(i|{-i},X)\le S(A|X)$ and subadditivity. This works for any $\sigma_i$, including pure states, and is never weaker than the Clausius version, because the difference is $D(\rho_i\|\sigma_i)\ge0$. On 3000 random and sparse states of up to five qubits it was never violated beyond rounding, and it was met with equality.

## 4. $T_1$ and $T_2$

The split into replacement at $1/T_1$ and dephasing at $1/T_2-1/T_1$ is correct for $T_2\le T_1$, and the floors add. The dephasing must not disturb populations in the energy basis, or an extra heat term appears.

**Closing the gap at infinite temperature (PROVED here, not independently checked).** For relaxation towards $I/2$ with $T_2=2T_1$, the generator is $\frac1{2T_1}(E_x+E_y-2)$, where $E_x$ and $E_y$ are complete dephasings in the $X$ and $Y$ bases. Theorem 2 applies to each. Adding pure dephasing at rate $1/T_2-1/2T_1$ gives
$$\text{export rate}\ge k'\Bigl(\frac1{2T_1}+\frac1{T_2}\Bigr)\quad\text{for all }T_2\le2T_1.$$
When $T_2\le T_1$, the form in HEAT.md is better. At finite temperature the case $T_1<T_2\le2T_1$ is still open here. It matters, because good superconducting qubits can sit in that range.

## 5. The no-export and clean-qubit statements

**The logarithmic lifetime fails for thermal noise.** The proof needs $\mathcal D$ to be unchanged by unitaries on $A$. That holds only when $\sigma$ is proportional to the identity. For $\sigma=\mathrm{diag}(0.99,0.01)$, one bit flip takes $\mathcal D$ from 0 to 6.5 bits. The starting value can also exceed $N+k$.

This is a known physical effect. Ben-Or, Gottesman and Hassidim ([1301.1995](https://arxiv.org/abs/1301.1995), Theorems 1.1 and 6.1) show that non-unital noise below threshold allows computation for *exponential* time with no fresh qubits. HEAT.md cites this paper but labels a contradicting corollary PROVED. Restrict it to $\sigma_i=I/2$. That case is also Tripodo's Theorem 11, part 3.

**Rare refresh.** Exponential growth of $N$ with the waiting time fails in three ways.

- For thermal noise, by the result above.
- For dephasing, clean spare qubits can be stored in advance. The same paper stores for polynomial time (Theorem 5.1), and Tripodo's Theorem 11, part 4, reaches a time of order $n/k$.
- For depolarising noise, if $M$ has blank space. Then unitaries on $AM$ can refresh $A$ from $M$, with no growth in $N$. This is the "dumping entropy inside" escape.

The average export floor is unaffected.

**Clean qubits.** The inequality is right. But $\mathcal D=N-S(A|MBR)$ can exceed $N$, up to $N+k$ for a perfect encoded state. It measures purity *given* the controller's record, the departed coolant and the reference. "Counts the clean physical qubits" should be "bounds the number of clean qubits". "Nearly random" should be "nearly random given the record".

## 6. The surface corollary

The geometry is correct, including Jung's constant. Four conditions should be stated.

1. The heat passed to the noise bath must also leave the ball. Any bath inside must have finite entropy capacity.
2. $J$ must bound the same quantity the theorem counts. A limit $J\le sv$ on real carrier entropy does not bound heat divided by $T$ when carriers fly out into a much colder region. The stronger form in section 3 removes this problem if the noise is modelled as swaps.
3. Any quantum memory outside the ball that is entangled with later coolant counts as part of the machine.
4. The error $\varepsilon$ must stay fixed as $T$ grows.

The idea of an area limit is known, as HEAT.md says. What is added is a constant in front of $k$.

## 7. Equilibrium and mixed cases

**Equilibrium.** The one-line inequality is correct. $\alpha$ must be a constant that holds with every bystander, known as a complete modified logarithmic Sobolev constant. That name should be given. The proof shows only that $\alpha\to0$ is *necessary*. It does not show that the slow relaxation must be collective or self-correcting. Calling the dissipation "entropy production" also assumes $\omega$ is the Gibbs state at the bath temperature.

**Mixed case.** A direct proof is cleaner than calling the bath a controller. For Markovian thermal dynamics with detailed balance, the system entropy rate plus heat over temperature is non-negative (Spohn's inequality). The replacement part adds at least $2\gamma'k'$. The rates add, so the total export is at least $2\gamma'k'$. This does not cover baths with memory. "Stray radiation" is only an example if it really acts as independent replacement noise.

**Classical bit.** Step 2 is not needed. Without $M$, $I(A:BR)\ge I(A:R)\ge k'$, even if the coolant carries a copy away. So the floor is $\gamma k'$.

## 8. Numerical checks

Independent code, exact density matrices.

- **Five-qubit code with a reference.** Up to two refresh cycles, keeping the full syndrome record. Seven runs covered depolarising, thermal ($0.8/0.2$ and $0.99/0.01$), dephasing and mixed noise. The entropy budget held every time. Export was 16 to 27 times $2\gamma k'T$ (or its dephasing equivalent). The full bound with its bracket is negative for such short runs, so these runs test the rate and not the final formula.
- **Long runs of the same code.** Exact Pauli bookkeeping makes the bracket matter. At $\gamma T=8$ with $\varepsilon=0.044$, export was 401.5 bits against a bound of 4.5. At $\gamma T=10$ with $\varepsilon=0.028$, it was 539.8 against 9.3. The bound holds and is loose by a factor of 35 or more for this code.
- **Random states.** The rate inequality in Steps 3 and 4 held on 3000 states, with thermal weights down to $10^{-6}$. The $T_2=2T_1$ inequality held on 1500 states.

These runs are consistent with the theorem. They do not prove it.

## 9. Originality

| Source, opened | What it already has | What HEAT.md adds |
|---|---|---|
| **Tripodo, [Hexagon 2612.06790](https://hexagonmath.org/2612.06790), 23 December 2026**, Lemma 9, Theorems 10 and 11 | Depolarisation raises $S(QR)$ at a rate of at least $\gamma I(R{:}Q)\ge2\gamma I_c$, and dephasing at least $I_c/T_\varphi$. To hold $k$ logical qubits, removal must be at least $2\gamma+1/T_\varphi$ bits per second each, for "any code, any decoder", with adaptive control and a noiseless record. The boundary term is of order $n$. It also has the heat floor $k_BT\ln2\,(2\gamma+1/T_\varphi)$, the logarithmic sealed lifetime, and a limit on how far thermal jumps can help. | Damage done by thermal relaxation (Tripodo says "we do not charge" for it). General coolant, not only resets and measurements. The area corollary. The clean-qubit and equilibrium remarks. |
| Nayak, Chitambar and Varshney, [2406.05599](https://arxiv.org/abs/2406.05599), Lemma 4 | For a memory with $k$ logical qubits, the refresh step must remove at least $\min S(RM)$ after noise in every cycle, over states with coherent information at least $k$. Independent of the code. | It assumes the state is fully restored each cycle, and gives no explicit rate in $k$. |
| Ben-Or, Gottesman and Hassidim, [1301.1995](https://arxiv.org/abs/1301.1995), Theorem 5.2 | The reference and conditional-entropy method, for lifetime under dephasing. | A rate. |
| Baumann, Stein and Linnhoff-Popien, [2610.26228](https://arxiv.org/abs/2610.26228), Theorem 1 and supplement VI and VIII | An entropy budget per time step, including amplitude damping and measurements. $k$ there means *fresh* qubits, not logical qubits. No feedback. | A floor per logical qubit, with feedback. |
| Poem-Kalogerakis, [2612.14608](https://arxiv.org/abs/2612.14608), Eqs. (65)–(66) | Export of about $\gamma_0N_{\rm phys}$, an estimate rather than a theorem. | A bound in $k$. |
| Czartowski and Binder, [2609.03825](https://arxiv.org/abs/2609.03825), abstract | Work floor from the syndrome entropy of a given code. | Independence of the code. |
| Bossard, Whitney, Ng and Auffèves, [conference abstract](https://phantomsfoundation.com/QUANTUM/2025/Abstracts/2025_Bossard_Elisa_335.pdf), 2025 | Entropy production of one noisy bit-flip memory. No general bound in the abstract. | Generality. |
| Cerny, [Zenodo 18356345](https://zenodo.org/records/18356345), January 2026, **abstract only, the file is restricted** | Claims a heat floor for any code, set by the information erased in syndrome extraction and reset, and a resulting cap on throughput. | The abstract gives no floor in terms of $k$ and the noise rate. We could not check the text. |
| Hong Enriquez, [Zenodo 18921524](https://zenodo.org/records/18921524), March 2026, abstract | Landauer costs for given stabiliser codes. | Independence of the code. |

Tripodo's page says the work is mainly AI-generated and that no part was personally checked by a human. Its formal verification does not cover Theorems 10 and 11. That does not affect the priority of the statement. We re-derived the depolarising and dephasing floor and agree with it.

**What was searched.** 27 December 2026. Web search, arXiv, the Zenodo and GitHub search interfaces, Hexagon, and the Semantic Scholar citation lists of quant-ph/9611028, 1301.1995, 2202.00119, 0911.3843, 2411.12805, 2406.05599, 2610.26228 and 2612.14608. Citation lists were read by title only. Tripodo's paper appeared in five of them. GitHub was searched by repository name and description, not by code. The two Tripodo manuscripts listed as unpublished could not be read.

## 10. Corrections needed in HEAT.md

1. Credit Tripodo's Theorem 10 in the short answer, section 2 and section 9. Mark the depolarising and dephasing floors KNOWN. Remove "We found no earlier statement of the floor in terms of $k$" here and in PRIOR.md.
2. Add the product-coolant assumption to H3, with the counterexample.
3. Restrict the logarithmic lifetime and the $e^{\gamma t}$ claim to depolarising noise with no blank memory. Correct the "Rare refresh" row.
4. State the basis assumption in the $T_1$, $T_2$ corollary.
5. Say that the Clausius term can dominate for a cold bath, or adopt the stronger form in section 3 after a separate check.
6. Add the four conditions to the surface corollary.
7. Change "slow collective relaxation is the only door" to "a vanishing worst-case relaxation rate is necessary".
8. Fix the "clean qubits" wording.
9. Replace "No second agent has refereed the proof" with a pointer to this report.

**Is it a paper?** Not on the floor itself, which is known. A short note could combine the thermal form, the area corollary and the self-correction escape. Specialists would find it useful at most as a clarification.

## What remains open

1. **What is the export floor for thermal relaxation with $T_1<T_2\le2T_1$ at finite temperature?** Good qubits can be in this range. It needs the bystander-stable relaxation constant of a generalised amplitude-damping generator.
2. **How large is the true constant for depolarising noise?** It lies between 2 and the 7.75 of the ideal-code estimate. The five-qubit code sits near 70.
3. **Does pre-shared entanglement give a real saving?** Long-lived entangled pairs kept elsewhere move the noise to another place. A bound that charges for that store would close the loophole properly.
