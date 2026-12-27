# Does removing heat force an error-corrected machine to grow like its surface?

D123 · 27 December 2026 · AI-assisted, no specialist review. Prior work is in [PRIOR.md](PRIOR.md). Corrected the same day after an [AI referee report](REVIEW.md). Section 10 lists what changed.

**Short answer.** Sometimes, and only under a named assumption about the noise. The main bound is not ours.

- The idea that active error correction needs a private heat path for each cell, which uses up a dimension of space, is **KNOWN**. Gács and Reif wrote it down in 1988 for classical cellular arrays.
- If every qubit suffers independent depolarising noise at rate $\gamma$, any machine protecting $k$ logical qubits must remove at least about $2\gamma k$ bits of entropy per unit time. This holds for any code, layout or controller, even with perfect gates and a perfect classical record. It is **KNOWN**: [Tripodo, "The entropy budget of a quantum machine"](https://hexagonmath.org/2612.06790), 23 December 2026, Theorem 10. We reached the same floor separately, four days after that date, by essentially the same proof.
- A universal area law for every quantum memory is **FALSE** if either of two 2026 preprints is right. A memory in thermal equilibrium escapes it, and the preprints claim such memories exist in three dimensions.
- The bound "entropy export is at least a constant times the number $N$ of *physical* qubits" is **FALSE** as stated. A fully mixed qubit gains no entropy.
- What we add is modest. We extend the floor to thermal replacement noise with its bath entropy counted, and to general coolant. We state a limit on clean physical qubits, and an area corollary with its constant: $k\lesssim2\pi JR^2/\gamma$ in a ball of radius $R$, where $J$ is the largest entropy flux.

This does not cap the size of a quantum computer. It constrains shape and cooling. At present parameters the floor sits many orders of magnitude below what cooling systems can carry.

## 1. Setting

Entropies are in bits. $\ln$ is the natural logarithm.

**Systems.**

- $R$: an untouched, noiseless reference of $k$ qubits. It starts maximally entangled with the logical qubits. It is a bookkeeping device for "the machine preserves an unknown state".
- $A$: all $N$ physical qubits that can hold quantum information.
- $M$: a perfect classical memory with $|M|$ states. It holds syndromes, decoder state and flags.
- $B$: everything the controller brings in or throws out, called coolant. It covers fresh qubits, reset baths, photons and coolant fluid. It arrives uncorrelated with the rest. While coolant is holding logical data inside the machine it counts as $A$.

**Assumptions.**

- **(H1) Noise.** Each qubit of $A$ is independently replaced by a fixed full-rank state $\sigma_i$ at rate $\gamma$ at all times. The generator is $\mathcal L(\rho)=\gamma\sum_i(\sigma_i\otimes\mathrm{tr}_i\rho-\rho)$. Depolarising noise is $\sigma_i=I/2$. Thermal relaxation to a bath at temperature $T$ is $\sigma_i=e^{-H_i/k_BT}/Z_i$. If rates differ, $\gamma$ is the smallest.
- **(H2) Control.** Between noise events the controller applies any unitary on $AMB$, conditioned on $M$ in any way, instantly and without error. Dephasing of $M$ keeps it classical. Extra noise only helps the lower bound, provided it is included in the entropy count.
- **(H3) No hidden quantum store.** Outgoing coolant never returns. Anything that does return counts as part of $A$ or $M$, so a quantum delay line belongs in $A$ and suffers the noise. **Incoming coolant is in a product state across arrival times.** Entangled pairs supplied in advance count as part of $A$. Shared classical randomness between batches is harmless if every entropy is conditioned on it.
- **(H4) Success.** At the final time $T$, a decoder acting on $AM$ recovers each logical qubit with entanglement fidelity at least $1-\varepsilon$, where $\varepsilon\le 1/2$.

**Why H3 needs the product condition.** An earlier version left it out, and without it Theorem 1 is **FALSE**. The referee's counterexample has $k=N=1$ and two coolant qubits $B_1B_2$ in a Bell pair. When $B_1$ arrives, make a Bell measurement on the data and $B_1$, keep the two outcome bits in $M$, and expel $B_1$. Wait for any time. When $B_2$ arrives, correct it using $M$ and swap it in. The data return perfectly with one bit of export, however long the wait. They were sitting in coolant that had not yet arrived. The long-lived entangled pair is a noiseless quantum store under another name.

Set $h(x)=-x\log_2x-(1-x)\log_2(1-x)$ and
$$k'=k\,\bigl(1-2\varepsilon-h(\varepsilon)\bigr).$$
For $\varepsilon=10^{-3}$, $k'\approx0.987\,k$. The bound says nothing once $\varepsilon\gtrsim0.17$.

**Export.** $\Delta S_{\rm out}$ is the entropy of all outgoing coolant minus that of all incoming coolant, plus the Clausius entropy (heat over temperature) passed to the noise bath. The last term vanishes for depolarising noise.

**Warning for cold baths.** The Clausius term diverges as the bath temperature goes to zero. It can then satisfy the bound alone and make it nearly empty. It also overstates the entropy a cold bath really receives. The review offers a stronger form, given in section 2.

## 2. The theorem

**Theorem 1 (PROVED; KNOWN for depolarising noise, Tripodo Theorem 10).** Under H1–H4,
$$\boxed{\;\Delta S_{\rm out}\;\ge\;2\gamma k' T-\bigl(N+\log_2|M|+k\bigr)\;}$$
So the long-run average export rate is at least $2\gamma k'$ bits per unit time. The bracket is the entropy that can be hidden inside the machine once. It does not grow with $T$.

**Theorem 2, dephasing (PROVED; KNOWN, Tripodo Lemma 9 and Theorem 10).** Replace H1 by complete dephasing of each qubit in a fixed basis at rate $\gamma_\phi$. Then the same statement holds with $2\gamma k'$ replaced by $\gamma_\phi k'$.

**Corollary, $T_1$ and $T_2$ (PROVED; KNOWN at infinite temperature, as a case of Tripodo's Theorem 10).** Suppose populations relax at rate $1/T_1$, coherences decay at rate $1/T_2$, and $T_2\le T_1$. The dephasing must act in the eigenbasis of $\sigma_i$. Otherwise it disturbs the populations and an extra heat term appears. The generator is replacement at rate $1/T_1$ plus dephasing at rate $1/T_2-1/T_1$. The two floors add, so
$$\text{export rate}\;\ge\;k'\left(\frac1{T_1}+\frac1{T_2}\right)\ \text{bits per unit time}.$$
The case $T_1<T_2\le2T_1$ is not covered. Good superconducting qubits can sit there.

**Two extras from the review.** Both are proved in [REVIEW.md](REVIEW.md) but have not been refereed. We do not rely on them. We followed both short arguments and found no error, which is not an independent check.

- *Bath-entropy form* (REVIEW.md, section 3). If each replacement is a swap with a fresh $\sigma_i$, count the bath's gain as $S(\rho_i)-S(\sigma_i)$ per event instead of heat over temperature. The floor $2\gamma k'$ then holds for any $\sigma_i$, including pure states. It is never weaker than the Clausius version.
- *Longer $T_2$* (REVIEW.md, section 4). For relaxation towards $I/2$, the export rate is at least $k'\bigl(\tfrac1{2T_1}+\tfrac1{T_2}\bigr)$ for all $T_2\le2T_1$. At finite temperature the range $T_1<T_2\le2T_1$ stays open.

### Proof of Theorem 1

**Step 1: the data must be strongly correlated.** At time $T$, let $\Phi$ be the projector on the maximally entangled state of $R_j$ and its decoded copy $\hat R_j$, and let $\rho$ be their actual state. Then
$$-S(R_j|\hat R_j)=D(\rho\,\|\,1\otimes\rho_{\hat R_j}).$$
Apply the two-outcome test $\{\Phi,1-\Phi\}$. The second argument has weight $\mathrm{tr}\,\Phi(1\otimes\rho_{\hat R_j})=1/2$ on $\Phi$ and total weight 2. Data processing gives $-S(R_j|\hat R_j)\ge(1-2\varepsilon)-h(\varepsilon)$. Decoding cannot lower $S(R_j|\cdot)$, and conditional entropy is subadditive, so
$$S(R|AM)\le\sum_jS(R_j|AM)\le-k'. \tag{1}$$
By H3, everything done between times $s$ and $T$ is a channel on $AM$ using fresh coolant, uncorrelated with anything present at time $s$. So (1) holds at every earlier time $s$ too.

**Step 2: nobody else has the data.** Let $B$ be all coolant that has already left or not yet arrived. Purify $RAMB$, giving the classical $M$ a copy $M'$ in the purifying system, whose other part is $E$. For a pure state $S(R|AM)=-S(R|BM'E)$. Strong subadditivity gives $S(R|BM')\ge S(R|BM'E)\ge k'$. Since $M$ is classical, $S(R|BM)=S(R|BM')$. Also $S(R|AMB)\le S(R|AM)\le-k'$. Hence
$$I(A:R\,|\,MB)=S(R|MB)-S(R|AMB)\ge2k'. \tag{2}$$

**Step 3: noise dissipates at least $\gamma$ times the total correlation.** Write $X=MBR$, $\sigma=\bigotimes_i\sigma_i$, and $\mathcal D=D(\rho_{AX}\|\sigma\otimes\rho_X)$. For each $i$, let $-i$ mean $A$ without qubit $i$. The noise changes $\mathcal D$ at the rate
$$-\dot{\mathcal D}=\gamma\sum_i\Bigl[\mathcal D-D(\sigma_i\otimes\rho_{-i,X}\|\sigma\otimes\rho_X)+D(\sigma_i\otimes\rho_{-i,X}\|\rho_{AX})\Bigr]\ge\gamma\sum_i\Bigl[\mathcal D-D(\rho_{-i,X}\|\sigma_{-i}\otimes\rho_X)\Bigr].$$
The $i$-th bracket on the right equals $-S(i|{-i},X)-\mathrm{tr}\rho_i\log_2\sigma_i$. By strong subadditivity and the chain rule, $\sum_iS(i|{-i},X)\le\sum_iS(i|{<}i,X)=S(A|X)$. Therefore
$$-\dot{\mathcal D}\ge\gamma\Bigl[-S(A|X)-\sum_i\mathrm{tr}\rho_i\log_2\sigma_i\Bigr]=\gamma\mathcal D. \tag{3}$$
Finally $\mathcal D=I(A:X)+D(\rho_A\|\sigma)\ge I(A:MBR)\ge I(A:R|MB)\ge2k'$.

**Step 4: book-keeping.** Unitaries on $AMB$ leave $S(AMB|R)$ unchanged, and dephasing $M$ cannot lower it. The noise changes it by
$$\dot S(AMB|R)=-\dot{\mathcal D}-\gamma\sum_i\mathrm{tr}(\sigma_i-\rho_i)\log_2\sigma_i .$$
The last term, moved to the left, is the entropy gained by the thermal noise bath. So
$$\dot S(AMB|R)+\dot S_{\rm bath}\ge2\gamma k'.$$
Integrate from 0 to $T$. At the end, $S(AMB|R)\le S(AMB)\le N+\log_2|M|+S(B_{\rm out})$. At the start, $S(AMB|R)\ge-k+S(B_{\rm in})$. Rearranging gives the theorem. $\square$

### Proof of Theorem 2

Let $E_i$ dephase qubit $i$ and $E_A=\prod_iE_i$. Concavity of entropy gives $\dot S\ge\gamma_\phi\sum_i[S(E_i\rho)-S(\rho)]=\gamma_\phi\sum_iD(\rho\|E_i\rho)$. The $E_i$ commute, so by the chain rule and data processing
$$\sum_iD(\rho\|E_i\rho)\ge\sum_iD(E_{<i}\rho\|E_iE_{<i}\rho)=D(\rho\|E_A\rho).$$
Discard $B$, which can only lower this. On $RAM$ it equals
$$[S(R|AM)_{E_A\rho}-S(R|AM)_\rho]+[S(AM)_{E_A\rho}-S(AM)_\rho].$$
After full dephasing both $A$ and $M$ are classical, so the first entropy is at least 0. The first bracket is therefore at least $k'$, and the second is at least 0. Then repeat Step 4. $\square$

**A trap we checked.** $B$ must be discarded *before* using "the dephased state has $S(R|\cdot)\ge0$". Otherwise dephasing can act as a teleportation measurement and hand the data to $B$. In that example $S(R|A_{\rm deph}B)=-1$. The total entropy still rises by 2 bits, in line with the theorem.

**Checks (NUMERICAL).** On random states of up to five qubits, inequalities (2) and (3), and the inequalities for full and infinitesimal dephasing, were never violated. The full-dephasing inequality and (2) were met with equality. This tests the lemmas on small systems. The [referee report](REVIEW.md) re-derived the proof from H1–H4, corrected H3, and ran its own checks. The extra material in section 2 and the paragraph on classical input and output have not been refereed.

## 3. What this says about physical qubits

**Corollary (PROVED).** Let $\bar{\mathcal D}$ be the time average of $\mathcal D$. For depolarising noise $\mathcal D=N-S(A|MBR)$. This bounds the number of clean qubits from above. It can exceed $N$, up to $N+k$ for a perfect encoded state, because it measures purity *given* the controller's record, the departed coolant and the reference. The same argument without (2) gives
$$\bar{\mathcal D}\le\frac{\text{average export rate}}{\gamma}+\frac{N+\log_2|M|+k}{\gamma T}.$$

So entropy removal limits the number of *clean* qubits. A machine may fill a volume with qubits, but if export is limited most of them must stay nearly random given the record. If the conditional entropy per qubit is held at or below $s<1$, then $N(1-s)$ obeys the export limit. That is the correct form of the original idea about $N$.

**With no export at all (PROVED for depolarising noise only, and KNOWN).** Take $\sigma_i=I/2$ and $A$ alone, with no $M$ or $B$. Unitaries on $A$ leave $\mathcal D$ unchanged. So $\mathcal D$ falls at least as fast as $e^{-\gamma t}$ from at most $N+k$, and must stay above $2k'$. Hence
$$T\le\frac1\gamma\ln\frac{N+k}{2k'}.$$
This is the logarithmic lifetime of Aharonov et al. and Pastawski et al., and Tripodo's Theorem 11, part 3. Under the same conditions, waiting a time $t$ between exports needs $N$ to grow like $e^{\gamma t}$.

**FALSE as first written.** We had claimed this lifetime for all noise obeying H1. For thermal $\sigma_i$ a unitary can raise $\mathcal D$. With $\sigma=\mathrm{diag}(0.99,0.01)$ one bit flip takes it from 0 to more than 6 bits. Ben-Or, Gottesman and Hassidim (Theorems 1.1 and 6.1) show that such noise can act as its own refrigerator and allow computation for exponential time with no fresh qubits. The claim about $N$ growing like $e^{\gamma t}$ fails with it. It also fails for dephasing, where clean spares can be stored in advance, and for depolarising noise if $M$ has blank space to absorb entropy.

## 4. How tight is the floor?

All machines here have perfect gates and use large random stabiliser codes with a code rate at the hashing or erasure limit. These are optimistic idealisations. The code facts are standard and were not re-derived or checked at source.

| Noise | Floor, bits per logical qubit per $1/\gamma$ | Ideal code achieves | At |
|---|---|---|---|
| Depolarising | 2 | 7.75 | 2.1% Pauli error per round, $N/k=1.22$ |
| Heralded replacement, herald entropy not counted | 2 | tends to 2 | rare erasures, $N/k\to1$ |
| Heralded replacement, herald entropy counted | 2 | 7.9 | 12% erased per round |
| Dephasing | 1 | 3.8 | 5.5% phase flips per round |

The second row shows that the constant 2 cannot be improved by this kind of argument when the noise announces itself for free. For ordinary depolarising noise the true constant lies between 2 and 7.75. (NUMERICAL minimisation of $H_Q/[(1-H_Q)\gamma\,\delta t]$ with $H_Q=h(p)+p\log_23$ and $\gamma\,\delta t=-\ln(1-4p/3)$.)

## 5. The conditional area law

The idea is KNOWN. The constant in front of $k$ is what we add.


**(H5) Finite flux.** At most $J$ bits of net entropy per unit area per unit time can cross any surface. This is not a law of nature on its own. It follows if carriers have bounded entropy density $s$ and speed $v\le c$, so that $J\le sv$.

**Corollary (PROVED under H1–H5).** Coolant inside the ball at the end adds one more fixed term to the bracket in Theorem 1. So a machine inside a ball of radius $R$, running for a long time, satisfies
$$k'\le\frac{2\pi J}{\gamma}R^2 .$$
Equivalently, its enclosing ball has $R\ge\sqrt{\gamma k'/2\pi J}$. By Jung's theorem its diameter is at least $\sqrt{8/3}\,R$. A signal between its farthest parts then takes at least $\sqrt{8/3}\,R/c\propto\sqrt k$, compared with $k^{1/3}$ for a packed volume.

Four conditions apply.

1. Heat passed to the noise bath must also leave the ball. Any bath inside has finite entropy capacity.
2. $J$ must limit the same quantity the theorem counts. A limit $J\le sv$ on real carrier entropy does not limit heat over temperature when carriers fly out into a much colder region. For depolarising noise the issue does not arise.
3. A quantum memory outside the ball that is entangled with later coolant counts as part of the machine.
4. The error $\varepsilon$ stays fixed as $T$ grows.

The area law beats volume packing only beyond a crossover size. With logical density $\varrho$ per unit volume and $q$ exported bits per logical qubit per second, $R_*=3J/(q\varrho)$.

**Combining with locality bounds.** Baspin, Fawzi and Shayeghi (Theorem 28) bound the qubit overhead of $D$-dimensional local circuits by $\Omega((\log1/\delta)^{1/D})$. The heat bound limits $k$, not the number $N$ of dirty qubits, so the two apply side by side. It does **not** follow that a heat-limited three-dimensional machine pays the two-dimensional overhead. We found no proof either way.

## 6. Attempts to break it

| Escape | Verdict |
|---|---|
| **Memory in thermal equilibrium** | **Escapes.** H1 fails: the noise relaxes towards the interacting Gibbs state, not a product state. Net entropy production in equilibrium is zero. See below. |
| **Correlated noise with a protected subspace** | **Escapes.** Under purely collective dephasing, qubits stored in a decoherence-free subspace produce no entropy. H1 needs independent noise. |
| **Better qubits in bigger machines** | **Escapes** if $\gamma$ falls at least as fast as $1/R$. The theorem fixes $\gamma$. |
| **Cooling by the noise itself** (relaxation at low temperature) | Does not escape. The bath is then the coolant, and its entropy is counted. |
| **Biased or erasure noise** | Changes the constant only: 1 for pure dephasing, 2 for erasure. |
| **Coolant pipes filling the volume** | Do not escape. What flows through them must still cross the enclosing sphere. |
| **Concentrating the entropy** | Does not escape, for the same reason. It does cut the volume of coolant needed. |
| **Reversible syndrome processing** | Does not escape. Unitaries cannot change $S(AMB\vert R)$. |
| **Dumping entropy inside** | Works for a limited time, set by the store's capacity divided by $2\gamma k'$. A store proportional to volume lets a dense machine run for a fixed time at any size. |
| **Rare refresh** | Does not escape the average floor. **FALSE as first written:** we said the qubit count must grow exponentially with the gap. That holds only for depolarising noise with no blank memory in $M$ (section 3). |
| **Entangled coolant supplied in advance** | **Escapes** the theorem unless H3 forbids it. The noise is moved to wherever the pairs are stored. |
| **Slowing down** | Does not help a memory. Reversible classical logic creates less entropy when run slowly. Independent noise on idle data does not wait for the clock. |

### The equilibrium counterexample

Hold a stabiliser Hamiltonian at a fixed low temperature with its thermal encoding, $\rho_L\otimes$ Gibbs. The state is almost stationary, so the entropy production is almost zero. The logical state survives for a time exponential in a power of the block size.

- In four dimensions this is the toric code (KNOWN).
- In three dimensions, [Balasubramanian, Davydova and Lin, Theorem 3.16](https://arxiv.org/abs/2605.10943) claim a proof for one logical qubit per block. [Yuan, Theorem 11](https://arxiv.org/abs/2612.02133) claims blocks of side about $L$ holding about $L$ logical qubits, up to logarithms, with a log-lifetime also about $L$. Both are 2026 preprints. We read the statements and did not check the proofs. We found no published rebuttal or independent check.

If either is right, tile space with blocks of side polylogarithmic in $kT$. Then $k\propto R^3$ up to logarithms, with no net export during storage. So no code-independent area law can hold for *storage* without an assumption on the noise. The entropy still has to be removed when the memory is prepared, read or computed on.

**What equilibrium really requires (PROVED, one line).** Take any noise on $A$ whose stationary state $\omega$ has full rank. Suppose it dissipates at least $\alpha D(\rho_{AX}\|\omega\otimes\rho_X)$ for every state and every bystander $X$. The best such $\alpha$ is the complete modified logarithmic Sobolev constant. The dissipation is the entropy production when $\omega$ is the Gibbs state at the bath temperature. Since $D(\rho_{AX}\|\omega\otimes\rho_X)\ge I(A:X)\ge2k'$, the dissipation is at least $2\alpha k'$. So a memory with vanishing entropy production needs $\alpha\to0$. A vanishing worst-case relaxation rate is necessary. Self-correcting memories meet that condition. We first wrote that slow collective relaxation is "the only door". That is **not proved**: the inequality does not say the slow relaxation must be collective or self-correcting.

**Mixed case (PROVED).** Suppose a self-correcting material with Markovian, detailed-balance thermal dynamics also suffers independent replacement noise at rate $\gamma'$. By Spohn's inequality the thermal part has non-negative entropy production. The replacement part adds at least $2\gamma'k'$, and the rates add. So the area law returns with $J/\gamma'$. Baths with memory are not covered. Stray radiation is an example only if it really acts as independent replacement noise. Self-correction moves the crossover outwards by $\gamma/\gamma'$. It removes the law only if $\gamma'=0$.

## 7. Numbers

One bit of entropy is $9.57\times10^{-24}$ J/K. Take $\gamma=10^4\,\mathrm s^{-1}$ (a 100 microsecond lifetime) and one million logical qubits.

| Quantity | Value |
|---|---|
| Theorem 1 floor | $2\times10^{10}$ bits/s, or $4\times10^{-15}$ W if released at 20 mK |
| Distance-25 surface code, 1 µs cycle, 624 ancilla resets at one bit each | $6\times10^{14}$ bits/s, or $1.2\times10^{-10}$ W at 20 mK |
| Bluefors KIDE, quoted as more than 90 µW at 20 mK | $4.7\times10^{20}$ bits/s |
| 1 kW rejected at 300 K | $3.5\times10^{23}$ bits/s |

One modern refrigerator could carry the *entropy floor* of about $2\times10^{16}$ logical qubits. The surface code entry sits 31,000 times above the floor and still uses about a millionth of that refrigerator's capacity. Real machines are limited by wiring, amplifiers and control electronics instead. This agrees with the published estimates listed in PRIOR.md.

**Flux limits per square metre**

| Route | $J$, bits s⁻¹ m⁻² | $k'$ per m² at the floor |
|---|---|---|
| Thermal photons at 10 mK | $7.9\times10^9$ | $4\times10^5$ |
| Thermal photons at 20 mK | $6.3\times10^{10}$ | $3\times10^6$ |
| KIDE at 20 mK over its 1.6 m² flange | $2.9\times10^{20}$ | $1.5\times10^{16}$ |
| Thermal photons at 300 K | $2.1\times10^{23}$ | $1\times10^{19}$ |
| 100 W/cm² at 300 K (Frank and Knight's chip figure) | $3.5\times10^{26}$ | $1.7\times10^{22}$ |

Photon entries use $J=\tfrac43\sigma_{SB}T^3/(k_B\ln2)$. A machine cooled only by radiation at its own millikelvin temperature would feel the limit early. Any fluid or phonon cooling removes that worry.

**Crossover.** Take an optimistic $\varrho=10^9$ logical qubits per cubic metre and the KIDE flux. The area law overtakes volume packing at $R_*\approx1.4$ km for the surface code entry, and at about $4\times10^4$ km at the floor. If real hardware exports $\xi$ times the surface code entry, divide 1.4 km by $\xi$. That is where the scaling could start to matter in practice.

**Fundamental flux.** For one channel, Pendry's bound limits the squared entropy current to $\pi k_B^2/3\hbar$ times the energy current. For a surface it gives no fixed $J$, because power and temperature may rise. A firm $J$ needs a highest allowed temperature or a coolant with limited entropy density. We know of no useful universal value.

## 8. Does this cap the size of a quantum computer?

**No.** A large flat machine meets the bound at any $k$. The law sets shape, coolant flow and signal delay.

**Do ordinary computers face the same thing?** Yes for logic. Frank and Knight derived the area limit for irreversible machines in 1997, and Gács and Reif for noisy arrays in 1988. For storage, ordinary computers have long had the escape. A magnetic domain is a self-correcting classical memory, so idle bits need no steady cooling. If the 2026 preprints hold up, three-dimensional quantum matter has the same escape in principle. No device uses it yet.

**Calculations with classical input and output.** The floor in $k$ does not carry over. With a free, perfect classical record $M$, the same argument gives nothing: the input can sit in $M$, and an unlimited classical controller could even do the whole calculation there. Suppose instead that every memory is noisy, so there is no $M$, and the input $x$ is given once at the start. Take $R$ to be a classical copy of a random $x$, and let $Y$ be the output. Then $\mathcal D\ge I(A:BR)\ge I(A:R)\ge I(x:Y)$ at all times, and Steps 3 and 4 give $\Delta S_{\rm out}\ge\gamma\,I(x:Y)\,T-N$. So the floor is set by the input information that must survive to the output, not by the number of logical qubits in use. For a yes-or-no answer it is at most $\gamma$, about one bit per $1/\gamma$. (**PROVED** by this short argument, not refereed.) This is a weak floor. It does not show that a useful quantum algorithm is cheap, only that this method cannot show it is expensive.

There is one quantum factor. Under depolarising noise, the same argument for an actively protected classical bit, with no perfect memory elsewhere to copy it into, gives $\gamma$ rather than $2\gamma$, because a classical reference holds one bit of correlation rather than two. The missing line is $I(A:BR)\ge I(A:R)\ge k'$, which holds even if the coolant carries a copy of the bit away.

## 9. Scope and weakest points

- The theorem covers preserving an unknown quantum state, or running a logical circuit on unknown inputs. It does **not** cover calculations with classical input and output (section 8).
- Independent replacement noise is a strong assumption. Interacting qubits in a thermal bath do not obey it. This is the weakest step when applying the law to a real material.
- $\gamma$ must be a floor that error correction cannot lower.
- Heat is not the same as entropy. Export of $2\gamma k'$ bits costs at least $k_BT\ln2$ each when released at temperature $T$, and real hardware costs far more.
- The depolarising and dephasing floors are KNOWN (Tripodo, Lemma 9 and Theorem 10). An earlier version said we had found no earlier statement of the floor in terms of $k$. That was **wrong**: our search missed it.
- Tripodo's page says the work is mainly AI-generated and that no part was checked by a human. Its formal verification does not cover those results. Our proof and the referee's agree with them. No specialist has checked any of the three.

## 10. What the review changed

We accept all nine corrections in REVIEW.md, section 10, and found none to dispute.

| Point | Change | Where |
|---|---|---|
| 1 | Floors marked KNOWN and credited to Tripodo | Short answer, sections 2 and 9 |
| 2 | Product-coolant condition added, with counterexample | Section 1 |
| 3 | Logarithmic lifetime and exponential growth restricted; first versions marked FALSE | Sections 3 and 6 |
| 4 | Dephasing basis stated | Section 2 |
| 5 | Warning about the Clausius term for cold baths | Section 1 |
| 6 | Four conditions on the area corollary | Section 5 |
| 7 | "Only door" withdrawn | Section 6 |
| 8 | Clean-qubit wording fixed | Section 3 |
| 9 | Pointer to the review | Section 2 |

## What remains open

1. **What is the exact minimum export for depolarising noise?** It lies between 2 and 7.75 bits per logical qubit per $1/\gamma$. A better lower bound would need the noise's hidden location to count.
2. **Is there a useful export floor for calculations with classical input and output?** The reference argument gives only the weak floor in section 8. A better proof or a cheap construction would settle whether the law binds useful quantum algorithms or only quantum memory.
3. **What qubit overhead must a heat-limited three-dimensional local machine pay?** Export proportional to $R^2$ leaves most of the volume dirty. It is not known here whether dirty qubits can still help a local code.
4. **Does gate-by-gate computation inside a self-correcting three-dimensional memory restore the area law?** Storage can be free. The entropy cost per logical gate in such a material has not been bounded.
5. **What is the floor for thermal relaxation with $T_1<T_2\le2T_1$ at finite temperature?** Good qubits can be in this range. It needs the bystander-stable relaxation constant of a generalised amplitude-damping generator.
