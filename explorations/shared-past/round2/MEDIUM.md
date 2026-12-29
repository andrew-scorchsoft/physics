# Does a real recording medium lock two records?

29 December 2026 · Claude, medium test for [D261](../ROUND2.md) · checks in [medium.py](medium.py), about 40 seconds. No second reader has checked the proofs here, and no specialist has checked anything. The searches were short: this file claims nothing as new.

**Verdict. The kill condition is met for ordinary laboratory clocks.** An unknown clock origin is not the secret the theorem needs. The theorem needs a *fresh* secret on every run. A clock origin stays put, so one shared event reveals it, and so does comparing the clocks when the observers meet. It is not met inside a single run: the two rows do hold the relative shift between them, but the theorem already allows for that. What survives is narrow: a stopwatch used once, started at a time nobody logged, whose clock is gone before anyone can compare it.

Notation: $M$ slots of width $\tau$, packet span $M\tau$. $h$ is Bob's clock offset minus Alice's, in slots. $G$ and $\delta$ are as in [THEOREM](../THEOREM.md).


> **Corrections, 29 December 2026.** From [a separate referee](REVIEW5.md), who redid the arguments with separate code. Exact wording is in the review.
> * "Residues modulo 3, 5 and 7 open a lasting offset without losing a run" is **FALSE** in general. They fix it only up to the product of the usable moduli, which is 105 at M = 420 and nothing for the alternating sign at M = 64. Giving up one run always works.
> * One secret relative offset is enough for the bound, for any influence. The proof needed one more step, given in the review.

## 1. The kill, tried first

**On one run, reading both rows does give $h$ (PROVED).** Alice reads $i+g$, Bob reads $i+h_B$, and the difference is $h=h_B-g$ exactly, even on an influence run. It costs the slot coherence, so it consumes that run. The theorem averages over the shifts and covers every message protocol, including this one. So with a fresh uniform $h$ on each run the lock holds: $G\le D_{\rm rec}+4\delta(1-\delta)$.

**On the next run the lock is gone (PROVED).** If $h$ has not changed, one sacrificed run opens all the others. After that the labels are readable and a perfect test costs $\delta=1-(1-(2-\sqrt2)/M)^2\approx1.17/M$ by messages.

**No run need be sacrificed (PROVED).** Each holder announces its slot *modulo* $b$. A named record loses nothing. A packet shrinks to one residue class of $M/b$ slots, which still carries the balanced sign if the sign is balanced on that class. Do this with $b=3,5,7$ on three runs and $h$ is fixed among 105 values. At $M=420$ those three runs then cost 0.008, 0.014 and 0.019 per named slot, and later runs 0.003. NUMERICAL check: all 105 offsets recovered.

**The same trick works within one run, and changes the threshold (PROVED, exact state check at $M=8,12,24$).** If $h$ is known to lie among $W\le b$ consecutive values, announcing the slot modulo $b$ finds it. The perfect test then costs
$$\delta=1-\Big(1-\frac{(2-\sqrt2)\,b}{M}\Big)^2\approx1.17\,\frac bM .$$
So hiding the *slot* is not enough. FALSE: "drift of one slot locks the records". **The offset has to be uncertain by about the whole packet span.** The signal's own slot label has an offset too. It must also be known to within $b$, or have been read on an earlier run. The trick also needs a sign balanced on the residue classes. Halves work if $M/b$ is even, alternating signs if $b$ is odd and $M/b$ is even.

**Checking and hiding conflict (PROVED, from the line above).** Two rows corroborate each other only as well as $h$ is known. If the keepers can confirm "same event" to within $W=b$ slots out of $M$, the test costs at most $1.17W/M$. A reference good enough to check the slot opens the test at $1.17/M$. That is the second kill condition in D261, met with a formula.

### One secret offset is enough

PROVED by its author, not refereed. *Let Bob's label be shifted by a uniform secret $h$ on a cyclic group. Alice's label needs no shift, and S and Alice may be handled jointly, entanglement included. Then $G\le D_{\rm rec}+\phi(\delta_A+\delta_B)\le D_{\rm rec}+4\delta(1-\delta)$ still holds.* Here $D_{\rm rec}$ is for S and Alice's row together with slot coherence removed.

*Proof.* Take $K_m=C_m\otimes B_m$ with $C$ on S and Alice, and drop $m$. Let $C_i=C|\sigma_ia_i\rangle$ and $B_l=B|b_l\rangle$, with audits $P_i$ on Alice and $Q_l$ on Bob. Put $\gamma=\sum_i|c_i|^2\|C_i\|^2$, $\beta$ the mean of $\|B_l\|^2$, $w=\gamma\beta$. Define $d_A,d_B$ by $\sum_i|c_i|^2\|P_iC_i\|^2=\gamma(1-d_A)$ and mean $\|Q_lB_l\|^2=\beta(1-d_B)$. Compare $\Phi_h=\sum c_iC_iB_{i+h}$ with $T_h=\sum c_iP_iC_iQ_{i+h}B_{i+h}$. The diagonal terms give $w(1-d_A)(1-d_B)$. The terms with $k=i+r$ are at most $\sum_{r\ne0}u_r\eta(r)/M$, where $u_r=\sum_i|c_ic_{i+r}|\|P_iC_i\|\|P_iC_{i+r}\|$ and $\eta(r)=\sum_l\|Q_lB_l\|\|Q_lB_{l+r}\|$. Cauchy–Schwarz gives $\sum_{r\ne0}u_r^2\le\gamma(1-d_A)\sum_k|c_k|^2\sum_{i\ne k}\|P_iC_k\|^2\le\gamma^2(1-d_A)d_A$, and the theorem's own step gives $\sum_{r\ne0}\eta(r)^2\le M^2\beta^2(1-d_B)d_B$. The rest of the theorem's proof is unchanged. ∎

NUMERICAL: 4,000 random branches at $M=2$ to 6 obey the branch inequality. A semidefinite bound at $M=2$, $G=0.51$ returns $\delta=0.1500$, as the formula says. The table row "let $g=h$" in THEOREM agrees with this: only the *relative* offset between the two keepers matters. A common unknown origin protects nothing beyond its effect on S.

## 2. The shift law, medium by medium

| Medium | Law of $h$ | Lock? |
|---|---|---|
| F20's bank: slots are places, one pointer wired to each | Always 0. A late start loses the write (validity flag, probability $1-d(t)$) and doesn't move the label | **No.** PROVED for that hardware |
| F20's chain head used as the clock hand, start time unknown | The head is a spin $L/2$ turning at rate $\omega$. A late start is an exact cyclic shift. Uniform over a full turn if the start is | Yes, for one use. PROVED |
| Two quantum clocks prepared separately, no reference between them | Each is averaged over its own time shift, so $h$ is exactly uniform on the period | Yes, for one use. PROVED, and the averaging is KNOWN |
| Two clocks prepared together, unknown *external* time | The common shift is averaged. $h$ is untouched | **No** |
| Free-running clocks after synchronising | Bell-shaped, width growing with time | Section 3 |

**What leaks.**

* *Energy spent:* nothing. The shift is generated by the clock's own Hamiltonian, so every energy statistic is the same for all origins (PROVED, checked on 24 origins).
* *Finite energy:* the hand is blurred by $\hbar/2\sigma_E$. Reading a slot with error 1/64 needs $\sigma_E\tau/\hbar\approx2.42$ for a Gaussian hand, or 1.6 µeV at 1 ns. F20's head needs about 200 sites for 24 slots a turn (6,000 for 128). A blurred hand is just an imperfect row, which the theorem allows.
* *Light travel:* a path delay adds to $h$. It is one more unknown constant, 3.34 ns per metre, and the same calibration removes it.
* *Edges:* if $h$ is uniform over $W$ values on a line and not a circle, records near the ends give it away. The distance from the cyclic case is at most $t=(M-1)/(W+M-1)$, so $G\le[4\delta'(1-\delta')+t]/(1-t)$ with $\delta'=(1-t)\delta+t$, for $D_{\rm rec}=0$ (PROVED).
* *Anything both rows also recorded:* another shared event, a common hum, a satellite pulse. Each gives $h$. This is how laboratories really compare clocks: in [common-view GPS](https://tf.nist.gov/time/commonviewgps.htm) two stations time the same signal and subtract, typically to 1 to 10 ns.

## 3. When would drift lock them?

For $h$ with Gaussian spread $\sigma$, $M=1024$, slow sign, perfect test $G=1$:

| $\sigma/M$ (spread over packet span) | 0.001 | 0.01 | 0.03 | 0.1 | 0.2 | 0.3 | 3 | 10 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| Mean record error, best protocol we have | 0.009 | 0.073 | 0.157 | 0.348 | 0.465 | 0.497 | 0.5 | 0.5 | 0.5 |
| PROVED floor | 0 | 0 | 0 | 0 | 0 | 0 | 0.18 | 0.34 | 0.45 |

So the lock fades in between about a thirtieth and a third of the span *against the protocols we know*. The gap to the proved floor is wide. At $M=4$ a semidefinite relaxation gives floors of 0.27, 0.34 and 0.43 for offsets uniform over 1, 2 and 3 values, against our 0.27, 0.45 and 0.50 (NUMERICAL, and the last two solves reached only reduced accuracy). Better protocols may exist, and they would push the threshold higher.

Free-running time until two equal clocks differ by **one packet span** (rms):

| Clock | 2 × 1 ns, rates not calibrated | 2 × 1 ns, noise only | 12 × 1 ns, not calibrated | 12 × 1 ns, noise only | 12 × 1.65 µs, not calibrated |
|---|---|---|---|---|---|
| Quartz, TCXO | 1.4 ms | 1.4 s | 8.5 ms | 8.5 s | 14 s |
| Quartz, OCXO | 0.14 s | 8 min | 0.85 s | 23 min | 23 min |
| Caesium beam | 45 min | 7.7 h | 4.7 h | 9.8 days | 324 days |
| Strontium lattice | 55 years | over 1,000 years | 330 years | over 1,000 years | over 1,000 years |
| Any clock, height unknown by 1 m | 212 days | – | 3.5 years | – | over 1,000 years |

Assumptions. One-span spread, not full uniformity. Ten spans, where the proved floor means something, takes about ten times longer for a rate error and a hundred times longer for white frequency noise. TCXO: rate $10^{-6}$, stability $10^{-9}$. OCXO: rate $10^{-8}$, stability $10^{-12}$ up to 100 s and $10^{-10}$ at a day, with a power law assumed between ([Lombardi, NIST 1498](https://tf.nist.gov/general/pdf/1498.pdf) Table 17.5 and [NIST 2496](https://tf.nist.gov/general/pdf/2496.pdf) Table 42.2, upper-end values). Caesium: 5071A high-performance tube, accuracy $5\times10^{-13}$, $8.5\times10^{-14}$ at $10^4$ s scaled as white noise, floor $10^{-14}$ ([data sheet](https://ilrs.gsfc.nasa.gov/docs/timing/HP5071A.pdf)). Strontium: $4.8\times10^{-17}/\sqrt{T}$ ([1902.02741](https://arxiv.org/abs/1902.02741)) and systematic $8.1\times10^{-19}$ ([2403.10664](https://arxiv.org/abs/2403.10664)). Gravity: $g\,\Delta z/c^2=1.09\times10^{-16}$ per metre, so 1 cm already exceeds the lattice clock's own systematic error. The noise laws are extrapolated beyond where they were measured, so read the long entries as orders of magnitude.

**A comparison afterwards works backwards.** If both clocks still run when the observers meet, comparing them removes every constant rate error and every constant height difference. For white frequency noise it also halves the variance left, for equal waits. Caesium at 2 × 1 ns then needs 15 hours on *each* side. So the lock needs the clocks to be stopped, lost or wildly unstable on both sides of the event.

## 4. Does the influence mean anything without a shared time?

**Yes. Energy superselection does not hide it (PROVED).** That guess is FALSE for time slots. The sign between slots is not a phase between energies. It changes the energy *spectrum*, $|\sum_ic_iz_ie^{i\omega i\tau}|^2$, and averaging over time leaves the spectrum alone. With no time reference at all, the signal alone shows a gap of $2/\pi=0.64$ for two narrow slots. An alternating sign on 12 slots gives 0.95 and on 64 gives 0.99, while the slow halves sign stays at 0.64. These are gaps before any slot record is made.

Three effects should be kept apart.

1. **No time reference.** It removes *when*, not the sign. KNOWN physics: averaging over a missing reference kills only coherence between charges, here energies ([Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030), Section II).
2. **A which-slot record exists.** The signal's two spectra become identical and the sign sits in S and both rows jointly. KNOWN complementarity. If even one good copy is out of reach, the sign is hidden for good, whatever the clocks do.
3. **The offsets are secret.** Three separate energy-type readings of S, Alice and Bob still show the sign with $G=1$, for an alternating sign and all shifts secret (checked at $M=6$). They erase the labels. So the lock never hides the influence. It only stops you finding it *and* keeping the records.

**Effect 2 comes first in nature.** An ordinary lasting record has copies in its surroundings. If the unheld copies overlap by $u$ each, $K$ of them leave at most $u^K$. The clock lock matters only when both rows are intact quantum memories.

The case where superselection *does* hide a sign is the mirror image: alternatives that differ in local energy or particle number, with the relative *phase* unknown. [Verstraete and Cirac](https://arxiv.org/abs/quant-ph/0302039) use this to hide a bit perfectly from local parties with messages, and a shared state of $N$ particles unlocks it with probability $N/(N+1)$. That is the closest KNOWN result we opened. Private reference frames as keys are also KNOWN (Bartlett and others, Section III.D). A search for unknown clock offsets locking records needs doing properly before anything here is called new.

A practical point, on the assumption that the rows' phases are kept by free-running optical oscillators: an unknown *rate* also tilts the phase from slot to slot. At 1550 nm and 1 ns slots, a relative rate error of $2.6\times10^{-6}$ turns an alternating sign into none. That is about a free TCXO's error, and it hides the sign by plain dephasing.

## 5. Verdict and what could be measured

**Nature does not lock ordinary records this way.** Two clocks that can ever be compared, or that share a second event, give the secret away. When drift is large enough to hide it, an ordinary record has long since leaked copies, and that hides the sign for the usual reason. The regime left is single-use, uncompared stopwatches writing into two intact quantum memories.

**Quantitative prediction (from the theorem, so a test of quantum mechanics and of our proof, not of new physics).** Take a photon in $M$ time bins, two memory rows, and a sign to be found by local readings and messages. Let the named-bin error be the same in both arms, with rebuilt copies accepted as records:

| Bins, error allowed | Offset known: gap reachable | Offset secret, uniform over many spans: gap at most |
|---|---|---|
| 2 bins, 5% | 0.44 | 0.19 |
| 12 bins, 5% | 0.90 | 0.19 |
| 12 bins, 9.5% | 1.00 | 0.345 |

The right-hand column has the edge correction $t$ from Section 2 on top. For 12 bins and $W=10^4$ slots that is about 0.1% in $t$. With the offset uniform over $W$ slots, the cost of a perfect test should be at most $1.17W/M$ for suitable $M/W$, until it reaches one half.

Drift will not do this in a real memory. Rare-earth storage has held time-bin qubits in 1.65 µs modes for 20 ms ([2109.06669](https://arxiv.org/abs/2109.06669)). Two uncalibrated TCXOs drift apart by 28 ns in that time, about 0.1% of a 12-bin span. The experimenter would have to randomise the offset by hand on every shot, and that tests the lock without showing that nature supplies it.

**Who would use this?** At most, people designing data hiding or timing security between quantum memories: an unsynchronised clock is not a key, and hiding needs an offset spread of a whole packet. It does not meet the programme's bar.

## Kept failures

| Idea | Outcome |
|---|---|
| An unknown clock origin supplies the secret shifts | FALSE when runs repeat or the clocks can be compared. The offset persists |
| Drift of one slot is enough | FALSE. Announce the slot modulo $b$. It takes about a packet span |
| F20's pointer rows shift when started late | FALSE. They fail to write |
| Time averaging already destroys the sign | FALSE for time slots. It does for alternatives of different local energy |
| Both rows need independent secret shifts | FALSE. One relative shift is enough (not refereed) |
| The rows' own leak of $h$ breaks the theorem within a run | FALSE. The theorem covers it |

## Open

* What is the least error of a perfect test when $h$ is spread over a fraction $W/M$ of the span? We have $1.17W/M$ from above and only a floor that is useful for $W\gg M$ from below.
* Can a fresh, uncompared offset arise without anyone arranging it, for instance across a horizon where no second shared event or later comparison is possible? That is the one place this kill does not reach. It would have to beat effect 2.
