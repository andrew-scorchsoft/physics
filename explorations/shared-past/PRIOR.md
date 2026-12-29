# What is already known about comparing records and finding an influence

29 December 2026 · Claude for Andrew Ward · team D's literature search, made before any team claimed a result. It was written against [the frozen game](GAME.md). No outside specialist has checked it.

**Verdict.** Most of the pieces are published or already in this repo.

* For one collective instrument, the exact trade-off between seeing the influence and keeping the address is a special case of our own [R413](../record-survival/CALIBRATION.md). Its ingredients are in the literature.
* Hiding a sign flip from each receiver while a joint test sees it is a theorem from 2025.
* Local agents can't check the phase of a shared state and also hand that state back intact. That was published in 2023, with follow-ups in September and October 2026.
* An address audit can't tell a coherent coalition from one that only talks. A four-step classical protocol reaches the coalition's best score, and both rows then pass (see (b)). So a claimed gap between those policies on address audits alone is **FALSE**.
* The part with no earlier example found is narrower. It needs either a quantum reference held against **both** rows, or a trusted rule that a record rebuilt from another copy doesn't count.

"Opened" below means I downloaded the text and read the quoted part. Where I only saw an abstract or a public description, I say so.

## (a) One instrument that tells two flat packets apart

Notation: $|c_\pm\rangle$ are the flat packets on $M$ slots, differing by a balanced sign $z$. $F_b$ are the effects of the two-outcome test. $e$ is the mean address error. $G$ is the influence gap.

**The formula with square roots is known, several times over.**

| Source, opened | Exact statement | What it leaves |
|---|---|---|
| [Banaszek, quant-ph/0003123](https://arxiv.org/pdf/quant-ph/0003123), Eq. (8) | Mean fidelity of any operation on random pure states is $\frac{1}{d(d+1)}\left(d+\sum_r\lvert\mathrm{Tr}A_r\rvert^2\right)$ | Trades this against guessing an unknown state, not a chosen pair |
| [Barnum, quant-ph/0205155](https://arxiv.org/pdf/quant-ph/0205155), Theorems 5 and 8, Eq. (25) | The square-root instrument is least disturbing. Its mean fidelity is $\frac{1}{d(d+1)}\sum_b\left(d+(\mathrm{tr}F_b^{1/2})^2\right)$ | The same ensemble of random states |
| [Ogo and Hofmann, 2606.05767v2](https://arxiv.org/pdf/2606.05767), Eqs. (5), (14), (23)–(24), 3 December 2026 | For a non-demolition test of $a$ on an input $\lvert b\rangle$, $P(b\text{ unchanged}\mid m)=\left(\sum_aP(a)\sqrt{P(m\mid a)}\right)^2/P(m)$. For flat overlaps, averaging over $m$ gives $\sum_m\left(\mathrm{tr}\sqrt{F_m}\right)^2/M^2$ | They fix the test's statistics and don't optimise a pair |
| [Hashagen and Wolf, 1802.09893](https://arxiv.org/pdf/1802.09893), Theorem 1 | For a non-degenerate von Neumann target, a two-parameter family of instruments is optimal for a wide class of error measures | The target has all $M$ outcomes, not one bit |
| [Buscemi and Sacchi, quant-ph/0610196](https://arxiv.org/pdf/quant-ph/0610196), Eqs. (1)–(3), §III | Optimal trade-off for two non-orthogonal pure states | Disturbance is scored on **those two states**. Orthogonal states cost nothing there. Here it is scored on the $M$ named slots |
| [Kretschmann, Schlingemann and Werner, quant-ph/0605009](https://arxiv.org/pdf/quant-ph/0605009), Theorem 3, Eq. (32) | A channel is nearly reversible exactly when its environment learns almost nothing, in cb norm, up to a square | A general bound with no sharp constants for this pair |
| [Mohan, Tavakoli and Brunner, 1905.06726](https://arxiv.org/pdf/1905.06726), Result 1, Eq. (12) | Optimal trade-off between two random access codes in sequence, for a qubit | Dimension two only |
| [Bagan et al., 1708.03968](https://arxiv.org/pdf/1708.03968), Theorems 1 and 2, Eq. (16) | Tight region for guessing the path against $\ell_1$ coherence | The phase game uses many phase patterns. It has no contact budget |
| [Mordarski and Akhalwaya, 2612.39952v1](https://arxiv.org/pdf/2612.39952), Theorem 4 (S28), 23 December 2026 | With mean record leakage $\bar L$ and guess probability $p_g$ for a complementary basis with overlap $c$, $p_g/c\le\left(\sqrt{1-\bar L}+\sqrt{(d-1)\bar L}\right)^2$. Tight for mutually unbiased bases. For $d=2$, $V^2+(1-2\bar L)^2\le1$ | It charges for guessing **all $d$** complementary outcomes, not one balanced bit. This is the closest paper in spirit. They call it the price of borrowing another observer's certainty |

**Our own R413 already contains the curve we want.** [CALIBRATION, Eq. (1)](../record-survival/CALIBRATION.md) covers any state diagonal in the Fourier basis, averages the address error over slots and allows any later decoder. For even $M$ the alternating sign is a Fourier character, and any balanced sign is a relabelling of it. Subtract the two hypotheses:

* Write the two-outcome vectors $w(a)=(\sqrt a,\sqrt{1-a})$ for the two packets and the other $M-2$ Fourier labels.
* If the first two are separated by an angle $2\varphi$, then $G\le\sin2\varphi$, and the mean of all $M$ vectors has length at most $(2\cos\varphi+M-2)/M$.
* Equal placing either side of $a=1/2$ attains both. So

$$e(\varphi)=1-\Bigl[1-\tfrac{2}{M}(1-\cos\varphi)\Bigr]^2,\qquad G=\sin2\varphi,\qquad 0\le\varphi\le\pi/4 .$$

Consequences:

* A perfect gap $G=1$ costs a mean address error of $1-[1-(2-\sqrt2)/M]^2$, about $1.17/M$. It is 0.5 at $M=2$, 0.072 at $M=16$ and 0.0011 at $M=1024$.
* For small error, $G\approx\sqrt{2Me}$.
* At $M=2$ it is the familiar circle, $G=2\sqrt{e(1-e)}$.

I checked this against a semidefinite programme over all joint measurements for $M=2,4,6$, at three error levels and with two sign patterns at $M=4$. It agreed to five decimal places. This is a short corollary, not a new theorem, and nobody else has refereed the reduction.

The two square-root terms also match known optimal decoding. [Zhou et al., 2501.12376](https://arxiv.org/pdf/2501.12376), Lemma 14 and Proposition 15, is already credited in [the earlier search](../record-survival/FINAL-PRIOR.md).

**What this does to kill condition (b).** It nearly triggers it. A collective test can see the influence perfectly, and the damage to a fine address record falls as $1/M$. The damage stays large only for a record of the bit that separates the interfering halves.

## (b) When each party holds a copy and can only act locally

With perfect copies the joint state is $M^{-1/2}\sum_i z_i^{\,x}|i\rangle_A|i\rangle_B\cdots$, with $z_i=\pm1$ and $x$ the influence bit. Across any cut this is one of two orthogonal, maximally entangled states of dimension $M$.

| Source, opened | Exact statement | What it leaves |
|---|---|---|
| [Walgate, Short, Hardy and Vedral, quant-ph/0007098](https://arxiv.org/pdf/quant-ph/0007098), abstract and general case | Local operations and classical messages tell any two orthogonal pure states apart perfectly, with any number of parties | So **$G=1$ never needs a coherent coalition**, if damage is ignored |
| [Lim, Hhan and Kwon, 2308.16032v3](https://arxiv.org/pdf/2308.16032), Theorem 1 and Corollary 1.1 | For separable operations, guess × fidelity is at most $d_Ad_B\max_z p_z\xi_z^4$. For $k$ maximally entangled states this gives $\mathcal G\mathcal F\le1/k$ and $\mathcal G+\mathcal F\le1+1/k$. Here $k=2$ for every $M$ | Fidelity is with the **state**, not a separate address audit of each copy |
| The same, Theorem 2 | Perfect non-destructive discrimination of $k$ such states needs at least $\log_2k$ shared ebits. That is **one ebit** here, for every $M$ | A general lower bound. They call sign checks across three or more parties "more complicated" (Appendix E) |
| [Cohen, quant-ph/0602026](https://arxiv.org/pdf/quant-ph/0602026), Theorems 1–4 | Local discrimination while keeping Schmidt rank | Counts rank, not error |
| [Das et al., 2610.10143v1](https://arxiv.org/pdf/2610.10143), Theorem 2 and Corollary 2, October 2026 | Two $n$-qubit GHZ states differing **only in phase** can't be told apart locally with any net resource left over | Exact and binary. No trade-off curve |
| [Batin et al., 2609.07084v1](https://arxiv.org/pdf/2609.07084), September 2026 | Shared GHZ ancillas read the pattern and phase of a GHZ state and leave it unchanged | A protocol. The impossibility without entanglement is argued in the text, not stated as a theorem |
| [Bandyopadhyay et al., 0809.2264](https://arxiv.org/pdf/0809.2264) | Entanglement cost of nonlocal two-qubit measurements. One ebit suffices by teleportation | Two qubits |
| [Brodutch and Cohen, 1409.1575](https://arxiv.org/pdf/1409.1575), abstract | Nonlocal observables measured at any strength using erasure | Abstract only |
| [Rossi et al., 1210.7339](https://arxiv.org/pdf/1210.7339), abstract | An eraser with path information spread over many atoms | Abstract only. A complementarity calculation |
| [Terhal, DiVincenzo and Leung, quant-ph/0011042](https://arxiv.org/pdf/quant-ph/0011042); [Matthews, Wehner and Winter, 0810.2327](https://arxiv.org/pdf/0810.2327), Theorem 15 | Bits hidden from local tests in **mixed** states. Two-party local tests keep at least $\lVert\xi\rVert_2/\sqrt{153}$ of the distance | Pure flat packets hide nothing from local tests, by Walgate et al. |
| [Ha and Kim, 2612.30553v1](https://arxiv.org/pdf/2612.30553), Theorems 1–3, 18 December 2026; [2607.08070v2](https://arxiv.org/pdf/2607.08070) | Optimal hiding of one bit unless all $m$ parties act jointly, and schemes where any pair can read it | No records, dynamics or cost of writing |
| [Hillery, Bužek and Berthiaume, quant-ph/9806063](https://arxiv.org/pdf/quant-ph/9806063); [Cleve, Gottesman and Lo, quant-ph/9901025](https://arxiv.org/pdf/quant-ph/9901025), Theorems 2 and 5 | GHZ secret sharing. A $(k,n)$ quantum threshold scheme exists exactly when $n<2k$ | A designed code, not a recorder |

**A sign flip hidden from every receiver is a named theorem.** [Honeycutt, Murray and Chitambar, *Quantum channel masking*, 2510.09456v2](https://arxiv.org/pdf/2510.09456), Theorem 1: a set of unitary gates $\{U_n\}$ can be masked exactly when the $U_1^\dagger U_n$ commute with one another. "Masked" means the identity of the gate is hidden from each local output but recoverable jointly. Our pair $\{I,D_z\}$ satisfies it, and the masker is the recorder. The state version is [Modi et al., 1608.01695](https://arxiv.org/pdf/1608.01695), with the geometry in [Ding and Hu, 1909.11256](https://arxiv.org/pdf/1909.11256). They don't discuss how well the records survive the joint test.

**A warning for teams A to C. Address audits don't separate the policies.** I found this while searching. It is checked numerically but not refereed.

1. Bob measures his whole row in the Fourier basis and phones Alice the outcome $k$. This destroys his record.
2. Alice removes the known phase from her row. It now carries the sign on its own.
3. She uses the instrument from (a). She gets $G=1$ with address error $1-[1-(2-\sqrt2)/M]^2$, the joint optimum.
4. She reads her address and phones it to Bob, who rewrites his row.

On named runs both rows now pass the audit with that same small error. I simulated the whole protocol at $M=2,4,8,16,64$. It gave $G=1$ and exactly the collective error each time. The proof is one line, because step 1 leaves Alice's row in $M^{-1/2}\sum_i z_i^{\,x}|i\rangle$ after the correction. Shared entanglement isn't needed. The signal S can be measured the same way as Bob's row.

Bob's record is then a **substitute** in the game's sense. No audit of the address can show that (compare R453). Only custody can, or a finer score:

* **No rebuilding.** If a holder may not receive address information after the test, one copy is really lost in this protocol. A sum rule for what the holders keep is then plausible. For $G=1$, each product Kraus operator $A\otimes B$ obeys $A\,\mathrm{diag}(z)B^T=0$, so $\mathrm{rank}A+\mathrm{rank}B\le M$. **That rank rule alone doesn't bound the audits**, because the rebuilding protocol obeys it too.
* **A quantum reference.** Ask for the state $M^{-1/2}\sum_i|r_i\rangle|i\rangle_A|i\rangle_B$ to come back whole. Local agents then fail, by the same kind of bound as Lim et al. But a reference that need only be recoverable from **Alice's** row survives steps 1 to 3. The loss is in the second coherent copy.
* **A block record.** If each holder measures only the bit that pairs a plus slot with a minus slot, every pair record survives. Each address is wrong half the time until someone rebuilds it.

## (c) Darwinism, broadcast structure and pooled fragments

| Source, opened | Exact statement | What it leaves |
|---|---|---|
| [Le and Olaya-Castro, 1803.08936](https://arxiv.org/pdf/1803.08936), Eqs. (5), (9), Theorem | Spectrum broadcast structure holds exactly when strong Darwinism and strong independence $I(E_j:E_k\mid S)=0$ both do | About the state of the system with **one chosen** fragment. The pairwise form of (9) was corrected in [their reply, 2101.10756](https://arxiv.org/abs/2101.10756) after [Feller et al., 2101.09186](https://arxiv.org/abs/2101.09186). See [priorA](../joint-witness-cones/priorA.md) |
| [Brandão, Piani and Horodecki, 1310.8640](https://arxiv.org/pdf/1310.8640), Theorems 1–2; [Qi and Ranard, 2001.01507](https://arxiv.org/pdf/2001.01507), Theorem 1 | Most **small** sets of outputs see one common measure-and-prepare channel, outside an excluded region of bounded size | Silent on a coalition holding all outputs, which is the case that matters here |
| [Maity, Onggadinata and Koh, 2608.03944v1](https://arxiv.org/pdf/2608.03944), Theorem 1 | High enough logical fidelity rules out any redundant fragment, for any Hamiltonian | One qubit block. No influence test |
| [Mordarski and Akhalwaya](https://arxiv.org/pdf/2612.39952), Proposition S56 | Erasing the record of a redundant observer needs coherent control of **every** readable copy. Acting on a subset leaves the consensus record certain | This is the qualitative form of our "untouched row" rule |
| [Strasberg, 2610.09845](https://arxiv.org/abs/2610.09845), and [Riedel, 1608.05377](https://arxiv.org/pdf/1608.05377) | Overlaps of records bound failures of the classical sum rules. The layout of records decides compatibility | Read by earlier teams, not reopened here |

**Zenodo.** I read only the public descriptions. The files weren't opened.

* [Vaseghi, 24217280](https://zenodo.org/records/24217280), November 2026. For a balanced state on the span of $|00\rangle,|11\rangle$, it claims a sharp boundary between a retained CHSH value, the accuracy of $R$ separate records and their **conditional total correlation**. It says a fixed excess needs dependence growing at least linearly with $R$. **This is very close to the planned paired comparison**, where the marginals are fixed and only the correlation between receivers changes. Read it in full before claiming that comparison.
* [Nowak and Stachowiak, 24221313](https://zenodo.org/records/24221313), November 2026. Sharp scaling laws, in depth and time, for hiding a redundant record from small fragments and for its return.
* [Wall, 23046444](https://zenodo.org/records/23046444). Certifies multi-fragment records with a disturbance budget.
* [Hong Enriquez, 21278640](https://zenodo.org/records/21278640). Applies Darwinism to the order in a quantum switch.
* [Bavaro, 22647510](https://zenodo.org/records/22647510). Correlated fragments and coherence, already flagged by [earlier teams](../causal-classicality/PRIOR-FINAL.md).

## (d) Does coherence distillation already answer D254?

**It answers the static part and one extreme. It doesn't answer D254 as written.**

* [Regula et al., 1711.10512](https://arxiv.org/pdf/1711.10512), Theorem 3: the fidelity of distillation is $\max\langle G,\rho\rangle$ over $0\le G\le1$ with $\Delta(G)=I/m$. Take $G$ to be the "no hit" effect. That is exactly the largest miss allowed by a named miss rate $e=1/m$. Theorem 4 gives the closed form for pure states, $\lVert\psi\rVert_{[m]}^2/m$. For a flat packet with $e\ge1/M$ it is one, which is R608 before any contact.
* [Regula, Lami and Streltsov, 1807.04705](https://arxiv.org/pdf/1807.04705), Theorem 2: if a helper holds the **whole purification** and may send any classical message, the best value is $\max F(\rho,\omega)$ over mixtures of pure states with capped diagonal. Theorems 3 and 6 give a computable form, exact for $d\le3$. [Chitambar et al., 1507.08171](https://arxiv.org/pdf/1507.08171), Theorem 4, gives the many-copy rate $S(\Delta(\rho_B))$.
* [Regula et al., 1907.08606](https://arxiv.org/pdf/1907.08606), Theorem 3, ties distillation to a hypothesis test between $\rho$ and its dephased version.

Still open in D254:

1. The leak is **partial**, so the helper's measurement is limited.
2. The helper aids the honest decoder, while the detector effect is chosen against it. That is a minimax problem, not one maximisation.
3. Two records must stay readable at the same time.
4. The contact deadline is priced.

Any claim at zero leak or full leak must credit these papers. So must one that is only the capped-diagonal programme with a different $\rho$.

## (e) Learning causal order, and undoing an observer

* **Hidden joint influence can't come from the interaction alone.** [Barrett, Lorenz and Oreshkov, 1906.10726](https://arxiv.org/pdf/1906.10726), Definition 4.1 and Theorem 4.3: "no influence" in a unitary is defined over **all** inputs, and the unitary factorises over its outputs. It follows that if $A$ influences neither output $B$ nor output $C$, it doesn't influence $BC$ together. So an influence visible only to a coalition is always a statement about a **fixed preparation**, here the blank pointers and the flat packet. Any claim must keep the operational order (signals with that preparation) apart from the interaction order (the unitary). [Lorenz and Barrett, 2001.07774](https://arxiv.org/pdf/2001.07774), Theorem 2, gives circuit forms. [Perinotti, 2012.15213](https://arxiv.org/pdf/2012.15213), Theorems 3–4, shows that causal influence can be strictly weaker than signalling in general theories, though they coincide in quantum theory.
* **Beckman, Gottesman, Nielsen and Preskill**, [quant-ph/0102043](https://arxiv.org/pdf/quant-ph/0102043), separate operations that send no signal from operations that can be done locally.
* **Finding the order when nothing is hidden.** [Bai et al., 2109.13166](https://arxiv.org/pdf/2109.13166), Theorem 1: polynomially many queries recover the causal unravelling, given polynomial Kraus rank and a promise that every dependence is either zero or above a threshold. Assumption 2 tests **sets** of wires. [Giarmatzi and Costa, 1704.00800](https://arxiv.org/pdf/1704.00800), recover a model from the full process matrix in the Markovian case. A coalition-only influence is exactly what a pairwise test misses.
* **Hidden variables, classical case.** [Ansanelli, Wolfe and Spekkens, 2407.01686](https://arxiv.org/pdf/2407.01686), Theorem 1, says what observation and intervention together can fix. The answer is the marginalised graph and no more.
* **Hardness.** The *Science* abstract of [Schuster, Haferkamp and Huang](https://doi.org/10.1126/science.adv8590) says "evolution time, causal structure, and phases of matter" are "provably hard to learn". I read it through Crossref, not the journal text. The arXiv version I opened, [2407.07754v2](https://arxiv.org/pdf/2407.07754), makes no claim in those words. It has two related results. Corollary 3 covers topological order. The section on time reversal (page 7 onwards and Appendix E.4) says that telling a purely local circuit from one with small long-range couplings is hard going forwards, and easy if you can also run the circuit backwards. **Cite that wording, not "causal structure", for the arXiv version.** The same pattern appears elsewhere. [Cotler, Schuster and Mohseni, 2208.02256](https://arxiv.org/pdf/2208.02256), show properties that are easy with out-of-time-order access and exponentially hard without it. [Schuster et al., 2509.26310](https://arxiv.org/pdf/2509.26310), build random unitaries that stay hidden even then, at logarithmic depth. [Xu et al., 2610.01038](https://arxiv.org/pdf/2610.01038), Theorem 5, extend this to multi-step processes. A general "bounded observers can't learn the order" claim is therefore occupied.
* **Undoing an observer.** [Bong et al., 1907.05607](https://arxiv.org/pdf/1907.05607), Theorem 1. The paper says plainly that the superobserver's reversal erases the friend's memory. [Frauchiger and Renner, 1604.07422](https://arxiv.org/pdf/1604.07422). [Xiang, 2612.43244v1](https://arxiv.org/pdf/2612.43244), Theorem 1, 27 December 2026, uses a GHZ state and three friends whose records are read or undone, so "GHZ records plus Wigner's friend" is taken. [Ormrod et al., 2605.07090](https://arxiv.org/pdf/2605.07090), Theorems 3.1–3.2, define decoherence by causal influence and show that the two accessible algebras are each other's commutants. I didn't open Deutsch's 1985 paper. It is cited in 2612.39952 as reference [2].
* **Operational spacetime reconstruction.** I found nothing that recovers a metric from this kind of record test. Our [shared-geometry work](../shared-geometry/LOSS.md) (R455–459) already needs extra inputs for volume, scale and gravitational response.

## What this repo already has

| Result | What it already settles |
|---|---|
| [R413](../record-survival/CALIBRATION.md) | The exact one-instrument curve, including this pair (see (a)). At ten bits an endpoint audit passes 99.8% while coherence shows |
| [R414](../record-survival/SEALED.md) | One record left outside control caps the gap at $S_d(e)\le\sqrt e+e$. A perfect untouched row forces zero gap. That is the "Untouched" policy for **signal against its dephased mixture**. The sign-pair version needs its own line |
| [R416, R451](../persistent-histories/THEOREM.md) | FALSE: matching witness states prove survival. FALSE: lasting, redundant, checkable records force classical behaviour |
| [R444–R450](../persistent-histories/THEOREM.md) | If records must stay readable at **every** step under local gates, coherence tests are bounded. An endpoint-only audit doesn't get this |
| [R453](../persistent-histories/ARROW-AND-SELF.md) | An untouched record and one blanked and rebuilt can give identical statistics |
| [R485–R489](../records-select-locality/ECHO.md) | Two archives with hidden phases allow any simple influence graph while every permitted transcript agrees. FALSE: independent lasting records select a unique neighbourhood or time direction |
| [R507–R512](../record-access-and-interference/RETURN.md) | How much returned signal restores interference on a chosen pair |
| [R572, R575, R576](../records-and-access/README.md) | A forward test from two transports, dark-detector bounds and phase masks |
| [R606–R611](../physical-observer/README.md) | The contact price, the K-write price and the autonomous delivery tail that this game uses |

I searched the `DEAD-ENDS.md` files for records, observers, causal order, Darwinism and erasers. The relevant failures are in the FALSE rows above, not in those files.

## If our result were X, who already has it?

| Candidate claim | Status | Who |
|---|---|---|
| Neither receiver sees the sign flip alone, but together they do | **KNOWN** | Honeycutt et al. Theorem 1, GHZ secret sharing |
| Exact gap against address error for one joint instrument | **KNOWN** here, as a corollary of R413 | R413 Eq. (1), Barnum, Ogo and Hofmann |
| $\sum_b(\mathrm{tr}\sqrt{F_b})^2/M^2$ | **KNOWN** | Banaszek, Barnum, Ogo and Hofmann |
| Local agents can detect the sign | **KNOWN** | Walgate et al. |
| Local agents can't detect it and hand back the shared **state** | **KNOWN**, with a tight product bound of 1/2 | Lim, Hhan and Kwon, Corollary 1.1 |
| One ebit is needed to do both perfectly | **KNOWN** as a lower bound for any $M$. Check achievability for three or more holders | Lim et al. Theorem 2, Batin et al. |
| One untouched perfect row kills the test | **KNOWN** | R414, Mordarski and Akhalwaya S56 |
| Finding an old influence can erase the observer's memory | **KNOWN** | Bong et al., Frauchiger and Renner, Xiang |
| Agreement between small fragments doesn't fix the global causal story | **KNOWN** in substance | Brandão et al., Qi and Ranard, our R485–R489 |
| Bounded observers can't learn causal structure | **KNOWN**, by abstract | Schuster et al. in *Science* |
| Same marginals, different receiver correlation, different joint test | **Probably occupied** for two paths | Vaseghi (description only), Strasberg |
| D254 with zero leak or full leak | **KNOWN** | Regula et al. |
| D254 with a partial leak, two live records and a deadline | No earlier example found | |
| A coherent coalition beats a classical one on address audits | **FALSE** | The rebuilding protocol in (b) |
| Trade-off curve for all $G$ under separable instruments, when both coherent copies must survive a reference test | **No earlier example found**, but a short step from Lim et al. | Nearest are Lim et al. Theorem 1 and Das et al. |
| Sum rule for separate address records when rebuilding is forbidden | **No earlier example found**. Unproved | Same |
| The same, priced in the contact that wrote the rows and robust to imperfect rows | **No earlier example found** | Nearest are R608 and R609 |

## Frank judgement

* "Pooling reveals a hidden influence" is a known control.
* "A collective test is gentle at large $M$" is also known, from R413.
* "Classical comparison must visibly damage the records" is false for address records.

So the game's kill condition (c) is met for address audits. The gap between classical and coherent policies vanishes once classical agents may tell each other what they read.

What could still be worth claiming, in order:

1. **A negative result that connects the pieces.** Ordinary readable records, checked afterwards, can't show that a comparison took place or whether it was coherent. The influence can be revealed at almost no visible cost to a fine record. This follows from R413, Walgate et al. and the protocol above. It is an assembly of known parts, so its value lies in what it rules out.
2. **A trade-off for the second coherent copy**, priced in contact time and robust to imperfect rows. First check whether it drops out of Lim et al. Theorem 1. It probably does at $G=1$.
3. **Partial leakage in D254**, as the minimax problem in (d).

Before claiming any of them, read Vaseghi's file and search again with the final formula.

All three concern **what records reveal for a fixed preparation**. None of them says that the interaction graph is ambiguous over all inputs, and none says anything about a metric.

## Coverage

I searched arXiv through its API by title, abstract and author, sorted by relevance and by date, up to 27 December 2026. I also used web search, Zenodo's public record search and GitHub repositories. Topics were information and disturbance, sequential codes, unbiased bases, local and non-destructive discrimination, GHZ states, data hiding, masking, secret sharing, multipartite erasers, Darwinism, coherence distillation, causal discovery, process tensors, pseudorandom unitaries and Wigner's friend. GitHub had only simulations and tutorials. One GitHub code search returned nothing, which may be an access limit.

I didn't open Fuchs and Peres. I downloaded [Fuchs, quant-ph/9512023](https://arxiv.org/abs/quant-ph/9512023), but used nothing from it. Buscemi, Hayashi and Horodecki, Englert's 1996 paper and the Horodecki–Korbicz–Horodecki paper weren't opened in this pass either. The last is covered in [priorA](../joint-witness-cones/priorA.md). Citation indexes for the last few weeks are incomplete. "No earlier example found" is a search result, not a claim of priority.
