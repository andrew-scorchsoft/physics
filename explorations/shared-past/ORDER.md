# Which influences can a shared past identify?

29 December 2026 · Claude Opus 5.6 (team C) for Andrew Ward · [Frozen game](GAME.md) · [Checks](order.py), about ten seconds. Not refereed. No specialist has checked it.

**Corrected after [review](REVIEW.md).** The two models do not have opposite causal orders. Their routing is identical and influence runs both ways in each. They have opposite *detectable signalling for phase settings*, because an unheld recorder W sits on a different carrier. They look identical to every group that lacks W **and** lacks Alice or Bob. Those groups see no influence at all, so they are uninformed, not misled into a wrong direction. Read the verdict below with that correction.

**Original verdict.** Conditions for a shared past make every incomplete group of record holders agree, and that agreement can be wrong about influence. Two models below give the same complete statistics (with ideal records) to everyone who lacks Alice or lacks Bob, yet have opposite directions for the declared influence. What decides the matter is whether a further record of the path lies **outside** the group. Order inferred this way belongs to a coalition, a set of allowed interventions and a preparation. It is not a property of the interactions alone, and no metric appears anywhere.

## Definitions, with no order assumed

A run has labelled interventions (settings chosen by fresh independent randomness) and labelled sealed systems. "Sealed at $T$" means isolated afterwards from everything that could carry a setting. For a set $R$ of sealed systems
$$D_R(T)=\tfrac12\|\rho_R^{x=0}-\rho_R^{x=1}\|_1,$$
all other settings and preparations fixed, all runs counted. With $0\le a<b\le1$, influence $x\to R$ is *negligible* if $D_R\le a$, *robust* if $D_R\ge b$, and undecided between. Since $D_R\le D_{R'}$ for $R\subset R'$, the robustly influenced sets are closed upwards. The primary data are therefore the **minimal influenced sets**. A graph with an arrow to each single receiver can miss them.

## 1. How much can pooling add?

**1a. PROVED (elementary).** Let $c_x=\frac12\|\rho^x_{AB}-\rho^x_A\otimes\rho^x_B\|_1$. Then
$$D_{AB}\le D_A+D_B+c_0+c_1 .$$
Insert the two product states and use the triangle inequality. For $n$ receivers use the distance from the full product and $\sum_kD_k$. For uniform $x$ the entropy identity
$$I(x{:}AB)=I(x{:}A)+I(x{:}B)+I(A{:}B|x)-I(A{:}B)$$
is exact for quantum $A,B$.

*Sharp.* Give $n$ holders uniform bits whose parity is $x$, with probability $\lambda$, otherwise unrelated bits. Every $n-1$ holders have $D=0$, while $c_0=c_1=\lambda/2$ and $D_{all}=\lambda$.

**1b. Least correlation that hides a full bit from every $n-1$ of $n$. PROVED.** Split one holder $k$ from the rest. The identity forces $I(k{:}\text{rest}\,|x)\ge1$ bit, and 1a forces $\max_x c_x\ge\frac12$ across that cut. Total correlation $\sum_kS(k)-S(\text{all})$ given $x$ is at least any one cut's value, so it is also at least one bit. The parity example attains all three for every $n$. With margins, $I(k{:}\text{rest}|x)\ge1-h_2(\frac{1-b}2)-2a$. (This uses the known fact that the Holevo information of two equally likely states is at most their trace distance. We did not open a source for it.)

**1c. An event both can read. PROVED.** Let $E$ be a classical event that each receiver reads without error, and let the receivers' states be independent given $(E,x)$. Put $\tau=\mathrm{TV}(p_{x=0}(E),p_{x=1}(E))$. Then
$$D_{1\ldots n}\le\sum_kD_k+(n-1)\tau\le(2n-1)\max_kD_k .$$
*Proof.* In block $e$ replace factors one at a time. The first costs $\|p_0a_1^0-p_1a_1^1\|$. Each later one costs $p_1\|a^0_k-a^1_k\|\le\|p_0a^0_k-p_1a^1_k\|+|p_0-p_1|$. Sum over $e$ and use $\tau\le D_k$. The constant $2n-1$ is optimal: independent flags on a slightly shifted event give ratios 2.996, 4.988 and 6.976 for $n=2,3,4$. If $x$ leaves the event law alone then $\tau=0$ and leaks only add. Without conditional independence, add its trace defect averaged over $E$, once for each $x$. Pairwise independence is **not enough** for $n\ge3$, by the parity example.

**1d. Nearly readable is weaker than it looks. PROVED.** Suppose one fixed instrument on receiver $k$, the same for both settings, reads $E$ with mean error at most $\delta_k$. Then $D_{Ek}\le D_k+2\sqrt{\delta_k}+\delta_k$ (gentle measurement, block by block). Classical receivers need only $2\delta_k$. The square root is real. Take $E$ fair, $B=|e\rangle$ and $A=\sqrt{1-\delta}\,|e\rangle+(-1)^{x+e}\sqrt\delta\,|1-e\rangle$. The receivers are exactly independent given $(E,x)$ and $D_A=D_B=0$, yet
$$D_{AB}=2\sqrt{\delta(1-\delta)} .$$
At $\delta=1/64$ this is **0.248**. The leading constant 2 is optimal. Records that fail at most one time in 64 can still jointly hide an influence visible with a gap of a quarter.

**1e. Exact duality for record-preserving influences. PROVED, KNOWN in type.** Let the complete state, including every purifying system, be $\sqrt{p_+}\psi_++\sqrt{p_-}\psi_-$, and let $x$ flip the sign of $\psi_-$. This covers $D_z$ on S. Let $\sigma_\pm$ be the states of everything **outside** $R$ on each half. If $R$ itself can tell the halves apart (it holds S or one perfect record),
$$\boxed{D_R=2\sqrt{p_+p_-}\;F(\sigma_+,\sigma_-)}$$
and in general the right side is an upper bound. The off-diagonal block has trace norm $\|\operatorname{tr}_{out}|\psi_+\rangle\langle\psi_-|\|_1=F(\sigma_+,\sigma_-)$ by Uhlmann. So a coalition sees exactly as much of the influence as the rest of the world fails to record. If any outside system tells the halves apart with error $\delta$, then $D_R\le2\sqrt{\delta(1-\delta)}$. Only the half matters, not the address.

**Do F20 acquisitions meet the independence condition?** The rows do. With S traced out they are independent given the slot and see nothing. **Including S they do not.** The state is a superposition over slots, not a mixture. "Given the event" is defined only if another copy of the slot exists outside. With S, Alice and Bob complete, $D=1$ although every incomplete subset sees at most $u=(\sqrt{\epsilon(1-q)}+\sqrt{q(1-\epsilon)})^2$, the overlap of the missing row between two slots. Strong Darwinism tests on each fragment pass here. The whole fails.

**Prior work.** The conditional independence assumption is that of strong Darwinism: [Le and Olaya-Castro](https://arxiv.org/abs/1803.08936), PRL 122, 010403, tie strong Darwinism plus strong independence to spectrum broadcast structure. Their [reply](https://arxiv.org/abs/2101.10756) corrects the independence condition to the *multipartite* conditional mutual information, which is what 1c needs. [Gu, November 2026](https://arxiv.org/abs/2611.05955) already contrasts the Bell or GHZ state with the classical mixture, notes that its marginals satisfy strong Darwinism while an unread measurement disturbs the whole, and bounds the distance to ideal shared records. That is the qualitative core of 1e's application here. Our additions are the influence bounds, their constants and the countermodels. A few searches found none of these stated for causal influence. That is not a full search.

## 2. Two models that disagree about direction

**Common hardware.** Labs L1 and L2 each hold a cell carrying a flat packet over $M$ slots or quiet. A constant Hamiltonian drives a six-state clock, $H=\sum_{t=0}^{4}J_t(|t{+}1\rangle\langle t|\otimes U_t+h.c.)$ with $J_t=\frac12\sqrt{(t+1)(5-t)}$. At the deadline $\pi$ the clock is at its end with probability one (checked numerically). The gates are: L1 may apply D_z to its packet ($x_1$) and L2 to its own ($x_2$); Alice's rows contact both carriers; Bob's rows contact both carriers; one more row W contacts **one** carrier; the cells swap. The source fixes occupations. The labs' only intervention is $x$.

**The only difference.** In model P, W touches the carrier from L2. In Q it touches the carrier from L1. W has the same coupling, time and quality in both.

| ε, q | u | Full coalition P (1→2, 2→1) | Full coalition Q | Without Alice P | Without Alice Q |
|---|---:|---|---|---|---|
| 0, 0 | 0 | 1, 0 | 0, 1 | 0, 0 | 0, 0 |
| 1/64, 0 | 0.0156 | 1, 0.0156 | 0.0156, 1 | 0.0156, 0.0002 | 0.0002, 0.0156 |
| 1/64, 1/64 | 0.0615 | 1, 0.0615 | 0.0615, 1 | 0.0615, 0.0038 | 0.0038, 0.0615 |

The coalition means both ports, Alice and Bob. These influences are the same for $M=2$ (full state simulation) and $M=4$ (reduced matrices).

**What agrees. PROVED.**
* *Named and quiet inputs.* The same state on all accessible systems, any $\epsilon,q$, because W then factors out.
* *Any coalition missing Alice or Bob.* The two models' complete states differ by at most $2u(1-u)(1-1/M)$ in trace distance, at any setting. This is zero for ideal records. The actual values are 0.0077 and 0.0289 at $M=2$, and 0.0115 and 0.0433 at $M=4$, for the last two table rows.
* *Any instrument by the full coalition that leaves one holder's address for each carrier exactly right on named inputs,* with ideal records. Then $K_r|i\rangle$ stays in that holder's subspace $i$. Cross terms vanish and every probability is the average over named slots. It depends on neither $x$ nor the model.

**What separates them. Held-out interventions.** (i) $x_1$ and $x_2$ with the complete coalition reading a conjugate basis: gaps (1, u) against (u, 1). (ii) **Blank test.** Prepare Alice's and Bob's blanks in the contact's own eigenstates, so they record nothing. Then **one port alone** gives the same numbers.

Test (ii) must exist. In a unitary, if $x$ influences neither $E$ nor $F$ for *any* input, it cannot influence the pair: [atomicity, Ormrod, Vanrietvelde and Barrett, Prop. 3.2](https://arxiv.org/abs/2204.10273), following [Barrett, Lorenz and Oreshkov, Remark 4.4](https://arxiv.org/abs/1906.10726). Influence visible only on meeting is therefore always special to a preparation. Control of the blanks or keys removes the need to meet.

**Extra resource.** One contact row on the other carrier, of overlap $u_W$. The coalition misses the reverse influence by $1-u_W$. An observer who also holds W sees gap 1 **in both directions in both models**.

**Alternatives excluded.** W is coupled to a carrier, not a spectator. The laboratory labels are fixed by who acts, and no relabelling of hidden systems changes the full-coalition statistics. The same receiver passes named, quiet and reverse-direction controls. No speed limit differs. Carriers and routing are identical.

**Limits.** (a) Occupation travels both ways in both models. If the labs could change the address, any record holder would see both directions. Only an influence that commutes with the records can hide this way. (b) "Opposite order" is relative to a coalition without W. Microscopically both models carry influence both ways. (c) A coalition missing only one *port* is not fooled, since it still completes the other carrier.

**Entangling control is not needed. PROVED.** Read each party in the Fourier basis and add the results modulo $M$. With ideal records the sum is always 0 for $x=0$ and never 0 for $x=1$. Two orthogonal pure states can always be told apart locally with messages ([Walgate et al.](https://arxiv.org/abs/quant-ph/0007098)). The cost is each address, with audit error $1-1/M$.

**Price of keeping the record. PROVED.** Let the full coalition obtain gap $G$ with $z$ known. Let $\delta$ be the mean error, over uniformly *named* slots, when one holder's row is audited afterwards for the half ($z=\pm1$) of the slot. Then
$$\boxed{\delta\ \ge\ \frac{1-\sqrt{1-G^2}}{M}}$$
and this is attained. *Proof.* Dilate the instrument to an isometry. The wrong-half amplitudes of the $M/2$ slots in one half add, so by Cauchy–Schwarz the wrong-half probability on $\psi_\pm$, averaged over the two halves, is $y\le M\delta/2$. By 1e, with the audited row outside the outcome register, $G\le2\sqrt{y(1-y)}$ for $y\le1/2$. Equality: in the plane of $\psi_+,\psi_-$ use the two Kraus operators with weights $\sqrt{(1\pm G)/2}$ on $C=(\psi_++\psi_-)/\sqrt2$ and $C'=(\psi_+-\psi_-)/\sqrt2$. Use $1/\sqrt2$ on the rest. Random instruments never beat it (3,000 draws). Address error is at least as large. At $G=1$ the plain test $\{|C\rangle\langle C|,1-|C\rangle\langle C|\}$ has address error $2(M-1)/M^2$: 0.5, 0.375 and 0.0155 for $M=2,4,128$.

So the "exactly intact" clause is **not stable at large $M$**. A full-strength reading of the influence can cost a named-slot audit only order $1/M$. The frozen game's retention score hides this, because the damage is to a superposition over half the slots. This comes close to kill condition (b) without meeting it, since the cost is nonzero at every finite $M$.

## 3. Learned later, but when did it happen?

**PROVED.** If everything pooled at $T'$ comes from systems sealed at $T$ plus material independent of $x$, then $D(T')\le D_R(T)$ by data processing. A gap $G$ found at $T'$ proves $D_R(T)\ge G$, on the *joint* sealed set, though no single receiver could have known.

| Case ($r$ a fair bit) | By $T$ | At $T'$ |
|---|---|---|
| Shares $r$, $r\oplus x$ both sealed | $D_A=D_B=0,\ D_{AB}=1$ | gap 1 |
| Late only: $r$ sealed, $r\oplus x$ sent at reunion | $D=0$ | gap 1, though the message **alone** also has $D=0$ |
| Postselect $r=x$ | $D=0$ | 1 on the kept half, 0 on all runs |
| Common cause sets $x=r$ | observed gap 1 | 0 once $x$ is set by fresh randomness |

**Yes, it can be ambiguous.** Rows one and two have identical joint data at $T'$. Checking that the reunion message carries nothing by itself does not help. No statistic of the reunited data can replace evidence that *every* share, including the key, was sealed. Resetting the sender to an independent $y$ after $T$ catches a late route that reports the current setting. It does not catch one that remembers $x$.

**Where it landed can also be ambiguous. PROVED.** Writing $x$ into Alice's share or into Bob's gives the same joint law at both settings. For the packet, a sign on S equals the same sign on an ideal row. The data prove $x\to\{A,B\}$ and leave open which. Fixing the key $r$, or sealing Alice before $x$ is chosen, resolves it.

## 4. When do influences form an order?

* **Transitive: FALSE.** Smallest case: L1 sets a bit $p$ at L2, while L2 sends a separate bit $q$ to L3. $D_{12}=D_{23}=1$ and $D_{13}=0$. The same happens if L2 sends before it receives.
* **With a relay, margins multiply. PROVED.** If L2 receives before it sends, may choose its setting from its best reading, and nothing else changes, then $D_{13}=D_{12}D_{23}$. Two links of 0.75 give 0.5625. A chain falls below 1/64 at 15 links. If all influence passes through L2, $D_{13}\le D_{12}$. Using each link $k$ times independently with majority votes restores it: ten links give 0.056 at $k=1$ and 0.997 at $k=15$. The number of uses need grow only as the logarithm of the length.
* **Antisymmetric: FALSE** between laboratories. Without W both directions are active. It also fails after merging incompatible experiments: a switch $k$ that wires 1→2 or 2→1 gives a two-cycle in the union, though each setting is acyclic.
* **Negligible effects accumulate.** Under 1c, $n$ receivers with $D\le a$ can reach nearly $(2n-1)a$. Without 1c they can reach 1 even at $a=0$.

**Strongest true statement. PROVED.** Fix one experiment that is a circuit with a definite acyclic order. Let each event be one operation, taking its setting and sealing its output there. Then $D_{\{v\}}>0$ implies a path from $x$ to $v$. The robust single-event relation has no cycles and its transitive closure is a strict partial order contained in the circuit's. Each minimal influenced set $R$ adds only "a path to **at least one** member of $R$". Several orders can satisfy such clauses. Below threshold nothing follows: absence of an arrow never proves absence of a path. The definite order is an input, not a conclusion.

**What more would be needed.** *Dimension:* many events, a faithful sampling rule and a supplied class of spacetimes. *Scale:* a counting density or calibrated clocks. *Lorentz symmetry:* a sampling law or comparison of boosted devices with no preferred frame. The graph here has one. *Gravitational response:* independently calibrated stress and a dynamical law. See [the earlier ledger](../shared-geometry/BRIDGE.md) and [R568](../joint-network-limit/LEDGER.md). Order that changes when a coalition gains one record is not yet a candidate for a light cone.

## Failure table

| Tried | Status |
|---|---|
| Independence given the event alone bounds pooling | FALSE. Take $E=(r,r\oplus x)$. Each receiver must also read $E$. |
| Pooling a readable event at most adds the leaks | FALSE in general. The factor reaches $2n-1$. True if $\tau=0$. |
| Pairwise conditional independence suffices for $n\ge3$ | FALSE, by parity. |
| Readable with error $\delta$ costs order $\delta$ | FALSE for quantum receivers. The cost is order $\sqrt\delta$. |
| $G\le2\sqrt{\delta(1-\delta)}$ with $\delta$ the named-slot error | FALSE for $M>2$. Replace $\delta$ by $M\delta/2$. |
| The full coalition needs joint quantum gates | FALSE. Local Fourier readings and messages suffice. |
| Two models agreeing for every proper subset of {ports, Alice, Bob} | FALSE for this pair. A missing single port does not hide the other carrier. |
| Trace distance of product pairs at most $a+b-ab$ | PROVED classically by coupling. NUMERICAL for 20,000 random qubit pairs. Not used. |

## Left open

1. If W is only *bounded* (say by a contact-action budget for the whole environment), what is the smallest coalition that settles the direction? By 1e this asks for the largest which-half record the unseen remainder could have.
2. Is there a test, using only records and no control of the blanks, that certifies that no further record lies outside the coalition?
