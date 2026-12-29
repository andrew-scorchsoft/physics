# Referee report on PARTIAL-SHIFTS, MEDIUM and PROTOCOLS

29 December 2026 · Claude, a separate agent with no part in these notes, asked to break them. My program is [`review5.py`](review5.py) (about a minute). It is built from the words of the notes and imports one of their scripts only to compare final numbers. No literature search. No specialist has checked any of this, and **nobody has checked the new proofs marked "mine"**.

**Verdict.** No central result falls. One stated scope is false, and one proof has a gap that I have closed. The "2.3f" price was claimed for all signs but shown only for some. It can be rescued for every balanced sign by a different protocol.

*Redone* means my own derivation, *code* my own simulation or search.

| Claim | Verdict | How |
|---|---|---|
| **A1** boxed bound, step 3 included | **Stands with a fix.** Proved for a sign on a flat packet under any law of the shifts | Redone, code |
| A1 scope: "with uniform marginals… any influence on S is covered" | **False as worded** | Explicit counterexample |
| **A2** $1.17w/M$ protocol | **Stands with a fix.** Only for signs with $z_{i+c}=-z_i$. Others balanced on classes cost about $2c/M$ | Redone, code |
| **A3** floor $0.12w/M$ | **Stands**, now PROVED | Redone, code |
| **A4** $G\to(1-p)+4\delta(1-\delta/p)$ | **Stands with a fix.** State the limit and the sign condition | Redone |
| **A5** "if both can date the event to $f$, the price is about $2.3f$" | **Unproved as worded.** True for every balanced sign by the protocol below | Redone, code |
| **B1** one secret relative offset, S and Alice joint | **Stands with a fix.** One step of the proof fails when the influence isn't a pure sign | Redone, code |
| **B2** persistent offset opened by residues, no run lost | **False in general.** True under three conditions | Redone, code |
| **C** Lemma 8 | **Stands with a fix.** Say whose label S's follows | Redone, code |
| C Theorem 9 | **Stands**, and it needs only average errors | Redone, code |
| C Protocol 3, $G=1$ and exact errors | **Stands with a fix.** Alice and Bob must swap roles at random | Code at $M=2,4,6,8$ |

Throughout, "dated" means a keeper knows its own shift to within a window of slots.

## A. PARTIAL-SHIFTS

### A1. The box

*Step 3 is right.* Fix Alice's shift $g$ and put $k=i+t$, $h''=h+t'-t$. Then $p_ka_{l,t}^2b_{l',t'}^2$ is a named run at address $k$ with shifts $(g,h'')$, where Alice reads $t$ slots low and Bob $t'$ slots low. For given $(k,g,h'',t,t')$ there is exactly one $(i,g,h)$, so nothing is counted twice. Both $t,t'\ne0$, so both rows are wrong. That chance is at most $\min(d_A,d_B)$. Good shifts give $\mu(g,h)\le C\mu(g,h'')$ because $t'-t\in I-I$. The averaging is also right: $(\sqrt a-\sqrt b)_+^2$ is an upper envelope of linear functions, so it is convex. The bound holds for the *mean* of the two holders' errors, averaged over addresses and real shifts.

*Attack.* Optimised branches at $M=4$, five laws, up to six choices of $I,C$ each. The coherence lost never exceeded what the box allows. It reached that limit in four of the five laws, so the branch inequality can't be improved in general.

*The false scope.* Uniform marginals don't make the pair of rows independent of the address. Take $M=4$, $g$ uniform and $h=\pi(g)$, where $\pi$ swaps 2 and 3. Both marginals are uniform. The sender either leaves S alone or moves it by two slots. The dephased S state is the same, so $D_{\rm rec}=0$. The three readings then never coincide between the two settings, so reading everything gives $G=1$ at $\delta=0$. The box, with $\eta=0$, says $G\le0$.

**Replace the Scope paragraph by:** "PROVED in two cases. (i) The influence is a pure sign or phase on the addresses, for any joint law $\mu$, with $D_{\rm rec}=0$. (ii) $\mu(g,h)=\nu(h-g)/M$, that is, a common shift that is uniform **and independent of $\rho$**, for any influence on S. Uniform marginals alone are not enough. For other laws $D_{\rm rec}$ must at least include both rows, and that case is not proved."

**Replace "Take a set of slides $I$…" by:** "Take a set of slides $I$ and $N$ translates of it that together cover the $M$ slots."

**Change CONJECTURE to:** "PROVED (redone by one referee)".

### A2. Which signs the residue protocol works for

Let $c\ge w$ divide $M$, and $n=M/c$. Bob doesn't know his own shift, so he can't know which slots of his row carry a minus.

| Sign | $G$ | Error on each row |
|---|---|---|
| $z_{i+c}=-z_i$ for all $i$ (so $n$ is even). Alternating signs with $c$ odd are one case | 1 | $1-\big(\frac{n-2+\sqrt2}n\big)^2\approx1.17c/M$ |
| Sums to zero on every class modulo $c$ | 1 | $2(n-1)/n^2\approx2c/M$. Bob asks only "flat or not?" |
| Balanced overall, but not on every class | below 1 | the class must first be balanced |

The conditions are exact for this protocol. In my test at $M=12$, $c=3$ a sign balanced only overall gave $G=0.5$. For $M$ a power of 2 and the alternating sign, no $c>1$ dividing $M$ works. So the opening "a perfect test costs $w/M$… from both sides" is not proved for every balanced sign. With $\rho$ known exactly, every balanced sign costs at most $2(M-1)/M^2$, so THEOREM's restriction to characters in the row "let $g=h$" is needed only for the constant 1.17.

**Add to the Answer:** "The upper side holds for signs that sum to zero on every class modulo some $c\ge w$ of order $w$ that divides $M$. For other balanced signs, with only the *relative* shift known, it is OPEN."

*Who holds what.* Bob keeps his own row, handled by a test, and announces $k$. Alice keeps her residue but loses the rest of her reading in the Fourier step. She rebuilds the row from Bob's $k$. So one row is a handled original and one is a rebuilt copy. Both are wrong on the same runs.

### A3. The floor

Stands. For every balanced sign on a flat packet, $G=1$ needs $\delta\ge\max_L\frac{1-2(L-1)/w}{\lceil M/L\rceil+2}$. Times $M/w$ this is 0.125, 0.121, 0.112 and 0.101 at $M/w=\infty$, 16, 4 and 2. I also recomputed the right-hand numbers in section 3, and the bell-shaped floors up to $\sigma/M=0.1$. They agree. So MEDIUM's zeros at $\sigma/M=0.01$ to $0.3$ can be replaced by 0.002, 0.006, 0.018, 0.072 and 0.25, for a sign.

### A4. A clock known some of the time

The upper bound $G\le(1-p)+p\,\phi(\delta/p)$ holds at every $M$, because the error in the unknown share is at most $\delta/p$. It is reached only in a limit.

**Say:** "Fix $p$ and $\delta\le p/2$ and let $M\to\infty$, with block size $s\to\infty$ and $s/M\to0$. For signs with $z_{i+M/2}=-z_i$, messages reach $(1-p)+4\delta(1-\delta/p)$. For other balanced signs only the upper bound is proved."

### A5. Dated records: a perfect test for every balanced sign (mine)

The note goes from "both records are good to $f$" to "$\rho$ is known to $2f$" and then uses the residue protocol. That inherits its condition on the sign. It also throws information away, because keepers who can date the event know their *own* shifts. And S knows its own label in the theorem's setting. So S can do the relabelling, and nothing has to commute with a shift.

**Statement (PROVED here, not refereed).** *Flat packet, any balanced sign, $M$ a multiple of $4w$ with $M\ge8w$. Each keeper knows its own shift to within $w$ consecutive values, under any joint law inside those windows. S knows its label. Then messages reach $G=1$, and each row's error, averaged over addresses, is*
$$\delta\le\frac{2(2-\sqrt2)(2w+2)}M\approx2.34\Big(f+\frac1M\Big),\qquad f=w/M .$$

*Protocol.* S announces which block $B$ holds its label, from a public partition into balanced blocks whose slots are at least $w$ apart round the circle. The sets $i+[g_0,g_0+w)$ for $i\in B$ don't overlap. So each keeper can measure its own shift exactly without learning which $i\in B$ it holds. S and Alice then read within the block in Fourier bases. Bob makes the sharp one-keeper test on $|B|$ slots, with the signs known, and announces $k\in B$. Alice writes $k$ plus her own shift. Averaging $2(2-\sqrt2)/|B|$ over addresses gives $2(2-\sqrt2)/M$ times the number of blocks.

*A partition with at most $2w+2$ blocks exists.* Put $L=w$ and $M=4mL$ with $m\ge2$.

1. Cut the circle into $4m$ arcs of $L$ slots. Let $O$ be every second arc and $E$ the rest. Move the cuts forward one slot at a time, in turn, until all have moved by $L$. Each move changes the sum of $z$ over $O$ by $\pm1$. At the end $O$ and $E$ have changed places, so the sum has changed sign. It is therefore zero at some step, and then $E$ is balanced too. At such a step either all arcs have $L$ slots, or one has $L+1$ and one $L-1$, both in the same half (otherwise $|O|$ is odd). Slots in different arcs of one half are at least $L$ apart.
2. Colour the slots of a half with $K$ colours, where $K$ is its longest arc. Use each colour at most once per arc, and spread each sign as evenly as whole numbers allow. This is possible: the even fractional split satisfies a network-flow problem with whole-number limits, so a whole-number solution exists. Take the colours out one at a time.
3. If all arcs have $L$ slots, each colour gets $m$ of each sign. That is $L$ blocks.
4. Otherwise $K=L+1$. Unbalanced colours come in pairs, $a$ with one plus too many and $b$ with one minus too many, of equal size $2q+1$. Suppose some arc holds only $a$, with a plus, or only $b$, with a minus. Moving that slot to the other colour balances both. If not, but some arc holds only one of them, then every arc with only $a$ has a minus and every arc with only $b$ a plus. Counting pluses gives an arc where $a$ has a plus and $b$ a minus. Swap there and move one of $a$'s lone minuses to $b$. Both balance.
5. If $a$ and $b$ use exactly the same arcs, they both miss the short arc, since every other arc is missed by at most one colour. Only one such pair of colours can exist. Split off a plus of $a$ and a minus of $b$ from different arcs as one extra block. This is possible because $m\ge2$. So there are at most $L+(L+1)+1$ blocks. ∎

*Checks.* Full simulation at $M=16,24,32$ with random signs and random joint laws gave $G=1$ and equal errors on both rows, 0.17 to 0.31. The partition worked for 98 random and wave-like signs up to $M=120$.

*Better for tidy signs.* If $w$ divides $M$ and the sign sums to zero on each class modulo $w$, S can simply announce its label modulo $w$. That gives $M/w$ slots per block and a price of about $1.17f$, half the note's figure. The balanced signs are known in S's frame, so no antiperiodic sign is needed.

*From below.* For independent flat windows of $w$ slots, A3's floor applies: $\delta\gtrsim0.12f$.

*Rows.* As in A2: Bob's is a handled original, Alice's is her own shift plus a copy of Bob's $k$.

*Limits.* The error is averaged over addresses. The two slots of an extra block can have error ½. Other values of $M$ are not proved. If the signal's own label isn't known to S, or a keeper's window is only probable, this doesn't apply as written.

**Replace the sentence by:** "If the signal's slot is known in S's own frame and each keeper can date the event to within a window of a fraction $f$ of the packet, then for **every** balanced sign a perfect test by messages costs each row at most about $2.34f$, averaged over addresses. For signs balanced on classes modulo the window it costs about $1.17f$. With flat independent windows no protocol does better than about $0.12f$. Alice's row ends as a rebuilt copy, Bob's as a handled original." In the audit table, "agreement to within $w$ opens the test at $1.17w/M$" needs A2's condition.

The verdict "locked and informative about the event: no" survives, and now rests on a protocol for all balanced signs.

## B. MEDIUM

### B1. One secret offset

The inequality for each branch is right, also when Alice's label has a common shift known or unknown (condition on it and average). But "the rest of the theorem's proof is unchanged" is wrong. With S and Alice joint, Alice's branch error $d_A$ depends on the setting $x$. The theorem uses that it doesn't. For a pure sign the two agree and nothing is lost. In general use this instead.

*Repair (mine).* Let $C^x,E^x$ be the branch's weight with Alice right and wrong, $w=C+E$, and $b=d_B$, which doesn't depend on $x$ because $h$ is fresh and uniform. The branch probability is at least $g(C^x,E^x)$ with $g=w\,[1-\phi(E/w+b)]$. With $y=E/w+b\le1$,
$$\partial_Cg=(1-y)^2+2(y-b)(1-y)\in[0,1],\qquad\partial_Eg=\partial_Cg-2(1-y)\in[-1,1],$$
and $g=0$ for $y\ge1$. So $|g(C^0,E^0)-g(C^1,E^1)|\le|C^0-C^1|+|E^0-E^1|$. Summed over branches the right side is at most $2D_{\rm rec}$, since "branch $m$, Alice right or wrong" is one measurement on the dephased states. With $\min(u,v)=\frac{u+v}2-\frac{|u-v|}2$ and concavity of $\phi$,
$$G\le D_{\rm rec}+\tfrac12\sum_x\phi(\delta_A^x+\delta_B^x)\le D_{\rm rec}+4\delta(1-\delta).\ ∎$$

*Attack.* About 1,200 semidefinite programmes at $M=2$, with random influences on S and every joint S–Alice measurement against Bob's Swap protocol. None exceeded the bound.

**Replace the last sentence of the proof by the paragraph above, and the statement's end by:** "…where $D_{\rm rec}$ is for S and Alice's row together, given any common shift, with slot coherence removed, and $\delta\le\frac12$ bounds both errors for both settings."

### B2. Residues over several runs

"A named record loses nothing" is right. So is the CRT step, but only up to the least common multiple of the moduli that can be used. Each must divide $M$, and the sign must sum to zero on every one of its classes.

| $M$ | Alternating sign: offset found modulo | Two halves: modulo |
|---|---|---|
| 8 | nothing | 4 |
| 12 | 3 | 6 |
| 64 | nothing | 32 |
| 420 | 105 | 210 |

So at $M=420$ the alternating sign leaves four possible offsets, not one, unless the offset was already known to within 105. The note says "among 105 values" but the headline doesn't. Also, during the first runs Alice can't yet turn Bob's $k$ into her own label. Her row must stay a stored quantum state, or blank, until the offset is known. For the constant 1.17 Bob must know the sign in his own frame, as in A2.

**Replace by:** "Without losing any run: if the offset is known to lie in a window no longer than the least common multiple of the usable moduli (divisors of $M$ on whose classes the sign is balanced), and if Alice's row can wait until the offset is known. Otherwise one run is spent. Reading both rows on that run gives the offset exactly and damages neither record. Only that run's test is lost." The kill of laboratory clocks needs only the last three sentences.

## C. PROTOCOLS

**Lemma 8.** Right if S has done nothing, or if S's label is taken equal to one holder's. With three independent labels and S also sorting, it fails by a factor up to $M$. **Add:** "S's label is taken equal to one holder's, and S's own diagonal steps are merged with that holder's."

**Theorem 9.** I redid every line. The points that could have gone wrong don't.

* The unequal audit has S's label equal to that of the holder who finishes second. S's effect then enters only through $\tilde q$.
* The returned slot may depend on everything said later.
* At most $1/\theta$ slots of $K$ remain besides $t$.
* The setting $x$ excluded may differ from leaf to leaf. That is why both $x$ are summed, giving $4\theta\eta_a+\theta\eta_a$.
* Public coins only add branches, for labels fixed before the coins.

4,000 random branches gave at most 0.27 of the allowed total, so the constant is loose. Two gains:

* The proof uses only averages: $E$ over equal labels, and $U$ over uniform independent pairs. **Replace "worse holder's worst case" by:** "it holds even for the mean of the two holders' errors, averaged over labels, as long as labels are chosen before the coins".
* *Not only at $G=1$ (mine, not refereed).* Without certainty, $|v_t|^2$ is bounded by three squares instead of two. That adds $3\min_x|\sum_iz_i^xv_i|^2$, which sums to $3M(1-G)$ over leaves. So $3G-2\le E'+2\sqrt{21E'U'M}$, and $\delta\ge\frac{3G-2}{2+18.4\sqrt M}$ for $G>\frac23$.

It doesn't cover protocols where both holders take phase-sensitive steps before either finishes. The note says so. The exponent for all message protocols stays a CONJECTURE.

**Protocol 3.** $G=1$ exactly, and total probability 1 on every pair of labels, in all ten cases at $M=2,4,6,8$ with up to six rounds. Their formula gives the mean of the two holders' errors to $10^{-14}$. The test in step 4 has error $\frac1{b+1}$ (redone). My own mixes give $0.3729$, $0.2877$ and $0.2494$ at $M=4,6,8$, as printed.

*Fixes.* (a) Alice and Bob have different errors. At $M=4$ with two rounds they are 0.3445 and 0.3650 on opposite signs. The table is for the mean, while the note defines $\delta$ as the worse holder. **Add to step 1:** "A public coin also decides which holder plays A." Then the table is right for both. (b) **Give the formula in step 3:** "$\tau=\big[\beta_D\alpha_C/(a\,\beta_C\alpha_D)\big]^{1/2}$, kept between $1/a$ and 1, where $\alpha,\beta$ are A's and B's current likelihoods per live slot in each class." (c) **Add to step 5:** "A also says if its label is $k$, and then both read. No packet does that."

## Not checked

The PPT tables, the tree searches, the "buzzer" model, the clock and drift numbers, the edge correction $t$, and the energy arguments in MEDIUM section 4. For $M\ge12$ I rely on their Protocol 3 formula, which my simulation matched at smaller sizes. I did not simulate A4. Whether the partition in A5 or any of these bounds is already published.
