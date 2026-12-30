# Referee report on CLOCK

29 December 2026 · Claude, a separate agent with no part in [CLOCK](CLOCK.md), asked to break it · program [`review8.py`](review8.py), about 20 seconds. I didn't open `clock.py`. I had read the proofs first, so I wasn't blind to the answers. No specialist has checked this. It covers the version of CLOCK committed as `77b5c664`, Statement 5 included.

**Verdict.** All five proofs hold, with every constant. S's clock can go. What needs mending is what the note says around them: the headline claims too much for detection and too little for the price, two sentences are false, and the comparison with [DATED](../round2/DATED.md) isn't fair as it stands.

| Claim | Verdict | How checked |
|---|---|---|
| Statement 1, S's clock can be removed | **Stands.** A short corollary of known tests, so label it that way | Redone, simulated |
| Its two consequences | **Stand** | Redone |
| Statement 2, $14f+16f/3J$ and $6f$ | **Stands with a fix** to the last sentence of the proof | Redone, simulated, attacked |
| "At least about $0.12f$" | **False in this note's $f$** for two independent windows. It is about $0.06f$ | Redone, computed |
| Statement 5, slow signs | **Stands**, and one condition can go | Redone, 2,170 signs |
| Clock error against run length "marks the line" between certain and nearly certain | **False** | Counterexample |
| Almost no sign has an exact block | **Stands.** It bites only for long packets | Redone |
| Statement 3, joint test | **Stands** | Redone, three table rows recomputed |
| Statement 4, $28\theta+5(1-\eta^2)$ and $12\theta$ | **Stands** | Redone, simulated |
| "Slots in the tails can be hit harder" | **False.** The peak is hit hardest | Its own proof, computed |
| "Finding a hidden cause needs the two records to agree" | **False as worded.** *Keeping the records* needs that | Two-line argument, simulated |
| The lock returns if the clocks can't be tied | **Stands with a fix** | Read against [MEDIUM](../round2/MEDIUM.md) |

## 1. The headline mixes up finding and keeping

Let all three read Fourier labels $q,p,t$. The amplitude is $\frac1{M^2}\sum_iz_i^xe^{-2\pi i(q+p+t)i/M}$ times a phase that holds every offset. On a flat packet the three labels always add up to a multiple of $M$ without the sign, and never do with it. So messages reach $G=1$ with **no clock at all**, for any three unknown offsets. This is the all-$X$ check of [1909.08979](https://arxiv.org/abs/1909.08979), Eq. (17). It ruins both rows. (Simulated at $M=24$: exact to $10^{-15}$.)

So "finding a hidden influence doesn't need a perfect clock" was known. "It needs the two records to agree about time" is false for finding. What agreement buys is a *cheap* test, one that leaves the records readable.

**Title:** "Finding a hidden influence *without spoiling the records* doesn't need a perfect clock".

**First lines of section 4:** "**No. Finding it needs no clock at all, if the records may be destroyed (known). Finding it and keeping both records readable needs the two records to agree about time to within a small fraction of the packet's length.**"

**Row "Find a sign where messages fail outright":** add "and none could, because reading three Fourier labels finds any balanced sign at any offsets".

## 2. Where the bounds say something

The lock allows $G\le4\delta(1-\delta)$, so a protocol only shows the lock is broken if it beats that at its own $\delta$.

| | Bound on $G$ above zero | Bound beats the lock |
|---|---|---|
| Statement 2, long packets | $f<0.065$ | $f\lesssim0.029$ |
| Same, as each keeper's own window | | about 1.5% of the packet |
| Statement 4, origin known | $\theta<0.036$ | $\theta\lesssim0.015$, or $w\lesssim0.037\sigma$ |
| DATED | always 1 | its whole range, up to 12.5% each |

* Statement 4 allows $\theta\le0.05$, where its own bound is empty.
* **The two $f$ differ.** DATED's $f$ is each keeper's window. Here $f$ is the window of $h-g$, about twice that. In DATED's units, Statement 2 says $1-G\le28f$ and $\delta\le12f$, against $G=1$ and $2.34f$.
* The bounds are loose. Hill climbing over signs found at worst $1-G=5.3f$ to $8.0f$ (the note's table stops at 5.4) and $\delta=5.0f$ to $5.8f$. With those, the protocol beats the lock at $f=0.031$ ($G=0.77$ against 0.55) and loses to it at $f=0.05$ (0.66 against 0.75).

So a perfect clock buys more than "only the last step". **Replace that sentence by:** "In the protocols we have, one perfect clock buys certainty, and a guaranteed record error about five times smaller. With no perfect clock, our bound beats the lock only if $h-g$ is known to about 3% of the packet, which means each keeper to about 1.5%. With one, it does so whenever each keeper is within 12.5%. Some patterns can be tested with certainty without it."

**In the Answer, after "of order $f$":** "The proved constants are large: the bound beats the lock only for $f$ below about 0.029." Replace "S's clock hardly matters" by "S's clock changes only constants and whether the test is exactly certain".

## 3. The floor has the wrong unit

The box gives $0.12w_1/M$ when each keeper has its own independent flat window of $w_1$ slots. In this note $w=2w_1-1$, so that is **$0.06f$**. It is $0.12f$ if $h-g$ is itself flat over $w$ values and the common offset is flat round the circle and independent. "Whatever S's clock does" is right: tell everyone $s$, and if it is independent nothing about $g,h$ changes.

The second half, for a test that isn't certain, also holds. With $1-G=Cf$ the box needs, for small $f$, $\delta\ge f\max_uu(\sqrt{1-2u}-\sqrt{Cf})^2$, less a term of order $\delta$. At $f=0.005$ it gives $0.125f$, $0.102f$, $0.079f$ and $0.052f$ for $C=0,1,4.5,14$, when $h-g$ is flat over $w$. It says nothing once $Cf\ge\frac12$.

**Replace by:** "For independent flat windows of $w_1$ slots each, so $w=2w_1-1$, … at least about $0.12w_1/M\approx0.06f$ …"

## 4. The proofs, redone

**Statement 1.** Right for any joint law. $q$ is uniform and independent of everything, and Alice needs only $q$ and her own $l$. It works on a line too, if slots are evenly spaced and Fourier labels are taken over any $N\ge M$.

**"One of the three clocks is perfect".** Fine for Alice or Bob. If only S is perfect, DATED also needs each keeper to know its *own* offset from the event to $w$ slots. Knowing $h-g$ isn't enough. **Replace the bracket by:** "(with DATED's conditions on $M$ and $w$, and each keeper's own offset from that clock known to $w$ slots)".

**Statement 2.** I rebuilt the chain, its powers (its two vectors have inner product ¼, norm ½), the $\frac73$, the $R/3$, the one slot per arc and the seam. All right. $J\ge1$ and $w\le R<4w$ follow from $M\ge4w$.

*The last sentence is wrong as it stands.* "One fixed partition does as well as the average" holds only for one known sign and one known law. The order of the quantifiers matters: fix the partition first, and a balanced sign that is constant on each block gives $G=0$. I built one at $M=120$, $w=5$: $G=0.000$ with the fixed partition, 0.744 with fresh ones. For random signs and a fixed partition, single offsets lost up to $10f$. **Replace by:** "The partition must be drawn afresh, independently of the offsets. Alice can draw it and announce it. If the sign and the law of the offsets are both known beforehand, some fixed partition does as well."

*A gain the note misses.* With a fresh partition nobody uses $z$. So "$z$ is known" can be dropped for Statements 2 and 4. DATED and Statement 5 do need it.

*Another gain.* Every slot's error is at most $2/J<6f/(1-4f)$, so this is a **worst-slot** bound, not only an average. DATED listed that as open. It is answered for a nearly certain test, not for a certain one.

**Statement 5.** Right, seam included.
* Slot $l$ sees pattern place $l-g$. So a slot $d$ places into its run changes sign once $g>d$, and not again, since $W-1$ is less than a run. All of $Z_d$ changes together. On a circle there are as many plus runs as minus runs.
* Two slots of $Z_d$ are one whole run apart. A late plus and a late minus are at least $V+1\ge w$ apart, both ways round. Same colours in one list are at least $\lfloor P/t\rfloor\ge w$ places apart, both ways round, because the stretches close up into a ring.
* Both lists have the same length, so the same stretches. $P<w(t+1)$ gives at most $2w+1$ colours.
* **The condition "at least $w$ slots of each sign" isn't needed.** If $P<w$, pair the $j$-th late plus with the $j$-th late minus. That gives fewer than $w$ balanced blocks of two, far enough apart. The bound is unchanged. (Mine, checked on 80 signs, not refereed.)
* Tested: every slow sign, up to rotation, at $M=12$ to 24 for windows up to 5 slots (the shortest runs only at the smaller $M$), and 300 random ones. No failure at any offset. $\delta$ was at most 0.76 of the bound.
* **The price has a term in $W/M$.** It is of order $f$ only if $W$ is of order $w$, which holds for independent windows. If the common offset is far less certain than $h-g$, exact certainty costs about $2W/M$. The bound is empty at $V+2w+1\ge M/4$. Say so in the Answer.

*A fast sign can be certain too.* The alternating sign has runs of **one** slot. At $M=60$, $w=5$, blocks modulo 5 balance at all 60 offsets, with $\delta=0.153$. The note itself lists this case. So run length against clock error doesn't mark the line. **Replace the end of that bullet by:** "Slow patterns are always certain in this protocol. Some fast ones are too, such as alternating signs with suitable $M$. For a typical fast pattern exact blocks run out." **In the second paragraph,** "unless the pattern is slow" becomes "unless the pattern is slow or suitably regular".

**Exact blocks.** The proof is right. Its bound drops below 1 only for $M$ above about 1,100, 5,200 and 39,000 at $f=0.1$, 0.05 and 0.02. The quoted 16-slot sign has no block, by my own full search. In the table's last column I get 6, 8, 9, 10 and 12 for the first $w$ with an expected number below 1. The note's figures are the last $w$ *above* it. From $M=256$ to 16384 the ratio falls from $1.31$ to $1.25\sqrt M$. "It can't be much more" is proved only up to a factor of about $\sqrt{\log_2M}$.

**Statement 3.** Right. The bell formula is a true upper limit. My values for the three slower patterns agree with the table to its rounding.

**Statement 4.** Right line by line: block weight, Cauchy–Schwarz with left-over slots included, $\frac79\theta$, $20\theta+4\kappa^2+64\theta^2$. In my tests the loss was at most 0.18 of the bound and the error 0.34. The bound $12wQ$ is per slot and falls with $Q$, so the tails are hit *least*: largest error 0.02 beyond $2\sigma$, 0.12 to 0.19 near the peak. **Replace the Limits line by:** "The record errors hold slot by slot. Left-over slots give no information, and slots near the peak are hit hardest."

## 5. Who knows what

| Party | Uses | Allowed? |
|---|---|---|
| S | Its own register | Yes. It needs evenly spaced slots, not their origin |
| Alice | $q$, her own $l$, a public partition of *her* slots | Yes. No offset and no $z$ |
| Bob | The window $r_0,w$ of $h-g$, $B$, both Fourier labels | Yes. He never needs $g$, $h$ or $s$ |
| Statement 4 | Also the guess $g_0$ and the packet's shape | Yes, if the law of $g$ is known |
| Statement 5 | Also $z$, and the window of $g$ *from the event* | Yes, but that is a clock against the event. Add it to Limits |

My simulation gives each party only these. With $s=g$, $s=7g+3h$, and $h-g$ fixed by $s$, on $M^3$ dimensions at $M=34$, 40 and 46, $G$ matched the formulas to $10^{-13}$. The error formula matched at one set of offsets.

## 6. What the audit covers

* Alice's row is **rebuilt** from Bob's announced slot. Bob's is a handled original. S's is lost. With $s-g$ unknown it can't be rebuilt either, whereas in DATED S knows its slot and could copy Bob's.
* If the rows name different slots, Bob finds nothing that fits about three times in four. If he says so before Alice measures, nothing is harmed. In the rest Alice's row can come back wrong: 0.07 to 0.16 of all such runs in my tests. That is milder than in DATED, but only if "Bob reports a misfit, and Alice stops" is added to step 3.
* Averaging over slots hides nothing here. Averaging over *offsets* does, if the partition is fixed.

## 7. The lock

The lock with only one secret offset is proved in MEDIUM for an offset that is **uniform round the circle and independent of everything the others hold**. "Can't be tied" is looser. **Replace by:** "If one keeper's offset is uniform round the circle, fresh on every run and independent of the other two offsets, the full lock stands, even with a perfect S." A partly known or correlated offset gives the box, not the full lock.

## 8. Credit

I opened the passages in [quant-ph/9708016](https://arxiv.org/abs/quant-ph/9708016) and [1909.08979](https://arxiv.org/abs/1909.08979).

* **Detection is KNOWN**, as the note says. Balanced means "amplitude to return to flat is zero", for any balanced sign, so a shifted one is included.
* **Statement 1 follows from the second paper in one line.** The credit is too narrow. Section III.B has the check where only phases are read. Section IV.B, Eq. (36), has all but one party read Fourier-type bases and the last party test for a *shaped* packet. That is the skeleton of our synchronised test, and of the shaped test in Statement 4. Neither passage mentions offsets or a price on labels.

**Label Statement 1:** "PROVED, a direct corollary of KNOWN tests (Li, Han and Zhu, sections III.B and IV.B): a reading in the eigenbasis of the shift turns an offset into an overall phase." Don't list it as a find. What could be new is Statements 2, 4 and 5: the price.

## Not checked

The PPT tables, the integer-programme searches, the "searched partition" figures at $M=96$ and the $M=12$ simulation. I made no literature search of my own.
