# Independent test and referee report on dated records (P61)

29 December 2026 · Claude, a separate agent with no part in [DATED](DATED.md) or [REVIEW5](REVIEW5.md) · program [`holdout3.py`](holdout3.py), seed 20261229, one process, about six minutes for everything. It imports nothing from this folder and I did not open `review5.py`. I had read the statement and its proof first, so the program is separate but I was not blind to the expected answer. No specialist has checked this, and I made no literature search.

**Verdict. All four frozen items pass. The statement stands with a fix:** the proof is right, but "goes to zero in step with the dating error" says too much, and four conditions are missing from the setting.

## 1. Test of [FREEZE3](FREEZE3.md)

The program builds each step as Kraus operators, checks that every node of the message tree sums to the identity, and then acts on states kept as lists of (S slot, Alice's label, Bob's label). At $M=8$, $w=1$ the full list of product operators was also summed on all 512 dimensions: identity to $10^{-16}$.

| Item | Frozen | Found | Verdict |
|---|---|---|---|
| 1. $M=48$, $w=3$ | $G=1$, error at most 0.1953 | $1-G<10^{-14}$. Error **0.1411** on each row, 6 blocks. With the fewest blocks (4): 0.0952 | **Pass** |
| 2. $M=48$, $w=6$ | $G=1$, error at most 0.3417 | $1-G<10^{-14}$. Error **0.2905** on each row, 13 blocks. With 8 blocks: 0.1857 | **Pass** |
| 3. $w=2$, $M=32,64,128$ | ratios at least 1.7 | hardest sign tried: 0.1068, 0.0542, 0.0273, ratios **1.97, 1.99**. Sign from the seed: 2.94, 1.99 | **Pass**, but see below |
| 4. Windows twice as wide | some loss for some sign | $G$ between **0.15 and 0.30** for all 12 cases | **Pass** |
| Adversarial signs | none needing more than 8 blocks | none. The proof's recipe used at most 7 | **Pass** |

Completeness held to $5\times10^{-15}$ everywhere. The errors are identical for every pair of offsets inside the windows, so the joint law doesn't matter.

**Worst slot.** Item 1: 0.1411 (all blocks have 8 slots). Item 2: **0.5** on 4 of the 48 slots with the proof's partition, 0.1857 with the 8-block one.

**Item 3 is ambiguous.** The freeze doesn't name the sign. The ratio exceeds 1.97 when the same kind of sign, or the hardest or easiest sign tried, is compared. If a different random sign is drawn at each $M$, one can need 2 blocks and the next 3, and the ratio can be 1.33. That comes from comparing different signs, not from the scaling.

**Item 4 is a weaker control than it looks.** It shows that *wrongly believed* windows break this protocol: labels fall outside the expected range, or the keepers disagree. It doesn't show that wide windows make the test expensive. Keepers who know that their windows have six slots reach $G=1$ at 0.1857, which is under item 1's promise. Only the lower bound in part 3 says that dating is needed.

**Rivals.** A allows at most $4\delta(1-\delta)=0.48$ at the error found in item 1. $G=1$, so it is excluded. B is excluded for this protocol.

### Partitions

| Case | Signs | Blocks used by the proof's recipe | Limit |
|---|---|---|---|
| $M=16$, $w=1$ and $2$ | all, every balanced cut position | 3 and 6 | 4 and 6 |
| $M=24$, $w=1$ and $3$ | all, up to rotation, one cut position each | 3 and 8 | 4 and 8 |
| $M=48$, $w=3$ | 1,540: runs, alternating, two halves, near-periodic, mixed, random | 7 | 8 |
| $M=48$, $w=6$ | the same families | 14 | 14 |

At $M=48$, $w=3$ the repairs in steps 4 and 5 are never needed, because $24/4$ is a whole number. The runs at $M=16$, $M=24$ and $w=6$ do use them: all three kinds of repair, thousands of times. A separate integer-programming search, plus hill climbing from about 1,000 signs, never found a sign at $w=3$ that needs more than **4** blocks. So $2w+2$ looks about twice too large (NUMERICAL). Whether $w+1$ or so is always enough is OPEN.

## 2. The proof, redone

**Reading the shift.** *Right.* Two slots of $B$ are at least $w$ apart both ways round, so the ranges are disjoint and Alice's label fixes $(i,g)$. Projecting on "shift $=g$" keeps every $i\in B$ with the same amplitude. The outcome has the same chance for each $i$, so it says nothing about the slot. Each keeper needs only its *own* window. Only the length $w$ has to be public.

**The one-keeper test.** *Right.* Bob applies $K_\pm=R/\sqrt2+|\chi_\pm\rangle\langle\chi_\pm|$ and then reads $k$. Here $\chi_\pm$ are the plain and signed packets on the block and $R$ projects on everything else. $K_+^2+K_-^2=1$ and the test is perfect. The error is $1-(1-\frac{2-\sqrt2}n)^2$ for every slot of a block with $n$ slots. At $n=2$, $R=0$ and this is exactly ½. Unequal blocks change nothing, since the block is announced first.

**Averaging.** *Right.* The mean is $\frac{2(2-\sqrt2)}M\#\text{blocks}-\frac{(2-\sqrt2)^2}M\sum_B\frac1{|B|}$, below the stated bound.

**Partition lemma.** *Right.* Three steps are too brief.

1. *Cuts.* Part-way through a sweep, the last arc has $L+1$ slots and the arc behind the moving cut has $L-1$. The long one is in $E$. A half that sums to zero has an even number of slots, so the short one is in $E$ too. All arcs of $O$ then have $L$ slots. Arcs in one half are separated by at least $L-1$ slots, so their slots are at least $L$ apart.
2. *Even colouring.* Draw a graph with arcs on one side, the two signs on the other and slots as edges. The claim is that a bipartite graph has an edge colouring that is as even as possible at every vertex. Taking one colour at a time, the fraction $1/K$ of every edge meets whole-number limits at every vertex, so a whole-number choice exists, and what is left still meets the condition for $K-1$ colours. **Say "one colour at a time" before the flow argument.** All colours at once is not obviously a flow problem.
3. *Equal arcs.* Right: $m$ of each sign per colour.
4. *Repairs.* $a$ and $b$ have the same size, so they have equally many lone arcs. That is why $b$ or $a$ always has one to use. Let $n_{+-}$ count shared arcs with a plus in $a$ and a minus in $b$, and $v$ the arcs with only $b$. Counting pluses gives $n_{+-}=n_{-+}+v+1\ge1$. The swap and the move use different arcs. Each repair touches only its own two colours, so pairs can be done in turn.
5. *The extra block.* $2q+1$ is odd and the half has $2m$ arcs, so $a$ misses some arc. If $b$ misses the same ones, that arc must be the short one, and only two colours miss it. So there is at most one such pair. $m\ge2$ gives $q\ge1$, so $a$ has at least two pluses and $b$ at least two minuses, and different arcs can be chosen.

The count is $L+(L+1)+1=2w+2$. I found no gap.

**Messages only.** *Holds.* S announces its block, S and Alice announce Fourier outcomes, Bob announces the guess and $k$. Every operator is a product and no shared entanglement is used. Shared random numbers aren't needed either.

## 3. What has to be added or changed

**Conditions missing from the setting.**

* The packet is *flat*, with known phases, and the keepers know the *pattern* of the sign. The question is only whether it acted.
* The holder of S must cooperate, and must know S's slot *exactly* in the frame where the sign is defined. If S's own clock is uncertain, the blocks aren't balanced and the proof doesn't apply.
* The windows are certain. If an offset falls outside its window with chance $p$, and offsets are independent of the influence, the simple guarantee is only $G\ge1-2p$ and an error at most $p$ larger.
* On the runs that test the records, S, Alice and Bob name the *same* slot. Rows that name different slots are not covered. Alice's row is then rebuilt from the wrong one: 0.49 error on average at $w=3$ when only Bob's slot differs. This is a much weaker audit than one over all pairs of labels.

S's own slot label is destroyed by its Fourier step. DATED should say so.

**"A few slots can reach ½".** Fair for long packets. At $M=8w$ the proof's partition can put up to 8 slots in blocks of two. That is half the packet at $M=16$, $w=2$.

**The floor.** I redid the proof for a perfect test. With certainty, one setting gives each branch zero amplitude, so the cross terms must cancel the correctly named part. That gives $\delta\ge\frac{1-2(L-1)/w}{\lceil M/L\rceil+2}$ for any $L$, on the mean of the two rows' errors. Over all $M\ge8w$ that I computed, the best $L$ gives at least $0.119f$. It needs *independent flat* windows, fresh on each run.

**"In step with".** Supported only as "in proportion, up to a constant". The ceiling is up to 20 times the floor. For other laws inside the windows there is no floor of this kind. At fixed $M$ the price can't go to zero either: $f$ is at least $1/M$, and no test at all costs less than about $1.17/M$. **Replace the sentence by:**

> "For independent flat windows, the least price of a certain test by messages lies between about $0.12f$ and $2.34(f+1/M)$. So it shrinks in proportion to the dating error, to within a factor of about 20, until it reaches the limit of about $1.17/M$ set by the number of slots."

**"The better they can date the event, the less it costs to find the influence."** Fair as a statement about the *guaranteed* cost. A protocol for a wide window also works for any narrower one inside it, so the worst-case price can't rise as dating improves. It isn't a law for every single case, and "they" must include whoever holds the signal. **Replace by:**

> "The more tightly both keepers can date an event, the lower the guaranteed cost, in misread records, of finding out by messages whether a known kind of influence acted on it. The holder of the signal has to help."

## 4. Status

| Claim | Label |
|---|---|
| $G=1$ with $\delta\le\frac{2(2-\sqrt2)(2w+2)}M$, every balanced sign, $4w\mid M$, $M\ge8w$, conditions above | **PROVED**, redone by one referee, simulated |
| Partition into at most $2w+2$ blocks | **PROVED**, redone, exhaustive at $M=16$ and 24 |
| Floor of about $0.12f$ for independent flat windows | **PROVED**, redone for $G=1$ |
| The price is proportional to $f$ for every law of the offsets | **FALSE** as a general claim. A single known pair of offsets sits inside any window |
| Fewer blocks (about $w+1$) are always enough | **OPEN**, suggested by the search at $w=3$ |

**Left open.** (1) The true constant between 0.12 and 2.34. (2) What happens when the signal's own clock is uncertain too: is there still a protocol, or does that uncertainty lock the test? (3) A version whose worst slot, not only the average, costs of order $f$.
