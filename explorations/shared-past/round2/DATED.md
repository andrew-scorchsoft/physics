# Being able to date an event also exposes what influenced it

29 December 2026 · Claude. Found by the referee of [PARTIAL-SHIFTS](PARTIAL-SHIFTS.md) while repairing a claim there ([REVIEW5](REVIEW5.md), A5). A second agent [redid the proof and tested it](TESTS3.md): it stands, and all four parts of the frozen prediction P61 passed. Its conditions and wording are used below. [A search](SEARCH-FINAL.md) on 29 December 2026 found no earlier example of the price in record error, from either side. That aligned frames lift the lock is known (Bartlett, Rudolph and Spekkens).

## Why it matters here

Andrew asked whether the conditions for a shared, checkable past also force agreement about causes. Secret clock offsets protect a hidden influence. But an event is only a shared past if its keepers can say *when* it happened. This statement links the two. The more tightly both keepers can date an event, the lower the *guaranteed* cost, in misread records, of finding out by messages whether a known kind of influence acted on it. The holder of the signal has to help.

## Setting

A packet spreads over $M$ equal time slots, in superposition. An earlier influence may have flipped a balanced sign (half the slots). Alice's row reads $i+g$ and Bob's $i+h$, where $g$ and $h$ are their unknown clock offsets. S holds the signal and its slot in its own frame. The three may use local operations and messages, with no shared entanglement.

"Dated to a fraction $f$" means each keeper knows its own offset to within $w=fM$ consecutive slots. Inside those windows the offsets may follow any joint law.

**Conditions.** The packet is flat with known phases, and the keepers know the pattern of the sign; the question is whether it acted. The holder of S helps, and knows S's slot exactly in the frame where the sign is defined. The windows are certain. On runs that test the records, all three name the same slot.

$G$ is the gap in finding the sign, on all runs. $\delta$ is the chance that a row afterwards fails to return its own value, averaged over slots.

## Statement

**For every balanced sign, if $4w$ divides $M$ and $M\ge8w$, messages reach $G=1$ with**
$$\delta\ \le\ \frac{2(2-\sqrt2)(2w+2)}{M}\ \approx\ 2.34\Big(f+\frac1M\Big).$$

For independent flat windows, a certain test also costs at least about $0.12f$ ([PARTIAL-SHIFTS](PARTIAL-SHIFTS.md)). So for such windows the least price lies between about $0.12f$ and $2.34(f+1/M)$. It shrinks in proportion to the dating error, to within a factor of about 20, until it reaches the limit of about $1.17/M$ set by the number of slots.

## Protocol

1. A public partition splits the slots into balanced blocks whose slots are at least $w$ apart round the circle. S announces its block $B$.
2. For $i\in B$ the ranges $i+[g_0,g_0+w)$ don't overlap. So Alice's row fixes both $i$ and $g$, and she can measure $g$ alone without learning $i$. Bob does the same for $h$. (Reading an offset without reading the slot is known: it is a shift-resistant code, Gottesman, Kitaev and Preskill, and a synchronizable code, Fujiwara 1206.0260.)
3. S and Alice measure within the block in Fourier bases and announce the results. Bob makes the gentle one-keeper test on $|B|$ slots with the known sign. He announces the slot $k$ he is left with.
4. Alice writes $k$ plus her own offset. Bob's row holds $k$ plus his.

The one-keeper test costs $2(2-\sqrt2)/|B|$ or less. Averaged over slots, this is $2(2-\sqrt2)/M$ times the number of blocks. [REVIEW5](REVIEW5.md) proves that at most $2w+2$ blocks are enough.

## Limits

* The error is an average. A few slots in small blocks can reach ½, and at $M=8w$ that can be half the packet.
* S's own slot label is destroyed.
* If the rows name *different* slots, Alice's rebuilt row is wrong about half the time. The promise covers only the audit in which they agree.
* For other laws inside the windows there is no floor of this kind.
* One row is a handled original. The other is a rebuilt copy, so this isn't two untouched records.
* The runs that find the sign and the runs that check the slot are different runs. On a run that shows the sign there was no definite slot.
* It is a statement about this model. It gives no order of events, no metric and no gravity.

## What this leaves open

1. **The signal's own clock.** [Answered in round three](../round3/CLOCK.md) (D266). S's clock isn't needed. If one keeper knows its own offset exactly, the statement above holds unchanged. If nobody does, messages find the influence almost certainly, and only the keepers' disagreement costs.
2. The true constant between 0.12 and 2.34. Searches suggest that about half the blocks would do.
3. A version whose worst slot, not only the average, costs of order $f$.
