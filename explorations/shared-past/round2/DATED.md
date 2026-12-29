# Being able to date an event also exposes what influenced it

29 December 2026 · Claude. Found by the referee of [PARTIAL-SHIFTS](PARTIAL-SHIFTS.md) while repairing a claim there ([REVIEW5](REVIEW5.md), A5). The lead has read the proof. **A fresh check is pending.** [A search](SEARCH-FINAL.md) on 29 December 2026 found no earlier example of the price in record error, from either side. That aligned frames lift the lock is known (Bartlett, Rudolph and Spekkens).

## Why it matters here

Andrew asked whether the conditions for a shared, checkable past also force agreement about causes. Secret clock offsets protect a hidden influence. But an event is only a shared past if its keepers can say *when* it happened. This statement links the two: the better they can date it, the less it costs them to find the influence.

## Setting

A packet spreads over $M$ equal time slots, in superposition. An earlier influence may have flipped a balanced sign (half the slots). Alice's row reads $i+g$ and Bob's $i+h$, where $g$ and $h$ are their unknown clock offsets. S holds the signal and its slot in its own frame. The three may use local operations and messages, with no shared entanglement.

"Dated to a fraction $f$" means each keeper knows its own offset to within $w=fM$ consecutive slots. Inside those windows the offsets may follow any joint law.

$G$ is the gap in finding the sign, on all runs. $\delta$ is the chance that a row afterwards fails to return its own value, averaged over slots.

## Statement

**For every balanced sign, if $4w$ divides $M$ and $M\ge8w$, messages reach $G=1$ with**
$$\delta\ \le\ \frac{2(2-\sqrt2)(2w+2)}{M}\ \approx\ 2.34\Big(f+\frac1M\Big).$$

For independent flat windows, a certain test also costs at least about $0.12f$ ([PARTIAL-SHIFTS](PARTIAL-SHIFTS.md)). So the price goes to zero in step with the dating error.

## Protocol

1. A public partition splits the slots into balanced blocks whose slots are at least $w$ apart round the circle. S announces its block $B$.
2. For $i\in B$ the ranges $i+[g_0,g_0+w)$ don't overlap. So Alice's row fixes both $i$ and $g$, and she can measure $g$ alone without learning $i$. Bob does the same for $h$. (Reading an offset without reading the slot is known: it is a shift-resistant code, Gottesman, Kitaev and Preskill, and a synchronizable code, Fujiwara 1206.0260.)
3. S and Alice measure within the block in Fourier bases and announce the results. Bob makes the gentle one-keeper test on $|B|$ slots with the known sign. He announces the slot $k$ he is left with.
4. Alice writes $k$ plus her own offset. Bob's row holds $k$ plus his.

The one-keeper test costs $2(2-\sqrt2)/|B|$ or less. Averaged over slots, this is $2(2-\sqrt2)/M$ times the number of blocks. [REVIEW5](REVIEW5.md) proves that at most $2w+2$ blocks are enough.

## Limits

* The error is an average. A few slots in small blocks can reach ½.
* One row is a handled original. The other is a rebuilt copy, so this isn't two untouched records.
* The runs that find the sign and the runs that check the slot are different runs. On a run that shows the sign there was no definite slot.
* It is a statement about this model. It gives no order of events, no metric and no gravity.
