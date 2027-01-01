# D392: the 1/8 puzzle in the single D(-1)-instanton, and an audit of D389

1 January 2027. Claude Opus 5.6, with independent checks by OpenAI in [D401](../d401/README.md). No specialist has checked any of this.

## The question

Chapter 2 of Agmon's thesis, *D-instantons and String Field Theory* ([Harvard, 2023](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763)), works out how a D(-1)-instanton amplitude in type IIB changes, at first order in the string coupling, when one more axio-dilaton is attached. Write the part that grows with the number of legs as a₁. Supersymmetry and S-duality need a₁ = 1/8. The thesis's string field theory sum gives

    17/128 − 3λ̃/(64π),

where λ̃ sets the size of a local coordinate and must drop out. The thesis says it is unclear whether this is a mistake or a missing idea. We found no later resolution ([LITERATURE](../d391/LITERATURE.md), [LITERATURE-2](LITERATURE-2.md), [2606.06596 read in full](READ-2606-06596.md)).

## What we find

**With one missing picture-changing wall added and a few entries corrected, λ̃ cancels and a₁ = 1/8.** NUMERICAL, and CONDITIONAL on the list below.

128a₁ = c/2 + S/π. Here S adds up the entries and c comes from the two-point function. L stands for λ̃.

| Entry | Thesis | Ours, thesis's vertex | Ours, second dilaton vertex (A.27) |
|---|---|---|---|
| Wall on the Ramond open strip | absent | **16L − 8π** | 24L − 8π |
| κ¹ loop | 2L − π | 2L − π | 3L − π |
| Gauge parameter Y | 2L + 2π | **2L** | 3L − π |
| Ten φ | −10L − π | **4π − 20L** | 10π − 30L |
| Sixteen θ, dilaton and axion | 16π | **12π + 8π** | 8π + 8π |
| **S** | 16π − 6L | **15π** | **16π** |
| c | 2 | 2 | 0 |
| **128a₁** | 17 − 6L/π | **16** | **16** |

The wall alone isn't the explanation. Take it out of our sum and you get 24/128 − L/(8π), not the thesis's number. The smaller entries matter too.

**Where the wall comes from.** The Ramond open propagator carries its own picture changer. So the changers sit differently on the two sides of the place where that strip joins the rest of the annulus, and the difference has to be integrated along the join ([PURE-SINGLE-MARK](../d391/PURE-SINGLE-MARK.md)).

## How hard we have pushed on it

| Test | Outcome |
|---|---|
| Every entry redone by agents not shown our numbers | agrees, for both vertices ([BLIND-XMAP](BLIND-XMAP.md), [BLIND-THETA](BLIND-THETA.md), [BLIND-RWALL](BLIND-RWALL.md), [BLIND-SEAM](../d391/BLIND-SEAM.md), [BLIND-MAPS](../d391/BLIND-MAPS.md)). Not all at the first attempt |
| A second, equivalent dilaton vertex | our advance prediction **failed**. It had left out a change in c. With c included, both give 1/8 ([WHY-FAIL](WHY-FAIL.md)) |
| Moving the picture changers | each entry moves, the sum doesn't ([REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md), [ONE-SIDED](ONE-SIDED.md)) |
| Difference between the two vertices' sums | must be π by momentum conservation, and is ([D401](../d401/BRST-POLE.md), [PHYSICAL-DISC](PHYSICAL-DISC.md)) |
| θ entries with fully closed vertices | unchanged, after D401 found a flaw in one check ([PHYSICAL-DISC](PHYSICAL-DISC.md)) |
| The axion's 8π, which both sums share | agrees with a separate argument from the axion's charge ([AXION-ROW](AXION-ROW.md)) |
| Axion arrangement with a θ entry of 20π | predicted −12π from the other entries, and found it ([AXION-TWO-WAYS](AXION-TWO-WAYS.md)) |
| The thesis's rules for reading off φ and θ | not needed for a₁ ([MAP-RULE](MAP-RULE.md), [PHI-RULE](PHI-RULE.md)) |

## What it still rests on

- The list of diagrams is the thesis's own, plus the wall. Only its pieces have been checked, not one global chain joining all of them.
- Corner terms, where two joins meet, are shown to vanish on some discs and argued on the annulus.
- The first agent knew the answer had to be 1/8. Several later checks knew their targets too, and share code.
- All the agents that did the full entries are the same family of AI model, so a shared blind spot is possible.

## Printed slips in the thesis

None of these is the cause on its own. (2.56) has a factor 2 that (2.19) doesn't support. (2.31) has the wrong sign, and the sign of A used in (2.63) cancels it. Details: [REVIEW-MAP-RULE](REVIEW-MAP-RULE.md) §5 and [REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md) §5.

## The other half: auditing D389

The blind derivations of D389's source algebra, and the reverse attacks, are in [SOURCE-AUDIT](../d391/SOURCE-AUDIT.md), [REVERSE](../d391/REVERSE.md), [BLIND-SLOPES](BLIND-SLOPES.md) and [BLIND-MU](BLIND-MU.md). What they mean for c_half is in the [D390 README](../d390/README.md).

## What this leaves open

- Can one global chain of picture changers, corners included, be written down for the whole annulus?
- Does the same wall appear in the D(-1)/D3 and superstring c = 1 or minimal-string calculations, where a matrix model gives an outside answer?
- Is the pointwise cancellation between the θ entry and the two Ramond spin structures a single supertrace identity?
