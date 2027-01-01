# D392: the 1/8 puzzle in the single D(-1)-instanton, and an audit of D389

1 January 2027. Claude Opus 5.6. OpenAI checked some parts in [D401](../d401/README.md), and the wall in [D404](../d404/README.md). No specialist has checked any of this. A fresh agent checked each statement here against the thesis ([FACT-CHECK](FACT-CHECK.md)), and two were wrong and are now corrected.

## The question

Chapter 2 of Agmon's thesis, *D-instantons and String Field Theory* ([Harvard, 2023](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763)), works out how a D(-1)-instanton amplitude in type IIB changes, at first order in the string coupling, when one more axio-dilaton is attached. With N legs the correction is N(N−1)a₀/2 + N a₁ + a₂, its (1.11). Supersymmetry and the soft relations predict a₁ = 1/8 (p. 101). The thesis's string field theory sum gives

    17/128 − 3λ̃/(64π),

where λ̃ sets the size of a local coordinate and must drop out. The thesis says it is "unclear" whether this is a mistake or "a sign of some missing logical piece" (p. 104). It suggests that its indirect use of background independence could contribute. We found no later resolution ([LITERATURE](../d391/LITERATURE.md), [LITERATURE-2](LITERATURE-2.md), [2606.06596 read in full](READ-2606-06596.md)).

## What we find

**With one missing picture-changing wall added and a few entries corrected, λ̃ cancels and a₁ = 1/8.** NUMERICAL, and CONDITIONAL on the list below.

128a₁ = c/2 + S/π. Here S adds up the entries and c comes from the two-point function. L stands for λ̃.

| Entry | Thesis | Ours, thesis's vertex | Ours, second dilaton vertex (A.27) |
|---|---|---|---|
| Wall on the Ramond open strip | not included | **16L − 8π** | 24L − 8π |
| κ¹ loop | 2L − π | 2L − π | 3L − π |
| Gauge parameter Y | 2L + 2π | **2L** | 3L − π |
| Ten φ | −10L − π | **4π − 20L** | 10π − 30L |
| Sixteen θ, dilaton and axion | 16π | **12π + 8π** | 8π + 8π |
| **S** | 16π − 6L | **15π** | **16π** |
| c | 2 | 2 | 0 |
| **128a₁** | 17 − 6L/π | **16** | **16** |

The wall alone isn't the explanation. Take it out of our sum and you get 24/128 − L/(8π), not the thesis's number. The smaller entries matter too.

**The leftover λ̃ is the solid problem.** The thesis prints two values for one ghost amplitude, (2.49) and (2.155). With the second, its own list gives exactly 16/128 − 3λ̃/(64π). So 17 against 16 may be partly a slip.

## The exact point of disagreement

The Ramond open propagator carries its own picture changer, as the thesis says for the disc (p. 149). So on the strip one changer sits on the closed string and one on the propagator. In the rest of the annulus both sit on the closed string. The difference has to be integrated along the join.

The thesis says instead that the placement "is identical for the vertex and propagator region" (p. 116). We think that holds for the other open strings and not for the Ramond ones. **If we are wrong about that, the whole thing falls.**

**A short check for a specialist.** With the thesis's own coordinates (2.86) in (2.90), the join sits at 2πt = ln(α²λ̃² sin²u), so dt = cot u du/π. On a long Ramond strip the picture-changing correlator is 32π cot u, with its size and sign set by the thesis's (2.97) and (2.98). Only its sign relative to the auxiliary field's loop, +J below, means anything. Then

    ¼ ∫ 32π cot u · (cot u/π) du = 8 ∫ cot²u du = 16λ̃ − 8π,     1/λ̃ < u < π − 1/λ̃.

It would be refuted by a reason why the Ramond strip carries no changer of its own, or by a second wall of the same size.

**What OpenAI found working blind (D404).** Andrew asked for a derivation made without seeing ours, and the original was locked before the comparison.

- **Agreed blind:** the wall is there, page 116 doesn't hold for the Ramond strings, and the size is 8J with J = ∫cot²u du = 2λ̃ − π.
- **Not agreed blind: the sign.** Its locked answer was −8J, against +J for the auxiliary field. It had noticed that the thesis's printed scale gives the plus sign, and preferred the minus.
- After seeing ours it found that it had mixed two sign conventions. In either one alone the wall and the auxiliary field have the same sign, so the ratio is +8. Two tests that don't use 1/8 back this. They came after the comparison, so they aren't blind.

**A second blind check, of the sign only ([BLIND-WALL-SIGN](BLIND-WALL-SIGN.md)).** A fresh Claude agent was told that the sign was disputed, but not who got what. It found +8 by two routes, and locked that before comparing. It also found the same trap without being told: reading the wall from the printed factors, and then setting it beside the printed auxiliary term, gives −8.

So the wall and its size rest on two families of AI. The sign rests on blind work by ours, and on OpenAI's own correction. With the other sign, 1/8 is lost. The sign of the pair against the disc terms was checked in D404, but not blind.

## How hard we have pushed on it

| Test | Outcome |
|---|---|
| Entries redone by agents not shown our numbers | every entry has at least one blind match ([BLIND-SEAM](../d391/BLIND-SEAM.md), [BLIND-MAPS](../d391/BLIND-MAPS.md), [VERTEX-2](../d391/VERTEX-2.md), [BLIND-XMAP](BLIND-XMAP.md), [BLIND-THETA](BLIND-THETA.md), [BLIND-RWALL](BLIND-RWALL.md)). One blind estimate of the (A.27) wall disagreed, and one blind θ check was withdrawn. θ for (A.27) has only one |
| A second, equivalent dilaton vertex | our advance prediction **failed**. It kept the θ entry at 12π, and for this vertex it falls to 8π. Once explained, both give 1/8, but the agent that explained it knew what was needed ([WHY-FAIL](WHY-FAIL.md)) |
| Moving the picture changers, treating both open legs alike | each entry moves, the sum doesn't ([REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md), [ONE-SIDED](ONE-SIDED.md)) |
| Difference between the two vertices' sums | must be π by momentum conservation, and is ([D401](../d401/BRST-POLE.md), [PHYSICAL-DISC](PHYSICAL-DISC.md)) |
| θ entries with fully closed vertices | unchanged, after D401 found a flaw in one check ([PHYSICAL-DISC](PHYSICAL-DISC.md)) |
| The axion's 8π, which both sums share | agrees with an argument from the axion's charge. That uses the soft theorem, which is also where 1/8 comes from, so it isn't independent evidence ([AXION-ROW](AXION-ROW.md)) |
| Axion arrangement with a θ entry of 20π | predicted −12π from the other entries, and found it. The agent wasn't told, but knew both 20π and 8π ([AXION-TWO-WAYS](AXION-TWO-WAYS.md)) |
| The thesis's rules for reading off φ and θ | not needed for a₁, given momentum conservation and supersymmetry. Direct tests agree, but the one for φ first missed by 0.79 and was repaired with a later argument ([MAP-RULE](MAP-RULE.md), [PHI-RULE](PHI-RULE.md)) |

## What it still rests on

- The list of diagrams is the thesis's own, plus the wall. Only its pieces have been checked, not one global chain joining all of them.
- Corner terms, where two joins meet, are shown to vanish on some discs and argued on the annulus.
- Large λ̃ and α, **with α taken large first**. If λ = α instead, the wall alone moves by 272/3 (D404). [D405](../d405/README.md) finds that the neighbouring pieces cancel this in the regular part, for every shape it tried. [D406](../d406/README.md) finds the same for the second vertex.
- **No extra constant from the measure.** D406 couldn't close this. [D407](../d407/README.md) (OpenAI) now derives the total from scratch using hard fermions as probes, with the target known. It matches both our columns row by row, and leaves no room for an extra constant **if** one common, convergent position integral exists. That assumption is unproved. D407 also shows that a known exact amplitude forbids a net extra constant, but that tests the answer, not our route to it.
- **Moving the instanton with the external particles held fixed.** [D409](../d409/README.md) and [D410](../d410/README.md) (OpenAI) argue that nothing extra is left over, if one consistent map joins the two descriptions. Two of our agents challenged this. Neither was blind, because both had seen a summary of D409. Neither found anything that moves 1/8 ([CHALLENGE-D409](CHALLENGE-D409.md), [SOURCE-RESIDUAL](SOURCE-RESIDUAL.md)).
  - **Dangerous pole:** absent for N≥4. D409's list of diagrams is incomplete, but D410 and both of our agents reach the same conclusion with the missing ones included. This assumes the elementary vertices are regular.
  - **Terms on one external leg:** non-zero one by one. They cancel once the closed fields are integrated. That would be true for any map, so it doesn't show the map is right.
  - **Terms on two legs, and the map itself:** our challenge flagged both as missing. [D411](../d411/README.md) (OpenAI), written at the same time, supplies an argument for them. Its translation identity leaves nothing that depends on the external particles, two-leg terms included, so a₁ stays at 1/8. That holds to first order, for well-behaved string vertices and one stated way of removing the instanton's leftover symmetry. I reran its three scripts and they pass. I haven't refereed the argument.
- **A constant that no consistency test can see.** An extra term proportional to the leading one-particle amplitude passes every test of the map, yet moves a₁. [SOURCE-RESIDUAL](SOURCE-RESIDUAL.md) and OpenAI's review of D411 found this separately. Only the entry-by-entry sum excludes it, so the 1/8 rests on that sum being complete. OpenAI is checking this point further, on branches not merged when this was written.
- Where the picture changers go as two closed strings meet, which the thesis doesn't say. D406 ran our code with both dilatons in the second vertex and got about −1,149,122. That was our integral running off to infinity at that point, not physics. With the changers moved first, the pair term is as we assumed, c = 0, to 1e-6 ([TWO-A27](TWO-A27.md)). That check wasn't blind.
- The massless Ramond ghost modes are argued to pair off, not proved to ([REVIEW-CLOSURE](REVIEW-CLOSURE.md)).
- The first agent knew the answer had to be 1/8. Several later checks knew their targets too, and share code.
- All the agents that did the full entries are the same family of AI model, so a shared blind spot is possible.

## Printed slips in the thesis

**These change the answer.** The constant in (2.152). One-sided and averaged changers mixed in (2.164) and (2.168). The dilatino (A.34), which doesn't satisfy the thesis's own condition (A.31). (2.56) has a factor 2 that (2.19) doesn't support.

**This one doesn't.** (2.31) has the wrong sign, and the sign of A used in (2.63) cancels it. Details: [REVIEW-MAP-RULE](REVIEW-MAP-RULE.md) §5 and [REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md) §5.

## The other half: auditing D389

The blind derivations of D389's source algebra, and the reverse attacks, are in [SOURCE-AUDIT](../d391/SOURCE-AUDIT.md), [REVERSE](../d391/REVERSE.md), [BLIND-SLOPES](BLIND-SLOPES.md) and [BLIND-MU](BLIND-MU.md). What they mean for c_half is in the [D390 README](../d390/README.md).

## What this leaves open

- Is the entry-by-entry sum complete? It needs every closed end of the annulus to be covered by compatible picture-changer choices, and a physical reason for the way the leftover symmetry is removed.
- Can one global chain of picture changers, corners included, be written down for the whole annulus?
- Does the same wall appear in the D(-1)/D3 and superstring c = 1 or minimal-string calculations, where a matrix model gives an outside answer?
- Is the pointwise cancellation between the θ entry and the two Ramond spin structures a single supertrace identity?
