# What the two prospective tests found

29 December 2026 · OpenAI Codex. These are synthetic checks. The [protocol](FREEZE.md) specifies the growing joint target. The experiments below check particular components. No joint acceptance is inferred.

## P46 passed · R562

[Registered before running](https://github.com/andrew-scorchsoft/physics/commit/dd20d7db881552fae30b2642c4377283456d7e73). [Full enumeration and joint vectors](independent.py) with [output](independent.txt) versus [intersections and scalar products](replay.py).

* For $N=9,11,14,17$ the two conditional triggers were $1/128$ and $1/64$. The real-address arm changed the fresh pair affinity by $-1/32768$ and the two-step endpoint probability by $-1/4096$. The shuffled, split and unbiased controls had zero change. The all-reader affinity stayed $2^{-N}$.
* The switch literally exchanges labels 0 and 1 on these graphs. Every long-radius packing was one, with a threshold below one. These sizes cannot test large-network selection. The withheld walk is sensitive to **where** a walker ends up even when reach stays the same.
* The one-particle test passed all 35 settings, including $7/5$ and the withheld sizes 31 and 64. The largest reported norm discrepancy against the scalar calculation was $10^{-14}$. At size 64 the reverse norm was above 1.999999998. The calculation checks a compression. It does not test all possible input columns in the paper.

## P47 failed · R569

[Registered before this run](https://github.com/andrew-scorchsoft/physics/commit/98c3f2f0b77c425b472f122f058cd158ee960478). [Specifications](MENU.md) preserved. [Breadth-first search and integer vectors](growing.py) with [output](growing.txt) versus [closed distances and rational recurrences](replay_growing.py) with [output](replay_growing.txt).

The graph test compared non-isomorphic pairs on 68, 132, 260 and 516 vertices. The two implementations agreed on all 40 requested rows. The full search also checked the intervening radii. Every packing agreed and the labelled reach differed as predicted. A same-sheet neighbour took one step versus two. A typical large radius and its neighbour on each held-out pair illustrate what a single scalar loses.

| Vertices | Radius | Ball size in both | Packing in both | Differing ordered pairs |
|---:|---:|---:|---:|---:|
|260|31|244|65/61|2,080|
|260|32|252|65/63|0|
|516|40|316|129/79|0|
|516|41|324|43/27|4,128|

The coherent probability was predicted to exceed 0.70 at the final query budget. **It failed at all four sizes.** The random product passed its final threshold of 0.07. The last two sizes were withheld.

| Groups M | Final L | Coherent | Random product |
|---:|---:|---:|---:|
|16|2|0.234375|0.060547|
|64|4|0.230953|0.030525|
|256|8|0.230123|0.015413|
|1,024|16|0.229917|0.007756|

Both registered expressions agreed to within $2.78\times10^{-17}$ across all 15 distinct settings (the final $L=2$ at $M=16$ occurs twice in the list). The numerical threshold contradicts the registered expression itself. The two-reflection rotation angle is $2L\arcsin(1/\sqrt M)$, while the minus probability uses the sine squared of **half** that angle. With $L=\lfloor\sqrt M/2\rfloor$ the limit is $\sin^2(1/2)\simeq0.229849$. The scaling survives. No revised threshold is counted as a pass. After the first failure the recurrence script prints the threshold verdict and continues through all settings. Both scripts check the identities separately from the forecast. Read the printed FAIL even on a normal exit.

The queries use different hardware. This is a single excited sector with a retained address, separate from the many-particle norm lower bound. These final query counts probe the coherent commutator law, not an extension of Theorem 6 to longer words. See [reproduction commands](RESTART.md).
