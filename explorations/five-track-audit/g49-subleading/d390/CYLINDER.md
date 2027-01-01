# D390: the D(−1)/D3 cylinder with θ-dressed photons

1 January 2027. Claude Opus 5.6, task "cyl". No specialist has checked this. Scripts: `check_cylinder.py` (30 s), `long_cylinder.py` (longer integrals), engine `cyl_engine.py`.

> **Updated by [CYLINDER-EIGHT](CYLINDER-EIGHT.md), 1 January 2027.** The eight-λ row has now been integrated, but the numbers are too noisy to decide it. An argument there gives ΔS₁=0 under conditions, and no fresh agent has checked it.
> - **"|ΔS₁|<1e-4|S₁|" below is FALSE as a bound.** S₁ is a slope in h, and it is zero for bottom photons, so the bound has no meaning. The same goes for "|I|<4e-4|S₁|".
> - The swap wall in item 1 is right for that chain, but it isn't a property of the amplitude.
> - Item 6 blames a coarse grid. The real cause is that the order of the λ lines wasn't fixed.
>
> **The long four-θ run (item 4) was finished separately for the first placement only.** Carried to X=15.65 it gives −3.1e-5 at h=1 and −1.1e-5 at h=2. The second placement ran out of time at X=12.65, where it stood at −1.5e-3 at h=1 and was still falling. So its h=1 value still rests on the extrapolated tail.

## Verdict

**No difference between top and bottom photons was found in any cylinder I could integrate to the saved accuracy. The eight-λ row that defines ΔS₁ was not integrated.**

- ΔS₁=0 and I=−(7/2)ΔS₁=0 are **CONDITIONAL** on carrying the result over to that row, and on a_H+ε₂=0 ([FULL-NECK](FULL-NECK.md)).
- If the covered rows stand for it, |r|<1e-4 gives |ΔS₁|<1e-4|S₁| and |I|<4e-4|S₁|. This is a numerical bound, not a proof of zero.
- This meets no breakthrough bar. Nothing here is observable.

## Criteria, saved before any cylinder number

Object: the cylinder at separation h=χ²>0. All positions and the strip length X are integrated. All ghost terms are kept in the picture changers. The θ run along the closed D(−1) edge itself. R is the disc value of top/bottom. Define r(h,s) = A_top/(R·A_bottom) − 1, with the same photons and λ in both.

- **Validation first.** Spin-structure signs come only from periodicity of the currents round both cycles. Then: vacuum zero; one bottom photon with two λ gives exactly χ/h³ with no massive correction (D347); a pure-gauge photon gives zero; changer independence after integration. If any fails, the answer is UNDECIDED.
- **ZERO:** |r|<1e-4 at three h, two s and two changer placements, of which at least one keeps the changers AWAY from the photons, so that the densities differ pointwise. The slope of r in h below 1e-3.
- **NON-ZERO:** |r|>1e-3, stable under quadrature, and the same for every changer placement.
- **UNDECIDED:** anything else, including r that depends on the changers.
- The long strip: A is read from the density difference at large X separately, and the hard part separately. Either may be non-zero. Only the sum is physical.

## What was computed

S=α′k₁·k₂, and the offsets are the changers' distances from the photons. "Integrated" means over θ, the photon separation and X. All ghost terms are kept unless stated.

| Row | Cases | r | Label |
|---|---|---|---|
| Signs from periodicity; vacuum | unique signs (1,1,−1,1) | vacuum 2e-33 | NUMERICAL |
| One photon, 2 λ, four θ on the edge | X=0.5, 2, 5; changers at either end | 5e-13 at each X | NUMERICAL |
| Bottom pair, free against attached changers | h=1, 2 | 1.3e-5 | NUMERICAL |
| **One θ on the edge, three round photon 1** | h=0.6, 1, 2; S=2, 3; five placements, one with a gauge shift of photon 2 | typically 1e-8, worst 1.3e-6 (scratch run; 1.5e-5 on the check script's coarser grid) | NUMERICAL |
| The same, changer in every Ramond arc | h=1, 2; S=2 (three line pairs), S=3 (one) | worst 8e-5, wall included | NUMERICAL |
| Both photons top, one θ of each on the edge | h=1, 2; S=2 (three placements), S=3 (two) | 2e-5 | NUMERICAL |
| Four θ on the edge, changers away | h=1, 2; S=2; two placements | first 2.2e-5; second 1.6e-5 at h=2, and 5e-5 at h=1 with an extrapolated tail | NUMERICAL |
| Eight θ on the edge | one X, one h, two separations, **not integrated** | 4e-5 | NUMERICAL |
| Two photons, 4 or 8 λ, θ **circled** round the photon | one X, **not integrated** | 2e-4 | NUMERICAL |
| Two photons, 8 λ, θ on the edge, integrated | | **not done** | open |

- Only the bold row meets the full saved criterion of three h, two s and two placements. The others used two values of h.
- The test can fail. At fixed X the densities differ by 12–60%, and in the four-θ row by factors over 200 at small X. The wrong sign for the ∂ξ term gave r=17–25% (scratch run).

## Runs that failed first, and what changed

1. **Ramond-arc chain.** With both changers on one line, r was 0.2–6%. I then split the lines and averaged the two orders, which gave 2e-6. That average hid a problem: each order alone has r=±0.051i at h=1 and ±0.242i at h=2.
   - The cause is a missing wall. When θ goes once round the loop, the changers return with their lines swapped, so one order isn't a closed chain.
   - Computed separately, with no free parameter, the wall is ∓0.0505994i and ∓0.2418857i. The sum closes to 2e-6, for two paths.
   - My first version of the wall lacked the factor 1/i that the chain's own units require. I fixed it after seeing the mismatch.
2. **Top–top, offsets (−.12,−.13).** r=−1.5e-4 at h=2, over the limit. The changers nearly meet as the photons collide. With 60 and then 110 nodes in y, r is 3e-6.
3. **Four θ, both raised ones on the same line.** r was −16 to −30%, and the density didn't settle as the lattice was refined. On separated lines it settles, and the two orders agree to 4e-5.
4. **Four θ, second placement (−.12, .1).** At h=2, r=−1.6e-5. At h=1 the first run gave −9.4e-4. The θ lattice was too coarse at large X. Finer lattices for X=4.2–16 give −2.6e-4 up to X=16. Beyond that I extrapolated the density ratio (1.174 at X=15.6, about 1.18 assumed) instead of computing it, which adds 2.1e-4 and leaves −5e-5. So h=1 passes **only with an extrapolated tail**.
5. **Eight θ.** Single nestings give 0.75 to 7.9, not 1. Only averaging each θ₊ over both sides of the edge gives 1. I chose that average, the principal value, after seeing the single nestings. Another choice of raised θ hit spurious poles and gave nothing usable.
6. **Six λ, one photon, free changers.** Three bottom placements differ by 1–4% at h=3 and about 20% at h=4, after large cancellations. That is too coarse to test anything, so I stopped the top run. **UNDECIDED.**

## The review's five points

1. **Short strip.** The review is right: e^(−const·h/T) is FALSE. The one-photon bottom density is c·X²e^(−hX), to 5e-13 for X=0.5–8. It falls as a power, and top equals bottom there. In the two-photon rows both densities vanish much faster as X→0, and in the top–top row X=0.4–0.9 adds under 1e-14 of the total.
2. **Changers at the D(−1) end.** With one photon and two λ they can sit there, in each spin structure separately, with the same density. Each changer must supply one power of k or χ, so the ghost terms have nothing to act on (ARGUED by charge counting). With more λ this isn't shown.
3. **Long-strip chain.** Built for one θ on the edge. It needs the wall in item 1 above. Nobody had listed it.
4. **Smallest decisive case.** Done, in the bold row and the chain row.
5. **Gauge-dependent multiple of μ.** A gauge shift of 0.7 on photon 2 changes nothing in the total, as expected when the neck carries e^(−hX).

**Long strip against the rest.** At X≈15 and h=1 the top/bottom density ratio is 0.98 in one four-θ placement and about 1.19 in the other, while both integrate to 1. So the large-X part depends on where the changers sit, and only the whole integral means anything. The criteria asked for A as a separate number. **I did not extract it.**

## Strongest objection

The result is zero where a total derivative makes zero likely, and the row that matters is missing. In the row with eight λ, several changers must act on λ or θ, far from the photons. The wall in the Ramond-arc chain shows that such chains can have pieces nobody has listed, at the 5–24% level. I found that one only because one θ is simple enough to check by hand. With several θ on the edge and eight λ there may be more.

Also, S>1 was used throughout, with continuation in S assumed. I did not match these cylinders to the string field theory cells.

## What this leaves open

- Is r zero in the integrated two-photon row with eight λ? The cheapest step towards it is one photon with six λ, whose bottom placements first have to agree to 1e-4.
- Which walls appear when two or more θ cross Ramond arcs that carry changers? The swap wall suggests one for each permutation of the changers.
- Does the light-strip constant match the disc necks of [FULL-NECK](FULL-NECK.md) for one common set of stubs?
