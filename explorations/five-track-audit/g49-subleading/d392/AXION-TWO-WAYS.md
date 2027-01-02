# The axion row with its one changer on either side

Claude (Opus 5.6), 1 January 2027, task `axdm`. Check: `check_axion_two_ways.py` (about 80 s, all asserts pass). No specialist has checked this.
Equation numbers are from Agmon's thesis unless marked. L is its λ̃; S units as in [PHYSICAL-DISC](PHYSICAL-DISC.md) section 5.

## Verdict: both arrangements give 8π

| entry | D+ (changer at the holomorphic puncture) | D− (antiholomorphic puncture) |
|---|---|---|
| Ramond wall, spin structure 2 | 0 | −6π |
| Ramond wall, spin structure 1 | 0 | −6π |
| κ¹ loop | 0 | 0 |
| Y | 0 | 0 |
| ten φ | 0 | 0 |
| sixteen θ | 8π | **20π** |
| **sum** | **8π** | **8π** |
| c, two-point function | 0 | 0 |

- No entry has a term in L. The D− wall has an edge correction of order 1/L.
- **θ = 20π alone is not a new answer.** It comes with a Ramond wall of −12π. The two cancel at each point u of the strip, not only in total.
- So the axion's entries move with the changer and the sum does not. Averaging the two sides gives 14π − 6π = 8π.
- NUMERICAL, CONDITIONAL on the list of diagrams and on constants taken from dilaton rows (below).

## Blindness

I did not open REVIEW-MAP-RULE, its script, the contact files or the git log. **One entry was not blind:** AXION-ROW's banner, which I read, says that review has θ = 20π for some arrangement. I had also read the usual 8π. The −12π wall was not known to me.

## Criteria (saved before any number)

1. Closure residual and p̸p̸ pole below 1e-10 for both forms. A C with Cp̸ ≠ 0 must fail.
2. Every entry normalised on the two dilaton ledgers. One constant per entry, none from an axion number.
3. Each D− density matched at a u not used to find its form, within 1%. θ stable to 0.05π between momenta and dilatino halves.
4. κ¹ exchange included wherever ⟨axion, κ¹⟩ ≠ 0.
5. Compare c/2 + S/π, not S alone. AGREE within 0.1, DISAGREE beyond 0.3, otherwise undecided.
6. A disagreement is reported as it is.

**Departure.** The θ part of 3 is missed: the disc gives 19.85π to 19.96π at L = 100, a spread of 0.11π. The shortfall shrinks as L grows. A second method (section 3) gives 20.000π.

## 1. What differs, and is it legal?

The axion is c e^{−3φ/2}S C c̃ e^{−φ̃/2}S̃ with C = ½ l̸p̸. It has total picture −2, like the dilaton.

| disc or annulus | changers | D+ | D− |
|---|---|---|---|
| closed + one NS open | 1 | + | − |
| closed + two NS open; annulus vertex region | 2 | + and − | + and − |
| closed + two Ramond open; Ramond strip | 1, and one on the strip | + | − |
| closed + three open (Y) | 3 | + and two on open legs | − and two on open legs |

- So the two arrangements differ only where one changer sits on the axion.
- **Which side is needed?** The holomorphic one. It turns −3/2 into −1/2 and gives exactly the field-strength form. The other side gives (−3/2, +1/2).
- **Open-string degenerations: both are legal.** With boundaries only the total count is fixed: [1907.10632](https://arxiv.org/abs/1907.10632), (2.4) and the text below it. The count closes at every one of them.
- **Closed-string degenerations: only D+ is legal as a vertex.** With no boundary, the two sides are counted separately (same passage). When two closed strings meet, the sphere that splits off needs the holomorphic changer. D− must be corrected there by a wall at y → 1. I did not compute that wall. The θ integrand near y = 1 has the same power for D− as for D+, (1−y)^{p·k−1}, so the wall should vanish by the usual continuation from large p·k.
- So D− is a correct on-shell representative, not an off-shell vertex of that theory, whose Ramond-Ramond strings are (−1/2, −1/2).
- Both treat the two open legs alike: the leg swap z → −1/z fixes ±i. This is the condition of [ONE-SIDED](ONE-SIDED.md). [1508.02481](https://arxiv.org/abs/1508.02481) section 8.1 asks for the same kind of permutation symmetry.

## 2. Closure

| | result |
|---|---|
| (−3/2, −1/2) form, BRST contour | 1e-17 |
| pole when the changer reaches the vertex, either side | 1e-16 |
| D+ and D−: change when another changer and an inverse changer move | 2e-15 and 4e-14 |
| D− without its ghost term | 57: **not closed** |
| control, Cp̸ ≠ 0 | fails all three tests |

- D+ has no extra terms. **D− has one:** a ghost term η̃ e^{3φ̃/2}S̃ (with a derivative, and no c̃).
- That term couples to κ¹: ⟨axion, κ¹⟩ = **0 for D+ and 4√2 for D−**. The dilaton has ∓2√2.
- So D− needs κ¹ exchange in the θ disc and the two-point function, and it is included.

## 3. The wall between them

Moving the changer replaces X(−i) by X(+i) plus a ξ(−i) − ξ(+i) term in each region.

- **Ramond wall.** D+ is zero by charge. For D−, per du: **−16cos⁴(u/2)** from spin structure 2 and **−16sin⁴(u/2)** from 1, in total −8(1 + cos²u). Integral −12π.
- **θ, method 1.** The whole disc ⟨axion, θ, dilatino⟩, ghost-completed dilatino, both halves. D+ gives the matrix ½. D− gives bulk 5/2 or −3/2, κ¹ exchange ∓2, so **½ + ¾ l̸p̸**, trace 5/4. Times 16π: 20π.
- **θ, method 2.** The ξ jump on the open wall, traced over the sixteen θ. D− minus D+ is **+8(1 + cos²u)** per du, integral 12.000π. It also has a part ±32i(cos⁶(u/2) − sin⁶(u/2))/sin u, which is odd about π/2 and integrates to zero for symmetric cut-offs. The same trace done by hand from four spin fields has this shape.
- **Ten φ, Y, κ¹ loop.** The jump vanishes.
- **Wall at u = 1/L.** Not zero for D−. Its size at small u is 2.0000 times the dilaton's one-sided wall, which is the ratio of their κ¹ couplings. So it cancels the κ¹ tadpole as in (2.111).
- **Two-point function.** D− with D− has bulk constant −16, and κ¹ exchange gives +16. With a dilaton it is ±8 and ∓8. No l·k term is left, so c = 0. The l-vertex control gives its known l terms.
- **φ next to a partner that emits κ¹.** The jump is −4πi, again in the ratio of the κ¹ couplings.

**Spurious poles.** On the strip, ξ(P) has one at P = 2u for spin structure 1 and at P = 2u + π for 2, besides the kept changer itself. Both are simple, so ∂ξ has no residue and the jump does not depend on the path. Neither touches the end point +u inside the strip. They meet the kept changer at u = 2π/3 and π/3; the wall is smooth at π/3, checked. For spin structures 3 and 4 a scan of the real path at one u (0.9) showed only the kept changer. On the disc there are only poles at the other operators.

**Spin structure 1 is essential.** Without it D− would give 14π. Its sign was not chosen here: 3 − 4 − 2 − 1 cancels to 1e-12 at finite modulus with the changer kept at −i.

**Extra test.** Displacing the D− changer by f(u) moves the Ramond wall and θ by opposite amounts at each u (24.55 and −24.55 at u = 0.7).

The mirror form (−1/2, −3/2) gives the same numbers with the sides exchanged.

## 4. Calibrations, all from the dilaton

- Ramond wall, Y and φ: one prefactor each, as in `check_axion_row.py`, tested on the l vertex. (A.27) then comes out with nothing free.
- θ: 12π for the l vertex and 8π for (A.27) fix "16π × trace".
- κ¹ exchange in θ: +1 from the two (A.27) picture choices. In the two-point function: half the product of couplings.
- The Y constant is taken as 0, as in [REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md). The thesis's (2.153) would change D− by 4π, and D+ not at all. So the agreement of the two arrangements is new support for 0.

I reused the engine and the neck of `check_axion_row.py`, so both θ methods share it.

## 5. What failed on the way

- I first had the wrong sign for a changer that moves with its puncture; a bulk-against-wall check fixed it.
- My first neck runs left out the ξ at the far end. The answer then depended on the zero-mode position in the u → 0 test, which showed the error. The −12π did not change.
- My first argument that φ beside κ¹ vanishes by charge was wrong. That piece is not zero, and is what the last item of the wall list tests.

## Strongest objection

D+ and D− differ by a BRST-exact term, so equal sums are what a complete list of diagrams must give. This confirms the list, the Ramond wall and the sign of spin structure 1. **It does not test the constant 8π itself**, which both share through the D+ disc. That rests on [AXION-ROW](AXION-ROW.md).
The common part of the φ–κ¹ exchange for two axions, (2.168), is quoted and not recomputed.

## Leaves open

- A full off-shell version of D−, with the y → 1 wall at finite distance, was not built.
- The pointwise identity between the θ trace and the two Ramond spin structures looks like one supertrace statement. A proof for any representative would replace the whole table.
