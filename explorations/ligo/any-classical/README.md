# Can any gravity that isn't quantum avoid shaking matter too much?

**26 December 2026. AI work. Nobody has checked the proofs here, AI or human.** Idea [T05-130](../../../registry/ideas/T05.toml).

## The short answer

**The claim is already published, and today's data are about 20 powers of ten short of settling it.** As we first wrote it, it's also FALSE: the kill test fired. We recommend stopping.

- **Known since 2014.** Kafri, Milburn and Taylor argued that gravity which can't carry quantum information heats matter by about G hbar/a³ per kilogram. Here a is the shortest distance at which Newton's law holds. Vinante and Ulbricht said in 2021 that this holds "in any theory in which gravity can mediate only classical information". They got a > 9 picometres from cold copper.
- **The verdict is known too, for one model.** Tilloy and Stace said in 2019 that the temperature of neutron stars alone can't "(even in principle)" reach the distances where gravity is measured.
- **We had already cited the 2021 paper and missed the paragraph.**
- **The gap.** Gravity has been measured down to about 50 micrometres. If a were that long, a solid would gain about 10^-31 watts per kilogram. The best limits are near 10^-11.
- **No shortcut found.** The noise and its background both grow in step with mass, so big bodies don't help.

## What's published, and how far it goes

| Paper | What it has | What it doesn't |
| --- | --- | --- |
| [1404.3214](https://arxiv.org/abs/1404.3214) (Kafri, Milburn, Taylor) | The heating, "~ G hbar/a³" times mass. a well above 10^-13 m from cold rubidium and 10^-12 m from the Earth | One model: each lattice site is measured and the result broadcast. It says this lets it "consolidate all such theories", citing [1401.0946](https://arxiv.org/abs/1401.0946), which treats two oscillators. There is no proof for many bodies. The heat is an estimate, with "~" signs |
| [2109.14980](https://arxiv.org/abs/2109.14980) (Vinante, Ulbricht), last page | "a natural consequence in any theory in which gravity can mediate only classical information". a > 0.9 x 10^-11 m | Takes the 2014 formula as given |
| [1311.4558](https://arxiv.org/abs/1311.4558), [2603.26075](https://arxiv.org/abs/2603.26075), [2605.26215](https://arxiv.org/abs/2605.26215) | The noise floor for two bodies, without memory. The second allows jumps and linked noise. The third shows that no starting state or go-between relaxes the threshold | Solids |
| [1706.01856](https://arxiv.org/abs/1706.01856) (Tilloy, Diosi) | The least noise for models that measure mass and feed it back. A sharper Newton's law costs more noise | Noise linked to its kicks |
| [1901.05477](https://arxiv.org/abs/1901.05477) (Tilloy, Stace, 2019) | **The verdict, for one classical model.** Neutron star heat needs a blur above 10^-13 m, and force tests need one below 10^-4 m. Even stars at a few kelvin would only reach 10^-7 m, so neutron star temperatures alone can't close the range | Other models |
| [2502.17575](https://arxiv.org/abs/2502.17575) (Carney and others) | A model with the least heat G hbar/(8 sqrt(2) pi a³) per kilogram, and a above 10^-13 m from fridges | Other models |
| [1612.07735](https://arxiv.org/abs/1612.07735) (Altamirano and others) | Adds up the pairwise floor over all the atoms in a body. Atom fountains exclude that version | Other ways to share the noise, and heat |
| [2611.38148](https://arxiv.org/abs/2611.38148) (November 2026) | The reverse sum. It takes the longest blur that force tests allow, 1.7 mm, and finds LISA Pathfinder five powers of ten too loud in amplitude. Any "continuous and Markovian classical theory" | Memory and jumps, which it only conjectures about |

**We found no earlier example** of the many-body floor below, or of the slow-message escape for gravity. Searched 26 December 2026: INSPIRE lists of papers citing nine of the closest works, plus arXiv and the web ([LOG.md](LOG.md)). Adler and others ([1901.10963](https://arxiv.org/abs/1901.10963)) already note that noise without fast parts weakens heating limits in general.

## The kill test fired, twice

The test was one classical-message theory with Newton's law on average and less than a thousandth of the claimed heat.

1. **Slow messages. NUMERICAL.** Let each region's record be smoothed over a short time. Newton's pull is exact for anything slower, and nothing entangles. But atoms in a solid jiggle some 10^13 times a second, and at that speed both the pull and the noise have faded. In our chain of atoms the heat falls to 0.00008 of the floor when the smoothing is 100 times slower than the jiggle. In copper, a lag of a billionth of a second would leave about 10^-9.
2. **Empty space owes nothing. PROVED, by example.** Copper's nuclei sit 2.6 angstroms apart. Cutting the space between them into smaller regions doesn't force more heat, because a gentle measurement of one nucleus is already local. So copper owes about 10^-15 W/kg for any a from the size of a nucleus up to 2.6 angstroms, not G hbar/a³. That means "a > 9 picometres from copper" holds for the 2014 model, not for every theory.

**A third escape is known:** friction. [2106.13305](https://arxiv.org/abs/2106.13305) adds it to these models, and matter then settles at a fixed temperature.

## What survives

**Theorem. PROVED, not checked.** Split a solid into lumps. Suppose gravity acts at once, has no memory and no friction, gives Newton's pull on average, and never entangles any two lumps. Its noise may be linked in any way, uneven, or jumpy. Then each pair of lumps, at distance r, gains at least 4 hbar G sqrt(m m')/r³ watts between them. Pairing off neighbours in a regular solid gives **at least 2 G hbar/a³ per kilogram, where a is the spacing of the lumps.** The proof is in [PROOF.md](PROOF.md).

**How big is the true number? NUMERICAL**, for a simple cubic crystal and in units of G hbar/a³:

| Lumps | Pairing | Best single cut | A model that does it |
| --- | --- | --- | --- |
| 8 | 2 | 3.0 | 3.9 |
| 216 | 2 | 4.2 | 5.4 |
| 512 | 2 | 4.4 | 5.6 |

- **It levels off with size.** Gravity's long reach doesn't make it grow.
- **Hiding the noise doesn't work.** We tried loud heavy atoms, uneven masses, random layouts and long smooth noise. The least found was 1.5.
- A second method (semidefinite programming, up to 8 lumps) agrees to five figures on single cuts.

**Two bodies can cheat, three can't. PROVED for two, NUMERICAL for three.** If gravity shakes everything alike, nobody can see it. Two bodies can then have as little relative noise as you like and still never entangle. Three in a triangle can't: they keep about a third of the floor. So a test that only watches two bodies move against each other needs one more assumption.

## Today's limits on a

They need Newton's law to act within about 10^-13 seconds, no friction, and the 2014 formula (c = 1).

| What | Unexplained heat, at most | a at least | What a means there |
| --- | --- | --- | --- |
| Cold copper | [10^-11 W/kg](https://arxiv.org/abs/2109.14980) | 9 pm (4 if we allow ten times more heat) | For every theory: only that a is bigger than a nucleus |
| Earth | [3 x 10^-12](https://arxiv.org/abs/1801.06857) | 13 pm | The same |
| Coldest known neutron star | [under 42,000 K](https://arxiv.org/abs/1901.07998), about 1.3 x 10^-10 | 4 pm | Matter at every distance, so a means what it says. But the messages must be far faster |
| Cool white dwarf | [under 3,000 K](https://arxiv.org/abs/1406.0488), about 7 x 10^-10 | 2 pm | About the spacing of its nuclei |
| CUORE | [4 microwatts of cooling](https://arxiv.org/abs/1805.06209) for 1,520 kg, 3 x 10^-9 | 1.4 pm | Crude. No background removed |

**To exclude classical gravity between neighbouring atoms in copper** you'd need a heat limit about 3,000 to 10,000 times better than today's. That would still say nothing about 50 micrometres.

## The other way: a = 50 micrometres

| Way to look | Short by |
| --- | --- |
| Heat, best limits above | 10^19 to 10^20 |
| LISA Pathfinder, against the pull inside dense metal | 10^9 in power, 10^5 in amplitude (2611.38148 also gets five) |
| LISA Pathfinder, using only its two cubes | 10^6 in amplitude, and no limit at all if both may shake together |
| Quietest levitated bead ([2 pi x 69 nHz](https://arxiv.org/abs/2304.02408) at 300 K) | 10^13 in power |

**Can many atoms add up?** We tried, and no.

- The pull between two bodies does add up coherently. So does its noise. Per kilogram, both it and the thermal noise stay the same at any size.
- What matters is temperature times damping rate. It must be below about 2 x 10^-17 K/s for dense metal. 2605.26215 gives 10^-17.
- Squeezing cuts the meter's noise, not this one.
- Dense stars don't help with heat: at fixed a, heat per kilogram has no density in it.

## Has it met the bar?

**No.** Known since 2014, and about 20 powers of ten short by heat. The new parts are a tidier floor and two holes in the published argument. They change what one can claim, not what physicists do next.

**For our draft paper:** say that the floor for unlinked noise and the 2014 claim agree in size, cite 2109.14980 for the 9 pm, and don't say that heat rules out every classical gravity below a.

## Where a referee should attack

1. Does "Newton's law on average" allow a lag? If not, kill 1 fails. A lag also means that the pull isn't quite conservative.
2. Kill 2 treats a nucleus as one lump. Does that hold for regions about as big as a nucleus?
3. The theorem needs noise that depends only on positions. It uses non-entangling at each instant, for gravity taken by itself.
4. The two-body cheat: could a real theory shake everything alike?

**Check it:** `python scripts/verify.py` takes a second. `floors.py`, `slow.py` and `limits.py` print the tables. `sdp.py` is the second method and needs cvxpy. Failures are in [DEAD-ENDS.md](DEAD-ENDS.md).
