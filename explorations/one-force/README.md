# Is there one force that looks different at different sizes?

**Finished for now, 26 December 2026.** AI did all of this, and no physicist has checked it.

Andrew asked whether gravity could be one face of a single force that acts in steps, like electrons in an atom. It might switch on only above some size, and depend on how closely matter is packed. Perhaps that could explain galaxies without dark matter. Later he asked whether there could be two kinds of gravity.

We split that into versions that could each fail, and [wrote down what would kill them](LOG.md) first.

## What happened to each version

| Version | Verdict | Why |
| --- | --- | --- |
| Gravity switches off below a tiny distance | 🟢 Still possible | Only between about 0.02 and 0.1 mm. This is Sundrum's "fat graviton" idea from 2003 |
| Gravity only shows up in big enough lumps | 🟡 Partly true, and known | Below about 0.1 micrometres, quantum spreading beats a lump's own gravity. No new force is needed |
| Gravity comes in levels | 🟡 True, and known | Neutrons bouncing on a mirror do this. For two neutrons held by gravity alone, the lowest level is millions of light years wide |
| Matter must be touching | ❌ Fails | Dilute atoms fall normally, and lab weights pull each other across gaps |
| Only objects above some size feel gravity | ❌ Fails | Single neutrons and atoms feel it |
| Matter packed loosely, by volume, explains galaxies | ❌ Fails | See below |
| An ordinary second force, the same for all visible matter | ❌ Fails | It would grow in step with mass, and the extra pull doesn't |
| A stranger second force | 🟡 Not ruled out | See below |
| All forces sit on a ladder of sizes | ❌ No support found | We only read the literature here. Measured forces change smoothly with energy, and one detailed ladder theory predicted dark objects that searches haven't found |

## The part worth chasing

If gravitons, the carriers of gravity, had a size, gravity would fade between things closer than that size. Sundrum argued that a size above about 0.02 mm could explain why empty space weighs so little. Lab tests fitted to that idea in 2006 allow anything up to 0.098 mm.

**Followed up the same day:** we fitted the idea to a sharper experiment from 2020. The limit hardly moves, to about 0.095 mm, so the window stays open. See [fat-graviton](../fat-graviton).

There's a second gap. Nobody has measured the gravity **made by** anything lighter than 7.6 milligrams on its own.

## Galaxies

**Missing mass follows the pull, not the packing.** We used 149 galaxies. A second agent, told neither our method nor our answer, agreed using its own code.

| Sort galaxies by | Our scatter | Blind check: typical miss |
| --- | ---: | ---: |
| Pull from visible matter | **0.135** | **0.113** |
| Average density inside that radius | 0.177 | 0.153 |
| Distance from the centre | 0.270 | 0.223 |

Smaller is better. The units are powers of ten, and the two columns measure slightly different things.

- **The simple version has the wrong sign.** At the edge of all 149 galaxies, matter is pulled harder than visible matter allows, not more weakly.
- **Packing by area is another matter.** Pull is mass per unit area, up to a constant. So the idea fails for packing by volume, not in every sense.
- **This was mostly known.** McGaugh (2004) and Lelli and others (2017) showed that pull sorts the data best.

**Two kinds of gravity.** Beyond the bright disc, the unexplained pull grows as visible mass to a power of 0.4 to 0.8, depending on how you fit it. One extra force, the same for all visible mass, needs a power of 1. The argument is [Milgrom's, Sanders' and Aguirre's](https://arxiv.org/abs/hep-ph/0105083), not ours.

Two kinds survive the referee's test, using many more adjustable numbers:

- **A force that treats gas and stars differently.** It's an odd fit, because both are mostly hydrogen and helium.
- **An ordinary force plus a constant pull** that ignores mass.

Either would also have to bend light, because [light passing galaxies shows the extra pull too](https://arxiv.org/abs/2310.15248). [Superfluid dark matter](https://arxiv.org/abs/1507.01019) has a second force like this, and [a 2023 study](https://arxiv.org/abs/2303.08560) says its current form fails on light. We read only the abstracts of those three.

Ordinary dark matter fits all of this too. Our tests can't tell it apart from a strange enough force.

## The Solar System

[Refracted gravity](https://arxiv.org/abs/1603.04943) says gravity gets stronger where matter is thin. The gas around Saturn is thinner than the density where its galaxy fits say the change begins.

- **Taken literally, it fails.** The galaxy fits change the Sun's pull at Saturn by about 1 part in 100,000 at the least, and up to nearly four times. Saturn's orbit allows about 2 parts in 10 billion. Even three times more dust leaves it about 1,000 times over.
- **The authors saw that something was needed.** They suggested averaging density over "tens of astronomical units or larger" and left it for later. We found no published Solar System calculation.
- **How much averaging?** At least Saturn's distance. One referee's model needs about 1,000 times the Earth-Sun distance for a sharp-edged ball. A rough estimate of ours follows the same trend, but nobody has checked it properly.
- **A later version of the theory** avoids this argument. Nobody has shown that it's safe either.

## What we got wrong

- We said any ordinary second force was ruled out. That's **false**: the two kinds above survive.
- We said averaging over 9.6 times the Earth-Sun distance was enough to save refracted gravity. That's **false**: we'd left out Saturn's own mass.

## What would we see?

We make no prediction. The parts that hold up were already known, or rule something out. The fat graviton prediction is Sundrum's.

## Run it

You need NumPy, SciPy and two files from the [SPARC copy on Zenodo](https://doi.org/10.5281/zenodo.16284118) (Lelli, McGaugh and Schombert 2016, CC BY 4.0): `SPARC_Lelli2016c.mrt` and `MassModels_Lelli2016c.mrt`.

```sh
cd explorations/one-force/scripts
python galaxies.py FOLDER      # what sorts missing mass
python two_forces.py FOLDER    # does the extra pull add up?
python solar_system.py         # Saturn
python sizes.py                # where gravity starts to matter
```

`blind-check/` and `referee/` hold the other agents' code, as they left it apart from file paths. [SOURCES.md](SOURCES.md) lists what we read.
