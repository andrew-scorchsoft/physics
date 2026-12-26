# How big could a graviton be?

**Done, 26 December 2026. The claim failed.** We expected the sharpest test of gravity at short range to cut the possible size of a "fat graviton" below 0.06 mm. It doesn't. The limit is about **0.095 mm**, almost the same as the 0.098 mm published from 2006 data.

## The idea

Gravitons would be the carriers of gravity. In 2003 Raman Sundrum suggested they might have a size, so gravity fades between things closer than that. A size above roughly 0.02 mm could explain why empty space weighs so little. That figure is an order of magnitude, not a firm limit.

In 2020 a team at the University of Washington measured gravity between two patterned platinum foils as little as 0.055 mm apart. They tested other ideas with it, but we found nobody who had tested this one.

## What we found

| Who calculated it | Size limit | Stricter statistics |
| --- | --- | --- |
| Us | 0.092 mm | 0.086 mm |
| A hostile referee, with its own code | 0.091 mm | 0.086 mm |
| A blind agent, using our kind of assumptions | 0.092 mm | 0.086 mm |
| A blind agent, using the stated geometry as it stands | 0.095 mm | 0.090 mm |

The first column of limits uses a chi-squared rise of 6.17, the cautious rule in the team's thesis. The second uses 3.84, the usual 95% rule for one number. We quote the weakest, 0.095 mm.

- **Ordinary gravity fits best.** No size from 0.005 to 0.2 mm does better.
- **The gain over 2006 isn't solid.** With no fat graviton, fake data give a typical limit of 0.10 mm, so we were a little lucky. We don't have the 2006 data, and a referee's rough estimate couldn't reproduce its 0.098.
- **The window stays open:** about 0.02 to 0.095 mm.
- **This kind of test can't close it.** Gravity recovers so fast beyond the graviton's size that a 0.02 mm graviton would change the main signal by about 0.01%, even with the foils 0.01 mm apart.

## The mistake we made on the way

We first got 0.033 mm, and told Andrew so. It was wrong. We had copied the formula with the cube in the wrong place. The paper says the force peaks at the graviton's size, and ours peaked at 0.83 of it, but we didn't check. A blind agent agreed with us only because we had given it our wrong copy. The referee went back to the paper's source and caught it.

The wrong version is kept in [`wrong_shape.py`](scripts/wrong_shape.py) and [`results/wrong-shape`](results/wrong-shape), marked false.

## How we checked it

- **Reproduced the experiment first.** Our fit to ordinary gravity gives a chi-squared of 275.5 against the thesis's 275.0. Our limits on other forces match its table to about 0.05 of an error bar.
- **Calculated the force between the foils two ways.** They agree to 1 part in 50,000.
- **Hid fat gravitons in fake data.** One of 0.115 mm was found in 98% of tries. One of 0.092 mm was wrongly ruled out in under 2%.
- **Changed the assumptions.** The limit moves between 0.088 and 0.104 mm. Dropping many of the closest runs pushes it to between 0.11 and 0.12, and leaving out the main signal to 0.14.

## What we don't know

- **Gaps.** The thesis's table lists gaps 0.004 mm smaller than the paper's graph. We think it leaves out part of the glue and screen, but it doesn't say.
- **Centring.** The pendulum hung slightly off centre by amounts the thesis doesn't list. We worked them out from a graph.
- **A steady 1.3%.** The main signal sits that far below what the stated shapes give. We put it down to centring. The blind agent disagrees in part.
- **The formula.** It's one guess at how gravity would fade. Sundrum gave a sketch, not an equation.

## Who got there first

- Adelberger and others set the 0.098 mm limit in 2006 ([hep-ph/0611223](https://arxiv.org/abs/hep-ph/0611223)). We found no later fit of their formula, searching on 26 December 2026.
- Two groups have already limited other ways for gravity to switch off, both at about 0.027 mm. Braccini and others did it from this same 2020 experiment ([2611.38148](https://arxiv.org/abs/2611.38148)). Chen and others used a Chinese one ([Phys. Rev. D 99, 104008](https://doi.org/10.1103/PhysRevD.99.104008), abstract only).
- Those limits are tighter because gravity recovers more slowly in their versions, so more of the effect reaches the foils.

## Files

- [LOG.md](LOG.md): the plan, written before any fit, and everything that happened
- [DEAD-ENDS.md](DEAD-ENDS.md) and [SOURCES.md](SOURCES.md)
- `scripts/`: `fit.py` reproduces the thesis, `fat.py` finds the limit. Set `THESIS` to the thesis PDF and `LEE_SRC` to the paper's unpacked arXiv source. We don't store either.
- `blind-check/` and `referee/`: the other agents' code, kept as a record
