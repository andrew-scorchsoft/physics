# One calculation, from inside the source to clocks, falling and light

D259 · 29 December 2026 · Claude Code (lead). Synthetic test. No second agent has checked this script. Script: [`join.py`](join.py), 2 seconds.

## What it does

The source is made of closed quantum pairs held by a string, solved with relativistic kinetic energy. We tune four of them to the same total energy. Their lowest inner frequencies differ by a factor of **20**, and one has massless constituents. A fifth source has no inside at all. Each source then goes through the same steps: its charge from the full stress, one static field solved on a grid, light carrying counts between two clocks, a dropped body, and a traced light ray.

| Source, all with energy 3 | Inner frequency | Inner kinetic energy | Charge ÷ energy | Clock shift, fall, light bending |
|---|---:|---:|---:|---|
| Heavy, slow | 0.0744 | 0.034 | 1.0000000 | reference |
| Middle | 0.6969 | 0.359 | 1.0000000 | same |
| Middle, excited | 0.4171 | 0.361 | 1.0000000 | same |
| Massless, fast | 1.4753 | 1.500 | 1.0000000 | same |
| No inside | none | 0 | 1 | same |

**A slip, and what it showed.** In the first run the massless pair came out $9.3\times10^{-5}$ short. We put that down to the grid. It wasn't: a bigger basis changed nothing. The pair sits in a finite box, and the box wall holds exactly the missing stress ($-L\,dE/dL$, found from two separate boxes). With the wall counted, charge equals energy to better than one part in a million. Every stress really does have to be counted.

## Take out one ingredient at a time

Numbers are ratios to Einstein's weak static values. "Fast ÷ slow" compares two sources of equal energy.

| Removed | Clock shift | Fall | Light bending | Fast ÷ slow | Frame dragging | What the ingredient was doing |
|---|---:|---:|---:|---:|---|---|
| Nothing | 1.000 | 1.000 | 1.000 | 1.000 | Einstein's way | |
| The string's stress | 0.978 | 0.978 | 0.978 | **0.51** | same | Makes charge equal energy |
| All but inner kinetic energy | 0.011 | 0.011 | 0.011 | **45** | same | Shows what a real "oscillation charge" would look like |
| Massless field (range 10) | 0.896 | 0.984 | 0.918 | 1.000 | same | Inverse distance. Slope −3.9 instead of −1 between 20 and 40 |
| Positive stiffness | −1.000 | −1.000 | −1.000 | 1.000 | same | Attraction |
| Equal coupling (one body +1%) | 1.010 | 1.010 | 1.000 | 1.000 | same | Universality |
| Space part, set to a common mass scale | 1.000 | 1.000 | **0** | 1.000 | none | Light |
| Space part, set to zero | 1.000 | 1.000 | 0.5 | 1.000 | none | Half the light bending |
| Matter as part of a constraint | 1.000 | 1.000 | 1.000 | 1.000 | **backwards** | The sign of dragging |
| The source's inside | 1.000 | 1.000 | 1.000 | 1.000 | Einstein's way | **Nothing** |

## Inputs and outputs

* **Comes out:** charge equals energy once every stress is counted. The three static effects then agree, whatever moves inside.
* **Goes in:** the massless field, its stiffness, equal coupling, the space part of the metric, and the constraint. The dragging column is the sign from one Fourier mode in each kind of theory, not a simulation of a spinning star.
* The last row is the test that matters. Take away the source's inner motion, keep its energy, and no static number moves. The oscillation hypothesis adds nothing here.

This is a check that the pieces join up. It isn't evidence for the inputs.
