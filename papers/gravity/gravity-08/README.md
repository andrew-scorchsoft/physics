# How compact can a star be if sound is slow?

Andrew Lee Ward · 26 December 2026 · AI-assisted working paper for external review

[Gravity 08 (PDF)](how-compact-can-a-star-be-if-sound-is-slow.pdf)

Squeeze enough mass into a small enough star and it collapses. The limit depends on how stiff the star's matter is, and the speed of sound measures that. If the squared speed of sound never passes 1/3 of light's, we have a computer-assisted proof that a stable star has GM/Rc² below 0.270734. Stars exist as close to that limit as you like. For caps from 1/3 to 1, we pin the limit down to within 0.0072. [Gravity 10](../gravity-10) has since given a computer-assisted proof of the exact limit for every cap up to light speed.

**The number isn't new.** Others had calculated it, and [Urbano and Veermäe](https://arxiv.org/abs/1810.07137) stated the general rule as an unproved conjecture in 2018. What we think is new is the proof for slower sound. [Yukie Maeda](https://doi.org/10.5281/zenodo.25156723) posted the case where sound can reach light speed before we did.

**No specialist has checked this.** The proof assumes a star that doesn't rotate, made of a perfect fluid, whose phase changes happen quickly.

**Version 2, 26 December 2026.** The second program has now finished all 16 caps between 1/3 and 1, with no failures. Only the paper's list of checks changed. Nobody has reviewed Section 5, on gas clouds and light rings, because it was added after the last review.

## Check it

You need g++, Python 3.11 or later, NumPy and SciPy. The interval code needs a processor and compiler that respect rounding modes, so keep the compiler options in the script.

```bash
cd proof
./quick.sh       # about a minute: builds everything, checks the lemmas, the box, the tile coverage and the lower values
./tiles.sh 6     # about 5 minutes of processor time: the exact limit at a cap of 1/3
./tiles.sh g0.6  # one row of the table. Use g0.35 to g1.0, or 5 for the exact limit at a cap of 1
```

`tiles.sh` writes `proof/rerun_CASE.txt` with the arguments for each tile. It checks coverage on that fresh output and exits unsuccessfully if a tile or coverage check fails. The archived runs are in `proof/out*.txt`.

For Section 4, `proof/third.h` defines the box W and the first barrier segment. `sharp2.cpp` rounds the stopping box inwards and `central.cpp` rounds the verification box outwards. `./build/central W3 16` checks the signs over 256 subdivisions using the slope interval derived from the enclosed apex. It also checks that the upper bound on M at the surface stays below 0.03. The rerun gave an upper bound below 0.020783 and certified all 53 starting tiles (`proof/out6.txt`). These checks use the original interval implementation. The independent CAPD rebuild still checks 0.27074 at one third.

| Folder or file | What it holds |
| --- | --- |
| `star.tex`, `*.pdf` | The paper and its figures |
| `stars.py`, `small_s.py`, `plots.py`, `web.py` | An ordinary star solver, separate from the proof, and the figures |
| `ident.py` | Checks the paper's main formulas with algebra software (needs SymPy) |
| `proof/` | The interval programs, the tiles, their results and the AI's own report |
| `rebuild/` | A second version of the main check, written from the statement alone with the CAPD library |
| `links/` | The comparison with gas clouds, light rings and famous constants |
| `reviews/` | What three AI reviewers found, including the mistakes |

## What to try to break

1. **Proposition 3.** It carries the whole argument. Check that every state the completed star passes through is covered.
2. **Lemma 4.** It takes the limit from 0.27074 to the exact value.
3. **The programs.** `sharp2.cpp` and `sharp3.cpp` do the main check. The rebuild covers every cap in the table, but at 1/3 it checks 0.27074 and not the exact value.

One stable star above a value in Table 1 would show that something is wrong.
