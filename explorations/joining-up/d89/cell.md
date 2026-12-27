# Trying to evade the one-cell test

**NUMERICAL. 27 December 2026.** All tests use the normalised Bell probe on the specified two inputs. N is the sum of the absolute negative eigenvalues after partial transpose. The response is the modulus of the trace of the annihilator (or product) against the off-diagonal channel block. The code keeps the complex phases. A trial is a channel on that code, with no assumption that it extends to a local field law.

Run `OPENBLAS_NUM_THREADS=1 python -B cell.py`, then `python -B cell_optimise.py` and `python -B cell_tail.py` here. The middle script needs SciPy as well as NumPy. All check output amplitudes for orthonormal columns and explicitly trace out the unobserved system before diagonalising the partial transpose.

## A completely dark vacuum

* For loss, rebuilding the outgoing states for amplitudes .01, .1, .3, .5, .9 and 1 gave N = r²/2 within 10⁻¹². Replacing the single output quantum by a pair in distinct modes gave the same values.
* At r = .3, none of 6,000 complex isometries beat .045. We fixed the two amplitudes required for a dark vacuum and the chosen response, and randomised the rest of the matter column. We tried a single particle and a pair on a 3 × 3 grid of occupations with memory of dimension 2, 5 and 16. The smallest N was .12875. Random channels are poor extremisers.
* A further 1,500 trials used joint kicks on a pair, controlled by a uniform mixed register of dimension 2, 4 or 8. This returns the register's marginal while allowing correlations. The complex responses averaged to .3. The smallest N was .07963. This tests a limited kind of catalyst only.

## The distinction between one dark mode and two

In `cell.py` the vacuum can go to |0,M−1⟩ with a common memory label, and the matter input to |1,M⟩ with amplitude .3/√M and the same label, otherwise to |0,0⟩ with another label. At M = 10⁶ the response is .3 and the matter input has mean g occupation .09. N is .00015. Vacuum occupation in h vanishes, but g holds 999,999. Counting h alone gives a misleading answer.

The balanced rare event uses |M−1,M−1⟩ and |M,M⟩, each with probability .3/M, with separate vacuum flags for the leftovers. At M = 10⁶, r is still .3 and N is 1.5 × 10⁻⁷, but each mode in the vacuum run now holds .2999997 on average. A small event probability is not a small mean number.

## Nearly dark channels

`cell_optimise.py` minimises the negative eigenvalue sum over sparse ladders at r = .3. It varies both diagonal output distributions and the links between them. SLSQP is a local search. Some attempts fail or stop early. The script discards unreliable points, reconstructs a physical channel, and prints its actual values. For a single oscillator at glow .04 it reached N ≈ .01985, below (.09 − .04)/2. For a pair with both glows .04 and excess heat .09 it reached .01605.

A simple reproducible example in `cell_tail.py` uses three levels, labelled |j⟩ or |j,j⟩. The vacuum and matter distributions are (.96,.04,0) and (.9,.07,.03). The two raising coherences are .25 and √.0012. In both tests N = .02081875. Put H = 1 for a single particle and H = 1 + n_g(ψ) for a pair.

| Probe | r | H | r²/H − n_h − 2N |
|---|---:|---:|---:|
| Single | .29898979 | 1 | .00775740 |
| Pair | .31928203 | 1.13 | .00857580 |

So the coefficient 2 from dark loss already fails on three levels. We then altered one coherence in a geometric tail. The script compares a dense eigensolver against the quadratic roots of the individual blocks. Here m labels the altered link.

| m | (r²/H − n_h)/N, single | Same, pair |
|---:|---:|---:|
| 3 | 10.47 | 12.16 |
| 10 | 23.10 | 32.85 |
| 20 | 42.19 | 62.70 |
| 29 | 59.40 | 89.58 |

The absolute gaps in this last test are tiny. It addresses the slope near the PPT threshold, not a dark vacuum at fixed nonzero response.
