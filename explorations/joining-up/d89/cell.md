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

## Why no constant works

**PROVED.** Fix any r > 0. There is no finite constant c such that every channel obeys

    r² ≤ (n_h + c E) H,

with H as above and E any of the following.

* Bell negativity or the supremum of output negativity over inputs with an arbitrary reference, in one use.
* Either corresponding log-negativity, with base 2.
* Diamond distance to the nearest PPT channel (with or without a factor ½).

This holds for a single boson and for a pair of distinct orthogonal boson modes. In the latter example n_h = n_g in the vacuum, so counting the larger instead does not help. The counterexamples have finite dimension at each stage and uniformly bounded moments of every fixed order in both outputs. They approach the PPT threshold with positive glow. They do **not** rule out a weaker bound, a nonlinear penalty or a sharp bound at zero glow.

### Construction

Take inputs O and ψ. Label output levels 0 to L by |i⟩ for the single test, |i,i⟩ for the pair. Use diagonal vacuum and matter outputs P and Q with probabilities p_i and q_i. The only entries of R = L_channel(|ψ⟩⟨O|) are raising links c_i at row i+1, column i, 0 ≤ i < L. The channel preserves trace since R is traceless. In the Choi matrix the links sit in separate two by two blocks with diagonals p_i, q_{i+1}. After transposition of the input the diagonals are p_{i+1}, q_i. Thus the CP and PPT tests on real links are respectively

    c_i² ≤ p_i q_{i+1},     c_i² ≤ p_{i+1} q_i.

Remaining diagonal entries are nonnegative. This also describes genuine oscillator outputs because the map has support on just these levels. If a larger input space is desired, first project onto the two-input code and replace its complement by O, discarding cross terms. This preprocessing cannot increase the suprema or distance bounds below.

Choose 0 < a < b < 1, integer m ≥ 1 and L = 2m+2. Set

    p_i = A a^min(i,m+1) b^max(i−m−1,0),    0 ≤ i ≤ L+1,
    q_i = f_i p_{i+1} / Z,                 0 ≤ i ≤ L,

where f_i = i+1 for a single boson and 1 for pairs. A normalises p only through L. The extra value p_{L+1} is padding for q, not a physical probability. Z normalises q. Start with c_i = √(p_{i+1} q_i). The ratios p_{i+1}/p_i and the factors f_i are nondecreasing, so this PPT channel satisfies CP. On link m the CP limit divided by the PPT limit is √[(b/a) f_{m+1}/f_m]. Multiply just c_m by 1+λ where 0 < λ < √(b/a)−1. The resulting map is CP. Its departure from the PPT map is a single link of size

    δ = λ p_{m+1} √(f_m/Z).

### What it costs

On a normalised pure input |O⟩u + |ψ⟩v with arbitrary reference vectors, this change after partial transpose is a single off-diagonal block δ times a rank-one operator on the reference, and its adjoint. Its nonzero eigenvalues, when present, are ±δ ‖u‖ ‖v‖. Adding the old positive partial transpose cannot increase the sum of the negative magnitudes (maximise minus the trace against effects between 0 and I). Thus negativity is at most δ/2 on every input, by convexity also for mixtures. Log-negativity is at most δ/ln 2.

For the diamond norm, even on arbitrary reference-extended matrices, the change simply copies the off-diagonal input blocks to the two signal levels, multiplied by δ. Keeping only the off-diagonal blocks is trace-norm contractive since it sends X to (X − D X D)/2 with D the input sign flip. Thus the distance to this PPT channel is at most δ.

### What the response gains

Write x = Σ_{i=0}^L i p_i, t = (L+1)p_{L+1}, u = λ(m+1)p_{m+1}. The matrix element multiplying c_i in the response is √(i+1) or i+1 respectively. Direct summation therefore gives

    r = (x+u)/√Z,    H = (x+t)/Z,
    r²/H − x = [x(2u−t)+u²]/(x+t).

For singles Z = x+t, so H is indeed 1. For pairs the formula counts 1 + Σ i q_i. The boundary correction t/u tends to zero geometrically, since p_{L+1}/p_{m+1} = b^(L−m). As m grows, x → a/(1−a), while Z tends to a/(1−a) for singles or a for pairs. Hence the gap is asymptotic to 2u. Dividing by δ gives growth proportional to √m for singles and m for pairs. No fixed c can cover it. The sharper Bell ratios in the numerical table need not equal these lower bounds on growth.

**Holding the response fixed.** At fixed a the limiting response is √[a/(1−a)] for singles and √a/(1−a) for pairs. Both increase continuously from 0 to infinity. Choose a closed interval [a₋,a₊] inside (0,1) whose endpoint limits strictly bracket the desired r, then b > a₊ and 0 < λ < √(b/a₊)−1. For each sufficiently large m, continuity gives an a in that interval attaining r exactly. All estimates are uniform there. In particular A is between 1−b and 1, Z and x are bounded below by (1−b)a₋, and p_i and q_i are bounded by constants times (i+1)b^i. This proves the moment assertion as well as the fixed-response version.

The script uses L = m+79 and takes the midpoint between the two link limits, whereas the proof sends the padding length to infinity to remove any dependence on rounding or an assumed tail.

**Follow-up.** [Sharp orders](RATES.md) treats the first-moment and exponential-tail cases. The optimal constants at given response and heat remain open.
