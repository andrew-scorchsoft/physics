# Blind re-analysis: retarded evolution at eps = 0.03, n_k = 3000

Only `kaneko.tex` and `run.npz` were used. Scripts: `lib.py`, `a1.py` to `a5.py`. "Rate" means the slope of ln(amplitude) against time.
Windows: seven, each 1.25 wide, starting at 2.5, 3.75, 5, 6.25, 7.5, 8.75 and 10. T = 12.304.

## 1. Published rates: reproduced

The procedure gives -0.082 (K=5) and -0.118 (K=7), against the published -0.08 and -0.12.
Those fits depend on the last window. Without it they are -0.19 and -0.23. Over the last four windows alone the median signal rises (+0.22, +0.16), because of the last window.
In the last window, resampling the scatter alone gives a median signal of 0.024 (K=5) and 0.014 (K=7), against the observed 0.028 and 0.018. So that point is mostly sampling noise. The paper says much the same in its figure caption.

## 2. Rms of single elements, same tube and windows

| kernel | sprinkling | all seven | last four | windows 4-6 |
|---|---|---|---|---|
| K=5 | 0 | +0.051 | +0.112 | +0.110 |
| K=5 | 1 | +0.060 | +0.153 | +0.110 |
| K=5 | 2 | +0.044 | +0.106 | +0.102 |
| K=5 | mean ± s.e. (3 sprinklings) | 0.052 ± 0.005 | 0.124 ± 0.015 | 0.107 ± 0.003 |
| K=7 | 0 | +0.004 | +0.065 | +0.052 |
| K=7 | 1 | +0.009 | +0.103 | +0.064 |
| K=7 | 2 | +0.002 | +0.076 | +0.076 |
| K=7 | mean ± s.e. (3 sprinklings) | 0.005 ± 0.002 | 0.081 ± 0.011 | 0.064 ± 0.007 |

The rms falls until about t = 5 to 6 and then rises. Bootstrap errors within one sprinkling are 0.012 to 0.022 on the four-window rate, whether elements or blocks are resampled. With only three sprinklings, 95% ranges are about four times the quoted s.e.: 0.12 ± 0.06 (K=5) and 0.08 ± 0.05 (K=7) for the last four windows. The very small s.e. on some entries is luck; use at least 0.01.

## 3. Attempts to explain the rise away

| test | outcome (last-four rate, range over sprinklings, K=5; K=7) |
|---|---|
| Equal numbers, 150 elements per window | same means as above, scatter 0.015. Few elements add scatter to an rms, not a rise |
| Outliers: drop the largest 5% of abs(phi) | 0.11-0.16; 0.07-0.10. Kurtosis is about 3 and the top 1% carry a normal share |
| Median of abs(phi) | 0.12-0.18; 0.06-0.10 |
| Fixed radius 0.8, 1.0, 1.5 | 0.10-0.15; 0.07-0.10 |
| Wider tubes (up to the whole diamond) | 0.12-0.16; 0.09-0.10 |
| Narrower tubes | 0.08-0.24; 0.05-0.16, noisy (22 to 59 elements in the last window) |
| Inner and outer half of the tube | both rise |
| Window start 2.0 to 3.25, width 1.0 or 1.6 | 0.06-0.16; 0.04-0.15, always positive |
| Volume weights | 0.07-0.09; 0.04-0.05. Still rises, more slowly |
| Subtract the smooth signal (own, other sprinklings', or all three; by proper time or by time) | 0.10-0.17; 0.07-0.12. Unchanged |

Weak spot: with the last window dropped and a very narrow tube (fixed radius 0.8 or less), K=7 in sprinkling 1 is flat or falls. At radius 0.3, with as few as 2 elements in a window, so does K=5. Those windows hold few elements, and wider tubes in the same sprinkling rise.

**Edges.** The field is retarded, so the top of the diamond cannot act on elements below it. The data agree: at fixed proper time from the bottom tip, elements near the upper edge have the same spread as those far from it, to about 3%. Spread also depends little on rapidity at fixed proper time (about 10% or less).

**Proper time, whole diamond (about 100,000 elements per sprinkling).** This is the strongest test, since it needs no tube. The spread is smallest near proper time 4 to 6, then rises steadily in all three sprinklings. Fitted beyond 6:

| kernel | exponential rate | power of proper time |
|---|---|---|
| K=5 | 0.122 ± 0.002 | 0.94 ± 0.02 |
| K=7 | 0.084 ± 0.003 | 0.65 ± 0.02 |

(Fit errors only; changing the starting point moves the rate by about 0.01.)

**Is it noise?** Yes. The part of the mean square shared between sprinklings is under 2% in windows 4 to 6 and consistent with zero in window 7, for both stable kernels. The rise is in the spread about the smooth signal. It is not independent element by element: neighbours share some of it (bin means vary 4 to 7 times more than independent elements would).

**Is it exponential?** Not settled. From proper time 6 an exponential fits better than a power, but from 7 the two are hard to tell apart. A power near 1 would resemble the paper's own n^(1/4) growth of the operator's noise, which is linear in proper time. So the rise need not be an instability.

**Verdict.** The rise is really there in this run, and it belongs to the noise. It is one run, one eps and three sprinklings.

## 4. The email sentence

True in substance, with one small rounding error: the range is 0.0648 to 0.1527, so it should say "0.06 to 0.15", not "0.07 to 0.15". I could not check the file name. Two other points of wording:

- "The rise is smaller without the last window" is loose. It is clearly smaller only in sprinkling 1; elsewhere it changes by 0.012 or less. Better to give the numbers: 0.05 to 0.11.
- "Close to zero for K = 7 over all seven" is right (0.002 to 0.009). For balance add K = 5: 0.04 to 0.06.

What the author could fairly object to if left out:

1. This is the scatter about the smooth signal. The smooth signal does decay, so it does not contradict the paper's stability result for the averaged operator.
2. The paper defines its measure as the central-axis signal, already puts eps = 0.03 at the edge of the onset for this size, and says long-time decay is not settled. The point is that the retarded-evolution table's "RMS amplitude" and "field amplitudes decay" could be read as covering single elements.
3. "Rate" suggests exponential growth. A power law fits nearly as well at late times.
4. "Last four windows" can look chosen after seeing the data. The answer is that the whole-diamond proper-time test shows the same rise.
5. Three sprinklings only.
6. The paper blames count fluctuations for growth at larger eps. With volume weights the rise is slower here (0.04 to 0.09) but does not vanish.

Suggested wording:

> In data/win/retard_3000_0.03_16.npz, I get your -0.08 and -0.12 for the median signal. The scatter of single elements about that signal seems to behave differently. Their rms in the same tube falls at first, then rises over the last four windows in all three sprinklings, at rates of 0.06 to 0.15 for K = 5 and K = 7 (0.05 to 0.11 without the last window). Over all seven windows it is 0.04 to 0.06 for K = 5 and close to zero for K = 7. The spread at fixed proper time from the bottom tip, over the whole diamond, rises too. This is one run with three sprinklings, and I can't tell exponential growth from a power law. It doesn't conflict with your result for the averaged operator.
