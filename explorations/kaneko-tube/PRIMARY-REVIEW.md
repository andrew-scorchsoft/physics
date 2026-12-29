# Independent P52 replay
OpenAI Codex, internal numerical replay on 29 December 2026.

I reduced the raw 1329000–1329017 archives with blind.py at ε=.03, nₖ=4200, count weights, six layers, original prescribed layer. All 18 expected seeds were present, all shape and input checks passed and the exact raw windows contained no zero fields. The script uses the release bin convention and predecessor K,H,A definitions. I had seen score.py in a previous review. This replay ran independently of project code. I then compared its results with score.txt.

* **Primary P52.1 passed** with 18/18 paired reversals, above the 14 threshold. All W1–3 raw RMS log slopes are negative (mean -0.125914682, range -0.163362242 to -0.098662759). Every W5–7 slope exceeds +.05 (mean +0.136649115, range +0.092313394 to +0.166357040). One-sided exact binomial p=1/262144=0.000003814697265625 under the 0.5 benchmark. One-sided 95% exact lower bound 0.846682446. This is the only confirmatory test.
* **P52.2 signs passed** exactly on threshold, 4/6 trios. Every trio has K W1–3 negative and K W5–8 positive. Omitting W8, W5–7 signs are +,+,−,+,−,+ in seed order. Trios starting 1329006 and 1329012 have W5–7 slopes −0.370193974 and −0.182464838. Exact one-sided p=0.34375 under the 0.5 benchmark, lower 95% bound 0.271338373. This does not reject even odds.
* **P52.2 gap passed**. Across W1–7 the mean trio signed K slope is -0.125683356, the mean A slope is +0.042491581 and A−K is +0.168174936579, exceeding +.06. All six gaps are positive.
* **P52.3 passed**. The mean W7 log ratio of K/A at 4200 to K/A on the same clouds restricted to 3000 is -0.527740129097, below −.20. Five of six changes are negative. The geometric ratio is 0.589937. Raw W7 occupancy totals are 8816 versus 2972. This is a paired aperture comparison.

All 116 displayed decimal readings checked against score.txt agree to its precision (maximum absolute difference 4.966e-10). All run counts, nested counts, flags, exact p-values and both one-sided confidence limits agree. The two reductions use the same synthetic fields.

The separate descriptive .03 analytic-volume check pooled over all 18 has every observed amplitude above its forecast, maximum relative error 5.2123% over W1–7 and 1.8145% at W8. Minima W3 and W4 fit the ranges but W8/W3 ratios 1.720148 and 1.393084 do not meet the .05 shape cutoffs. This does not affect P52 or the .05 holdout.
