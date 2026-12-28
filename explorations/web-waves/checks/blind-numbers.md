# Blind numerical check of the "web waves" rule

Date: 28 December 2026. Written by an agent that was given the rule and the question, but not the builder's report, code or other checks. Everything above "Comparison" was frozen before those were opened.

How it was checked: by computer, with two independent methods for every strength (exact integrals, and direct sprinkling with the order read off the points). No specialist has read it.

Two disclosures. While reading my own background output I used too wide a wildcard and saw the start of some other agents' logs: coordinator chat and lists of tool names, nothing about this rule or its numbers. I also saw the names, not the contents, of files in this folder.

## Short answers (all NUMERICAL)

| ray to z | link rule | this rule |
|---|---|---|
| 0.5 | 0.97797 | **0.99992** |
| 1 | 0.92554 | **0.99782** |
| 2 | 0.80054 | **0.97248** |
| 3 | 0.69162 | **0.92067** |
| 5 | 0.53696 | **0.79758** |

These are for our universe (Omega_m = 0.315, radiation in, flat), y today, in the limit of high density. 1 is right. The integrals are good to all digits shown. Direct sprinkling agrees, to 0.2-0.5% for this rule and under 0.1% for the link rule.

- Flat space and de Sitter space: both rules give 1, to 8 digits.
- The window (n0, n1) makes no difference in the high-density limit. This is exact, not numerical: see step 5.
- Strength at z = 2 is 2.75% low however fine the web is. It can never be within 1%.
- The price is noise. For smooth sources the web-to-web scatter is about 13 to 22 times that of the link rule at high density with n0=40, n1=80.

## What has to be computed

1. **Goal.** The true retarded function near the cone is delta(sigma)/(2 pi a_x a_y), with sigma = (d eta)^2 - r^2 in conformal coordinates. A rule gives K(x,y). So

   strength = 2 pi a_x a_y x integral d sigma <K>, along a fixed ray.

2. **Points in the interval.** Causal order is that of flat space, so the interval is a flat diamond holding points with density rho a^4. Its count has mean rho c sigma^2 A, with c = pi/24. When the diamond is thin (sigma small), it hugs the ray. Let u be the fraction of conformal time along the ray. The flat volume is spread over u with weight 6u(1-u), so A = integral 6u(1-u) a(u)^4 du.

3. **Link rule.** The integral over sigma of exp(-rho c A sigma^2) gives **strength = a_x a_y / sqrt(A)**. In flat space it is 1.

4. **Window normalisation.** The integral over sigma of the chance of exactly n points, compared with n = 0, is Gamma(n+1/2)/(n! sqrt(pi)). That is what N sums to 1.

5. **The q's.** Given n, the points are independent, with density a^4. For one point z, the other n-1 fall before or after it with chances v- and v+, so the mean of C(d-,j)C(d+,k) is (n-1)!/(j! k! (n-1-j-k)!) times the mean of v-^j v+^k. The factor with n in it is the same in flat space, so it cancels. **The mean of q_jk does not depend on n, so the window drops out.**
   - Flat values: mean of v-^j v+^k = 6 B(2j+2, 2k+2) B(2j+1, 2k+1)/(j+k+1). For j=1, k=0 this is 1/20, the known 4D ordering fraction.
   - Curved: a sub-interval from x to z has volume e^2 I-(u), where e is its own thickness. The integral over e and the sideways directions is the same as in flat space. With W(u) = u(1-u)a^4, I-(u) = u^2 integral s(1-s) a(us)^4 ds, and I+ the same from the other end,

     q_jk = X_jk / X_jk(flat), where X_jk = integral W (I-^j I+^k + I-^k I+^j)/2 du / (integral W du)^(j+k+1).

   So strength of this rule = (link strength) x [9251/192 - (2217/16)q10 + (3795/28)q20 - (19305/448)q30 - (715/672)q22]. The coefficients add to 1.

6. **Plane wave, tidal matrix diag(k^2, -k^2), ray length 1.** The true amplitude is sqrt[(k/sin k)(k/sinh k)]/(2 pi). The same formulas hold with W(u) = sqrt[sin ku sin k(1-u) sinh ku sinh k(1-u)/(sin k sinh k)]/k, and I-(u) the integral of the same thing over a ray of length u.

7. **Finite thickness.** I keep the whole diamond and integrate over sigma. "At fixed ray" is then ambiguous: as sigma grows, either x moves earlier (r), or x comes closer (t), or y moves later (y). All three have the same thin limit, but different corrections at order thickness squared. I give all three. The wave tail, which is of the same order, is left out.

## 1 and 2. Strengths, integrals against sprinkling (40-80 unless stated)

| case | link, exact | link, sprinkled | rule, exact | rule, sprinkled |
|---|---|---|---|---|
| flat | 1 | 0.9991 ± 0.0009 | 1 | 0.9990 ± 0.0042 |
| de Sitter z=2 | 1 | 1.0011 ± 0.0009 | 1 | 0.9980 ± 0.0042 |
| ours z=0.5 | 0.97797 | 0.9775 ± 0.0008 | 0.99992 | 1.0041 ± 0.0041 |
| ours z=1 | 0.92554 | 0.9259 ± 0.0008 | 0.99782 | 0.9929 ± 0.0038 |
| ours z=2 | 0.80054 | 0.8007 ± 0.0007 | 0.97248 | 0.9692 ± 0.0033 |
| ours z=3 | 0.69162 | 0.6918 ± 0.0006 | 0.92067 | 0.9236 ± 0.0028 |
| ours z=5 | 0.53696 | 0.5370 ± 0.0005 | 0.79758 | 0.7932 ± 0.0022 |
| ours z=1, window 20-40 | 0.92554 | 0.9258 ± 0.0008 | 0.99782 | 0.9991 ± 0.0077 |
| ours z=2, window 20-40 | 0.80054 | 0.8005 ± 0.0007 | 0.97248 | 0.9602 ± 0.0066 |
| ours z=5, window 20-40 (two seeds) | 0.53696 | 0.5373 ± 0.0003 | 0.79758 | 0.7942 ± 0.0030 |

The first seed at z=5, 20-40 came out 2.8 sigma low (0.7855 ± 0.0043), so I ran a second (0.8029 ± 0.0043) and checked each q separately at fixed n = 20, 30 and 60. Nothing is biased: at n=60 each q agrees to 0.1% or better.

de Sitter at z = 0.5, 1, 2, 3 and 5 is 1.00000000 for both rules by the integrals.

Where the limit crosses round numbers: the rule is 1% low at z = 1.47, 3% low at z = 2.06 and 5% low at z = 2.48.

## 3. Thickness

T0 is the flat duration of an interval holding 60 points, T0 = (24 x 60 / (pi rho))^(1/4), in units of c/H0 (14.5 billion years). The largest T0 at which the 40-80 rule stays inside the limit:

| z | within | x earlier (r) | x closer (t) | y later (y) |
|---|---|---|---|---|
| 1 | 1% | 0.223 | 0.095 | **0.059** |
| 1 | 3% | 0.345 | 0.178 | **0.113** |
| 2 | 1% | never | never | never |
| 2 | 3% | 0.085 | 0.057 | **0.035** |

Taking the strictest: z = 1 needs T0 below about 0.06 (0.9 billion years) for 1% and 0.11 (1.6 billion) for 3%. z = 2 needs 0.035 (0.5 billion) for 3%. The error grows as T0 squared: strength is about 0.9978 - (0.1, 0.9 or 2.3) T0^2 at z = 1, and 0.9725 - (0.3, 0.7 or 2.0) T0^2 at z = 2.

Direct sprinkling of thick intervals agrees:

| case | rule, integral | rule, sprinkled |
|---|---|---|
| z=1, T0=0.3, r | 0.9797 | 0.9841 ± 0.0046 |
| z=1, T0=0.3, t | 0.9166 | 0.9171 ± 0.0049 |
| z=2, T0=0.4, r | 0.9021 | 0.8992 ± 0.0037 |
| z=2, T0=0.4, r, window 20-40 | 0.9264 | 0.9267 ± 0.0077 |

At any sane density T0 is tiny and only the thin limit matters. In flat space thickness costs nothing. In de Sitter space the rule does drift below 1 when thick: at z = 1 and T0 = 0.1 it is 0.979 to 0.993, while the link rule stays within 0.1%.

## 4. Window and Omega_m

Window: no effect in the thin limit. At fixed density, wider windows use thicker intervals and lose more. At z = 2 and T0 = 0.2 (r): 0.966 for 10-20, 0.962 for 20-40, 0.958 for 40-80, 0.951 for 80-160.

| Omega_m | z=0.5 | z=1 | z=2 | z=3 | z=5 |
|---|---|---|---|---|---|
| 0.25 | 0.99994 | 0.99826 | 0.97609 | 0.92807 | 0.80917 |
| 0.30 | 0.99992 | 0.99792 | 0.97326 | 0.92224 | 0.80000 |
| 0.315 | 0.99992 | 0.99782 | 0.97248 | 0.92067 | 0.79758 |
| 0.35 | 0.99991 | 0.99759 | 0.97075 | 0.91726 | 0.79239 |

Leaving radiation out changes the rule by 0.0001 at most. For an all-matter universe it gives 0.99969, 0.99436, 0.95197, 0.88379, 0.74533.

## 5. Noise on real webs (flat space)

Whole webs were sprinkled in the past of y. Every pair's interval was found from the causal order, the rule worked out from it, and the field at y summed. Flat space has no other scale, so for a source that stretches with the duration T, only rho T^4 matters: 16 times the density is the same as twice the duration. T below is in units of T0. T from 2 to 16 is a factor of 4096 in density, or 8 in duration. Window 40-80.

Smooth pulse from all sides, sin^2(pi t/T):

| T/T0 | rho T^4 | webs | mean, rule/link | scatter/mean, link | scatter/mean, rule | scatter ratio |
|---|---|---|---|---|---|---|
| 2 | 7.3e3 | 6000 | 0.42 ± 0.01 | 0.098 | 0.87 ± 0.03 | 9.0 ± 0.3 |
| 2.83 | 2.9e4 | 5000 | 0.69 ± 0.02 | 0.072 | 1.14 ± 0.05 | 15.9 ± 0.6 |
| 4 | 1.2e5 | 4000 | 0.82 ± 0.02 | 0.052 | 1.05 ± 0.04 | 20.3 ± 0.7 |
| 5.66 | 4.7e5 | 3000 | 0.96 ± 0.01 | 0.035 | 0.71 ± 0.03 | 20.0 ± 0.7 |
| 8 | 1.9e6 | 1600 | 0.96 ± 0.01 | 0.027 | 0.58 ± 0.02 | 21.6 ± 0.8 |
| 11.3 | 7.5e6 | 350 | 1.02 ± 0.02 | 0.018 | 0.39 ± 0.03 | 21.8 ± 1.4 |
| 16 | 3.0e7 | 160 | 1.02 ± 0.02 | 0.012 | 0.28 ± 0.02 | 22.4 ± 1.6 |

Other sources, scatter ratio (rule/link):

| T/T0 | patch on the cone, width T/10 | patch of fixed width 0.8 T0 | four oscillations in T | fixed period 4 T0 |
|---|---|---|---|---|
| 2 | 1.54 ± 0.04 | 10.5 ± 0.3 | 2.61 ± 0.04 | 15.9 ± 0.5 |
| 4 | 9.1 ± 0.3 | 14.9 ± 0.6 | 3.70 ± 0.07 | 19.8 ± 0.7 |
| 8 | 12.9 ± 0.6 | 12.9 ± 0.6 | 3.59 ± 0.09 | 6.4 ± 0.2 |
| 16 | 14.8 ± 1.1 | 10.6 ± 1.0 | 3.37 ± 0.24 | 3.4 ± 0.2 |

What this says:
- The ratio climbs while T is only a few T0, because the rule's intervals barely fit. After that it levels off. For a smooth pulse it goes from 20.3 ± 0.7 to 21.6 ± 0.8 over 16 times the density (T/T0 = 4 to 8), and to 22.4 ± 1.6 over 256 times (4 times the duration).
- So the rule's scatter does fall as the web gets finer, like the link rule's, as rho^(-1/4). It is just about 20 times bigger. For the pulse it is about 4.5 T0/T of the mean at T = 8 to 16.
- For a source that wiggles, the ratio is about 3.5. That matches pairs acting independently: sqrt(N(1 + 5.6^2)) = 3.3, with N = 0.338 and 5.6 the spread of F/N from one interval to the next. The extra factor of 4 to 6 for smooth sources comes from neighbouring pairs sharing points, so their errors add up.
- The noise comes from the q terms. With every q set to 1, the ratio is 0.3 to 0.6, quieter than the link rule.
- A lower window is noisier. For 20-40 on the same webs' density the pulse ratio is 25.0 ± 0.9 at T/T0 = 4 and 31 ± 3 at 8.
- Errors are from resampling the webs. The rule's field has long tails, so treat the last two rows as good to 10-15%.

## 6. Plane wave, ray length 1

| k | link, exact | link, sprinkled | rule, exact | rule 40-80, sprinkled | rule 20-40, sprinkled |
|---|---|---|---|---|---|
| 1.0 | 0.99245 | 0.9933 ± 0.0008 | **1.00008** | 1.0081 ± 0.0041 | 0.9869 ± 0.0083 |
| 1.8 | 0.91968 | 0.9191 ± 0.0008 | **1.01040** | 1.0116 ± 0.0038 | 1.0083 ± 0.0075 |

## What would change these numbers

- "Strength" compares pulses integrated across the cone. It says nothing about the shape of the pulse, or about the tail inside the cone.
- The thickness limits depend on how "at fixed ray" is read. The thin limit does not.
- The noise was measured in flat space only.

Scripts: `blind-thin.py` (exact integrals), `blind-thick.py` and `blind-limits.py` (thickness), `blind-mc.c`, `blind-mcrun.py` and `blind-qcheck.c` (sprinkled intervals), `blind-webs.c` and `blind-webs-analyse.py` (webs). Outputs have the same names, ending `.txt`. Run them in a scratch copy: compile the C with `gcc -O3 -march=native -ffast-math X.c -lm` (webs without `-ffast-math`).

---

# Comparison with the builder's report

Added after the numbers above were frozen (sha256 of the frozen file starts `e67320b2`). Nothing above this line has been changed. Extra runs made for this section are in `blind-after.txt`, from `blind-after.py` and `blind-webs.c`.

## Where I disagree, or would word it differently

1. **The noise range leaves out the window, and the window matters.** The report says the scatter is "14 to 22 times the plain rule's". Its flat-space rows are for windows of 80-320 points and its expanding rows for 40-160, going by `scatter.py` and `analyse.py`. The report doesn't say so. The ratio depends strongly on the window:

   | window | ratio, spread-out source, flat space, T/T0 about 7 to 8 |
   |---|---|
   | 20-40 | 31 ± 3 |
   | 40-80 | 22 ± 1 |
   | 80-320 | 14 ± 1 |

   So "14 to 22" isn't a property of the rule. It holds for the windows they chose.
2. **"Doesn't grow" is only true once the web is dense enough.** With a 40-80 window I see the ratio climb from 9 to 20 between T/T0 = 2 and 4, and only then level off. The report's proof is about high density, so this isn't a contradiction, but the plain sentence at the top hides it.
3. **The ratio also depends on the source.** It is about 3.5 for a source with several oscillations, 13-15 for a patch and 20-22 for a smooth pulse from all sides (window 40-80). The report covers only an even source and its far eighth, so it is missing the better news for short waves.
4. **One of their noise numbers looks low.** For the link rule in flat space at density 2.5e5 they have 0.0294 ± 0.0018. I get 0.0364 ± 0.0012, about 3 sigma apart. Theirs also sits off their own density^(-1/4) line, which suggests 0.034 there. Their run had 120 webs. It makes their first ratio 16.3 where I get 12.2 ± 0.6. The other two densities agree.
5. **The thickness needed isn't stated.** The report says thick intervals are worse and gives two thicknesses. The useful limits are in part 3 above. In de Sitter space the rule also drifts when intervals are thick, more than the link rule does. The report says "at high density", so it isn't wrong.

## Where I agree

| quantity | builder | blind |
|---|---|---|
| This rule, z = 0.5, 1, 2, 3, 5 | 0.9999, 0.9978, 0.9725, 0.9207, 0.7976 | 0.99992, 0.99782, 0.97248, 0.92067, 0.79758 |
| Links, same z | 0.9780, 0.9255, 0.8005, 0.6916, 0.5370 | 0.97797, 0.92554, 0.80054, 0.69162, 0.53696 |
| Flat and de Sitter space, thin limit | 1, any window | 1, any window |
| Plane wave k = 1.0, 1.8 | 1.0001, 1.0104 | 1.00008, 1.01040 |
| Plane wave k = 2.3 (run afterwards) | 1.0915 | 1.09153 |
| Thick, z = 1, s^2/D^2 = 0.003 and 0.03 (run afterwards) | 0.9978, 0.9890 (± 0.0014) | 0.9968, 0.9876 |
| Thick, z = 2, same (run afterwards) | 0.9702, 0.9548 (± 0.0012) | 0.9707, 0.9548 |
| Noise ratio, flat, 80-320, density 1e6 and 4e6 (run afterwards) | 14.0, 15.2 (about ± 1.3) | 14.1 ± 1.0, 14.8 ± 1.1 |
| Noise falls as density^(-1/4) for both rules | yes | yes, once T/T0 is above about 4 |

The formula for the strength, derived separately, gives the same numbers to every digit the report prints. So the headline is confirmed: **0.2% low at z = 1 and 2.75% low at z = 2, at high density.** The 3% limit at z = 2 is met only narrowly, and only if intervals are thin: T0 below 0.035 to 0.085 in units of c/H0, depending on how the ray is held fixed.

## Not checked

The proofs in PROOF.md, the T2, T4 and T6 rules, the whole webs in an expanding universe, and the literature search.
