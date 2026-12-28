# Referee report: throat endings for heavy charged scalars

27 December 2026. One agent, no specialist. I derived the equations and recomputed the radii before opening the project's files. Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE, KNOWN, FALSE.

## Verdict

**Sound, with changes.** The throat mechanism and all the radii stand (about 95% confident). The step from "no throat" to "smooth solutions at every strength" doesn't follow as written. Part (ii) is FALSE for the main branch at exactly q_W, by the project's own runs.

## 1. Equations and charges

Gauge: ds2 = -h dt2 + dx2/h + R2 dOmega, real phi. From the paper's field equations:

- R'' = -2R(phi'^2 + q^2 A^2 phi^2/h^2)
- (R^2 A')' = 2 q^2 R^2 A phi^2/h
- (R^2 h')' = R^2(6 + 2A'^2 + 8q^2A^2phi^2/h - 4m^2phi^2)
- (R^2 h phi')' = R^2(m^2 - q^2A^2/h)phi

Checked by hand against charged AdS black holes. The throat has L2^2 = r^2/(1+6r^2), E^2 = (1+3r^2)/r^2, and

nu^2 = 1/4 + m^2 L2^2 - q^2 E^2 L2^4.

With X = r^2, nu^2 >= 0 becomes (6m^2 - 3q^2 + 9)X^2 + (m^2 - q^2 + 3)X + 1/4 >= 0. The leading term vanishes at q^2 = 2m^2 + 3, which is q_inf. At q = Delta it is 3(Delta^2 - 6 Delta + 3), positive only for Delta > 3 + sqrt 6. (PROVED algebra. KNOWN: 1610.03496 eq. 39, by the project's account; I didn't open that paper.) q_W = Delta is as in the paper's section III, for a vanishingly small hole.

## 2. The radii

Method: shooting in the logarithm of x, bisecting so that R neither closes nor reopens, then following the one-parameter family of throats and finding where the slow scalar mode vanishes. My own code.

| Delta | q/q_W | claimed | mine | type |
|---|---|---|---|---|
| 8 | 1.00 | 0.6215 | 0.62146 | slow mode zero |
| 8 | 1.02 | 0.7067 | 0.70674 | slow mode zero |
| 8 | 1.05 | 0.863 | **0.86213** | slow mode zero |
| 10 | 1.02 | 0.549 | 0.54890 | slow mode zero |
| 8 | 1.10 | 1.434 | 1.4344 | marginal |
| 6 | 1.00 | 1.284 | 1.2845 | marginal |

- **Counting.** Two centre values, two conditions. When both scalar modes decay, asking only that phi goes to zero leaves a continuous family of radii. The slow mode has to vanish: a scalar-free outside at throat length X fixes slow/fast ~ X^(-2nu), which goes to zero. The project has this right. (ARGUED)
- **Marginal cases.** I followed the family through nu^2 = 0 for Delta = 6 and for Delta = 8 at 1.10. The slow mode has the same sign, with no node, on the whole stretch I followed above the marginal radius, so there's no other solution on it. From below, a nodeless star with |nu| log(length) of about pi reaches the marginal radius. So these really are limits. (NUMERICAL plus ARGUED)
- **Tiny throats.** The other stable range is r < 0.111 at Delta = 8, q_W. My family stays well above it: smallest r about 0.18 at 1.2 q_W, where the limit is 0.071. (NUMERICAL, points on one family)
- **Delta = 2 at q_W.** The throats I found, r of about 1.24 and up, all have nu^2 near -0.4. None is allowed. (NUMERICAL, a scan, one charge)

## 3. The logic

**"No throat of this kind" doesn't imply "solutions carry on". FALSE as an inference.** The project already has two counterexamples:

1. Delta = 8 at q_W: the branch from the onset ends in a fold at a = 7.247, although a throat exists at that charge, on another family. K passes 3 million after the fold.
2. Delta = 2 just below q_W: no throats, yet the paper finds solutions ending with growing curvature.

**The runs above q_inf test nothing yet.** At Delta = 8 they stop at a = 10.03 (1.15 q_W) and 11.80 (1.20 q_W). The throat ending at 1.10 is at a = 15.2. A run that would end later looks the same at a = 11.8.

**"Need" isn't shown either.** Separate families weren't excluded, and one has already turned up.

**Something that helps the claim.** At very large a the middle looks flat, so I solved the flat, zero-temperature problem: a Lifshitz interior, which needs q^2 > 2m^2, joined to AdS4 with no scalar source.

- Delta = 8: solutions at 1.145, 1.15, 1.16 and 1.2 q_W. None at 1.12, 1.125, 1.13, 1.135 or 1.14. The line is 1.1388. The 1.14 case is just above it, where I'd expect a throat too long for my search.
- Delta = 10: solutions at 1.205 and 1.22 q_W, none at 1.19. The line is 1.1958.
- This also deals with a worry I raised against "need": the flat interior exists from 1.118 q_W, below q_inf, but there it doesn't join on to AdS4.
- NUMERICAL, one code, one type of interior, not refereed. It says what a very strong field could settle to. It doesn't show that a branch gets there.

**Strongest version of (iv) I'd accept**

| Part | Label |
|---|---|
| Any infinite throat with a nodeless scalar has nu^2 >= 0. In the upper stable range that forces r to infinity as q rises to q_inf | PROVED |
| No allowed throat with r above the tiny range exists for q >= q_inf | PROVED |
| The star family avoids the tiny range | NUMERICAL, at sampled charges |
| a_end goes to infinity too | ARGUED. Computed only up to 1.10 q_W (a about 15.2) |
| Followed main branches at Delta = 8, from q_W to 1.10 q_W, end at finite a | NUMERICAL (extrapolated at 1.10) |
| No horizonless family of any kind reaches every a for q < q_inf | CONJECTURE |
| Horizonless solutions exist at every a for q >= q_inf | CONJECTURE, with flat-limit support |

## 4. What it means

**Yes, (ii) makes it less important.** At the ending the scalar outside fades away and the solution meets the scalar-free hovering black hole branch. The project's own fit shows this: all settled endings lie on one curve of a against r, whatever the particle. The likely picture is one phase giving way to another, with static solutions on both sides.

**Follows, for the cases computed:** charge q_W doesn't guarantee a static *horizonless* solution at every a for heavy scalars.

**Doesn't follow:** that censorship fails, that q_W is too weak to protect it, that the weak gravity conjecture is in trouble, or that a hovering hole forms in time.

**"No curvature blows up" is too strong.** Curvature scalars stay finite. But a hovering extremal hole isn't exactly round, and 2210.02473 (eq. for gamma, spherical case) gives how fast the l = 2 distortion fades into the throat:

| r | 0.549 | 0.6215 | 0.707 | 0.862 | 1.284 | 1.434 |
|---|---|---|---|---|---|---|
| gamma, l = 2 | 0.38 | 0.32 | 0.26 | 0.17 | 0.063 | 0.045 |

Below 2, tidal forces diverge at the horizon. Below 1/2, that paper says the horizon can't even be crossed as a weak solution. All six are below 1/2. So tidal forces should grow without limit as the throat lengthens (ARGUED). "The ending is a horizon, not a blow-up" needs that caveat.

This also raises a check. The full calculation says the throat's shape settles as powers 0.57, 0.34 and 0.07 at r = 0.55, 0.71 and 1.44. The published formula gives 0.38, 0.26 and 0.045. If these are the same quantity, they should agree. Someone should find out why they don't.

**Would the authors be surprised?** Mildly. They raise hovering holes themselves:

> "This might be possible for q < q_W near the amplitude where the static solution becomes singular. If so, the weak gravity conjecture would still preserve cosmic censorship, but it might also be preserved for some q < q_W."

The new part for them would be needing this *at and above* q_W, for heavy scalars.

**Does it contradict the paper?** Not its computed results, which show full solutions for Delta = 2 only. It does disagree with a remark, "other values of n and Delta have similar conclusions", and it limits this, if "sufficient" means a smooth horizonless solution for every mass:

> "strong evidence that the weak gravity conjecture bound on the charge is both necessary and sufficient to preserve cosmic censorship for this class of examples"

It doesn't refute that sentence about censorship. The 2019 follow-up (1901.11096) also uses Delta = 2 for its full solutions.

## 5. The project's files

**Was it a prediction?** Yes, with limits.

- The git history shows the numbers committed at 09:10 and the results at 09:27. The radii at 1.00, 1.005, 1.01, 1.05 and 1.10, and those for Delta = 6 and 10, hadn't been reported before.
- The value at 1.02 was known (0.7045), and so were most ending strengths. The files say so.
- The full solutions partly existed already ("using the saved solutions first"), so the measuring agent was blind to the prediction, but not every solution was computed after it.
- It tests one calculation against another with the same equations. It confirms the matching argument, not anything about nature. "The prediction that worked" needs that said.

**Are the extrapolations fair?**

- The six settled ones: yes.
- **1.10 q_W: not quite.** The quoted 1.442 +- 0.003 misses 1.4344 by more than twice its error. The last computed r, 1.4361, is already above the limit, though a marginal throat should come up from below. Its equator is 5.6% out of round. Call it consistent to 0.6%, with the error bar too small.
- **Delta = 6:** the fit is good evidence, but the ending wasn't reached. "Seven of eight" is fairer than counting it as measured.
- "0.863" at 1.05 was read between points. The round problem gives 0.8621, so the match is better than the table says.

**Sentences to change**

| File | Now | Wording I'd accept |
|---|---|---|
| Claim (ii) | "At a_end the solution becomes a small star..." | "From 1.005 to 1.10 times q_W at Delta = 8, the branch from the onset ends in a throat. At exactly q_W that branch folds back at a = 7.247, and the throat belongs to a separate family." |
| Claim (ii) | "No curvature blows up" | "Curvature scalars stay finite. Tidal forces probably don't." |
| Claim (iv) | "So smooth horizonless solutions at every a need q >= q_inf" | "Throat endings stop at q_inf. We conjecture that this is the charge needed for horizonless solutions at every a." |
| PREDICTION-THROATS, point 2 | "Above it, solutions never end in a throat." | Keep as the frozen prediction. Add: "This doesn't show that they never end. Our runs above the line stop at 11.8, below the ending at 1.10." |
| PREDICTION-THROATS | "the large black hole rule decides whether it can always avoid ending in a throat" | Fine. Add "but not whether it ends some other way" |
| PREDICTION-THROATS | "the ending is a horizon and not a blow-up" | "the ending is a horizon where curvature scalars stay finite, though tidal forces probably grow without limit" |
| PREDICTION-THROATS | "Point 1 ... held in all eight" | "held in the seven that reached the limit. Delta = 6 was still below it at 1.257 and heading for it" |
| PREDICTION-THROATS | "0.6% off, and the throat had nearly settled" | Add "that's more than the quoted error, and the throat isn't yet round" |
| PREDICTION-THROATS | "the ending strength depends only on the throat's size" | "for this edge field, all the endings we have lie on one curve" |
| README | "Why heavy particles run out: the prediction that worked" | "Why heavy particles run out: two calculations agree" |
| README | "within about 0.1% for the six that settled, and 0.6% for the two that hadn't quite" | "within about 0.1% for the six that settled and 0.6% at 1.10. For Delta = 6 the longest throat was 2% short, and a fit lands on the predicted value" |
| README | "the weak gravity charge isn't what keeps space smooth at every strength: the larger, large black hole charge is" | "the weak gravity charge isn't enough to keep horizonless solutions going at every strength. We conjecture that the large black hole charge is" |
| README | "Nothing blows up at those endings." | "Curvature scalars stay finite at those endings." |
| README | "With enough extra charge, they don't end: holds as far as we looked" | Add "which wasn't far enough to tell" |
| README | "Seen from outside ... looks like a small charged black hole" | Fine |
| PRIOR-WORK-THROATS, (c) | "The planar condition decides whether smooth solutions exist at every strength" | "may decide" |
| heavy/repeat | "The curvature at the bottom tends to a constant." | Fine as it stands |

## 6. The one extra calculation

Follow Delta = 8 at 1.16 or 1.20 q_W well past a = 15.2, to 25 or more. Watch whether the throat stops lengthening and the middle settles to the flat condensate. If it does, (iv) becomes strong. If it folds or ends, (iv) is broken. Second choice: build the scalar-free hovering hole at zero temperature and check that a(r) matches the curve of endings.

## Not checked

I didn't rerun the two-variable calculations, build the hovering hole, test stability or follow anything through time. I didn't open 1610.03496 or repeat the literature search.

## Code

star.py, zero2.py, follow.py, followA.py, root.py (radii); scan.py, small.py (searches); planar.py, planar3.py (flat limit).
