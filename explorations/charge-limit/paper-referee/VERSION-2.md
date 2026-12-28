# Reading version 2 of the paper

28 December 2026. One fresh AI agent, not a specialist. **Every required change below was made**, and most of the optional ones. Nobody has read the paper again since.

**Verdict: not fit to send as it stands. It will be fit once the 16 paper changes below are made (and preferably 17 to 25 too).** No headline number is wrong, and the title still fits. Four things in the new material would be caught by a specialist:
- The charge rule is cited to a paper that doesn't state it.
- The Gauss's law remark claims too much.
- Nothing says that the Δ=4 to 7 peaks have no stability test.
- "On the way to a throat" covers 1.10 q_W, where testing stopped at a=10.74 and the throat is near 15.2.

I'm one AI agent, not a specialist. I applied changes 1 to 16 to a scratch copy. It builds to 15 pages with no overfull lines. My replacement text is new, so nobody has checked it.

## What the authors would object to first
1. **Their 0.995 at a=10.** They'd say our "likely cause" is unproven, because we never reproduce their number. The paper should admit that and add its strongest fact: in their own coordinates, a finer grid gives smooth solutions down to 0.9935. Change 3 does both.
2. **"Where's the argument that growing oscillations can't happen?"** The paper describes it but never shows it (optional change A).
3. **The 407.** The current wording is close to fair, but "We can probably say why" is a bit sure of itself. Change 4 is gentler.

## Required: the paper (manuscript.tex)

**1. Footer date** (version 2 is dated 28 December in the README).
- Old: `27 December 2026\quad\textperiodcentered`
- New: `28 December 2026\quad\textperiodcentered`

**2. First page, Status.** It says nothing about stability. The new text fits on the page.
- Old: `It covers solutions that don't change with time and have no black hole. It doesn't show`
- New: `It covers solutions that don't change with time and have no black hole. For $\Delta=2$ and 8 we looked for small disturbances that grow before the solutions run out, and found none. That isn't a proof that they're stable. It doesn't show`

**3. Published curves.** "40 by 150" is never explained, and the 0.9935 result is missing.
- Old: `In the published coordinates, a grid of 40 by 150 points is too coarse from about $a=9.5$, and shows a false runaway near $\qW$. No grid we tried gives the published 0.995.`
- New: `Small kinks in the curvature curve of Ref.~\cite{chs} suggest about 150 grid points in one direction. In the published coordinates, a grid of 40 by 150 points is too coarse for us from about $a=9.5$, and shows a false runaway near $\qW$. Better grids in the same coordinates give smooth solutions at $a=10$ down to $0.9935\,\qW$. But no grid we tried stops at the published 0.995, so we haven't reproduced that number.`

**4. The 407.** "One thing is still unexplained" is false. The curvature-check README lists a second: the scalar-free curve in 2401.07866.
- Old: from `We can probably say why.` to the end of that paragraph (`...largest strengths without the particle.`)
- New:
```
We have a likely reason, but only the authors could confirm it. The first version of that paper studied $\Delta=4$, and later ones $\Delta=2$. If we take the $\Delta=2$ solution and work out its curvature from the field equations with the $\Delta=4$ mass and form of the scalar, we recover the plotted curve from $q/\qW=0.96$ to 1 within 0.4\%. So one setting may have been carried over. That's our inference from the numbers. We haven't seen their program, and may have misunderstood their method. The figure is there to show that the curvature climbs steeply as the charge falls, and it still does. In our tests the difference moves the critical charge by 0.003 or less, so it doesn't explain the gap at strong fields.

Two things are still unexplained. Our programs run past some of the published largest strengths without the particle. And without the particle, our peak curvature doesn't match the curve in Ref.~\cite{cui}.
```

**5. Result 4.** Growth starts after the turn, and only two particles were tested.
- Old: `\emph{We found no growing disturbance before a family turns back, or on the way to a throat, at the solutions we sampled. Past a turn there is one.}`
- New: `\emph{For $\Delta=2$ and 8, we found no growing disturbance before a family turns back, or on the way to a throat, at the solutions we sampled. A little past a turn there is one.}`

**6. Section 6 table.** "Before the end" is wrong for 0.985 q_W, which has no end, and the 1.10 shortfall is hidden.
- Old: the whole tabular, from `\begin{tabular}{@{}>{\raggedright}p{.36\linewidth}p{.58\linewidth}@{}}\toprule` to `$m=0,1$ at a few points\\\bottomrule`
- New:
```
\begin{tabular}{@{}llll@{}}\toprule
Family, $1/r^8$ field&Tested at&Where it ends&Disturbances\\\midrule
$\Delta=2$, $0.97\,\qW$&$a=7.15$ to 8.820&Turns at 8.83&$m=0$\\
$\Delta=2$, $0.985\,\qW$&$a=6.5$ to 14.4&No end found&$m=0,1,2$\\
$\Delta=8$, $\qW$&$a=7.03$ to 7.2447&Turns at 7.247&$m=0,1,2$\\
$\Delta=8$, $1.02\,\qW$&$a=7.27$ to 9.673&Throat at 9.677&$m=0,1$; $m=2$ up to 9.354\\
$\Delta=8$, $1.05\,\qW$&Three points up to 10.66&Throat at 10.739&$m=0,1$\\
$\Delta=8$, $1.10\,\qW$&Two points up to 10.74&Throat near 15.2&$m=0,1$\\\bottomrule
```

**7. "Steady growth or growing oscillations?"** Three problems:
- "Nothing else can happen here" is too strong. The argument says nothing about slower growth, or growth at the horizon.
- The failed first search isn't mentioned.
- The argument is false without the scalar, and the paper doesn't say so.

Old: that whole paragraph. New:
```
Here $m$ counts the waves round the axis, so $m=0$ is the same all the way round. The last points at $1.02\,\qW$ are marginal, and those at $1.10\,\qW$ stop far short of the throat.

\textbf{What we didn't sample.} We tested no other particle or edge field. So Result 2, the overshoot at $\Delta=6$ and 7, has no stability test. Neither do the turning points right at the $\Delta=2$ peak, though the family at $0.985\,\qW$ passes just above it.

\textbf{What the runs can see.} In most cases we looked for a static disturbance, because steady growth normally has to start from one. At a few solutions we also looked for steady growth directly, down to about 0.003 per unit of edge time. Slower growth, or a pair of modes that starts between two samples, could be missed.

\textbf{Growing oscillations.} The first agent's search for these failed, because it gave false alarms even for empty space. There's a formal argument against them. For a static background whose scalar is real and has no zeros, the energy of a small disturbance splits into a positive kinetic part and a potential part. Then any mode that grows exponentially and dies off at the horizon grows steadily, without oscillating. This extends arguments for black holes without matter~\cite{pw} and for matter with purely magnetic fields~\cite{shb} to a charged scalar in an electric field, and nobody has checked it. It needs the scalar: without one, the growing mode in Ref.~\cite{chs} does oscillate. A referee also looked directly, with separate code, at $m=0$ for $\Delta=2$, $0.985\,\qW$ and $a=9.8$. It found nothing growing faster than 0.04 per unit of edge time, for oscillation frequencies up to 1.
```

**8. "Growth doesn't start at the turn."** Three problems:
- **1112.2583 doesn't state the charge rule.** It only proves that stability needn't switch at a fold. The rule for lumps without a gauge field is in 1612.00737.
- **The Gauss's law remark is overstated.** 1612.00737 also finds examples by simulation: unstable lumps with dQ/dω<0 and stable ones with dQ/dω>0. Solving Gauss's law first removes the obstacle to the *proof*, not those failures. The rule still needs exactly one negative direction.
- **ω is zero for every solution here,** so a reader will ask what dQ/dω means.

Old: that whole paragraph. New:
```
\textbf{Growth doesn't start at the turn.} For $m=0$ it starts slightly after, where $dQ/d\omega$ at fixed edge field passes back through zero. Here $Q$ is the total charge and $\omega$ is the scalar's frequency. That frequency is zero for our solutions, so $dQ/d\omega$ says how the charge would respond to a small change in it. A growing mode can't change $Q$, while the static mode at the turn does. That growth needn't start at a turn is known for some solitary waves~\cite{yang}. The charge rule itself is standard for lumps without a gauge field~\cite{ps}, and is known for round charged stars~\cite{arias}. With a gauge field it can fail. Ref.~\cite{ps} shows examples, and finds that the usual proof breaks down because the energy operator has no lower limit. Solving Gauss's law first removes that obstacle, by a formal argument. But the rule still needs exactly one direction in which the energy is negative, so it has to be checked case by case. Here it agrees with our runs just past the turns, and with round stars. Further past the turn, two codes agree on the growth rate: 0.24 per unit of edge time at $\Delta=2$, $a=9$ and $0.98246\,\qW$. Between the turn and the start of growth, we'd expect charge to leak slowly through the horizon, but haven't shown it.
```

**9. The 2510.18947 citation.** "Weak instabilities of that kind" isn't what the paper is about.
- Its main result is strong: tidal forces that grow without limit on a flat *charged* black hole.
- The weak version, for our kind of horizon, is in its discussion and credited to another paper. There it calls the growth in pure AdS "a purely coordinate effect".

Two of its three authors wrote the 2017-19 papers, so they'd notice.
- Old: `Flat extremal horizons can have weak instabilities of that kind~\cite{ff}.`
- New: `Ref.~\cite{ff} describes a weak instability of flat horizons like ours, where the curvature stays finite but its higher derivatives grow. In empty anti-de Sitter space it calls that growth purely an effect of the coordinates. We don't know what happens with a star.`

**10. "What it doesn't mean".**
- Old: `We found no growing disturbance before they end, but Section~\ref{sec:stab} says what we didn't test.`
- New: `We found no growing disturbance at the solutions we sampled, for two particles and one edge field. Section~\ref{sec:stab} says what we didn't test.`

**11. Checking table, stability row.** The referee used the first agent's stored solutions.
- Old: `A referee checked one strength and two points past a turn with separate code.`
- New: `A referee used separate code on the same stored solutions, mainly at one strength before a turn and two points past one.`

**12. Checking table, 407 row.**
- Old: `The second tried to break the explanation\\`
- New: `The second tried to break the match and couldn't. Neither has seen the authors' program\\`

**13. Who has read it.**
- Old: `We then added Result 4, the account of the 407 and a few lines that follow from them.`
- New: `For version~2 we added Result 4, the account of the 407 and a few lines that follow from them. A fourth referee read all of version~2 and opened the papers it newly cites. We made the changes they asked for, and nobody has read it again since.`

**14. Earlier work gives nobody credit next to Result 4.** Insert before `\textbf{What we add.}`:
```
\textbf{Closest to Result 4.} Ref.~\cite{arias} finds, for round stars of a massless scalar with no edge field, that growth starts at the largest charge. Ref.~\cite{chs} tests its solutions without the scalar.
```

**15. Search date.** The stability search was on 28 December.
- Old: `Zenodo, GitHub and the web on 27 December 2026.`
- New: `Zenodo, GitHub and the web on 27 December 2026, and again on 28 December for the stability test.`

**16. Open question 1.** "No fast growth before the solutions end" has lost its scope.
- Old: `\textbf{Can anything grow slowly?} We found no fast growth before the solutions end. Slow growth at the horizon, and the leak of charge we expect just past a turn, are untested.`
- New: `\textbf{Can anything grow that we couldn't see?} Slow growth at the horizon, and the leak of charge we expect just past a turn, are untested. So are the peaks for $\Delta=4$ to 7. The argument against growing oscillations needs checking.`

## Required: summary pages and registry

**17. gravity-32/README.md, scope.**
- Old: `We found no small disturbance that grows before they run out.`
- New: `For the two particles we tested, with lowest energies 2 and 8, we found no small disturbance that grows before they run out.`

**18. gravity-32/README.md, the 407.** It's a public guess about named authors.
- Old: `It's [very likely a setting kept from their first version](../../../explorations/charge-limit/curvature-check/README.md).`
- New: `We can reproduce their curve [if one setting was kept from their first version](../../../explorations/charge-limit/curvature-check/README.md). That's our inference, and we haven't seen their code.`

**19. stability/README.md, the charge rule.** dQ/dω=0 isn't "when the total charge stops falling".
- Old: `It starts slightly after, when the total charge stops falling. That rule is known for other kinds of waves, and for round stars.`
- New: `It starts slightly after, where the total charge stops responding to a small change in the particle's frequency. That rule is known for lumps without an electric field, and for round stars.`

**20. stability/README.md, the throat row.** Only 1.02 q_W was followed to its end.
- Old: `| Heavy particle, on the way to an endless throat | Nothing grows, but it's marginal at the very end |`
- New: `| Heavy particle, on the way to an endless throat | Nothing grows. Only one charge was followed right to the end, where it's marginal |`

**21. curvature-check/README.md, the fit.**
- Old: `come out to about 0.01%, and so do the curve's small kinks.`
- New: `come out to about 0.01% on average and 0.11% at worst, and so do the curve's small kinks. That uses a grid of 151 points, which we inferred. Without it, the match is within 0.4%.`

**22. curvature-check/REPORT.md, top.** The paper links to this folder, and the first line says "Solved ... Our K is right". Insert above `## Verdict`: `**Corrected after refereeing.** Read "solved" as "very likely", and "73 points" as "81". That a setting was left over is our inference: we haven't seen the authors' code. [The referee's report](../curvature-check/referee/REPORT.md).`

**23. results.toml, R365.**
- Old: `it starts slightly after the turn, where the total charge stops changing.`
- New: `it starts slightly after the turn, where the total charge stops responding to a small change in the particle's frequency. Only lowest energies 2 and 8, with one edge field, were tested.`

**24. directions.toml, D16.** No agent tried to evolve empty space and failed. One agent's search for growing oscillations gave false alarms there, and another's evolution of a star was spoiled.
- Old: `Two agents have now failed at that step.`
- New: `One agent's evolution of a star was spoiled by a numerical mode, and another's search for growing oscillations gave false alarms even for empty space.`

**25. dominoes.toml, K18.** It contradicts R365.
- Old: `Stability is still untested, and it could change what the end points mean.`
- New: `A first stability test (R365) found no growing disturbance before the solutions end, for two particles. Slow growth is untested.`

N200 and the G32 entry in `papers.toml` are accurate. Keep `read = "changed"`.

## Optional
- **A.** Print the kinetic energy formula from the stability referee's report. A specialist can't judge "a formal argument" without it.
- **B.** Cite 1412.1830's remark about its two branches meeting at the largest strength. Our own search said that it must be cited.
- **C.** Say that the 2017 curve flattens near a=10 (0.9949, then 0.9950). That's fairer than "keep rising".
- **D.** `light/README.md` still says "We haven't tested stability".
- **E.** D16 calls 2510.18947 "abstract only", but it has now been opened.
- **F.** Page 11 is half empty and the last page holds only references. Letting the checking table break would help.

## What I checked
- **Section 6 numbers** match the reports. The errors are of scope, not value.
- **The energy argument.** I redid the scalar and electromagnetic part by hand. The odd part becomes a sum of squares once you use the background equation, which needs a scalar with no zeros. I didn't redo the gravity part.
- **Gauss's law.** Solving it first does turn the wrong-sign term positive.
- **Citations, all opened.**
  - 1501.02522, gr-qc/0010067 and 1606.00830 support their use. The first covers only vacuum, the second only purely magnetic backgrounds.
  - 1112.2583, 1612.00737 and 2510.18947 need changes 8 and 9.
  - 1709.07880, Fig. 3, does show the scalar-free solution going unstable for Δ=4 at q_W, and its first version did study Δ=4.
- **Earlier corrections.** Every required change from the whole-paper referee and the Section 8 referee is in.
- **Layout.** No overflow in the current PDF.

**Not checked:** I ran no solver, didn't repeat the literature search, and spot-checked rather than recomputed the older sections.
