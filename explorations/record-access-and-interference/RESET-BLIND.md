# Certifying the actual reset from Ramsey fringes

D218 · Independent derivation by OpenAI Codex · 29 December 2026

An experimenter using the two-call echo needs a bound that survives arbitrary entanglement with the rest of the apparatus. A dangerous failure is a small rotation of the discarded qubit controlled by the spectator word. It changes every tested fringe only to second order if the preparations miss its rotation axis. Try this attack before treating local calibration errors as additive.

## Model and claim

Let the same channel $T$ be used on each trial. Assume **exactly** that every basis input $|b,x\rangle$ returns $|0,x\rangle$ on the advertised outputs, where $b$ is one qubit and $x$ ranges over $N=2^n$ spectator words. Write $R$ for replacing the qubit with zero and leaving the spectators alone. The quantity of interest is $h=\tfrac12\|T-R\|_\diamond$. The internal waste stays inaccessible and never re-enters the experiment.

A setting prepares $|\psi\rangle(|x\rangle+|y\rangle)/\sqrt2$ and reads both quadratures of the returned spectator fringe with independent calibrated controls. Write $z$ for twice the $y,x$ matrix element. A setting passes if $1-\Re z\le\alpha$ and $|\Im z|\le\beta$. These are **simultaneous bounds on true means**, including any allowance for calibration and sampling. Use a connected undirected graph of tested pairs, with diameter $D\ge1$ and radius $r$.

**PROVED under these promises.** With each indicated preparation available on every tested edge, the worst compatible error obeys

| Preparations on the reset qubit | Upper bound on $h$, also capped at 1 | Worst-case order for $\alpha=\beta=\delta$ |
|---|---|---|
| $0,1$ | $2r\sqrt\alpha$ | $\Theta(\min\{1,D\sqrt\delta\})$ |
| $0,1,+,+i$ | $\min\{2r\sqrt\alpha,4r^2\alpha+(1+2\sqrt2)r\beta\}$ | $\Theta(\min\{1,D^2\delta\})$ |

Here $+, +i$ denote the positive $X,Y$ eigenstates. In the second row the precise order for separate tolerances is $\Theta(\min\{1,D^2\alpha+D\min(\beta,\sqrt\alpha)\})$. Thus for small target error $\eta$, classical inputs need real accuracy of order $\eta^2/D^2$. Coherent calibration permits real accuracy of order $\eta/D^2$ if the imaginary accuracy is of order $\eta/D$. Measuring only visibility would miss a scalar phase ramp entirely.

## Why this bounds arbitrary coherent inputs

Pure returned basis outputs force a dilation $|b,x\rangle\mapsto |0,x\rangle V_x|b\rangle$. Each $V_x$ is an isometry from the reset qubit to a common waste space, since distinct $b$ at the same $x$ must remain orthogonal. Conversely every such family works. The measured $z=\langle\psi|V_x^\dagger V_y|\psi\rangle$. A constant family implements $R$.

Choose a graph centre $a$, put $A_x=V_x-V_a$, $m=\max_x\|A_x\|$, and use operator norms throughout. For any reference,
$$
 h\le m,\qquad h\le \max_x\|V_a^\dagger A_x\|+m^2/2.
$$
The first bound compares the pure dilated vector to its ideal counterpart, then discards waste. For the second, expand the output around the constant dilation. Each of two cross terms costs at most $\max_x\|V_a^\dagger A_x\|$ in trace norm. Indeed, after tracing waste only the projection of $A_x$ onto the image of $V_a$ contributes. The remaining positive quadratic term has trace at most $m^2$. Divide by two. Purifying the input suffices for channel discrimination, and all controlled operators have norm equal to the largest block norm, independent of reference size.

On an edge let $F=V_y-V_x$. For every tested state $\|F\psi\|^2=2(1-\Re z)$. Summing over $0,1$ gives $\|F\|^2\le4\alpha$ and hence $m\le2r\sqrt\alpha$. For coherent calibration,
$$
 \Re(V_x^\dagger F)=-F^\dagger F/2,\qquad
 \|\Im(V_x^\dagger F)\|\le(1+2\sqrt2)\beta ,
$$
where real and imaginary parts of operators are Hermitian. For the latter write the imaginary part as $tI+uX+vY+wZ$. The four measurements bound $|t|+|w|$ by $\beta$ and $|u|,|v|$ by $2\beta$. Along a shortest path from $a$, at step $j$ starting with $j=0$,
$$
 V_a^\dagger F= V_x^\dagger F-A_x^\dagger F,\qquad
 \|A_x^\dagger F\|\le4j\alpha .
$$
Summing gives $\max_x\|V_a^\dagger A_x\|\le 2r^2\alpha+(1+2\sqrt2)r\beta$, as required.

## Attacks and coverage

Take diametral words $p,q$, put $s_x=d(p,x)$ and note that $|s_y-s_x|\le1$ on every tested edge. Each lower bound uses the balanced $p,q$ input, for which a fringe change $z-1$ yields trace distance $|z-1|/2$.

* With classical inputs take $V_x=\exp(i s_x\theta X)$, $\theta=\min(\sqrt{2\alpha},\pi/D)$. Both measured fringes are real cosines, yet $|+\rangle$ gives distance $\sin(D\theta/2)$.
* Even for arbitrary qubit preparations take $V_x|b\rangle=|b\rangle\otimes(\cos(s_x\theta)|0\rangle+\sin(s_x\theta)|1\rangle)$ with the same $\theta$. All edge fringes are real cosines, and the endpoint distance is $\sin^2(D\theta/2)$. This is loss of coherence into unobserved waste.
* Take $V_x=e^{is_x\phi}I$ with $\phi=\min(\sqrt{2\alpha},\beta,\pi/D)$. The endpoint distance is $\sin(D\phi/2)$. Together the last two examples give the separate-tolerance order, since the larger lower bound is at least half their sum.

If the graph is disconnected, a sign flip on one component passes even with zero tolerances and gives $h=1$. Thus at least $N-1$ distinct pairs are necessary for a deterministic certificate on this unrestricted family. For Hamming distances at most $k$, $1\le k\le n$, the full graph has diameter $\lceil n/k\rceil$. A breadth-first tree from one word has that depth and uses just $N-1$ pairs, sufficient up to constants. Arbitrary classical context choice still costs exponentially many distinct pairs. A sparsity promise on the recorder does not by itself restrict the switch.

## Exactly when varying the preparations helps

For any fixed finite list of settings $(x,y,\psi)$, anchor a Hermitian two-by-two matrix field at $H_a=0$ and form the real linear map
$$
 (LH)_{xy\psi}=\langle\psi|(H_y-H_x)|\psi\rangle .
$$
**PROVED.** For this fixed list the worst passing error is $O(\delta)$ as $\alpha=\beta=\delta\to0$ if and only if $L$ has rank $4(N-1)$. Constants may depend on the list. In particular, at least $4(N-1)$ complex settings are needed for linear sensitivity, attained by four preparations on each tree edge.

If rank fails, choose a kernel field with $\max_x\|H_x\|=1$ and set $V_x=e^{itH_x}$. The fringe derivative at zero vanishes in every setting. The second derivative has magnitude at most 4 by the product rule and unitarity. Thus $t=\sqrt{\delta/2}$ passes. A word attaining norm one, paired with $a$ and a corresponding eigenstate, gives $h\ge\sin(t/2)$.

If rank is full, choose finite $K$ with $\max_x\|H_x\|\le K\|LH\|_\infty$. Apply this inequality to $G_x=A_x^\dagger A_x$. Every tested difference of squared norms is at most $2m\sqrt{2\alpha}$ in magnitude, so $m\le 2K\sqrt{2\alpha}$. Apply it again to $B_x=\Im(V_a^\dagger A_x)$. By the path identity above every measured difference is at most $\beta+m\sqrt{2\alpha}$ in magnitude. Since $\Re(V_a^\dagger A_x)=-G_x/2$, the channel estimate gives
$$
 h\le m^2+\max_x\|B_x\|\le12K^2\alpha+K\beta .
$$
This proves sufficiency even when individual edges carry only one preparation. The rank condition concerns robustness to small errors. Already two classical inputs per tree edge certify exact equality at zero error.

**Design consequence (known frame rigidity).** See [Whiteley and the direct precursors](PRIOR-CERTIFICATE.md). Suppose the pairs are fixed and we can choose the qubit preparations. Count repeated pairs as separate edges of a multigraph. Linear sensitivity is possible exactly when it contains four edge-disjoint spanning trees. To see necessity, expand a nonzero full-rank minor by the four column groups for $I,X,Y,Z$. Each group in a nonzero term uses $N-1$ rows of the graph incidence matrix with the anchor column omitted, each row scaled by one expectation. Those edges must connect all vertices, or a field constant on a component avoiding the anchor would give a null vector. Thus they form a tree. The four groups use disjoint rows. Conversely assign $0,1,+,+i$ respectively to the four trees. A kernel field then has all four expectations constant and zero on all words, so vanishes.

## Use and limits

One replacement inside any larger experiment changes a reported event probability by at most $h$ and an expectation in $[-1,1]$ by at most $2h$. Comparing two separately imperfect alternatives can spend both budgets. A common conjugation of preparations, switch and readout invalidates the independent fringe premise.

For an ideal-versus-far test with fresh independent shots, real quadrature outcomes in $\{\pm1\}$ have minus probability $(1-\Re z)/2$. Zero minuses in $M$ trials has probability at most $e^{-M\alpha/2}$ if the bound fails. For the imaginary quadrature, accept sample means of magnitude at most $\beta/2$ and use the bounded-variable tail $2e^{-M\beta^2/8}$ for deviations of at least $\beta/2$. With a union bound over settings and quadratures, both rows admit order $D^2/\eta^2$ shots per setting up to logarithms, using separate tolerances and omitting the imaginary test in the classical row. The precision advantage alone gives no automatic saving in shots.

See the [phase-cycled extension](BASIS.md) for measured population errors and the [sparse case](SPARSE.md) for fewer contexts under a further promise on the reset itself.
