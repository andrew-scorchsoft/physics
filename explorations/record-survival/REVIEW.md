# D175 mathematical review

This review asks which laboratory claims survive if the observer can exploit every allowed output and quantum memory. The failure tests, set before reading the proofs, are these.

* Can a delayed decoder use extra correlations to beat a single joint measurement? Can a joint measurement require information from outside the decision's causal past?
* Can an asymmetric measurement or a non-projective decoder beat the square-root expression? Can coherent interference between charge sectors evade phase averaging?
* Can correlated or entangled tags in the sealed model outperform the proposed frontier? Does a supposed extremiser work without reading the sealed system?
* Do the constants agree for two paths, zero error, a useless record and a fully dephased input? Does the many-copy limit survive vanishing errors, biased tails and the distinction between word and bit recovery?

## Independent checks of the finite claims

I derived the optima from the proposed statements before opening their proofs. I then checked [CALIBRATION](CALIBRATION.md), [SEALED](SEALED.md) and both independent derivations. I found no counterexample within the stated models. All five files reviewed here match revision `a47b69e`.

**Endpoint.** There is a short independent upper bound. After translation averaging let $C_b=M_{b,0}$ be the seed of the covariant joint measurement. Its Fourier diagonal entries are $a_{bj}/d$ where $a_{1j}=a_j$ and $a_{0j}=1-a_j$. Positivity gives
$$
\langle0|C_b|0\rangle\le d^{-2}\left(\sum_j\sqrt{a_{bj}}\right)^2
$$
by bounding each matrix element by the geometric mean of its two diagonal entries. A seed of rank at most one with entries $\sqrt{a_{bi}a_{bj}}/d$ attains it. The translated seeds sum to the required binary effects. This also handles zero eigenvalues in the support arguments in the two proofs. A delayed decoder cannot evade the joint measurement bound when all information originates in the input and the fixed apparatus. The square-root construction attains the bound without sending the decision to the decoder. A deadline can rule out the construction if it excludes joint control of the input. For example, if the decision can use only the first of two independent pure preparations, the unrestricted gap there cannot exceed $1/2$, even with a perfect later decoder on the second. Joint access would give $3/4$ at $e=3/8$.

The pure formula gives $F_d(e)^2=(d-1)e-d^2e^2/4$ before saturation at $e=2(d-1)/d^2$. At $d=2$ this gives $e(1-e)$, and at $d=1024$ the threshold gives whole-word correctness $0.99804878$ and decision success $0.99951172$. A fully mixed input gives zero gap for every error. The guarantee concerns a whole word. A device flipping one uniformly random bit has error $1/n$ per bit and error one per word. The common-phase proof takes a fixed sign and a per-string guarantee. Even the minimum absolute gap gives the same optimum here, since a continuous real gap that changes sign must vanish somewhere. Projecting onto each weight sector preserves those individual constraints. In [BLIND](BLIND.md) the common-phase limit uses the correct central binomial factor $\sqrt{2/\pi}$ and the tails contribute at most the probability of the discarded sectors.

**Sealed.** In finite dimensions a second derivation lets the tester know a rank-one refinement of the witness measurement. Discarding that information recovers the original test statistics. For each refined result the tester has a pure state with orthogonal branch components, hence the same conditional matrix $H(q)$ as in the proof, with the *original* guess used to score the error. At fixed posterior mass on the guessed label the secular equation is maximised by spreading the remaining mass uniformly. The positive eigenvalue has the claimed concavity even for guesses worse than chance. Apply Jensen before capping the mean error. At a point mass use zero by continuity. Reading a local flag attains the bound without sending anything across the boundary. Copies with the same mistake need no independence assumption.

The separation is strict for $d>2$ and $0<e<1-1/d$. Below the endpoint saturation threshold, inserting $F=F_d(e)$ into the sealed quadratic gives
$$
F^2-ceF-e(1-e)=(d-2)e\left[1-\frac{d+2}{4}e-\frac{F}{d-1}\right]>0.
$$
The bracket is at least $(d-1)(d-2)/(2d^2)$ by using the threshold and $F\le1-1/d$. After saturation the sealed optimum reaches the same plateau only at $1-1/d$. At the ten-record threshold the sealed gap is $0.04511489$.

## Attempts to extend the claims that fail

* **FALSE, matching endpoint witness states on basis trials certifies a protected record.** I checked [SEALED-BLIND](SEALED-BLIND.md) by tracing out the two other copies of the rewritten label. The final diagonal is $d^{-2}+(\delta_{xy}-1/d)^2$ on branch $x$, as claimed. For $d>2$, take the equal positive superposition of two labels distinct from $y$. Its final probability of $y$ exceeds the original by $2/d^2$. The basis checks and both hypothesis marginals miss this change.
* **FALSE, the endpoint calibration guarantee survives conditioning on the positive decision.** In the pure saturation protocol the input branch is recovered with probability only $1/d$ in that subensemble.
* **FALSE, the per-string block formula applies unchanged to average calibration.** With two preparations and a common unknown phase, only the two-dimensional weight-one sector contributes. Spending error $2e$ there and zero elsewhere costs mean error $e$ and achieves $F_2(2e)/2>F_2(e)/2$ for $0<e<1/4$. The translation argument for the known-phase average guarantee cannot be transferred to this example.

## Many-copy checks

I checked [WINDOW](WINDOW.md) and equations (1)–(9) of [BLIND](BLIND.md), including the auxiliary scalar dual. In the dual, strict feasibility holds even at the two axial projections for $e>0$. At zero error the direct variance identity suffices.

* The decision map $p=\sin^2\theta$ has $|p-p'|\le|\sin(\theta-\theta')|$. Squaring and averaging on two independent labels bounds its variance by the calibration cost with constant one. This controls soft decisions as required for the upper tail bound. The lower bound needs the factor two in $2q(1-q)$ for a projection. Both bounds use the log likelihood under $P$, giving $\Phi(-b)$ at the first transition.
* For the gap exponent a type of plus fraction $x$ can contribute at most its $P$ mass times $\min(1,\sqrt{e_n/Q_x})$ after centring. Tilting the angle on just that type achieves the same exponent at a minimiser, since there $P_x/Q_x$ grows exponentially. I checked $2K-J=D(x\Vert t_2)-\log\Gamma$, so at $a=J(t_2)$ the two positive-rate expressions agree. At $a=J(t)$ the rate vanishes. For $a>\log2$ the linear rate needs no solution of $J(x)=a$.
* For the loss exponent one must also count false positives. At the likelihood crossing $x_*$ the two type exponents agree. When the false positive rate falls below $1/4$, the types with acceptance at least $1/2$ have total uniform mass at most $16e_n$. The type argument uses the justified reduction to class-constant decisions here. Approaching the limiting count from below avoids assuming a specific subexponential prefactor for $e_n$. Approaching from above gives the matching feasible threshold. This handles $a=J(x_*)$ and $a=J(t)$ too.
* At the second transition, under the squared likelihood tilt the threshold $\log T$ minus the mean is $(A_n-nJ(t_2))/2$. This verifies the factor two in the width. The truncated lower construction stays inside the angular interval for large $n$ whenever the limiting retained mass is positive. The uniform small rotation makes the leading coefficient one. When the retained mass tends to zero the upper bound alone suffices. The normalised limit is $\sqrt{\Phi(b)}$, with the opposite tail orientation to the first transition.

### Numerical stress tests

NUMERICAL checks supplemented the proofs. Using NumPy seed 175, I checked 60 random joint measurements and 60 random entangled tag families at each $d=2,3,4,5,8,12$. I used complex Gaussian perturbations of a basis-preserving isometry followed by QR for the joint effects. For the tags I used local dimension three, witness dimension $d$ and a random relative weight on the correct witness value. I traced out the witness and summed positive eigenvalues. No upper bound failed at tolerance $10^{-11}$. Direct matrix calculations of both attaining instruments passed at eight tolerances per dimension, including zero and one.

As a separate scale check, I used binomial tails with $n=10^8$, $t=3/4$, $w=\log n$ and $b=-1,0,1$. At $b=0$ the finite bounds gave $0.49848<G<0.50163$ in the first window and $0.70554<G/\sqrt{e_n\Gamma^n}<0.70865$ in the second, consistent with $1/2$ and $1/\sqrt2$. The two other offsets also bracketed the quoted limits. These tests check the constants, without fitting an exponent from finite data.

**Scope.** This is a mathematical review by OpenAI Codex, 28 December 2026. It does not assess priority, experimental feasibility, or a specialist's judgement. A question for a laboratory is how close it can get to these bounds under restricted joint access and independent intermediate audits.
