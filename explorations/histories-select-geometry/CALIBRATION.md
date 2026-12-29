# What does it cost to measure scalar curvature at a fixed event?

D203 and D204 as named on [the calibration branch](https://github.com/andrew-scorchsoft/physics/blob/3f519a6d863d172e2c73bf00479740aa7c9d020c/explorations/shared-geometry/calibration/FOLLOWUP.md). OpenAI Codex, 29 December 2026. Mathematical control with **four supplied reference clocks**. It leaves the cost with a bare induced order open.

## Experiment and claim

Fix a bounded causally convex Minkowski diamond and a target $o=(0,0)$ in its interior. In supplied units assume $g=f^{1/2}\eta$, $\eta=\mathrm{diag}(-1,1,1,1)$, with no exterior shortcuts. Thus $dV=f\,d^4x$. Use the same class throughout. Take $s=k+\alpha$, integer $k\ge2$, $0<\alpha\le1$. Bound the $C^{k,\alpha}$ norm of $f$ by a fixed $M>1$, with $1/2\le f\le 2$, and set $f=1$ outside a fixed small interior ball about $o$. The target need not be sampled. All clocks stay outside the ball.

Potential events form a Poisson process of known intensity $\rho\,dV$. Independently across events given position, two readers produce a mark in $\{00,01,10,11\}$ with arbitrary measurable joint success $j(x)=P(11\mid x)\ge a$ for fixed $0<a<1$. Only nonzero marks, matches, induced comparisons and the clock tags below are visible. Neither reader receives a log of ordinary misses. At a match an attempted replay returns a fresh mark with that port's law, **including 00**, conditionally independent of the whole past given that port. Charge each attempt. Passive exposure $\rho$ costs order $\rho$ expected potential events. The apparatus must store and reach the selected addresses.

**PROVED in this experiment.** For absolute error $\epsilon$ in $R_g(o)$ with failure probability at most $0<\beta\le1/4$, put $h=\epsilon^{1/(s-2)}$ and $L=\log(1/\beta)$. Up to class-dependent constants as $\epsilon\downarrow0$, the simultaneous minimax requirements are

$$
\rho\gtrsim Lh^{-(2s+4)},\qquad B_{\rm directed}\gtrsim Lh^{-2s}.
$$

Both bounds are necessary individually and sufficient together with fixed exposure and a hard replay cap. A whole-diamond homogeneous subsample alone requires exposure of order $Lh^{-(2s+4)}$. A scheme spending replays uniformly throughout the diamond pays that same order in trials in the worst case. Thus directing replays saves a factor of order $h^{-4}$ in calibration, with **no saving in passive exposure**. For $s=3$ the two powers of $1/\epsilon$ are ten and six. A fixed finite number of prespecified targets with separate local clock layouts gives the same exponents by splitting failure probability and adding costs.

## How the apparatus selects the windows

Supply four synchronised static clocks at $X_i=R n_i$ with $n_i$ the unit directions to the vertices of a regular tetrahedron. Choose $R$ so the tags near time $-R$ lie inside the diamond and the clocks stay clear of the perturbation. For a chart point $y=(t,x)$ the quantities

$$
u_i=t+R-|x-X_i|
$$

vanish at $o$. At $o$ their differential has independent rows $(1,n_i^T)$. Equal distances to the four sites force $x=0$, so $u=0$ has no other preimage. By compactness of the closed diamond and local inversion, a sufficiently small box about zero has a unique smooth inverse $y(u)$ there. This checks the possible ambiguity of emission coordinates for this layout.

Set $b=c h$ for a sufficiently small constant $c$. At each clock supply $k+2$ tagged emissions at times $-R+mb$ for $0\le m\le k+1$. A tag precedes an event exactly when $u_i>mb$ up to null boundaries of zero probability. We require exact order comparisons to these tags, including reliable non-comparisons. Their bits classify each match into one of $(k+1)^4$ boxes $b\prod_i[m_i,m_i+1)$, $0\le m_i\le k$, or outside. No event coordinates are shown. These $4(k+2)$ trusted emissions require calibrated positions and times. The comparison count is at most $4(k+2)$ per inspected match. An undetected tag cannot stand for a negative comparison.

## Upper bound

Thin matches independently with probability $\lambda/\rho$ where $\lambda=C L b^{-(2s+4)}\le\rho$. Only inside the boxes, replay each selected match through its next joint success. Let $T$ include the successful attempt. For each box sum $T$ and divide by $\lambda b^4$. Since $E(T\mid x)=1/j(x)$, the expectation is the box average in $u$ of

$$
F(u)=f(y(u))|\det Dy(u)|.
$$

For completeness, $T$ is dominated by a geometric variable of parameter $a$, hence $E[T^2 e^{t_0 T}]$ is uniformly bounded for small $t_0>0$. The Poisson generating function gives the centred log moment of the sum at $|t|\le t_0$ as $\lambda\int_{\rm box} fj E[e^{tT}-1-tT]\,d^4x\le C_1\lambda b^4 t^2$, using the physical chart preimage. Exponential Markov bounds at $t=\pm c_1 b^s$ give simultaneous errors at most $b^s$ in the averages except with probability $\le\beta$ for large $C$. This event also bounds the total sum by $C_2\lambda b^4$ over the fixed number of boxes. Stop and report failure on cap overrun, without conditioning the estimates on completion.

Fit the tensor polynomial of degree at most $k$ in each scaled coordinate $u_i/b$ whose cell averages equal these estimates. The fixed linear system is invertible. A univariate polynomial integrating to zero on the $k+1$ consecutive unit cells has an antiderivative equal at $k+2$ endpoints and hence is zero. Take tensor products. The Taylor polynomial of $F$ of total degree $k$ fits to $O(b^s)$ by the uniform Hölder bound. Thus coefficient errors are $O(b^s)$, giving errors $O(b^{s-r})$ in derivatives of orders $r=0,1,2$ at zero. Known change of variables and division by the smooth nonzero Jacobian recover the same bounds for the derivatives of $f$. With the [convention of eq. (2.7)](https://arxiv.org/pdf/gr-qc/0612075#page=6),

$$
R_g=-6 f^{-3/4}\Box_\eta f^{1/4}.
$$

This is Lipschitz on the bounded derivative data with $f$ bounded below (clip the estimated value to $[1/2,2]$). The error is $O(b^{s-2})\le\epsilon$. The argument estimates a local derivative only. A homogeneous sample uses plain counts instead of waiting times. One can produce such a sample using [the existing global thinning protocol](https://github.com/andrew-scorchsoft/physics/blob/3f519a6d863d172e2c73bf00479740aa7c9d020c/explorations/shared-geometry/calibration/REPLAY.md), which costs order $\lambda$ with exponentially small overrun, adjusting the constant in the passive requirement.

## Lower bounds with the same target

Use a nonnegative smooth compactly supported unit-ball bump $\phi(z)=z_1^2$ near zero, where 1 denotes a spatial component. Compare $f_0=1$ and $f_1=1+A w^s\phi(y/w)$, $w=D h$, for a fixed small $A>0$ and large fixed $D$. Scaling preserves the class bounds. The clocks and comparisons agree. At $o$, $f_1=1$, $df_1=0$, $\Box_\eta f_1=2A w^{s-2}$, hence the scalar gap is $3A w^{s-2}>2\epsilon$. A successful estimator tests this pair, so transcript relative entropy is at least $(1-2\beta)\log((1-\beta)/\beta)\gtrsim L$ by binary data processing.

* To price passive supply, take perfect readers and replays in both worlds. Even revealing coordinates, Poisson relative entropy from 0 to 1 is $\rho\int(f_1-1-\log f_1)\,d^4y=O(\rho w^{2s+4})$. This proves the exposure lower bound, including for a homogeneous sample used alone.
* To price calibration, use a common gate $H_i=H_*/f_i$ followed by two fixed imperfect independent readers. Choose constants strictly inside $(0,1)$ with baseline joint probability above $a$. For small $w$ the floor holds. Every visible marked intensity is unchanged because $f_i H_i=H_*$. Thus the **entire passive law** agrees even with position labels. A fresh trial returns four probabilities bounded away from zero, differing by $O(w^s)$ only in the bump. The inequality $\log z\le z-1$ bounds each trial's relative entropy by $Cw^{2s}$ there. The chain rule, conditioning on the transcript before choosing each port, gives at most $CB w^{2s}$ even with arbitrary adaptive targeting. This proves the trial lower bound.
* For global sampling define uniform spending by expected attempts in any small chart ball of radius $w$ at most $C B w^4$ under the flat baseline. Uniform preselection of matches and a bounded mean cost per chosen port meet this condition at the nominal budget, including the global thinning comparison. Only those attempts in the bump contribute, so the sharper bound $CBw^{2s+4}$ applies even when all auxiliary observations are retained. An algorithm concentrating work near $o$ is outside this comparison.

## How accurate must a port be?

If fixed independent replay laws give success $j'(x)\ge a/2$ with $|j'-j|\le\delta$, the expectation uses $Fj/j'$ instead. A cell bias $O(\delta)$ adds $O(\delta/b^2)$ to the derivative error when $\delta=O(b^s)$. Likewise a fixed but unknown absolute clock-tag or position error $d\ll b$ moves only boundary strips of chart volume $O(db^3)$ per box, costing $O(d/b)$ in an average. Sufficient tolerances are $\delta\lesssim b^s$ and $d\lesssim b^{s+1}$ with suitably small constants. These are separate from the attempt budget.

Suppose delivery lands within chart distance $r$ of the selected port, via an unknown fixed map with no landing readout. For $\gamma$-Hölder joint success ($0<\gamma\le1$ with a fixed positive bound), $r^\gamma\lesssim h^s$ suffices. This threshold is sharp up to constants if the hidden map may differ between worlds. To see necessity, replace the previous constant baseline gate by

$$
H_0(y)=H_*+c_0 r^\gamma \sin(2\pi y_1/r),\qquad H_1=H_0/f_1.
$$

For small $r$ and suitably small fixed amplitudes these gates have uniform Hölder bounds by $|\Delta\sin|\le\min(2,2\pi|\Delta y|/r)$ and the bump bounds. Passive cancellation persists. Where $f_1=1$ both maps may use identity. This construction allows $r$ small compared with the distance from the support to the boundary. At every other requested point move just the first spatial coordinate to a nearby period start in world 0. In world 1 find a root of $H_1=H_*$ between that start and the following maximum of the sine. Both endpoints lie within $r$ using the preceding period start. A root exists by continuity if $c_0r^\gamma\ge H_* A w^s\|\phi\|_\infty$, and bisection gives a measurable choice. All replay laws now agree. For merely measurable gates even arbitrarily small positive displacement can defeat consistency. Set both gate values equal on a countable dense set, preserving passive equality almost everywhere, and send each probe to the first enumerated site within reach. Use a fixed nonzero smooth bump in that example.

A gate recognising probes can give identical replay laws directly. A genuinely persistent outage can also do this. Draw the transport bit independently at each potential address once, then freeze it across all repeats there. A matched address necessarily had an open gate, so fresh downstream reader bits expose no information about its ordinary gate probability. These attacks violate representative replay.

## A bench rejection rule for the existing P27 contrast

This is a proposed validation, with no data taken. Use both [frozen durations and shell settings](https://github.com/andrew-scorchsoft/physics/blob/3f519a6d863d172e2c73bf00479740aa7c9d020c/explorations/shared-geometry/calibration/TEST-SHELL.md). The smaller absolute contrast is $D_*=0.002552345376$ in flat-volume units. Randomly interleave ordinary upstream inputs under the target load and history distribution. In a separate validation run, an independent logger sees **every** ordinary attempt. The estimator only sees matches, their attempted replay counts and the supplied exposure. Use a declared cap $K$ per wait in this bench variant. For each ordinary attempt the validator scores $Z=0$ on no match, otherwise $Z=\min(T,K)$. The input distribution must represent the ordinary potential events, including the conditions that precede a hit. For known bench volume ratio $U=V/V_0\le1$ the normalised expectation bias is $U(EZ-1)$ by summing over the known mean exposure. This measures the actual capped protocol, including memory effects.

Use the exposure-weighted distribution of ordinary attempts, so a period with more attempts contributes proportionately more. Use $n$ independently reset blocks per stratum with one scored ordinary attempt per block, and the intended replay schedule within each block. Over $m$ prespecified settings and strata (including deliberate faults), simultaneous Hoeffding half-width is $q=K\sqrt{\log(2m/\beta)/(2n)}$. Mix strata with independently known ordinary proportions. Bound the near-minus-far bias by the absolute estimated bias difference plus $2q$. Require this bound below $D_*/4$ at both durations, reserving another $D_*/4$ for estimation noise in any subsequent experiment. Even at zero estimated bias this conservative rule requires $n>32 K^2\log(2m/\beta)/D_*^2$ per stratum. This exceeds a billion for $K=6,m=12,\beta=0.05$. Reject certification if the resets, the representative ordinary mix or that margin cannot be established.

For the synthetic gate world, ordinary joint probability is $0.81 f_b$ with the frozen shell multiplier $f_b$. Frozen outages at matched sites or replay injection downstream of the gate instead give replay probability $0.81$. Either produces $E[Z\mid x]=f_b(x)(1-0.19^K)$ and a spurious contrast $(1-0.19^K)\Delta_T$, above the margin for every $K\ge1$. Require both deliberate faults to be detected with a lower confidence bound above the margin. The validation log is an extra instrument. Agreement on these loads cannot certify untested gate states.

## Scope and remaining questions

The search on 29 December 2026 included emission coordinates, adaptive derivative estimation, spatial sampling bias and causal-set curvature under thinning. [Coll and Pozo, §2](https://arxiv.org/pdf/gr-qc/0606044) supply the reference-clock idea, and [Coll et al., §I](https://arxiv.org/pdf/1204.2241) discuss ambiguous fixes. [Dai et al.](https://jmlr.org/papers/volume17/15-640/15-640.pdf) study derivative estimation from noisy regression, and [Belitser et al., Theorem 1](https://pure.tue.nl/ws/portalfiles/portal/3564217/396307528157511.pdf) concentrate design near a regression maximum. The rates here use ordinary local polynomial estimation and binary testing. The distinctive part of this control is which resources buy each rate under exact cancellation of all passive marks. It supplies no empirical gravity claim.

Can exact order alone with one marked interior event attain these rates? Can calibrated station poses, reliable comparisons and representative attempts be realised at the stated precision without another resource dominating the saving?
