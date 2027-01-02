# Hostile review of charged holomorphy (D431)

2 January 2027, Claude, separate referee agent. Script: `python -B check_referee_holomorphy.py` (about a minute, independent code). No specialist has checked this.

**Verdict: the theorem stands, CONDITIONAL on H1-H4 of [UNIQUENESS](UNIQUENESS.md). Its short justification does not.** Linear supersymmetry, independent $V^\pm$ and one local functional are not enough. Each coefficient also needs a symmetry: graviton gauge invariance for $R^2$, broken translations for $D^4F^4$. Given those, no power series in $g_B$ survives.

## Criteria, and my decision before reading the proof

Recorded before opening the proof:

- **C1.** The argument must stay silent for the known non-harmonic terms, for a stated reason.
- **C2.** $V^\pm$ must be unique, local, independent and equal when $\tau$ is soft.
- **C3.** A named symmetry must exclude a failure of integrability.

From LSWY §2-3 I decided: $R^2$ true under conditions, stated reason incomplete, and $D^4F^4$ false from linear supersymmetry alone. The calculations agreed. The proof, read afterwards, already contains the $D^4F^4$ caveat and assumes "no charged frame anomaly".

## The missing step

Let $A$ be the coefficient. Single-$\tau$ amplitudes at every vacuum give

$$\partial A\,\delta\tau\,V^-+\bar\partial A\,\delta\bar\tau\,V^+ .$$

With $V^\pm=E_{\rm even}\mp iE_{\rm odd}$, the odd part is $\beta\,E_{\rm odd}$ with $\beta=*dA$, and $d\beta\propto\partial\bar\partial A$. If $E_{\rm odd}=dK$, then

$$S=\int A\,E_{\rm even}-\int\beta(\tau)\wedge K$$

is local and reproduces both amplitudes for **any** $A$. So mixed derivatives can disagree. Harmonicity follows only if no permitted $K$ exists.

My calculation gives $E_{\rm odd}\propto p_1(T)-p_1(N)$, with zero mixed term (fit error $10^{-11}$ or better).

- **$R^2$.** Take two tangential gravitons with $p_\perp=0$. The field $h_{ab}$ has no gauge-invariant one-derivative object, so every invariant three-derivative current vanishes. But $p_1(T)\ne0$. So $K$ must be a Chern-Simons form, which is not invariant.
- **$D^4F^4$.** $K$ would have seven derivatives on four scalars. Shift invariance needs two on each.

After subtracting exchange graphs built from gauge-invariant lifts, a charged local remainder must itself be invariant. So "no charged frame anomaly" need not be assumed for $R^2$: it follows from charged locality (H2) and graviton decoupling.

## Steps

| Step | Verdict |
|---|---|
| $\tau hh$ and $\tau\phi^4$ supervertices unique, components $V^\pm$ | HOLDS. Re-derived with ten-dimensional spinor helicity. $V^-+V^+$ has BBG's ratios $1:-1:-2:0:2$ and no Euler term |
| $V^+=V^-$ when $\tau$ is soft | HOLDS |
| No charged poles | HOLDS, with a repair. The grade count omits the tadpole $B_1$ (grade 4). Charged vertex + bulk cubic + $B_1$ reaches grade 8. It has a free normal integral, so it enters four powers later |
| Lower charged vertices | HOLDS. $B_{1,1}$, $B_{1,2}$ and $F^4$ cannot carry charge; $f_0=0$ by LSWY |
| Single $\tau$ leg = vacuum derivative | HOLDS. No graph of this grade has a $\tau$ pole, and gravitons are neutral. Both $R^2$ and $K^4$ are scale-invariant in 4D, so the frame change adds no power of $y$ |
| Field redefinitions, $\Box\tau$ | HOLDS. They vanish on shell at this order. $\partial\tau\,\partial\bar\tau$ terms are invisible here, which is exactly the loophole above |
| "Without choosing $X$", UNIQUENESS §3 | GAP as written. The same words would prove $D^2R^2$ harmonic. Repaired above |
| Same step on holomorphic surfaces or K3 | CONDITIONAL on no charged anomaly. Correctly silent when $\int V^-=0$ |
| Euler exclusion | HOLDS |
| Holomorphic for $k>0$ | CONDITIONAL. Harmonicity leaves $e^{\pm2\pi ky}$; weak-coupling decay removes the growing one |
| D-term harmless from linear supersymmetry alone | FALSE |
| D-term harmless with broken translations | HOLDS |

## Controls

| Term | Argument says | Known |
|---|---|---|
| $F^4$ | no $\tau$ supervertex, constant | constant |
| $D^2RF^2$, LSWY's $f_1$ | harmonic | harmonic, by a different LSWY argument |
| $D^2R^2$ | silent | $E_{3/2}$ |
| $D^4RF^2$, $D^6F^4$ | silent (inferred by expanding the same covariant primitive) | $E_{3/2}$-type |
| Bulk $R^4$, $D^4R^4$ | silent | $E_{3/2}$, $E_{5/2}$ |

At degree six the primitive exists: $D_MR\wedge D^MR=d(2\,\iota_MR\wedge D^MR)$ at linear order, built from curvatures. I checked it for both bundles and both momentum contractions. In the bulk, $q=\zeta\eta$ and $\bar q=\zeta\partial_\eta$ use the same $\zeta$, so $V^+=V^-$ on gravitons and there is no odd part. So the argument does not prove too much.

(The brief's "$RF^2$, harmonic" is $D^2RF^2$. LSWY's lower $f_0$ is zero.)

## Is LSWY (3.16) in conflict?

No. LSWY count poles of $\tau\bar\tau hh$ and leave $a,b$ unknown. They do not use the chirality of $\tau hh$. Their equation is true but weaker. With tree level it allows $f_R-f_1=u$ with $\Delta u=au$. For $a\ne0$ that permits charged $\sqrt y\,K_{s-1/2}(2\pi|k|y)$ modes, which LSWY exclude using modularity. The present argument needs $af_R+bf_1=0$ in each charged sector.

## The neutral logarithm

It is the failure above, with a known cause. The charged-under-$U(1)_Y$ massless fields make $\int\beta\wedge$ Chern-Simons acceptable by cancelling its variation.

- Gaugini (charge 1/2, in the $\mathbf 4$) and the photon (charge 1) give anomaly $-\tfrac14[p_1(T)-p_1(N)]F_Q/2\pi$. The $T{:}N$ ratio is the one found above.
- With $|Q|=d\tau_1/2y$, this is $\beta=d\tau_1/8y$.
- The Wess-Zumino term $\tau_1/48$ completes to $-\tfrac18\log(y|\eta|^4)$. Its logarithm needs $|\beta|=d\tau_1/8y$. They match.

The normalisation $\pi^2y/6-\tfrac\pi2\log y$ is the same object rescaled.

**Could it happen with charge?** It would need a charged two-derivative coupling of the massless loop, and $B_{1,2}$ has none. A neutral loop times a charged vertex starts four powers later. For $k\neq0$,
$$\Delta(\log y\,e^{2\pi ik\tau})=-(1+4\pi ky)e^{2\pi ik\tau},$$
so even this would be visible as an anomaly. EXCLUDED under H2.

## D-term

For $\int d^{16}\theta\,G(\tau,\bar\tau)(W\cdot W)^2$:

- One $\tau$ gives exactly $V^-$ (computed) and one $\bar\tau$ gives $V^+$ (by conjugation), for **arbitrary** $G$. So SWY §5 is right about linear supersymmetry.
- With $\tau\bar\tau$, sending one scalar soft leaves a non-zero $\tau\bar\tau\phi^3$ amplitude even at zero total transverse momentum. Broken translations require zero there.
- The pole graphs depend only on $G,\partial G,\bar\partial G$. They cannot cancel it: harmonic $G$ already satisfies the theorem with those values arbitrary. This last point assumes harmonic completions exist. The primitive argument does not.

So SWY's conclusion needs the extra symmetry they did not impose.

## Strongest objection

H2, not the algebra. The argument assumes that charged amplitudes at this order are local in the massless effective action, with no contribution from the separated D-instanton region or exceptional kinematics. It also assumes $D^4F^4$ obeys the soft theorem at six points with bulk states. The worldsheet instanton expansion has not been shown to satisfy either at relative order $g_B$.

**What would change the verdict:** a non-zero charge-one $\bar\tau hh$ or $\bar\tau\phi^4$ amplitude in $V^+$, or a charged logarithm at four derivatives.

**Not established here:** the constants, their common ratio, S-duality, or sectors with worldvolume flux.

**Requested edits to UNIQUENESS:** replace the "without choosing $X$" sentence with the primitive argument; add $B_1$ to the grade count; derive rather than assume the missing charged anomaly.

## Correction added later the same day (lead author of D431, not this referee)

"Shift invariance needs two on each" is right for tilts and FALSE for constant translations. The quartic primitive of $p_1(T)-p_1(N)$ has one derivative on its barest leg, so it survives translations. Tilts exclude it. So holomorphy of $D^4F^4$ by the primitive argument needs the rotation soft theorem, which the $R^2$ case does not. See [check_primitive.py](check_primitive.py). The translation test on the explicit superspace volume still stands.
