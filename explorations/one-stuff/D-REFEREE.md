# Referee report on route D: the ghost lemma and the DESI fit

D263 · 29 December 2026 · Claude Code agent, hostile referee. No specialist has checked this.
Own scripts: `d_ref_ghost.py` (1 min), `d_ref_fit.py` (30 s).

| Claim | Verdict | Priority | Who would care |
|---|---|---|---|
| Ghost lemma, $\epsilon(Q_1..Q_N)$ class | **Sound as stated. Wording is misleading in two ways** | **Implied** by known results. No earlier example found of the exact statement | The few people still working on vector self-tuning |
| $\lvert R\rvert^{1/2}$ model against DESI | **Sound. "Fair" needs one more line** | No earlier example found | Users of that one model; four papers cite it |

## 1. The ghost lemma

**Re-derived from the action in [1107.0961](https://arxiv.org/pdf/1107.0961), Eq. 3.1.**
- Transverse sector: first-order $\delta(Q^2)=0$, and the second-order part matches theirs. Fixing $h_{xz}=0$ is a complete gauge choice.
- Check: one field with $h_{0x}$ removed gives $\omega^2=k^2\,\frac{M^2-x}{M^2-2x}$, $x=\xi A_0^2$. At large $A_0$ this is $k^2/2$, the result of [Rubakov & Tinyakov, §4](https://arxiv.org/pdf/hep-ph/9906239).
- These authors' $S=-\int(\dots+\epsilon)$ gives $+\xi\dot c^2$, not $-\xi\dot c^2$. This is harmless.
- The measure-zero step is Sard's theorem. It needs $\epsilon$ to be $C^N$ at the limit point.
- The published model is a one-line case. Its $\epsilon$ depends on a ratio, so $\xi_AQ_A^2+\xi_BQ_B^2=0$ and the signs differ.

**Attempts to break it**

| Attack | Outcome |
|---|---|
| Field redefinition | Fails. The relative sign of two kinetic terms is invariant |
| Slow instability, not a ghost | Fails. The ghost has $\omega^2\approx k^2$, with no gap, at every wavelength well below the Hubble length. It is linearly stable, so harm needs interactions |
| It lies above the cutoff | Fails for the same reason. Only a purely classical, long-wavelength reading can ignore it |
| Other contractions | **Succeeds.** See wording fault 2 |

**Wording fault 1: "keeping Newton's law forces a ghost".** The ghost doesn't need Newton's law.
- With weak vector–gravity mixing, the fluctuations have kinetic terms $\xi\,\partial_\mu c_\nu\partial^\mu c^\nu$ plus $(\partial\cdot c)^2$. That has a time-component ghost unless it reduces to Maxwell's form (KNOWN, below). For one field that means $\epsilon\propto Q^{-2}$.
- With full gravity mixing, one field and the background $V\propto t$, $H=1/t$, we checked eleven curvatures of $\epsilon$ and both signs at $A_0=30M$. Every case has a ghost or a fast gradient instability (NUMERICAL).

Fair wording: "restoring Newton's law with more vectors cannot remove the ghost."

**Wording fault 2: "the two published cases".** The authors' final model, [1109.4915](https://arxiv.org/pdf/1109.4915), Eqs. 2.2–2.3, is **not covered**. It uses $F=(\nabla\cdot A)^2-\frac12RA^2$. There the transverse vectors have no quadratic kinetic term at all:
- $(\nabla\cdot A)^2$ contributes only a total derivative, times a constant.
- $RA^2$ only rescales Einstein's term, and the two rescalings cancel.

This is the one version that claims both Newton's law and normal expansion.

**Otherwise it extends.** Emelyanov's thesis allows every contraction, with $\epsilon=f(L_A/L_B)$ and $B\propto A$. The two transverse kinetic terms are then $\zeta_1$ (the $A_{\mu;\nu}A^{\mu;\nu}$ coefficient) times opposite signs. So there is a ghost unless $\zeta_1=0$, which is 1109.4915's case.

**A lead on that model (derived here, not refereed).** Its vector equation (2.7a) reads $\nabla_\alpha(Q_3\epsilon_F)=-\frac12R\,\epsilon_F A_\alpha$. Linearise about its $\bar R=0$ equilibrium. The spatial part makes $\delta(Q_3\epsilon_F)$ uniform, and the time part then makes $\delta R$ uniform. But Einstein's equation needs $\delta R\ne0$ inside a star and zero outside. So the localised linear solution claimed in §V.D does not exist for ordinary matter. Only traceless sources work. A nonlinear solution with $A\propto B$, whose stress vanishes, may still rescue it.

**Priority.** Closest work, opened:
- [Esposito-Farèse, Pitrou & Uzan, 0912.0481, §II.A](https://arxiv.org/pdf/0912.0481): vector theories are "generically unstable when their kinetic term does not respect the gauge invariance", because "the $A_0$ component is then a ghost". This covers the quadratic, flat case.
- [Emelyanov & Klinkhamer, 1204.5085, §I](https://arxiv.org/pdf/1204.5085), on the one-vector $Q^2$ theory with either sign: "most likely, pathological, having instabilities at the classical level and ghosts at the quantum level". **`D-VACUUM.md` must cite this.** It says only that unitarity was left open.
- [Emelyanov's 2012 thesis](https://inspirehep.net/files/90af901aa7af731435ef67efbb4b9d9b), chapters 6–8: its two-vector solution is classically unstable unless starting values are chosen. Quantum stability is left open.
- [Santillan & Scornavacche, 1705.04897](https://arxiv.org/pdf/1705.04897), Eq. 4.29, has the Newton shift (twice our sum). No mention of ghosts.
- [Niedermann & Padilla, 1706.04778](https://arxiv.org/pdf/1706.04778): assumes Lorentz invariance, so it does not cover this.

Searched on 29 December 2026: titles of all INSPIRE citers of 1107.0961 (28), 1109.4915 (34), 1108.1995 (26), hep-ph/9906239 (33) and 1705.04897 (2); INSPIRE, arXiv, Zenodo and web keyword searches. [Padilla's review, 1502.05296](https://arxiv.org/pdf/1502.05296) mentions none of these vector models. **Not opened:** Dolgov's originals, Weinberg's review, Appleby–Linder, and most citers' full text.

## 2. The DESI fit

**Equations: correct.** Derived again from $f(R)=R-|R|^{1/2}/L_0$, and they match [1005.2885](https://arxiv.org/pdf/1005.2885), Eqs. 3.2–3.4. **Data: correct.** All 13 numbers and correlations match [2503.14738](https://arxiv.org/pdf/2503.14738), Table IV, and the prior matches Eqs. A1–A2.

**Second method.** New code, a stiff solver, and DESI's other data form ($D_V$, $D_M/D_H$):

| | $\Lambda$CDM | $\lvert R\rvert^{1/2}$ | Difference | Theirs |
|---|---|---|---|---|
| BAO + CMB prior | 14.9 | 395 | **+380** | +377.6 |
| BAO alone | 10.4 | 26.2 | **+15.8** | +15.5 |

**Is it fair?** Mostly. Parameter counts are equal, and the early universe is standard to about $10^{-5}$. To add:
1. **The headline number leans on the CMB.** With BAO alone the model has $\chi^2=26$ for 11 degrees of freedom, which is poor but not dead.
2. **The paper offers its own extension**, Eq. 2.3, with a constant $\zeta$ "of order unity". It bends towards a cosmological constant. $\zeta=1$ gives $\chi^2=70$, still **+55** (two starts agree). A coarser run gives about +29 at $\zeta=3$. So the exclusion survives, but 378 is only for $\zeta=0$. "No free shape" should name that case.
3. **The growth limits** are for another model (Hu–Sawicki).

**Already published?** We found no DESI test of this model. Of its four citers, we know only [Alavirad's 2014 thesis](https://inspirehep.net/files/5d26b710fbd94ccd5abe77459cb24519) to fit it to data (Table 3.2). It uses pre-Planck data and gives no $\chi^2$ comparison with $\Lambda$CDM. Recent DESI $f(R)$ papers use other forms, judging by titles.

**To fix in `D-VACUUM.md`:** the lemma's scope, the two credits, and +55 beside +378.

## Verdict
**No fatal fault. Neither claim meets the bar.** Both are narrow kills.

**Chance a further round gives something specialists would use: 12 out of 100.**
**Best next calculation:** solve 1109.4915's vector equation inside a static star. If no solution is regular, it fails Newton's law too.
**What would change our mind:** a regular solution there with no ghost in the scalar sector.
