# Has the clock-swap result been published already?

D259 · 29 December 2026 · Claude Code agent, priority searcher

**Short answer.** The physics in statement 1 is KNOWN. It follows in one step from formulas printed in 1999 and 2010. Statement 2 is a known sum of products plus the Cauchy-Schwarz inequality. We found no earlier example of the final floor written in measured quantities. As worded, both statements need extra conditions, and one gap in statement 2 is a real error (see "Corrections").

Notation: $a_j=\partial\ln\nu_j/\partial\varphi$ for a transition, $\alpha_A=\partial\ln m_A/\partial\varphi$ for a body. Both are vectors if there are several scalars.

## Verdicts

| Piece | Verdict | Closest source, opened |
|---|---|---|
| Scalar charge is $\partial m/\partial\varphi$, the same for source and test body | KNOWN | Damour & Donoghue, arXiv:1007.2792v2, eqs. (2), (3), (7): $V=-Gm_Am_B(1+\alpha_A\alpha_B)/r$ |
| Same derivative for the gap between two levels, and its redshift | KNOWN | Damour, gr-qc/9904032v1, eq. (13): $\alpha_A^{A^*}=\partial\ln E_A^{A^*}/\partial\varphi_0$. Eq. (17): redshift factor $1+\alpha_A^{A^*}\alpha_E$ |
| Exciting a transition changes the body's charge by $h\,\partial\nu/\partial\varphi$ | Immediately implied: subtract Damour's eq. (8) for the two levels | Di Pumpo et al., arXiv:2104.14391v2, give the passive version, $\alpha=m\Delta\beta/\Delta m$ (after eq. 3). Their Appendix A has level-by-level $m_j(\varrho)$ and a source coefficient $\bar\beta_S$ |
| An excited clock is a stronger source for its neighbour | KNOWN for ordinary gravity | Beyer et al., arXiv:2610.38832v1, eqs. (25)-(26) |
| The same internal operator both sources and responds, with redshift violation | KNOWN as a model | Wakakuwa, arXiv:2607.19141v1, eqs. (2), (4), (5): product $\hat H^A_{grav}\otimes\hat H^B_{grav}$, with a signal going as the squared level gap |
| "A swap shows if and only if the two clocks redshift differently" | Immediately implied. No earlier example found of the sentence itself | Put eq. (13) of gr-qc/9904032 into eq. (2) of 1007.2792 |
| Operator form, $\kappa H+[H,D]$ | Immediately implied | Kolodrubetz et al., arXiv:1602.01062v5, eqs. (64)-(65): $\partial_\lambda H$ is a level-derivative part plus a commutator with $H$ |
| Several scalars add as a positive inner product | KNOWN | Damour, gr-qc/9606079v1, eqs. (62), (65) |
| Positive energy plus the $\gamma$ limit bounds every coupling | KNOWN | Same paper, text after eq. (91): $\gamma_{ab}$ positive definite makes the limit on $\gamma^{ab}\alpha_a\alpha_b$ constrain "all the individual coupling constants" |
| Schwarz inequality between static sources | KNOWN in general form | Bachas, quant-ph/0611082v3, eq. (6), from reflection positivity |
| $\gamma$, free fall and clocks tied together, one scalar | KNOWN | Hees & Minazzoli, arXiv:1512.05233v1, eqs. (89a), (89f,g), (90), (91b) |
| Floor $D_{jk;jk}\ge R_{jk}^2/\lvert a_\odot\rvert^2$, and the free-fall version | No earlier example found. One line from the rows above | See below |

## Why statement 1 is not ours

Take two levels with $\alpha_{A^*}$ and $\alpha_A$. Then $m_{A^*}\alpha_{A^*}-m_A\alpha_A=\partial E/\partial\varphi=E\,\alpha_A^{A^*}$. That is the claim. It uses only that one mass function $m_A(\varphi)$ gives both the force on a body and the field it makes. Every dilaton paper assumes this, because it comes from the action.

Two related lines are different. Nordtvedt (Phys. Rev. D 11, 245, 1975) and Haugan (1979) link a clock's redshift to its **free fall**, by energy conservation. The version we read is Will, arXiv:1403.7377v1, eqs. (7)-(8). It is about the passive side and says nothing about sources. Nordtvedt later wrote clocks, free fall and a scalar source density side by side (gr-qc/0212044v1, eqs. 2, 5, 8-11), but no swap. Fragkos & Pikovski, arXiv:2503.16198v1, test active against passive energy, including single clock levels (eqs. 11-17). They break the action principle to do so. Ours keeps it, so a swap signal is **not** a violation of active = passive.

## Why statement 2 is only partly known

With one scalar the floor is an equality: $R_{jk}=(a_j-a_k)a_\odot$, so $D_{jk;jk}=R_{jk}^2/a_\odot^2$. This is elimination between published formulas. With several scalars it is Cauchy-Schwarz. Damour used the same positivity in 1996, but to get upper limits. We found nobody who turned it round to say "a clock anomaly near the Sun forces a minimum laboratory signal". A nearby example of the logic is Carroll, Mantry & Ramsey-Musolf, arXiv:0902.4461v2, section V: a non-zero dark force "implies a lower bound" on an Eötvös signal. Theirs comes from loop diagrams, not positivity.

The swampland papers know the sign rule: a scalar self-force always attracts, but between different states it can repel (Palti, arXiv:1903.06239v3, below eq. 3.64). Raffelt, arXiv:1205.1776v2, multiplies separate limits on two couplings, which is an upper bound and not this one.

## Corrections

1. **FALSE as worded: "$\lvert a_\odot\rvert^2$ is fixed by $\gamma$".** Light bending is compared with the Sun's mass as found from orbits. That gives $\alpha_P\cdot\alpha_\odot$ for the orbiting body $P$, not $\lvert\alpha_\odot\rvert^2$ (Hees & Minazzoli eq. 40d). Counterexample: $\alpha_\odot=(10^{-3},10^{-2})$, $\alpha_P=(10^{-3},0)$, $a_j-a_k=(0,10^{-3})$. The $\gamma$ route gives $10^{-6}$ and a floor of $10^{-4}$. The true $D$ is $10^{-6}$, a hundred times smaller. **Repair:** add a bound on $(\alpha_\odot-\alpha_P)\cdot\alpha_\odot$, or assume the main coupling is nearly the same for all matter. Free-fall tests help, but must cover the Sun's composition.
2. **Vectors can spoil the $\gamma$ step.** A massless vector coupled to baryon number is blind to an internal swap. It still changes the orbital mass, and with opposite sign to a scalar. It needs its own limit.
3. **The "if and only if" needs an outside clock that can see it.** The change seen by clock $c$ is proportional to $(a_j-a_k)\cdot a_c$. With two scalars this can vanish when $a_j\ne a_k$. Say "some outside clock", or use one scalar with $a_c\ne0$. "Same coefficient" holds only when the field that tests $j$ against $k$ comes from energy of type $c$. The Sun gives $(a_j-a_k)\cdot a_\odot$ instead.
4. **Operator form.** Add a constant: equal frequency scaling gives $\kappa H+c\,\mathbb 1+[H,D]$. If levels are degenerate, the source operator must also be a multiple of the identity inside each degenerate set.
5. **Massive scalars.** The matrix stays positive at each distance, because each term is multiplied by $e^{-m_nr}>0$. The floor also survives (PROVED: Cauchy-Schwarz with weights $e^{-m_nR}$, then $e^{-m_nr}\ge e^{-m_nR}$ for laboratory distance $r\le R$). But $\lvert a_\odot\rvert^2$ becomes the weighted sum at $R$, and a scalar too short-ranged to reach from the Sun gives no floor. This is for point sources.
6. **Screening or strong self-interaction.** Superposition fails, so the floor has no proof. Ghost scalars break positivity. Couplings must be taken at the same background field in both places.
7. **Upper limits only.** Today's clock anomalies are consistent with zero, so there is no floor yet. It is a conditional forecast.

## What was searched, and what was not

Web and arXiv searches on 29 December 2026 covered: active mass and internal energy; clock and free-fall relations; Cauchy-Schwarz and geometric-mean fifth-force bounds; lunar and Kreuzer tests; swampland scalar forces; reflection positivity; thorium clocks as sources; Zenodo; and late-2026 preprints.

Not opened, so not ruled out: Nordtvedt 1975, Haugan 1979, Will 1976 (Kreuzer), and Damour & Esposito-Farèse 1992 (the full multi-scalar paper). The last is the likeliest place for a hidden version of the inequality. Dzuba and Flambaum's coefficient tables were not opened either. Leefer et al., arXiv:1607.04956v1, eqs. (4)-(5), already give clocks beside a movable 300 kg lead mass and its composition-dependent source charge.

## Suggested wording

"The swap rule follows directly from the standard dilaton charge (Damour 1999; Damour & Donoghue 2010). We combine it with positivity to get a conditional floor. We found no earlier example of that floor." Do not claim the dichotomy.
