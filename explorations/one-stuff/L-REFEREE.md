# Referee report: "every light-speed medium radiates at least Einstein's power"

D263 · 29 December 2026 · Claude Code agent, hostile referee and priority searcher. No specialist has checked this.

I read only section 3 of `R-BREAK.md`, then its script after my own calculation. Checks: `l_ref_checks.py`.

**Short answer.** As stated the claim is **FALSE**. Its five assumptions don't imply the exchange it lists. Adding "no instantaneous action" repairs it. The repaired version is right but close to published work.

## 1. The counterexample

Take $\hat k=\hat z$, with $u=\omega^2/k^2$. Conservation leaves four kinds of independent source: $\rho$, the transverse $g_i$, the transverse trace $T_t=T_{xx}+T_{yy}$, and the two tensor parts $t_1=(T_{xx}-T_{yy})/2$, $t_2=T_{xy}$. Isotropy lets each pairing carry its own function of $u$. In these variables Einstein's exchange is

$$\underbrace{\frac{(1-u)\rho^2+2\rho T_t-4g_\perp^2}{k^2}}_{\text{instantaneous}}+\frac{4(t_1^2+t_2^2)}{k^2-\omega^2}.$$

Only the last term has a pole. It is of order $v^4$, so first post-Newtonian (1PN) tests don't see it.

Now multiply that last term by any $\lambda$ with $0\le\lambda<1$.

- It meets assumptions 1 to 4. Its only radiating mode has $\omega=ck$ and positive strength.
- It matches Einstein at 1PN.
- **It radiates $\lambda P_{\rm GR}$.**

It has a local action too. Take linearised Einstein gravity with $h_{ij}$ restricted to $\psi\,\delta_{ij}$. Solved symbolically, it gives exactly the instantaneous part for every conserved source. Then add a transverse-traceless field of weight $\lambda$, with its constraints imposed by Lagrange multipliers. So the claim is **FALSE** as stated (PROVED, at linear order).

The case $\lambda=0$ is **KNOWN** as a nonlinear theory. Isenberg's "Waveless approximation theories of gravity" (1978, [gr-qc/0702113](https://arxiv.org/abs/gr-qc/0702113)) builds conformally flat space into Einstein's action. It says that "to PPN order, WAT-I and the Einstein theory are identical", yet there are no waves. It adds that such theories involve "action-at-a-distance". That is the gap.

## 2. Is the list of terms complete?

| Possible extra term | Allowed by the five assumptions? | Allowed with no instantaneous action? |
|---|---|---|
| Explicit $\hat k$, e.g. $(\hat kT\hat k)S'$ | Yes. Fatal | No |
| $\rho\rho'\omega^2/k^2$ | Yes, though 1PN fixes its leading size | No |
| Separate $\alpha_1$, $\alpha_2$ | Both free | $\gamma$ and $\alpha_1$ free, $\alpha_2=0$ automatically |

**Repair, PROVED.** Add assumption 6: some form of the kernel, acting on conserved sources, vanishes outside the light cone. Strengthen 3 to "no length scale in the exchange, apart from contact terms".

1. With finitely many modes, the only poles are simple ones at $\omega=\pm ck$. So $N=(k^2-\omega^2)G$ is a polynomial in $\omega$, and its kernel lives at $t=0$.
2. Light-cone support then puts it at $x=0$, so $N$ is a polynomial in $k_i$ too.
3. With no length scale, $N$ is constant. Isotropy leaves $\rho\rho'$, $\rho S'+S\rho'$, $g\cdot g'$, $SS'$ and $T_{ij}T'_{ij}$.
4. 1PN matching fixes the first three. Only $d$ and $e$ remain.

My algebra then agrees with the claim's weights, determinant and excess. A circular orbit gives $P/P_{\rm GR}=1+\tfrac54\eta$, so 3.5 at $\eta=2$.

Assumption 5 also has to include equal $G_N$ and $\alpha_1=0$. Without 1PN matching the bound fails even for healthy Lorentz-invariant theories. If a scalar carries a share $s$ of Newton's force, a circular orbit gives $1-\tfrac56 s$, leaving out dipole radiation. This agrees with Will's Brans-Dicke coefficient $\kappa_1=12+5\bar\gamma+\dots$ with $\bar\gamma<0$ ([1403.7377](https://arxiv.org/abs/1403.7377), eq. 102).

## 3. Is it just the textbook result?

Not quite.

- **Lorentz-invariant case: yes, and empty.** The exchange is $e\,T_{\mu\nu}T'^{\mu\nu}+d\,TT'$. 1PN matching gives $e=2$, $d=-1$, which is Einstein. There is nothing left to bound.
- **So the content is all in the preferred-frame case.** Such media aren't secretly Lorentz invariant. The excess $\eta T_{ij}T'_{ij}+\delta SS'$ is six ordinary scalars $\phi_{ij}$, coupled to stress alone in one frame.
- **The one extra idea:** frame dragging of Einstein's size gives helicity 1 a negative weight, $-4$. Only the stress term can cancel it, so $e\ge2$, and $e$ also sets the tensor power. Neat, but one line.
- **Weinberg and Weinberg–Witten don't forbid $\eta\neq0$.** They assume Lorentz invariance. Here "helicity 1" is just part of $\phi_{ij}$.
- **A warning at nonlinear order.** Pajer, Stefanyszyn and Supeł ([2007.00027](https://arxiv.org/abs/2007.00027)) drop boosts. For massless luminal particles they find that an interacting massless spin-2 particle forces three-particle amplitudes to be Lorentz invariant, "even those that do not involve a graviton". Our matter is massive, so this doesn't apply directly. But $\eta\neq0$ may have no consistent completion (CONJECTURE). The bound would then only ever be an equality.

"Gauge redundancy emerges" is **wording**. Einstein's exchange goes in through 1PN matching, and equality removes the last two numbers. Say "helicities 0 and 1 decouple from conserved sources, at linear order".

## 4. Binding stress, monopole and dipole

- **Binding stress matters and is handled**, but only by assumption 2. $\int T_{ij}=\tfrac12\ddot I_{ij}$ needs the field's own stress, which is as large as $mv^2$. The medium must couple to that stress exactly as it couples to matter.
- **Monopole and dipole: fine at leading order.** On shell $\rho=T_{zz}$, so the scalar monopole is already in the helicity-0 matrix. Total momentum conservation removes the dipole.
- The bound holds at leading quadrupole order, for the same orbit. Say so.

## 5. Priority search (29 December 2026)

Searched: arXiv API (about 20 queries), INSPIRE (all 97 papers citing Will 1977, by title only), Zenodo public records (4 queries), and the web (10 queries). INSPIRE's citation lookup failed for the Hertzberg papers, so I haven't seen who cites them. I couldn't open Will 1977 itself.

| Closest work | What it has | What it lacks |
|---|---|---|
| Hertzberg, Litterer and Sandora, [2005.01744](https://arxiv.org/abs/2005.01744), sections II, III and VII | Drops boosts, demands an exchange with no instantaneous part, and recovers Einstein's exchange. This is assumption 6 | Keeps two modes only. No power bound |
| Dvali, Folkerts and Germani, [1006.0984](https://arxiv.org/abs/1006.0984), section III | Positive norms make Einstein's the "weakest" exchange at fixed infrared $G_N$ | Lorentz invariant. Force, not radiation |
| Foster, [gr-qc/0602004](https://arxiv.org/abs/gr-qc/0602004) | Einstein-aether theories with all PPN values Einstein's, and equal damping on a curve | Mode speeds differ from $c$ |
| Santos de Jesus, Velten and Piazza, [2211.10736](https://arxiv.org/abs/2211.10736) | Treats the wave coupling $G_{gw}$ as free of $G_N$, and bounds the ratio to $10^{-4}$ | No floor claimed |
| Baryshev, [gr-qc/9911081](https://arxiv.org/abs/gr-qc/9911081) | Spin 2 plus scalar: 0.735% excess for PSR 1913+16 | One theory |

We found no earlier statement of the repaired power bound. It follows in a few lines from Hertzberg-style locality plus positivity.

## Verdict

- **As stated: fatal.** Mark it FALSE and keep the counterexample.
- **Repaired with assumption 6: fine**, with the wording fixes above. No earlier example found, but nearly implied by known work.
- **Would specialists care?** A little, as a remark. The useful message is the reverse one: *a binary radiating less than Einstein's rate, with 1PN tests passed, would point to instantaneous (or not light-speed) modes, negative energy, or non-conserved sources.*
- **Chance that a further round gives something specialists would use: 12/100.**
- **Best next calculation:** test whether $\eta\neq0$ survives at cubic order with massive matter. If it doesn't, the bound is empty.
- **What would change my mind:** a consistent nonlinear theory with $\eta>0$, or a bound that still holds when mode speeds differ from $c$.
