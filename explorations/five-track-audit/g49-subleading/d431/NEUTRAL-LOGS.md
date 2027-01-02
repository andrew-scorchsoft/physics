# The three neutral logarithms on one D3-brane

**Result.** The massless Maxwell loop gives the same log-to-disk ratio, $3/(\pi y)$, in all three channels. That is **half** what $-\frac12\log(y|\eta|^4)$ needs in flat non-compact space. At the same order, bulk supergravity exchange between two disks supplies an equal second half in each channel. The totals are $4\pi^4$, $\pi$ and $1$, all $6/(\pi y)$ times the disk, as the conjecture requires.

Status: direct one-loop calculation by one AI agent, with [script](check_neutral_logs.py). Not seen by a specialist. The neutral logs say nothing about instanton coefficients.

## Conventions

Those of [REFERENCE](../d425/REFERENCE.md), with $M^2=\sqrt y/\alpha'=1$, $T=(2\pi)^{-3}$, $2\kappa^2=(2\pi)^7$. "Log" means the coefficient of $\log(\Lambda^2/(-s))$, which is also that of $\log\mu^2$ for a cut-off $\mu$. Write $X=\langle12\rangle^2[34]^2$.

| | disk | open loop | bulk exchange | total |
|---|---|---|---|---|
| $F$ | $2\pi^5y/3$ | $2\pi^4$ | $2\pi^4$ | $4\pi^4$ |
| $f_1$ | $\pi^2y/6$ | $\pi/2$ | $\pi/3+\pi/6$ | $\pi$ |
| $E_R$ | $\pi y/6$ | $1/2$ | $1/2$ | $1$ |
| ratio to disk | 1 | $3/(\pi y)$ | $3/(\pi y)$ | $6/(\pi y)$ |

## Open loop

**$F$.** Expanding DBI gives tree $X/(2T)$ (checked numerically). With $K=X/4$ it reproduces the leading term of SWY (5.3), $16\pi^3K$, so the tension is fixed twice. The multiplet sum across a cut is $\delta^8(Q)$ times a constant. The identical-state factor $1/2$ and bubble $1/16\pi^2$ give
$$\tfrac12\,\frac{1}{4T^2}\,\frac{X}{16\pi^2}\sum s^2\log\frac{\Lambda^2}{-s}=2\pi^4K\sum s^2\log\frac{\Lambda^2}{-s}.$$
Elvang et al. 2006.08928 (5.12), (C.39) have the same structure and factor for unit tree coupling. Their (C.3) has tree $X$; I get $X/2$ from (C.1) at $\Lambda^4=T$. They say they suppress the prefactor, so I use only the structure. Using $X/T$ would double $F$ and also contradict SWY's disk.

**$f_1$.** The final-state cut multiplies the elementary amplitude by $\frac12\frac{1}{2T}\frac{s^2}{16\pi^2}\log$. Since $t_E^2=s^2/4$, this is $(\pi/2)t_E^2\log$.

**$E_R$, two methods.**
1. The Weyl anomaly gives $L=\frac{c}{32\pi^2}W^2\log$ with $c=6/120+4/40+1/10=1/4$. On tangent shear $W^2=\mathcal C_R$, and the disk Lagrangian is $E_R\mathcal C_R/64\pi^2$. Hence $E_R=\frac12\log$.
2. Direct cuts of a unit shear graviton, in units $\kappa^2s^2$: scalars $6/30$, fermions $4/10$, photons $2/5$, total 1. Again $E_R=\frac12\log$.

BBG (4.12), (4.14) agree: after Poisson summation their loop-to-tree ratio is $3/(\pi y)$ per $\int dt/t$.

## Bulk exchange

One transverse-momentum integral over a bulk propagator between two disks is of annulus order. LSWY §2.5 (Figure 6) notes that such exchanges behave like loops. Since $\int d^6q/(2\pi)^6\,q^{-6}=\log\Lambda^2/128\pi^3$, they also give $p^4$ logs.

* **$F$:** dilaton plus axion exchange gives $\kappa^2Xs^2/128\pi^3$, which is $2\pi^4K$ times $s^2$. Graviton exchange gives the same in the crossed channels.
* **$E_R$:** the shear is a minimal scalar in $H=1+4\pi/r^4$. The second Born term gives $1/2$.
* **$f_1$, A:** the scalar scatters once on the brane, then makes two photons. The large-$q$ expansion gives $s-k_\perp^2/3=2s/3$, hence $\pi/3$. The same elastic phase reproduces $b_{1,1}=-1/6,-1/24,-1/60$ in Gubser–Hashimoto hep-th/9805140, Table 1, when doubled by the $r\to R^2/r$ symmetry.
* **$f_1$, B:** each photon turns into a two-form, and the pair meets the bulk $\phi H^2$ vertex. This gives $\pi/6$.

**My mistake, recorded.** I first omitted B and found $5/6$ of the required $f_1$. The mismatch sent me looking for it, so B was not found blind. Its value has no adjustable factor. It deserves a fresh check.

## From scale to $\log y$

**Non-compact.** The string cut-off is $1/\alpha'$ and $\alpha's=\sqrt y\,s/M^2$. A log coefficient $\beta$ therefore contributes $-\frac12\beta\log y$. The open loop alone gives $-\frac14\log y$ in units of $E_R$. The total gives $-\frac12\log y$. LSWY (3.11) has $-\frac\pi2\log y$ in $f_1$, as found here for the total. Its text attributes this to the open loop, which alone supplies half with an $\alpha'$ cut-off.

**One small transverse circle**, as in BBG and CSKS (3.22). Open winding modes cut the loop off at $M_w^2=(R/\alpha')^2$. At fixed Einstein radius $p^2/M_w^2\propto y$, so the open loop alone gives the full $-\frac12\log y$. The bulk integral is then five-dimensional and has no $p^4$ log. The two regimes agree, with the second half coming from different places.

## What this supports, and what it does not

* It supports one common neutral function in the three channels: both halves separately have a common ratio.
* A "Maxwell loop only" account is wrong by 2 in non-compact space. It is right with the winding cut-off.
* The link to $\log y$ assumes that $\alpha'$ (or $M_w$) is the only cut-off. I did not evaluate the string annulus, or its finite constants.
* Modular invariance with a harmonic charged part fixes the log from the disk slope. So these values are a necessary condition, now met. They do not exclude extra charged terms, such as cusp forms or a common instanton correction.

**Left open.** Does the full annulus with one closed and two open vertices reproduce $\pi/2+\pi/3+\pi/6$ and, for all three channels, the same finite constant per disk slope? A mismatch would be a neutral counterexample to a single function.

Sources opened: SWY 2602.21281v1, LSWY 1503.02077v3, BBG hep-th/9903210, CSKS 2612.27028, Elvang et al. 2006.08928v3, Gubser–Hashimoto hep-th/9805140. No full prior-art search was made, so no claim of novelty.
