# Has the tidal sum rule been published already?

D259 · 29 December 2026 · Claude Code agent, priority searcher

**Verdict.** The core is KNOWN. The sum rule is Reisenegger (1994). The f-mode form $\lambda\omega_f^2=I$, and its use to explain I-Love, is Chan et al. (2014). The inequality $\omega_{\min}^2\le I/\lambda$ follows in one line from equations both papers print. We found no earlier example of it written down for a self-gravitating body, nor of its use on planets or clocks. A paper announced as "to appear" may contain it.

Notation: $J=\int\rho r^2dV$, so $I=\tfrac23J$ for a sphere. $m_p$ is the $p$-th energy-weighted moment of the quadrupole strength.

## Verdict per item

| Item | Verdict | Closest source |
| --- | --- | --- |
| (a) sum rule $\sum s_n=I$ | KNOWN, with $J$ written instead of $I$ | Reisenegger 1994, eqs 11-16 |
| (b1) $\lambda=I\langle1/\omega_n^2\rangle$ | Trivially implied | Chan et al. 2014 eq. 5.7, with Reisenegger eq. 16 |
| (b2) $\lambda\omega_{\min}^2\le I$ | Trivially implied. Known in other fields. No earlier example found for stars or planets | Same pair; Onishi & Fu eq. 10; Zambelli & Stringari eqs 4, 13 |
| (b3) equality for the uniform incompressible sphere | KNOWN | Reisenegger eq. 19; Chan et al. sec. V |
| (c) explains f-I-Love | KNOWN | Chan et al. 2014, abstract and sec. V |
| (c') the size of the deviation, as a spread of $1/\omega^2$ | No earlier example found with $I$. The same reading exists one rung up | CompactHedron eq. 3.38 |
| (d) bound on a planet's gravest period from $k_2$ and $I$ | No earlier example found | Lau et al. 2015 has the mode sum only |
| (e) link to clocks | No earlier example found | none |
| Ground-state variance bound | KNOWN in general form | arXiv:2512.24790v1, sec. 1 |
| Rotating form | Ingredients KNOWN; the polar-inertia form not found | Lai 2021 eqs 11-16 |
| Companion chain with $\lvert W\rvert$ | Right-hand side KNOWN; the chain and the floor on $\lambda$ not found | Chandrasekhar & Lebovitz 1962 eq. 42 |

## What the closest papers say

**Reisenegger 1994**, ApJ 432, 296 (scan, all six pages read). The mode moments $M_{nl}$ are the coefficients of $\nabla(r^lY_{lm})$ expanded in modes. The norm is $N_l^2=\frac{l(2l+1)}{4\pi}\int\rho r^{2l-2}d^3x$ (eq. 12). Then $\sum_n|M_{nl}|^2=1$ (eq. 16). At $l=2$ the integral is $J=\tfrac32I$, so this is item (a).

- They assume the modes are complete. If not, $=$ becomes $\le$. Their conclusion calls it "a rigorous upper limit (and probably the exact value)". Our inequality survives either way if the static response is the mode sum.
- They say the derivation extends to stars that are partly or wholly solid.
- Eq. 18 gives every higher moment. The paper has no inverse moment, no Love number and no mention of the moment of inertia.

**Chan, Sham, Leung & Lin 2014**, arXiv:1408.3789v2. Eq. 5.7 writes the static response as $\sum|\langle\nabla(r^lY_{lm})|\xi_n\rangle|^2/\omega_n^2$ and calls it exact. They then keep only the f-mode and get $\lambda_l\omega_l^2=\frac{4\pi l}{(2l-1)!!}I_{2l-2}$ (eqs 5.1, 5.8, 5.10). At $l=2$ this is $\lambda\omega_f^2=I$. They state it as approximate, for "quasiincompressible" stars. They do not say that it is an inequality, or that the exact statement is an average.

**Stated since.** The sum rule is also used in Weinberg et al. (arXiv:1107.0946, eq. A17) and in arXiv:2305.08401 (appendix), both citing Reisenegger. Mode sums for $k_2$ are standard: Andersson & Pnigouras (arXiv:1906.08982), Pnigouras et al. (arXiv:2205.07577v2 eq. 4.18). Lai 2021 (arXiv:2103.06186) gives the rotating mode sum (eq. 11) and its two-f-mode form (eq. 16).

## The 2026 bounds papers

All four use positive spectral weight, as we do. None has the $I$-weighted rule or $\lambda\omega_{\min}^2\le I$. Below, $\lambda_0$ is the static and $\lambda_2$ the $\omega^2$ coefficient.

| Paper | What it bounds | Has $I$? |
| --- | --- | --- |
| Kehagias & Riotto, arXiv:2607.26686v2, eqs 4.3, B.10 | $\lambda_2\le(\lambda_0-\lambda_\infty)/\omega_{gap}^2$ | No |
| Kehagias & Riotto, arXiv:2610.08546v1, eq. A17 | The same at Newtonian order | No |
| Apostolidis et al., "CompactHedron", arXiv:2609.36025v1, eqs 3.37-3.38, 5.4 | $\omega_{\min}^2\le\lambda_0/\lambda_2$, with $\lambda_2/\lambda_0=E[1/\omega^2]$ | No |
| McLoughlin & Solon, arXiv:2611.33285v1, eqs 44-45 | $0\le\omega_1^2\lambda_2\le\lambda_0$ for Newtonian stars, with a relativistic correction | No |

- Their averages are weighted by static response. Ours is weighted by inertia. Theirs is the harmonic-mean reading one rung up the ladder.
- The CompactHedron paper says it gives an upper bound on the lowest mode. By log-convexity $\lambda_0/\lambda_2\le I/\lambda_0$, so theirs is tighter. Ours needs only static data.
- McLoughlin & Solon note that $\lambda(\omega)\to0$ at high frequency in Newtonian gravity. They do not give the next term, $-I/\omega^2$, which is the sum rule. They also find that the high-frequency limit is negative in general relativity, so the rule should not be carried over to compact stars.
- **Main risk.** CompactHedron ref. 25 is Creminelli, Longo, Salehian, Santoni & Senatore, "Positivity bounds on tidal Love numbers in weakly gravitating compact objects", "to appear". We could not find it posted. A high-frequency sum rule would be a natural ingredient. Check again before any claim.

**Vorel, Zenodo 25658866** (26 December 2026; Letter and appendix text read). It gives a lower limit on tidal deformability for a cap on $g=d\ln\zeta/d\ln r$, a clock-rate slope inside the star. The one-sign argument is about fluid layers, not modes. It has no sum rule, no $I$, no mode-frequency inequality and no harmonic mean. Its Newtonian floor is $\Lambda_2(\max m/r)^5>(5\sqrt{17}-19)/12$. That is a different floor from the one with $|W|$ below. It is the nearest link between tides and clocks we found, but not ours.

## The chain $\omega_{\min}^2\le I/\lambda\le\frac45|W|/J$

- **Right-hand side: KNOWN.** Chandrasekhar & Lebovitz 1962, ApJ 135, 248, eq. 42: $\frac45\mathfrak W/I$, their $I$ being our $J$. They use the tensor virial theorem and say it has no strict minimal basis. Chandrasekhar 1964, ApJ 139, 664, eq. 53 gets it for all $l$ from a variational principle. Zhao & Lattimer (arXiv:2204.03037) eq. 19 repeats it. All use it as an estimate of the f-mode.
- **Middle step: standard elsewhere.** It is $m_1/m_{-1}\le m_3/m_1$. Zambelli & Stringari (arXiv:cond-mat/0107464) print that as eq. 13 for trapped gases, and say it bounds the lowest mode better.
- **The chain for stars, or $\lambda\ge\frac56J^2/|W|$: no earlier example found.** It follows from Reisenegger eq. 18 ($k=1$), Chandrasekhar eq. 53 and Cauchy-Schwarz. We did not open Tassoul's book, so this is a gap.
- **Check, NUMERICAL.** For an $n=1$ polytrope in units $GM/R^3$: $\omega_f^2=1.5055$ (Lai 2021, Table 1), $I/\lambda=1.5085$, $\frac45|W|/J=1.5303$. The order is right and the first gap is 0.2%.

## Same mathematics in other fields

- **Solids.** Onishi & Fu (arXiv:2401.04180v4) eq. 10: $E_g\le\hbar\sqrt{ne^2/(m\chi)}$, from the f-sum rule and static polarisability. This is our inequality with charge in place of mass.
- **Nuclei.** Bohigas, Lane & Martorell 1979 and Lipparini & Stringari 1989 are the standard sum-rule reviews. We saw only abstracts and citations.
- **Gravitational polarisability.** Szekeres's model, as given in arXiv:gr-qc/0307077 eq. 35, has $\epsilon_g=\frac14mA^2c^2N/\omega_0^2$. That is inertia over frequency squared for one oscillator. We did not open the original.
- **Variance bound.** arXiv:2512.24790v1 prints $\mathrm{Var}(A)\le\langle[A,[H,A]]\rangle/2\Delta_A$ for any observable, and calls the skeleton of the argument "folklore". So the ground-state variance bound is KNOWN in general form.

## Planets

Lau et al. 2015, GJI 202, 1392, eqs 73-74, write static Love numbers as mode sums. They find that one mode, read as ${}_0S_2$, gives about 95% of $h_2$. The first 100,000 characters (read through a summarising tool) have no $I$, sum rule or bound. Older geophysics (Gilbert, Dahlen, Wahr) was searched for but not opened.

Two physical cautions. Low-frequency g-modes or core modes can be the true minimum, so the bound is then loose and does not constrain ${}_0S_2$ itself. A measured $k_2$ includes anelastic softening, which the theorem leaves out.

## Search record and wording

Searched 29 December 2026: web search, arXiv API, Zenodo records, GitHub search, and Semantic Scholar's list of papers citing Reisenegger 1994 (16 returned; OpenAlex counts 26). Some arXiv author queries returned nothing and may have failed. Google Scholar was not available.

Safe wording: "The sum rule is Reisenegger's and the f-mode relation is Chan et al.'s. Read together they give an exact average and an inequality. We found no earlier example of that inequality, or of its use for planets or clocks." It should be credited as a corollary, not presented as a new theorem.
