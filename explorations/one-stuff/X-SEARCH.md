# X-SEARCH: has anyone used frame dragging to weigh gravitons in screened gravity?

D263 · 29 December 2026 · Claude Code agent, priority searcher and referee on use. No specialist has checked this.

**Claim tested.** In screened quadratic DHOST theories with $c_T=c$, dragging outside Earth is $\mu=G_{gw}/G_N=1+\gamma_0$, with $\gamma_0=\alpha_V-3\beta_1$. LARES 2 then gives $\gamma_0=0.001\pm0.0022$.

## Short answer

- **Priority:** the formula is **implied** by published equations. I found **no earlier example** of the LARES step in screened theories.
- **Main problem:** the **double pulsar** already limits $G_{gw}/G_N$ to about $10^{-4}$ (arXiv:2211.10736). That is roughly 35 times tighter than LARES 2.
- **Use:** small.

## 1. Who has what

| Paper (opened) | What it has | What it lacks |
|---|---|---|
| Anson & Babichev, 2005.05990 | Dragging equation, source strength $1/(f+2XA_1)$ (eqs. for $K_1,K_2$). Absorbs the changed constant in $J$ if the density profile is unknown, and finds no extra PPN constraint | $G_{gw}$; Earth's known $J$; LARES |
| Dima & Vernizzi, 1712.04731 | $\gamma_0=(8\pi M^2G_N)^{-1}-1=\alpha_V-3\beta_1$; Hulse-Taylor range $-0.0075$ to $0.0025$, assuming no scalar radiation | Dragging |
| Langlois et al., 1711.07403; Crisostomi & Koyama, 1711.06661 | Screened $G_N$; the first gives $G_{gw}/G_N=1+\Xi_0$ | Dragging |
| Crisostomi, Lewandowski & Vernizzi, **1903.11591** | Theories with no graviton decay: $\beta_1$ limits from Cassini and pulsar | Dragging |
| Hirano, Kobayashi & Yamauchi, 1903.08399 | Same class: $G_{gw}/G_N=1-\beta_1$ outside, after a tuning | Dragging |
| **de Jesus, Velten & Piazza, 2211.10736** | Double pulsar: $G_{gw}/G_N$ from 0.99975 to 1.00007 (figure caption; the equation drops a minus sign); $\beta_1\lesssim10^{-4}$ | Dragging |
| **Saito, Yao & Kobayashi, 2402.10459** | **Closest.** The same identity, unstated, for the unscreened cousins (below) | Vainshtein screening; dragging |
| Kobayashi & Takadera, 2607.09098 | Multipoles aren't screened (section 2) | Any dragging limit |
| LARES 2, *Nature*, s41586-026-10715-0 | $\mu=1.001\pm0.001\pm0.002$; applied to Chern-Simons gravity | Horndeski, DHOST |

(1909.00881, listed in the task, is a different paper.)

**The closest paper.** With $c_T=c$, Saito et al. give $G_{gw}/G_N=(1+\alpha_H)^2-\beta_3/2$, $\gamma=1+\alpha_H$ and $\alpha_1=4(2\gamma^2-\gamma-1-\beta_3)$. Put these into $\mu=(1+\gamma+\alpha_1/4)/2$ and you get $\mu=G_{gw}/G_N$ exactly (my algebra). They note that $\gamma$ and $\alpha_1$ limits beat the pulsar limit there, and that pulsars assume no monopole or dipole waves.

**Searches (29 December 2026).** INSPIRE: all 12 citations of Anson-Babichev and four other citation lists, by title, plus full-text pairs of LARES, LAGEOS, Gravity Probe B or Lense-Thirring with Horndeski, DHOST or Vainshtein. Also arXiv, web and Zenodo. INSPIRE's full text is incomplete, and I didn't open Anson's thesis. Nothing ties lunar gravitomagnetism to $\gamma_0$.

## 2. Is it sound?

**Is Earth's $J$ independent of $G$? Yes, in the way that matters.** Satellites give $J_2=(C-A)/MR^2$. The precession constant gives $H=(C-A)/C$. So $C/MR^2=J_2/H$ needs no model of Earth's interior. It matches the $J$ LARES 2 uses to about $3\times10^{-4}$. Errors in laboratory $G$ cancel, because $GJ$ only needs $GM$. W-BOUND is right here.

**A new worry.** 2607.09098 finds that Earth-like quadrupoles are *not* screened when $\alpha_H$ or $\beta_1$ is non-zero. But with $c_T=c$, $\alpha_V=-\alpha_H$, so $\gamma_0=-\alpha_H-3\beta_1$. **Every theory with $\gamma_0\ne0$ is therefore in the affected class.** So:

- $J_2$ (satellites) and $H$ (Moon and Sun) sample different distances, so the $J_2/H$ step needs redoing.
- Satellite geodesy may limit these theories far better than dragging does. The authors propose this test; I found no one who has done it.

**Moving Earth.** The dragging equation is for a star at rest in the scalar background. If $\alpha_1=8\gamma_0$ holds for a moving one, as in the unscreened cousins with $\gamma=1$, $\alpha_1$ limits beat LARES 2 again.

## 3. Is $\gamma_0$ still free?

| Constraint | Effect |
|---|---|
| Wave speed (GW170817) | $\alpha_V=-\alpha_H$. Two numbers left, $\alpha_H$ and $\beta_1$ |
| No graviton decay (1809.03484) | $\alpha_H=-2\beta_1$, so $\gamma_0=-\beta_1$ |
| Normal gravity inside matter (1903.11591) | $\beta_1\ge0$, so $\gamma_0\le0$ |
| Cassini, generic case (1903.11591) | $\beta_1\lesssim10^{-5}$ |
| Tuned case, light bending normal | Only $G_{gw}/G_N$ limits it: $7.5\times10^{-3}$ (Hulse-Taylor), about $2.5\times10^{-4}$ (double pulsar) |
| Spherical collapse, no-decay case (2504.12656) | $\beta_1<10^{-7}$ today, for one assumed $\alpha_B$ and time dependence |
| Wave-driven instability (1910.14035) | Hits $\lvert\alpha_H\rvert\gtrsim10^{-20}$ |

The decay limit has an escape: the theory may fail below LIGO frequencies, as 1809.03484 says. Then $\gamma_0$ is free again.

**Recent values.** 2501.10659 quotes $-0.05<\alpha_H<0.26$ and $-0.08<\beta_1<0.02$. The Planck fit 2205.11559 finds $\beta_{1,0}=0.032^{+0.013}_{-0.016}$. 2605.13937 takes $10^{-3}$ to $10^{-5}$, guided by pulsars. I found no DESI-era fit giving $\alpha_H$ or $\beta_1$.

## 4. Would $2\times10^{-3}$ help?

| Limit on $\gamma_0$ | Value (1σ) | Assumes |
|---|---|---|
| Double pulsar, 0.999963(63) | $(-3.7\pm6.3)\times10^{-5}$ | Screened orbit, no scalar waves |
| Hulse-Taylor 2016, 0.9983(16) | $-0.0017\pm0.0016$ | Same |
| LARES 2 | $0.001\pm0.0022$ | Screening at Earth, standard multipoles |

In the tuned class LARES 2 gives $\beta_1<0.0034$ at 2σ. Hulse-Taylor gives 0.0075 (old) or 0.0049 (2016), and the double pulsar 0.00016.

**What remains.** Scalar waves can only add to the energy loss. So the pulsar's *upper* limit on $\gamma_0$ stands whatever they do. Only negative $\gamma_0$ can hide, if scalar waves make up the lost tensor power. That is the sign no-decay theories need. LARES 2 caps it at about 0.35% (2σ). But such a match would be a coincidence, and cubic screening strongly suppresses scalar waves (cited in 1712.04731).

**Who might use it.** Kobayashi and Takadera, in a follow-up on Earth's field. The LARES 2 team, whose only application was Chern-Simons gravity. It wouldn't change a cosmological fit.

## Corrections for W-BOUND

1. Add the double pulsar limit, 2211.10736. Hulse-Taylor isn't the current rival.
2. Cite 2402.10459 for the unscreened identity, and 2607.09098 for the multipole caveat.

## Leaves open

How far do Earth's measured gravity harmonics, at several altitudes, limit $\alpha_H$ and $\beta_1$? This looks like a stronger use of the same satellites. Does $J_2/H$ still give $C/MR^2$ there?

**Verdict:** formula **implied**; LARES step, **no earlier example found**. Holds under its assumptions, low value, not worth a paper alone.

**Chance a further round gives something specialists would use:** 7/100 for the dragging limit. Perhaps 30/100 for the harmonics question.

**Best next calculation:** Earth's $\ell=2$ field from 2607.09098, at several orbits.

**What would change my mind:** a healthy screened theory whose pulsars must emit scalar waves at the $10^{-3}$ level.

**Safe wording:** "In screened quadratic DHOST theories with $c_T=c$, published equations imply that LARES 2 gives $\gamma_0=0.001\pm0.0022$ if Earth's multipoles are standard; this doesn't assume negligible scalar radiation, but is about 35 times weaker than the double pulsar limit, which does; we found no earlier paper that uses frame dragging this way."
