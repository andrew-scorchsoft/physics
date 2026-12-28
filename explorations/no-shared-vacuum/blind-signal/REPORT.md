# Does the causal-set link rule carry signals correctly in an expanding universe?

Independent (blind) derivation. I did not read the rest of this folder, `registry/` or `RESULTS.md`. No specialist or second agent has checked this.

> **Notes from the main session, 28 December 2026.** This agent hadn't seen [the fourth search](../PRIOR-WORK-4.md).
> - Most of this is KNOWN: [Hamilton](https://zenodo.org/records/23851814) (1 November 2026, not refereed) has the mismatch for any small curved region, and rules out counts of points as a fix.
> - Stable versions of the 4D wave operator have been published since Aslanbeigi and others, by Kaneko and Khedayr, for the average in flat space. So that route isn't blocked by stability of the average. Our R100 is about its noise.

## Answer

**No, except in de Sitter or flat space.** In a spatially flat FRW universe the averaged link rule tends, at high density, to a signal on the light cone with the wrong strength. For a source x and an observer y joined by a light ray,

    R(x,y) = (link rule)/(true) = a(x) a(y) / sqrt( 6 * int_0^1 w(1-w) a(eta_x + w D)^4 dw ),   D = eta_y - eta_x

- **PROVED.** R = 1 for every pair if and only if 1/a is linear in conformal time, which means Minkowski or de Sitter. If matter obeys the null energy condition (Hdot <= 0), then R <= 1, with equality only if Hdot = 0 all along the ray.
- **Size (NUMERICAL).** In our universe R = 0.926 at z = 1 and 0.0047 at z = 1100. Received flux falls by R^2, so sources look 1/R times too far away: 0.17 mag at z = 1.
- **Redshift and direction come out right.** Only the brightness is wrong.
- **No quantum state can fix it.** The error is in the retarded function, so it is in the commutator.
- **Repair.** No rule based only on how many points lie between x and y can fix it. The order of the points inside larger, still thin, intervals does hold the missing information, so a repair exists in principle. It is not a practical rule yet.

## What the papers say

- **Johnston, thesis 1010.5514.** Eq. (3.57), section 3.8: hop a = sqrt(rho)/(2 pi sqrt 6), stop b = -m^2/rho. **PRL 0909.0944**, eq. (17), has the same constants. Check: with V = pi tau^4/24, int_0^inf d(tau^2) exp(-rho V) = sqrt(6/rho), so a<L> tends to delta(tau^2)/(2 pi). Correct.
- The thesis, section 3.13.2, hopes the unchanged rule might work in curved space. It notes that the rule has no tail, and says it is "intriguing to speculate that the causal set propagator might be the physically correct one!"
- **X, Dowker and Surya 1701.07212 (v5)**, d = 4, claim the massless rule (their eq. 30) for:
  - **A Riemann normal neighbourhood**, section 3.2.1, eqs. (57)-(65). This is to first order in curvature, for the conformally coupled field, and *only* if R_ab is proportional to g_ab to that order. The abstract and introduction do not state that condition; the section does.
  - **de Sitter**, section 3.2.2, eqs. (67)-(79): conformally flat patch, extended to global de Sitter by symmetry.
  - **Anti-de Sitter**, conformally flat patch only, section 3.2.2, eqs. (80)-(83).
  - They call the last two "exact results". The massive and general-coupling versions are proposals, not proofs. FRW is not mentioned.
- Their own formulas already contain the start of our effect. Eq. (59) has the true factor 1 + R_ab x^a x^b/12, and eq. (64) has the link factor 1 - R_ab x^a x^b/60. The ratio is **1 - R_ab x^a x^b/10**. Our R expands to exactly this (below). So the failure when R_ab is not proportional to g_ab is implicit there; what we add is the whole light ray, the sign, the numbers and the obstruction.

## Derivation

**Setup.** The metric is a^2(eta)(-d eta^2 + dx^2). Let s^2 = D^2 - r^2 be the conformal interval.

**(a1) True functions.** Conformal coupling: G = delta(s^2)/(2 pi a_x a_y) exactly. Minimal coupling: writing phi = chi/a gives chi'' - Lap chi - (a''/a) chi = 0, so G = [delta(s^2)/(2 pi) + bounded tail inside the cone]/(a_x a_y). The part on the cone is the same. The tail exists unless a'' = 0, and the link rule has none.

**(a2) Thin interval volume.** Near the cone, write s^2 = U V, with U -> 0 and V = O(1), in null coordinates (u,v) and transverse x. At v = wV the interval is x^2 < min(u w V, (U-u)(1-w)V). Integrating over u gives transverse volume proportional to w(1-w) U^2 V, and a depends only on w as U -> 0. Hence

    Vol = (pi/24) s^4 A,   A = 6 int_0^1 w(1-w) a^4 dw.

Then a_hop <L> = a_hop exp(-rho Vol) -> delta(s^2)/(2 pi sqrt A), since int ds^2 exp(-rho pi A s^4/24) = sqrt(6/(rho A)). Dividing gives R. The same R holds for the on-cone part of minimal coupling. **PROVED** for smooth a > 0 at fixed end points off the vertex.

**(a3) When R = 1.** Let f = 1/a.
- *If.* For f linear, Feynman's formula int w(1-w)/[(1-w)f_x + w f_y]^4 dw = 1/(6 f_x^2 f_y^2) gives A = a_x^2 a_y^2.
- *Only if.* For a short pair, R = 1 - (1/5) a f'' D^2 + ... So R = 1 for all pairs forces f'' = 0.
- *Sign.* f' = -H and f'' = -a Hdot, with Hdot the cosmic-time derivative. If Hdot <= 0, f is convex and lies below its chord, so a^4 lies above the de Sitter curve with the same ends and A >= a_x^2 a_y^2. Equality needs f'' = 0 along the whole ray.
- A single pair can have R = 1 by accident if f'' changes sign, which needs the null energy condition to fail somewhere.
- *Match to the paper.* With k affine and lambda the affine length, R_kk lambda^2 = 2 a f'' D^2 to this order, so R = 1 - R_kk lambda^2/10.

**In words.** Matter focuses light. The true signal strength knows about the focusing between the ends. The link rule knows only the volume between them, and matter changes that volume by a different amount.

## (b) Table (NUMERICAL)

Flat, matter 0.315, H0 = 67.4, T = 2.7255 K, 3.046 massless neutrinos (radiation 9.2e-5, included at every z), observer today.

| z | R | flux ratio R^2 | apparent distance 1/R | extra magnitudes | R without radiation |
|---|---|---|---|---|---|
| 0.1 | 0.99906 | 0.9981 | 1.0009 | 0.002 | 0.99906 |
| 0.5 | 0.97797 | 0.9564 | 1.0225 | 0.048 | 0.97798 |
| 1 | 0.92554 | 0.8566 | 1.0805 | 0.168 | 0.92556 |
| 2 | 0.80054 | 0.6409 | 1.2491 | 0.483 | 0.80060 |
| 5 | 0.53696 | 0.2883 | 1.862 | 1.350 | 0.53706 |
| 1100 | 0.004702 | 2.21e-5 | 212.7 | 11.64 | 0.004723 |

Two quadratures (in ln a, and an ODE in eta with Gauss points) agree to six figures.

## (c) Checks (NUMERICAL)

1. **Exact volumes, no thin limit** (`ratio.py`). Vol = int a^4 (overlap of two balls) d eta. I then integrated exp(-rho Vol) across the cone at finite density. As the link width s^2/D^2 shrinks from 3e-2 to 1e-4, the ratio at z = 1 goes 0.91962, 0.92359, 0.92534, 0.92552, heading for 0.92554. The same happens at z = 0.5, 2 and 5.
2. **Direct sprinkling** (`sprinkle.c`, `sprinkle.py`). I sprinkled points near the observer's past light cone, found every link to the observer by checking for blockers, and compared the sum with the true integral. No volume formula goes into the measured ratio. The main case is our universe out to z = 2: about 133,000 points a run, 400 runs. `finite.py` predicts the ratio at that same density from exact volumes.

| bin centre z | R, infinite density | predicted at this density | sprinkled |
|---|---|---|---|
| 0.08 | 0.9990 | 0.9764 | 0.9759 +- 0.0025 |
| 0.24 | 0.9943 | 0.9929 | 0.9919 +- 0.0014 |
| 0.42 | 0.9842 | 0.9837 | 0.9831 +- 0.0011 |
| 0.62 | 0.9677 | 0.9674 | 0.9677 +- 0.0010 |
| 0.84 | 0.9442 | 0.9440 | 0.9430 +- 0.0009 |
| 1.10 | 0.9132 | 0.9131 | 0.9136 +- 0.0010 |
| 1.41 | 0.8744 | 0.8743 | 0.8742 +- 0.0010 |
| 1.79 | 0.8278 | 0.8278 | 0.8274 +- 0.0011 |
| whole cone | 0.9488 | 0.9467 | 0.9463 +- 0.0007 |

   The nearest bin touches the observer, so it is off by a finite-density effect that shrinks as density rises. At ten times the density (20 runs) every bin was within 1.6 sigma of the formula. de Sitter gave 0.9984 +- 0.0035 and Minkowski 0.9979 +- 0.0022 (12 runs each), both consistent with 1.

   *An earlier version.* My first random-number generator gave results that were slightly low in one batch and slightly high in the next (two bins 2.9 sigma high). I replaced the generator, tested whole-cone totals as well as bins, and reran everything; those are the numbers above. I did not find out whether the generator or chance was to blame. The fast link search matched a brute-force one exactly on one sample.
3. **Against the literature.** The short-distance limit matches eqs. (59) and (64) of 1701.07212.

## (d) What it means

- **Brightness.** For waves much shorter than the Hubble length, the field at y is R times the true field, up to corrections of order H/omega from derivatives of R and from the tail. Energy flux carries R^2, so the inferred luminosity distance is D_L/R. **PROVED** at leading order, for the averaged rule.
- **Angles and frequency are right.** The support is still the light cone eta - |x|, so wave crests arrive at the correct times and omega falls as 1/a. Angular sizes are right too. So D_L = (1+z)^2 D_A fails by the factor 1/R, and a black body would look like a grey body: right colour temperature, too faint by R^2.
- **It is a statement about signals.** For a linear field, the change in <phi(y)> caused by switching on a source J is int G_ret J in every state. States differ only in the symmetric two-point function, while the Sorkin-Johnston construction takes G_ret - G_adv as its input. No state choice removes R.
- **It cannot be hidden in units. PROVED.** Suppose R = F(x)H(y) on all null pairs. R -> 1 for close pairs gives H = 1/F, so R(x,z) = R(x,y)R(y,z) along a ray. Cutting the ray into N pieces, each with 1 - R = O(1/N^2), forces R = 1.
- **Limits.** This is a scalar field, not light. It concerns the average over sprinklings; I did not study the noise in one causal set. For a real test, light would need its own causal-set rule. If light did follow this rule, 0.17 mag at z = 1 is far from subtle, but I did not compare it with data.

## (e) Can the web repair it?

**What cannot work**

1. **Any rule that uses only the number of points between x and y** (links, or any fixed weights f(n)). **PROVED** where the integral converges: near the cone n is Poisson with mean rho pi s^4 A/24, so the average depends on a(eta) only through A. Once the constant is fixed in flat space, the answer is the same wrong R.
2. **Correcting with data from near the two ends only. PROVED.** Change a(eta) in the middle of the ray and keep it fixed near the ends. The true strength 1/(a_x a_y) is unchanged and A changes, but the correction factor cannot change.
3. **Any fixed linear sum of chain counts, sum c_k C_k.** Derived by a scaling argument, not refereed, for sums that converge in flat space. All such sums share one ratio, with short-distance form 1 - R_kk lambda^2/8, slightly worse than links (0.911 at z = 1, numerically).

**What can work**

The mean number of k-chains in a thin interval is proportional to

    int w_1 (w_2 - w_1) ... (1 - w_k) prod a^4(w_i) dw_i

(for k = 1, 2 by direct integration; for higher k by repeating the same step). This is the series solution of a vibrating-string equation, psi'' = lam a^4 psi with psi(0) = 0 and psi'(0) = 1. At large lam,

    psi(1) -> exp(sqrt(lam) int a^2 dw) / (2 sqrt(lam) a_x a_y).

The prefactor is exactly the missing 1/(a_x a_y). So the chain counts of a thin interval with *many* points determine the right strength. NUMERICAL check: this recovers a_x a_y to 0.025% at z = 1 and 0.1% at z = 2 for lam (int a^2)^2 = 10^6.

A link's own interval is empty, so use a slightly larger one: move y (or x) a little until the interval holds n0 points, with n0 large but the interval still thin. R barely changes.

**Simplest candidate (CONJECTURE).** Weight pairs with about n0 points between them by r^(-21/4), where r = 20 C_2/n^2 is the number of ordered pairs relative to flat space. This cancels the error at first order for steady focusing:

| z | link rule R | corrected |
|---|---|---|
| 0.5 | 0.978 | 0.999 |
| 1 | 0.926 | 0.990 |
| 2 | 0.801 | 0.942 |
| 5 | 0.537 | 0.739 |

r itself agreed with direct sampling of thin intervals (z = 2: 0.9713 +- 0.0041 against 0.9695). The corrected values are r and R combined by formula, not a full simulation of the rule. The cost is high: r moves only 1.3% at z = 1, while one interval of about 2,000 points scatters by 4%, so many must be averaged. Raising a noisy r to a power also adds a bias.

**Another route.** Invert the Benincasa-Dowker wave operator, which is built from interval counts. A solution of the right local wave equation has the right strength on the cone. But Aslanbeigi, Saravani and Sorkin (1403.1622, section 3.5) found that the averaged minimal 4D operator has a pair of unstable modes, and found no stable choice in 4D. That route is blocked unless a stable version is found.

## What this leaves open

- Is there a causal-set rule for a massless field that is right on the cone in FRW, uses few points, and has bounded noise?
- Beyond FRW, the same thin-interval argument suggests R = [6 int w(1-w) Delta_xy^(3/2) (Delta_xz Delta_zy)^(-1/2) dw]^(-1/2), with Delta the van Vleck determinant and w the affine fraction. This is a sketch (CONJECTURE). It would mean that vacuum tides, such as those near a black hole, also spoil the rule at second order in curvature.
- What would change our mind: a causal-set author showing that the rule is meant only as a local one, to be composed over short hops, or a sprinkling in which the averaged links do not follow A.

## Not done

I ran one arXiv listing search for papers with "causal set" and "Green function" in the abstract (28 December 2026). None of the titles was about 4D FRW. The nearest was Kastrati, 2608.18753 (abstract read only): in 1+1 dimensions, a link-based rule picks up an effective curvature coupling of 1/6. But that is not a full search for earlier work. Run one before calling any of this new.

## Files

`ratio.py` / `ratio.out` (formula, table, exact volumes); `sprinkle.c`, `sprinkle.py` / `sprinkle.out`; `finite.py` / `finite.out` (sprinkling prediction at finite density); `repair.py` / `repair.out`.
