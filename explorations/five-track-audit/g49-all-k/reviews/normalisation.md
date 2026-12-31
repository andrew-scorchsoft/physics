<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Agent L: observable normalisation and localisation limit
Blind derivation: derivation.md (written before opening the repo's G49 or audit files). C=C_D2=pi^3 tau2, V=Vol(SU(k)/Z_k), X_k = Z_k / [2^{3k^2+6k-3} pi^{9k^2/2+2k-1} C^{3k^2/2} sqrt(k) V].

## Result
Ahat_k = 4 pi^4 alpha'^4 tau2^-2 e^{2 pi i k tau} X_k K(s^2+t^2+u^2), hence A2/A1 (stripped) = X_2, prefactor exactly 1.
SWY print X_k/k because (4.14) has k^{-7/2}; the correct power is k^{-5/2}. Authors' X_2=2: gives 2 (printed: 1). X_2=3/2: gives 3/2 (with printed prefactor: 3/4).

| Claim | Verdict | Basis |
|---|---|---|
| All 2, pi, tau2, alpha' powers of (2.13),(2.24),(2.27),(4.4),(4.14),(4.21),(4.24) | PASS | norm.py exact |
| k^{-7/2} in (4.14),(4.17), k^{-3/2} in (4.21), p(k)/k in (1.3),(4.24) | FAIL, critical, factor k | x_cm k^2, theta_cm k^-4, Vol k^-1/2; cluster ratio exactly 1; Sen 2104.15110 has 5-8-1/2 for 10+16 modes |
| Moment 2^6 k^2 C^2 | PASS if Z[zeta] is constant near 0 | k=1 direct: 64 C^2 |
| Sign in (4.19) exp(+2kCJ^2) | FAIL for the printed source; harmless at 4th order | exp(-2kCJ^2) |
| sqrt(k) in (4.23) | PASS | limit prefactor and Weyl volume both give it |
| k=1 anchor 4 pi^4 | PASS | Z_1 direct; theta integral; tensor=24K numerically |
| g^2=4h^2 below (2.4) | typo, should be 4h | annulus would be h^4 |
| 2^-6 in (3.4) | typo, should be 2^-2 | (3.9) uses 2^-2 |
| C->0 at fixed FI gives X_2=3/2 | PASS (numerical 1.5000000000, density exactly |Riem|^2/2 of Eguchi-Hanson) | eh_run.py |
| (C.27): (eps,m)-dependence vanishes so Z=2 | FAIL as statement on the undeformed integral | X_2^def=2+m(m-e)/(2 e1 e2), residue.py |
| Limit selects the fermion phase | FAIL (it cannot) | same 3/2 for relative phase 1,-1,i,-i |
| Repo tail bound (fixed FI) | PASS on the steps checked; not all 25 classes re-derived | tailtest.py, by hand |
| X_2=3/2 at zero FI for SWY's physical action | OPEN here | needs Ward identity and phase identification |
| Absolute amplitude | OPEN | assumptions below |

## Repo comparison (pin)
manuscript.tex eqs (budget),(ck),(x2),(eh), README 'External insertions', tail/REPORT.md, core/REPORT.md: factors identical to mine (192 zeta^4/rho^12, 16pi^2, 2^23 pi^23 C^6, factor 16, C^6 scaling, R^{5-6-12+4}=R^-9).
normalisation.py: exit 0 but is bookkeeping, not evidence: the integral 3*2^18 pi^23 C^6 and the CM formula are typed in, so 'Conditional ratio 3/2' is an input echoed back. Its source test checks derivatives of an assumed Gaussian.
Not stated by the repo: the xi^1 contour phase. int dxi^1 exp(C xi^2/4) is imaginary, one phase i per U(k) generator, and it must cancel against x^0 for all k^2 modes. 'Ghost and Wick factors give i once' omits it. With the opposite xi^1 orientation A2/A1 changes sign. The standard (Sen) co-orientation gives +.

## Unverified physical assumptions
xi^1/vartheta and x^0 contours; annulus normalisation of the measure (including no extra constant for k>1; supported by clustering); real Euclidean matrix cycle; leading order in g_s only (other disks, two-photon disks, annuli with photons are down by powers of g_s, by power counting only); published w^4 and mixed-disk values (checked k=1 magnitudes only); adjoint/fundamental phase; V_- coefficient checked in magnitude; constancy in FI.

## Reproduce (agentL, venv python)
norm.py; tens.py; eh_run.py; residue.py; tailtest.py (includes negative controls: SU(2) instead of SO(3) orbit -> 3; one extra det G^-1 -> 0.135; z=0 -> 0). Their scripts: theirs.txt (numpy 2.6.0, scipy 1.18.1, not the pinned 2.3.5/1.17.0), all exit 0.

## Not done
Finite-coupling FI constancy; full tail class table; independent worldsheet correlators; k>=3; full check.py runner.
