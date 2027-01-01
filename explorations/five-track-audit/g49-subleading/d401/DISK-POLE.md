# D401: physical spinor numerator at the closed collision of the disk

**Status:** exact local CFT/Clifford calculation and endpoint integral; physical
external matter representatives at nonzero null momenta; conditional matching
to the full finite vertex and coordinate Jacobian. Not a determination of the
thesis annulus sum, not a proof of the physical half-order correction, and
not specialist-refereed.

## Source and scope

Agmon, [*D-instantons and String Field Theory*](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763) (2023), chapter 2, especially (2.63),
(2.173)–(2.174), (2.177), and Appendix A (A.28), (A.31), (A.34)–(A.36),
(A.40) and (A.52); [Agmon–Balthazar–Cho–Rodriguez–Yin, arXiv:2205.00609](https://arxiv.org/abs/2205.00609),
Appendix C.16–C.18. The primary thesis specifies alpha-prime = 1 unless
otherwise stated, and the exponent printed in (2.174) is p·k. For general
units call the actual exponent s = alpha-prime p·k. D392's
check_blind_rwall.py instead uses alpha-prime = 2, and calls the
code dot product pk; its s = 2 pk is the same exponent. Below the OPE is
given in units where s=p·k. Normalise against the leading two-point
spinor contraction, not an arbitrary bare spinor trace.

The question is whether the disputed integrated term in the matter disk
vertex is absent, belongs to the collective-coordinate theta map, or is
already a change of the external closed dilatino variable. This note
computes the singular collar numerator before making any such assignment.

## 1. Use a physical NS–R wavefunction

Use complex Euclidean null momenta; all products are bilinear and the
physical analytic continuation is taken only after the calculation. Write
P=slash p, K=slash k, L=slash ell, Q=slash q, with
p²=k²=ell²=q²=0, p·ell=k·q=1. The closed NSNS matter polarisation is
e=(eta−ell p−p ell)/sqrt(8). For a chiral coefficient row λ obeying
λ K=0, take
`U_rho = λ (Gamma_rho−k_rho Q)`.
Then k·U=0 and U_rho K=0; its gamma trace is 8λ. The uncorrected
U=λ Gamma_rho has trace 10λ but U_rho K=2k_rho λ, not zero. Neither
trace normalisation alone nor testing the latter's correlator makes it
physical. These transversality checks use precisely the two conditions
in thesis (A.31) for the on-shell standard (-1,-1/2) matter vertex (A.30);
this version is physical without extra ghost terms in this picture. The
simple gamma polarisation displayed in (A.34) needs the appropriate
completion. Equivalently D392/BLIND-THETA established a separate
reference-free, ghost-completed representative by a direct BRST contour
check. The present test uses the transverse matter representative, not
that alternative.

## 2. Independent singular numerator

Double the D-instanton disk on the plane using (A.40). On the matter
representative the two colliding holomorphic operators are the
picture-raised dilaton and the NS dilatino (and their spin mirror
partners); the open Goldstino is far from the collision. The simple
matter-current action on the NS index, with the common momentum-current
normalisation removed, is
```text
F^mu_rho = k^mu U_rho + U^mu p_rho − (p·U) delta^mu_rho.
J^nu = (P Gamma^nu − p^nu)/2.
B^nu = k^nu I − J^nu.
```
The first two nontrivial terms follow by contracting
: p·psi psi^mu : with psi^rho. The relative minus sign on the row-spinor
current is fixed by Lorentz covariance: [J^nu,Gamma^rho] =
eta^{nu rho}P−p^rho Gamma^nu, so the NS-index variation, row-spinor
variation −U_rho J and opposite action of the open spinor exhaust the
gamma intertwiner's variation. This avoids setting the spin-current sign
from the desired final result. Products of the two simple poles, with
the by-ghost zero at collision, leave one simple modulus pole.
For the ordinary matter vertex, raised ghost terms have the wrong
total superghost charge against the three standard external states.
This observation is **not** valid for the alternative ghost-completed
dilaton/dilatino vertices.

Let a=ell·k and define N_e by contracting F^mu_rho B^nu Gamma^rho with
sqrt(8)e_munu and dividing by the leading trace 8. The exact Clifford
reduction gives
```text
N_eta = −s λ (I+QP)/2
N_{ell p+p ell} = s λ [2a I + (LP−I)/2]
N_e = −s λ [2a I + (LP+QP)/2].
```
The ordinary scalar term is −2sa, exactly
2 sqrt(2) e_munu k^mu k^nu in thesis (2.174). The remaining two terms
are not scalar constants as matrices on spinors. For independent
comparison repeat the same contractions with bare U=λ Gamma_rho and
divide by 10 instead: N_eta=−s λ/2 and
N_e=−s λ [2a I+LP/2]. This reproduces the LP term of D392 but loses
the QP piece. The executable check computes each projected numerator
directly with exact ten-dimensional Clifford matrices, for two
independent reference choices on each leg. It is not an assertion
on the output of the earlier D392 code.

## 3. Exact endpoint and what the pole can decide

With R=(1−y)/(1+y), a lower cutoff y0 and Re s>0,
```text
s integral_{y0}^1 R^s dy/(1−y²) = R(y0)^s/2.
```
This is the elementary incomplete beta integral obtained with u=R;
the same formula holds with any fixed closed-collar entry y*>y0. Thus
the spin numerator gives −R(y*)^s λ(LP+QP)/4 there, and the scalar
numerator gives −a R(y*)^s λ. The analytic soft limit is finite and
not zero. Expanding the numerator at s=0 before integrating would erase
it. The meromorphic coefficient of 1/s of this *particular term*,
however, is exactly zero. The LP term is a pole-cancelled finite
boundary contact, not an on-shell factorisation residue. This supports
the existence of the omitted matrix in the unsubtracted finite matter
vertex, not a separate pole exchange justified by on-shell residue.

In the same convention the term carries trace −4 in the 16-component
chiral spin space because tr(LP)=16; LP is twice a rank-eight
projector. The difference in D392's two theta-map assignments is
therefore 4π in its S units: keeping the LP trace changes 16π to 12π.
This is a statement about the candidate local map, not a proof that
either number is correct for the full physical sum.

Gauge/reference test: choose ell'=ell+h, where h·p=0 and ell'²=0.
The difference of LP terms is HP with vanishing chiral trace. For
q'=q+j with j·k=0 and q'²=0 the difference is JP; its chiral trace is
16 j·p, in general nonzero. This contribution has external-dilatino
reference dependence. A momentum-dependent polarisation reference
cannot be identified blindly with a 16-by-16 off-shell collective
coordinate map. The exact reference-variation check provides a
necessary consistency test of the two proposed allocations; removing
the LP term with a finite contact subtraction, if that convention is
chosen, requires the compensating external source/field transport.
Simply subtracting an ordinary Laurent pole does not remove it.

## 4. Direct diagnostic against the earlier finite disk engine

D392/check_blind_rwall.py constructs AS1 and AS3 using the bare
gamma λ. An exploratory rerun of only its y=.4 bulk quadrature
used the identical seeded polarisation, 12 boundary nodes and six
circle-averaged PCO nodes. Another run changed only R to
R_rho−k_rho(λ slash q) and the leading normalisation 10π to 8π;
q was a null vector proportional to (1,i,0,...).
Both conditions k·U=0 and U K=0 were checked numerically. Three
spinor-component ratios from each run:

| closed representative | bare | transverse matter dilatino |
|---|---|---|
| (i) eps | −38.69976+67.35544i; −40.07591+65.76166i; −18.14774+50.84477i | −38.89716+67.00646i; −39.82831+65.55662i; −19.42147+54.18841i |
| (ii) alternative ghost dilaton | 9.55068; 9.55068; 9.55068 | 9.36880−0.37286i; 9.81429−0.22835i; 8.28518+3.32563i |

Refining the transverse calculation to 24 boundary nodes and ten PCO
nodes gives eps = [−38.89716029+67.00646282i, −39.82830919+65.55661888i,
−19.42147076+54.18841659i] and (ii) = [9.36880182−0.37285768i,
9.81428545−0.22834881i, 8.28518187+3.32562615i]. This is stable at
about 3e−6 absolute or better under that refinement. Reproduce the
independent exact test with `python -B check_disk_pole.py`; add
`--finite-diagnostic` for the optional finite-point test, which uses
the unchanged D392 source and applies the indicated minimal patch only
in memory. The latter uses 24 boundary nodes/ten PCO nodes for both
variants.

This diagnostic is not a final integration or proof
about the completed ghost dilatino. It demonstrates that the earlier
bare numeric agreement is insufficient even for the full finite
bulk matrix of (ii). Re-running the wall, kappa exchange, two-point
calibration and correct ghost-completed alternative dilatino in the
same coordinate section is necessary before transporting its theta
values. In particular, the two external representatives cannot be
compared by replacing only the closed NSNS dilaton while leaving the
dilatino bare. This is a limitation of BLIND-RWALL, not a refutation of
D392/BLIND-THETA. The latter explicitly tested both transverse and
reference-free ghost-completed dilatini and found the same coefficient
of LP in its *full* residual map, with a reference-dependent QP structure
removed in the latter representative. Our direct collar confirms both
structures prior to two-point subtraction, in agreement with that
qualitative identification. It does not independently reproduce the
full ghost-completed residue, or prove BLIND-THETA’s assignment of QP
to the x-map and LP to the theta-map.

## Decision

The direct matter OPE supports the LP contact which was missing from
(2.174), and exhibits a required additional QP term in the physical
dilatino representative. It distinguishes this contact from a
massless Laurent residue. It does **not** distinguish 12π from 16π as
a physical collective-coordinate assignment. The needed further
test is the closed-source/relative-field change for the *same*
finite disk/PCO section: compare both physical representatives,
including the ghost completion and their two-point map, with whole
closed propagator subtraction specified. The independent exact
formula above fixes the spin-matrix variation that this comparison
must reproduce. No full sum is claimed.
