# Sharp butterfly-velocity bound at fixed charge ratio
Notation: d=n+1, k=n-1, xi=mu rho/(Ts)=H-1, a=alpha=k xi/d, delta=2n v_B^2, x=1-f, tau=-log f, c=C/C_h,
g=u+w, R=C b^d/q. Hypotheses are those of Gravity 05 secs 2 and 4 (neutral scalars, one electric flux, Z>0, flat target,
u->0 in the UV, eta*e in the form domain, E>=0). AI-derived, unreviewed.

## Theorem (PROVED given those hypotheses)
Every homogeneously stable solution has, for a<1,
    v_B^2 >= (n+1)/(2n) * exp[-2a/(1-a)] = (n+1)/(2n) * exp[-2(n-1)xi/((n+1)-(n-1)xi)].      (S)
n=2: v_B^2 >= (3/4) exp[-2xi/(3-xi)], xi<3. Strict when xi>0.
Contrapositive: with Lq=log[(n+1)/(2n v_B^2)], xi >= (n+1)/(n-1) * Lq/(2+Lq).
Expansion: (n+1)/(2n) [1-2a+(2/3)a^3+...]. The old linear bound is right through O(xi^2) and never better.

### Proof
Exact relations: R'=d-g, R(0)=0, R(1)=delta, R>=0, hence int_0^x g dx' <= d x.  (*)
For eta(0)=1, eta=O(sqrt f) at the horizon, E>=0 reads (Gravity 05 eq. 12, rederived)
    kH >= int c [ k(-(eta^2)') + g G + 2 w eta'^2 ] dtau,  G = -(eta^2)' - 2 eta'^2,  '=d/dtau.
Trial: t1=2a/(1-a); eta=1-(1-a)tau/2 for tau<=t1; eta=(1-a) exp[-(tau-t1)/2] after. It is C^1, since eta(t1)=1-a.
G=(1-a)[eta-(1-a)/2]>0 for tau<=t1 and G=(1-a)^2 e^{-(tau-t1)}/2 after. As c>=1, w>=0 and int k(-(eta^2)')=k:
    int g G dtau <= k xi = d a.
Let W=G e^tau, so int g G dtau = int g W dx. For tau<=t1, W'=(1-a)e^tau[eta-(1-a)]>=0; after t1, W=W1 constant.
Integrate by parts and use (*):  int gW dx >= W1 int g dx - d W1 x1 + d int_0^{t1} G dtau,  x1=1-e^{-t1}.
Direct integration gives int_0^{t1} G dtau = 2a-a^2-a(1-a) = a. So int g dx <= d x1 and delta=d-int g >= d e^{-t1}. QED
Equality would need R=0 on 0<x<x1, impossible for a regular solution with xi>0.
Several scalars are covered: only chi=eta e is used.

## Sharpness
Explicit three-piece state: RN (u=0, c=H-xi (b/b1)^{n-1}) to b1; throat u=d, c=1, R=beta, q ~ b^d, until log(1/f) has grown by t;
then u=0, c=1. With x1=beta(H/d-xi/2n):
    delta = beta + d(1-x1)e^{-t},   log(b2/b1)=(1-x1)(1-e^{-t})/beta.
Its form reduces to  E/(nC_h) = d eta2^2 - d(1-a) eta1^2 + 2d int eta'^2 dtau, with minimum d eta1^2[2/(t+2)-(1-a)].
So stability holds iff t<=2a/(1-a), exactly. As beta->0, delta-> d exp[-2a/(1-a)].
Status: this calculation is exact for piecewise data (degenerate where u=0). That smooth u>0, K>0 states inherit it is a
standard small perturbation at strict slack t<t1 which I have not written as a full epsilon argument; it is NUMERICALLY confirmed
by the analytic profiles in throat.py (Riccati and sign counts on 4k, 16k and 64k cells, all without negative directions).

For a>=1 the infimum is 0, not attained (PROVED by a smooth zero-cost family). Take u increasing from 0 to d a and
c = S int_l^inf exp[-int(k+u)] dl', l=log b. Then w>0 and C(k+u+w)=const, so e.Le=0 and
E = int b r|e|^2 eta_b^2 >= 0. In the sharp-step limit (Y=b_h/b1)
    delta=beta Y^{-d(a-1)}, 1=beta[H/d-xi/2n+(1-Y^{-d(a-1)})/(d(a-1))].
Truncation at finite b_h shifts xi slightly below its limit, removable by adjusting u_inf.
For a<1 the same family gives v_B^2/v_neutral^2 -> 1-a: explicit, simple, not optimal.

## Fixed horizon area as well
Lam=C_0 b_h^d/d (Gravity 05's H/lambda). For fixed xi with a>1 the least speed scales as Lam^{-(a-1)+o(1)}, Lam->infinity.
Lower side PROVED from Gravity 05's refined trial: delta>=d e^{-L}[(L-1+e^{-L})^2/D+L+1-a A(P)], D=1/2+log Lam,
A(P)=L+(3+log P+1/P)/2, L=(a-1)D+m log D, m>a/(2(a-1)). Upper side: the family above.
Their explicit exponent kappa=2a-1 is not sharp. The sharp prefactor at finite Lam is OPEN, as is the rate at a=1.
For a<1, the approach to (S) in the family needs log Lam ~ 1/beta, i.e. an exponentially small horizon radius ratio.

## Numbers (n=2)
| xi | old 3/4-xi/2 | sharp infimum | smooth stable state, throat.py (eps=0.002) | Reissner-Nordstrom / Gubser-Rocha |
|---|---|---|---|---|
| 0.1 | 0.700000 | 0.700019 | 0.700108 | 0.731707 |
| 0.3 | 0.600000 | 0.600553 | 0.600679 | 0.697674 |
| 1 | 0.250000 | 0.275910 | 0.277737 (eps=0.01) | 0.600000 |
| 2 | none | 0.013737 | 0.014370 | 0.500000 |
Other n: n=3 xi=0.4 gives 0.404654 against 0.404354; n=3 xi=1 gives 0.090688 against 0.090224; n=5 xi=0.75 gives 0.085119 against 0.081201.
stable-state.csv: xi=0.14818, v_B^2=0.687708, bound 0.675975. Full curve: vmin.csv.
Adversarial test: 12000 random states, n=2,3,4; 7068 stable; none below (S).

## Error caught on the way
My first random test showed 305 "stable" states below the bound. All were artefacts: the usual LDL pivot p=a-b^2/p loses all digits
when the stiffness is about 1e13 (a feature at x about 1e-12). The explicit trial vector had negative energy on the same grid.
The cancellation-free recursion r'=delta+k r/(k+r), p=k+r, removes them. stable.py's `negative` uses the vulnerable
recursion; on its smooth state the entries are moderate, but it should not be reused on throats.

## Limits
- Necessary condition from one trial; sufficiency only for the homogeneous scalar block. Finite-momentum, vector and thermodynamic
  stability of the extremal throats is untested.
- The extremal states are bottom-up, with couplings reconstructed from the solution. They need very long throats
  (log q_h about 1470 at xi=2, eps=0.002), scalar range sqrt(2nd) log(b2/b1), and very large variation of Z. They need not have a UV completion.
- Fixed nonzero scalar sources are excluded: eta(0)=1 is then not an allowed variation and (S) is not claimed.
- Double precision, not interval arithmetic. No literature search for the bound was done here.
- The SLP optimiser suggested in the task was not needed once the control problem was solved, so there is no independent optimiser run.

Files: verify_symbolic.py (e.Le identity for n=2,3,4 and proof algebra), throat.py/throat.log, families.py/families.log/vmin.csv,
adversary.py/adversary.log, lam.py, check_state.py. probe.py and dbg.py document the pivot artefact.
