# Charged Earnshaw theorem in general relativity: search and hostile check (27 December 2026)

One agent: own derivation first, then the authors' version. No specialist has checked it.

## Verdict
- **The theorem stands, with changes to the wording.** The identity, signs, factors, maximum principle and growth bound are all right.
- **Novelty: PARTLY KNOWN.** The q=m, Lambda=0 algebra is in print, and so is the maximum principle on it. A 2014 theorem then gives instability at once. Round black holes are done case by case. We found no earlier example of the general statement (any q>=m, Lambda>=0, no symmetry, about a particle at rest).
- **It does not meet the project's bar.** It is a one-page result for specialists.

## Part by part
| Part | Verdict |
|---|---|
| Identity at a balance point | stands |
| No local minimum for q^2>=m^2, Lambda>=0 | stands, including weak and degenerate minima |
| "Unless constant nearby" | right, but can be sharpened: only if Lambda=0 and either q^2=m^2, or N and A_t are both constant |
| No minimum means unstable | conclusion stands; the authors' argument covers only the linear cases. Extra step below |
| Growth rate >= sqrt(Lambda/3) | stands, and can be made stronger |
| Lambda<0, q=m: curvatures add to exactly -Lambda | stands |
| Dimension D, and dilaton with mass m e^{alpha phi} | stands. A fixed-mass particle is NOT covered with a dilaton; the short claim must say so |
| q<m can rest stably | needs a change: in the round examples the minimum is a whole sphere, neutral sideways. Isolated minima do exist (below) |
| "Any combination of static gravity and electric fields" | too broad. Add: at a point with no matter, no magnetic field, no second Maxwell field |
| Covers electrons and protons | true as classical point charges only |

## Corrected statement
Let Omega be a connected open region with metric -N^2dt^2+g, N>0, solving the Einstein-Maxwell equations with Lambda>=0, field F=dA, A=A_t(x)dt, and no other matter in Omega. Sources outside can be anything static. Take a point test particle, m>0, charge q of either sign, q^2>=m^2 (G=c=1, extremal hole Q=M), and U=mN-qA_t.
1. If U has a local minimum in Omega, even a weak one, U is constant in Omega. That needs Lambda=0 and either q^2=m^2, or N and A_t both constant.
2. If U is not constant, every balance point is Lyapunov unstable.
3. At a balance point with a=|grad ln N| (the acceleration needed to stay at rest), the fastest linear growth rate s in local proper time obeys **s^2 >= [Lambda + (1-m^2/q^2)a^2]/3**.
4. The threshold is sharp: for every |q|<m there are local source-free static electric regions (Lambda=0) where U has an isolated strict minimum.

## Proof
Field equations, phi=A_t: Lap N=|d phi|^2/N-Lambda N, and Lap phi=dN.d phi/N. Put d phi=(m dN-dU)/q:

  Lap U - b.dU = -m Lambda N - (m/N)(1-m^2/q^2)|dN|^2 <= 0,  b=[(1-2m^2/q^2)dN+(m/q^2)dU]/N.   (1)

This holds everywhere in Omega, not only at balance points, and b is smooth there. There is no zeroth-order term, so Hopf's strong principle applies: an interior local minimum makes U constant near the point. The set where U takes that value as a local minimum is then open and closed, so U is constant in Omega. Then (1) forces Lambda=0 and (q^2=m^2 or dN=0; if dN=0, the N equation gives d phi=0). This is part 1.

Motion: L=-m sqrt(N^2-|v|^2)+q phi has no term linear in v, so there is no gyroscopic or magnetic force. At energy E0=U(p) the path in proper time obeys exactly the natural system x''=-grad W, with |x'|^2/2+W=0 and W=[1-(E0+q phi)^2/(mN)^2]/2=(U-E0)/(mN(p))+higher order. The linear squared rates are the eigenvalues of -Hess U/(mN). By (1) they sum to Lambda+(1-m^2/q^2)a^2, and the largest is at least a third of that. This is part 3, and part 2 whenever the sum is positive.

If the sum is zero, then Lambda=0 and either q^2=m^2 or dN=0 at p. Static solutions are analytic (Tod 0704.2508), so U-E0 has a first non-zero homogeneous term U_k, k>=2.
 - q^2=m^2: (1) is Lap U=b.dU, so U_k is harmonic and takes negative values.
 - dN(p)=0: then d phi(p)=0. Let j be the lowest order of the pair (N,phi) beyond constants. N_j and phi_j are harmonic. If k=j, U_k is harmonic. If k>j, the leading part of (1) gives Lap U_k<=0. A nonzero homogeneous polynomial with Lap U_k<=0 has mean <=0 on spheres, so it takes negative values.
So U_k has no minimum, and Kozlov's theorem gives a path leaving p: unstable. QED.
I read Kozlov's result as quoted by Rauch (flat kinetic term) and in the zbMATH review ("natural mechanical systems"), not in the original.
"Not a minimum" alone is not enough for smooth potentials: Rauch Sec. 2.2 gives a stable non-minimum. If U is constant the particle is neutral: a kick makes it drift away.

Sharpness: for Lambda=0, in Weyl coordinates with psi=ln N, the equations are Lap psi=e^{-2psi}|d phi|^2 and div(e^{-2psi}d phi)=0 on flat space. Axis values are free and fix the solution. Take psi=az and phi=[mN-m-wz^2]/q on the axis, 6w=m(m^2/q^2-1)a^2. Then U=m+w(rho^2+z^2)+..., an isolated minimum. Checked by series for m=2, q=1, a=1/3 (U=2+(rho^2+z^2)/9). This is a local solution; its sources are not described.

## Checks run (scripts/, 30 to 40 digits)
- (1) against field equations computed from the 4-metric: charged C-metric with Lambda=0.2 and a charged Curzon solution (both non-spherical), and Reissner-Nordstrom-de Sitter; five (m,q) pairs each: residual below 1e-164.
- Hessian at real balance points on the C-metric axis, Lambda=0, 0.1, -0.2: sum matches. For Lambda=0.1, q=m the sum of U curvatures is -0.1 with separate values (-2.370, 1.135, 1.135). Bound obeyed.
- RN-dS in D=5,6 and dilaton holes with alpha^2=1/3, 3: residual below 1e-164. In D the rate is at least sqrt(2Lambda/((D-1)(D-2))).
- The authors' two exceptions reproduce: r=2.3338, sum +0.0364 (Q=1.2M, q=0.5m); r=1.5283, sum +0.2218 (Q=0.3M, P=1.1M, q=m).

## Edge cases
- Magnetic field: adds |B|^2 to the sum, and adds velocity forces, which can stabilise a maximum (Penning trap). No theorem.
- Charge of either sign: fine, only q^2 enters.
- N->0: excluded; b blows up. U can be lowest at a horizon, which is falling in, not rest.
- Stationary (rotating) spacetimes: not covered. Twist changes the N equation and adds gyroscopic forces.
- Matter at the point: adds 4 pi(rho+sum of pressures) and any charge density. Traps are then possible, so it says nothing about electrons inside atoms or solids.
- Neutral particles and 0<|q|<m: no theorem.
- Out of scope: self-force, radiation reaction, spin, size, polarisability, quantum effects, time-dependent (Paul) traps.
- |q|<m is not exotic: one electron charge on more than 1.86 micrograms already has q<m. Such a body is not a point charge, though.

## Is it more than ordinary Earnshaw?
As c->infinity it becomes Lap U=0, ordinary Earnshaw with Newtonian gravity in empty space. What is added:
- The sum is strictly negative, not zero. The a^2 part is not even gravity: it appears in flat space in an accelerating frame (Lap N=0, G->0). The field's own gravity gives back only m^2/q^2 of it. That exact competition is why q=m is the threshold, which I think is the most interesting point.
- Sizes: Earth's gravity gives at least 1.9e-8 per second (about 1.7 years). Lambda in our universe gives 1.8e-18 per second. The gravity term wins unless a is below about 1e-9 m/s^2. Both are far below real trap frequencies: no useful observable.
Not deep: two lines of algebra plus Hopf. Possible users: people working on charged particles near black holes ("chaos bound", which needs unstable balance points), static charged black hole solutions with Lambda, and hovering charges in AdS, where it says a trap for q>=m needs Lambda<0, magnetism, a second field or matter.

## Search
**Nearest three**
1. Kunduri and Lucietti, arXiv:1712.02668, Lemma 2, eq. 23, F_+- = V +- C psi - 1: Lap F_+- -+ C grad psi.grad F_+-/V = V|B|^2/(n-2) >= 0, then "By the Hopf maximum principle F_+- cannot attain a maximum in the interior of Sigma". With B=0 this is (1) for q=m, Lambda=0, any D. Used for black hole uniqueness; no particle.
2. Rauch, "Earnshaw's Theorem in Electrostatics and a Conditional Converse to Dirichlet's Theorem", 2014, doi 10.5802/slsedp.56. Theorem 1.2: if non-constant V satisfies P V=0 for a real second-order elliptic P, any equilibrium of x''=-grad V "is unstable". Flat, no relativity. **Not in the authors' notes, and must be cited**: with item 1 it gives the q=m, Lambda=0 case at once.
3. Zhao, Li and Lu, arXiv:1809.04616. RN: "Since lambda is always real, the equilibria are all unstable". RN-dS: "all the equilibria are unstable. This is of course consistent with the known fact that a positive cosmological constant cannot balance the matter". Extremal RN-AdS: "all these equilibria are stable". Radial motion round one hole; no general theorem.
**Also close**
- Stuchlik and Hledik 2001 (abstract only): "Any charged particle can be in an unstable equilibrium state between the black-hole and cosmological horizons of asymptotically de Sitter spacetimes", with an outer stable state in AdS.
- Gladush and Galadgyi 1011.0843: opened. Stable only for |q|<m and |Q|>M. The citation is right.
- Giddings, Kachru and Polchinski hep-th/0105097 eq. 2.30: the same kind of identity for a D3-brane, Lap(e^{4A}-alpha)=...+e^{-6A}|d(e^{4A}-alpha)|^2+... A cousin worth a line.
- Mars and Simon gr-qc/0105023 eq. 29: dilaton version, for uniqueness.
- Arsiwalla and Verlinde 0902.0002: say their levitating hole "already seems to evade" Earnshaw "since it is based on Einstein's gravity". The theorem shows that for static electric fields that reason is not enough; their case is stationary with magnetic fields.
- Bonnor 1993 (abstract only): "Stability to radial displacements is investigated."
**Opened or text-searched with no such theorem:** Perry-Cooperstock gr-qc/9611066, Bini-Geralico-Ruffini gr-qc/0608139, Alekseev-Belinski 0706.1981, Manko-Ruiz 0910.2022, Beig-Schoen 0811.1727, Beig-Gibbons-Schoen 0907.1193, Andersson-Schmidt 0905.1243, Galloway-Miao 1412.1062, Dias et al 2303.07361, Chrusciel-Tod gr-qc/0512043, Cruz-Lima-de Sousa 1912.08600, 2508.10258, Horowitz et al 1412.1830, LeFloch-Rozoy 2611.31019 (November 2026; force on a neutral test particle in Schwarzschild-de Sitter).
**Where:** INSPIRE (about 35 queries, citation lists of 1712.02668, 1809.04616, 0811.1727 and Stuchlik-Hledik; the last searched by title words only for 1809.04616), arXiv listing search, OpenAlex (and the citation list of Rauch), Zenodo, GitHub, 13 web searches, all on 27 December 2026.
**Not read:** full text of Bonnor 1993, Stuchlik-Hledik 2001, Ruback 1988, Masood-ul-Alam 1992, Kozlov 1986, Azuma-Koikawa. Preprints.org 202610.2611 (October 2026, "Mathematical Structure of Charged-Particle Dynamics in Curved Spacetime") blocked access; its abstract covers Reissner-Nordstrom only ("every sub-extremal equilibrium is unstable"). INSPIRE full-text and Zenodo matching were poor; arXiv has no full-text search. The repulsive-force literature was only fetched (1906.02206), not read through.

## Fairest one-sentence claim
"We found no earlier example (searched 27 December 2026) of the statement that, in any static, purely electric, matter-free region with Lambda>=0, a point charge with q>=m has no stable rest position, with the growth-rate bound and the proof that q=m is the exact threshold; the q=m, Lambda=0 identity and the maximum-principle step are Kunduri and Lucietti's, and the round cases were known."

## Worth a paper?
Not on its own as a headline. It would make a fair 3 to 4 page note (Classical and Quantum Gravity, General Relativity and Gravitation), or better, a section of the charge-limit paper. It needs first: Bonnor and Stuchlik-Hledik in full, the 2026 preprint in full, and a fresh referee for the parts I added (degenerate instability, sharpness, stronger rate). Nobody has checked those.
