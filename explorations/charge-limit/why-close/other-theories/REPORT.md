# The trap rule: check, extension, and test against arXiv:1901.11096
27 December 2026. One agent, no referee. Labels: PROVED (proof written here, unrefereed), NUMERICAL, ARGUED, CONJECTURE, FALSE, KNOWN.
Files: PREDICTION.md (hash 69a5646b...), PREDICTION2.md (hash d94c2ff0... before reading results; a third block added later at 21:49 UTC,
its heading wrongly says 22:00), scripts/, figs.png, dl/.

## Verdict
1. Both identities are correct (PROVED; checked to 1e-40 on exact solutions, two of them non-spherical).
2. W is the right quantity for an extremal dilaton hole (KNOWN mass law). It is NOT the right one for the scalar in 1901.11096, which has a fixed mass.
3. Two Maxwell fields: the rule explains how the bound changes. Dilaton: it gives the right number for alpha<1 but not for a sound reason, and it fails for alpha>1.
4. There is a clean Earnshaw theorem for Lambda>=0, with real exceptions. Its extremal, Lambda=0 algebra is KNOWN from uniqueness proofs.
5. Does not meet the project's bar. Useful to specialists in charged AdS solutions.

## 1. Identities (PROVED)
D dimensions, L = R - 2(d phi)^2 - e^{-2 alpha phi}F^2 - V, static, electric. n=D-1 space dimensions.
kappa = 2(D-3)/(D-2), K = kappa+alpha^2, c = -V/(D-2)+alpha V'/4, E^2 = e^{-2 alpha phi}|dA|^2/N^2, S = ln N+alpha phi.
Field equations: Lap N/N = -V/(D-2)+kappa E^2; div(e^{-2 alpha phi} dA/N)=0; Lap phi + d ln N.d phi = V'/4+alpha E^2.
So Lap S + d ln N.d S = c+K E^2. Put A = e^S W:
  Lap W + d ln N.dW = -W[ c - |dS|^2 + K|dW+W dS|^2 ]            (everywhere)
  dW=0: Lap W/W = -[ c - (1-K W^2)|dS|^2 ].                        The brief's two formulas are D=4, alpha=0 and D=4.
Better form, for a particle of mass m e^{alpha phi}, charge q, U = m e^S - qA:
  Lap U - (d ln N+2 alpha d phi).dU = m e^S[ c - |dS|^2 + K e^{-2S}|m e^S dS - dU|^2/q^2 ]   (*)
  At ANY equilibrium: Lap U/(m e^S) = c - (1-K m^2/q^2)|dS|^2.
So for q^2 = K m^2 the sum is c at every balance point, whatever W is. The brief's condition W = w* is not needed.
c = 3 for V=-6. For the Gao-Zhang potential (28) c depends on phi (alpha=1, L=1: c = 2+e^{-2phi}), so "exactly 3" is only for constant V.
Checks at random points (NUMERICAL, residual < 1e-39): RN-AdS D=4,5,6; charged C-metric with Lambda=-3, 0, +0.01 (not spherical);
Gao-Zhang alpha=0.5,1,1.7; charged dilaton Zipoy-Voorhees alpha=0.5,1.7 (not spherical, V=0). The field equations were checked on each first.

## 2. Is W right?
Yes for the hole. Julie 1711.10769: "m_A ~ [q_A^2 e^{2a phi}/(1+a^2)]^{1/2}" in the extremal limit, and forces "compensate to allow for configurations at rest".
Holes with a>0 are singular exactly at extremality, so read this as "nearly extremal". 1906.02206 eq. 2.1 has the same force balance as the zero self-force case.
A particle with fixed mass sees P = W e^{alpha phi}. Its trap sum is c0-(1-kappa e^{-2 alpha phi}m^2/q^2)|d ln N|^2 - 2 alpha d phi.d ln N, not 3 (PROVED).

## 3. arXiv:1901.11096
Action: R+6-e^{-2 alpha phi}F^2-2(d phi)^2-4|D Phi|^2-4m^2|Phi|^2. V=-6. Phi does not couple to phi. Profile n=8. Bound q_W = Delta sqrt(1+alpha^2).
Two fields: R+6-F1^2-F2^2 plus Phi_1, Phi_2; bound 1/z1^2+1/z2^2 <= 1, z = q/Delta. Nonlinear runs at Delta=2; the onset also at Delta=4.
Not fully blind: I knew a match was reported for alpha<1. No numbers seen.

| Prediction | Paper | Score |
|---|---|---|
| A1 naive: q_W for every alpha | end curve reaches 0.986 q_W (alpha=0.577, a=14), 0.972 (0.9, a=60), 0.862 (sqrt3, a=20, flattening) | right for alpha<1, fails for alpha>1 |
| B3: binding to an extremal lump needs MORE than q_W, since phi<0 inside | always below q_W | FALSE |
| D1 alpha=0.5: within 10 percent of the bound | about 1.5 percent below at 0.577 | right, loose |
| D2 alpha=1: 5 to 18 percent below | q_min = 2.55, 10 percent below at a=10; authors say it looks like 0.9, still rising | right at that a, end value open |
| D3 alpha=2: 15 to 28 percent below | not run; 14 percent below at sqrt3 | sign and trend right |
| C1, C2: circle of a_max, onset q0/cos, q0/sin | their eq. 4.9, same argument | right (exact symmetry) |
| C3, C4: end curve = 1/z1^2+1/z2^2=1 | reached within 0.07 and 0.06 percent | right |
| C6: only one cloud on: still ends | "eventually becomes singular" | right |
(Dilaton figures read off their vector figures.)

**Two fields: explained as far as one field is.**
- Without scalars it is the one-field problem. Some field condenses for every direction t iff z1 cos t>=1 or z2 sin t>=1 for all t, iff 1/z1^2+1/z2^2<=1. PROVED.
- Two heavy clouds in the same place: (1-k)Lap ln N = 3-(1-k)|d ln N|^2, k = m1^2/q1^2+m2^2/q2^2. At the centre this forces k<1. PROVED for dust.
- With one cloud the second field adds a positive term and nothing screens it.

**Dilaton: the rule does not explain it.**
- An uncoupled spherical dust cloud obeys s(k^2 e^{2 alpha phi}-1) = 3-g^2(1-e^{-2 alpha phi}/k^2)-2 alpha d phi.d ln N, k=q/m, g=|d ln N|.
  With the 3 dropped (flat space) no regular cloud exists for alpha>0: PROVED for spherical dust (at the centre k e^{alpha phi}=1, then phi rises outwards and s turns negative). So a cloud much smaller than L should not exist, and such a field should not shrink onto an extremal dilaton lump (ARGUED). This removes the argument's mechanism.
- Dust with mass e^{alpha phi}m obeys s(k^2-1-alpha^2) = 3-(1-(1+alpha^2)/k^2)|dS|^2, so it needs q^2/m^2>1+alpha^2. PROVED for dust.
- Round-sphere stand-in, uncoupled scalar, Delta=2 (NUMERICAL, one code; alpha=0 gives the known 1.121; 70 and 100 points agree at sqrt3). Largest critical q/q_W over drive mu<=8:

| alpha | 0 | 0.577 | 0.8 | 0.9 | 1 | 1.25 | sqrt3 |
|---|---|---|---|---|---|---|---|
| sphere | 1.121 | 1.016 | 0.959 | 0.941 | 0.935 | 0.915 | 0.870 |
| paper, last point | about 1 | 0.986 | - | 0.972 | (0.90 at a=10) | - | 0.862 |
  The sphere has a peak at finite drive for alpha below about 0.9. Above that it climbs to a plateau. That is close to the paper's change at alpha=1 but not proof of the same cause.
- So sqrt(1+alpha^2) is roughly tracked by an uncoupled scalar for alpha<~1 and overshoots after. No exact bound follows. Why the driven profile still nears q_W for alpha<1 is open.
- My follow-up guess E1, that a coupled scalar (m^2 e^{2 alpha phi}, Delta=6) peaks at q_W on the sphere, was FALSE: no peak, and it passes q_W (1.14 q_W at mu=3, alpha=1) and is still rising.
Side note: their text says eq. (dilaton) implies Box phi <= 0. By their equation it is >= 0, which is what their conclusion (phi<0) needs. A slip only.

**What would kill or save it.** For one and two fields: a profile where the end curve settles away from q_W at large Delta by more than O(1/Delta).
For the dilaton: rerun their alpha=sqrt3 case with m^2 -> m^2 e^{2 alpha phi}, heavy field. If that end curve does not move up to q_W, the lump picture is dead for dilatons.

## 4. Earnshaw theorem
**Theorem (PROVED, unrefereed).** Let Omega be an open connected region of a smooth static solution, N>0, purely electric, one Maxwell field, no matter, c<=0 in Omega
(D=4, V=2 Lambda: Lambda>=0). Take a test particle with mass m e^{alpha phi}, m>0, and q^2 >= K m^2. If U has a local minimum in Omega, even a weak one, U is constant in a neighbourhood of that point.
Proof. Expand the square in (*) and move every term with dU to the left: Lap U + B.dU = m e^S[c-(1-K m^2/q^2)|dS|^2] <= 0, B smooth. The strong maximum principle (Hopf), applied in a small ball, gives U constant there. QED. So no isolated minimum, and no sphere or line of minima, exists.
Stability: L = -m e^{alpha phi}sqrt(N^2-v^2)+qA has no velocity-linear term, so the squared frequencies at rest are the eigenvalues of Hess U/(m e^S).
- c<0, or q^2>K m^2 with dS not 0: the sum is negative, so linearly unstable.
- Lambda>0, D=4: the sum is at most -Lambda, so some direction grows at rate at least sqrt(Lambda/3) in local proper time. An extremal charge never stays put in a static patch.
- Lambda=0, q^2=K m^2: at best neutral, as in Majumdar-Papapetrou.
- Lambda<0: at q^2=K m^2 the sum is exactly 3/L^2 (D-1 over L^2 in D). For q^2>K m^2 it is less. Only Lambda can hold such a charge.
Minimum of U or maximum of P? They agree only at P=m/q (U=0). Stability is about U.
**Charge below mass: no theorem.** Counterexample, Lambda=0: outside a charged ball with Q=1.2M, a particle with q=0.5m rests at r=2.334M, radial sum +0.0364 (NUMERICAL). The ball's surface can be anywhere from 0.72M (thin shell, positive bare mass) to 2.33M. KNOWN for RN: Gladush and Galadgyi 1011.0843 find stable rest only for |q|<m, |Q|>M, and unstable for |q|>m, |Q|<M. Both agree with the theorem.
**Where it fails even for q>=m:**
- Magnetic field: adds +B^2 (D=4). A dyonic body, Q=0.3M, P=1.1M, holds a q=m particle at r=1.528M (sum +0.222).
- A second Maxwell field the particle does not feel: adds +E_perp^2. Same example with P read as the second charge.
- A mass that does not follow e^{alpha phi}; and points inside matter, where the density adds to Lap N.
Several Maxwell fields, no dilaton, D=4: the sum is c-(1-m^2/|q|^2)g^2+E_perp^2, with |q|^2=sum q_I^2.
Test particle only: no self-force, size or quantum corrections. General moduli and couplings are not covered.

## 5. Prior work
- **Closest: Kunduri and Lucietti 1712.02668 eq. 23**, F = V +- C psi - 1: "Lap F -+ (C/V) d psi.dF = V|B|^2/(n-2) >= 0", with the maximum principle. This is (*) for q^2=K m^2, alpha=0, Lambda=0, any D, with the magnetic term. So that case is KNOWN as algebra. In the part read they use it for uniqueness, not for a particle at rest.
- Mars and Simon gr-qc/0105023 eq. 29: a dilaton version (their Xi) for selected couplings, same purpose.
- Arsiwalla and Verlinde 0902.0002: a levitating extremal hole with magnetic dipoles raises "an apparent paradox due to Earnshaw's theorem", which "it already seems to evade since it is based on Einstein's gravity". Their case is stationary with magnetic fields. Our magnetic exception shows the static theorem does not forbid it; it does not derive it.
- 1809.04616 Sec. 3.2: outside extremal RN-AdS "all these equilibria are stable" (radial). A special case of ours; no sum rule.
- 1412.1830 has U and test holes (from an earlier note, not reopened). 2303.03524: static two-species dust only if each is counterpoised, Lambda=0. 2105.09800 Sec. 7: test particles with m(phi) in dilatonic (A)dS; no trap sum in the parts read.
- We found no earlier example of: the sum rule at any balance point with Lambda or V(phi); the theorem for q>=m as a statement about particles; the growth-rate bound; the two-cloud derivation of the convex-hull bound; the uncoupled-dust obstruction.
- Searched 27 Dec 2026: 8 web searches, about 25 INSPIRE queries, 6 arXiv, 4 Zenodo. Not GitHub. Zenodo and INSPIRE full-text matching were loose. Bonnor 1993, Stuchlik-Hledik, Ruback, Masood-ul-Alam not opened. Too thin for a novelty claim: needs a full search.

## Limits
Dilaton runs are spheres, not the driven profile. "Critical charge" is a fold in one Newton code. Dust results are for heavy fields; the paper uses Delta=2.
