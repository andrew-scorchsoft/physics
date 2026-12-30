# Blind calculation: which KK charges have a superextremal particle?

Conventions: left = bosonic side, right = supersymmetric side. R5 = radius of the circle carrying holonomy g once. KK charge q means momentum p = q/(N R5), so a state is kept when its g-phase is e^{2 pi i q/N}. Zero winding = untwisted sector.
Derived at string tree level; lattice facts are exact integer computations. Not refereed.

## General result

**Threshold.** For pure KK charge, Q_L^2 - Q_R^2 = 2nw - (P_R^2) = 0, so |Q_L| = |Q_R| = |q|/(N R5). The two-derivative extremal mass, dilaton and radion included, is M_ext = max(|Q_L|,|Q_R|) = the BPS bound. A state with w=0 has M^2 = (q/N R5)^2 + m_6^2. Hence superextremal <=> m_6 = 0 <=> saturates M = |q|/(N R5).

**Massless in 6D.** Need right-moving ground state (8v+8s) and N_L - 1 + P_L^2/2 = P_R^2/2 = 0:
- N_L=1, P=0: 24 oscillators, 4 spacetime (phase 1) and 20 internal (eigenvalues of g on the left 20-plane);
- N_L=0, P_L^2=2: roots. Excluded if the coinvariant lattice C has none.

If l runs over left exponents (always including 0) and r over right ground-state exponents, the occupied charges are

  S = {l + r mod N}.

**Internal momentum in C.** It is not conserved after the orbifold, so orbit sums of P_L in C do have zero total charge and do supply every phase. But with no roots the first are P_L^2=4, N_L=0. Level matching then forces N_R=1 (above ground), so m_6^2 = 4/alpha'. They are non-BPS and strictly subextremal. States with P_R nonzero: in case 1 P_R is conserved (so charged); in case 2 it is not conserved, but m_6^2 >= 2 P_R^2/alpha' >= 1/alpha' in the k=24 model below.

**Completeness.** Every q is realised by one-string states (N_L=2 has every phase in every model below), so the N-fold refinement is right at w=0. ĝ has order N, not 2N: x.g^{N/2}x is even on all of the lattice (checked).

**Twisted sectors** carry w = r/N, a separate conserved charge, so they cannot fill pure-KK gaps.

## Case 1: 1^4 2^-2 4^-2 8^4, N=8

Characteristic polynomial Phi_1^4 Phi_4^2 Phi_8^4. The four +1's in Gamma^{20,4} are the right-moving plane, so no left vector survives. There is no eigenvalue -1. Right phases are trivial (16 supercharges). Twisted vacuum energy -1/8: level matching holds.

| q mod 8 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| half-BPS multiplets | 4 | 4 | 2 | 4 | **0** | 4 | 2 | 4 |

- Pure KK charge: superextremal unless **q = 4 mod 8**. C has 17,400 norm-4 vectors (orbits of length 8 and 4), all massive.
- Each of 1,...,7 has a multiple equal to 4 mod 8; 8Z has the graviton tower. **k = 8**.
- Other charges allowed: with P_R nonzero and Q^2<0, N_L = 1 + |Q^2|/2 - P_N^2/2 can be >= 2, all phases occur and the states are BPS, so q=4 is filled. With only untwisted winding, P_R=0 and nw>0, the bound M^2 <= Q_L^2 again needs N_L + P_N^2/2 <= 1, so the q=4 gap persists.
- Full charge lattice Λ: any v in 8Λ is an invariant even-lattice vector with trivial phase. N_L=0 (v^2>=2), 1 (v^2=0) or 1+|v^2|/2 (v^2<0) is superextremal, so coarseness is 8 there too.

## Case 2: order 24, right angles (1/6,1/6)

**Conditions.**
1. g is in O(Gamma^{20,4}) with eigenvalues e^{±i pi/3}, twice each, on the positive 4-plane. Right spinors then have phases 1 (half) and e^{±i pi/3}, so 8 supercharges. The characteristic polynomial must contain Phi_6^2.
2. The purely left-moving lattice has no roots.
3. No left eigenvalue 1, if no 6D vector multiplet is to survive.
4. Total order 24, and level matching, possibly with a longer shift.

**Construction (exact).** Sampling Co0 on the Leech lattice gave 160 characteristic polynomials. For those with a Phi_6^2 factor and order 24, I set F' = ker Phi_6(g) and found an anti-isometry of its discriminant group commuting with g. Regluing with F' sign-flipped gives an explicit even unimodular lattice of signature (20,4) with integral g. C sits in the Leech lattice, so has no roots. Three candidates:

| Frame shape | left polynomial | left +1's | lambda | missing q mod 24 | k |
|---|---|---|---|---|---|
| **1^2 2^-1 3^-2 4 6 8^-2 12^-1 24^2** | Phi_12 Phi_24^2 | 0 | 3 | **8, 12, 16** | **24** |
| 4^-1 8^-1 12 24 | Phi_3^2 Phi_12^2 Phi_24 | 0 | 12 | none | 1 |
| 1 3^-1 4 6 8^-1 24 | Phi_1^2 Phi_2^2 Phi_3 Phi_4 Phi_12 Phi_24 | 2 | 3 | none | 1 |

Not exhaustive: root-free C whose g does not extend to the Leech lattice was not classified. Conditions 1-4 do not fix k; the characteristic polynomial does.

**First model.** Left exponents: 0 (x4); 2,10,14,22 (x1); the eight units mod 24 (x2). Right exponents: 0 (x8), ±4 (x4 each). Thus S = L + {0,±4}, and massless states number

q=0..23: 32,24,12,16,16,24,8,24,**0**,16,12,24,**0**,24,12,16,**0**,24,8,24,16,16,12,24 (total 384 = 16 x 24).

Every k<24 has a multiple in {8,12,16} mod 24. So **k = 24**. (q=4 is filled only by right-moving phases ±4: gravitino multiplets.)

**Level matching.** Left twisted vacuum energy is -13/72, right is 0, so lambda=3: a pure order-24 shift is inconsistent and the shift must have order 72. In units p = n/(72 R5), w in Z/72 of the enlarged circle, charges obey n = w mod 3. At w=0 only n = 3q occurs, so the KK quantum is still 1/(24 R5), but the full (n,w) lattice is skewed, not a product. By hand, 24Λ is superextremal there. With winding allowed and nw>0, right-moving excitations supply phases 8,12,16 with N_L=0, so those q are filled.

## Can anything fill the gaps?

- **6D coupling.** The parent 6D theory has 16 supercharges, so its massless spectrum and g's action on it are exact at any coupling. The gaps survive at large R5.
- **Case 1, finite R5.** Superextremal means half-BPS. The half-BPS index at q=4 is zero and pure-KK states cannot go below the bound. Zero index alone would allow cancelling pairs; the 6D spectrum excludes them at large R5.
- **Case 2, finite R5.** The analogous vector-minus-hyper index is zero at q=8,12,16 and nonzero at every other q, so filled charges are protected and nothing forces the gaps to fill. With 8 supercharges the central charge and the extremality bound of non-BPS black holes get corrections. At weak coupling these are parametrically smaller than the gap, M - |q|/(N R5) ~ m_6^2 N R5/(2|q|) for fixed q. At R5 or coupling of order one I have no proof.
- **Multi-particle states.** Charges 1+3 (case 1), or 1+7, 1+11, 1+15 (case 2), reach q at threshold: M = |q|/(N R5) exactly, with no force. So the convex-hull and tower forms of weak gravity hold. Only the single-particle (sublattice) statement has gaps.

## Strongest objection

The gap is only at marginal level. The two-particle BPS continuum starts exactly at M=|q|/(N R5), so "no single particle" depends on there being no threshold bound state. In 6D such a state would be a massless particle of Z_N charge q, and the exact 6D spectrum has none; but at finite R5 in case 2 this rests on weak coupling. Also, pure-KK extremal holes have Q^2=0, hence zero horizon area at two derivatives: "large extremal black hole" can only mean the asymptotic charge-to-mass ratio, not a controlled near-horizon solution.

On significance: k=N only reflects 6D Z_N charges with no massless carrier. That is one class of eight (case 1) or three of 24 (case 2), not most charges.

Scripts: same folder.
