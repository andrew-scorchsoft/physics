# The physical premise (P): an extended quantum master equation for the light D(-1)/D3 modes

2 January 2027. Claude, sub-agent. Working note; no specialist and no independent referee has checked it. Equation numbers refer to text I opened: MSV 1907.10632, Sen 1508.02481, Sen 1609.00459, SWY 2602.21281.

**Verdict.** (P) is false in three details and survives once they are corrected. I found no symmetry-allowed obstruction at relative weight 2. The corrected statement (P') follows from the MSV master equation plus the hypotheses in section 7. None of those is a missing string coefficient, but three are arguments made here that nobody has refereed. With (P'), the existing D367-onshell classification gives c_half=0. That conclusion is conditional and does not count as "proved" until section 7 is refereed.

Corrections needed:

1. **Use the rank-one cone** gamma^{alphadot A}=s^{alphadot} t^A, not eight free ghosts. Off the cone the algebra needs an extra closed gauge parameter. On the cone it vanishes, and the cone is enough: the weight-six classification is still empty (section 5).
2. **The closed parameter is Lambda_- gamma + Lambda_+ gamma_+**, with gamma_+ solved from the D3 gaugino equation. Lambda_- alone is not a symmetry of the D3 with flux.
3. **The answer is not the integral of the body of exp(-S/g).** The density must carry the gauge-ghost normalisation a(X), and likewise the (theta,x) frame. Without a(X), "BV-trivial implies zero response" is FALSE, by an explicit example.

**Later corrections, 2 January 2027.** This note is kept as written. Referees then found that (i) at photon momentum k ≠ 0 the compensator γ₊ does not remove the D3 gaugino, so F is not inert; (ii) γ₊ ≠ 0 breaks the one-boundary rule, so the final argument sets γ₊ = 0 and keeps the D3 multiplet as sources; (iii) the a(X) rule needs a spectator, read modulo trivial symmetries; (iv) sλ = gκγ is forbidden by the worldsheet twist. See [../README.md](../README.md), sections 3 to 5.

## 1. Statement

Weights (g has weight 4): w,chi 1; mu,lambda 3/2; D,F 2; gamma -1/2; gamma_+ 3/2; c 0; X* = 4-X.

**(P')** Fix stubs, and take the D(-1)/D3 theory of MSV with closed-string shift Lambda(gamma,F) and open-string photon source F. Integrate out everything except the L0=0 cohomology on the (-1)(-1), (-1)3 and 3(-1) strings. Strip (theta,x). Then order by order in weight, for gamma on the cone:

* (a) ½(S,S)=g Delta S, with gamma and F inert. No background equation is needed for this.
* (b) SU(2)xSU(2)xSU(4)xU(1)_CP acts linearly, with gamma and F as spurions.
* (c) S=sum_n g^(n-1) S_n. At each weight S_n is a finite polynomial. Only **even** total weights occur, so S=S_4+S_6+..., with S_6 = (disk weight 6)/g + (annulus weight 2).
* (d) S_4 is the ADHM action of SWY (2.26) with its antifield completion, up to canonical maps.
* (e) charge-one amplitude = integral of a(X) rho(X) over the non-ghost fields, where rho is the body density in the straightened (theta,x) frame, and sX=c a(X) T X+....

## 2. Where (a) comes from

**The shift costs nothing. PROVED from MSV (5.1)-(5.5).** The master action obeys ½(S,S)+Delta S=0 identically in all fields. Lambda has worldsheet ghost number 1, so it is a value of a ghost field in H^c_- (MSV 4.1, 4.4). Shifting a field by an even constant is canonical with unit Jacobian. So S(Psi_0+Psi) obeys the QME for **every** Psi_0, solved or not. This differs from Sen (2.31)-(2.34), which asks when a parameter preserves a vacuum.

**What the background equation is for.** If Psi_0 fails to solve it, S has a linear term in the fluctuation. That matters only if the mode is integrated out and has no inverse. On D(-1) and mixed strings the L0=0 cohomology is retained, so such a term is just a vertex. Off-shell and continuum sources are inverted by b_0/L_0. The only dangerous sources are proportional to delta(p) on a non-retained massless line: a pure closed one (delta^10) or a pure D3 one (delta^4). In particular:

* The D(-1) source and retained bilinears are smooth in all momenta.
* A closed source on the D3 is smooth in the six transverse momenta. 1/k_perp^2 is integrable there, so there is no tadpole and the D3 back-reaction is an ordinary insertion.

**Equations by ghost order** (output ghost numbers from the MSV products):

| order | closed equation | open equation |
|---|---|---|
| gamma^0 | vacuum, source [ ]_D, MSV (1.22) | (1.23) |
| gamma^1 | Q Lambda + G[Psi_vac Lambda] + G[Lambda; ]^c + ... , ghost 2 | [Lambda; ]^o + ..., ghost 1 |
| gamma^2 | Q Omega + ½G[Lambda Lambda] + ..., ghost 1 | [Lambda Lambda; ]^o + [Omega; ]^o, ghost 0 |
| gamma^3 | ghost 0 | ghost -1 |

**Obstruction classes.** Zero-momentum cohomology: chiral NS(-1) has ghost 0 Y, ghost 1 c psi, then duals; chiral R(-1/2) has ghost 1 cS and ghost 2 c eta S' (Sen 2.37). The representation entries are checked in `check_premise.py`.

| class | allowed? | why |
|---|---|---|
| closed NSNS ghost 3 tadpole, order g^0 | no | pure closed: flat IIB (KNOWN). D3: smooth in k_perp |
| closed R-NS ghost 2 (gravitino, dilatino), gamma^1 | **no, any genus, any number of D3 boundaries, any power of F** | dotted gamma is a 4bar of SU(4); every dotted, SU(2)_L-neutral class there is a 4. F is an SU(4) singlet |
| D3 gaugino, zero momentum, ghost 1, gamma^1 | **yes; always solvable** | same representation as gamma. Source F gamma + kappa gamma. Lambda_+ shifts this state invertibly, which fixes gamma_+ |
| closed ghost 1, gamma^2: P_a, and the constant B-gauge parameter zeta_a | only as the SU(4) vector gamma Sigma_a gamma; **zero on the cone** | on the cone gamma^2 is (3,10-type), and ghost-1 classes are vectors |
| RR ghost 1, gamma^2 | no | R has ghost numbers 1 and 2 on each side, so RR starts at 2 |
| D3 constant gauge ghost Y, gamma^2 | no | SU(4) singlet |
| closed ghost 0 (YYbar) or open ghost <0, gamma^3 and above | no | odd order is R-NS, which starts at ghost 1. Higher orders have no class |
| (-1)(-1) and mixed classes: lambda shift, c shift, chi* terms | yes | retained, so they are vertices of S and not assumptions |

gamma_+ = N(F,g) gamma has the same t^A, so all brackets of gamma and gamma_+ are symmetric in t^A t^B and the cone argument covers both.

**What is {Qdot,Qdot}?** On closed strings Q^2 and Qtilde^2 give P_L-P_R for the preserved combination: a constant B-field gauge parameter zeta_a=gamma Sigma_a gamma, not zero in x-independent cohomology. On branes it is the gauge transformation zeta.X at each endpoint, so the 3-(-1) string rotates by zeta.(chi-Phi). That is the usual sc=-gamma gamma chi. Away from the cone one must add Omega=zeta_a X^a Y Ybar, or a parameter zeta_a with s zeta_a=gamma Sigma_a gamma. So "only the rigid rotation by chi" is right for the open modes and wrong as a statement about the closed background. With flux, {Q'(F),Q'(F)} has no new translation because M(F) is a triplet; on the cone this is not needed.

**An allowed term people may miss.** s lambda = g kappa gamma is a rotation singlet of exactly relative weight 2. Nothing forbids it. It is inside S (D369 section 5) and is removed by the full algebra, not by counting.

## 3. Pushforward (question 2)

Sen 1609.00459 (3.5)-(3.14) proves the closed case, including the antifields of light fields and the decoupled doubled sector. Retained fields need not be in Siegel gauge. For the open-closed case the same step uses {Q,b_0/L_0}=1 on the complement.

* **Doubled fields. PROVED here.** Where X0 is invertible on cohomology the kinetic term equals ½Psi Q G^{-1} Psi - ½(Psi-G Psit) Q G^{-1}(Psi-G Psit), so the second sector is free. The worry is L0=0, where p-slash vanishes (SWY A.44). There the -3/2 picture has cohomology delta'(gamma_0), delta(gamma_0) with c_0, the -1/2 picture has 1, gamma_0, and X0 maps one to the other isomorphically. All other gamma_0^n, beta_0^n states cancel algebraically. The free sector has zero modes with no action; it is divided out by definition of the decoupled theory, as in SWY.
* **xi^1.** It is an L0=0 state with Q xi^1 ~ c eta and action -(xi^1)^2/4 (SWY 2.6), so it is a contractible pair and its Gaussian is exact. It is a rotation **singlet**. It is not D. D is a triplet, is not among the L0=0 states (SWY 2.4), and is a Hubbard-Stratonovich variable that can be added or removed freely. (P) should not write "D or xi^1".
* **3-3 and bulk continuum.** {Q,b_0/L_0}=1 holds as a distribution because p^2 (1/p^2)=1 in d=4 and above. It can fail only on delta(p) sources, which are section 2's classes. **This is the step that needs an argument**, and section 2 plus the next line is that argument.
* **Infrared exponent.** For a massless chain joining localised sources of dimensions Delta_i with k ghosts inserted, the degree is omega=sum Delta_i + k/2 + (dimensions of irrelevant couplings). Lambda insertions raise it, because gamma has mass dimension -1/2 and ghost number forces the partner sources. The smallest value is 1 (ghost-ghost-gamma-gamma) on the D3; bulk values are larger. alpha'F insertions are marginal and only change the open-string metric. Hence no divergence at p=0. Graph count, derived here.
* **Rigid ghost.** c is retained, so no h→0 determinant appears in S. SWY (2.9) enters only in (e).

## 4. Flux (question 3)

* **Exact parameter: yes.** One can shift the open field by the photon source, and the QME is then automatic; or build MSV on the flux CFT (exactly marginal, KNOWN). MSV section 1 comment 9 says background independence is **not** proved, so do not assume that the two charts agree. Use the first.
* **Order of limits.** With strictly constant F, A is linear in x. Against the instanton's 1/p tail, integration by parts leaves a finite F.W term of leading size. Keep photons on shell at k≠0: the kinetic cross term vanishes, the amputated vertex supplies F.W once, and the limit k→0 is smooth because omega>0.
* **lambda→(D-F)gamma.** At k≠0 the photon varies into a gaugino with s psi=F gamma. A constant psi is generated by Lambda_+, which shifts psi and lambda together. Choosing gamma_+ so that s psi=0 moves the shift to lambda. Higher F or g corrections are included in S.
* **Normalisation.** Boundary coupling and SWY (3.7) fix raw F with no g. The wave-function factor is a series in integer g. Any correction factor to F therefore has relative weight at least 4 (g, or F.F). There is none at relative weight 2. PROVED by counting.
* **D367 section 1.** The kernel argument and tensor are correct (I re-derived: four dotted bilinears use the whole degree). Two sentences need repair: "the density is annihilated by Qdot" holds only modulo total charges, and constant-F evaluation needs the limit above. The theta^8 delta^8(q) countermodel of D368's audit is excluded by straightening (theta,x). Charge-one leg corrections carry (k^2)^2 and vanish on shell; bulk-reducible graphs start at degree 12 (D367 SOURCE section 3; I did not recompute 12).

**(theta,x) frame.** s theta=eps E(X)+..., s x=a E'(X)+..., with eps and a the undotted supersymmetry and translation ghosts. At first order in eps and a, (theta,eps) and (x,a) are contractible, so a canonical map sets E=E'=1. Dropping theta and x without this leaves an extra term g gamma Qdot log(E^-8 E'^4) in the reduced QME, which mimics a chi^2 or r measure term. Standard contraction; not refereed.

## 5. New finite checks

`check_cone_quotient.py` imports the D367-onshell engine unchanged, with F on. Exact ranks mod one prime.

| ghosts | U(1) ghost c | weight-six cochains | classical classes | quantum classes |
|---|---|---|---|---|
| eight free | kept | 278 | 0 | 0 |
| rank-one cone | dropped | 154 | 0 | 0 |
| rank-one cone | kept | 229 | 0 | 0 |

Weight-four control on the cone: 3 classical and 4 quantum classes, as for free ghosts.

**The quotient factor.** Take the trivial generator c*c f(X). In units √(g/alpha) the rows n=0,1,2 are:

| f | body only | from a(X)=1+f | sum |
|---|---|---|---|
| r | -1,-1,-1 | 1,1,1 | 0 |
| chi^2 | 3/8,3/16,1/8 | -3/8,-3/16,-1/8 | 0 |

So a BV-trivial deformation changes the four-photon body integral. The invariant functional is the gauge-fixed BV integral, integral dX dc dcbar delta(f) exp(cbar c a Tf) rho = integral a rho, up to the period. This is D485's rho_H=a rho_R.

## 6. Nonanalytic terms and countermodels (questions 4 and 5)

**Nonanalytic terms: none in S at relative weight 2**, given section 3. Each weight contains finitely many monomials with finite coefficients: an antifield plus its gammas costs at least 3/2. The worldsheet topology gives integer powers of g in raw fields. chi enters closed exchange through e^{ik.chi}/k^2 with a stub, which is entire. log chi^2, 1/r and 1/chi^2 come only from integrating retained modes. The half-integer powers of g come only from the last integral. In that integral the vector V of a weight-six trivial term has components of weight at most 3 and no 1/g, so its large-chi flux falls as R^-4. The region chi~1 is relatively g^(3/2) in the unmarked row and smaller with four photon marks.

| countermodel | contradicts (P')? |
|---|---|
| D485 section 3 | No. It breaks the strict antifield-linear law, not the full pushed QME. It does refute dropping a(X) or reading the charge off one row |
| D369 section 3 | No. It generates X*X* gamma gamma terms, which (P') keeps |
| D369 section 4 (Weil versus basic) | No. The response is taken at gamma=0, where a trivial term is a divergence. But unrestricted cohomology without (e) would be wrong |
| D478 section 4 | No. There F couples to w, and every F row and contact is inside S(F). It refutes swapping marks for D marks |
| D367 section 4, phi=\|u\|erf\|u\|+... | No. Its density r-1/(2r) is not polynomial |
| D367 4b real modulus phi^2F^2/g | No. Not a solution of the extended equation |
| epsilon √g (F.F)^2/g^2 | No. Half-integer explicit power |
| D368 exp(-h^2/g) profile | No as a vertex. It does show that uniform asymptotics (H8) is a separate assumption |
| r^3 class of D367-onshell | No. It has no ghost completion |

None contradicts "every weight-six solution is BV-trivial, so c_half=0", provided the functional is (e).

## 7. Exact list of what is assumed

| | hypothesis | status |
|---|---|---|
| H1 | MSV QME (5.2), (5.5) for D(-1)+D3, with sections avoiding spurious poles | standard, MSV sections 2, 5, App. A |
| H2 | instanton amplitude = BV integral on a Lagrangian, divided by the true compact U(1), including field dependence of its parameter | standard at leading order (SWY 1.1, 2.9); field-dependent a(X) is the same rule applied at next order |
| H3 | pushforward preserves the QME | proven for the closed heavy sector (Sen 1609.00459); open and retained-zero-mode version: same algebra, written here, **unrefereed** |
| H4 | no delta(p) obstruction; infrared finiteness of 3-3 and bulk chains with Lambda inserted | representations PROVED (finite check); infrared exponent derived here by scaling, **unrefereed** |
| H5 | linear SU(2)xSU(2)xSU(4)xU(1) | proven: vertices are matter correlators, and local coordinates, PCOs and averaging are neutral |
| H6 | leading action and F source as in SWY (2.26), (3.7), nonzero coefficients | standard; the weight-four classes (D^2, D.F, F^2, constant) show nothing else can vary |
| H7 | (theta,x) straightening; hard p^8 coefficient = constant-F coefficient in the order of limits above | derived here and in D367 SOURCE, **unrefereed** as an off-shell statement |
| H8 | the expansion of S may be integrated term by term to relative √g (uniform for √g<<chi^2<~1, no contribution from the formal remainder) | power counting only; **open as a rigorous statement** |

Not assumed: background independence, a strict charge, a vanishing individual row, vanishing separated annulus, LSWY, a modular form.

**Smallest thing to attack:** H4 and H7. A zero-momentum 4bar at closed ghost number 2, a chain with omega≤0, or a charge-one p^8 piece that survives on shell but not at constant F would break the argument. The nonzero D496 source does not test (P') by itself. The test is whether the completed weight-six row, with its a(X) and antifield partners, lies in the image of the leading differential.

## 8. Limits

I did not compute any string vertex, prove convergence of the genus or stub expansion, recompute D367's degree-12 graphs, or make a prior-art search. Source equations were read from text extracts, not checked against page images; no sign from them is used except in the repository engine.

Reproduce: `python -B check_premise.py` (seconds) and `python -B check_cone_quotient.py` (about a minute).
