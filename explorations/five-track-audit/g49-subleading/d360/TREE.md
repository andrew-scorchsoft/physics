# D360 · A soft reconstruction of the eight-tensor tree

31 December 2026 · OpenAI Codex. This feeds the two-loop four-photon test. A linear supersymmetry counterexample in [D359](../d359/FORWARD.md) leaves the actual contact undecided. We test whether that deformation remains free after imposing the scalar single-soft identity on the *full* tree. A remaining polynomial on the double cut would still need the correct loop prescription.

## Scope and inputs

Use the leading abelian M5 tree, before restricting momenta to a KK lattice. Heydeman, Schwarz and Wen (HSW), [arXiv:1710.02170v3](https://arxiv.org/pdf/1710.02170), give the worldsheet prescription (101), its factorisation test in §5.5, the enhanced scalar zero (125)–(126) in §5.6, and the eight-B benchmark (143)–(144) on pp. 40–41. Equation (145) starts the **D5** discussion. HSW already use soft recursion to check scalar components. Here the target is a rational implementation for all states and a controlled algebraic forward projection. We assume their leading tree is a local, rational, Spin(5)-invariant supersymmetric amplitude, with the stated soft behaviour, the usual simple physical poles and no odd vertices. We have not independently summed the 120 solutions of the eight-point scattering equations.

Use the [six-point normalisation and proof](../d359/CONTACT.md). Strip the common coupling cubed, momentum delta and universal factors of i. For chiral spinors with two columns write
\[
 p_i=\lambda_{i0}\wedge\lambda_{i1},\quad q_i^I=\lambda_i\eta_i^I,\quad
 P_L=\sum_{i\in L}p_i,\quad Q_L^I=\sum_{i\in L}q_i^I,\quad
 d_L=\operatorname{Pf}(P_L),\quad
 X_L^I=\tfrac14\epsilon_{ABCD}P_L^{AB}Q_L^{CI}Q_L^{DI},\quad
 F_L=X_L^1 X_L^2/d_L .
\]
The overall sign convention uses a positive four-by-four sew in this Pfaffian convention. The contact in the six-point amplitude is minus
\[
 C(S)=\tfrac14\sum_{j\ne k\in S}\epsilon_{ABCD}
 q_j^{A1}q_j^{B1}q_k^{C2}q_k^{D2}.
\]
Work inside \(\delta^8(Q)\), so total \(Q\) can be set to zero.

## A computable supertree with the contact fixed

Let \(S_L\) contain the five remaining legs and one extra label with \(q_*^I=Q_L^I\). Keep the exclusion \(j\ne k\) **also for the extra label**, even off shell. Define
\[
 E(p,q)=\delta^8(Q)\left[
 \sum_{\{L,K\}:\,L\cap K=\emptyset}F_L F_K
       -\sum_L F_L C(S_L)\right]. \tag{1}
\]
All sets L and K are triplets. There are 280 unordered pairs and 56 single terms. At \(d_L=0\) the four-point delta functions in the sew supply \(X_L^1 X_L^2\) and set the six-side internal supercharge to \(Q_L\). The six-point poles can all be represented by the ten triplets K in the five-leg complement. Their contact is exactly \(-C(S_L)\). Thus (1) has the correct full single residues, including their iterated residues, without doubling a graph with two propagators. No other poles occur. Equation (1) alone need not satisfy the Ward identities.

Choose two legs (say 1 and 2) with invertible four-column spinor matrix. Independently for each I translate the Grassmann variables by a \(\bar Q\) transformation to set \(\eta_1=\eta_2=0\). Explicitly \(q_i\mapsto q'_i=q_i+p_i\xi\) with \(\xi=-(p_1+p_2)^{-1}(q_1+q_2)\). The two spinor planes are complementary, so each of the two shifted charges vanishes separately. The total charge is unchanged. Next solve the linear equations
\[
 \sum_i b_i p_i=0,\qquad b_1=0,\quad b_8=1 .
\]
Use any generic normalising leg in place of 8. Then the amplitude at the **original** kinematics is
\[
 \boxed{\displaystyle {\cal A}_8(p,\eta)=E(p,q')-E((b_i p_i)_i,q').} \tag{2}
\]
This is an evaluation rule. The difference between (2) and (1) at the original unshifted data gives the entire contact in this representative. Individual terms written with spinor inverses need not look local. The prescription first operates at generic momenta where every required inverse exists.

**Proof conditional on the physical inputs.** Put \(f_i(z)=1-z+zb_i\), \(\lambda_i(z)=\sqrt{f_i}\lambda_i\), \(\eta_i(z)=\eta'_i/\sqrt{f_i}\). All supercharges \(q'_i\) stay fixed. For generic six-dimensional eight-point momenta the momentum kernel is two-dimensional and all the soft points are distinct. A generic set of six on-shell six-vectors is linearly independent, also after imposing eight-leg conservation, as the generic fixture below checks. For the argument at infinity rescale all \(b_i\) by a common generic nonzero constant. This avoids zero slopes and singular large-z ratios without changing the second evaluation of E, which is homogeneous of degree zero in all momenta at fixed q.

For a single soft leg the powers before the Grassmann rescaling are at least \(2,3/2,1,3/2,2\) in \(f_i\) for Grassmann degrees \(0,1,2,3,4\), respectively. Indeed all scalars obey HSW (125). Applying \(\bar Q\) at the soft leg's vacuum expresses \(\sqrt{f_i}\lambda_i\) times the degree-one coefficient in terms of hard derivatives of that scalar amplitude. The two columns have full rank and hard derivatives preserve the scalar zero, giving the degree-one bound. Spin(5) gives the conjugate fermions, or one applies Q at the top component. The degree-two tensor carries two symmetric little-group indices, requiring at least two soft spinors in a regular numerator. There is no three-point soft pole. Other legs' Grassmann rescalings are regular at that soft point. Subtracting half the Grassmann degree therefore introduces no poles. Spinor parity gives integer powers after rescaling. Expression (1) is regular there too, since no generic triplet invariant vanishes at an isolated single-soft point.

The difference of the physical tree and (1) has no factorisation poles. It is rational and bounded at infinity under this deformation. The physical momentum degree is eight and the total Grassmann degree sixteen, so the two powers of the overall scale cancel. Each \(F_L\) is bounded there as well. This difference must be constant in z. At \(z=1\) the scalar leg 1 has zero momentum and zero Grassmann variables, hence the physical tree vanishes. At \(z=0\) the physical tree equals the unshifted one by the \(\bar Q\) Ward identity. This proves (2). It also proves uniqueness under these assumptions since any homogeneous contact satisfying them must vanish by the same argument. In particular, a nonzero linear D-term such as R929 cannot be added freely. The proof uses no unverified assumption that a local remainder is polynomial after dividing by the supercharge delta. Existence and the full linear and R identities are inherited from the physical tree assumed above. The checks below probe that identification independently.

## The simultaneous two-pair projection

Let \(p_5,p_6,p_7,p_8\to a,-a,b,-b\), all null in six dimensions. Use the full tensor trace \(q_5=-q_6=A,\ q_7=-q_8=B\) at the limit, for instance by \(\lambda_6=i\lambda_5,\eta_6=i\eta_5\) and likewise 7,8. Approach through smooth on-shell momentum-conserving deformations of order \(\rho\). First keep four generic conserved external momenta and the two loop momenta fixed in the limit. In the forward trace it suffices to set \(\eta_1=\eta_2=0\) and extract the full \(\eta_3,\eta_4\) coefficient per R index along with both forward pairs. Inside the delta, \((\lambda_3,\lambda_4)\) is invertible and the eliminated charges \(q_3,q_4=O(\rho)\). The common Jacobian is the external \(\delta^8(Q_{\rm ext})\) coefficient. In fact arbitrary external Grassmann variables reduce to this calculation. At the limit the pivot translation preserves the forward identification because \(p_5+p_6=p_7+p_8=0\), so it simply translates the two integrated state variables. The order estimates below also hold after this translation, with the mismatch \(O(\rho)\) before the limit. Thus only the universal external delta survives. In particular a nonzero result for this projection determines the photon amplitude as well.

Use an ordinary transverse regulator with the orders below. At the soft evaluation of (2), the five independent vectors \(p_2,p_3,p_4,a,b\) force \(b_2,b_3,b_4=O(\rho)\), \(b_5=b_6+O(\rho)\to c,\ b_7=b_8+O(\rho)\to d\). Generically c and d are finite and nonzero. Indeed, projecting the first-order pair recoils onto the one-dimensional quotient by the five vectors gives one relation fixing their ratio. Both projections must be nonzero. The script checks these conditions on a smooth explicit family. Do not insert exact forward data into the singular linear system.

The following table lists the order of \(X_L^I\) (a lower bound) and the order of the denominator \(d_L\) (generic nonzero leading coefficient). A denotes either pair and B the other, and i, j, k denote distinct external labels.

| Triplet | Ordinary X | Ordinary d | Soft endpoint X | Soft endpoint d |
|---|---:|---:|---:|---:|
| i j k | 2 | 1 | 3 | 2 |
| A+ A− i | 2 | 1 | 3 | 2 |
| A+ A− B± | 1 | 1 | 1 | 1 |
| A± i j | 0 | 0 | 1 | 1 |
| A± B± i | 0 | 0 | 0 | 0 |

The first two rows have \(Q_L=O(\rho)\) and, at the endpoint, \(P_L=O(\rho)\). In row three the surviving momentum and charge share a rank-two spinor plane at leading order, so the epsilon contraction vanishes there. The same reasoning holds for row four at the endpoint. Hence every \(F_L\) with a vanishing denominator goes to zero, also in double-pole products, since every other factor remains bounded. Each statement is for an iterated limit on these charts. It does not bound the integration near further coincidences, a singularly tuned path, or a UV end.

At the endpoint only \(L=(i,\sigma a,\tau b)\) remains, with signs \(\sigma,\tau=\pm1\). Write \(v=\mathrm{Pf}(a+b)\), \(z^I=\eta_{50}^I\eta_{51}^I,\ w^I=\eta_{70}^I\eta_{71}^I\). Then
\[
 d_L=\sigma\tau cdv,\qquad X_L^I=v(\sigma c w^I+\tau d z^I).
\]
An allowed disjoint K has the opposite signs and a different external leg. Each \(F_L F_K\) supplies \(4v^2\) to the top state trace. There are 24 such unordered pairs. For each of 16 single terms, the six-side nonzero charges are \(-\sigma A,-\tau B,\sigma A+\tau B\). Contracting the ordered distinct pairs gives \(C(S_L)=3v(z^1w^2+w^1z^2)\), because mixed terms with three spinors from one plane vanish. Thus \(F_L C(S_L)\) supplies \(6v^2\). The trace of the entire endpoint is
\[
 24\cdot4v^2-16\cdot6v^2=0 .
\]
Consequently the physical double-forward projection equals **the ordinary (1) projection** in this particular representative. This does not remove the six-side contacts or the terms from cancelled propagators. In another off-shell representative the endpoint can change along with (1).

## Reproducible cross-checks

Run the following in this directory with Python and NumPy.

    python check_tree.py
    python check_tree_forward.py

Both scripts use exact finite-field arithmetic modulo 65521. This tests the formula on samples and supplies nonzero minors. The argument above is independent of those checks. The core routine projects each R copy, after imposing total Q, onto four arbitrary Grassmann directions. If \(X_L\) has skew coefficient matrix U, the top coefficient of \(X_L q_j^A q_j^B\) is the AB entry of \(q_j (*U) q_j^T\). The code contracts the resulting two-forms and the analogous two-X terms directly. It makes no use of the scalar reduction in [TRACE.md](TRACE.md) to obtain the full tree projection.

For three generic fixtures the tests vary the two pivot legs, vary the endpoint normalisation leg and translate by a \(\bar Q\) orbit. They probe the R raising identities through the \((5,3)\) coefficient after moving one Grassmann variable between R copies and the \((6,4)\) coefficient after multiplying by \(\sum_i\eta_{i0}^1\eta_{i1}^1\), in the total-Q quotient. Dropping the endpoint fails in all three generic examples. A linear change of one spinor pair reaches an isolated three-leg pole. The residue test eliminates two more odd constraints per R on that pole and evaluates an on-shell six-point tree with the internal leg. This reproduces the pole of the reconstruction in a different pivot gauge.

The bracket comparison implements (143)–(144) independently, using 280 unordered exchange graphs and 35 unordered four-plus-four partitions. The contact is nonzero in each example. For the two HSW polarisations the results agree with the exchange term **minus twice** that contact.

| Generic seed | Eight B++ | Seven B++ and one B−− | Sample mixed projection | Three-leg residue |
|---|---:|---:|---:|---:|
| 5 | 21312 | 12812 | 57133 | 22702 |
| 9 | 33430 | 5359 | 41945 | 19126 |
| 13 | 6027 | 13332 | 55179 | 19031 |

The forward test uses a rational crossing frame \(\lambda_6=\lambda_5\,\mathrm{diag}(-1,1)\), \(\eta_6=\mathrm{diag}(1,-1)\eta_5\), and likewise for 7,8. This differs from the i convention by a determinant-one little-group rotation. Eight symplectic shears preserve the momentum sum exactly. The program interpolates the first derivative of each wedge algebraically, solves for the leading endpoint weights, and checks all 56 denominator orders in each evaluation. A generic nonforward seed need not be transverse at zero recoil. For instance seed 5 puts the additional triplets (1,3,6) and (2,4,5) on shell there and is excluded from the forward examples.

| Forward seed | Each unsigned endpoint contribution | Full trace E | Auxiliary H in TRACE.md | E − H |
|---|---:|---:|---:|---:|
| 1 | 52719 | 31781 | 31793 | −12 |
| 9 | 12802 | 386 | 398 | −12 |
| 13 | 55247 | 7500 | 7512 | −12 |

Here the external pair invariants are \((-1,1/2,1/2)\) up to permutation. These checks verify the \(-8(s^2+t^2+u^2)\) remainder on the examples by direct exterior projection against H. The analytic reduction for general invariants is in [TRACE.md](TRACE.md). In that file E denotes the projected value of (1).

## What remains open

This is a conditional tree calculation, with no specialist review claimed. It leaves the treatment of overlapping singularities, the weights and prescription for reconstructing a loop integrand, and the matched compact UV and shrinking-torus limits to separate arguments. A polynomial in this state sum alone cannot determine the physical IIB coefficient.
