# Transfer between physical scattering coefficients

Use a single infinite flat D3 in noncompact IIB at fixed finite $y=1/g_B$. The assertion is an equality of ratios in this low-energy S-matrix. No step differentiates an instanton integral with respect to the vacuum. Two independent reconstructions from [LSWY](https://arxiv.org/pdf/1503.02077v3) (2.7–11), (2.26–43), (2.47–53) and (3.4) were recorded before reading the pinned arguments in [D419](https://github.com/andrew-scorchsoft/physics/pull/246) and [D423](https://github.com/andrew-scorchsoft/physics/pull/243). Here is the full test including an open state sum, the extra odd grades and a finite obstruction.

## Assumptions and order of operations

Use canonical asymptotic states, the preserved 16 supercharges, decoupling of longitudinal gravitons, the BPS tension, charge, source and kinetic normalisations and the complete leading DBI/WZ and two-derivative IIB action. Use the electric frame with the triangular RR shift under $x=\operatorname{Re}\tau$ translation. The Maxwell topological shift drops out. No other massless sector, charged leading vertex, singular state redefinition or distribution supported at exceptional kinematics is included. The expansion after ordinary massless matching is local. These assumptions have physical content.

At generic momenta strip the brane delta function once. Include reducible graphs, all regular quotients of cancelled poles and hard contributions in a common subtraction at fixed Einstein scale. Take the homogeneous order before soft limits. For $B_{b,o}$ with $b$ bulk and $o$ open legs, degree $d$, let $e_v$ be the vertex degree above one per open leg on the brane or above two for a pure bulk vertex. Count fermion wavefunctions with their half powers. With $L$ tangent loops and $J=I_{\rm closed}-V_{\rm bulk}$ free normal integrals,
$$
 d=o+4L+4J+\sum_v e_v .
$$
Two powers per propagator cancel the open ends and leave $-2J$ against $6J$ from the measure. A pure bulk component connected to the brane has at least as many internal lines as vertices. At $d=o+4$, any integral thus has only leading vertices. Its entire regulated integrand, including rational pieces, is independent of $x$. For instance the transverse scalar kernel with a sharp radius is
$$
 \int^\Lambda\frac{d^6l}{(2\pi)^6(l^2+s)}
 =\frac{\Lambda^4/4-s\Lambda^2/2+(s^2/2)\log(1+\Lambda^2/s)}{64\pi^3}.
$$
Rematch power terms. Neutral cuts drop out before charged soft limits. This counts the reducible closed channel too. Hard matching and the LSZ residues are separate inputs. In particular the proof does not Taylor expand a separated-instanton integral under its integral sign.

The elementary conversion $B_{1,1}$ has degree one, odd degree six. No momentum invariant dresses it, and factorisation of the two-bulk amplitude relates its normalisation to the bulk cubic and the tension. Fix the phase at the vacuum before Fourier projection. Generic $B_{2,0}$ and $B_{1,2}$ have 16 odd variables exhausted by the Ward equations. The former is $\delta^8(Q)$ at degree four, with no higher elementary pole. There is no common divisor of its components. At null tangent square the two generic rank-two normal planes still span four dimensions, and the complementary four rows are independent. The latter at degree six is $[12]^2\delta^8(Q)$ up to a constant. The elementary scalar and two like photons have the nonzero $[12]^2$ projection after removing the appropriate momentum power. For four opens the Ward equations again exhaust 16 variables and the leading tensor admits only a symmetric quadratic multiplier proportional to $\sum s^2$ at degree eight, since $s+t+u=0$. At a generic s-channel zero with nonzero t one of the conjugate helicity polynomials (angle 34 squared times square 12 squared, or angle 12 squared times square 34 squared) survives on each branch. Permuting the legs covers the other channels. Away from them all brackets are nonzero. Hence no polar curve of a scalar multiplier in the two independent invariants is possible, and the origin alone cannot support a rational denominator. All statements below apply to **differences** of a charged coefficient and a constant times the entire corresponding disk order, with these same external states.

For clarity, in the mixed three-point experiment on the dense patch $\langle12\rangle[12]\ne0$, the two little-group weights leave just $[12]^2$ times a function of the **single** invariant $P_\perp^2$. This follows by reducing all tangent contractions with $P_\parallel=-p_1-p_2$. With one normal there is no independent pseudoscalar. Since $\delta^8Q$ has degree four, homogeneity fixes the function to a constant at degree six, including for a rational presentation. At lower orders one must keep possible negative powers in this presentation and test the components. In particular the degree-four experiment is removed below through the actual conversion pole, without assuming the absence of such a presentation. At degree four for two bulk states the only potential invariant denominators are ruled out by regularity of the full component set. A pure bulk correction that could supply a pole would have to correct the massless three-point amplitude.

## Soft test including recoil

Match first the full lower experiment $H=B_{2,0}$ or $B_{1,2}$. Its difference vanishes on all states. Take opposite hard bulk scalars in the first case or a hard scalar and like photons in the second. Add a null graviton $q=(k,r)$, tangent and normal. Hold the first hard bulk leg or both photons fixed. Recoil the remaining bulk tangent momentum by $-k$, varying its non-null normal length analytically. Choose generic hard invariants including nonzero total normal square. The moving poles from the bulk cubic and from emission off a photon have zero residue because each contains the matched lower experiment. In the second case the higher cubic on the emission side is also matched. No abelian open cubic, corrected tension-to-open conversion or bulk cubic contributes. The bulk four-vertex on the tension at this order would need an absent six-derivative interaction. A closed component returning to the brane requires $J>0$. Hard external poles are amputated once. Neither hard scalar converts into a single open state.

Consequently for the remaining conversion pole the amplitude difference can be written
$$
 c\,(r_i h_a{}^a-2k^a h_{ai}) S_i(k)/k^2+h_{MN}R^{MN}(q)
$$
where $c\ne0$ is fixed by the canonically normalised volume term and $S_i$ is any regular extension of the difference with an extra open displacement. The extension ambiguity starts at order two. Inverse-kinetic and polarisation contacts belong to the symmetric $R$.

Why can $R$ be chosen regular? In the null cone multiply by the product of the distinct possible pole equations. The conversion divisor is the product of the two null cones. Each moving divisor has linear part a contraction against a nonzero null vector, and eliminating this coordinate leaves an irreducible quadratic initial form of rank eight. At generic hard data the product gives a reduced complete intersection of dimension eight, including the intersections. Away from the tip the annihilator of all traceless transverse polarisations including pure gauges is the image of $(v,w)\mapsto\eta v+q\otimes w+w\otimes q$. This map has rank eleven everywhere there. The cleared numerator lies in the image by testing on the smooth dense part of each divisor and using local minors. Over the reduced union the map between free modules is injective by generic injectivity. The cokernel has depth at least seven by the depth lemma. Hence no remaining section supported only at the tip exists. Lift the eleven coefficients, subtract invisible terms and divide by the product. This recovers the regular representative without choosing singular gauge references. The proof requires ordinary simple divisors, not just bounded values on real rays.

Longitudinal decoupling gives $q_M R^{MN}\xi_N=c\,\xi_i S_i(k)$ for $q\cdot\xi=0$. Thus $S(0)=0$. If $S=Jk+O(k^2)$, any unit tangent timelike $t$ and orthogonal unit normals $n,m$ give
$$
 \frac{R_0(t+m,n)+R_0(t-m,n)}2=c\,n\cdot Jt,\qquad
 \frac{R_0(t+n,t+n)-R_0(t-n,t-n)}4=\frac c2\,n\cdot Jt .
$$
Here $R_0=R(0)$. The left sides both equal $R_0(t,n)$ by symmetry. Timelike vectors span, so $J=0$. The last two gauges use $\xi$ parallel to the null ray, a permitted transverse traceless pure gauge. This derivation includes the normal-to-tangent block lost on tangent rays alone.

Equivalently a small affine embedding rotates the **entire** hard amplitude, including bulk spin, the conserved delta distribution and polarisation bases. Its derivative vanishes for an identically matched distribution. The scalar has no spin rotation, the tangent photon metric and displacement norm change only quadratically in slope. A change of recoil multiplies the derivative of a vanishing constant on the hard locus. No claim is needed about differentiating the LSZ residue of a bare off-shell vertex. At excess two start with the absent $B_{2,0}$ (a negative-degree multiplier without poles). The first row below eliminates the possible four-derivative mixed cubic before using the second row.

## All odd grades, including rational presentations

On a generic patch of either mixed amplitude with 20 odd coordinates, quotient by the eight independent multiplication rows $Q$, then impose the eight derivative rows. Four odd coordinates remain. Write $\delta^8Q$ for the product of the multiplication rows. The stabiliser of two independent normals is $\mathrm{Spin}(4)$, that of one non-null normal is $\mathrm{Spin}(5)$. Neither has singlets in the fundamental four or its third exterior power. At residual degree two the invariant alternating forms are precisely the two normal vectors in the former case and the single normal in the latter, using the skew $SU(4)$ representation.

At residual degree zero, $B_{2,1}$ would need a scalar of nonzero open little-group weight. Two tangent momenta $P,q$ with $q$ null cannot provide it. The only contraction of $P$ with the spinors of $q$ is balanced, and their repeated self-contractions vanish. For $B_{1,3}$ no physical residue has this grade. The $\theta_i^4\theta_j^4$ projections yield $\langle ij\rangle^4$ times the multiplier. They have no common divisor. The multiplier must be polynomial and of degree three at the order in question. Its three little-group weights force $[12][23][31]$, which is alternating and fails abelian Bose symmetry. Residual degree four is excluded by conjugating the same test, including the opposite charge. This uses the paired positive and negative modes of the physical amplitudes.

Here and in degree two polynomiality is a statement about regular **components**. The complex kinematic spaces over the free open spinors of $B_{1,3}$ or the free $P,\lambda,\tilde\lambda$ of $B_{2,1}$ are obtained by adjoining one or two six-vectors with prescribed squared lengths. Successive monic quadrics are irreducible over the preceding fraction fields by rank six. These complete intersections are normal since a singularity requires at least one zero normal vector, of codimension at least five. Fibres have constant dimension, so rank-one degeneracy of a two-by-three spinor matrix stays codimension two. Zero spinors and the common zero of all angle or all square brackets likewise have codimension at least two. Local photon gauge references cover the nonzero momenta. Thus a rational multiplier regular on the complement of such sets extends, and homogeneous analyticity with positive scaling weights leaves a polynomial. No polynomial factorisation of a supervertex was assumed.

### Two bulk and one open

Write $P,L=-P-\lambda\tilde\lambda^t$ for the tangent bispinors, $T,U$ for their normals, $X=\det P=T^2$, $Y=\det L=U^2$, $Z=(T+U)^2$. For odd multiplication rows $a=\xi_1\eta_1$, $b=\xi_2\eta_2$ set
$$
 d=X\theta-\tilde\lambda^t\mathrm{adj}(P)a
   =Y\theta-\tilde\lambda^t\mathrm{adj}(L)b \pmod Q .
$$
The equality follows from $Q=a+b+\lambda\theta$ and the rank-one determinant lemma. These rows are killed by the derivative charges and independent modulo $Q$ for $XY\ne0$. The general grade-ten amplitude is
$$
 \delta^8Q\, (V\cdot d^2)/(X^2Y^2),
 \quad V=T f(X,Y,Z)+U g(X,Y,Z).
$$
Contract a dual skew matrix with the ordered exterior pairs, once per pair. A top bulk scalar on either leg and an open scalar extract $V$ directly because $\det\xi_i=(n_i^2)^2$ with the common spin orientation. No scalar converts in $B_{1,1}$ and the pure bulk cubic has no corrected second factor. This component is polynomial. Invariant theory with only two normals gives precisely the displayed vectors and quadratic polynomials in the Gram entries at degree five. Bose exchange gives $g(X,Y,Z)=f(Y,X,Z)$.

At generic $X=0$ choose a regular frame $T_{12}=\nu$, $T_{34}=X/\nu$, $\nu\ne0$. With $\ell=\tilde\lambda^t\mathrm{adj}(P)$, $\ell P=0$ on the divisor. The chiral slash has rank eight at a nonzero null ten-momentum. The rows $\ell\xi_1$ pair against the full spanning spin frame as $(\ell\epsilon\otimes T,0)$ by the Clifford relation. Consequently rows 3 and 4 vanish to at least first order and rows 1 and 2 are independent. A double pole would appear in $\eta_2^8\eta_1^2$ unless $X$ divides $g$. The free $Y,Z$ can be varied independently there. Interchange gives
$$ f=Y(a_0 X+b_0 Y+c_0 Z),\qquad g=X(a_0Y+b_0X+c_0Z). $$
On this cut the remaining fraction of the simple pole, after stripping the common elementary conversion, is
$$
 \frac{Y(b_0Y+c_0 Z)+(Z-Y)(a_0Y+c_0Z)}{Y^2}.
$$
Indeed the two skew contractions obey $T^t\widetilde T T=XT$ and $T^t\widetilde U T=(Z-X-Y)T-XU$. Retain the first-order term of the first identity. The sewn six-derivative amplitude proportional to $[q\,\ell_{\rm int}]^2\delta^8Q$ cannot depend on the other normal through $Z$. Thus $a_0=c_0=0$. The open soft constant then fixes $b_0$ by curvature, since $V=b_0 X^2(T+U)$ at $X=Y$. Alternatively apply both jets directly to a difference with curvature matched. Its polynomials must be multiples of $(X-Y)^2$, incompatible with the two divisibilities unless zero. This latter argument even avoids exchanging the scalar assignments. For the lower degree three, polynomials linear in the invariants already vanish by the two jets. The physical simple residue in the other states transfers this equality to $B_{1,2}$.

### One bulk and three opens

Let $s=\langle12\rangle[12]$, $t=\langle23\rangle[23]$, $u=\langle31\rangle[31]$, $S=s+t+u=N^2$ for normal $N$. A basis of residual rows is
$$
 M=[23]\theta_1+[31]\theta_2+[12]\theta_3.
$$
Schouten gives the derivative Ward identity and the invertible bulk block gives independence. Write the grade-ten answer as
$$ \delta^8Q\,(N\cdot M^2) G(s,t,u)/S^2 .$$
Take the top bulk scalar, open displacement $i$ and like photons $j,k$. The three choices of open displacement give $N_I[jk]^2G$ with normal index $I$. There is no physical pole in these components. A partition with two opens on a pure open side requires the absent abelian three-point amplitude. The pole with all three on that side requires the top bulk scalar to mix linearly with a single open particle. The elementary conversion has odd degree six and cannot contain that scalar of degree eight. A bulk tree ending in several brane attachments would have $J>0$. The common-zero argument above removes any rational exception. With three open spinor pairs, zero little-group weights require equal numbers of angle and square brackets on each pair. Hence the symmetric quadratic $G=A\Sigma+B S^2$, $\Sigma=s^2+t^2+u^2$, exhausts degree seven. For the difference with $B_{1,2}$ matched, at fixed nonzero $s$ the constant and first derivative for scalar leg 3 are $(A+B)s^2$ and $2Bs(t'+u')$. Both vanish, so $A=B=0$. At one higher quadratic-in-momentum step $stu$ escapes the test.

### Sewing every state

For $K=-\sum p_i$, $a=\xi\eta$, eliminate $\theta_1,\theta_2$ modulo $Q$ on $\langle12\rangle\ne0$. Schouten gives
$$
 \langle12\rangle M=S\theta_3+\langle W a\rangle,\qquad
 W=[23]\lambda_2+[13]\lambda_1 .
$$
At the open pole $K=\lambda_4\tilde\lambda_4^t$, $W=[34]\lambda_4$ with the indicated bracket convention. Set $N_{12}=\nu,N_{34}=S/\nu$. Then $w=\langle4a\rangle$ has $w_3=w_4=0$ on the divisor by the same slash argument as above. Here subscripts of $w$ are flavours. Thus $M_3M_4=O(S^2)$ modulo $Q$ and the residue divided by $G$ is
$$
 \delta^8Q\frac{w_1w_2}{\nu}\frac{[34]^2}{\langle12\rangle^2}.
$$
Writing $a=\lambda_4 v+\mu w$, $\langle4\mu\rangle=1$, sew the [LSWY (2.30)](https://arxiv.org/pdf/1503.02077v3) conversion $(w_1w_2/\nu)\prod_I(v_I-\theta_{4I})$ into $\delta^8(Q_{\rm open}+\lambda_4\theta_4)[34]^2/\langle12\rangle^2$. Integration reproduces this expression because $w_1 w_2$ kills $\mu w$. The overall elementary coefficient and crossing phase are common. This identifies the four-photon multiplier by the actual nonzero pole. [check_transfer.py](check_transfer.py) differentiates the unreduced numerator before taking the pole and independently integrates four internal Grassmann coordinates, summing 16 states. All coefficients agree, including 1,296 nonzero exterior monomials per normal scale. The fixture uses $(s,t,u)=(2,-1,-1)$ and $S=-3h$ with deformation $h$.

## Falsification ledger

Normalise the two positive-charge alternatives as in [CHARGE](CHARGE.md). Hold the lower multiplier at $3/2$. A four-open value $r$ forces $\Delta G=(r-3/2)(\Sigma-S^2)$ by the constant test. Strip the common unit-charge quadratic coefficient and the elementary scalar factor including $[12]^2$ but keep the normal vector. In mostly plus coordinates take $p_{1,2}=(1,\pm1,0,0)$, tangent time $t_0=(1,0,0,0)$ and normal $N=2(3n+4m)/5$. The hard scalar momentum is $(-2,0,0,0;N)$. Then $s=4$, $\partial_{t_0}(t+u)=4$. The difference of the two determinations of $R_0(t_0,n)/c$ is
$$
 \tfrac12 n\cdot Jt_0=\frac{96}5(3/2-r).
$$
It is **$48/5$ for the printed alternative, zero for $3/2$, and $-48/5$ for 2**. None of the four auxiliary null directions hits a moving emission divisor to first order. The timelike derivative is extension independent. This is a contradiction between Ward identities conditional on the lower input, not an independent charge-two measurement.

* **Linear supersymmetry alone fails.** The local D-term and its double-soft scalar completion in [D423 TILT](https://github.com/andrew-scorchsoft/physics/blob/d4cf72dca48cf9d732c2819e7237ad7c30735b8f/explorations/five-track-audit/g49-subleading/d423/TILT.md) pass the linear test. They still need the moving graviton and open conversion amplitudes. The four rays obstruct the proposed independent local shift.
* **Real regularity is too weak.** Multiply the leading $B_{1,3}$ by $(\Sigma-S^2)^2/\Sigma$. This supersymmetric, Bose-symmetric expression passes both jets and changes the four-open residue by $\Sigma$. It introduces a genuine complex pole at $(1,1,i\sqrt2)$ where $\Sigma=0$, $S\ne0$. Likewise, if $A=c(0,S_i)$, the symmetric tensor $(U_M A_N+A_M U_N)/(q\cdot U)-U_MU_N(q\cdot A)/(q\cdot U)^2$ solves $qR=A$ for timelike $U$. It is finite on each real ray for linear $S_i$, yet has an unphysical complex divisor and no common regular value. Neither construction supplies a local completion.
* **Changing the common multiplier survives.** A shift of the physical curvature coefficient passes this comparison if propagated through every lower and upper amplitude. [REFERENCE](REFERENCE.md) describes the independent inputs. A new light sector, an extra charged leading source, nonlocal hard matching or an unmatched distribution at singular momenta would require redoing the argument.
