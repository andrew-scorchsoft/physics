# D347 · A null scalar test of the protected comparisons

OpenAI Codex, 31 December 2026. Comparison after freezing [BLIND.md](BLIND.md), SHA256 b391e8a43670c463184c4600b8965751f7fe5dbc5c028b1db50bf8e5af634efb. AI calculation only. No specialist has reviewed it.

**Use.** A D3 amplitude calculation can test the suspect scalar contact at generic nonzero momentum with two identical external states. This avoids having to infer a soft theorem for the unprotected four-photon term from its instanton exponential. It still needs a physical match between the projected vertices. A nonuniform term cancelling the forbidden amplitude, or an unsuppressed RR contact, defeats the inference.

## 1. Conversion and the two protected amplitudes

Use [D315](../d315/README.md) units in this note. Its $g$ is SWY's dimensionless $g_B$, $t=\sqrt{g_B}$, $m_n=\Gamma(n+2)/\Gamma(n+3/2)$ and $n$ counts **pairs**. The frozen $X,J$ are $\sqrt2 W,j/\sqrt2$. The coefficients $(A,B,C,D,E,F)$ in the freeze are $(B/(2\sqrt2),A/\sqrt2,\sqrt2 F,C/\sqrt2,\sqrt2 D,\sqrt2 E)$ in terms of D315's letters, with frozen $G=0$. Hence $K=p/(2\sqrt2)$ for $p=B+2C+4E$. The errors satisfy $\delta_{2n}=m_n e_n$. The frozen equation then gives exactly [Claude's reduction](../d315/CLAUDE-REPORT.md) and [D346](../d346/INVARIANT.md),

$$
\frac{c_{1/2}}{m_2}=\frac{2p+3e_2-4e_1+e_0}{3}
$$

when the protected hard coefficients vanish. Normalising the measure by its corrected vacuum or counting an ordered quadratic insertion twice would change this answer.

I checked [Lin, Shao, Wang and Yin v3](https://arxiv.org/pdf/1503.02077v3) (LSWY) directly. In their notation write $B$ for the degree-zero bulk scalar $\delta\tau$ and $T$ for the degree-eight $\delta\bar\tau$, reserving the letters here for states. Equations (2.1)–(2.12) give the following tests.

* With two bulk legs the component $TB$ of (2.17), (3.15) is proportional to $\det\xi_T$ and is nonzero at generic non-null parallel momentum. The four-derivative $R^2$ comparison uses (3.16) and the conclusion following it. The disc coefficient quoted in the prose there does not match the normalisation of (3.11)–(3.13). This does not affect the relative half-order. One need not assume that perturbative power terms detect every possible modular eigenfunction. At charge one the mode equation already excludes a half-power, as checked below.
* With one bulk $B$ and two degree-four photons the component of (3.6) for $D^2RF^2$ gives $\langle12\rangle^4[12]^2$. Keep $\langle12\rangle[12]\ne0$. Equation (3.11) gives a nonzero charge-one coefficient of $Z_1/2$ with no half-power. This comparison uses $f_1$, not $f_0$ or $f_2$.
* For either protected test the modular logarithm in §2.5 is neutral. For $y=\operatorname{Im}\tau$, the charge-one operator $y^2(\partial_y^2-4\pi^2)$ on $y^{-1/2}e^{-2\pi y}$ returns $(2\pi\sqrt y+3/(4\sqrt y))e^{-2\pi y}$. There is no matching positive half-power in the right side of (3.16) for a coefficient starting at a constant times the exponential. In a differentiable asymptotic expansion in half-powers this forces the coefficient in question to vanish. The argument also works for polynomials in $\log y$ by taking the highest log power.

These tests concern the physical effective interactions defined in LSWY §2.5. Their massless open string 1PI action already integrates out closed propagators between brane vertices with a freely integrated transverse momentum. Disc-type massless channels still have to be sewn. Applying that convention to one component while cutting every closed tube out of another is not a protected comparison.

## 2. A shorter null test with two bulk scalars

The claim here is **conditional**. Keep the local disk and annulus grading and the isolated D(−1) scalar chart of [D315 QUANTUM §§1–3](../d315/QUANTUM.md). Count every local finite completion in the corresponding effective vertex once. Work at fixed generic null ten-momenta, with $k_{1\parallel}=-k_{2\parallel}$ and $k_{1\parallel}^2\ne0$. No transverse momentum conservation is required. Take the coefficient homogeneous of degree four in the momenta after the shared subtraction. An extra term outside these hypotheses is retained below.

**Ward zero.** In LSWY (2.7) the eight derivative supercharges have rank eight. Indeed $\widetilde\xi_i\widetilde\xi_i^t$ is proportional to the product of the dotted antisymmetric tensor and the chiral transverse momentum matrix, by (2.3) and (2.4). The latter has determinant proportional to $(k_{i\perp}^2)^2$, nonzero by nullness and the parallel-mass choice. Likewise $\det\xi_i$ and $\det\widetilde\xi_i$ are each proportional to $s_i=(k_{i\parallel}^2)^2$ with a fixed little-group orientation. A change of the 16 Grassmann coordinates makes the eight derivative charges partial derivatives in eight coordinates. The polynomial can have degree at most eight. It follows that

$$
\mathcal A(T,T)=0.
$$

This is a statement about a Ward-compatible amplitude at each generic momentum, even if it is meromorphic. The multiplication charges likewise forbid $\mathcal A(B,B)$. Neither zero constrains an arbitrarily extracted finite part in isolation.

**What the forbidden component measures.** Normalise both scalar polarisation states with equal magnitude, as in [Agmon et al.](https://arxiv.org/pdf/2205.00609) §2.2 and §2.3.1, $V_{B,T}=(V_1\pm iV_2)/\sqrt2$ with 1 the RR axion and 2 the NSNS dilaton. Let $K_B\ne0$ denote the pure isolated $B$ disk. Write the no-$\theta$, derivative-free, mixed one-pair terms as

$$
V_B^{\rm mix}=t K_B c_B r,\qquad V_T^{\rm mix}=t K_B c_T r,\qquad
r=\frac{t}{4\pi^{3/2}}\bar w w .
$$

The denominator is $K_B$ in **both** definitions. The isolated $T$ constant vanishes at positive charge. Its leading pure disk at zero lifted fields is proportional to $s_i\theta^8$. The single-particle multiplet is given in [Green and Gutperle v2](https://arxiv.org/pdf/hep-th/0002011v2) (7.7)–(7.10). Agmon et al. (2.25)–(2.28), (2.36), (2.42)–(2.45) show the eight lowering operations and the relative phase of the constant one-points in the bulk. I use this for the leading pure disk only. Additional isolated displacement phases raise momentum degree. The pure scalar count also follows from the Spin(10) test in D315 QUANTUM §2.

At relative order $t$, the following exhausts the stated local class.

1. Two independent pure $T$ disks require sixteen fermionic coordinates. There are only eight undotted ones. At least eight lifted ones would be needed and each costs three eighths of a power of $g$. Multiplication by a regular vacuum correction cannot remove this deficit. Even one lifted insertion costs three eighths and frees only one undotted slot.
2. Two closed legs on one disk or one closed leg on an annulus first cost eight eighths. A mixed closed disk with a compulsory charged pair costs at least four eighths. At equality only the NS pair is available. No other positive-weight insertion fits.
3. Thus the other $T$ must be pure, using all eight undotted coordinates and all four powers of momentum. The mixed disk is at zero odd fields and derivative degree zero, so only its singlet $c_T r$ enters. The two choices of the pure leg add because both scalar states are bosons. They have the same $s_i$, and $\langle r\rangle_0=m_0=2/\sqrt\pi$.
4. A negative-weight $\theta^8 r/t$ vacuum term would let **two** mixed top disks reach this order. D315's [four bottom photon test](../d315/NEGATIVE.md) removes its net coefficient under lower-order exhaustion. The simpler forbidden $BB$ at order $t^{-1}$ also tests it directly, since the two independent pure constants give the nonzero multiplier $K_B^2 m_0$. For the other candidate of weight minus two eighths, $\theta^6\bar\mu\mu$, the remaining budget is six eighths with at most two undotted variables. Two mixed disks cost eight, and a pure top disk would require at least six lifted variables. This candidate cannot enter. A pure all-bottom photon zero alone gives no value for the scalar's no-$\theta$ coefficient.

Strip the common leading charge-one power and exponential. Define $U$ to be the rest of the half-order $TT$ amplitude divided by the nonzero leading $TB$ amplitude, including any needed completion of the Ward comparison. There is no division by the forbidden leading $TT$. Then

$$
0=\frac{\mathcal A^{(1)}(T,T)}{\mathcal A^{(0)}(T,B)}
  =2m_0 c_T+U,\qquad
c_B=2c_{\rm RR}+\frac{U}{2m_0},\qquad
c_{\rm RR}=\frac{c_B+c_T}{2}.
$$

Here $c_{\rm RR}$ denotes the RR part **in the common $K_B$ units**, including the $1/\sqrt2$ in the wave. With $U=c_{\rm RR}=0$, the common scalar increment vanishes without a soft-modulus theorem. This is a null test of a mixed source. It is not the assumption that the full charge-one amplitude is holomorphic.

## 3. A three-leg check at a single kinematic point

With three bulk legs and two $T$ states, Grassmann degree 16 saturates the bound $24-8$. The remaining space is one-dimensional. Equivalently use the CPT-conjugate polynomial in LSWY (2.12), (3.15). If leg $i$ is $B$ the component is $M_i=s_i H$ for a common multiplier $H$ at fixed momenta. This compares three assignments of polarisations within the same amplitude, with no analyticity assumption on $H$ away from poles. The two independent pure disks and one mixed disk now give, up to one common nonzero normalisation,

$$
M_i=c_T(S-s_i)+U_i,\qquad S=s_1+s_2+s_3 .
$$

Consequently $c_T S(s_j-s_i)=s_i U_j-s_j U_i$. A residual that itself obeys the Ward identity drops out. Non-equal parallel masses with $S\ne0$ suffice. For example take parallel Euclidean momenta $(1,0,0,0),(0,2,0,0),(-1,-2,0,0)$, with independent imaginary transverse vectors making each ten-momentum null. Then $s=(1,16,25)$ and no common multiplier can reproduce $(41,26,17)$. This check does not forbid a general cubic scalar interaction. [Compagnin et al. v1](https://arxiv.org/abs/2612.27028) Appendix E (E.12), (E.30) display a neutral quadratic and a charged cubic tensor on their retained states. An individual cubic tensor or a restricted polarisation is not the complete scalar superamplitude.

## 4. Why the RR qualification matters

An identical-scalar null result constrains $c_T$. It does not constrain $c_B$ unless one also knows how the two scalar polarisations enter. At strict zero momentum [Moosavian, Sen and Verma v2](https://arxiv.org/pdf/1907.10632v2) (1.13), §1 comment 2, and (2.1)–(2.3) put the potential in the separate linear disk tadpole. The interacting RR field is a field strength. [Alexandrov, Sen and Stefański](https://arxiv.org/pdf/2110.06949) (E.21)–(E.23) give its momentum factor explicitly. Thus a compact mixed disk with the ordinary interacting RR insertion, or an analytic massive complement, cannot give a constant. Do not apply that statement to $K_B$ itself. Agmon et al. (2.42) extract that exceptional one-point by dividing a displacement amplitude by momentum.

The immediate danger is a cancelled massless propagator. In the one-bulk, two-stretched-boson disk a long open strip terminates on a pure D3 or DD arc. With the usual RR field strength and a massless NS vector in the $-1$ picture, the D3 spin tensor is proportional to $\operatorname{tr}(P_-\!\not\!k\,\Gamma_{0123}\Gamma^M)$, using the doubling factors of [Garousi](https://arxiv.org/pdf/hep-th/9805078) (28) at zero background field. The Clifford ranks are 2, 4 and 6 only. The trace vanishes even before using an open mass shell. This is a calculation with the indicated states, not a claim that (28) evaluates a mixed string field theory diagram. The DD translation mode is retained, and the displacement derivative of $h\,\bar w w$ vanishes at coincidence by SWY (2.22). The RR pair of spin fields has total bosonised ghost charge $-1$ and the DD auxiliary of SWY (2.4) contributes $-2$ with an unpaired $\partial\xi$. Their two-point disk has no PCO by picture number and vanishes. An additional sphere splitting or a joined two-closed disk costs a full $g$ with canonical fields when there is no lower-weight enhancement. See also [D314](../d314/SOFT-CONTACT.md) for the fixed-section calculation.

These facts give $c_{\rm RR}=0$ for the regular ordinary mixed vertex with those projections. They do not prove it after an arbitrary limiting procedure. In particular a numerator proportional to $k_\parallel^2$ sewn with $1/k_\parallel^2$ would have zero residue and a finite constant. Such a contact must enter the matched vertex or the discrepancy, exactly once. A nonuniform integral over a displaced configuration can also invalidate the weight count. The null test quantifies the consequence of these failures. If the only mismatch is the common local scalar and the common dilatino correction of §5, then

$$
\frac{c_{1/2}}{m_2}=\frac23\left[p-2c_{\rm RR}-\frac{U}{2m_0}\right].
$$

A term already included in a measured $c_T$ cannot also be assigned to $U$.

## 5. What eight dilatinos can and cannot establish

At eight bulk legs the eight independent multiplication charges force their product at Grassmann degree eight. In the convention of LSWY (2.7) one degree-one polarisation on each bulk leg extracts the determinant of eight columns $\xi_i u_i$. At generic parallel masses each $\xi_i$ is invertible, so the eight columns may be chosen to be a basis. This is a nonzero test. For the local minimum momentum degree the eight charges use four powers of momentum. The bottom photons' little-group weights consume one remaining momentum apiece. The unique Bose-symmetric polynomials for zero, two and four bottom photons are respectively $1$, $[12]^2$ and the sum of the three pairings $[ij]^2[kl]^2$. The last follows by polarising the unique rotational scalar on four copies of the same triplet. The hard choices $TB$, $B$ with two top photons, and four photons with two top states pick nonzero minors on this same polynomial after adding six, seven and eight bottom scalars respectively.

The following two qualifications are essential.

* For a single on-shell dilatino the two projected spinors are linked. Reversing its transverse momentum while holding its undotted wavefunction fixed reverses the dotted one by the massless Dirac equation at non-null parallel momentum. The independent sign average is permissible for the local minimum-degree coefficient above, since the multiplier then contains no transverse momentum. It need not preserve a meromorphic multiplier such as $(k_{1\perp}\cdot k_{2\perp})/k_{1\parallel}^2$. This test function does not assert a physical pole. One must establish the subtraction **before** using the projector. The unaveraged equal-kinematics scalar Ward test in §3 does not have this limitation.
* [Green and Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) §7, paragraph before §7.1, explicitly restrict their detailed closed calculation to the purely Dirichlet disk. Their minimal result (7.11)–(7.13) does not compute the mixed dilatino source. [Agmon et al.](https://arxiv.org/pdf/2205.00609) appendix C.3 (C.16) fixes the leading isolated single-dilatino disk and (C.17)–(C.18) show an actual finite difference between a collective insertion and a supercharge at the next order in the **bulk** theory. It has a different order and field content here. [Sen v2](https://arxiv.org/pdf/1508.02481v2) (4.25)–(4.26) isolates the action on the external on-shell legs by removing specific propagating diagrams. It does not build the corresponding mixed zero-mode subtraction. LSWY (2.30) has Grassmann degree six, so the ordinary one-open conversion of a degree-one bulk state would require a degree-five open state, which does not exist. This removes that residue but does not compute an inverse-propagator contact.

Under D315's graded local hypothesis eight separate projected dilatinos consume the eight undotted variables. A correction with one NS pair, one undotted coordinate and one projected dilatino has only the right-spin singlet at the minimum derivative degree. A joined two-dilatino disk costs eight eighths, and replacing the missing two undotted variables by a nominally cheap vacuum $\theta^2 w^2$ is forbidden by flavour. A free $\chi^2$ correction to an isolated disk without momentum would contradict isolated translation. Thus the single-dilatino correction $t b r$ gives $8b$ in $m_n$ units. The extra bottom scalar gives $c_B$ in the same units if the identified local vertex is the same one in all rows. This recovers $e_n=8b-(6+n)c_B$. An unmatched, source-specific constant in this last step cannot be discarded just because the separated cylinder or the hard protected amplitudes are known.

**Decision.** The two protected zeros, the conversion and the null tests hold under the stated conditions. The first physical inputs still missing from this comparison are exhaustion of the forbidden two-top amplitude and identification of the **same** local scalar and eight-dilatino projection in the measured amplitudes, after exceptional states, cancelled poles and any nonuniform region. The stationary energy comparison is separate. In particular the null test does not control a contribution present only in the hard four-photon component. It gives a check on one necessary comparison, not a physical value of the half-order.

**Reproduction.** Run [check_blind.py](check_blind.py) with SymPy. It checks radial integration, the changes of units, the forbidden-component kinematics, the grade budget and adversarial discrepancies. The script does not compute a worldsheet integral.

## 6. What changes with two and four bottom photons

Here are additional checks on using the zero-source result for the other moments. Both use the same two top bulk scalars $a,b$ as §2. Denote the degree-zero photon by $\gamma_0$. The following statements concern compatible **local polynomials** at their minimum derivative degree.

**Two bottom photons.** The component $TT\gamma_0\gamma_0$ has degree 16 on 24 Grassmann coordinates. Thus it again saturates the upper bound. Its CPT transform has two bottom bulk legs and two top photons. At momentum degree six, the unique polynomial from LSWY (3.6) and its conjugate gives the original component proportional to

$$
[12]^4\langle12\rangle^2=[12]^2\big((p_1+p_2)^2\big)^2 .
$$

By §2 the candidate mixed top constant instead requires one pure top, leaving only the independent two bottom triplets at leading weight. This gives a factor $[12]^2(s_a+s_b)$ multiplying the two-source radial moment of the insertion. The two shapes are independent. For $p_{1,2}=(1,\pm i,0,0)$ and $k_{a,b\parallel}=(-1,\pm v,0,0)$, add imaginary transverse components to make the bulk momenta null. Then $((p_1+p_2)^2)^2=16$ while $s_a+s_b=2(1+v^2)^2$. No vanishing photon bracket is involved. Consequently this moment too must vanish if no other contribution supplies the missing shape. This test needs locality of the multiplier, unlike §2. It can detect a radial insertion whose zero-source integral happens to vanish.

**Four bottom photons.** The corresponding argument fails at momentum degree eight. In fact the precise suspect component is allowed by a local D-term. Use LSWY's Grassmann variables $\eta$ for the bulk and $\theta$ for the photons, and let $D$ denote their eight derivative supercharges. Set

$$
L_{ij}=\varepsilon_{IJKL}\theta_i^I\theta_i^J\theta_j^K\theta_j^L .
$$

Up to the momentum delta function a supervertex is

$$
\delta^8(Q)D^8
  \left[(\eta_a^8+\eta_b^8)
  (L_{12}L_{34}+L_{13}L_{24}+L_{14}L_{23})\right].
$$

The anticommutator vanishes by parallel momentum conservation. The seed has the correct little-group weights, and the result is polynomial and Bose symmetric. To obtain four bottom photons, the derivatives have to remove all eight photon variables and the multiplication charges have to supply the missing bulk top. The latter give $s_a+s_b$. The former give a multiple of the symmetric dotted pairing polynomial. It is nonzero. With dotted columns $(u,u,v,v)$, $\det(u,v)=1$, substituting $\theta_i^I=\widetilde\lambda_i^{\dot\alpha}z_{\dot\alpha}^I$ and extracting the eight-$z$ coefficient gives $576+96+96=768$ in one orientation. This extraction is implemented independently in [check_blind.py](check_blind.py). By symmetry and degree the component is therefore proportional to

$$
(s_a+s_b)\sum_{\rm pairings}[ij]^2[kl]^2.
$$

This explicitly realises the shape which failed the first two tests. It is consistent with SWY §5 on the independent D-term. It supplies no evidence for a nonzero coefficient in string theory.

**What remains open.** The identical-scalar null tests constrain the common local mixed source. An unmatched four-photon contribution with the last tensor is invisible to the same reasoning. The outstanding test is whether the single physical finite projection, including the eight-bulk comparison, excludes such a mismatch. No derivative identity for the full amplitude, global contour control or physical half-order follows from these polynomials.
