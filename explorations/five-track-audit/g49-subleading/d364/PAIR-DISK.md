# D364: physical opposite-winding NSNS pair disk

**Decision.** Neutral D3 boundary conditions prohibit a single nonzero total winding, not a pair. A published exact two-open/two-closed disk amplitude can be evaluated on the actual perturbative winding-pair states and proves there are nonzero regular string terms, not only massless exchange. We isolate a two-photon polarisation and derive its leading regular *fixed-mass soft-photon* coefficient for every finite winding mass. This coefficient is not the D3 four-photon D4F4 coefficient, is not a spectrum-weighted trace, and is not an instanton computation. Its nonuniform large-radius behaviour gives a concrete reason not to set all mixed vertices to zero when taking the D360 limit.

## 1. Sources, scope and exact winding selection

Repo bridges: D362 WRAPPED-MIXED derives the pure and intermediate BPS lattice masses and points to the missing pair vertex; D358 scalar log reproduces a protected leading Fourier kernel but has no string numerator; D359 reviews mixed and forward contacts; D360 SCOPE identifies shrinking-area matching as open. Searched the repo under closed winding, Dirichlet and mixed disk names before beginning; no previous actual pair calculation found. No novelty claim about the underlying disk amplitude: it is known.

Primary sources opened:
- Stieberger, [arXiv:0907.2211](https://arxiv.org/abs/0907.2211), *Open & Closed vs. Pure Open String Disk Amplitudes*, Eqs. (2.48)–(2.49), (3.37)–(3.40), (5.24)–(5.37). These give an exact disk with two massless open vectors and two massless closed NSNS states; the explicit scalar-polarisation formula in (5.26) is restricted by footnote 13. Read the original equations visually as well as the extracted text.
- Stieberger and Taylor, [arXiv:1510.01774](https://arxiv.org/abs/1510.01774), *Disk Scattering of Open and Closed Strings (I)*, Eqs. (3)–(6), discussion of reflected left/right momenta, for scope of the doubling trick.
- Hashimoto and Klebanov, [hep-th/9604065](https://arxiv.org/abs/hep-th/9604065), *Decay of Excited D-branes*, Eqs. (26)–(28), exact two-open/one-closed disk factor and its low-invariant limit.
- Myers, [hep-th/9910053](https://arxiv.org/abs/hep-th/9910053), *Dielectric-Branes*, Eq. (1), §2 for abelian DBI and T-duality, including gauge potential to transverse position.
- Garousi and Myers, [hep-th/9603194](https://arxiv.org/abs/hep-th/9603194), *Superstring Scattering from D-Branes*, §3, in particular the dilaton-dilaton gravitational exchange; Appendix A for reflection matrix.
- de Wit and Lüst, [hep-th/9912225](https://arxiv.org/abs/hep-th/9912225), Eqs. (11)–(15), read in D362: pure full momentum/winding sectors and intermediate oscillator level matching.

Use string-frame radius R_B of the transverse IIB circle and fixed alpha'. For winding w and momentum n, circle chiral momenta are

$$
p_L^c=n/R_B+wR_B/\alpha',\qquad p_R^c=n/R_B-wR_B/\alpha'.
$$

The exact compact Dirichlet zero-mode condition in a connected disk with neutral open insertions is sum of closed winding zero. One proof is the conservation of circle momentum after exact T-duality. Equivalently the total boundary winding is fixed to zero; individual bulk insertions may carry opposite winding. Position-dependent phases allow net circle momentum n at a fixed Dirichlet brane, so winding and momentum must not be conflated.

Take two perturbative fundamental closed string states with n=0, w and -w. The NSNS GSO-allowed lowest level has N_L=N_R=1/2, satisfying level matching. The nine-dimensional mass is m=|w|R_B/alpha'. These are not the mixed winding-plus-momentum intermediate multiplets requiring a nonzero oscillator difference.

T-dualise the transverse circle to IIA D4 with R_A=alpha'/R_B. Original winding becomes KK momentum ±m; all external vertices are now the usual massless **ten-dimensional** vertices, with p_L=p_R on the dual side and momenta tangent to D4. In the original IIB doubling description D p_R=p_L for these states because the noncompact transverse momenta vanish. Neutral open photons have zero circle momentum. There is no additional independent \(\alpha'm^2\) invariant in this kinematic subspace: the internal chiral invariants are the ordinary ten-dimensional massless Mandelstam variables after T-duality. The individual open-string amplitudes used in disk monodromy relations are formal analytic subamplitudes; no claim is made that half-integer KK momenta q/2 are separately physical open states when w is odd.

In particular Stieberger (5.36), with k=(p_1,p_2,q_1/2,q_1/2,q_2/2,q_2/2) from (3.37), provides an evaluation by two ordered six-open amplitudes,
$$
{\cal A}(1,2;3,4)=
\sin(\pi s/2)\,[\sin(\pi s)A(1,6,3,5,4,2)-\sin(\pi t)A(1,3,5,4,2,6)].
$$
This is a worldsheet identity, not an assertion that these formal colour-ordered amplitudes are individually measurable.

## 2. Exact physical pole test, independent of the finite term

Take two photons p,r and two ten-dimensional IIA dilaton KK states K,L. In the five tangent dimensions with metric (-,+,+,+,+), choose analytically continued all-outgoing data

$$
p=\ell(1,1,1,i,0),\ r=\ell(1,1,-1,-i,0),\
e=(1,0,1,0,0),\ f=(1,0,-1,0,0),
$$
$$
K=(-\ell,-\ell,im,0,m),\quad L=(-\ell,-\ell,-im,0,-m).
$$

Four momenta are null in ten dimensions, with remaining components zero, sum zero, e.p=f.r=0 and Q=p+r null. The complex kinematics are appropriate to testing the analytic residue, not a real production cross section.

Define the bilinear scalar tensor \(U^{MN}=K^ML^N+L^MK^N-\eta^{MN} K\!\cdot L\), and the canonical photon tensor \(T^{MN}=F^{MA} G^N{}_A+G^{MA}F^N{}_A-\eta_{\parallel}^{MN}F:G/2\), where F=p wedge e and G=r wedge f. Direct matrix multiplication gives both tensors transverse to Q, U trace zero and
$$U:T=-8m^2\ell^2.$$
The trace term of the ten-dimensional graviton numerator vanishes against U. This factor is nonzero; common coupling and propagator convention factors are omitted.

The closed-channel physical factorisation pole involves the sphere dilaton-dilaton-graviton three-point vertex and the disk two-photon-graviton vertex. The former has no independent momentum invariant on this kinematic locus; the latter's universal gamma-function form factor at its zero invariant reduces to its Maxwell coupling (see Hashimoto–Klebanov Eqs. (26)–(27), cancelling the explicit invariant in the kinematic factor). Einstein-frame scalar kinetic interactions supply the sole massless closed pole for two external dilatons here (no cubic pure dilaton potential). The explicit contraction is therefore an actual nonzero pole of the perturbative pair amplitude, at all finite m. This does **not** establish a local residue after massless exchange is subtracted.

## 3. A controlled leading EFT regular term for dilaton pairs

For a separate check in a specified field basis, use the IIA D4 Einstein-frame DBI expansion. From Myers Eq. (1) and \(g_S=e^{\phi/2}g_E\), the canonically normalised quadratic gauge Lagrangian is

$$
-\tfrac14 e^{a\phi}F^2,\qquad a=(4-7)/4=-3/4.
$$

Here \(\phi\) is the dimensionless dilaton fluctuation about the chosen background, and common normalisation factors for external closed vertices are suppressed. Choose common photon polarisation z with all momenta perpendicular to z and to the D4 transverse directions. The gauge sector reduces to \(-e^{a\phi}(\partial\chi)^2/2\) for \(\chi=A_z\). Redefine \(\chi=e^{-a\phi/2}Z\). Integrating a total derivative leaves
$$
-\tfrac12(\partial Z)^2-\tfrac a4 Z^2\Box_5\phi-\tfrac{a^2}8 Z^2(\partial\phi)^2 .
$$
The two external KK dilaton waves satisfy \(\Box_5\phi=0\), because their *five-dimensional* momenta are null. The external photons are unchanged at linear order by this local field redefinition. Subtract the full covariant Einstein-graviton exchange graph (not an arbitrary residue subtraction) in this EFT field basis. The regular on-shell two-dilaton/two-photon amplitude from the quadratic gauge sector, in the convention \(i{\cal M}\), is
$$
i{\cal M}_{\rm reg}=i a^2 K\!\cdot L/2 .
$$

There is a direct graph check: write S=(p+r)^2, T=(p+K)^2, U=(p+L)^2, so S+T+U=0. The un-redefined kinetic action produces contact \(i a^2 S/2\) and opposite open-channel exchanges \(i a^2 T/4\) and \(i a^2 U/4\); each exchange propagator cancels one of two cubic momentum factors. Their sum is \(i a^2 S/4\), as above. With all outgoing K=(-m,0,0,0,m), L=(-m,0,0,0,-m), photons (m,±m,0,0,0), the remainder is \(-9im^2/16\). For this choice of polarisation, no other gauge polarisation mixes into the intermediate A_z mode; transverse embedding exchanges needing transverse gradients of these dilatons vanish.

This calculation is at leading derivative order and this specific subtraction, valid at the real annihilation threshold when \(\alpha' m^2\ll1\); it must not be extrapolated to physical IIB decompactification at fixed alpha'. The next section avoids that small-m restriction for the leading fixed-m *soft* coefficient by using a different NSNS polarisation and the actual string amplitude.

## 4. Exact regular string terms for transverse graviton winding pairs

Stieberger (5.26) explicitly uses transverse open displacement scalars, not arbitrary photon polarisations. To apply it without assuming equivalence, temporarily compactify one additional spectator z direction tangent to D4, take both photons along z with every momentum's z component zero, and T-dualise z. The photons become transverse position scalars on the resulting D3 (Myers §2). The external nine/ten-dimensional normalisation changes only by common compact-mode factors; the disk kinematic form is preserved. Take the two closed gravitons to have the same unit off-diagonal symmetric tensor
$$
\epsilon=(e_5\otimes e_6+e_6\otimes e_5)/\sqrt2,
$$
where axes 5,6 are transverse both before and after the spectator duality, and distinct from z. They are orthogonal to all momenta and to the open polarisation. Right-reflection signs for these two tensors cancel in the product. Thus \(\epsilon_1:\epsilon_2=1\), and the scalar polarisations satisfy \(\zeta_1\cdot\zeta_2=1\). Every momentum-contracted term of the displayed (5.26) is identically zero, leaving just
$$
{\cal K}_1=tu,\qquad {\cal K}_2=0,\qquad {\cal A}=tu\,F_1(s,t,u).
\tag{1}
$$
This may be viewed as a compact-state specialisation of known string amplitudes, not a new worldsheet integral. **The coefficient is tu, not 2tu** (the nearby 2 in the typeset equation belongs to the next momentum-contracted term). Our normalisation throughout (1) is the source's kinematic amplitude, omitting all common vertex, coupling, and compact-volume factors.

Restore alpha' in their Eq. (2.49), written at alpha'=2:
$$
s=\alpha'p_1\cdot p_2=\alpha'q_1\cdot q_2,\quad
t=\alpha'p_1\cdot q_1=\alpha'p_2\cdot q_2,\quad
u=\alpha'p_1\cdot q_2=\alpha'p_2\cdot q_1,\quad s+t+u=0.
$$
The exact function \(F_1\) is given by the worldsheet integral (5.27), or the real Euler integrals (5.28)–(5.29) with their prescribed analytic continuation. Eq. (5.37) yields
$$
F_1=-1/s-\zeta(2)s/4+\zeta(3)(3s^2+2tu)/16+\cdots .
$$
Thus the leading massless-exchange function is \(-tu/s\) (the sign here follows the displayed formula, not the later textual convention), and the regular string correction begins
$$
\Delta{\cal A}={\cal A}+\frac{tu}{s}
=-\frac{\zeta(2)}4 stu+\frac{\zeta(3)}{16}tu(3s^2+2tu)+\cdots .
\tag{2}
$$
There are nonzero local analytic terms at total momentum degree six and eight, with two photons and two NSNS gravitons. At the annihilation threshold above, \(s=-2\alpha'm^2\), \(t=u=-s/2\), this is
$$
{\cal A}=-s/4-\zeta(2)s^3/16+7\zeta(3)s^4/128+O(s^5).
$$
The threshold series requires small invariants; the exact source integral defines the finite-mass amplitude at generic momenta away from string poles.

### Fixed-mass soft limit: no small-m assumption

There is a more useful controlled limit. Use real elastic photon scattering from the wound state at rest, with initial photon energy \(\omega\), final scattering angle \(\theta\) in the x-y plane perpendicular to z, and \(d=1-\cos\theta>0\). Incoming state is \((m,0,0,0,m)\). Incoming photon is \((\omega,\omega,0,0,0)\), outgoing photon is \((\omega',\omega'\cos\theta,\omega'\sin\theta,0,0)\). The recoiling wound state has the same compact momentum m and is ten-dimensionally null. Energy-momentum conservation gives
$$
\omega'=\frac{m\omega}{m+d\omega},\qquad
s=\alpha'd\omega\omega',\ t=-\alpha'm\omega,\ u=\alpha'm\omega'.
$$

This is the all-outgoing convention with both incident vectors negated; the closed winding labels are opposite in it. As \(\omega\to0\) at any fixed finite m, s is of order \(\omega^2\), t and u of order \(\omega\). No separate independent invariant \(\alpha'm^2\) enters this exact disk in the chosen tangent-null kinematics. The leading exchange is exactly \(-tu/s=\alpha'm^2/d\), and direct substitution in (2) gives the exact leading regular term
$$
\boxed{\Delta{\cal A}=
\left[\frac{\zeta(2)}4\alpha'^3 d\,m^2+
\frac{\zeta(3)}8\alpha'^4m^4\right]\omega^4+O(\omega^5).}
\tag{3}
$$
All further displayed or higher analytic terms in \(F_1\) are \(O(\omega^3)\) or beyond before multiplying tu, and hence cannot alter this coefficient. The zeta(3) term contributes at the **same** external soft-photon degree as the zeta(2) term because the closed mass is held finite. This is explicitly not the total derivative expansion used at a simultaneous small-m threshold.

The condition for the convergent small-invariant expansion is \(\alpha'm\omega\ll1\) along with \(|s|\ll1\). Since \(m=|w|R_B/\alpha'\), the allowable soft-photon window shrinks at least as \(1/(|w|R_B)\) when decompactifying. The invariant amplitude coefficient (3), with fixed source vertex normalisation, instead grows with powers of m. These are **not** statements about a radius-normalised cross section or the full tower. They do show directly that a physical *regular* pair vertex need not tend uniformly to zero simply because the corresponding winding state is too heavy to produce at fixed low-energy external real momenta. A loop matching computation uses analytically continued internal momenta and must account for its weights, propagators, and order of limits.

## 5. Limits on the result and next test

- This is a perturbative **fundamental** closed-string winding pair, with zero original circle momentum and no excited oscillator difference. It is not the mixed quarter-BPS tower with both winding and KK momentum in D362.
- Exact IIB S-duality rotates F-string winding to D-string winding, transforming axion-dilaton and D3 photon electric/magnetic polarisation. It is a symmetry of the full observable with transformed external states, not of an isolated perturbative disk term. At weak original g_B the dual F-string theory is strongly coupled; this disk cannot be directly used for the charge-one D-instanton coefficient or the weighted M5 sum. Nor does the neutral F-string pair uniquely label the target charge-one Fourier sector.
- The exact two-open/two-closed amplitude, even though regular and physically allowed, is not a four-photon marked amplitude. A double insertion/sewing requires a common physical subtraction of all lower channels; one cannot just square (3), sum over species, or replace full spin sums with the bosonic example. The absence of a uniform low-energy window is a constraint on that matching, not proof of a nonzero half-order.
- A concrete further test for the Stieberger program is the four-open/two-closed generalisation (eight-open formal subamplitudes), projecting actual IIB states onto an on-shell neutral four-photon p8 tensor and removing common propagator terms. The two-photon result (3) is a useful exact normalisation/kinematic test for any claimed insertion. Alternatively a full forward unitarity calculation can use known nonzero pair production amplitudes for exclusive intermediate channels, without confusing positive physical cut weights with an index in the instanton projection.

**Reproduction:** check_pair_disk.py checks the analytic pole tensors, the leading DBI contact/exchange algebra, the special-polarisation reduction of the published amplitude, the real threshold series and the fixed-mass elastic coefficient. It does not recompute the published F1 integral, or independently establish an eight-point worldsheet relation. No specialist has reviewed this work. The project's breakthrough bar is not met; a previously missing sector now has a concrete exact two-photon matching benchmark.
