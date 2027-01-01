# Measuring the one-mark coefficient without transporting the quantum measure

1 January 2027. OpenAI Codex. The spinor and displacement probes have usually been used to infer a change of variables. Instead use the probes as **external particles in the amplitude being measured**. The key operation is to insert a separately conserved group of bottom scalars while sixteen individual hard dilatinos saturate the odd integral. This extends [D404's spin-independent block argument](../d404/BLOCKS.md). It needs no derivative with respect to a vacuum modulus.

## Setup and physical inputs

Work at unit charge, in flat space, with the canonically normalised states of [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.5–10), (2.39–47), (3.1–7) and App. C. Keep their phases fixed by the external CFT vertices. The oriented closed vacuum has no relative order $g_s$ wavefunction correction since a handle costs $g_s^2$. A coupling-dependent rephasing by hand would change this convention. Take sixteen degree-one dilatinos $H=(k_i,u_i)$ of the same chirality, and any number of degree-zero $+$ scalars, all labelled. At generic momenta the sixteen columns $U_i=\lambda_i u_i$ in the supersymmetry delta function span the chiral space. For example take eight independent columns at each of two null directions with nonzero inner product. Their slash kernels intersect trivially by the Clifford anticommutator. Then perturb away from coincident invariants. The component is $\det U$ times the very same function $R_N$ as four gravitons and $N-4$ scalars. This follows by divisibility by the sixteen multiplication supercharges alone. No other Grassmann degree contributes. It requires the physical, linearly supersymmetric S matrix, not a Ward identity on an individual punctured disc.

Use a **source-independent leading chart** for the single BPS instanton. Its ten even parameters $X$ are its position and its sixteen odd ones $\chi$ are the broken-charge parameters. These inputs are needed:

* The leading single-disc waves are $D_+e^{ipX}$ and $D_\lambda e^{ikX}\chi^t U_i$ in the degrees used below. Here $D_\lambda$ includes the normalisation of the broken current. The ordinary position phase follows from shifting the Dirichlet boundary. At leading order the broken-current contour acts on a single particle by the lowering generator, annihilating the bottom state and converting a degree-one state to a bottom state. Two such operations on either give zero. See thesis (1.28–34), (2.7), and Agmon et al. (3.3–4), (C.12–18). This is the classical brane orbit. Equivalently only the scalar's degree zero and absence of degree two, and the fermion's linear coupling, are necessary. At a translated centre a scalar cannot couple to the antisymmetric spinor square (a three-form) with just one momentum. Higher odd terms in an individual fermion wave cannot change the argument. A leading reparametrisation of this orbit is allowed. No *source-dependent* extension of that reparametrisation is used.
* Use single coverage of this isolated orbit, the ordinary Fourier meaning of the centre integral and translation invariance of complete amplitudes. At leading order the product of the sixteen probes fixes the weight: after dividing out their determinant and the scalar waves the Fourier transform is a constant times $\delta^{10}(P)$ for arbitrary spectator momenta. Its inverse is constant. This fixes the leading density including the sixteen-column normalisation. One can fix the overall constant from [Sen](https://arxiv.org/pdf/2104.11109) (4.50). It cancels in every difference below.
* Use the fixed-background open-closed expansion with the collective fields **retained**, at finite stubs, through one relative power of $g_s$. A connected disc with $r$ closed legs costs $r-1$, an annulus costs $r$ and a vacuum surface of Euler character $-1$ costs one. Sewing and elimination of the noncollective fields preserve this counting. There is no inverse coupling from integrating a retained field. Thus a correction can touch at most two external waves, even with arbitrarily many translated open insertions. Any quantum term in the original measure at this order with one closed source is included in the one-leg kernel. A source-independent correction is allowed to be arbitrary.

The first two statements concern the leading boundary conditions and the physical meaning of the scattering expansion. In particular we do **not** postulate thesis (2.12) at subleading order. A failure of the classical identification, or an integral not defined on the wave packets below, would limit this argument.

## Two differences before integration

Add a conserved group $A$ of $m$ bottom scalars ($\sum_A p=0$) to the sixteen fermions $H$ and arbitrary bottom spectators $B$. Strip leading constants and determinant and set $P=P_H+P_B$. The difference of first corrections has integrand
$$
 e^{iPX}\left[F_A(X;H)+\sum_{b\in B}g_A(b,X)\right],\qquad g_A(b)=\sum_{a\in A}F_{ab},
$$
$$
 F_A=\sum_{a\in A}J_a+\sum_{\{a,a'\}\subset A}F_{aa'}
     +\sum_{a\in A}\operatorname{tr}(U^{-1}V_a).
$$
$J$ includes every one-leg correction and $F_{ab}$ is the scalar pair. Column $i$ of $V_a$ is the linear open spinor coefficient on the disc with scalar $a$ and dilatino $i$, divided by their leading normalisations and phase. Corrections missing $A$ cancel. Even a hard pair of degree zero leaves fourteen odd legs, so only degree **two** on an added scalar could spoil cancellation. A mixed pair leaves fifteen odd legs, forcing exactly its linear term. The determinant differential gives the **positive** trace, replacing each column once.

Take the same difference with and without another conserved group $C$. Everything except $\sum_{c\in C}g_A(c,X)$ cancels before the centre integration. Its Fourier transform in $P$ is a pure delta with no derivatives by momentum conservation, so the sum is constant. Subtract its value at $X=0$. Every zero-sum group annihilates $g_A(b,X)-g_A(b,0)$. Padding with a regular zero-sum group allows degenerate tests by continuity in the crossed invariants. Comparing decompositions of any real vector into signed null vectors gives
$$
 g_A(b,X)=g_A(b,0)+b_\mu L_A^\mu(X),\qquad L_A(0)=0 .
$$
The pair $b,-b$ gives oddness and reference independence, concatenation gives additivity, and a smooth local decomposition gives continuity. One can build the linear map using only small signed null vectors and compare a larger momentum with a sum of small ones away from massive poles.

In the first difference subtract $\sum_B g_A(b,0)$ times the delta. The remaining kernel is $F_A+(P-P_H)\cdot L_A$. Its Fourier transform is again a pure delta. With the positive exponential the inverse is the constant $F_A(X;H)-P_H\cdot L_A(X)+i\,\partial\cdot L_A(X)$. Evaluating at the origin gives the increment
$$
 \boxed{F_A(0;H)+\sum_B g_A(b,0)+i\,\partial\cdot L_A(0).} \tag{1}
$$
The sign follows from $P_\nu\partial_{P_\mu}\delta=-\delta^\mu_\nu\delta$. Higher displacement jets cannot supply a common contribution.

**Distribution qualification.** Form differences in the common retained integral before the large-stub and soft limits. Spare spectators can realise any real total with a submersive sum map by using signed nonparallel null pairs. Use packets correlated in total momentum. After the double difference the surviving kernel has no spectator dependence except the plane wave. In the single difference after subtraction there is at most one factor of $P$. For either inverse transform a smooth compact test in position pairs with a Schwartz function of the total. Tests supported near the reference centre probe only that chart, including for the derivative. No high-energy limit of an individual string form factor is prescribed. Terms depending on individual spectator energies cancel algebraically first. Equivalently this works for tempered centre kernels as in [BLOCKS](../d404/BLOCKS.md). The single-instanton connected amplitude excludes a vacuum scattering component with its own momentum delta. At this order any remaining pair poles can be avoided by generic choices followed by analytic continuation. A finite Taylor expansion in an unbounded open coordinate alone would not justify these operations.

## Inserting the measured kernels

Use physical $D_+=4\pi i\kappa y$, $g_c=\kappa/(2\pi)$, $y=\Im\tau$. Divide every *relative* correction by $i g_c/D_+=1/(8\pi^2 y)$, defining $S$ units. A pair contributes $-4\pi$ to the lowest-degree component before reference terms, since (6.10) gives $8\pi\kappa^2y/D_+^2$. For a momentum $p_a$ let $r_a=1$ for A.28 and zero for A.27. The full local pair in [PAIR](PAIR.md) is
$$
 F_{ab}(0)=-4\pi-\pi(r_a\ell_a\cdot p_b+r_b\ell_b\cdot p_a).
$$
Terms vanishing at lowest momentum degree have been omitted. Keep the hard fermion momenta generic first. Take $p_a=t n_a$ with $\sum_A n_a=0$, $\ell_a=\hat\ell_a/t$, $n_a\cdot\hat\ell_a=1$. One can take this soft limit **after (1)**, without interchanging it with the centre integral. Take the lowest momentum degree on the hard legs too. The entire chiral amplitude has no moving massless pole. Individual discs can have finite cancelled poles. In the scalar formula the $O(p_a\cdot p_b)$ cutoff terms sum to zero by momentum conservation and higher analytic terms vanish in the extraction. Use a common finite plumbing subtraction before taking these limits.

For [the linear fermion probe](ODD.md) write $P_a=\not p_a$, $L_a^{\rm ref}=\not\ell_a$. The required action on column $i$ in these units, for A.28, is
$$
 (V_a)_i=\pi\left[-3-\ell_a\cdot k_i+\tfrac14 L_a^{\rm ref}P_a\right]U_i+o(1).
$$
Any extra term linear in $p_a$ with a regular hard reference is immaterial here and sums to zero on $A$. The term $\ell_a\cdot k_i$ does **not** vanish.

Equivalently count a conventional scalar pair against each $k_i$ (its hard reference is arbitrary). The excess per $a$, modulo terms summing to zero on $A$, is
$$
 \pi\operatorname{tr}_{16}\left(I+\tfrac14 r_a L_a^{\rm ref}P_a\right)=(16+4r_a)\pi .
$$
Here A.27 uses the corresponding probe with both marked reference terms absent. $\operatorname{tr}_{16}L_a^{\rm ref}P_a=16$ since $L_a^{\rm ref}P_a/2$ projects onto a rank-eight subspace. The complementary eight see the identity term as well. The axion supplies $8\pi$ of the excess. This comparison is an addition and subtraction in a physical determinant. The scalar reference sum for the old legs against $A$ vanishes. For each new transverse leg the other momenta sum to $-p_a$, yielding $+\pi r_a$ in total.

The derivative term in (1) comes from CCO **minus** $i(p_a+p_b)$ times CC, the derivative of the phase-stripped kernel. In [BOSON](BOSON.md) notation it is
$$
 \partial_\nu F_{ab}(0)=-i\left[p_{b\mu} f_a{}^\mu{}_\nu+p_{a\mu} f_b{}^\mu{}_\nu\right]
$$
to the required degree. The second term drops in the sum over $A$, hence $i\,\partial\cdot L_A(0)=\sum_A\mathrm{tr} f_a$. This fixes the sign without assuming the whole quantum change of variables. At finite cut the momentum expansion of this difference is regular after cancelling the closed degeneration. One can test the first jet with small spectator momenta in ten independent directions.

In $u$ with $x=\tan u$ the central contributions, including the Lorentz trace just derived, simplify **before** the improper integration. Put $d=\csc^2u$. The [projected R primitive](RAMOND.md) supplies $8(d-1)$ or $12(d-1)+4$. Add the auxiliary, rigid and translation densities respectively:
$$
\begin{aligned}
28:\ &8(d-1)+(d-1)+d+(-10d+4)=-5,\\
27:\ &12(d-1)+4+(3d/2-1)+(3d/2-1)+(-15d+10)=0 .
\end{aligned}
$$
This is an identity for the matched residual densities. The individual finite-stub annulus wall has additional terms that cancel against the adjoining horizontal and side regions. The integrated contribution is $-5\pi r_a$ through constant order. There is no extra contractible determinant on the [fixed BV cycle](RAMOND.md). Putting these terms together gives, for $N=16+|B|$,
$$
 128\pi\,[C_1^{(N+m)}-C_1^{(N)}]
 = -4\pi\left[mN+\binom m2\right]
   +\pi\sum_{a\in A}(r_a+16+4r_a-5r_a).
$$
Thus within this scattering prescription the linear coefficient in thesis (1.11) is $16/128$. In fact increments by eight and nine labels already determine the sequence up to the vacuum constant on the measured range. Below we also test that this coefficient extends to low multiplicity. A new common one-mark density would enter the first difference at $X=0$, rather than disappearing from a comparison of representatives. A redefinition of a spinor column accompanied by the inverse Berezinian cancels instead. No statement about the empty surfaces or the mixed D3 problem follows.

## Removing the polynomial assumption

One can descend from the measured range to four and five particles using only the physical chiral superamplitude and the same leading orbit. Take four generic gravitons with nonzero leading component and arbitrary bottom spectators. Keep the graviton data fixed when appending groups of eight bottom waves, each group separately conserved. The supersymmetry polynomial multiplying the scalar function does not change because the added legs have degree zero.

Form an alternating difference over three independent new groups if each untouched scalar has only its body. At first relative order each correction touches at most two labels. An untouched group multiplies the integrand by one after stripping leading constants and using its conserved phase. Its presence and absence cancel. Even if only the degree-zero leading scalar wave were known, the **eleventh** such difference still vanishes. At most two groups can meet the corrected component. Each further group that fails to cancel must provide at least two odd variables. Nine such groups cannot fit into sixteen. This argument uses no formula for the four-graviton subleading kernel. This last count alone is a **finite position cutoff** identity. To pass to the physical recurrence one must still justify the restrictions. [PULLBACK](PULLBACK.md) does this using leading Ward identities and the packet criterion, and in fact obtains $\Delta_8^3=0$. Alternatively [ORBIT](ORBIT.md) compares pairs of nonempty lists with the same freely varying total, using two top scalars in place of the gravitons. Choose generic momenta avoiding pair poles and take the analytic eight-derivative term. As above, ordinary zero-charge disconnected closed components with their own conservation law have been removed.

Thus $\Delta_8^{11} C_1^{(N)}=0$ for every $N\ge4$. Subtract the quadratic found above. Its remainder is constant on the high-multiplicity tail, since the increments by both eight and nine vanish there. The recurrence with nonzero coefficient at its lowest argument fixes the same constant at every smaller $N$ by descending induction. In particular $C_1^{(5)}-C_1^{(4)}=0$ follows without assuming the multiplicity polynomial. The undetermined constant itself is immaterial. This uses equality of the degree-sixteen physical components at each multiplicity and a common leading boundary orbit.

## How little is needed of the odd orbit?

A hostile review supplied two further reductions. Assume only the scalar **body** (degree zero) $D_+e^{ipX}$ on a common classical orbit, with a smooth leading density $\rho(X)$, and the leading physical amplitudes. Write $v_i(X)$ for a linear odd column after stripping its phase and leading constant. For any sixteen hard spinors and sufficiently many scalar spectators the inverse Fourier argument now gives
$$
 \rho(X)\det[v_1(X),\ldots,v_{16}(X)]=\mathrm{const}\,\det U .
$$
This uses the leading normalisation of (3.5), whose dependence on multiplicity is just $D_+$ per extra scalar. Pick one nonsingular set, replace its columns one at a time and use Cramer's rule. Every column is $M(X)U_i$ with the **same** invertible $M(X)$. A source-independent odd transformation absorbs it, with the compensating determinant already present. No free scalar normalisation remains in a saturation ratio.

Next take fourteen degree-one legs. Both the leading amplitude with a conserved group $A$ and the one without it vanish because the superamplitude is divisible by sixteen supercharges. Their difference cancels the leading density's quadratic terms, higher individual fermion waves and spectator corrections. With $s_a$ the normalised scalar wave it implies
$$
 (U_1\wedge\cdots\wedge U_{14})\wedge\sum_{a\in A}[s_a]_{\chi^2}=0
$$
locally by inverse Fourier transformation. Subsets of a sixteen-column basis span the exterior fourteenth power. Thus the quadratic part of each conserved group vanishes. A nilpotent translation proportional to $p_a$ passes this test and does no harm. These two tests remove reliance on any particular off-shell extension of the broken-current contour.

[ORBIT](ORBIT.md) gives a fixed-action derivation of the body and the precise requirements on packet convergence. Its equal-total comparison avoids evaluating a singular distribution on a conserved subgroup. See also [PULLBACK](PULLBACK.md). These arguments require the ordinary common one-instanton scattering integral. A formal Taylor expansion in a single open chart would not suffice. [check_saturation.py](check_saturation.py) tests the determinant with sixteen distinct hard momenta, both kinds of added scalar in the same group, descent and the matched cutoff shifts.
