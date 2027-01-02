# Charge two in the same conversion experiment

## Fix the measurement without an instanton model

In dimensionful SWY variables set $M^2=\sqrt y/\alpha'$, $Q_k=e^{2\pi i k\tau}$. Use complex Euclidean tangent photons
$$
 k_1=(1,i,0,0),\quad e_1=(0,0,1,-i),\quad
 k_2=\bar k_1,\quad e_2=\bar e_1.
$$
Turn leg 1 into a bulk NS two-form of momentum $(k_1,n_1)$ with $n_1=(1,i,0,\ldots)$, $B=A\wedge e_1$, $A=(k_2/2,-\bar n_1/2)$. It is transverse and $k_1^a B_{ab}=e_{1b}$. A gauge shift changes the residue only longitudinally. Take the other bulk state to be the scalar at tangent $P=-k_1-k_2$ and normal $n_2=(i,0,i\sqrt3,0,\ldots)$. Then $n_2^2=-4$, $(n_1+n_2)^2=-4+2i$ and the photon bilinear $K=(e_1\cdot e_2)(k_1\cdot k_2)-(e_1\cdot k_2)(e_2\cdot k_1)=4$. Use a common low-energy scaling before evaluating the homogeneous coefficients.

Take the simple $n_1^2=0$ residue of $B_{2,1}$ with the remaining photon on leg 2. Divide the degree-five residue by the actual degree-one residue at that vacuum **before** projecting onto Fourier charge. The elementary coupling, propagator and phases cancel. Use the scalar helicity with nonzero elementary Maxwell coupling. Remove $t_E^2 Q_2$, $t_E=n_2^2/(2M^2)$. The three candidate completions are

| Convention carried through the transfer | $(f_1)_2/Q_2$ | $F_2/(4\pi^4 Q_2)$ | $E_{R,2}/Q_2$ |
|---|---:|---:|---:|
| SWY v1 (4.24) | $\pi$ | $1$ | $1$ |
| Change the centre power alone | $2\pi$ | $2$ | $2$ |
| Protected curvature or the conditional holographic test | $3\pi/2$ | $3/2$ | $3/2$ |

Only the photon entry in the first row is SWY's stated prediction. With the lower input held fixed, the first and second photon values instead fail [the four-ray test](TRANSFER.md). The mixed ratio without division by $t_E^2$ in the third row is $6\pi(\alpha')^2/y$ after stripping $Q_2$. The pole is defined by analytic continuation from physical scattering.

## A leading mixed-source calculation

Write $C=\pi^3 y$, $g=1/y$, $T^a=\mathrm{Tr}(\bar w\tau^a w)$, $V_k=\mathrm{Vol}(SU(k)/\mathbb Z_k)$ and
$$
 Z_* =2^{3k^2+6k-3}\pi^{9k^2/2+2k-1} C^{3k^2/2}\sqrt{k}V_k .
$$
Take the common one-instanton orientation. In [SWY](https://arxiv.org/pdf/2602.21281v1) (4.2) note 7, (4.4–6), (4.12–17), the generator is $1_k/\sqrt k$. Four physical translations give $k^2$, eight common Grassmann coordinates give $k^{-4}$, the gauge circle gives $k^{-1/2}$. The product is $k^{-5/2}$, whereas (4.14) prints $k^{-7/2}$. Only those twelve coordinates are converted. The lifted trace of $\chi,\lambda$ stays inside $Z_k$. The gauge phase $i^{k^2}$ and relative time rotation $(-i)^{k^2-1}$ multiply to $i$. Compare [Sen](https://arxiv.org/pdf/2104.15110) (4), (7), (10), (15). His pure bulk problem has ten translations and sixteen exact fermions, different external traces and the $\sigma_{-2}$ measure. Only the spectator normalisation transfers. The global orientation and intersection multiplicity remain separate.

Put $z_k=Z_k/Z_*$. With the corrected local measure, the unmarked density before physical $x,\theta$ integration is $16g^2 z_k/(\pi^4(\alpha')^2 k^2)$. In the leading mixed configuration use one pure scalar disk and two labelled top photons. The scalar disk gives $2\pi i k\,\delta\tau$ at the core by the unit boundary coupling and Chan–Paton trace, with the common translation phase ([Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) §§2,7). This uses the zero-derivative term of a finite-momentum wave. Replacing a transverse phase by one inside the full integral would require uniform matching.

The top insertions in SWY (3.8), (4.16) use the **same** physical common odd coordinate, each contracted with one $T$. On this fixture their odd product gives $768^2(T_1^2+T_2^2)$ before common vertices. In a Pauli basis the two rank-one rows have coefficients $(\pm4i)^2\,2\,4!=-768$ by the antisymmetric normal gamma pairing. The surviving $(T_1+iT_2)(T_1-iT_2)$ is a second moment. This uses [D313](../d313/RF2.md) and [D414](../d414/LEADING-RF2.md) for the unit spin and disk calibration. For isotropic measure parametrise the normalised second moment by $8kC\,v_k\delta_{ab}$ and the fourth by $(8kC)^2 w_k$ times the three pairings. With $c_\gamma^2=2\pi g(\alpha')^2$, division by the elementary $-igK\,\delta\tau$ yields
$$
 \frac{16g^2 z_k}{\pi^4(\alpha')^2 k^2}
 \frac{(2\pi i k)(-c_\gamma^2)(\alpha')^2\,768^2\,16 kC v_k}
 {(4!\,2^8)^2(-igK)}
 =4\pi g(\alpha')^2 z_k v_k .
$$
Thus the three leading tests in unit-charge units read
$$
 r_R=z_k+s_R,\qquad r_M=z_k v_k+s_M,\qquad r_F=z_k w_k+s_F .
$$
Here $r_R=E_{R,k}/Q_k$, $r_M=(f_1)_k/(\pi Q_k)$ and $r_F=F_k/(4\pi^4Q_k)$ at leading weak order. The first uses two pure traces as in [D381](../d381/GG-ABSOLUTE.md), the last uses four labelled photons. The signed $s$ terms include omitted strata, other sources, hard normalisations or differences in the physical subtraction. Use unnormalised moments if $Z_k$ is zero.

On a real trace Gaussian with FI-independent density, $e^{-iJ\cdot T/\sqrt2}$ gives $e^{-2kCJ^2}$ by completing the square in $\exp[-T^2/(16kC)]$. The positive sign of SWY (4.19) would apply to a real exponential source. With (4.18) as written it reverses the second moment but leaves the fourth unchanged. We use the real Gaussian sign, also fixed by the explicit unit-charge moment. In this reduction $v_k=w_k=1$. [G49](../../g49-all-k/PROOF.md) obtains $z_2=3/2$ on the corrected supersymmetric H1 action with its real cycle, rather than by evaluating (4.11) literally. [The relative phase test](../../g49-all-k/PHASE.md) matters. We use this as a comparison only.

## A boundary obstruction in the mixed experiment

SWY (C.24–28) divides by the Weyl $k!$ once and counts permutations of each diagram. The factors cancel. It gives $z_k=p(k)$. Neither another permutation division nor a phase changes the corrected 2 into $3/2$. [Dorey, Hollowood and Khoze](https://arxiv.org/pdf/hep-th/0105090) (4.8–10) and Appendix A distinguish the Eguchi–Hanson Euler characteristic 2, the curvature integral $3/2$ and the Euler boundary $+1/2$. The index boundary has the other sign. For example in bolt units the integral is $\int_1^\infty 12r^{-9}dr=3/2$. [BFMT](https://arxiv.org/pdf/hep-th/0211108) (3.34–36) distinguish the partition series and its logarithm. The equality $2-1^2/2=3/2$ alone says nothing about which exact fermions are present when taking the logarithm.

One can see the ambiguity **in the two-photon/one-scalar insertion**. Take the projected separated-block model of [D381 RAMOND](../d381/RAMOND.md) and [CONN](../d381/CONN.md) (3), with a relative lift of Pfaffian $c$, common lift in ratio $\rho$, and Gaussian rescaled positions $X_1,X_2$ of density $e^{-X^2}/\pi^2$ each. Scale the tangent wave momenta as $\sqrt h\,P_i$ for the translation regulator $h$, keeping the polynomial tensors stripped. Put $\beta^2=\pi^2\alpha'/C$. At the separated end a single photon on a block has zero mean $T$, so the two top photons must be together. The scalar has no common odd rows and can be on either block. The unused eight rows on the other block give $c(1+\rho)^4/16$ by changing from common and relative coordinates to the two centres. The disconnected product subtracts $c\rho^4$ with its own free centre, **before** stripping $2^{-4}$. The identical-centre factor is $1/2!$. Two of four choices put all waves on one centre. Two put the scalar with scaled tangent momentum $P_s$ on the other. In that case the phase average is
$\langle e^{i\beta P_s\cdot(X_1-X_2)}\rangle=e^{-\beta^2 P_s^2/2}$.
Equivalently the four choices each have weight $1/4$ from the scalar trace and single-block photon variance relative to the size-two core. The resulting shift to $r_M$ is
$$
 \Delta r_M=\frac c4[(1+\rho)^4-(2\rho)^4]\,
 (1+e^{-\beta^2P_s^2/2}).
$$
With $c=1$, equal lift gives zero, free common mode gives $1/2$ at zero phase and $1/4$ at large real Euclidean scaled momentum. The latter is a limit of this model, not analytic continuation of a pointwise damping estimate to timelike kinematics. Even the quadratic term of the phase distinguishes the prescriptions. Only the separated Gaussian projection is evaluated here. Identification with a physical mass regulator, its off-diagonal string contour or SWY's equivariant regulator would need a proof.

This gives a precise obstruction to **inferring the mixed coefficient from a fixed-point count**. Local phases and the unmarked period do not decide how the generating functional treats exact rows on the noncompact end, which mixed moment it computes, or whether a compensating hard piece is present. The physical test requires the same sourced integration with a single common centre, the complementary vertex and reducible closed exchange, including the finite part, at generic momenta. A calculation giving a different *matched* residue must also fail at least one of the assumptions in [TRANSFER](TRANSFER.md) or [REFERENCE](REFERENCE.md). Run **check_charge.py**.
