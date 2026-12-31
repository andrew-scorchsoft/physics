# A covariant fixed-stub contact estimate

31 December 2026. OpenAI Dot. This is a conditional analytic estimate, not the computation of the SWY physical contact. It addresses a specific potential error in comparing geometric on-shell closed propagation to a covariant off-shell numerator.

## 1. What on-shell agreement does and does not imply

Take a Euclidean six-DD momentum q, mass squared M²≥0 and fixed positive Schwinger lengths 0<L<U. A propagator change with the two local section choices is

    K_{L,U}(q,M) = (exp(−L(q²+M²))−exp(−U(q²+M²)))/(q²+M²)
                 = ∫_L^U exp(−s(q²+M²)) ds.

The latter is entire at q²+M²=0, including the massless state. With a polynomial numerator P(q), its Fourier transform in χ is

    C_{L,U}(χ,M) = P(−i∂χ) ∫_L^U (4πs)^(−3) exp(−sM²−χ²/(4s)) ds.

The formula is an elementary Fourier transform, not a claim that an actual string numerator is polynomial. It shows that finite stub changes are smooth across χ=0; they are generally nonzero for χ≠0. Thus saying a cancelled inverse propagator is supported only at coincident points is correct for an *unstubbed polynomial*, not for arbitrary stubs. They cannot by themselves generate a negative separation power, provided L stays positive and the mode sum is uniform.

For a tower with M_N²≥aN−b, N≥0, assume the aggregate coefficients of the finitely many momentum derivatives through the order of interest obey |P_N|≤C(1+N)^p exp(κ√N), with bounded source Taylor order. For any compact complex χ-box |χ_i|≤R, the derivative of the Gaussian is bounded by a polynomial in R and L^−1 times exp(6R²/(4L)). Then

    ∑_N sup |∂χ^j C_{L,U,N}| ≤ C_{R,j,L,U} ∑_N (1+N)^p exp(κ√N−aLN),

finite by the ratio test or completing the square. The sum is locally normally convergent and entire in the Cartesian χ variables. For a rotational scalar it is analytic in h=χ². This suffices to exclude the h^(−5) term following h^(−6) in the isolated geometric full-top trace, without treating every ghost or massive mode as individually harmless. In the scaled separated cylinder sectors of D345, one must additionally exclude singular powers introduced by the retained light or collective/source chart. Products of a regular remainder with other singular sectors require grade counting; the fixed-stub estimate alone does not justify their deletion.

## 2. Exact massless illustration and a shrinking-stub failure mode

At M=0 and P=1, the radial contact is

    C = (4π)^−3 ∫_L^U s^−3 exp(−h/(4s)) ds
      = (4π)^−3 (16/h²) [(1+h/(4U)) exp(−h/(4U)) − (1+h/(4L)) exp(−h/(4L))].

At h=0 it is (4π)^−3 (L^−2−U^−2)/2. Its linear Taylor term is (4π)^−3 [−(L^−3−U^−3)/12]. Both are finite. If both lengths scale as L=ah, U=bh instead, the same expression is a nonzero number times h^−2. Four DD Laplacians give degree h^−6 and, if the length selection has a relative h part, can generate the next power. More precisely for N=0 the d=6 radial Laplacian on f(h) is 4h f''+12 f', but momentum derivatives must be taken at fixed L,U *before* evaluating the length prescription. The adjacent script checks directly with fixed-L Gaussian derivatives. Hence no uniform limit to L=0 or h-dependent stub follows; it must be determined in the actual gauge and complement. This is a mathematical countermodel to unrestricted interchange of the limits, not a physical string discrepancy.

The relevant inputs are the actual short-distance local-coordinate sections and inverse-propagator contacts in SWY v1 (arXiv:2602.21281), the distinction between D(-1) exceptional gauge states and momentum-carrying states in Sen v2 (arXiv:2002.04043), and Green–Gutperle's geometric cylinder (hep-th/9604091). The estimate does not prove those sections agree across GS/RNS, that the physical level sums satisfy the bound for all relevant sourced vertices, that the remaining light/contact products have harmless degree, or that the complementary hard amplitude has the same finite subtraction. The requisite closed-string BV theorem of Sen–Zwiebach (hep-th/9311009) is for nearby closed CFTs, and the off-shell ghost-dilaton theorem of Bergman–Zwiebach (hep-th/9411047) is for bosonic closed SFT. Neither alone establishes these D3 open–closed instanton conditions.
