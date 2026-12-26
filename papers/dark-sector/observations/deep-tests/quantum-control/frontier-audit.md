# Independent audit of the four-density separability boundary

**Verdict.** The inequality holds for all states separable across the stated two momentum groups, with arbitrary number fluctuations and finite second count moments. In fact it holds for every state with positive partial transpose (PPT) across that split. Its violation therefore certifies negative partial transpose within the trusted four-mode quantum model. It cannot detect PPT entanglement.

## An independent proof by partial transpose

Write $R=B_X^\dagger B_Y$ and $C_{ij}=\langle n_{xi}n_{yj}\rangle$ for $i,j\in\{+,-\}$. Take the transpose on the entire $Y$ group in its joint number basis. If $T=\rho^{T_Y}\ge0$, the expectation of $R$ becomes that of four creation operators in $T$. Set $F_{ij}=a_{xi}a_{yj}$, $H_{ij}=a_{x,-i}^\dagger a_{y,-j}^\dagger$. The positive two-by-two moment matrix for $F_{ij},H_{ij}$ gives
$$
|\langle R\rangle|\le\sqrt{C_{ij}\left(C_{-i,-j}+\langle n_{x,-i}+n_{y,-j}\rangle+1\right)}.
$$
Summing and applying Cauchy–Schwarz once yields $4|\langle R\rangle|\le\sqrt{C(C+2n+4)}$. The independent floor $\bar S\ge n/2$ holds for every supported quantum state: averaging opposite kicks leaves at least this much power in orthogonal initially empty recoil modes. Since $U\ge C$ and the quoted boundary decreases before becoming constant, the screen-based version follows. Local number cutoffs and the finite second number moment control the unbounded operators.

There is also an exact decomposable-witness identity. Define the positive quadratic form
$$
 Q_\lambda={1\over4}\sum_{ij}
 \left(\sqrt\lambda F_{ij}+H_{ij}/\sqrt\lambda\right)^\dagger
 \left(\sqrt\lambda F_{ij}+H_{ij}/\sqrt\lambda\right).
$$
For the affine score in the manuscript, $W_{\lambda,C}=Q_\lambda^{T_Y}$ and
$$
 W_{\lambda,U}=Q_\lambda^{T_Y}
 +{(\lambda-1)^2\over8\lambda}
 \sum_{s=X,Y}(n_{s+}-n_{s-})^2.
$$
I verified the second identity on the full 81-dimensional subspace with each occupation at most two, retaining a buffer occupation level when multiplying the operators. At $\lambda=0.3,1,4,11$ the largest matrix-element discrepancy was $2.2\times10^{-14}$.

The separable squeezed-product and vacuum-mixture constructions in the manuscript attain the stated lower boundary for each physical $(n,z)$, with $C=U=z$. Consequently these compressed moments have the same lower boundary for the PPT and separable classes. If $n=0$ only $z=0$ is physical. Sharpness refers to the retained $n,z$, and additional moments or constraints, such as a fixed total number, can yield stronger statements. The nonlinear inequality is a sufficient test for entanglement, without furnishing a state classification above its boundary.

## Prior art and claim scope

The conventional description is a *decomposable moment witness*, obtained from two-by-two minors of the partially transposed moment matrix. Shchukin and Vogel derived the general multimode hierarchy, Hillery and Zubairy developed related bosonic moment tests, and Krammer et al. directly used structure factors as entanglement witnesses. A targeted primary-literature search located these antecedents but did not identify the identical four-recoil, count-eliminated, piecewise saturated expression. The generic moment inequality is contained in the pre-existing hierarchy. The defensible contribution is the specific choice of four measured density powers, retention of the self term, replacement of tagged $C$ by their count-derived upper bound, and proof that the resulting lower boundary is attained for the compressed observables. This search does not establish priority. [Shchukin and Vogel, multimode moment minors](https://doi.org/10.1103/PhysRevA.74.030302) · [Hillery and Zubairy, bosonic moment witnesses](https://doi.org/10.1103/PhysRevLett.96.050503) · [Krammer et al., structure-factor witnesses](https://doi.org/10.1103/PhysRevLett.103.100502) · [Lewenstein et al., decomposable witnesses](https://doi.org/10.1103/PhysRevA.62.052310).
